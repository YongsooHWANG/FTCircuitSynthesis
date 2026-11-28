
import os
import sys
import copy
import simplejson as json
import numpy as np
import math
from datetime import datetime, date
from noise_channel import generate_random_error
from pauli_frame import pauli_vector, pauli_frame_rule
import collections
import stim
import itertools
from pprint import pprint
from icecream import ic
import multiprocessing
from multiprocessing.connection import wait


from simulate_stabilizer_circuit_stim import run_circuit_stim, inject_pauli_error
from simulate_steane_QEC import perform_steane_QEC
from hamming_decoder import checkup_stability_steane
from GHZCheckup import make_ghz_stabilizers



import logical_circuits
from circuit_config import DEFAULT_CIRCUITS_CONFIG, load_circuit_collection
from utility import display_braket_notation

list_prepare = ["PrepZ", "PrepX"]
list_unitary_1q = ["H", "I", "X"]
list_unitary_2q = ["CNOT", "SWAP", "hhCNOT", "vvCNOT", "vvSWAP", "hhSWAP"]
list_measure = ["MeasZ", "MeasX"]

list_error_rates = [1e-6, 1e-5, 1e-4, 1e-3, 1e-2]

global noise_model

noise_model="circuit-level"
# noise_model = "phenomenological"


def make_extended_qubit_table(logical_layout_size, layout_size, **kwargs):
	'''
		make extended qubit layout of size row x column
		each cell is composed of layout_size
	'''
	rows = logical_layout_size["rows"]
	cols = logical_layout_size["cols"]

	physical_rows = layout_size["height"]
	physical_cols = layout_size["width"]

	physical_qubit_table = collections.defaultdict(lambda: collections.defaultdict(dict))

	extended_row_length = physical_cols * cols

	for logical_index in itertools.product(list(range(rows)), list(range(cols))):
		for physical_index in itertools.product(list(range(physical_rows)), list(range(physical_cols))):
			
			# global index over extended qubit layout
			global_index = (logical_index[0] * physical_rows + physical_index[0]) * extended_row_length +\
				logical_index[1]*physical_cols + physical_index[1]
			
			# local index within a logical qubit block
			local_index = physical_index[0] * physical_cols + physical_index[1]

			physical_qubit_table[logical_index][local_index] = global_index
			
	
	return dict(physical_qubit_table)


def make_logical_qubit_mapping(logical_layout_size, logical_qubits):
	return {i : {"row_idx": int(i/logical_layout_size["cols"]), 
				 "col_idx": i%logical_layout_size["cols"]}
				for i in range(logical_qubits)}


def manage_evaluate_logical_circuit(collection_circuits, **kwargs):
	"""
		evaluation of multiple logical qubits circuit
	"""
	number_workers = kwargs.get("number_workers", 1)
	iterations = kwargs.get("iterations")
	partial_iterations = math.ceil(iterations/number_workers)

	target_circuit = kwargs.get("target")

	list_conns = {}
	for worker_id in range(number_workers):
		parent_conn, child_conn = multiprocessing.Pipe(duplex=False)
		list_conns[worker_id] = {"parent": parent_conn, "child": child_conn}

	list_entangled_block_size = kwargs.get("nqubits")
	list_result = {}
	
	# ghz state size : 2 ~ 5
	for i in list_entangled_block_size:
		# parallel jobs 설정
		jobs = [multiprocessing.Process(target=evaluate_logical_circuit,
										args=(collection_circuits, partial_iterations, i, target_circuit, list_conns[worker_id]["child"]))
				for worker_id in range(number_workers)]

		# parallel job 시작
		for job in jobs: job.start()

		# 개별 worker 로 부터 결과 수신 (blocking recv)
		list_partial_result = {}

		pending = {list_conns[wid]["parent"]: wid for wid in range(number_workers)}
		while pending:
			ready_connections = wait(list(pending))
			for conn in ready_connections:
				wid = pending[conn]
				list_partial_result[wid] = conn.recv()
				del pending[conn]

		for job in jobs: job.join()

		# 오류율별로 전체 shot 수, readout 횟수, GHZ 성공 횟수를 합산한다.
		merged = {}
		for worker_result in list_partial_result.values():
			for error_factor, result in worker_result.items():
				if error_factor not in merged:
					merged[error_factor] = {
						"shots": 0,
						"parity": collections.Counter(),
					}
					if target_circuit == "ghz_test":
						merged[error_factor]["ghz_performance"] = {"ghz_success": 0}

				total = merged[error_factor]
				total["shots"] += result["shots"]
				total["parity"].update(result["parity"])
				if target_circuit == "ghz_test":
					total["ghz_performance"]["ghz_success"] += result["ghz_performance"]["ghz_success"]

		# 비율은 모든 worker의 실제 횟수를 합친 뒤 계산한다.
		for total in merged.values():
			total["parity"] = dict(total["parity"])
			if target_circuit == "ghz_test":
				ghz = total["ghz_performance"]
				ghz["ghz_fidelity"] = ghz["ghz_success"] / total["shots"]

		list_result[i] = merged

	return list_result

		

def evaluate_logical_circuit(collection_circuits, partial_iterations, state_size, target_circuit, conn):
	'''
		evaluate the logical error rate of logical bell state

		in logical bell state, the logical error is defined as the decoded qubits are different
		such as logical_qubit[0] = 0 and logical_qubit[1] = 1 or vice versa
	'''
	np.random.seed()  # fork 된 worker 마다 독립적인 난수열 사용
	# state_size = 6
	
	logical_qubit_block_array = {"rows": state_size, "cols": 1, "length": 1}

	# cnot_test swap_test for vertically aligned logical qubit blocks
	if target_circuit in ["cnot_test", "cnot"]:
		logical_circuit = logical_circuits.cnot_test_circuits[state_size]
	elif target_circuit in ["swap_test", "swap"]:
		logical_circuit = logical_circuits.swap_test_circuits[state_size]
	elif target_circuit in ["ghz_test", "ghz"]:
		logical_circuit = logical_circuits.develop_ghz_circuit(
			logical_qubit_block_array["rows"], logical_qubit_block_array["cols"]
		)
	elif target_circuit == "simple_test":
		logical_circuit = logical_circuits.simple_test_circuits[state_size]
	
	block_size = collection_circuits.get("Prep-Data-Zero").get("qchip").get("dimension")

	total_qubits = logical_qubit_block_array["rows"] * logical_qubit_block_array["cols"]
	
	# physical_qubit_table = make_extended_qubit_table3D(qubits, block_size)
	physical_qubit_table = make_extended_qubit_table(logical_qubit_block_array, block_size)
	logical_qubit_table = make_logical_qubit_mapping(logical_qubit_block_array, total_qubits)

	# 최종 QEC 이후에 사용할 연산자를 worker당 한 번 구성한다.
	# 같은 연산자 목록을 모든 shot의 복사본 검사에 재사용한다.
	if target_circuit == "ghz_test":
		code_stabilizers, ghz_stabilizers = make_ghz_stabilizers(
			collection_circuits, physical_qubit_table
		)
	
	# worker_result[오류율]에 readout 분포와 GHZ 성능을 함께 기록한다.
	worker_result = {}

	circuit_depth = len(logical_circuit["circuit"].items())
	
	for error_factor in list_error_rates:
		distribution =  collections.defaultdict(int)
		ghz_success = 0

		# circuit
		for j in range(partial_iterations):
			stim_object = stim.TableauSimulator()
			noise_frame = None

			parity = {}

			for i in range(circuit_depth):
				for inst in logical_circuit["circuit"][i]:
					tokens = inst.split(" ")
					gate_information = tokens[0].split("-")
					gate = gate_information[-1]
					list_qubits = list(map(int, tokens[1].split(",")))
					
					if gate in list_unitary_2q:
						if gate in ["vvCNOT", "vvSWAP"]:
							stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object, 
								collection_circuits[gate]["system_code"], 
								error_rate=error_factor,
								global_qubit_mapping=physical_qubit_table, 
								logical_qubit_index=[(logical_qubit_table[list_qubits[0]]["row_idx"], logical_qubit_table[list_qubits[0]]["col_idx"]),
														(logical_qubit_table[list_qubits[1]]["row_idx"], logical_qubit_table[list_qubits[1]]["col_idx"])],
								logical_qubit_block_size=block_size,
								qubits_arrange="vertical",
								noise_frame=noise_frame,
								noise_model=noise_model)

						elif gate in ["hhCNOT", "hhSWAP"]:
							stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object, 
								collection_circuits[gate]["system_code"],
								error_rate=error_factor,
								global_qubit_mapping=physical_qubit_table, 
								logical_qubit_index=[(logical_qubit_table[list_qubits[0]]["row_idx"], logical_qubit_table[list_qubits[0]]["col_idx"]),
													(logical_qubit_table[list_qubits[1]]["row_idx"], logical_qubit_table[list_qubits[1]]["col_idx"])],
								logical_qubit_block_size=block_size,
								qubits_arrange="horizontal",
								noise_frame=noise_frame,
								noise_model=noise_model)

					elif gate in list_unitary_1q:
						stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object, 
								collection_circuits[gate]["system_code"], 
								error_rate=error_factor,
								global_qubit_mapping=physical_qubit_table, 
								logical_qubit_index=[(logical_qubit_table[list_qubits[0]]["row_idx"], logical_qubit_table[list_qubits[0]]["col_idx"])],
								noise_model=noise_model,
								noise_frame=noise_frame,
							)

					elif gate in list_prepare:
						if gate == "PrepZ":
							while True:
								stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object, 
									collection_circuits["Prep-Data-Zero"]["system_code"], 
									error_rate=error_factor,
									global_qubit_mapping=physical_qubit_table, 
									logical_qubit_index=[(logical_qubit_table[list_qubits[0]]["row_idx"], logical_qubit_table[list_qubits[0]]["col_idx"])],
									noise_frame=noise_frame,
									noise_model=noise_model,
								)
								if result.get("checkup0") == 0: break

						elif gate == "PrepX": 
							while True:
								stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object, 
									collection_circuits["Prep-Data-Plus"]["system_code"], 
									error_rate=error_factor,
									global_qubit_mapping=physical_qubit_table, 
									logical_qubit_index=[(logical_qubit_table[list_qubits[0]]["row_idx"], logical_qubit_table[list_qubits[0]]["col_idx"])],
									noise_frame=noise_frame,
									noise_model=noise_model
								)
								if result.get("checkup0") == 0: break

						else:
							raise Exception("stop : {}".format(inst))

					elif gate in list_measure: 
						stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object, 
							collection_circuits[gate]["system_code"], 
							error_rate=error_factor,
							global_qubit_mapping=physical_qubit_table, 
							logical_qubit_index=[(logical_qubit_table[list_qubits[0]]["row_idx"], logical_qubit_table[list_qubits[0]]["col_idx"])],
							noise_model=noise_model,
							noise_frame=noise_frame,
						)

					elif gate in ["Waiting"]:
						stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object, 
							collection_circuits["I"]["system_code"], 
							error_rate=error_factor,
							global_qubit_mapping=physical_qubit_table, 
							logical_qubit_index=[(logical_qubit_table[list_qubits[0]]["row_idx"], logical_qubit_table[list_qubits[0]]["col_idx"])],
							noise_model=noise_model,
							noise_frame=noise_frame,
						)

					else:
						raise Exception("stop : {}".format(inst))
				
				# QEC in batch: 큐비트 레이블링 문제가 있음
				# global qubit mapping : 전체 큐비트 배치 정보
				# logical qubit index
				for pair in itertools.product(range(logical_qubit_block_array["rows"]), range(logical_qubit_block_array["cols"])):
					perform_steane_QEC(stim_object, error_factor, collection_circuits, noise_frame, 
						global_qubit_mapping=physical_qubit_table, 
						# logical_qubit_index=[(logical_qubit_table[qubit_index]["row_idx"], logical_qubit_table[qubit_index]["col_idx"])],
						logical_qubit_index=[pair],
						noise_model=noise_model,
						logical_qubit_block_array=logical_qubit_block_array)

			# additional noiseless QEC
			for pair in itertools.product(range(logical_qubit_block_array["rows"]), range(logical_qubit_block_array["cols"])):
				perform_steane_QEC(stim_object, 0, collection_circuits, noise_frame, 
					global_qubit_mapping=physical_qubit_table, 
					# logical_qubit_index=[(logical_qubit_table[qubit_index]["row_idx"], logical_qubit_table[qubit_index]["col_idx"])],
					logical_qubit_index=[pair],
					noise_model=noise_model,
					logical_qubit_block_array=logical_qubit_block_array)

			# measure GHZ stabilizer
			if target_circuit == "ghz_test":
				# 원본 상태를 유지하기 위해 복사본에서 검사
				probe = stim_object.copy()

				# 같은 복사본에서 모든 검사를 순차적으로 수행함
				# 반환값 0 -> 고유값 +1
				# 반환값 1 -> 고유값 -1
				code_results = [
					int(probe.measure_observable(operator)) for operator in code_stabilizers
				]
				ghz_results = [
					int(probe.measure_observable(operator)) for operator in ghz_stabilizers
				]

				code_pass = not any(code_results)
				ghz_pass = not any(ghz_results)

				if code_pass and ghz_pass:
					ghz_success += 1


			# 회로 실행 후, 측정을 통해서, 예상 기대값과 일치 여부 확인 : perform the circuit in noise free
			for pair in itertools.product(range(logical_qubit_block_array["rows"]), range(logical_qubit_block_array["cols"])):
				stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object, 
					collection_circuits.get("MeasZ").get("system_code"), 
					error_rate=0,
					global_qubit_mapping=physical_qubit_table, 
					# logical_qubit_index=[(logical_qubit_table[qubit_index]["row_idx"], logical_qubit_table[qubit_index]["col_idx"])],
					logical_qubit_index=[pair],
					noise_frame=noise_frame,
					noise_model=noise_model)
				
				parity[(pair[0], pair[1])] = sum(result.values()) % 2
		
			# 블록 좌표 순서를 고정하여 모든 논리 큐비트의 Z readout을 집계한다.
			readout = tuple(parity[block] for block in sorted(parity))
			distribution[readout] += 1

		result = {
			"shots": partial_iterations,
			"parity": dict(distribution),
		}
		
		if target_circuit == "ghz_test":
			result["ghz_performance"] = {
				"ghz_success": ghz_success,
				"ghz_fidelity": ghz_success / partial_iterations,
			}
		worker_result[error_factor] = result

	conn.send(worker_result)


def manage_evaluate_logical_qubit(collection_circuits, **kwargs):
	"""
		evaluation of logical qubit preparation
	"""
	number_workers = kwargs.get("number_workers")
	
	if number_workers is None:
		number_workers = 1
	else:
		number_workers = int(number_workers)

	iterations = kwargs.get("iterations")
	partial_iterations = math.ceil(iterations / number_workers)
	
	logical_state = kwargs.get("state")

	list_conns = {}	
	
	for worker_id in range(number_workers):
		parent_conn, child_conn = multiprocessing.Pipe(duplex=False)
		list_conns[worker_id] = {"parent": parent_conn, "child": child_conn}

	# 대상 함수 설정
	# evaluate_yield_of_preparation : logical qubit
	# evaluate_physical_qubit : physical qubit
	jobs = [multiprocessing.Process(target=evaluate_yield_of_preparation,
									args=(collection_circuits, partial_iterations, logical_state, list_conns[worker_id]["child"]))
			for worker_id in range(number_workers)]

	for job in jobs: job.start()

	# worker 에서 작업 수행 후, 각 worker 로 부터 데이터 수신 (blocking recv: busy-wait 제거)
	list_partial_result = {}
	pending = {list_conns[wid]["parent"]: wid for wid in range(number_workers)}
	while pending:
		ready_connections = wait(list(pending))
		for conn in ready_connections:
			wid = pending[conn]
			list_partial_result[wid] = conn.recv()
			del pending[conn]

	for job in jobs: job.join()

	# 각 worker 로 부터 수신한 데이터 정리
	total_data = {}
	for m_time, data in list_partial_result[0].items():
		total_data[m_time] = {}
		for er, performance in data.items():
			total_data[m_time][er] = {"success": 0, "logical_error_rate": 0, 
									  "trials": 0, "fidelity": 0,
									  "syndrome_error": 0}

	for k, v_list in list_partial_result.items():
		for m_time, data_list in v_list.items():
			for er, data in data_list.items():
				for a, b in data.items():
					total_data[m_time][er][a] += b

	for m_time, data_list in total_data.items():
		for er, data in data_list.items():
			for a, b in data.items():
				total_data[m_time][er][a] = round(b/number_workers, 8)

	return total_data


def evaluate_yield_of_preparation(collection_circuits, partial_iterations, logical_state, conn):
	"""
		logical error 기준 :
			1. checkup after QEC
			2. measure logical data after QEC
	"""
	np.random.seed()  # fork 된 worker 마다 독립적인 난수열 사용
	distribution = collections.defaultdict(lambda: collections.defaultdict(float))
	statistics = collections.defaultdict(lambda: collections.defaultdict(int))

	protocols = {
				"zero": {"preparation": "Prep-Data-Zero",
						  "measurement": "MeasZ"},
				"plus": {"preparation": "Prep-Data-Plus",
						"measurement": "MeasX"}}

	list_dominant_failure = collections.defaultdict(list)
	for error_factor in list_error_rates:
		distribution_data = collections.defaultdict(int)

		# error correction failed
		for time_limit in range(1):
			success = 0

			global_syndrome_error = 0
			dist_checkup = collections.defaultdict(int)
			dist_error_count = collections.defaultdict(int)

			for j in range(partial_iterations):
				stim_object = stim.TableauSimulator()
				
				# preparation of logical data until the checkup value is 0
				trial = 0
				
				while True:
					trial+=1
					stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object,
						collection_circuits.get(protocols[logical_state]["preparation"]).get("system_code"), 
						error_rate=error_factor, 
						# limit_error=1, 
						noise_model=noise_model
					)

					dist_checkup[result.get("checkup0")]+=1

					if result.get("checkup0") == 0: break
				
				statistics[error_factor][trial] += 1

	# perform noisy QEC 
				# steane-method QEC 루틴 호출 (stim object, error_factor, 회로 셋, noise frame)
				# error_factor : 0 for noiseless QEC 
				# 				 error_factor for noisy QEC

				syndrome_error, error_source = perform_steane_QEC(stim_object, error_factor, collection_circuits, noise_frame,
									noise_model=noise_model,
									# limit_error=1,
									qec_iteration=1,
									error_source=error_source)

				global_syndrome_error+=syndrome_error
				dist_error_count[len(error_source)]+=1
	# memory during "time_limit" time
				# for i in range(time_limit*100):
				# 	# memory : Identity
				# 	stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object, 
				# 							collection_circuits.get("Identity").get("system_code"), 
				# 							error_rate=error_factor)
				
				# 	# QEC
				# 	perform_steane_QEC(stim_object, 0, collection_circuits, noise_frame)

	# perform additional noiseless QEC 
				# 추가 QEC : 이전 noisy QEC 에 의해서 생성된 수정 가능한 오류는 실제로는 FT 위반을 일으키지 않으므로, noiseless readout + decoding 으로 수정 가능함
				# 따라서, noiseless QEC 를 시행해서, 수정 가능한 잔여오류를 고치자.
				syndrome_error, error_source = perform_steane_QEC(stim_object, 0, collection_circuits, noise_frame,
									noise_model=noise_model,
									qec_iteration=1,
									error_source=error_source)

	
	# logical measurement : to check the final state in noise free
				stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object,
						collection_circuits.get(protocols[logical_state]["measurement"]).get("system_code"), 
						error_rate=0,
						error_source=error_source,
						noise_frame=noise_frame,
						noise_model=noise_model)

				# logical data 가 parity check condition 만족하는지 확인	
				measured_outcome = list(result.values())
				stability = checkup_stability_steane(list(result.values()))
				
				logical_bit = sum(measured_outcome)%2
				if stability and logical_bit == 0:
					success+=1
				
			average_trials = sum([k*v for k, v in statistics[error_factor].items()]) / partial_iterations

			distribution[time_limit][error_factor] = {"logical_error_rate": 1-float(success/partial_iterations),
													  "fidelity": float(success/partial_iterations),
													  "trials" : average_trials,
													  "success": success,
													  "syndrome_error": float(global_syndrome_error/(2*partial_iterations))}
	conn.send(dict(distribution))




def performance_to_rows(performance):
	'''
		단일 상태의 metrics와 다중 블록의 readout/GHZ 성능을 JSON row로 변환한다.
	'''
	rows = []
	for arch, by_state in performance.items():
		for state, by_size_or_time in by_state.items():
			for size_or_time, by_er in by_size_or_time.items():
				for er, data in by_er.items():
					if state in ("zero", "plus"):
						rows.append({
							"arch": arch, "state": state, "m_time": size_or_time,
							"error_rate": er, "metrics": data,
							})

					elif state in ("ghz_test", "cnot_test", "swap_test"):
						row = {
							"arch": arch, "state": state, "state_size": size_or_time,
							"error_rate": er, "shots": data["shots"],
							# JSON은 tuple 키를 허용하지 않으므로 리스트 값으로 저장한다.
							"readout_distribution": [
								{"parity": list(parity), "count": count}
								for parity, count in sorted(data["parity"].items())
							],
						}
						if "ghz_performance" in data:
							row["ghz_performance"] = dict(data["ghz_performance"])
						rows.append(row)
					else:
						raise ValueError(f"Unknown result type: {state}")

	return rows


if __name__ == "__main__":
	import time
	import argparse

	parser = argparse.ArgumentParser(description="logical circuit simulation")
	parser.add_argument("--arch", type=int, nargs="+", default=[0, 2, 23, 3],
						help="simulate only these architectures (default: 0 2 23 3)")
	parser.add_argument("--simulation-case", nargs="+", default=["state_preparation"],
						choices=["state_preparation", "cnot_test", "swap_test", "ghz_test"],
						help="select simulation case (default: state_preparation, cnot_test, swap_test, ghz_test)")
	parser.add_argument("--circuits-config", default=str(DEFAULT_CIRCUITS_CONFIG),
						help="circuit file configuration JSON (default: logical_circuit_config.json beside this script)")
	parser.add_argument("--workers", type=int, default=10, help="number of local worker processes")
	parser.add_argument("--iterations", type=int, default=1e+4,
						help="iterations run on this node per (arch, state, error rate) (default: 1e+4)")
	parser.add_argument("--nqubits", type=int, nargs="+", default=[2, 3, 4],
						help="select the size of an entangled multi-qubit state (default: 2 3 4)")
	parser.add_argument("--output", default=None,
						help="write per-node partial result (JSON rows) to this path instead of the dated file")

	cli = parser.parse_args()
	start = time.perf_counter()

	try:
		collection_circuits = load_circuit_collection(cli.circuits_config, architectures=cli.arch)
	except (OSError, ValueError) as exc:
		parser.error(str(exc))

	# preparation of logical qubit : 0, 2, 23, 3
	# logical ghz state, swap test: 0, 2, 23
	# performance_to_rows expects architecture -> state/case -> results.
	performance = collections.defaultdict(dict)

	for test_case in cli.simulation_case:
		for arch in cli.arch:
			arch_start = time.perf_counter()
			print("Quantum Chip Architecture : {}".format(arch), flush=True)

			if test_case == "state_preparation":
				# analyze of single qubit logical error rate 
				for state in ["zero", "plus"]:
					# evaluate the yield of preparation
					performance[arch][state] = manage_evaluate_logical_qubit(collection_circuits[arch], state=state, number_workers=cli.workers,
						iterations=cli.iterations)
					print("  arch {} / {} done ({:.1f} sec)".format(arch, state, time.perf_counter()-arch_start), flush=True)
			else:
				performance[arch][test_case] = manage_evaluate_logical_circuit(collection_circuits[arch], 
					target=test_case, number_workers=cli.workers, iterations=cli.iterations,
					nqubits=cli.nqubits)
			
			# print the accumulated results for this architecture
			ic(performance[arch])

	# Save JSON rows to the requested output path.
	if cli.output:
		os.makedirs(os.path.dirname(os.path.abspath(cli.output)), exist_ok=True)
		with open(cli.output, "w") as outfile:
			json.dump({"archs": cli.arch, "workers": cli.workers,
					   "iterations_per_worker": math.ceil(cli.iterations / cli.workers),
					   "elapsed_sec": time.perf_counter()-start,
					   "rows": performance_to_rows(performance)}, outfile, indent=2)
		print("partial result written to {}".format(cli.output))
		print("running time : {} sec".format(time.perf_counter()-start))
		sys.exit(0)

	today = date.today()

	# adjust the file path & name 
	target_file = os.path.join(".", "file_simulation_result-{}-{}.json".format(list(cli.simulation_case), today))
	
	with open(target_file, "w") as outfile:
		json.dump({"rows": performance_to_rows(performance)}, outfile, indent=4)


	end = time.perf_counter()
	print("running time : {} sec".format(end-start))
