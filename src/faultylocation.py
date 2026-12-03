
# library to find all the faulty locations and return the full circuit including waiting..

import os
import sys
import copy
import simplejson as json
import collections
import globalVariable as g
from icecream import ic

sys.path.insert(0, "..")
sys.path.insert(0, "../library")
sys.path.insert(0, "../support")
sys.path.insert(0, "../DB-Jobs")

# gate 의 구동 시간(예측) 에 따른 순위
# concatenation level에 따라서 시간이 결정됨
# 일단 level 1 에서는 2-큐빗 게이트 동직 시간이 동일하다고 가정함
gate_length = {
				# horizontal direction
				"hh-CNOT": 2, "hh-CZ": 2, "hh-CY": 2, "hh-SWAP": 2, "hhCNOT" : 2, 
				# vertical direction
				"vv-CNOT": 2, "vv-CZ": 2, "vv-CY": 2, "vv-SWAP": 2, "vvCNOT" : 2,
				# in 3D, horizontal and lengthy or horizontal and width
				"hl-CNOT": 2, "hw-CNOT" : 2, 
				"hl-CZ": 2, "hw-CZ" : 2,
				"hl-CY": 2, "hw-CY" : 2, "hl-SWAP": 2, "hw-SWAP": 2,
				# in 2D triangular, 45 degree or 135 degree
				"d1-CNOT": 2, "d2-CNOT": 2, 
				"d1-CZ": 2, "d2-CZ": 2, 
				"d1-CY": 2, "d2-CY": 2, "d1-SWAP": 2, "d2-SWAP": 2, 
				"oo-CNOT": 2, "oo-SWAP": 2, 
				"oo-CZ": 2, "oo-CY": 2, "oo-SWAP": 2, 	
				g.str_gate_cnot: 2, g.str_gate_cz: 2, g.str_gate_cy: 2, 
				g.str_gate_swap: 2, 
				g.str_gate_measx: 3, g.str_gate_measz: 3, 
				g.str_gate_prepx: 3, g.str_gate_prepz: 3,
				g.str_gate_h: 1, g.str_gate_s: 1, g.str_gate_t: 1, g.str_gate_tdag : 1,
				g.str_barrier_all: 0, g.str_barrier: 0}
				
list_preparation = [g.str_gate_prepz, g.str_gate_prepx]
list_measurement = [g.str_gate_measz, g.str_gate_measx]


def get_full_circuit(circuit, qubit_mapping):

	inverse_mapping = {v: k for k, v in qubit_mapping.items()}

	full_circuit = collections.defaultdict(list)

	# 모니터링 대상 큐빗 : list of logical qubits
	# 우선, data 큐빗은 강제로.. 모두 모니터링 된다.
	list_monitoring_qubits = [k for k in qubit_mapping.keys() if "data" in k]
	qubit_usage_status = {k: True if "data" in k else False for k in qubit_mapping.keys()}

	circuit_depth = len(circuit.keys())
	
	# waiting 은 information 큐빗을 기준으로 지정함
	for time_idx in range(circuit_depth):
		list_instructions = circuit[time_idx]
		# 각 타임 인덱스별로 큐빗들 확인 후에.. 
		# information 큐빗에 연산이 인가되지 않은 경우.. waiting 추가
		# non-information 큐빗에는 waiting 추가 하지 않음
		full_circuit[time_idx] = list_instructions
		# 기존에 information 큐빗 리스트 확보
		# 이 리스트에 포함된 큐빗들 중에.. 연산이 인가되지 않은 큐빗 확인
# 		list_working_qubits = [k for k in qubit_mapping.keys() if "data" in k]
		list_working_qubits = []
		# 일단, 현재 time step 에 게이트 인가된 큐빗들 모두 정리한 다음..
		# 이후에... information 큐빗 목록과 비교..
	
		list_measured_qubits = []
		list_qubits2swap = []

		max_gate_duration = 0
		current_lengthy_gate = None

		for inst in list_instructions:
			# ic(inst)
			gate, *arguments = inst.split(" ")

			# 현재 타임 사이클에서 가장 긴 게이트 찾기 위해서..
			if max_gate_duration < gate_length[gate]:
				current_lengthy_gate = gate
				max_gate_duration = gate_length[gate]

			# preparation 경우 
			# 프로토콜 상에서 preparation 하는 것으로.. 큐빗의 label 또는 타입을 확인할 필요는 없음
			# 일단 큐빗의 사용상태를 True 해주고, 모니터링 큐빗에 추가해줌
			if gate in list_preparation:
				physical_qubit = int(arguments[0])
				logical_qubit = inverse_mapping[physical_qubit]
				qubit_usage_status[logical_qubit] = True

				list_monitoring_qubits.append(logical_qubit)
				list_working_qubits.append(logical_qubit)


			# measure 큐빗은.. 어쨌든 이번 회차에서 MeasZ 수행해야 하니까.. list_measured_qubit 에 추가해둔 다음..
			# 마지막에.. 일괄로.. 모니터링 큐빗에서 빼줌
			elif gate in list_measurement: 	
				physical_qubit = int(arguments[0])
				logical_qubit = inverse_mapping[physical_qubit]
				qubit_usage_status[logical_qubit] = False

				list_monitoring_qubits.append(logical_qubit)
				list_measured_qubits.append(physical_qubit)
				list_working_qubits.append(logical_qubit)
				
			# 유니타리에서는 working 큐빗에 추가..
			# 2-큐빗 게이트에서는, 특히 SWAP의 경우 dummy 큐빗과 data 큐빗 사이에 인가될 수 있으니까..
			# 게이트가 인가되는 큐빗의 종류 확인해야 함
			elif any(item in gate for item in [g.str_gate_cnot, g.str_gate_cz, g.str_gate_cy]):
				physical_qubit1, physical_qubit2 = map(int, arguments[0].split(","))
				
				logical_qubit1 = inverse_mapping[physical_qubit1]
				logical_qubit2 = inverse_mapping[physical_qubit2]

				list_monitoring_qubits.append(logical_qubit1)
				list_monitoring_qubits.append(logical_qubit2)
				
				list_working_qubits.append(logical_qubit1)
				list_working_qubits.append(logical_qubit2)


			elif g.str_gate_swap in gate:
				physical_qubit1, physical_qubit2 = map(int, arguments[0].split(","))

				logical_qubit1 = inverse_mapping[physical_qubit1]
				logical_qubit2 = inverse_mapping[physical_qubit2]

				# 어차피 큐빗의 사용 상태로 현재 큐빗이 information 큐빗임이 확인 됨
				if qubit_usage_status[logical_qubit1]:
					list_monitoring_qubits.append(logical_qubit1)
					list_working_qubits.append(logical_qubit1)
					
				if qubit_usage_status[logical_qubit2]:
					list_monitoring_qubits.append(logical_qubit2)
					list_working_qubits.append(logical_qubit2)

				# 나중에 swap 하기 위해서... 
				list_qubits2swap.append((physical_qubit1, physical_qubit2))

			elif gate in [g.str_gate_h, g.str_gate_s, g.str_gate_t, g.str_gate_tdag]:
				physical_qubit = int(arguments[0])
				logical_qubit = inverse_mapping[physical_qubit]
				list_monitoring_qubits.append(logical_qubit)
				list_working_qubits.append(logical_qubit)
				
			# 그외 Barrier 는 본 과정에 아무런 영향을 끼치지 않으므로.. 무시

		# data 큐빗 
		list_monitoring_qubits = list(set(list_monitoring_qubits))
		list_working_qubits = list(set(list_working_qubits))
		
		# 위에서 찾은 lengthy 게이트 기준으로 waiting 걸기..
# 		activated qubits 에서 working qubits 빼주기... 
		count_idle_qubit = 0
		list_idle_qubits = []
		for qubit in list_monitoring_qubits:
			if qubit not in list_working_qubits:
				list_idle_qubits.append(qubit_mapping[qubit])
				full_circuit[time_idx].append("{}-Wait {}".format(
					current_lengthy_gate, qubit_mapping[qubit]))

				count_idle_qubit+=1
		
		list_activated_qubits = [k for k, v in qubit_usage_status.items() if v]
		# ic(list_activated_qubits, list_monitoring_qubits, list_working_qubits)
		# ic(time_idx, list_idle_qubits)
# 		ic(list_monitoring_qubits, list_working_qubits, count_idle_qubit)
		if len(list_monitoring_qubits) - len(list_working_qubits) != count_idle_qubit:
			raise Exception("stop here")

		# 다 끝난 다음에 list_monitoring 큐빗에서 measured 큐빗 빼줘야 함
		for qubit in list_measured_qubits:
			logical_qubit = inverse_mapping[qubit]
			list_monitoring_qubits.remove(logical_qubit)

		# 큐빗 swap..
		for qubit_pair in list_qubits2swap:
			logical_qubit1 = inverse_mapping[qubit_pair[0]]
			logical_qubit2 = inverse_mapping[qubit_pair[1]]

			qubit_mapping[logical_qubit1], qubit_mapping[logical_qubit2] =\
				qubit_mapping[logical_qubit2], qubit_mapping[logical_qubit1]

			inverse_mapping[qubit_pair[0]], inverse_mapping[qubit_pair[1]] =\
				inverse_mapping[qubit_pair[1]], inverse_mapping[qubit_pair[0]]

	return full_circuit



if __name__ == "__main__":
	file = "system_code_stabilizer_measure_steane_k=1_file_qchip_6x7.syscode"
	# import ftcheckup
	# directory = "."
	# path = os.path.join(directory, file)
	# raw_json = open(path).read()
	# raw_system_code = json.loads(raw_json)
	
	# systemcode = raw_system_code.get("result").get("system_code")
	# circuit = systemcode.get("circuit")

	# systemcode["circuit"] = {int(k): v for k, v in circuit.items()}

	# ftcheckup.display_qubit_movements(systemcode, {"width": 7, "height": 6})
	full_circuit = append_wait(file)
	locations = count_location(full_circuit)
	total_locations = sum(locations.values())
	ic(locations, total_locations)
