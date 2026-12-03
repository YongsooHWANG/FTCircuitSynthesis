
import os
import sys
import copy
import simplejson as json
import collections
from icecream import ic

# 파일 읽고, 이름 보고 qubit size 확인하고, 같은 performance value 에 대해서, 모든 protocol 의 KQ 합산

# note
# 20250331: 입력회로는 Waiting padding 이 제대로 되었음을 확인 (data/anc/checkup 큐비트 기준)


def apply_deferred_preparation(ordered_syscode, initial_mapping):
	"""
		DQP 적용하는 함수
		dummy 큐비트와의 SWAP 은 배제하기 위해서는, 물리 큐비트 인덱스가 아닌, 논리적 큐비트 인덱스를 기준으로 초기화/첫번째 유니타리 연산 등을 결정해야 
	"""
	# list of the qubits prepared in the circuit
	table_qubits = {}
	circuit_depth = len(ordered_syscode.keys())
	qubit_mapping = copy.deepcopy(initial_mapping)
	inverse_mapping = {v: k for k, v in qubit_mapping.items()}
	
	max_time_gap = 0
	# 1. 큐비트 별로 초기화 시간(t_init)과 처음 유니타리 게이트 인가 시간(t_op) 분석
	# 기준은 물리적 큐비트 인덱스가 아닌, 논리적 레이블링
	for k in range(circuit_depth):
		for inst in ordered_syscode[k]:
			tokens = inst.split(" ")

			if tokens[0] in ["Barrier-All", "Barrier"]: continue
			if "Wait" in tokens[0]: continue
			qubits = list(map(int, tokens[1].split(",")))

			if tokens[0] in ["PrepZ", "PrepX"]:
				logical_labelling = inverse_mapping[qubits[0]]
				table_qubits[logical_labelling] = {"initial_mapping": qubits[0], 
												"effective_mapping" : None,
												"t_init": k, "init_type": tokens[0], "inst_init": inst,
												"t_op": None, "inst_op": None}

			elif all(item not in tokens[0] for item in ["Wait", "SWAP"]):
				for qubit in qubits:
					qubit = inverse_mapping[qubit]
					
					if qubit in list(table_qubits.keys()) and table_qubits[qubit].get("t_op") is None:
						table_qubits[qubit]["effective_mapping"] = qubit_mapping[qubit]
						table_qubits[qubit]["t_op"] = k
						table_qubits[qubit]["inst_op"] = inst
						if table_qubits[qubit]["t_op"] - table_qubits[qubit]["t_init"] > max_time_gap:
							max_time_gap = table_qubits[qubit]["t_op"] - table_qubits[qubit]["t_init"]

			elif "Wait" not in tokens[0] and "SWAP" in tokens[0]:
				logical_qubitA = inverse_mapping[qubits[0]]
				logical_qubitB = inverse_mapping[qubits[1]]

				inverse_mapping[qubits[0]], inverse_mapping[qubits[1]] =\
					inverse_mapping[qubits[1]], inverse_mapping[qubits[0]]

				qubit_mapping[logical_qubitA], qubit_mapping[logical_qubitB] =\
					qubit_mapping[logical_qubitB], qubit_mapping[logical_qubitA]

	table_qubit_mapping = {}

	# 회로의 time index 별로, inverse mapping 유지
	inverse_mapping = {v: k for k, v in initial_mapping.items()}
	for k in range(max_time_gap):
		table_qubit_mapping[k] = copy.deepcopy(inverse_mapping)
		for inst in ordered_syscode[k]:
			tokens = inst.split(" ")
			if "Wait" in tokens[0]: continue
			if "SWAP" in tokens[0]: 
				qubits = list(map(int, tokens[1].split(",")))
				inverse_mapping[qubits[0]],inverse_mapping[qubits[1]] =\
					inverse_mapping[qubits[1]],inverse_mapping[qubits[0]]
	
	# 2. 유니타리 게이트 인가시간 - 초기화 시간 > 1 인 큐비트에 대해서 초기화 시간 변경:
	#  	- t_init' = t_op-1
	# 	- t_init ~ t_op-1 사이의 wait 삭제
	inverse_mapping = {v: k for k, v in initial_mapping.items()}

	# k : logical labelling of the qubit
	for k, v in table_qubits.items():
		t_init = v.get("t_init")
		t_op = v.get("t_op")
		init_type = v.get("init_type")

		if t_op - t_init > 1:
			inst_preparation = v.get("inst_init")
			
			try:
				# t_init 에서 preparation 연산 삭제
				ordered_syscode[t_init].remove(inst_preparation)

				# t_init+1 ~ t_op-1 사이에 해당 큐비트에 대한 Wait 삭
				for j in range(t_init+1, t_op):
					for op in ordered_syscode[j]:
						tokens = op.split(" ")
						# Wait 또는 큐비트 k 가 연루된 SWAP 연산 삭제
						if "Waiting" in tokens[0]:
							if table_qubit_mapping[j][int(tokens[1])] == k:
								ordered_syscode[j].remove(op)
						
						elif "SWAP" in tokens[0]:
							qubits = list(map(int, tokens[1].split(",")))
							if table_qubit_mapping[j][qubits[0]] == k or\
								table_qubit_mapping[j][qubits[1]] == k:
								ordered_syscode[j].remove(op)
			except:
				raise Exception("error : inst {} is not in the list".format(inst_preparation))

			else:
				# t_op-1 에 preparation 연산 추가
				# inst_preparation : PrepZ(X) physical qubit
				# 추가할 때, 큐비트 위치 수정 필요
				updated_inst_preparation = "{} {}".format(v.get("init_type"), v.get("effective_mapping"))
				ordered_syscode[t_op-1].append(updated_inst_preparation)

				# 4. Waiting 시간 기준 업데이트
				for idx, item in enumerate(ordered_syscode[t_op-1]):
					if "Waiting" in item:
						tokens = item.split(" ")
						op_type = "-".join(tokens[0].split("-")[:-1])
						replacement = item.replace(op_type, init_type)
						ordered_syscode[t_op-1][idx] = replacement
	
	inverse_target_qubit_mapping = {}

	for k, v in table_qubits.items(): 
		inverse_target_qubit_mapping[v.get("effective_mapping")] = k

	index_dummy_effective = 0
	for i in range(len(initial_mapping.keys())):
		if inverse_target_qubit_mapping.get(i) == None:
			inverse_target_qubit_mapping[i] = "dummy{}".format(index_dummy_effective)
			index_dummy_effective+=1

	target_qubit_mapping = {v:k for k, v in inverse_target_qubit_mapping.items()}

	inverse_mapping = copy.deepcopy(inverse_target_qubit_mapping)

	for k in range(circuit_depth):
		for inst in ordered_syscode[k]:
			tokens = inst.split(" ")
			if "Waiting" in tokens[0]: continue
			if "SWAP" in tokens[0]:
				qubits = list(map(int, tokens[1].split(",")))
				inverse_mapping[qubits[0]],inverse_mapping[qubits[1]] =\
					inverse_mapping[qubits[1]],inverse_mapping[qubits[0]]

	final_mapping = {v:k for k, v in inverse_mapping.items()}

	return ordered_syscode, target_qubit_mapping, final_mapping
		

# 첫번째 양자 연산은 SWAP 포함함 : 현재 버전
# 궁극적으로는 SWAP을 제외한 유니타리 연산
def apply_deferred_preparation2(ordered_syscode):
	
	# list of the qubits prepared in the circuit
	table_qubits = {}

	circuit_depth = len(ordered_syscode.keys())

	# QASM을 읽으면서, 큐빗이 초기화 된 시간과 처음 연산이 인가된 시간을 기록
	for k in range(circuit_depth):
		for v in ordered_syscode[k]:
			tokens = v.split(" ")
			
			if tokens[0] in ["Barrier-All", "Barrier"]: continue
			qubits = list(map(int, tokens[1].split(",")))

			# 큐빗이 초기화 되면, 초기화 된 시간 등록
			if tokens[0] in ["PrepZ", "PrepX"]:
				qubit = qubits[0]
				table_qubits[qubit] = {"init": k, "init_type": tokens[0], "op": None, "inst": v}

			# 초기화 되고, 하지만, 게이트 처음 인가 시간이 등록이 안된 큐빗에 대해서.. 
			# 게이트 최초 인가 시간 등록
			elif "Waiting" not in tokens[0]:
				for qubit in qubits:
					if qubit in list(table_qubits.keys()) and table_qubits[qubit].get("op") is None:
						table_qubits[qubit]["op"] = k

	# 큐비트 리스트에 대해서, 순회하면서...
	# 큐비트의 초기화 시간과 op 시간 비교
	# 만약, op 시간이 초기화 시간보다 1보다 크면.. 
	# 큐비트의 초기화를 op 시간 바로 직전으로 이동..
	# 이 과정에서 큐비트 대기는 모두 삭제

	for k, v in list(table_qubits.items()):
		prep_time = v.get("init")
		op_time = v.get("op")
		prep_type = v.get("init_type")

		if op_time - prep_time > 1:
			# 처리할 instruction format
			prep_inst = v.get("inst")
			try:
				# 1. 기존 init_time 에서 삭제하고, op_time - 1 에 삽입
				ordered_syscode[prep_time].remove(prep_inst)

				# 2. init_time+1 ~ op_time-1 사이에 waiting 삭제
				for j in range(prep_time+1, op_time):
					for v in ordered_syscode[j]:
						tokens = v.split(" ")
						if "Waiting" in tokens[0] and int(tokens[1]) == k:
							ordered_syscode[j].remove(v)

			except:
				raise Exception("error in stage 1")

			else: 
				# 3. preparation 연산 이동
				ordered_syscode[op_time-1].append(prep_inst)

				# 4. Waiting 시간 기준 업데이트
				for idx, item in enumerate(ordered_syscode[op_time-1]):
					if "Waiting" in item:
						tokens = item.split(" ")
						op_type = "-".join(tokens[0].split("-")[:-1])
						replacement = item.replace(op_type, prep_type)
						ordered_syscode[op_time-1][idx] = replacement

	return ordered_syscode


def read_data(source_dir, target_dir):

	list_file_data = [file for file in os.listdir(source_dir) 
						if os.path.isfile(os.path.join(source_dir, file)) and\
							".DS_Store" not in file]
	
	collection_data = collections.defaultdict(dict)
	
	for file_name in list_file_data:
		if "DQP" in file_name: continue

		file = os.path.join(source_dir, file_name)
		raw_data = open(file).read()
		data = json.loads(raw_data)
		data = data.get("circuit")

		# 경우에 따라, 아래 명령이 필요할 수도 있음
		circuit_mapping_result = data.get("result")
		
		circuit_system_code = circuit_mapping_result.get("system_code")
		circuit = {int(k) : v for k, v in circuit_system_code.get("circuit").items()}
		
		initial_mapping = circuit_system_code.get("initial_mapping")

		previous_locations = data["result"]["analysis"]["Locations"]

		# transformed_circuit, updated_initial_mapping, updated_final_mapping = apply_deferred_preparation(circuit, initial_mapping)
		# data["result"]["system_code"] = {"circuit": transformed_circuit,
		# 								"initial_mapping": updated_initial_mapping,
		# 								"final_mapping": updated_final_mapping}
		
		transformed_circuit = apply_deferred_preparation2(circuit)
		data["result"]["system_code"]["circuit"]: transformed_circuit
		# update circuit data : circuit_depth, locations
		data["result"]["analysis"]["Circuit Depth"] = len(transformed_circuit.keys())
		data["result"]["analysis"]["Locations"] = sum(len(v) for v in transformed_circuit.values())
		data["result"]["analysis"]["KQ"] = data["result"]["analysis"]["Circuit Depth"] * data["result"]["analysis"]["Qubit"]["Qubit"]
		
		new_locations = data["result"]["analysis"]["Locations"]	
		transformed_file = os.path.join(target_dir, "DQP-{}".format(file_name))
		
		with open(transformed_file, "w") as outfile:
			json.dump(data, outfile, sort_keys=True, indent=4, separators=(',', ':'))

		if previous_locations - new_locations > 0:
			ic(file)
			ic("{} locations are reduced".format(previous_locations - new_locations))


def executeDQP(circuit_data):
	# ic(circuit_data)
	# OPTIMIZATION: 각 worker에서 전체 회로를 포맷/출력하는 디버그 비용 생략.

	previous_locations = circuit_data["performance"]

	transformed_circuit = apply_deferred_preparation2(circuit_data["circuit"])
	transformed_circuit_location = sum(len(v) for v in transformed_circuit.values())

	location_reduction = previous_locations - transformed_circuit_location
	print("DQP: {} locations are reduced". format(location_reduction), flush=True)

	# DQP version 2 에서는 initial_mapping 에도 변화가 있을 예정
	return {"circuit": transformed_circuit, 
			"performance": transformed_circuit_location, 
			"initial_mapping": circuit_data["initial_mapping"],
			"final_mapping": circuit_data["final_mapping"]}



if __name__ == "__main__":
	# steane code:
	# for arch in ["2", "23", "3"]:
	# 	source_dir = os.path.join("steane_advanced", "arch-{}".format(arch))
	# 	target_dir = os.path.join("steane_advanced", "DQP-arch-{}".format(arch))

	# 	read_data(source_dir, target_dir)

	# # steane code:
	# for arch in ["2", "23"]:
	# 	source_dir = os.path.join("golay_advanced", "arch-{}".format(arch))
	# 	target_dir = os.path.join("golay_advanced", "DQP-arch-{}".format(arch))

	# 	read_data(source_dir, target_dir)

	# for arch in ["2"]:
	# 	source_dir = os.path.join("15qubit_code_circuits", "arch-{}".format(arch))
	# 	target_dir = os.path.join("15qubit_code_circuits", "DQP-arch-{}".format(arch))

	# 	read_data(source_dir, target_dir)
	# 

	# source_dir = os.path.join("steane_code_patent", "2026-03-20")
	# source_dir = "paper_revision"

	source_dir = "paper_revision/new_golay_code"
	target_dir = "paper_revision/new_golay_code_dqp"

	read_data(source_dir, source_dir)
