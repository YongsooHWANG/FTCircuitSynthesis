
import collections
import re
import copy
from pprint import pprint
from icecream import ic
import error
import globalVariable as g
import itertools
from math import *

get_bigger = lambda a, b: a if a>b else b

parser = re.compile(r"[\{a-zA-Z0-9_.*\-+/->\}]+")

list_two_qubit_gates = [g.str_gate_cnot, g.str_gate_cz, g.str_gate_cy, g.str_gate_cx]
list_two_qubit_rotations = [g.str_gate_cphase, g.str_gate_rzz]
list_one_qubit_fixed = [g.str_gate_h, g.str_gate_x, g.str_gate_y, g.str_gate_z, g.str_gate_sx, g.str_gate_s, 
					g.str_gate_prepz, g.str_gate_prepx, g.str_gate_t, g.str_gate_tdag]
list_one_qubit_rotations = [g.str_gate_rz, g.str_gate_rx, g.str_gate_ry, g.str_gate_phase, g.str_gate_u, g.str_gate_r]
list_measurement = [g.str_gate_measz, g.str_gate_measx]
list_preparation = [g.str_gate_prepz, g.str_gate_prepx]
list_register = ["Qubit", "Cbit"]


def get_last_int(s):
	m = re.search(r"\d+$", s)
	if m is None: 
		return None
	return int(m.group())


def cancel_redundancy(syscode):
	"""
		function to cancel out the redundant quantum gates in time order

		args:
			syscode in list
	"""

	table = collections.defaultdict(list)

	for idx, inst in enumerate(syscode):
		# 2-qubit gate : typeA (control, target 큐빗 명시가 중요한 게이트)
		gate = inst[0]

		# CNOT, CZ, CY
		if any(item in gate for item in list_two_qubit_gates):
			if len(table[inst[1]]) and len(table[inst[2]]):
				# 새로운 명령과 이전 명령 비교
				last_instA = table[inst[1]][-1]
				last_instB = table[inst[2]][-1]

				conditionA = (last_instA["gate"] == gate) and (last_instA["qubits"] == inst[1:])
				conditionB = (last_instB["gate"] == gate) and (last_instB["qubits"] == inst[1:])

				# 동일하면 이전 것 팝하고, 새로운 것은 무시
				if conditionA and conditionB:
					table[inst[1]].pop()
					table[inst[2]].pop()

				# 다르면: 새로운 것
				else:
					table[inst[1]].append({"gate": gate, "qubits": inst[1:], "idx": idx})
					table[inst[2]].append({"gate": gate, "qubits": inst[1:], "idx": idx})

			# 아직 리스트에 아무것도 없으면, 추가
			else:
				table[inst[1]].append({"gate": gate, "qubits": inst[1:], "idx": idx})
				table[inst[2]].append({"gate": gate, "qubits": inst[1:], "idx": idx})


		elif g.str_gate_swap in gate:
			# 큐비트에 인가된 연산이 있는 경우
			if len(table[inst[1]]) and len(table[inst[2]]):
				# 큐비트 별로 마지막 연산
				last_instA = table[inst[1]][-1]
				last_instB = table[inst[2]][-1]

				flag_last_inst_barrier_A = False
				flag_last_inst_barrier_B = False

				# 큐비트 A 의 마지막 연산이 barrier 이고, barrier 이전에도 다른 연산이 인가된 경우 : 마지막 연산 업데이트
				if last_instA["gate"] in [g.str_barrier, g.str_barrier_all] and len(table[inst[1]])>1:
					last_instA = table[inst[1]][-2]
					flag_last_inst_barrier_A = True

				# 큐비트 B 의 마지막 연산이 barrier 이고, barrier 이전에도 다른 연산이 인가된 경우 : 마지막 연산 업데이트
				if last_instB["gate"] in [g.str_barrier, g.str_barrier_all] and len(table[inst[2]])>1:
					last_instB = table[inst[2]][-2]
					flag_last_inst_barrier_B = True

				# conditionA: 큐비트 A 에 대해서, 이전의 게이트와 지금 게이트가 동일하고, 각각의 게이트가 동작하는 큐비트가 동일한지 여부
				# conditionB: 큐비트 B 에 대해서, 이전의 게이트와 지금 게이트가 동일하고, 각각의 게이트가 동작하는 큐비트가 동일한지 여부
				conditionA = (last_instA["gate"] == gate) and (set(last_instA["qubits"]) == set(inst[1:]))
				conditionB = (last_instB["gate"] == gate) and (set(last_instB["qubits"]) == set(inst[1:]))

				# 두 조건이 모두 만족하면: 
				if conditionA and conditionB:
					if flag_last_inst_barrier_A:
						del table[inst[1]][-2]
					else:
						table[inst[1]].pop()

					if flag_last_inst_barrier_B:
						del table[inst[2]][-2]
					else:
						table[inst[2]].pop()

				else:
					table[inst[1]].append({"gate": gate, "qubits": inst[1:], "idx": idx})
					table[inst[2]].append({"gate": gate, "qubits": inst[1:], "idx": idx})

			# 큐비트에 인가된 연산이 없는 경우
			else:
				table[inst[1]].append({"gate": gate, "qubits": inst[1:], "idx": idx})
				table[inst[2]].append({"gate": gate, "qubits": inst[1:], "idx": idx})

		# barrier-All:
		elif gate == g.str_barrier_all:
			for qubit in table.keys():
				table[qubit].append({"gate": g.str_barrier_all, "idx": idx})

		# selective barrier : 
		elif gate == g.str_barrier:
			list_qubits = inst[1]
			for qubit in list_qubits:
				table[qubit].append({"gate": g.str_barrier, "qubits": list_qubits, "idx": idx})

		elif gate in list_measurement:
			# 동일한 큐빗을 측정해서 다른 cbit 에 넣는 경우가 생길 수 있음
			# 따라서 큐빗과 cbit 이 모두 동일해야 동일한 operation 에 해당함
			if len(table[inst[1]]):
				last_inst = table[inst[1]][-1]
				if (last_inst["gate"] == gate) and (last_inst["qubits"] == inst[1]) and\
					last_inst["cbits"] == inst[2]:
					table[inst[1]].pop()

				else:
					table[inst[1]].append({"gate": gate, "qubits": [inst[1]], "cbits": [inst[2]], "idx": idx})

		elif gate in list_one_qubit_fixed:
			# 새로운 명령과 이전 명령 비교
			if len(table[inst[1]]):
				last_inst = table[inst[1]][-1]

				# 동일하면
				if (last_inst["gate"] == gate) and (last_inst["qubits"] == inst[1:]):
					table[inst[1]].pop()

				# 다르면
				else:
					table[inst[1]].append({"gate": gate, "qubits": [inst[1]], "idx": idx})	

			else:
				table[inst[1]].append({"gate": gate, "qubits": [inst[1]], "idx": idx})

		elif gate in list_register: 
			continue

		# 1-qubit gate
		elif gate in list_one_qubit_rotations:
			if len(table[inst[2]]):
				last_inst = table[inst[2]][-1]

				# Rz 게이트가 연속되면, angle 확인 후, 앞선 게이트의 angle 값을 변경
				if (last_inst["gate"] == gate) and (last_inst["qubits"] == inst[2:]):
					new_angle = float(eval(last_inst["angle"])) + float(eval(inst[1]))
					table[inst[2]][-1]["angle"] = str(new_angle)

				else:
					table[inst[2]].append({"gate": gate, "qubits": [inst[2]], "idx": idx, "angle": inst[1]})
			else:
				table[inst[2]].append({"gate": gate, "qubits": [inst[2]], "idx": idx, "angle": inst[1]})
		
		elif gate == g.str_gate_u:
			if len(table[inst[2]]):
				last_inst = table[inst[2]][-1]
				if last_inst["gate"] == gate and last_inst["qubits"] == inst[2:]:
					new_angle = {}

					for axis in ["x", "z", "y"]:
						new_angle[axis] = float(eval(str(last_inst["angle"][axis]))) + float(eval(str(inst[1][axis])))
					table[inst[2]][-1]["angle"] = new_angle
				else:
					table[inst[2]].append({"gate": gate, "qubits": [inst[2]], "angle": inst[1], "idx": idx})	
			else:
				table[inst[2]].append({"gate": gate, "qubits": [inst[2]], "angle": inst[1], "idx": idx})

		elif gate in list_two_qubit_rotations:
			if len(table[inst[2]]) and len(table[inst[3]]):
				last_instA = table[inst[2]][-1]
				last_instB = table[inst[3]][-1]

				conditionA = (last_instA["gate"] == gate) and (last_instA["qubits"] == inst[2:])
				conditionB = (last_instB["gate"] == gate) and (last_instB["qubits"] == inst[2:])

				# 동일하면
				if conditionA and conditionB:
					# 이전 연산의 angle 조정
					new_angle = float(eval(last_instA["angle"])) + float(eval(inst[1]))
					table[inst[2]][-1]["angle"] = str(new_angle)
					table[inst[3]][-1]["angle"] = str(new_angle)

				# 다르면
				else:
					table[inst[2]].append({"gate": gate, "angle": inst[1], "qubits": inst[2:], "idx": idx})
					table[inst[3]].append({"gate": gate, "angle": inst[1], "qubits": inst[2:], "idx": idx})

			else:
				table[inst[2]].append({"gate": gate, "angle": inst[1], "qubits": inst[2:], "idx": idx})
				table[inst[3]].append({"gate": gate, "angle": inst[1], "qubits": inst[2:], "idx": idx})

		else:
			raise Exception("Error Happened : {}".format(inst))

	temp_syscode = {}
	for v_list in list(table.values()):
		for v in v_list:
			temp_syscode[v["idx"]] = v
	
	sorted_index = sorted(temp_syscode.keys())

	post_processed_syscode = []
	for k in sorted_index:
		v = temp_syscode[k]
		gate = v["gate"]

		if any(item in gate for item in list_two_qubit_gates):
			post_processed_syscode.append([gate, v["qubits"][0], v["qubits"][1]])

		elif g.str_gate_swap in gate:
			post_processed_syscode.append([gate, v["qubits"][0], v["qubits"][1]])
		
		elif gate in list_measurement:
			post_processed_syscode.append([gate, v["qubits"][0], v["cbits"][0]])

		elif gate in list_one_qubit_fixed:
			post_processed_syscode.append([gate, v["qubits"][0]])

		# barrier-all
		elif gate == g.str_barrier_all:
			post_processed_syscode.append([gate])
			
		# selective barrier
		elif gate == g.str_barrier:
			post_processed_syscode.append([gate, v["qubits"]])

		elif gate in list_two_qubit_rotations:
			post_processed_syscode.append([gate, v["angle"], v["qubits"][0], v["qubits"][1]])
			 
		elif gate in list_one_qubit_rotations:
			post_processed_syscode.append([gate, v["angle"], v["qubits"][0]])

		else:
			raise Exception("Error Happened : {}".format(v))

	return post_processed_syscode	


def transform_ordered_syscode(syscode, **kwargs):
	'''
		개별 게이트의 circuit index를 분석하고, 시간순으로 정리된 회로를 생성 리턴하는 함
	'''
	
	time_index = collections.defaultdict(int)
	ordered_syscode = collections.defaultdict(list)
	
	algorithm_qubits = kwargs.get("algorithm_qubits")
	qchip_data = kwargs.get("qchip_data")
	delayed_preparation = kwargs.get("delayed_preparation")
	
	multi_module_qchip = kwargs.get("multi_module_qchip", False)
	# if multi_module_qchip is None: multi_module_qchip = False

	if multi_module_qchip:
		# number_qubits = computing qubits + ebits
		number_computing_qubits = len(qchip_data.get("qubit_connectivity"))
		number_ebits = sum(len(ebits) for ebits in qchip_data.get("ebits").values())

		number_qubits = number_ebits + number_computing_qubits
		qubit_indices = list(qchip_data.get("qubit_connectivity").keys())
		for ebits in qchip_data.get("ebits").values():
			qubit_indices.extend(ebits)
	
	else:
		# number_qubits
		if qchip_data is not None:
			qchip_dimension = qchip_data.get("dimension")
			try:
				number_qubits = qchip_dimension["height"] * qchip_dimension["width"] * qchip_dimension["length"]

			except Exception as e:
				number_qubits = len(qchip_data["qubit_connectivity"].keys())
		else:
			number_qubits = kwargs.get("number_qubits")

	list_two_qubit_gates.append(g.str_gate_swap)

	# normal single-module quantum circuit
	# instruction format : [gate, args, qubits]
	if not multi_module_qchip:
		for inst in syscode:
			flag_barrier = False
			if any(item in inst[0] for item in list_two_qubit_gates):
				ctrl, trgt = map(int, inst[1:])

				applying_index = max(time_index[ctrl], time_index[trgt])
				time_index[ctrl] = time_index[trgt] = applying_index+1
				list_command = "{} {},{}".format(inst[0], ctrl, trgt)

			elif inst[0] in list_two_qubit_rotations:
				ctrl, trgt = map(int, inst[2:])

				applying_index = max(time_index[ctrl], time_index[trgt])
				time_index[ctrl] = time_index[trgt] = applying_index+1
				list_command = "{}({}) {},{}".format(inst[0], inst[1], ctrl, trgt)
			
			elif inst[0] in list_register: continue
				
			else: 
				if inst[0] in list_one_qubit_rotations:
					angle, qubit = inst[1:]
					qubit = int(qubit)
					list_command = "{}({}) {}".format(inst[0], angle, qubit)
					applying_index = time_index[qubit]
					time_index[qubit] += 1
				
				elif inst[0] == g.str_gate_u:
					*angle, qubit = inst[1:]
					qubit = int(qubit)
					if len(angle) == 1 and isinstance(angle[0], dict):
						list_command = "{}({},{},{}) {}".format(inst[0], angle[0].get("x"), angle[0].get("y"), angle[0].get("z"), qubit)
					elif len(angle) == 3:
						list_command = "{}({},{},{}) {}".format(inst[0], angle[0], angle[1], angle[2], qubit)
					
					applying_index = time_index[qubit]
					time_index[qubit] += 1
				
				elif inst[0] in list_measurement:
					qubit, cbit = inst[1:]
					qubit = int(qubit)
					list_command = " ".join([inst[0], str(qubit), "->", str(cbit)])
					
					applying_index = time_index[qubit]
					time_index[qubit] += 1
			
				elif inst[0] == g.str_barrier_all:
					flag_barrier = True
					list_command = g.str_barrier_all
					
					if not len(time_index): applying_index = 0
					else:
						applying_index = max(list(time_index.values()))

					if qchip_data is not None:
						for qubit in range(number_qubits):
						# for qubit in qchip_data.get("qubit_connectivity").keys():
							time_index[qubit] = applying_index
					else:			
						for qubit in time_index.keys():
							time_index[qubit] = applying_index

				elif inst[0] == g.str_barrier:
					flag_barrier = True
					list_command = "{} {}".format(g.str_barrier, inst[1])
					applying_index = max(time_index[int(qubit)] for qubit in inst[1])

					for qubit in inst[1]: 
						time_index[qubit] = applying_index

				elif inst[0] in list_one_qubit_fixed:
					qubit = int(inst[1])
					list_command = "{} {}".format(inst[0], qubit)
					applying_index = time_index[qubit]
					time_index[qubit] += 1

				elif inst[0] in ["Qubit"]:
					if len(inst[1:]) == 2:
						qubit, size = inst[1:]
						list_command = "{} {} {}".format(inst[0], qubit, size)
					else:
						qubit = int(inst[1])
						list_command = "{} {}".format(inst[0], qubit)

				else:
					raise Exception("Error Happened : {}".format(inst))

			if flag_barrier: applying_index -= 1

			ordered_syscode[applying_index].append(list_command)

		if delayed_preparation:
			return apply_delayed_preparation(ordered_syscode)
		else:
			return ordered_syscode
	
	# multi-module quantum circuit
	# instruction format : [0/1, gate, args, qubits]
	# 0 : local operation
	# 1 : inter-module operation
	else:
		flag_inter_module_command_insert = False
		for inst in syscode:
			flag_barrier = False
			
			# normal instructions
			if inst[0] == 0:
				if any(item in inst[1] for item in list_two_qubit_gates):
					ctrl, trgt = map(int, inst[-2:])

					applying_index = max(time_index[ctrl], time_index[trgt])
					time_index[ctrl] = time_index[trgt] = applying_index+1
					list_command = "{} {},{}".format(inst[1], ctrl, trgt)

				elif inst[1] in list_two_qubit_rotations:
					ctrl, trgt = map(int, inst[-2:])

					applying_index = max(time_index[ctrl], time_index[trgt])
					time_index[ctrl] = time_index[trgt] = applying_index+1
					list_command = "{}({}) {},{}".format(inst[1], inst[2], ctrl, trgt)
				
				elif inst[1] in list_register: continue
					
				else: 
					if inst[1] in list_one_qubit_rotations:
						angle, qubit = inst[2:]
						qubit = int(qubit)
						list_command = "{}({}) {}".format(inst[1], angle, qubit)
						applying_index = time_index[qubit]
						time_index[qubit] += 1
					
					elif inst[0] == g.str_gate_u:
						*angle, qubit = inst[2:]
						qubit = int(qubit)
						if len(angle) == 1 and isinstance(angle[0], dict):
							list_command = "{}({},{},{}) {}".format(inst[1], angle[0].get("x"), angle[0].get("y"), angle[0].get("z"), qubit)
						elif len(angle) == 3:
							list_command = "{}({},{},{}) {}".format(inst[1], angle[0], angle[1], angle[2], qubit)
						
						applying_index = time_index[qubit]
						time_index[qubit] += 1
					
					elif inst[1] in list_measurement:
						qubit, cbit = inst[2:]
						qubit = int(qubit)
						list_command = " ".join([inst[1], str(qubit), "->", str(cbit)])
						
						applying_index = time_index[qubit]
						time_index[qubit] += 1
				
					elif inst[1] == g.str_barrier_all:
						flag_barrier = True
						list_command = g.str_barrier_all
						
						if not len(time_index): applying_index = 0
						else:
							applying_index = max(list(time_index.values()))

						for qubit in time_index.keys():
							time_index[qubit] = applying_index

					elif inst[1] == g.str_barrier:
						flag_barrier = True
						list_command = "{} {}".format(g.str_barrier, inst[-1])
						applying_index = max(time_index[int(qubit)] for qubit in inst[-1])

						for qubit in inst[-1]: 
							time_index[qubit] = applying_index

					elif inst[1] in list_one_qubit_fixed:
						qubit = int(inst[-1])
						list_command = "{} {}".format(inst[1], qubit)
						applying_index = time_index[qubit]
						time_index[qubit] += 1

					elif inst[1] in ["Qubit"]:
						if len(inst[-1:]) == 2:
							qubit, size = inst[-1:]
							list_command = "{} {} {}".format(inst[1], qubit, size)
						else:
							qubit = int(inst[-1])
							list_command = "{} {}".format(inst[-1], qubit)

					else:
						raise Exception("Error Happened : {}".format(inst))

				ordered_syscode[applying_index].append(list_command)

			# inter-module instructions
			elif inst[0] == 1:
				flag_inter_module_command_insert = True
				for instruction in inst[-1]:
					if any(item in instruction[0] for item in list_two_qubit_gates):
						ctrl, trgt = map(int, instruction[-2:])
						applying_index = max(time_index[ctrl], time_index[trgt])
						time_index[ctrl] = time_index[trgt] = applying_index+1
						list_command = "{} {},{}".format(instruction[0], ctrl, trgt)

					elif instruction[0] in list_two_qubit_rotations:
						ctrl, trgt = map(int, instruction[-2:])
						applying_index = max(time_index[ctrl], time_index[trgt])
						time_index[ctrl] = time_index[trgt] = applying_index+1
						list_command = "{}({}) {},{}".format(instruction[1], instruction[2], ctrl, trgt)
					
					elif instruction[0] in list_register: continue
						
					else: 
						if instruction[0] in list_one_qubit_rotations:
							angle, qubit = instruction[1:]
							qubit = int(qubit)
							list_command = "{}({}) {}".format(instruction[0], angle, qubit)
							applying_index = time_index[qubit]
							time_index[qubit] += 1
						
						elif instruction[0] == g.str_gate_u:
							*angle, qubit = instruction[1:]
							qubit = int(qubit)
							if len(angle) == 1 and isinstance(angle[0], dict):
								list_command = "{}({},{},{}) {}".format(instruction[0], angle[0].get("x"), angle[0].get("y"), angle[0].get("z"), qubit)
							elif len(angle) == 3:
								list_command = "{}({},{},{}) {}".format(instruction[0], angle[0], angle[1], angle[2], qubit)
							
							applying_index = time_index[qubit]
							time_index[qubit] += 1
						
						elif instruction[0] in list_measurement:
							qubit, cbit = instruction[1:]
							qubit = int(qubit)
							list_command = " ".join([instruction[0], str(qubit), "->", str(cbit)])
							applying_index = time_index[qubit]
							time_index[qubit] += 1
					
						elif instruction[0] == g.str_barrier_all:
							flag_barrier = True
							list_command = g.str_barrier_all
							
							if not len(time_index): 
								applying_index = 0
							else:
								applying_index = max(list(time_index.values()))

							time_index.update({qubit: applying_index for qubit in time_index.keys(())})	
							
						elif instruction[0] == g.str_barrier:
							flag_barrier = True
							list_command = "{} {}".format(g.str_barrier, instruction[-1])
							applying_index = max(time_index[int(qubit)] for qubit in instruction[-1])

							time_index.update({qubit: applying_index for qubit in instruction[-1]})
							
						elif instruction[0] in list_one_qubit_fixed:
							# condition : 측정 결과에 따른 조건부로 연산
							qubit, *condition = instruction[1:]
							qubit = int(qubit)

							if len(condition):
								list_command = "{}_if({}) {}".format(instruction[0], condition, qubit)
								conditioned_qubit_label = condition[0].split("==")[0]
								conditioned_qubit = qchip_data["ebits_lookup"].get(
									conditioned_qubit_label, 
									get_last_int(conditioned_qubit_label)
								)

								# applying_index 는 qubit 와 condition 에 포함된 측정된 큐비트의 index 확인 							
								applying_index = get_bigger(time_index[qubit], time_index[conditioned_qubit])
								time_index[conditioned_qubit] = time_index[qubit] = applying_index+1
							else:
								list_command = "{} {}".format(instruction[0], qubit)
								applying_index = time_index[qubit]
								time_index[qubit] = applying_index+1

						elif instruction[0] in ["Qubit"]:
							if len(instruction[-1:]) == 2:
								qubit, size = instruction[-1:]
								list_command = "{} {} {}".format(instruction[0], qubit, size)
							else:
								qubit = int(instruction[-1])
								list_command = "{} {}".format(instruction[-1], qubit)

						else:
							raise Exception("Error Happened : {}".format(instruction))

					ordered_syscode[applying_index].append(list_command)

			if flag_barrier: applying_index -= 1
			if flag_inter_module_command_insert: continue

			# ordered_syscode[applying_index].append(list_command)

		if delayed_preparation:
			return apply_delayed_preparation(ordered_syscode)
		else:
			return ordered_syscode


def apply_delayed_preparation(ordered_syscode):
	ic("delayed preparation : ")
	table_qubits = {}
	for k, v_list in ordered_syscode.items():
		for v in v_list:
			tokens = v.split(" ")
			qubits = tokens[1].split(",")

			ic(tokens)

			if tokens[0] in ["PrepZ", "PrepX"]:
				table_qubits[tokens[1]] = {"init": k, "op": None}

			else:
				for qubit in qubits:
					if qubit in list(table_qubits.keys()) and table_qubits[qubit].get("op") is None:
						table_qubits[qubit]["op"] = k

	ic(ordered_syscode)
	for k, v in table_qubits.items():
		if v.get("op") - v.get("init") > 1:
			prep_time = v.get("init")
			op_time = v.get("op")

			prep_inst = "PrepZ {}".format(k)
			try:
				ordered_syscode[prep_time].remove(prep_inst)
			except:
				prep_inst = "PrepX {}".format(k)
				ordered_syscode[prep_time].remove(prep_inst)

			finally:
				ordered_syscode[op_time-1].append(prep_inst)

	return ordered_syscode



def transform_to_openqasm(qasm, **kwargs):
	"""
		function to transform a quantum assembly code in standard format to an open qasm
		qasm : 
	"""
	number_qubits = kwargs.get("number_qubits")
	backend_name = kwargs.get("backend_name")

	if number_qubits is None:
		raise Exception("the size of quantum chip is not provided.")

	list_converted_code = []
	
	if backend_name in ["quito", "belem", "lima", "guadalupe"]:
		list_converted_code.append(["OPENQASM 2.0"])
	else:
		list_converted_code.append(["OPENQASM 3.0"])

	list_converted_code.append(["include \"qelib1.inc\""])

	list_converted_code.append(["qreg", "{}".format(number_qubits)])
	list_converted_code.append(["creg", "{}".format(number_qubits)])

	flag_measurement_appear = False

	if isinstance(qasm, dict):
		try:
			circuit_data = qasm["result"].get("system_code")
		except:
			circuit_data = qasm.get("system_code")

		if circuit_data is None:
			raise Exception("QASM : {}".format(qasm))

		quantum_circuit = circuit_data.get("circuit")
		try:
			circuit_depth = max(quantum_circuit.keys()) + 1
		except:
			if any(isinstance(item, str) for item in quantum_circuit.keys()):
				quantum_circuit = {int(k): v for k, v in quantum_circuit.items()}
		
			circuit_depth = max(quantum_circuit.keys()) + 1

		for i in range(circuit_depth):
			for inst in quantum_circuit[i]:
				token = parser.findall(inst)
				if token[0] in [g.str_gate_x, g.str_gate_z, g.str_gate_h, g.str_gate_y, g.str_gate_s, g.str_gate_sx]:
					list_converted_code.append([token[0].lower(), "{}".format(token[1])])

				elif token[0] in [g.str_gate_cnot, g.str_gate_cx, g.str_gate_cz, g.str_gate_cy, g.str_gate_swap]:
					list_converted_code.append([token[0].lower(), "{}".format(token[1]), "{}".format(token[2])])

				elif token[0] in [g.str_gate_cphase, g.str_gate_rzz]:
					list_converted_code.append([token[0].lower(), "{}".format(token[1]),
						"{}".format(token[2]), "{}".format(token[3])])

				elif token[0] in [g.str_gate_measz]:
					list_converted_code.append(["measure", "{}".format(token[1]), "{}".format(token[3])])

				elif token[0] in [g.str_gate_rx, g.str_gate_ry, g.str_gate_rz, g.str_gate_phase]:
					list_converted_code.append([token[0].lower(), "{}".format(token[1]), "{}".format(token[2])])

				elif token[0] in [g.str_gate_u]:
					list_converted_code.append([token[0].lower(), 
						"{}".format(token[1]), "{}".format(token[2]), "{}".format(token[3]), "{}".format(token[4])])
				
				elif token[0] in [g.str_barrier]:
					converted_inst = [token[0].lower()]
					for qubit in token[1:]:
						converted_inst.append(qubit)

					list_converted_code.append(converted_inst)

				else:
					raise Exception("inst : {}".format(inst))
	else:
		for inst in qasm:
			if inst[0] in [g.str_gate_prepz]: 
				list_converted_code.append(["reset", "{}".format(inst[1])])

			elif inst[0] in ["X", "Z", "Y", "I", "H", "SX", "S", g.str_gate_t, g.str_gate_tdag]:
				list_converted_code.append(["{}".format(inst[0].lower()), "{}".format(inst[1])])

			elif inst[0] in [g.str_gate_cnot, g.str_gate_cx, g.str_gate_cy, g.str_gate_cz]:
				list_converted_code.append(["cx", "{}".format(inst[1]), "{}".format(inst[2])])

			elif inst[0] in [g.str_gate_measz]:
				list_converted_code.append(["measure", "{}".format(inst[1]), "{}".format(inst[3])])

			elif inst[0] in ["Rx", "Rz", "Ry", "P"]:
				list_converted_code.append(["{}".format(inst[0].lower()), "{}".format(inst[1]), "{}".format(inst[2])])

			elif inst[0] in ["U"]:
				inst[0] = inst[0].lower()
				list_converted_code.append(inst)

			else:
				raise Exception("inst : {}".format(inst))

	return list_converted_code

