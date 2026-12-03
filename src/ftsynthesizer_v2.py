# -*-coding:utf-8-*-

"""
	the version of finding a ft circuit including symmetric 2-qubit gates
"""

import os
import error
import simplejson as json
import collections
import numpy as np
import math
import copy
import itertools
import random
import multiprocessing
import time
from multiprocessing.connection import wait

import SABRE_utility
import DirectedAcyclicGraph
import DistanceMatrix as DM
import DQP
import globalVariable as g

import faultylocation
import qubitmapping.qubitmapping as qubitmapping

import formatconversion
import checkup

from datetime import datetime
from icecream import ic
from progress.bar import Bar
import parse

decay = 0
decay_initial = 0

extended_set_weight = 0
g.initialize_globals()

# lap_depth는 default 5
lap_depth = 0

flag_active = "active"
flag_inactive = "inactive"
flag_ready = "ready"

SENTINEL = None

# metric mapping dictionary used for collecting data across multiple process
metric_map = {
		"number_locations": "Locations",
		"circuit_depth": "Circuit Depth",
		"number_gates": "Total Function"
	}

def calculate_NNC_cost(FL, DM, MT, **kwargs):
	'''
		cost function based on nearest neighbor cost
	'''

	# 잠재적인 SWAP 연산의 두 큐빗에 대해, 두 큐빗간 거리를 더함. 모든 거리의 총합이 해당 SWAP 에 대한 비용임
	temp_sum = 0
	for node in FL:
		if node["gate"] in [g.str_gate_cnot, g.str_gate_cz, g.str_gate_cy]:
			temp_sum += DM[MT[node["ctrl"]]][MT[node["trgt"]]]

		elif node["gate"] in [g.str_move]: 
			temp_sum += DM[MT[node["ctrl"]]][node["trgt"]]
		
	return temp_sum	

# OPTIMIZATION: 후보에 독립적인 게이트 분류/extended-set 탐색은 호출당 한 번만 수행.
# 후보 순서와 extended-set 중복은 동점 선택 및 기존 비용의 가중치를 보존한다.
def _cost_pairs(nodes, two_qubit_gates):
	pairs = []
	for node in nodes:
		if node["gate"] in two_qubit_gates:
			pairs.append((node["ctrl"], node["trgt"], True))
		elif node["gate"] == g.str_move:
			pairs.append((node["ctrl"], node["trgt"], False))
	return pairs


def _mapped_distances(pairs, DM, MT):
	# 원래 게이트 순서를 유지하여 실수 거리행렬의 합산 순서도 보존.
	total = 0
	for ctrl, trgt, logical_target in pairs:
		total += DM[MT[ctrl]][MT[trgt] if logical_target else trgt]
	return total


def calculate_NNC_cost2(listSWAP, FL, DM, MT, **kwargs):
	pairs = _cost_pairs(FL, (g.str_gate_cnot, g.str_gate_cz, g.str_gate_cy))
	cost = {}
	for swap in dict.fromkeys(listSWAP):
		left, right = swap
		MT[left], MT[right] = MT[right], MT[left]
		try:
			cost[swap] = _mapped_distances(pairs, DM, MT)
		finally:
			MT[left], MT[right] = MT[right], MT[left]
	return cost


def calculate_LAP_cost(listSWAP, DAG, FL, DM, MT, listDecay, decay_factor, position_data_qubits=None):
	if not listSWAP:
		return {}
	two_qubit_gates = (g.str_gate_cnot, g.str_gate_cz, g.str_gate_cy, g.str_gate_swap)
	front_pairs = _cost_pairs(FL, two_qubit_gates)
	extended_set = []
	for node in FL:
		if node["gate"] not in (g.str_barrier, g.str_barrier_all):
			extended_set.extend(DirectedAcyclicGraph.get_children_from_node(DAG, node, lap_depth))
	# FIX: 후속 1-qubit 게이트에는 거리 비용을 부과하지 않는다.
	# 원본은 이 경우 이전 게이트의 좌표를 재사용하거나 UnboundLocalError를 발생시켰다.
	extended_pairs = _cost_pairs((DAG.nodes[node] for node in extended_set), two_qubit_gates)
	cost = {}
	for swap in dict.fromkeys(listSWAP):
		left, right = swap
		MT[left], MT[right] = MT[right], MT[left]
		try:
			score = float(_mapped_distances(front_pairs, DM, MT) / len(FL))
			if extended_set:
				score += extended_set_weight * float(_mapped_distances(extended_pairs, DM, MT) / len(extended_set))
			cost[swap] = score * (max(listDecay[left], listDecay[right]) + decay_factor)
		finally:
			MT[left], MT[right] = MT[right], MT[left]
	return cost


def get_cnot_direction(arch, diff, qchip_size):
	"""
		function to determine the direction of 2-qubit gates in the local qubit architecture
	"""

	if arch == 3:
		if diff == qchip_size["width"] * qchip_size["length"]:
			# vertical
			return "vv"
		elif diff == qchip_size["width"]:
			# horizontal but in length direction (-x axis)
			return "hl"
		elif diff == 1:
			# horizontal in width direction (y axis)
			return "hw"
		else:
			return None

	elif arch in [2, 21, 23]:
		if diff == qchip_size["width"]:
			return "vv"
		elif diff == (qchip_size["width"] + 1):
			# diagonal with 135 degree
			return "d2"
		elif diff == (qchip_size["width"] - 1):
			# diagonal with 45 degree
			return "d1"
		elif diff == 1:
			return "hh"
		else:
			return None			


def SABRE(DAG, FL, MT, DistanceMatrix, qchip_data, **kwargs):
	'''
		SWAP-based bidirectional search 알고리즘 core 파트
		args:
			DM: distance matrix from qubit connectivity
			DAG: directed acyclic graph from algorithm
			FL: front layer from DAG
			MT: random qubit mapping table
	'''
	# np.random.seed(datetime.now().microsecond%10)
	# FIX: 10개 seed의 반복을 피하고 프로세스마다 독립된 난수 상태 사용.
	np.random.seed()

	global decay
	decay = decay_initial

	list_syscode_commands = []

	cost_function = kwargs.get("cost")
	if cost_function is None: cost_function = "nnc"

	flag_write_syscode = kwargs.get("write_syscode")
	if flag_write_syscode is None: flag_write_syscode = False

	flag_swap = kwargs.get("allow_swap")
	if flag_swap is None: flag_swap = False

	position_data_qubits = kwargs.get("position_data_qubits")
	
	prob_best_swap = kwargs.get("prob_best_swap")
	if prob_best_swap is None:
		prob_best_swap = 1
	else:
		prob_best_swap = float(prob_best_swap)

	SABRE_direction = kwargs.get("direction")

	number_allowable_data_interaction = kwargs.get("allowable_data_interaction")
	if number_allowable_data_interaction is not None:
		number_allowable_data_interaction = int(number_allowable_data_interaction)
	else:
		number_allowable_data_interaction = 0

	qubit_info = kwargs.get("qubit_info")

	# qubit status change: "inactive" -> "active" by prepare
	#                      "active" -> "inactive" by measure 
	
	# 데이터 큐비트 : activate
	table_qubit_status = {k: flag_active for k in MT.keys() if "data" in k}
	table_qubit_status.update({k: flag_active for k in MT.keys() if "ancilla" in k})

	for active_qubit in ["magic"]:
		if active_qubit not in qubit_info.keys(): continue
		table_qubit_status.update({qubit : flag_active for qubit in qubit_info[active_qubit]})
	
	# data 큐빗에 대해서는 바로 위에서 상태 설정
	# dummy 큐빗은 상태 설정할 필요 없음
	# 그 외의 ancilla qubits 에 대해서 상태 설정함 (ancilla qubits 에 대해서 정확히 알기 어려움)
	# when a qubit mapping table is given.

	for k in list(MT.keys()):
		if all(label not in k for label in ["data", "magic", "ancilla"]):
			table_qubit_status.update({k: flag_inactive})
	
	inverse_MT = {v: k for k, v in MT.items()}
	listDecay = collections.defaultdict(lambda: 0)
	list_qubits_moved_back = []
	count_data_move = collections.defaultdict(int)

	# MoveBack 연산을 따로 분리해서 저장할 List
	Layer_MoveBack = []
	Layer_WaitOperation = collections.defaultdict(list)

	# forward SABRE direction 의 경우, MoveBack 처리 필요
	# MoveBack 에서 ctrl 큐빗이 trgt 포지션 (1 라운드의 SABRE traversal 에서는 절대좌표) 으로 이동 필요
	table_moveback = {}

	if SABRE_direction == "forward":
		for i in DAG.nodes:
			if DAG.nodes[i]["gate"] in [g.str_move]:
				# move의 대상이 "-init" 형태의 symbolic 이면, 
				if type(DAG.nodes[i]["trgt"]) == str and "init" in DAG.nodes[i]["trgt"]:
					result = parse.compile("{}-init").parse(DAG.nodes[i]["trgt"])
					if result is None:
						DAG.nodes[i]["trgt"] = position_data_qubits[DAG.nodes[i]["trgt"]]
					else:
						DAG.nodes[i]["trgt"] = position_data_qubits[result[0]]

				table_moveback[DAG.nodes[i]["ctrl"]] = DAG.nodes[i]

		for fl_node in FL:
			if fl_node["gate"] in [g.str_move]:
				if type(fl_node["trgt"]) == str and "init" in fl_node["trgt"]:
					result = parse.compile("{}-init").parse(fl_node["trgt"])
					if result is None:
						fl_node["trgt"] = position_data_qubits[fl_node["ctrl"]]
					else:
						fl_node["trgt"] = position_data_qubits[result[0]]

				table_moveback[fl_node["ctrl"]] = fl_node
	
	flag_moveback = False

	count_data_interaction = 0
	previous_best_SWAP = None

	interactions = collections.defaultdict(int)
	list_ready_instructions = collections.defaultdict(object)
	list_executed_nodes = set([])

	qchip_size = qchip_data.get("dimension")
	# list_residual_nodes = list(copy.deepcopy(DAG.nodes))
	# OPTIMIZATION: 노드당 선형 삭제 대신 빈도표 사용 (MoveBack 재등록 횟수 보존).
	list_residual_nodes = collections.Counter(iter(DAG.nodes))
	predecessors = {node: frozenset(DAG.predecessors(node)) for node in DAG}

	while len(FL):
		Execute_gate_list = []
		# front layer 에 있는 게이트들 중에 barrier 가 아닌 게이트가 존재하는지 여부 확인	

		# 1. front layer 에 있는 게이트들 중 직접 수행 가능한 연산들을 Execute_gate_list 에 추가
		for node in FL:
			# SABRE forward direction: preparation -> measurement
			if node["gate"] in g.list_one_qubit_gates:
				Execute_gate_list.append(node)

			elif node["gate"] in ["Qubit", "Release"]:
				Execute_gate_list.append(node)

			# two-qubit gate
			elif node["gate"] in [g.str_gate_cnot, g.str_gate_cz, g.str_gate_cy, g.str_gate_swap]:
				ctrl_qubit = node["ctrl"]
				trgt_qubit = node["trgt"]

				# 2-큐빗 게이트인 경우, ctrl 과 trgt 가 서로 인접해 위치한 경우에는 실행 가능함
				if MT[trgt_qubit] in qchip_data["qubit_connectivity"][MT[ctrl_qubit]]:
					# 큐빗의 위치에 따라 게이트 방향을 명시하자.
					if flag_write_syscode:
						diff = abs(MT[ctrl_qubit] - MT[trgt_qubit])
						# 2-큐비트 게이트 방향
						direction = get_cnot_direction(qchip_data.get("architecture"), diff, qchip_size)
						
						if direction is not None:
							node["gate"] = "{}-{}".format(direction, node["gate"])
						
					Execute_gate_list.append(node)
					
					decay = decay_initial

			# MoveBack 의 경우, ctrl 큐빗의 위치와 trgt 큐빗의 위치(물리 큐빗 index)가 동일할 경우, 실행가능
			elif node["gate"] == g.str_move:
				ctrl_qubit = node["ctrl"]
				flag_moveback = True
				# move 경우, 해당 큐빗의 현재 위치가 원래 이동하려던 위치이면 실행 가능 (종료)
				if MT[ctrl_qubit] == node["trgt"]: 
					Execute_gate_list.append(node)
					list_qubits_moved_back.append(ctrl_qubit)

			# barrier-All 이 실행 가능한 경우: 
			# barrier-All 은 FL 내 모든 명령이 실행된 이후에, 본인만 FL 에 남아있을 때 실행 가능함
			# 따라서, FL 내 남은 명령이 있는지 확인할 필요가 있음
			elif node["gate"] == g.str_barrier_all:
				# FL에 남은 노드의 모든 명령이 barrier-all 이면 실행 가능
				# barrier-all 과 barrier 가 남아 있다면?
				if all(node["gate"] == g.str_barrier_all for node in FL):
					Execute_gate_list.append(node)

			# selective barrier 가 실행 가능한 경우: 
			# "barrier a,b,c" 경우, FL 내부에 큐빗 a, b, c 에 동작하는 명령이 없는 경우 가능함
			# 먼저, 0) FL 내 나 혼자 남았으면, 실행 가능
			# 따라서, 1) barrier 에서 locked 큐빗을 확인하고, 2) FL 내 모든 노드(양자명령)이 동작하는 큐빗 목록을 확인함
			# 만약, 3) 두 노드 셋이 교집합이 empty이면, 해당 barrier 실행 가능함
			elif node["gate"] == g.str_barrier:
				# 0) FL 내 나혼자 남았는지 확인
				if len(FL) == 1:
					Execute_gate_list.append(node)
				
				else:
					# 1)
					# barrier 명령으로 locked 된 큐빗 목록
					# barrier_locked_qubits = [MT[i] for i in node["trgt"]]
					barrier_locked_qubits = node["trgt"]

					# 2)
					# barrier 가 executable 인것은
					# FL 내 양자 명령의 대상 큐빗과 barrier 의 대상 큐빗이 배타적이면, executable
					working_qubits = []

					# FL 내 node (as checknode, 나 빼고..) 가 동작하는 모든 큐빗 셋 확인하기
					for checknode in [item for item in FL if item != node]:
						# checknode 가 barrier-all 이면, 모든 큐빗을 포함시킴
						if checknode["gate"] == g.str_barrier_all:
							# working_qubits.extend(list(MT.values()))
							working_qubits.extend(list(MT.keys()))

						# checknode 가 또다른 barrier 이면, 해당 barrier에 의해 locked 큐빗들 추가
						elif checknode["gate"] == g.str_barrier:
							# working_qubits.extend(MT[checknode["trgt"]])
							working_qubits.extend(checknode["trgt"])

						# checknode 가 2-qubit 게이트이면, 
						elif any(item in checknode["gate"] for item in [g.str_gate_cnot, g.str_gate_cz, g.str_gate_cy, g.str_gate_swap]):
							# working_qubits.extend([MT[checknode["ctrl"]], MT[checknode["trgt"]]])
							working_qubits.extend([checknode["ctrl"], checknode["trgt"]])

						# 그 외이면..
						elif checknode["gate"] in g.list_one_qubit_gates:
							# working_qubits.append(MT[checknode["trgt"]])
							working_qubits.append(checknode["trgt"])

						# move 이면
						elif checknode["gate"] == g.str_move:
							# working_qubits.append(checknode["trgt"])
							pass

						else:
							raise Exception("stop", checknode)

					# 3) 두 큐빗 셋의 교집합 확인: 교집합 원소가 없으면, barrier는 실행 가능
					if not len(set(working_qubits).intersection(set(barrier_locked_qubits))):
						Execute_gate_list.append(node)
				
		# 2. Execute_gate_list 가 empty 가 아니면, 
		#	1) front layer 에서 해당 게이트 삭제
		# 	2) DAG 에서 해당 게이트의 후속 게이트 확인
		#	3) 해당 후속 게이트의 큐빗 종속성 확인해서, 바로 실행 가능하면, front layer 에 추가
		#		(1) 큐빗 종속성을 확인하는 방법: 해당 게이트의 선행자가 여전히 front layer에 존재하는지 확인
		#		(2) 만약 선행자가 존재하면, 해당 게이트의 실행은 아직 불가능하고
		#		(3) 선행자가 없으면, 해당 게이트는 바로 실행 가능함
		
		if len(Execute_gate_list):
			# FL 에 barrier 가 포함되어 있는지 여부에 대한 확			
			for node in Execute_gate_list:
				# update status of ancilla qubits (syndrome, syndrome verification qubits)
				if node["gate"] in [g.str_gate_prepz, g.str_gate_prepx]:
					if SABRE_direction == "forward":
						# prepare 하는 큐빗이 checkup 큐빗이면, 신드롬 큐빗 준비 단계로 들어감
						# 따라서, flag_verification_pass = False 임. 이때는 신드롬 큐빗과 data 큐빗간의 접촉 안됨
						table_qubit_status[node["trgt"]] = flag_active

					elif SABRE_direction == "backward":
						table_qubit_status[node["trgt"]] = flag_inactive

				elif node["gate"] in [g.str_gate_measz, g.str_gate_measx]:
					if SABRE_direction == "forward":
						table_qubit_status[node["trgt"]] = flag_inactive
						# measurement 대상이 checkup 큐빗이면, 해당 큐빗에 대한 measurement 여부를 True
						# 만약, 모든 checkup 큐빗에 대해서 measurement 가 종료되었다면, flag_verification_pass 를 True 로 설정
				
					elif SABRE_direction == "backward":
						table_qubit_status[node["trgt"]] = flag_active

				# barrier-all 를 실행한다는 것은 barrier에 의해 구분하기 위해서 FL로 넘어가지 못하고,
				# Layer_WaitOperation["all"] 에 포함되었던 명령들을 FL 로 넘겨줌
				elif node["gate"] == g.str_barrier_all:
					list_instructions = Layer_WaitOperation.get("all")
					
					if list_instructions is not None:
						FL.extend(list_instructions)
						Layer_WaitOperation["all"] = []

				# barrier 실행 : 대상 큐빗을 key로 하는 Layer_WaitOperation 내 명령 목록들을 FL 로 넘겨줌
				elif node["gate"] == g.str_barrier:
					# barrier 의 대상 큐빗들을 key 값으로..
					key = str(node["trgt"])
					list_instructions = Layer_WaitOperation.get(key)

					if list_instructions is not None:
						FL.extend(list_instructions)
						Layer_WaitOperation[key] = []

				# 기존에 FL 로 넘어가지 못하고, Layer_WaitOperation 에 포함된 명령들을 FL 로 넘겨줌
				if flag_write_syscode:
					# one qubit gate 타입에 따라 qasm instruction 의 포맷이 약간씩 다름
					if node["gate"] in g.list_one_qubit_gates:
						# measurement
						if node["gate"] in [g.str_gate_measz, g.str_gate_measx]:
							list_command = [node["gate"], MT[node["trgt"]], MT[node["trgt"]]]
							list_syscode_commands.append(list_command)
							
						# rotational gate
						elif node["gate"] in [g.str_gate_rz]:
							list_syscode_commands.append([node["gate"], node["angle"], MT[node["trgt"]]])
							
						# other H, Pauli, T, Tdag gates
						else:
							list_syscode_commands.append([node["gate"], MT[node["trgt"]]])

					# two qubit gates
					elif any(item in node["gate"] for item in [g.str_gate_cnot, g.str_gate_cz, g.str_gate_cy, g.str_gate_swap]):
					# elif node["gate"] in [g.str_gate_cnot, g.str_gate_swap, g.str_gate_cz]:
						list_syscode_commands.append([node["gate"], MT[node["ctrl"]], MT[node["trgt"]]])

					# for display "Move"
					# elif node["gate"] == g.str_move:
					# 	list_syscode_commands.append([node["gate"], MT[node["ctrl"]], node["ctrl"], node["trgt"]])

					# 아래 MoveBack, Barrier 에 대해서는 시스템 코드에 명시할 필요 없음
					# 다만, 코딩 작업 과정에서의 확인을 위해서 아래 기능 때때로 수행 할 필요 있음
					elif node["gate"] == g.str_barrier_all:
						list_syscode_commands.append([node["gate"]])

					elif node["gate"] == g.str_barrier:
						list_qubits = [MT[qubit] for qubit in node["trgt"]]
						list_syscode_commands.append([node["gate"], list_qubits])

				# 실행할 수 있는 system code 명령은 FL 에서 삭제
				# 실행 가능 게이트는 회로에 exported
				FL.remove(node)
				list_executed_nodes.add(node["id"])

				# 전체 DAG 노드 중에서, 이번에 실행하는 노드는 삭제
				# list_residual_nodes.remove(node["id"])
				list_residual_nodes[node["id"]] -= 1
				if list_residual_nodes[node["id"]] == 0:
					del list_residual_nodes[node["id"]]

				# exported 노드의 후속 노드들을 확인..
				for j in DAG.successors(node["id"]):
					# FL 내 모든 노드들에 대해서...
					# list_FL_nodes = set([fl_node["id"] for fl_node in FL])
					# OPTIMIZATION: 사용하지 않는 FL 전체 스캔 제거.

					# j 의 선행 노드들에 대해서
					# ancestors = set(DAG.predecessors(j))
					ancestors = predecessors[j]

					# 나의 후행 노드의 모든 선행노드들이 이미 실행된 상태라, dependency 가 모두 해결된 상태라면 FL로 가져옴
					# 기존 버전에서 FL 에 barrier (barrier-all) 등이 존재하는 상태를 특별하게 고려했던 상황은 알고보니 필요없는 상황임
					# DAG 를 만들때, 노드간 dependency가 잘 설정되어 있으면, 그대로 진행하면 됨
					if ancestors.issubset(list_executed_nodes):
						FL.append(DAG.nodes[j])

		# 3. Execute_gate_list 가 empty 이면
		#	1) score 자료구조 초기화 (cost value 저장)
		#	2) 대상 SWAP 게이트들을 -> SWAP_candidate_list 에 추가
		#	3) SWAP_candidate_list 의 각 SWAP 에 대해서,	
		#		(1) 해당 SWAP을 반영한 일시적 매핑 확보
		#		(2) 해당 매핑 기준 cost value 계산
		#	4) minimal cost value 갖는 SWAP 선택
		#	5) 해당 SWAP 을 실제로 선택해서, 매핑 업데이트
		else:
			SWAP_candidate_list = []
			# 실행 가능한 SWAP 명령 찾기: barrier 명령은 상관없으므로, pass
			# SABRE direction 이 forward 일 경우, MoveBack 처리
			# SABRE direction 이 backward 일 경우, MoveBack 무시
			for node in FL:
				if node["gate"] in [g.str_barrier_all, g.str_barrier]: continue
				if SABRE_direction == "backward" and node["gate"] == g.str_move: continue

				# 게이트가 CNOT, CZ, SWAP, CX 등 일 경우, ctrl 큐빗과 trgt 큐빗 모두에서 SWAP 수행 가능
				# 게이트가 MoveBack 일 경우에는 항상 ctrl 큐빗이 원래 포지션으로 이동해야 함
				if node["gate"] in [g.str_gate_cnot, g.str_gate_swap, g.str_gate_cz, g.str_gate_cy]:
					# ctrl 큐빗을 기준으로..
					ctrl_qubit = node["ctrl"]
					trgt_qubit = node["trgt"]

					associated_physical_ctrl_qubit = MT[ctrl_qubit]
					associated_physical_trgt_qubit = MT[trgt_qubit]

				elif node["gate"] == g.str_move:
					# ctrl 큐빗을 기준으로..
					ctrl_qubit = node["ctrl"]
					trgt_qubit = node["trgt"]

					# associated physical qubit
					associated_physical_ctrl_qubit = MT[ctrl_qubit]
					associated_physical_trgt_qubit = trgt_qubit

				# ctrl 큐빗의 상태가 inactive 이므로, 통신채널로 사용 가능함
				# 따라서 어떤 큐빗과도 SWAP 가능함
				if table_qubit_status[ctrl_qubit] != flag_active:
					temp_swaps = [(ctrl_qubit, inverse_MT[j])
									for j in qchip_data["qubit_connectivity"][associated_physical_ctrl_qubit]]

					SWAP_candidate_list.extend(temp_swaps)

				# ctrl 큐빗이 data 타입 (data, syndrome, 등...) 이므로, 
				# 인접 큐빗의 상태에 따라 SWAP 가능함
				else:
					for j in qchip_data["qubit_connectivity"][associated_physical_ctrl_qubit]:
						# 인접 큐빗이 inactive 상태이므로, SWAP 가능
						if table_qubit_status.get(inverse_MT[j]) != flag_active:
							SWAP_candidate_list.append((ctrl_qubit, inverse_MT[j]))
													
						# 인접 큐빗이 데이터 류 이므로, 특정 조건 하에서 SWAP 가능하거나,
						# 인접 큐빗의 인접 큐빗에 대한 SWAP 가능함
						else:
							# SWAP 조건 1: 데이터 류 큐빗간 허용 가능한 SWAP 횟수가 설정되어 있고, 
							# 현재까지의 데이터 큐빗간 SWAP 횟수가 해당 제한보다 적은 경우 SWAP 가능
							if count_data_interaction < number_allowable_data_interaction:
								SWAP_candidate_list.append((ctrl_qubit, inverse_MT[j]))

							# SWAP 조건 2: 
							temp_swaps = [(inverse_MT[j], inverse_MT[neighbor])
											for neighbor in qchip_data["qubit_connectivity"][j] 
											if table_qubit_status.get(inverse_MT[neighbor]) != flag_active]

							SWAP_candidate_list.extend(temp_swaps)
				
				# for target qubit
				if node["gate"] not in [g.str_move]:
					# trgt 큐빗이 dummy 이면, 아무 큐빗이나 상관 없음
					# trgt 큐빗의 상태가 inactive 이면, 통신채널로 사용중이므로, 다른 큐빗과 SWAP 가능함
					if table_qubit_status.get(trgt_qubit) != flag_active:
						temp_swaps = [(trgt_qubit, inverse_MT[j]) 
										for j in qchip_data["qubit_connectivity"][associated_physical_trgt_qubit]]
						
						SWAP_candidate_list.extend(temp_swaps)

					# trgt 큐빗이 data 타입 이고, active 상태이므로, 인접 큐빗의 상태에 따라 SWAP 가능
					else:
						for j in qchip_data["qubit_connectivity"][associated_physical_trgt_qubit]:
							# 인접 큐빗이 dummy 큐빗이면, SWAP 가능

							# 인접 큐빗이 데이터 류이지만, inactive 상태이면, SWAP 가능
							if table_qubit_status.get(inverse_MT[j]) != flag_active:
								SWAP_candidate_list.append((trgt_qubit, inverse_MT[j]))

							# 인접 큐빗이 데이터 류이고, active 상태이면, 
							# 인접 큐빗의 상태에 따라,SWAP 가능
							else:
								if count_data_interaction < number_allowable_data_interaction:
									SWAP_candidate_list.append((trgt_qubit, inverse_MT[j]))

								temp_swaps = [(inverse_MT[j], inverse_MT[neighbor])
												for neighbor in qchip_data["qubit_connectivity"][j] 
												if table_qubit_status.get(inverse_MT[neighbor]) != flag_active]

								SWAP_candidate_list.extend(temp_swaps)
				
				# moveback 연산에서는 target에 syndrome qubit 이 위치하고 있다면 자리를 비켜줘야 한다.
				else:
					if "data" not in inverse_MT[trgt_qubit] and "magic" not in inverse_MT[trgt_qubit]:
						temp_swaps = [(inverse_MT[trgt_qubit], inverse_MT[j]) 
										for j in qchip_data["qubit_connectivity"][trgt_qubit] 
										if table_qubit_status.get(inverse_MT[j]) != flag_active]

						SWAP_candidate_list.extend(temp_swaps)

				list_delete_swap = []
				# SWAP candidate list 에 포함된 SWAP 이 인접하지 않은 큐빗들 사이의 SWAP 인지 확인 작업
				for swap in SWAP_candidate_list:
					# dummy 큐빗들 간의 SWAP 은 필요 없다.
					if all("dummy" in qubit for qubit in [swap[0], swap[1]]):
						list_delete_swap.append(swap)
						
					if MT[swap[0]] not in qchip_data["qubit_connectivity"][MT[swap[1]]]:
						print(swap, MT[swap[0]], MT[swap[1]], qchip_data["qubit_connectivity"])
						raise error.Error("error happend. they are not adjacent. {}".format(swap))
					
					if count_data_interaction > number_allowable_data_interaction:
						if any ("dummy" not in qubit for qubit in [swap[0], swap[1]]):
							raise error.Error("error happend. both qubits are data type. {}".format(swap))
				
				SWAP_candidate_list = [x for x in SWAP_candidate_list if x not in list_delete_swap]

			if len(SWAP_candidate_list):
				# 항상 minimum cost 를 갖는 SWAP 을 선택하는 것은 아니고,
				# 사전에 정한 확률에 따라, 일부의 경우에는 그냥 랜덤하게 SWAP을 선택함
				if np.random.random() > prob_best_swap:
					if len(SWAP_candidate_list) > 1:
						random_int = np.random.randint(0, len(SWAP_candidate_list)-1)
					else:
						random_int = 0
						
					best_SWAP = SWAP_candidate_list[random_int]
				else:
					cost = {}
					if cost_function == "lap":
						# lap 경우, SWAP candidate list 를 한 번에 넘겨서 cost 계산한 후
						# 넘겨받는 경우 시간이 덜 소요됨
						cost = calculate_LAP_cost(SWAP_candidate_list, DAG, FL, DistanceMatrix, MT, listDecay, 1+decay)

					else: 
						# nnc 경우, SWAP candidate list 를 한 번에 넘겨서 cost 계산한 후 
						# 넘겨받는 경우 시간이 더 소요됨. 따라서.. 개별 swap candidate 넘겨서 계산하는 것으로...
						cost = calculate_NNC_cost2(SWAP_candidate_list, FL, DistanceMatrix, MT)

					# best swap 선택
					best_SWAP = min(cost, key=cost.get)
					if len(cost) > 1:
						while True:
							if best_SWAP != previous_best_SWAP: break
							else:
								del cost[best_SWAP]
								# np.random.seed(datetime.now().microsecond)
								best_SWAP = min(cost, key=cost.get)

				# 이미 moveback 이 된 큐비트들을 다시 이동하게 되면, list_residual_nodes 에 추가
				if best_SWAP[0] in list_qubits_moved_back:
					Layer_MoveBack.append(table_moveback[best_SWAP[0]])
					# list_residual_nodes.append(table_moveback[best_SWAP[0]]["id"])
					list_residual_nodes[table_moveback[best_SWAP[0]]["id"]] += 1

				if best_SWAP[1] in list_qubits_moved_back:
					Layer_MoveBack.append(table_moveback[best_SWAP[1]])
					# list_residual_nodes.append(table_moveback[best_SWAP[1]]["id"])
					list_residual_nodes[table_moveback[best_SWAP[1]]["id"]] += 1

				listDecay[best_SWAP[0]] += (1+decay)
				listDecay[best_SWAP[1]] += (1+decay)

				# swapping qubit mapping table
				MT[best_SWAP[0]], MT[best_SWAP[1]] = MT[best_SWAP[1]], MT[best_SWAP[0]]
				# 기존 설명: 변경된 두 항목의 swap 만 수행하는 것 보다, 전체에 대해서 하는 게 더 빠르다..
				# inverse_MT = {v: k for k, v in MT.items()}
				# OPTIMIZATION: SWAP으로 바뀐 두 위치만 갱신 (전체 매핑 재생성 생략).
				inverse_MT[MT[best_SWAP[0]]] = best_SWAP[0]
				inverse_MT[MT[best_SWAP[1]]] = best_SWAP[1]
				
				# qubit의 타입 확인 : 큐빗의 인덱스 (숫자) 만을 제거
				name_qubit1, name_qubit2 = best_SWAP[0:2]
					
				while name_qubit1[-1].isdigit(): name_qubit1 = name_qubit1[:-1]
				while name_qubit2[-1].isdigit(): name_qubit2 = name_qubit2[:-1]
				interactions[(name_qubit1, name_qubit2)]+=1
				
				# 두 큐빗이 데이터 류이고, active 상태에 있는 큐빗들간의 SWAP 이면 increment count_data_interaction by 1
				conditionA = "dummy" not in name_qubit1 and table_qubit_status[best_SWAP[0]] == flag_active
				conditionB = "dummy" not in name_qubit2 and table_qubit_status[best_SWAP[1]] == flag_active
				if conditionA and conditionB: count_data_interaction+=1 
				

				if count_data_interaction > number_allowable_data_interaction:
					raise error.Error("The number of mutual data interactions reaches to the limit : {} and {}".format(
						count_data_interaction, number_allowable_data_interaction))

				previous_best_SWAP = best_SWAP

				# 시스템 코드 작성하기
				if flag_write_syscode:
					# update qubit mapping by performing the best SWAP
					# to run the system code, it is written with the qubit index not the algorithm qubit name
					# therefore, the algorithm qubit is mapped to the qubit index through the qubit mapping table, MT
					# if flag_swap:
					diff = abs(MT[best_SWAP[0]] - MT[best_SWAP[1]])

					# 2-큐비트 게이트 방향
					direction = get_cnot_direction(qchip_data.get("architecture"), diff, qchip_size)

					if direction is not None:
						gate = "{}-{}".format(direction, g.str_gate_swap)
					else:
						gate = g.str_gate_swap
					list_syscode_commands.append([gate, MT[best_SWAP[0]], MT[best_SWAP[1]]])

			else:
				print("empty swap candidate list")
				continue

		# FL 내 모든 연산에 대해서 처리가 종료되면 (-> FL 사이즈 0),
		# Layer_MoveBack 에는 처리해야 할 MoveBack 연산이 존재하면, 두 List 를 합함
		if not len(FL): 
			for k, v in Layer_WaitOperation.items():
				if len(v):
					FL.extend(v)
					Layer_WaitOperation[k] = []

			if not len(FL) and len(Layer_MoveBack): 
				FL.extend(Layer_MoveBack)
				Layer_MoveBack = []

	# 데이터 큐빗들이 완전히 moveback 되었는지 확인 절차
	if flag_moveback:
		position_data_qubits_after = {key: value for key, value in MT.items() if "data" in key}
		if not set(position_data_qubits_after.items()).issubset(set(position_data_qubits.items())):
			raise error.Error("The positions of data qubits before and after the mapping is not the same.")

	if len(list_residual_nodes): 
		raise Exception("There exist nodes not exported to the circuit")

	if flag_write_syscode:
		return list_syscode_commands, interactions


def _configure_search(args):
	# spawn 프로세스에서는 부모의 변경된 전역변수가 상속되지 않으므로 명시적으로 복원.
	global lap_depth, decay_initial, extended_set_weight
	config = args.get("search_config")
	if config is not None:
		lap_depth, decay_initial, extended_set_weight = config


def _run_traversal(target, args, timeout):
	"""결과를 먼저 수신하여 큰 Pipe 메시지의 send/join 교착을 방지한다."""
	parent_conn, child_conn = multiprocessing.Pipe(duplex=False)
	process = multiprocessing.Process(target=target, args=(args, child_conn))
	try:
		process.start()
		child_conn.close()
		if not parent_conn.poll(timeout):
			raise TimeoutError("SABRE traversal exceeded {} seconds".format(timeout))
		try:
			message = parent_conn.recv()
		except EOFError as exc:
			raise RuntimeError("SABRE traversal failed before returning a result") from exc
		process.join(timeout)
		if process.is_alive():
			raise TimeoutError("SABRE traversal did not exit after returning a result")
		if process.exitcode != 0:
			raise RuntimeError("SABRE traversal exited with code {}".format(process.exitcode))
		return message
	finally:
		if process.pid is not None:
			if process.is_alive():
				process.terminate()
			process.join()
			process.close()
		child_conn.close()
		parent_conn.close()


def manage_SABRE_as_process(args, conn):
	_configure_search(args)

	flag_write_syscode = args.get("write_syscode")
	qubit_mapping = args.get("qubit_mapping")

	homebase = args.get("homebase")
	# homebase 와 position_data_qubits 모두가 지정되어 있다는 것 ?
	
	if homebase is None: 
		position_data_qubits = args.get("position_data_qubits")
	else: 
		position_data_qubits = homebase

	direction = args.get("direction")

	initial_mapping = copy.deepcopy(qubit_mapping)

	if flag_write_syscode:
		# for the last forward traversal
		list_syscode_commands, interactions = SABRE(args.get("DAG"), args.get("FL"), qubit_mapping, args.get("DM"), args.get("QChip"), 
													qubit_info=args.get("qubit_info"), cost=args.get("cost"), 
													write_syscode=flag_write_syscode, allow_swap=args.get("allow_swap"), 
													position_data_qubits=position_data_qubits,
													direction=args.get("direction"), 
													prob_best_swap=args.get("prob_best_swap"), 
													# moveback=True,
													allowable_data_interaction=args.get("allowable_data_interaction"))
		conn.send([list_syscode_commands, interactions, initial_mapping, qubit_mapping])
	
	else:
		SABRE(args.get("DAG"), args.get("FL"), qubit_mapping, args.get("DM"), args.get("QChip"), 
			qubit_info=args["qubit_info"], 
			cost=args["cost"], 
			write_syscode=flag_write_syscode, 
			allow_swap=args["allow_swap"], 
			position_data_qubits=position_data_qubits,
			direction=args.get("direction"), 
			prob_best_swap=args["prob_best_swap"], 
			allowable_data_interaction=args["allowable_data_interaction"])
		
		conn.send([initial_mapping, qubit_mapping])


def manage_forward_traversal(args, conn):
	'''
		first forward traversal (with random initial mapping) 관리 함수	
	'''
	_configure_search(args)
	qchip_size = len(args["QChip"]["qubit_connectivity"])
	
	list_algorithm_qubits = []
	for v in args["qubit_info"].values(): 
		list_algorithm_qubits.extend(v)
	
	# initial mapping 이 주어졌는데, 3차례 그래프 순회하게 되면, 초기 큐비트 배치 조건이 틀어질 수 있으므로
	# initial mapping 이 주어지면, 1회 순회로 종료하자
	if len(args["initial_mapping"]): 
		flag_write_syscode = True
	else: 
		flag_write_syscode = False

	initial_mapping = qubitmapping.initialize_qubit_mapping(list_algorithm_qubits, qchip_size, 
						option=args.get("initial_mapping_option"), 
						fixed_qubits=args.get("initial_mapping"), 
						period=args.get("period"),
						offset=args.get("offset"),
						qchip_dimension=args["QChip"].get("dimension"))
	
	# 데이터 큐빗의 위치
	# homebase : 프로토콜 수행 후 데이터 큐빗이 위치해야 하는 곳
	# homebase 정보가 없으면, 초기 random mapping 으로 인해 결정된 데이터 큐빗 위치
	homebase = args.get("homebase")	
	if homebase is None:
		position_data_qubits = {key: value for key, value in initial_mapping.items() if "data" in key}
	else:
		position_data_qubits = homebase
	
	qubit_mapping = copy.deepcopy(initial_mapping)

	# 아래 flag_write_syscode 가 호출되는 부분은 있는지 확인 필요 !!!
	if flag_write_syscode: 
		list_syscode_commands, interactions = SABRE(args["finalDAG"]["DAG"],
													args["finalDAG"]["roots"],
													# args["FL"],
													qubit_mapping, 
													args["DM"], 
													args["QChip"], 
													qubit_info=args["qubit_info"], 
													cost=args["cost"], 
													write_syscode=flag_write_syscode, 
													allow_swap=args["allow_swap"], 
													position_data_qubits=position_data_qubits,
													direction="forward", 
													allowable_data_interaction=args["allowable_data_interaction"],
													prob_best_swap=args["prob_best_swap"])

		# return: 시스템 코드 명령어 리스트, interaction 정보, 초기 매핑, 결과 매핑
		conn.send([list_syscode_commands, interactions, initial_mapping, qubit_mapping])
	
	else:
		SABRE(args["firstDAG"]["DAG"], 
				args["firstDAG"]["roots"], 
				# args["FL"],
				qubit_mapping, args["DM"], args["QChip"], 
				qubit_info=args["qubit_info"], 
				cost=args["cost"], 
				write_syscode=flag_write_syscode, 
				allow_swap=args["allow_swap"], 
				# position_data_qubits=position_data_qubits,
				direction="forward", 
				prob_best_swap=args["prob_best_swap"],
				allowable_data_interaction=args["allowable_data_interaction"])
		
		conn.send([initial_mapping, qubit_mapping])


def synthesize(args, options, worker_id, conn):
	worker_id = os.getpid()
	
	# time = datetime.now().microsecond
	# np.random.seed(time%os.cpu_count())
	_configure_search(args)
	np.random.seed()

	arguments = copy.deepcopy(args)
	# arguments["offset"] = worker_id%os.cpu_count()
	arguments["offset"] = int(np.random.randint(0, 2**32 - 1))

	cnot_counts = options.get("cnot_counts")
	iteration = options.get("iteration")
	
	if len(arguments.get("initial_mapping")):
		flag_initial_mapping = True
	else:
		flag_initial_mapping = False

	optimal_criterion = options.get("optimal_criterion")
	# synthesis_option = options.get("synthesis_option")
	synthesis_option = options.get("synthesis_option") or {}
	
	# time_limit = 10
	time_limit = float(synthesis_option.get("traversal_timeout", 10))
	max_attempts = int(synthesis_option.get("max_attempts", max(10, iteration * 10)))
	attempts = 0

	flag_must = False

	optimal_performance = math.inf
	best_initial_mapping = None
	best_circuit = None
	best_interaction = None
	best_syscode = []

	bar = Bar('Worker-{}-Progress'.format(worker_id), max=iteration)

	# SABRE search 를 복수번 반복해서 최상의 circuit 확인 with different random initial mapping
	while True:
		iter_idx = 0
		while iter_idx < iteration:
			# front layer 는 매 SABRE search 에서 수정됨
			# iteration 마다 동일한 입력을 위해서 사전에 복제해야 함
			
			attempts += 1
			if attempts > max_attempts:
				raise RuntimeError("SABRE exceeded max_attempts ({})".format(max_attempts))
			arguments["offset"] = int(np.random.randint(0, 2**32 - 1))
			circuit_initial_mapping = None
			circuit_final_mapping = None

			# OPTIMIZATION: 종료 대기 전에 결과를 읽고 timeout/실패 시 자원을 회수.
			try:
				message = _run_traversal(manage_forward_traversal, arguments, time_limit)
			except TimeoutError:
				continue

			# message = parent_conn.recv()
			# 사전에 데이터 큐비트 등에 대해서 초기 위치가 주어지면.. 
			if flag_initial_mapping:
				list_syscode_commands, interactions, initial_mapping, final_mapping = message[:]
				circuit_initial_mapping = initial_mapping
				circuit_final_mapping = final_mapping

			# initial qubit mapping 이 주어지지 않았으면, forward-reverse-forward traversal 을 통해서
			# 최적의 mapping 을 찾아야 함
			# initial qubit mapping (partial)이 주어졌으면, 해당 mapping 이 유지되어야 하므로 forward traversal 만 수행함
			else:
				# backward traversal
				first_initial_mapping, first_final_mapping = message[:]
				second_initial_mapping = copy.deepcopy(first_final_mapping)

				in_arguments = {"QChip": arguments["QChip"], "DM": arguments["DM"],
								"search_config": arguments.get("search_config"),
								"qubit_mapping": second_initial_mapping,
								"DAG": arguments["secondDAG"]["DAG"], 
								"FL": arguments["secondDAG"]["roots"],
								"cost": arguments["cost"], 
								"allow_swap": arguments["allow_swap"],
								"write_syscode": False, 
								"direction": "backward", 
								"qubit_info": arguments["qubit_info"],
								"prob_best_swap": arguments["prob_best_swap"], 
								"allowable_data_interaction": arguments["allowable_data_interaction"],
							}
				
				# OPTIMIZATION: 결과를 먼저 수신하고 프로세스/연결은 항상 정리.
				try:
					message = _run_traversal(manage_SABRE_as_process, in_arguments, time_limit)
				except TimeoutError:
					continue


				_, second_final_mapping = message[:]

				# 회로의 초기 매핑
				third_initial_mapping = copy.deepcopy(second_final_mapping)
				circuit_initial_mapping = third_initial_mapping

				# 사전에 주어진 homebase 정보가 있으면, 그 정보를 기반으로 moveback 수행
				# 아니면, 세번째 forward traversal시의 초기 매핑 상태가 homebase
				position_data_qubits = arguments.get("homebase")
				if position_data_qubits is None:
					position_data_qubits = {k: v for k, v in third_initial_mapping.items()
											if "data" in k}

				# final forward traverse circuit
				in_arguments.update({"qubit_mapping": third_initial_mapping,
									"DAG": arguments["finalDAG"]["DAG"],
									"FL": copy.deepcopy(arguments["finalDAG"]["roots"]),
									"write_syscode": True,
									"direction": "forward",
									"position_data_qubits": position_data_qubits})

				# OPTIMIZATION: 결과를 먼저 수신하고 프로세스/연결은 항상 정리.
				try:
					message = _run_traversal(manage_SABRE_as_process, in_arguments, time_limit)
				except TimeoutError:
					continue

				list_syscode_commands, interactions, _, third_final_mapping = message[:]
				final_mapping = copy.deepcopy(third_final_mapping)
				circuit_final_mapping = final_mapping

			# 중복된 게이트 제거
			list_syscode_commands = formatconversion.cancel_redundancy(list_syscode_commands)

			# # optimal circuit 찾기
			flag_best_changed, best_circuit_data =\
				evaluate_syscode(list_syscode_commands, optimal_criterion, optimal_performance,
					circuit_initial_mapping, circuit_final_mapping, arguments["QChip"])

			if flag_best_changed:
				# FIX: 다음 iteration 비교에 쓰이는 실제 최적값도 갱신.
				optimal_performance = best_circuit_data["performance"]
				best_circuit_record = best_circuit_data
				best_circuit = best_circuit_data["circuit"]
				best_initial_mapping = best_circuit_data["initial_mapping"]
				best_final_mapping = best_circuit_data["final_mapping"]

			iter_idx+=1
			bar.next()

		if len(best_initial_mapping) and len(best_circuit): 
			break
		else:
			flag_must = True
			iteration = 1

	bar.finish()

	if checkup.checkup_system_code(best_circuit, best_initial_mapping, arguments["QChip"]):
		checkup_msg = "mapping result is compatible with the given qubit connectivity."
	else:
		checkup_msg = "mapping result is NOT compatible with the given qubit connectivity."
		raise error.Error(checkup_msg)
	
	# FIX: 마지막 후보가 아니라 선택된 최적 회로를 후처리.
	DQPCircuitData = DQP.executeDQP(best_circuit_record)
	
	function_list = count_functions(DQPCircuitData["circuit"])
	
	# in the "system_code" mode, the generated system code is written into a file 
	# DQP 적용하더라도, 최종 큐비트 매핑이 바뀌지는 않음
	time_ordered_circuit = DQPCircuitData

	# ftqc circuit 이 여러개의 부(sub) 회로로 구성되어 있다면, 각 부회로의 길이의 합이 해당 회로의 depth 가 된다.
	circuit_depth = len(time_ordered_circuit["circuit"])
	kq = circuit_depth * len(DQPCircuitData["initial_mapping"].keys())

	result_circuit = {"system_code": time_ordered_circuit,
		   "qchip": arguments["QChip"],
		   "analysis": {"Qubit": {"Qubit": len(best_final_mapping.keys()), 
		   						  "Layout Size": arguments["QChip"]["dimension"]},
		   				"Function List": function_list,
		   				"Total Function": sum(function_list.values()),
		   				"Circuit Depth": circuit_depth,
		   				"Interaction": best_interaction,
		   				"KQ": kq},
		   	"checkup": checkup_msg}

	if optimal_criterion == "number_locations":
		result_circuit["analysis"].update({
			"Locations": DQPCircuitData["performance"]
		})
		del DQPCircuitData["performance"]

	conn.send(result_circuit)


def count_functions(circuit):
	"""
		function to count the number of quantum operations
	"""
	function_list = collections.defaultdict(int)

	for k, v_list in circuit.items():
		for v in v_list:
			operation = v.split(" ")[0]
			if operation not in ["Barrier", "Barrier-All"]:
				function_list[operation.rsplit("-", 1)[-1]] += 1

	return function_list
			


def evaluate_syscode(list_syscode_commands, optimal_criterion, optimal_performance, 
	circuit_initial_mapping, circuit_final_mapping, qchip_data):
	
	flag_circuit_updated = False

	# optimal circuit 찾기
	# 기준 : circuit_depth, number_gates, number_locations
	if optimal_criterion == "circuit_depth":
		time_ordered_circuit = formatconversion.transform_ordered_syscode(list_syscode_commands, qchip_data=qchip_data)
		circuit_depth = len(time_ordered_circuit.keys())
		
		if circuit_depth < optimal_performance:
			optimal_performance = circuit_depth
			best_circuit = time_ordered_circuit

			# min_data_move = sum(v for k, v in interactions.items() if any("data" in qubit for qubit in [k[0], k[1]]))
		
			best_initial_mapping = copy.deepcopy(circuit_initial_mapping)
			best_final_mapping = copy.deepcopy(circuit_final_mapping)
			# best_interaction = interactions  # FIX: 이 함수에 정의되지 않은 변수, 반환에도 미사용.
			flag_circuit_updated = True

	elif optimal_criterion == "number_gates":
		# gate 수 기준으로 optimal circuit 찾기
		number_instructions = len(list_syscode_commands)

		if number_instructions < optimal_performance:
			optimal_performance = number_instructions
			
			best_circuit = formatconversion.transform_ordered_syscode(list_syscode_commands, qchip_data=qchip_data)
			best_initial_mapping = copy.deepcopy(circuit_initial_mapping)
			best_final_mapping = copy.deepcopy(circuit_final_mapping)
			flag_circuit_updated = True

	else:
		time_ordered_circuit = formatconversion.transform_ordered_syscode(list_syscode_commands, qchip_data=qchip_data)
		temp_mapping = copy.deepcopy(circuit_initial_mapping)
		full_circuit = faultylocation.get_full_circuit(time_ordered_circuit, temp_mapping)
		number_locations = sum(len(instructions) for instructions in list(full_circuit.values()))

		if number_locations < optimal_performance:
			optimal_performance = number_locations
			best_circuit = copy.deepcopy(full_circuit)
			best_initial_mapping = copy.deepcopy(circuit_initial_mapping)
			best_final_mapping = copy.deepcopy(circuit_final_mapping)
			flag_circuit_updated = True

	if flag_circuit_updated:
		return flag_circuit_updated, {
				"performance": optimal_performance, 
				"circuit": best_circuit, 
				"initial_mapping": best_initial_mapping, 
				"final_mapping": best_final_mapping
			}
	else:
		return flag_circuit_updated, None



def manage_synthesize(path_QASM, path_qchip, **kwargs):
	# circuit synthesis 총괄하는 함수
	# inputs 준비 --> DAG, Distance Matrix 생성
	synthesis_option = kwargs.get("synthesis_option")		
	if synthesis_option is None:
		raise error.Error("Error ! Synthesis option is not provided.")

	cost_function = synthesis_option.get("cost")
	if cost_function is None: cost_function = "lap"

	global lap_depth
	lap_depth = synthesis_option.get("lap_depth")
	if lap_depth is not None: lap_depth = int(lap_depth)
	else: lap_depth = 1
	
	global decay_initial
	decay_initial = synthesis_option.get("decay_factor")
	
	if decay_initial is not None: decay_initial = float(decay_initial)
	else: decay_initial = 0.5

	global extended_set_weight
	extended_set_weight = synthesis_option.get("extended_set_weight")
	if extended_set_weight is not None: extended_set_weight = float(extended_set_weight)
	else: extended_set_weight = 0.5
	
	optimal_criterion = synthesis_option.get("optimal_criterion")
	if optimal_criterion is None:
		optimal_criterion = "circuit_depth"

	initial_mapping_option = synthesis_option.get("initial_mapping_option")
	if initial_mapping_option is None:
		initial_mapping_option = "random"

	iteration = synthesis_option.get("iteration")
	if iteration is not None: iteration = int(iteration)
	else: iteration = 10
	
	# write a best circuit to a file
	base_qasm = os.path.splitext(os.path.basename(path_QASM))[0]
	base_qchip = os.path.splitext(os.path.basename(path_qchip))[0]

	initial_mapping = {}
	flag_initial_mapping = False
	file_initial_qubit_mapping = kwargs.get("qubit_table")
	
# 	qubit_table : for initial mapping
# 	homebase : for moveback	
	if file_initial_qubit_mapping is not None:
		if isinstance(file_initial_qubit_mapping, str) and\
			os.path.isfile(file_initial_qubit_mapping):
			json_initial_qubit_mapping = open(file_initial_qubit_mapping).read()
			initial_mapping = json.loads(json_initial_qubit_mapping)
		
		elif isinstance(file_initial_qubit_mapping, dict):
			initial_mapping = file_initial_qubit_mapping

		if len(initial_mapping): flag_initial_mapping = True

# 	quantum chip information
	json_qchip_data = open(path_qchip).read()
	qchip_data = json.loads(json_qchip_data)
	
	qchip_data["qubit_connectivity"] = {int(k): v for k, v in qchip_data["qubit_connectivity"].items()}
	qchip_size = len(qchip_data["qubit_connectivity"].keys())

	qchip_lattice_size = qchip_data.get("dimension")
	if qchip_lattice_size is None:
		qchip_lattice_size = {"height": 1, "width": qchip_size}
	
	retDM, _ = DM.generateDM(qchip_data, "distance")

	# SWAP 게이트 지원 여부
	# SWAP 게이트를 지원하지 않으면, 3 개의 CNOT 으로 생성
	flag_swap = synthesis_option.get("allow_swap")
	if flag_swap is None: flag_swap = True
		
	# 동일 큐빗에 서로 상쇄 가능한 양자 명령들 확인 및 처리 기능
	flag_post_processing = synthesis_option.get("postprocessing")
	if flag_post_processing is None: flag_post_processing = False

	# SABRE 동작 과정에서 SWAP of minimum cost 선택할 확률
	# 나머지 확률로는 임의의 swap 을 선택
	prob_best_swap = synthesis_option.get("prob_best_swap")
	if prob_best_swap is None: prob_best_swap = 0.9
	else: prob_best_swap = float(prob_best_swap)

	allowable_data_interaction = synthesis_option.get("allowable_data_interaction")
	if allowable_data_interaction is None: allowable_data_interaction = 0
	else: allowable_data_interaction = int(allowable_data_interaction)
		
	qubit_info = collections.defaultdict(list)
	flag_encoder_circuit = synthesis_option.get("encoder")

	# pre-analyze a qasm code
	list_qasm_commands, list_algorithm_qubits, cnot_counts = SABRE_utility.analyze_qasm(path_QASM)

	# classify algorithm_qubits into groups according to the qubit array name
	# such as "data", "ancilla", "syndrome"
	for qubit in list_algorithm_qubits:
		tokens_qubit_name = qubit.split("-")
		if len(tokens_qubit_name) == 1: qubit_name = tokens_qubit_name[0]
		elif len(tokens_qubit_name) == 2: qubit_name = tokens_qubit_name[1]
		
		result = parse.compile("{}[{}]").parse(qubit_name)
		
		if result is not None: 
			qubit_name = result[0]
			qubit_info[qubit_name].append(qubit)
		
		else:
			while qubit_name[-1].isdigit(): qubit_name = qubit_name[:-1]
			qubit_info[qubit_name].append(qubit)

		# 프로토콜에 따라서 큐빗 이름의 구조가 다름
        # CNOT, T 게이트 프로토콜의 경우 기존의 큐빗 이름 앞에, LQ1, LQ2 가 붙음 ("LQ1-data", "LQ2-magic" 등)
		# 따라서, 큐빗의 이름을 "-" 로 분리함 -> list
		# list 원소의 갯수가 1개이면, 1-큐빗 연산이므로 (즉, LQ1 같은 factor가 큐빗 이름 앞에 붙지 않은 상태), 0-번째 원소가 큐빗 타입임
		# list 원소의 갯수가 2개이면, 2-큐빗 연산이므로 (즉, LQ1 같은 factor가 큐빗 이름 앞에 붙은 상태), 1-번째 원소가 큐빗 타입임

	# data qubit들은 회로 과정 수행 후, 원래 포지션으로 back 하도록 QASM 일부 수정
	# data qubit list 추출 및 해당 큐빗에 대해서 "MoveBack" 명령 추가
	# case 1: syndrome measurement & clifford gates: data[i] --> data[i]_init
	# case 2: Magic State Preparation: 
	# case 3: T Gate: measure magic state --> data qubit to its home
	
	# flag 변수: moveback 을 수행해야 하는지 아닌지 여부
	flag_moveback = synthesis_option.get("moveback")

	# homebase : data qubit 이 프로토콜 수행후 마지막으로 위치해야 하는 곳
	# homebase 정보를 기반으로 moveback 이 이루어져야 함
	# homebase 가 initial qubit mapping 을 좌우하지 않음
	homebase = synthesis_option.get("homebase")

	list_qubits_moved_back = []
	if flag_moveback:
		# data qubit 에 대해서 moveback 수행
		# homebase 가 지정되어 있지 않으면, 본 합성을 통해서 initial position 으로 지정함
		# homebase 정보가 존재하면, homebase 에 지정된 위치로..
		if homebase is None:
			for qubit in qubit_info["data"]:
				list_qubits_moved_back.append(qubit)
				list_qasm_commands.append([g.str_move, qubit, "{}-init".format(qubit)])
		else:
			for k, v in homebase.items():
				list_qubits_moved_back.append(k)
				list_qasm_commands.append([g.str_move, k, v])


	# create directed acyclic graph from qasm
	# 1. normal case: createDAG
	# 2. encoder : createDAG_2Q_flattened	
	if flag_encoder_circuit is None or flag_encoder_circuit is False:
		finalDAG = DirectedAcyclicGraph.createDAG(list_qasm_commands, algorithm_qubits=list_algorithm_qubits)
	else:
		finalDAG = DirectedAcyclicGraph.createDAG_2Q_flattened(list_qasm_commands, algorithm_qubits=list_algorithm_qubits)

	# SABRE backward direction 에서는 MoveBack 명령 반응하지 않기 위해서 MoveBack 명령 삭제
	# QASM 에서 "MoveBack" 명령 삭제: 
	if flag_moveback:
		# data 큐빗에 대해서 추가하였던 moveback 삭제
		if homebase is None:
			for qubit in list_qubits_moved_back:
				list_qasm_commands.remove([g.str_move, qubit, "{}-init".format(qubit)])

		else:
			for qubit in list_qubits_moved_back:
				list_qasm_commands.remove([g.str_move, qubit, homebase[qubit]])	

	# the backward direction graph traversal 은 회로의 초기 연산들에 대한 최적의 매핑을 찾는 것이 주요한 목적이니까
	# 매우 핵심적인 부분은 아님
	secondDAG = DirectedAcyclicGraph.createDAG(reversed(list_qasm_commands), algorithm_qubits=list_algorithm_qubits)
	firstDAG = DirectedAcyclicGraph.createDAG(list_qasm_commands, algorithm_qubits=list_algorithm_qubits)
	
	# setting for parallel processing
	# number of worker
	number_workers = synthesis_option.get("number_workers")
	
	if number_workers is not None:
		number_workers = int(number_workers)
	else:
		number_workers = max(1, int((os.cpu_count() or 1)/2))

	if iteration < 1 or number_workers < 1:
		raise ValueError("iteration and number_workers must be positive")
	if float(synthesis_option.get("traversal_timeout", 10)) <= 0:
		raise ValueError("traversal_timeout must be positive")

	args = {"QChip": qchip_data,
			"search_config": (lap_depth, decay_initial, extended_set_weight), 
			"DM": retDM, 
			"qubit_info": qubit_info, 
			"initial_mapping": initial_mapping,
			"initial_mapping_option": initial_mapping_option,
			"period": synthesis_option.get("period"),
			"firstDAG": firstDAG, 
			"secondDAG": secondDAG,
			"finalDAG" : finalDAG,
			"cost": cost_function, 
			"allow_swap": flag_swap,
			"allowable_data_interaction": allowable_data_interaction,
			"prob_best_swap": prob_best_swap,
			"homebase": homebase}

	print("number of workers = {}".format(number_workers))
	print("SABRE iteration for each worker = {}".format(iteration))

	options = {"cnot_counts": cnot_counts,
			   "iteration": iteration,
			   "optimal_criterion": optimal_criterion,
			   "synthesis_option": synthesis_option}
	
	list_conns = {}
	for worker_id in range(number_workers):
		parent_conn, child_conn = multiprocessing.Pipe(duplex=False)
		list_conns[worker_id] = {"parent": parent_conn, "child": child_conn}

	jobs = [multiprocessing.Process(target=synthesize, 
									args=(args, options, worker_id, list_conns[worker_id]["child"])) 
			for worker_id in range(number_workers)]
	
	# OPTIMIZATION: busy polling 대신 OS 연결/프로세스 종료 이벤트 대기.
	# 실패한 worker도 감지하여 결과가 오지 않는 무한 대기를 방지한다.
	list_results = []
	pending = {}
	bar = Bar('Worker-Done', max=number_workers)
	try:
		for wid, job in enumerate(jobs):
			job.start()
			list_conns[wid]["child"].close()
			pending[list_conns[wid]["parent"]] = wid
		while pending:
			ready = wait(list(pending) + [jobs[wid].sentinel for wid in pending.values()])
			for connection in list(pending):
				wid = pending[connection]
				if connection in ready:
					try:
						msg = connection.recv()
					except EOFError as exc:
						raise RuntimeError("SABRE worker {} failed without a result".format(wid)) from exc
					if msg is SENTINEL:
						raise RuntimeError("SABRE worker {} returned no result".format(wid))
					list_results.append(msg)
					del pending[connection]
					bar.next()
				elif jobs[wid].sentinel in ready:
					raise RuntimeError("SABRE worker {} exited without a result".format(wid))
		for job in jobs:
			job.join()
			if job.exitcode != 0:
				raise RuntimeError("SABRE worker exited with code {}".format(job.exitcode))
	finally:
		bar.finish()
		for job in jobs:
			if job.pid is not None:
				if job.is_alive():
					job.terminate()
				job.join()
				job.close()
		for conns in list_conns.values():
			conns["child"].close()
			conns["parent"].close()

	best_performance = math.inf
	best_circuit = None

	# performance_optimality =  # FIX: 미완성 대입문으로 인한 SyntaxError 제거.

	metric = metric_map[optimal_criterion]

	# 동일한 성능을 가진 결과중 첫번째 결과
	best_circuit = min(list_results, key=lambda process: process["analysis"][metric])
	best_performance = best_circuit["analysis"][metric]
	
	return best_circuit


# 프로세스 별로는 게이트 수 기준으로 최적을 고르고... 
# 각 프로세스의 결과를 비교할 때는.. number_locations 으로.. 


if __name__ == "__main__":
	multiprocessing.freeze_support()
	path_qasm = os.path.join("../DB-Assembly", "prepz_gate.qasmf")

	synthesis_option={"goal": "system_code", "lap_depth": 1, "iteration": 1, "cost": "nnc", "moveback": True,
						"optimal_criterion" : "number_locations", 
						"initial_mapping_option": "random",
						"decay_factor": 0.01, 
						"number_workers": 1,
						"prob_best_swap": 0.99,
						"allowable_data_interaction": 0,
						"flag_encoder":True}
	
	import layout_generator

	for target_arch in [2]:
		if target_arch == 3:	
			layout_size = {"height": 3, "width": 3, "length": 4}
		elif target_arch in [2, 21, 23]:
			layout_size = {"height": 5, "width": 6, "length": 1}
		elif target_arch == 0:
			layout_size = {"height": 15, "width": 1, "length": 1}

		qchip_layout = layout_generator.generate_regular_qchip_architecture("../DB-QChip", layout_size, 
						architecture=target_arch)

		ret = manage_synthesize(path_qasm, qchip_layout.get("result_file"), 
									synthesis_option=synthesis_option)
		
		file_circuit = "protocol_PrepZ_SM-{}.json".format(target_arch)

		with open(file_circuit, "w") as outfile:
			json.dump(ret, outfile, sort_keys=True, indent=4, separators=(',', ' : '))

		ftcheckup.checkup_fault_tolerance(ret["system_code"], 
					ret["qchip"]["dimension"], 
					write_file=True,
					mapping="ftqc",
					qchip_architecture=2)
