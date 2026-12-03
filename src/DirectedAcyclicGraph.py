# -*-coding:utf-8-*-

import networkx as nx
import collections
import itertools
import parse
from pprint import pprint
# import matplotlib.pyplot as plt  # OPTIMIZATION: 시각화는 주석 처리되어 있어 로딩 불필요.

import globalVariable as g
import error
from icecream import ic
from gatelist import *

g.initialize_globals()

pattern_rotation_angle = parse.compile("{}({})")

def createDAG_2Q_flattened(list_qasm, **kwargs):
	"""
		create DAG for FT encoding protocol
		논리적으로, 게이트간의 연결 구조가 필요없음
		forest 구조 처럼, 헤드 & 리프 구조_
	"""
	DAG = nx.DiGraph()

	# 노드 증가할 때 마다 1씩 increment
	node_index = 0
	# for new 1Q gate
	list_nodes_associated_with_qubit_for_1Q = collections.defaultdict(list)
	# for new 2Q gate
	list_nodes_associated_with_qubit_for_2Q = collections.defaultdict(list)

	# 나중에 DAG 만들때, 연결관계 삽입
	list_nodes_connection = []
	# root nodes in DAG
	list_root_nodes = []
	list_qubits = []

	# 이후 2-큐비트 게이트들과 연결을 맺을 기준이 되는 노드 id
	list_parent_id = {}

	if "goal" in kwargs: goal = kwargs["goal"]
	else: goal = "dag"

	algorithm_qubits = kwargs.get("algorithm_qubits")

	for tokens in list_qasm:
		if tokens[0] in [g.str_gate_cnot, g.str_gate_cz, g.str_gate_cy, g.str_move_back, 
							g.str_move, g.str_gate_cx, g.str_gate_swap,
							g.str_gate_cphase, g.str_gate_rzz]:
			
			if tokens[0] in [g.str_gate_cphase, g.str_gate_rzz]:
				angle, ctrl, trgt = tokens[1:4]
				DAG.add_node(node_index, gate=tokens[0], angle=angle, ctrl=ctrl, trgt=trgt, id=node_index)

			else:
				# DAG 노드 생성
				ctrl, trgt = tokens[1:3]
				DAG.add_node(node_index, gate=tokens[0], ctrl=ctrl, trgt=trgt, id=node_index)
				
			# current 노드가 DAG의 root 인지 확인하기 위한 flag
			flag_children = False

			# current 노드로 연결되는 부모 노드가 있는지 확인하는 단계
			# 공유하는 큐빗의 유무로 부모-자식 관계 결정됨
			if len(list_nodes_associated_with_qubit_for_2Q[ctrl]):
				flag_children = True
				parent_node_id = list_nodes_associated_with_qubit_for_2Q[ctrl][-1]
				# parent_node_id = list_parent_id[ctrl]
				list_nodes_connection.append((parent_node_id, node_index))

			# ctrl/trgt 큐빗을 공유하는 그래프 상의 마지막 노드에 현재 노드 추가
			list_nodes_associated_with_qubit_for_1Q[ctrl].append(node_index)

			# move 의 경우, trgt 가 "measurement_qubit" 이면, trgt 에 대해서는 무시함
			if tokens[0] not in [g.str_move] and trgt != "measurement_qubit":
				if len(list_nodes_associated_with_qubit_for_2Q[trgt]):
					flag_children = True
					parent_node_id = list_nodes_associated_with_qubit_for_2Q[trgt][-1]
					# parent_node_id = list_parent_id[ctrl]
					list_nodes_connection.append((parent_node_id, node_index))

				list_nodes_associated_with_qubit_for_1Q[trgt].append(node_index)

			# 부모 노드 없으면, 현재 노드가 root 노드에 해당함
			if not flag_children:
				list_root_nodes.append(DAG.nodes[node_index])
	

		elif tokens[0] in g.list_one_qubit_gates:
			# measurement
			if tokens[0] in [g.str_gate_measz, g.str_gate_measx]:
				arguments = []
				
				cbit = None
				if len(tokens) == 2:
					trgt = tokens[1]
				elif len(tokens) == 3:
					trgt, cbit = tokens[1:]
				else:
					trgt, cbit, *arguments = tokens[1::2]

				if not len(arguments):
					DAG.add_node(node_index, gate=tokens[0], trgt=trgt, cbit=cbit, id=node_index)

				else:
					for value in arguments:
						if isinstance(value, int):
							DAG.add_node(node_index, gate=tokens[0], trgt=trgt, cbit=cbit, id=node_index, expected=value)
						else:
							DAG.add_node(node_index, gate=tokens[0], trgt=trgt, cbit=cbit, id=node_index, role=value)

			# rotational gate
			elif tokens[0] in [g.str_gate_rz, g.str_gate_rx, g.str_gate_ry, g.str_gate_phase]:
				angle, trgt = tokens[1:]
				# QASM 구조가 Gate qubit angle 순 (이전 버전) 이면, Gate angle qubit 순으로 바꿔 해석함
				# 즉, qubit 과 angle 을 서로 교환함
				try:
					if type(eval(trgt)) == float: angle, trgt = trgt, angle
				except: pass
				finally:
					DAG.add_node(node_index, gate=tokens[0], trgt=trgt, angle=angle, id=node_index)

			elif tokens[0] in [g.str_gate_u]:
				# u 게이트 (IBM QX 경우) 이면, 세 각도가 모두 입력됨
				angle_x, angle_y, angle_z, trgt = tokens[1:]
				DAG.add_node(node_index, gate=tokens[0], trgt=trgt,
										angle={"x":angle_x, "y":angle_y, "z": angle_z}, id=node_index)
			
			# else Hadamard, Pauli..
			else:
				trgt = tokens[1]
				DAG.add_node(node_index, gate=tokens[0], trgt=trgt, id=node_index)	

			flag_children = False

			# 1Q 게이트 추가 삽입을 위해서
			if len(list_nodes_associated_with_qubit_for_1Q[trgt]):
				flag_children = True
				parent_node_id = list_nodes_associated_with_qubit_for_1Q[trgt][-1]
				list_nodes_connection.append((parent_node_id, node_index))

			list_parent_id[trgt] = node_index

			if not flag_children:
				list_root_nodes.append(DAG.nodes[node_index])


			list_nodes_associated_with_qubit_for_1Q[trgt].append(node_index)
			list_nodes_associated_with_qubit_for_2Q[trgt].append(node_index)

		elif tokens[0] == g.str_barrier:
			list_qubits = tokens[1:]
			DAG.add_node(node_index, gate=g.str_barrier, trgt=list_qubits, id=node_index)

			# 큐빗 목록상의 개별 큐빗들에 대해서...
			# 해당 큐빗에 대해서 선행 inst 가 존재한다면.. current node 를 선행 노드에 연결
			# 없으면.. 없는 부분에 대해서는 root 로 넣어줘야 함

			temp_counter = 0
			for qubit in list_qubits:
				if len(list_nodes_associated_with_qubit_for_1Q[qubit]):
					parent_node_id = list_nodes_associated_with_qubit_for_1Q[qubit][-1]
					list_nodes_connection.append((parent_node_id, node_index))
					temp_counter += 1

				list_nodes_associated_with_qubit_for_1Q[qubit].append(node_index)
				list_nodes_associated_with_qubit_for_2Q[qubit].append(node_index)

			if not temp_counter:
				list_root_nodes.append(DAG.nodes[node_index])

		elif tokens[0] in [g.str_barrier_all]:
			DAG.add_node(node_index, gate=tokens[0], id=node_index)

			temp_counter = 0
			for qubit in algorithm_qubits:
				if len(list_nodes_associated_with_qubit_for_1Q[qubit]):
					parent_node_id = list_nodes_associated_with_qubit_for_1Q[qubit][-1]
					# 이전 노드와 지금 노드를 연결시켜주는 부분
					list_nodes_connection.append((parent_node_id, node_index))
					temp_counter+=1

				list_nodes_associated_with_qubit_for_1Q[qubit].append(node_index)
				list_nodes_associated_with_qubit_for_2Q[qubit].append(node_index)

			if not temp_counter:
				list_root_nodes.append(DAG.nodes[node_index])

		elif tokens[0] in ["Qubit", "Cbit"]: pass
			# trgt = tokens[1]
			# DAG.add_node(node_index, gate=tokens[0], trgt=trgt, id=node_index)
			# list_root_nodes.append(DAG.nodes[node_index])

		else:
			raise error.Error("Error Happened : Not recognized instruction -> {}".format(tokens))

		node_index+=1

	# for i in DAG.nodes:
	# 	ic(DAG.nodes[i])

	# ic(list_nodes_connection)

	# directed acyclic graph 그래프 연결...
	DAG.add_edges_from(list_nodes_connection)
	# nx.draw_shell(DAG, with_labels=True, font_weight='bold')
	# nx.draw(DAG, cmap=plt.get_cmap('jet'))
	# plt.show()

	return {"DAG": DAG, "roots": list_root_nodes}


def createDAG(list_qasm, **kwargs):

	DAG = nx.DiGraph()

	# 노드 증가할 때 마다 1씩 increment
	node_index = 0
	list_nodes_associated_with_qubit = collections.defaultdict(list)
	list_nodes_connection = []
	list_root_nodes = []
	list_qubits = []

	if "goal" in kwargs: goal = kwargs["goal"]
	else: goal = "dag"

	algorithm_qubits = kwargs.get("algorithm_qubits")

	for tokens in list_qasm:
		# 2-qubit gates
		if tokens[0] in [g.str_gate_cnot, g.str_gate_cx, g.str_gate_cz, g.str_gate_cy, 
							g.str_move_back, g.str_move, g.str_gate_swap,
							g.str_gate_cphase, g.str_gate_rzz]:
			qubits = tokens[-2:]
			if tokens[0] in [g.str_gate_cphase, g.str_gate_rzz]:
				angle = tokens[1]
				ctrl, trgt = qubits[:]
				DAG.add_node(node_index, gate=tokens[0], angle=angle, ctrl=ctrl, trgt=trgt, id=node_index)

			else:
				# DAG 노드 생성
				ctrl, trgt = qubits[:]
				DAG.add_node(node_index, gate=tokens[0], ctrl=ctrl, trgt=trgt, id=node_index)
				
			# current 노드가 DAG의 root 인지 확인하기 위한 flag
			flag_children = False

			# current 노드로 연결되는 부모 노드가 있는지 확인하는 단계
			# 공유하는 큐빗의 유무로 부모-자식 관계 결정됨
			if len(list_nodes_associated_with_qubit[ctrl]):
				flag_children = True
				parent_node_id = list_nodes_associated_with_qubit[ctrl][-1]
				list_nodes_connection.append((parent_node_id, node_index))

			# ctrl/trgt 큐빗을 공유하는 그래프 상의 마지막 노드에 현재 노드 추가
			list_nodes_associated_with_qubit[ctrl].append(node_index)

			# move 의 경우, trgt 가 "measurement_qubit" 이면, trgt 에 대해서는 무시함
			if tokens[0] not in [g.str_move] and trgt != "measurement_qubit":
				if len(list_nodes_associated_with_qubit[trgt]):
					flag_children = True
					parent_node_id = list_nodes_associated_with_qubit[trgt][-1]
					list_nodes_connection.append((parent_node_id, node_index))

				list_nodes_associated_with_qubit[trgt].append(node_index)

			# 부모 노드 없으면, 현재 노드가 root 노드에 해당함
			if not flag_children:
				list_root_nodes.append(DAG.nodes[node_index])
	
		elif tokens[0] in g.list_one_qubit_gates:
			# measurement

			if tokens[0] in [g.str_gate_measz, g.str_gate_measx]:
				arguments = []
				
				cbit = None
				if len(tokens) == 2:
					trgt = tokens[1]
				elif len(tokens) == 3:
					trgt, cbit = tokens[1:]
				else:
					trgt, cbit, *arguments = tokens[1::2]

				if not len(arguments):
					DAG.add_node(node_index, gate=tokens[0], trgt=trgt, cbit=cbit, id=node_index)

				else:
					for value in arguments:
						if isinstance(value, int):
							DAG.add_node(node_index, gate=tokens[0], trgt=trgt, cbit=cbit, id=node_index, expected=value)
						else:
							DAG.add_node(node_index, gate=tokens[0], trgt=trgt, cbit=cbit, id=node_index, role=value)

			# rotational gate

			elif tokens[0] in [g.str_gate_rz, g.str_gate_rx, g.str_gate_ry, g.str_gate_phase,
				g.str_gate_r, g.str_gate_u]:
				*angle, trgt = tokens[1:]
				
				# if len(angle) == 1:	
				# QASM 구조가 Gate qubit angle 순 (이전 버전) 이면, Gate angle qubit 순으로 바꿔 해석함
				# 즉, qubit 과 angle 을 서로 교환함
				# try:
				# 	if type(eval(trgt)) == float: angle, trgt = trgt, angle
				# except: pass
				# finally:
				DAG.add_node(node_index, gate=tokens[0], trgt=trgt, angle=angle, id=node_index)
				
			# elif tokens[0] in [g.str_gate_u]:
			# 	# u 게이트 (IBM QX 경우) 이면, 세 각도가 모두 입력됨
			# 	angle_x, angle_y, angle_z, trgt = tokens[1:]
			# 	DAG.add_node(node_index, gate=tokens[0], trgt=trgt,
			# 							angle={"x":angle_x, "y":angle_y, "z": angle_z}, id=node_index)
			
			# else Hadamard, Pauli..
			else:
				trgt = tokens[1]
				DAG.add_node(node_index, gate=tokens[0], trgt=trgt, id=node_index)	

			flag_children = False

			if len(list_nodes_associated_with_qubit[trgt]):
				flag_children = True
				parent_node_id = list_nodes_associated_with_qubit[trgt][-1]
				list_nodes_connection.append((parent_node_id, node_index))

			if not flag_children:
				list_root_nodes.append(DAG.nodes[node_index])

			list_nodes_associated_with_qubit[trgt].append(node_index)

		elif tokens[0] == g.str_barrier:
			list_qubits = tokens[1:]
			DAG.add_node(node_index, gate=g.str_barrier, trgt=list_qubits, id=node_index)

			# 큐빗 목록상의 개별 큐빗들에 대해서...
			# 해당 큐빗에 대해서 선행 inst 가 존재한다면.. current node 를 선행 노드에 연결
			# 없으면.. 없는 부분에 대해서는 root 로 넣어줘야 함

			temp_counter = 0
			for qubit in list_qubits:
				if len(list_nodes_associated_with_qubit[qubit]):
					parent_node_id = list_nodes_associated_with_qubit[qubit][-1]
					list_nodes_connection.append((parent_node_id, node_index))
					temp_counter += 1

				list_nodes_associated_with_qubit[qubit].append(node_index)

			if not temp_counter:
				list_root_nodes.append(DAG.nodes[node_index])

		elif tokens[0] in [g.str_barrier_all]:
			DAG.add_node(node_index, gate=tokens[0], id=node_index)

			temp_counter = 0
			for qubit in algorithm_qubits:
				if len(list_nodes_associated_with_qubit[qubit]):
					parent_node_id = list_nodes_associated_with_qubit[qubit][-1]
					# 이전 노드와 지금 노드를 연결시켜주는 부분
					list_nodes_connection.append((parent_node_id, node_index))
					temp_counter+=1

				list_nodes_associated_with_qubit[qubit].append(node_index)

			if not temp_counter:
				list_root_nodes.append(DAG.nodes[node_index])

		elif tokens[0] in ["Release"]:
			# qubit array 이름은 tokens[1]
			# 해당 qubit array 의 모든 인덱스에 대해서, Release 하는 명령을 추가함
			
			# array 이름
			target_qubit_array_name = tokens[1]
			# 현재까지 사용된 큐빗들 목록 : list_nodes_associated_with_qubit.keys()
			
			if len(list_nodes_associated_with_qubit.keys()):
				for qubit in list_nodes_associated_with_qubit.keys():
					if target_qubit_array_name in qubit:
						DAG.add_node(node_index, gate="Release", trgt=qubit, id=node_index)
					
						flag_children = False
						if len(list_nodes_associated_with_qubit[qubit]):
							flag_children = True
							parent_node_id = list_nodes_associated_with_qubit[qubit][-1]
							list_nodes_connection.append((parent_node_id, node_index))
					
						if not flag_children:
							list_root_nodes.append(DAG.nodes[node_index])
						
						list_nodes_associated_with_qubit[qubit].append(node_index)
	
						node_index+=1

			else:
				DAG.add_node(node_index, gate="Release", trgt=target_qubit_array_name, id=node_index)
				list_root_nodes.append(DAG.nodes[node_index])
				node_index+=1

		elif tokens[0] in ["Qubit", "Cbit"]: pass
		
		else:
			parsed_result = pattern_rotation_angle.parse(tokens[0])
			if parsed_result is not None:
				gate, angle = parsed_result[:]
				trgt_qubit = tokens[-1]

				DAG.add_node(node_index, gate=gate, trgt=trgt_qubit, angle=angle, id=node_index)
				
				flag_children = False

				if len(list_nodes_associated_with_qubit[trgt]):
					flag_children = True
					parent_node_id = list_nodes_associated_with_qubit[trgt][-1]
					list_nodes_connection.append((parent_node_id, node_index))

				if not flag_children:
					list_root_nodes.append(DAG.nodes[node_index])

				list_nodes_associated_with_qubit[trgt].append(node_index)
			else:
				raise error.Error("Error Happened : Not recognized instruction -> {}".format(tokens))

		node_index+=1

	# directed acyclic graph 그래프 연결...
	DAG.add_edges_from(list_nodes_connection)

	# nx.draw_shell(DAG, with_labels=True, font_weight='bold')
	# nx.draw(DAG, cmap=plt.get_cmap('jet'))
	# plt.show()

	return {"DAG": DAG, "roots": list_root_nodes}



def get_parent_from_node(DAG, node, depth):
	'''
		function to return ancestors in depth steps from the current node
	'''
	parents = collections.defaultdict(list)
	parents[0] = [node]

	for i in range(depth):
		if i in parents.keys() and len(parents[i]):
			for j in parents[i]:
				parents[i+1].extend(list(DAG.predecessors(j)))

	list_parents = list(itertools.chain.from_iterable(parents.values()))
	list_parents.remove(node)

	return list_parents



def get_children_from_node(DAG, node, depth):
	'''
		DAG의 특정 노드로 부터 depth 만큼 아래의 노드 return
		Extended Set E 생성하기 위해 필요한 함수
	'''
	children = collections.defaultdict(list)
	children[0] = [node["id"]]

	for i in range(depth):
		if i in children.keys() and len(children[i]):
			for j in children[i]:
				children[i+1].extend(list(DAG.successors(j)))

	list_children = list(itertools.chain.from_iterable(children.values()))
	list_children.remove(node["id"])

	return list_children
