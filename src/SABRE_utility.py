
import re
import collections
from math import *
from icecream import ic
import error
import globalVariable as g

from gatelist import *

get_bigger = lambda a, b: a if a > b else b
get_smaller = lambda a, b: a if a < b else b

parser = re.compile(r"[\{\[\]a-zA-Z0-9_.*/\->\+}]+")

def analyze_qasm(path_QASM):
	"""
		function to extract list_qasm_commands, list_algorithm_qubits from QASM
	"""
	list_qasm_commands = []
	list_algorithm_qubits = set([])
	cnot_counts = 0
	lines = 0
	
	with open(path_QASM, "r") as infile:
		for line in infile:
			lines+=1
			token = parser.findall(line)
			
			if not len(token): continue
			list_qasm_commands.append(token)
			
			if token[0] in [g.str_gate_cnot, g.str_gate_cz, g.str_gate_cy, g.str_gate_swap, g.str_gate_cphase, g.str_gate_rzz]: 
				cnot_counts+=1
				if token[0] == g.str_gate_swap: cnot_counts+=2
				list_algorithm_qubits.add(token[-1])
				list_algorithm_qubits.add(token[-2])

			elif token[0] in ["Cbit", g.str_barrier_all]: continue

			elif token[0] in [g.str_barrier]:
				for qubit in token[1:]:
					list_algorithm_qubits.add(qubit)

			elif token[0] in [g.str_gate_measz, g.str_gate_measx]:
				# measZ(X) qubit -> cbit
				list_algorithm_qubits.add(token[1])

			else:
				# 1-qubit gate : pauli, rotations
				list_algorithm_qubits.add(token[-1])


	if not len(list_algorithm_qubits):
		with open(path_QASM, "r") as infile:
			for line in infile:
				token = parser.findall(line)
				if not len(token): continue
				
				if token[0] in [g.str_gate_cnot, g.str_gate_cz, g.str_gate_cy, g.str_gate_cphase, g.str_gate_rzz,g.str_gate_swap]: 
					cnot_counts+=1
					if token[0] == g.str_gate_swap: cnot_counts+=2
					
					list_algorithm_qubits.add(token[-1])
					list_algorithm_qubits.add(token[-2])

				elif token[0] in [g.str_barrier]:
					for qubit in token[1:]:
						list_algorithm_qubits.add(qubit)

				elif token[0] in [g.str_gate_measz, g.str_gate_measx]:
					# measZ(X) qubit -> cbit
					list_algorithm_qubits.add(token[1])

				else:
					list_algorithm_qubits.add(token[-1])

	list_algorithm_qubits = list(set(list_algorithm_qubits))

	return list_qasm_commands, list_algorithm_qubits, cnot_counts

