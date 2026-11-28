
import os
import sys
import collections
from icecream import ic

from simulate_stabilizer_circuit_stim import run_circuit_stim
from hamming_decoder import decode_steane_code
from utility import display_braket_notation
import math


def perform_steane_QEC(stim_object, error_factor, collection_circuits, noise_frame, **kwargs):
	'''
		perform full QEC (steane method) : check-Z + check-X
	'''
	global_qubit_mapping = kwargs.get("global_qubit_mapping", None)
	logical_qubit_indices = kwargs.get("logical_qubit_index")
	logical_qubit_block_array = kwargs.get("logical_qubit_block_array")

	noise_model = kwargs.get("noise_model", "circuit-level")
	limit_error = kwargs.get("limit_error", math.inf)
	error_source = kwargs.get("error_source", list())
	qec_iteration = kwargs.get("qec_iteration", 1)

	recovery = None
	recovery_candidates = collections.defaultdict(int)

	syndrome_error = 0
	error_count = 0

	for it in range(qec_iteration):
		# check-Z : prepX + check-Z

		# preparation of ancilla for check X : prepZ + check_X (cnot anc to data + measX)
		# assumption: noise free ancilla state 
		while True:
			stim_object, result, noise_frame, temp_error_source = run_circuit_stim(stim_object,
							collection_circuits["Prep-Anc-Plus"]["system_code"], 
							error_rate=error_factor,
							noise_frame=noise_frame,
							global_qubit_mapping=global_qubit_mapping,
							logical_qubit_index=logical_qubit_indices,
							limit_error=max(0, limit_error-len(error_source)),
							# limit_error=limit_error,
							noise_model=noise_model)
			
			if result.get("checkup0") == 0: 
				break
		
		# ancilla state 생성 과정에서 발생한 오류를 global 오류 목록에 포함
		error_source+=temp_error_source

		# check - X
		stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object, 
							collection_circuits["Check_X"]["system_code"], 
							error_rate=error_factor, 
							noise_frame=noise_frame,
							error_source=error_source,
							global_qubit_mapping=global_qubit_mapping,
							logical_qubit_index=logical_qubit_indices,
							limit_error=limit_error,
							noise_model=noise_model)
		
		# 신드롬 측정 값 정렬
		sorted_syndrome = sorted(result.items(), key = lambda item: item[0])
		syndrome_vector = [v[1] for v in sorted_syndrome]

	# error correction
		# syndrome 가지고, 오류 추정 --> recovery operator
		temp_recovery = decode_steane_code(syndrome_vector)
		recovery_candidates[temp_recovery]+=1

	if len(recovery_candidates.items()) > 1: syndrome_error+=1
	recovery = max(recovery_candidates, key=recovery_candidates.get)
	
	if recovery is not None:
		# global_qubit_mapping 이 주어지지 않는 것은 1-큐비트 블럭 다룰때..
		if global_qubit_mapping is None:
			recovery_target_qubit = collection_circuits["Check_X"]["system_code"]["final_mapping"]["data{}".format(recovery)]

		# multi-qubit block 다룰때는 global_qubit_mapping 이 주어짐
		else:
			# 고쳐야 할 큐비트 : "data{}.format(recovery)""
			qubit_mapping = collection_circuits["Check_X"]["system_code"]["final_mapping"]
			recovery_target_qubit_at_origin = qubit_mapping["data{}".format(recovery)]

			my_index = logical_qubit_indices[0]
			recovery_target_qubit = global_qubit_mapping[my_index][recovery_target_qubit_at_origin]

		stim_object.x(recovery_target_qubit)
		noise_frame[recovery_target_qubit][0] ^= 1

	recovery_candidates.clear()


	for it in range(qec_iteration):
		# check-X : prepZ + check-X

		# preparation of ancilla for check z : prepX + cnot data to anc + measZ
		# assumption: noise free ancilla state 
		while True:
			stim_object, result, noise_frame, temp_error_source = run_circuit_stim(stim_object,
							collection_circuits["Prep-Anc-Zero"]["system_code"], 
							error_rate=error_factor,
							noise_frame=noise_frame,
							global_qubit_mapping=global_qubit_mapping, 
							logical_qubit_index=logical_qubit_indices,
							# limit_error=limit_error,
							limit_error=max(0, limit_error-len(error_source)),
							noise_model=noise_model)

			if result.get("checkup0") == 0: 
				break

		error_source+=temp_error_source

		# check-Z 
		stim_object, result, noise_frame, error_source = run_circuit_stim(stim_object, 
							collection_circuits["Check_Z"]["system_code"], 
							error_rate=error_factor, 
							noise_frame=noise_frame,
							error_source=error_source,
							global_qubit_mapping=global_qubit_mapping,
							logical_qubit_index=logical_qubit_indices,
							limit_error=limit_error,
							noise_model=noise_model)

		# 신드롬 측정 값 정렬
		sorted_syndrome = sorted(result.items(), key = lambda item: item[0])
		syndrome_vector = [v[1] for v in sorted_syndrome]

		temp_recovery = decode_steane_code(syndrome_vector)
		recovery_candidates[temp_recovery]+=1

		# collecting syndrome pattern : 추후 syndrome pattern 으로 부터 노이즈 정보 추출하는 연구 할 때..
		# readout_data[str_syndrome]+=1

	if len(recovery_candidates.items()) > 1: syndrome_error+=1
	recovery = max(recovery_candidates, key=recovery_candidates.get)

	if recovery is not None:
		if global_qubit_mapping is None:
			recovery_target_qubit = collection_circuits["Check_Z"]["system_code"]["final_mapping"]["data{}".format(recovery)]
		else:
			qubit_mapping = collection_circuits["Check_Z"]["system_code"]["final_mapping"]
			recovery_target_qubit_at_origin = qubit_mapping["data{}".format(recovery)]
			my_index = logical_qubit_indices[0]
			recovery_target_qubit = global_qubit_mapping[my_index][recovery_target_qubit_at_origin]

		stim_object.z(recovery_target_qubit)
		noise_frame[recovery_target_qubit][1] ^= 1
	
	return syndrome_error, error_source

