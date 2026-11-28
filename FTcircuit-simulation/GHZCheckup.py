"""Steane 논리 GHZ 상태를 검사할 stabilizer 연산자 구성."""

import stim

from hamming_decoder import parity_check_steane


def make_ghz_stabilizers(collection_circuits, physical_qubit_table):
    """최종 noiseless QEC 이후에 검사할 연산자 목록을 반환한다.

    physical_qubit_table[블록 좌표][블록 내부 주소]는 전역 물리 주소다.
    마지막 QEC 회로인 Check_Z의 final_mapping으로 data0~data6을 찾는다.

    반환값:
        code_stabilizers: 블록별 X형 3개, Z형 3개 순서의 총 6*n개.
        ghz_stabilizers: 인접 블록의 논리 ZZ n-1개, 전체 논리 X 곱 1개.

    블록 순서는 (row, column) 정렬 순서다. 모든 연산자의 목표 고유값은 +1.
    이 함수는 연산자만 만들며, 양자 상태의 생성·측정·복구는 하지 않는다.
    """
    block_order = sorted(physical_qubit_table)
    if len(block_order) < 2:
        raise ValueError("GHZ 검사에는 논리 블록이 2개 이상 필요합니다.")

    # 최종 Check_Z가 끝난 시점의 데이터 위치를 사용한다.
    final_mapping = collection_circuits["Check_Z"]["system_code"]["final_mapping"]

    # block_data_qubits[b][i]: b번째 블록 data_i의 전역 물리 주소.
    block_data_qubits = []
    for block in block_order:
        data_qubits = []
        for i in range(7):
            local_address = final_mapping[f"data{i}"]
            global_address = physical_qubit_table[block][local_address]
            data_qubits.append(global_address)
        block_data_qubits.append(data_qubits)

    # 주소가 연속적이지 않아도 최대 전역 주소까지 표현할 수 있게 만든다.
    num_physical_qubits = 1 + max(
        address
        for local_to_global in physical_qubit_table.values()
        for address in local_to_global.values()
    )

    def make_pauli_operator(basis, qubits):
        # 기본값은 모든 위치가 I. 지정한 데이터 위치에만 X 또는 Z를 놓는다.
        operator = stim.PauliString(num_physical_qubits)
        for qubit in qubits:
            operator[qubit] = basis
        return operator

    # 1. 각 블록의 코드 공간 검사: H의 각 행에서 1인 위치를 선택한다.
    # 예: [1,0,1,0,1,0,1] -> data0, data2, data4, data6에 X 또는 Z.
    code_stabilizers = []
    for data_qubits in block_data_qubits:
        for basis in ("X", "Z"):
            for row in parity_check_steane:
                support = [data_qubits[i] for i, bit in enumerate(row) if bit == 1]
                code_stabilizers.append(make_pauli_operator(basis, support))

    # 2. 논리 Z 상관관계: Z_L(0)Z_L(1), Z_L(1)Z_L(2), ...
    # Steane의 논리 Z는 데이터 7개에 Z를 적용한 곱으로 표현한다.
    ghz_stabilizers = []
    for b in range(len(block_data_qubits) - 1):
        support = block_data_qubits[b] + block_data_qubits[b + 1]
        ghz_stabilizers.append(make_pauli_operator("Z", support))

    # 3. 논리 위상 상관관계: X_L(0)X_L(1)...X_L(n-1).
    # 모든 블록의 데이터에 X를 놓고, ancilla 위치는 I로 유지한다.
    all_data_qubits = [qubit for block in block_data_qubits for qubit in block]
    ghz_stabilizers.append(make_pauli_operator("X", all_data_qubits))

    return code_stabilizers, ghz_stabilizers
