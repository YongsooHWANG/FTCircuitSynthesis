# Logical circuit simulation

Steane 코드 기반 논리 상태 준비, CNOT, SWAP, GHZ 시뮬레이션의 독립 실행용 구성입니다.

## 설치

Python 3.13 환경에서 검증했습니다. 이 디렉토리에서 실행하세요.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Windows에서는 가상환경 활성화에 `.venv\Scripts\activate`를 사용합니다.

## 실행

먼저 적은 반복 횟수로 실행할 수 있습니다.

```bash
python simulate_logical_circuit.py --arch 2 --simulation-case state_preparation --workers 1 --iterations 10 --output outputs/preparation.json
```

여러 케이스와 GHZ 크기를 함께 지정할 수도 있습니다.

```bash
python simulate_logical_circuit.py --arch 2 23 --simulation-case cnot_test swap_test ghz_test --nqubits 2 3 4 --workers 2 --iterations 100 --output outputs/circuits.json
```

```bash
python simulate_logical_circuit.py --help
```

| 옵션 | 의미 | 기본값 |
| --- | --- | --- |
| `--arch` | 아키텍처 ID 목록 | `0 2 23 3` |
| `--simulation-case` | `state_preparation`, `cnot_test`, `swap_test`, `ghz_test` 중 하나 이상 | `state_preparation` |
| `--nqubits` | 다중 블록 케이스의 논리 큐비트 수 목록 | `2 3 4` |
| `--workers` | worker 프로세스 수 | `10` |
| `--iterations` | 아키텍처·상태/크기·물리 오류율별 목표 반복 횟수 | `10000` |
| `--circuits-config` | 회로 파일 설정 JSON 경로 | 스크립트 옆 `logical_circuit_config.json` |
| `--output` | 결과 JSON 경로 | 현재 작업 디렉토리에 케이스·날짜를 포함한 파일명 |

`--workers`와 `--iterations`에는 양의 정수를 사용하세요. worker당 반복 횟수는 올림으로 나누므로 실제 총 횟수는 목표보다 약간 많을 수 있습니다. CNOT/SWAP의 제공 회로 크기는 2, 3, 4입니다. `state_preparation`은 `zero`, `plus`를 모두 실행하며 `--nqubits`를 사용하지 않습니다.

물리 오류율은 `simulate_logical_circuit.py`의 `list_error_rates`로 설정합니다. 결과 JSON의 `rows`에는 준비 상태의 metrics 또는 다중 블록의 readout 분포가 저장되며, GHZ 결과에는 `ghz_performance`도 포함됩니다.

## 포함된 파일

- 실행 스크립트와 직접·간접 의존 Python 모듈 14개
- `logical_circuit_config.json`
- 설정이 실제 참조하는 회로 JSON 58개 (`DB-Circuits/steane_code_circuits/`)
- `requirements.txt`, `.gitignore`, 이 문서

GHZ 생성에 필요한 `formatconversion.py`, `faultylocation.py`, `globalVariable.py`, `error.py`는 기존 `CircuitMapper/library`에서 복사했습니다. 별도의 `CircuitMapper` 또는 `support` 디렉토리는 필요하지 않습니다.

## 원본과의 차이

원본 파일은 변경하지 않았습니다. 이 배포용 복사본에서만 외부 폴더를 참조하는 `sys.path` 설정, 메일 전송과 계정 정보, 선택적 `ftcheckup` 기능, 보조 모듈의 독립 실행 예제를 제거했습니다. 따라서 `--no-email`, `--email-subject` 옵션도 없습니다. 사용하지 않는 `progress`, `scipy` import를 제거했으며, 시뮬레이션 계산 로직과 회로 JSON은 유지했습니다.

기존 결과 파일, 테스트, 검토 문서, 캐시와 가상환경은 포함하지 않습니다. `outputs/`와 기본 이름의 생성 결과는 `.gitignore`로 제외합니다.

## 실행 검증과 알려진 제한

원본 프로젝트 밖의 임시 작업 디렉토리에서 복사본을 실행했습니다. Python 3.13과 `requirements.txt`의 패키지 버전으로 아키텍처 2·23의 모든 케이스, 다중 블록 크기 2·3·4, worker 1개, 오류율별 반복 1회의 실행 및 JSON 저장을 확인했습니다. 이는 실행 확인용 소규모 검증이며 통계적 정확도 검증은 아닙니다.

같은 조건에서 아키텍처 0의 모든 케이스와 아키텍처 3의 상태 준비도 실행했습니다. `--output`으로 지정한 경로와 기본 날짜 파일명 모두 JSON 저장을 확인했습니다.

아키텍처 3의 CNOT 실행에서는 기존 `run_circuit_stim()`의 매핑 처리 중 `TypeError: unhashable type: 'dict'`가 발생했습니다. worker 실패 시 부모가 계속 대기하는 기존 동작도 확인했습니다. 관련 코드와 데이터는 원본대로 보존했으므로, 아키텍처 3의 다중 블록 시뮬레이션은 별도 수정·검증이 필요합니다. 위 실행 예시는 검증된 아키텍처 2·23을 사용합니다.
