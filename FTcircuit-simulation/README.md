# Logical circuit simulation

A standalone package for simulating Steane-code logical single-qubit state preparation and logical GHZ state generation.

This package also covers the logical CNOT test and SWAP test discussed in the paper.

## Installation

Tested with Python 3.13. Run the following commands from this directory.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

On Windows, activate the virtual environment with `.venv\Scripts\activate`.

## Usage

Start with a small number of iterations:

```bash
python simulate_logical_circuit.py --arch 2 --simulation-case state_preparation --workers 1 --iterations 10 --output outputs/preparation.json
```

You can also select multiple simulation cases and logical qubit counts:

```bash
python simulate_logical_circuit.py --arch 2 23 --simulation-case cnot_test swap_test ghz_test --nqubits 2 3 4 --workers 2 --iterations 100 --output outputs/circuits.json
```

```bash
python simulate_logical_circuit.py --help
```

| Option | Description | Default |
| --- | --- | --- |
| `--arch` | List of architecture IDs | `0 2 23 3` |
| `--simulation-case` | One or more of `state_preparation`, `cnot_test`, `swap_test`, and `ghz_test` | `state_preparation` |
| `--nqubits` | Logical qubit counts for cases involving multiple blocks | `2 3 4` |
| `--workers` | Number of worker processes | `10` |
| `--iterations` | Target iteration count per architecture, state/size, and physical error rate | `10000` |
| `--circuits-config` | Path to the circuit configuration JSON file | `logical_circuit_config.json` next to the script |
| `--output` | Path to the output JSON file | A filename containing the selected cases and date in the current working directory |

Use positive integers for `--workers` and `--iterations`. The iteration count per worker is rounded up, so the actual total may slightly exceed the target. The supplied CNOT and SWAP circuits support 2, 3, and 4 logical qubits. `state_preparation` runs both `zero` and `plus` and ignores `--nqubits`.

Configure physical error rates using `list_error_rates` in `simulate_logical_circuit.py`. The output JSON stores preparation metrics or readout distributions for multiple blocks in `rows`. GHZ results also include `ghz_performance`.

## Included files

- 14 Python modules, including the entry script and its direct and indirect dependencies
- `logical_circuit_config.json`
- 58 circuit JSON files referenced by the configuration (`DB-Circuits/steane_code_circuits/`)
- `requirements.txt`, `.gitignore`, and this README

The modules required for GHZ circuit generation—`formatconversion.py`, `faultylocation.py`, `globalVariable.py`, and `error.py`—were copied from the original `CircuitMapper/library`. No separate `CircuitMapper` or `support` directory is required.

## Differences from the original project

The original files were left unchanged. This distribution removes external-directory `sys.path` entries, email delivery and account credentials, the optional `ftcheckup` functionality, and standalone examples in helper modules. The `--no-email` and `--email-subject` options are therefore omitted. Unused `progress` and `scipy` imports were also removed. Simulation calculations and circuit JSON data are unchanged.

Existing results, tests, review documents, caches, and virtual environments are not included. `.gitignore` excludes `outputs/` and generated results using the default filename pattern.

## Validation and known limitations

The package was run from a temporary working directory outside the original project. With Python 3.13 and the package versions in `requirements.txt`, all cases for architectures 2 and 23 were run with 2, 3, and 4 logical qubits, one worker, and one iteration per physical error rate. Execution and JSON output were verified. These small runs check functionality; they do not establish statistical accuracy.

Under the same conditions, all cases for architecture 0 and state preparation for architecture 3 were also run. JSON output was verified for both paths specified with `--output` and the default dated filenames.

Running CNOT for architecture 3 triggered `TypeError: unhashable type: 'dict'` in the existing mapping logic in `run_circuit_stim()`. The parent process also continued waiting after the worker failed. The relevant code and data are preserved from the original project, so simulations involving multiple blocks on architecture 3 require a separate fix and validation. The usage examples above use the verified architectures 2 and 23.
