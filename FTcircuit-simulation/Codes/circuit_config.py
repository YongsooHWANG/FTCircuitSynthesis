"""Load architecture-specific circuit files from an external JSON configuration."""

import json
from pathlib import Path


DEFAULT_CIRCUITS_CONFIG = Path(__file__).resolve().with_name("logical_circuit_config.json")


def load_circuit_collection(config_path=DEFAULT_CIRCUITS_CONFIG, architectures=None):
    """Resolve directories relative to the config and restore integer layer keys.

    If architectures is omitted, load every architecture in the configuration.
    Circuit files may contain a result object, a null result, or unwrapped data.
    """
    config_path = Path(config_path).expanduser().resolve()
    with config_path.open(encoding="utf-8") as source:
        config = json.load(source)
    if not isinstance(config, dict) or not isinstance(config.get("architectures"), dict):
        raise ValueError(f"{config_path}: expected an 'architectures' object")

    entries = config["architectures"]
    selected = list(entries) if architectures is None else [str(arch) for arch in architectures]
    collection = {}
    for arch in selected:
        if arch not in entries:
            raise ValueError(f"{config_path}: architecture {arch} is not configured")
        try:
            arch_id = int(arch)
        except ValueError as exc:
            raise ValueError(f"{config_path}: invalid architecture ID {arch!r}") from exc
        entry = entries[arch]
        if not isinstance(entry, dict) or not isinstance(entry.get("directory"), str):
            raise ValueError(f"{config_path}: architecture {arch} needs a 'directory' string")
        files = entry.get("circuits")
        if not isinstance(files, dict) or not files:
            raise ValueError(f"{config_path}: architecture {arch} needs a nonempty 'circuits' object")
        directory = config_path.parent / Path(entry["directory"]).expanduser()
        collection[arch_id] = {}
        for gate, filename in files.items():
            if not isinstance(filename, str) or not filename:
                raise ValueError(f"{config_path}: architecture {arch}, gate {gate}: expected a file path")
            path = directory / Path(filename).expanduser()
            with path.open(encoding="utf-8") as source:
                data = json.load(source)
            try:
                result = data.get("result")
                if result is None:
                    result = data
                code = result["system_code"]
                code["circuit"] = {int(layer): instructions for layer, instructions in code["circuit"].items()}
            except (AttributeError, KeyError, TypeError, ValueError) as exc:
                raise ValueError(f"{path}: invalid system_code.circuit for {gate}: {exc}") from exc
            collection[arch_id][gate] = result
    return collection
