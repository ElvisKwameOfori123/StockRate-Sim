"""Shared local paths; no source files are modified."""
import hashlib
import itertools
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / "config/project.json").read_text(encoding="utf-8"))
if (ROOT / "config/local.json").exists():
    CONFIG.update(json.loads((ROOT / "config/local.json").read_text(encoding="utf-8")))
# Every file the model reads but does not make (NFS panel, CSO and EPA sources) sits under INPUTS.
INPUTS = ROOT / CONFIG.get("inputs_folder", "inputs")   # an absolute path in config/local.json wins


# Every folder the model writes to. Made on import, so any script can run on a fresh copy
# whatever stage first writes to a folder.
OUTPUT_FOLDERS = (
    "data/interim", "data/processed", "data/external/official_downloads",
    "data/processed/choice_set_v1", "data/processed/behaviour_v1", "data/processed/policy_v2",
    "outputs/checks", "outputs/stage1_review", "outputs/models", "outputs/tables", "outputs/figures",
    "outputs/choice_set_v1", "outputs/behaviour_v1", "outputs/policy_v2", "outputs/robustness_v1",
    "outputs/tables_v2", "outputs/figures_v2", "logs/python", "logs/stata")


def initialise():
    for folder in OUTPUT_FOLDERS:
        (ROOT / folder).mkdir(parents=True, exist_ok=True)


initialise()


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False),
                          encoding="utf-8")


def read_cube(code):
    """A CSO PxStat JSON-stat cube from inputs/cso/pxstat as a long table."""
    import pandas as pd
    path = INPUTS / "cso/pxstat" / code / f"{code}.json"
    j = json.loads(path.read_text(encoding="utf-8-sig"))
    assert j["extension"]["official"] is True
    dims = j["id"]; keys = []
    for dim in dims:
        idx = j["dimension"][dim]["category"]["index"]
        keys.append(idx if isinstance(idx, list) else sorted(idx, key=idx.get))
    assert [len(k) for k in keys] == j["size"]
    values = j["value"]; records = []
    for n, coords in enumerate(itertools.product(*keys)):
        val = values.get(str(n)) if isinstance(values, dict) else values[n]
        records.append(dict(zip(dims, coords), value=val))
    return pd.DataFrame(records), j
