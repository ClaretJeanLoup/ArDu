"""Per-bam checkpoints and run settings of ``ardu coverage``, so an interrupted run can be resumed."""
from __future__ import annotations

import hashlib
import json
import os
import pickle

SETTINGS_FILE = "run_settings.json"
CHECKPOINT_DIR = "checkpoints"

# options that do not change the result of a bam, so a resume may change them
FREE_OPTIONS = {"bam", "outfile", "resume", "threads", "func", "warn_zero", "gc_warn",
                "mutation", "mutation_indels"}
# options naming an input file: the file content is compared, not its path
FILE_OPTIONS = {"region", "norm", "norm_exclude", "plot_interval"}


def _file_digest(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def run_settings(args) -> dict:
    """The options that shape the result of each bam, with input files given by their sha256."""
    settings = {}
    for key, value in sorted(vars(args).items()):
        if key in FREE_OPTIONS or callable(value):
            continue
        if key in FILE_OPTIONS and isinstance(value, str) and os.path.isfile(value):
            value = {"sha256": _file_digest(value)}
        elif key == "fasta" and value:
            value = {"path": os.path.abspath(value), "size": os.path.getsize(value)}
        settings[key] = value
    return settings


def write_settings(run_dir: str, settings: dict, out_name: str, norm_note: str) -> None:
    with open(os.path.join(run_dir, SETTINGS_FILE), "w") as fh:
        json.dump({"out_name": out_name, "norm_note": norm_note, "settings": settings}, fh, indent=1)


def read_settings(run_dir: str) -> dict:
    path = os.path.join(run_dir, SETTINGS_FILE)
    if not os.path.isfile(path):
        raise FileNotFoundError(f"{path} not found: {run_dir} is not a run folder of ardu coverage "
                                "with checkpoints.")
    with open(path) as fh:
        return json.load(fh)


def settings_differences(saved: dict, current: dict) -> list[str]:
    """Options whose value differs between the saved run and the current command."""
    keys = sorted(set(saved) | set(current))
    # JSON turns tuples into lists; compare through the same round trip
    current = json.loads(json.dumps(current))
    return [k for k in keys if saved.get(k) != current.get(k)]


def _path(run_dir: str, bam_name: str) -> str:
    return os.path.join(run_dir, CHECKPOINT_DIR, f"{bam_name}.pkl")


def save(run_dir: str, bam_file: str, result: tuple) -> None:
    """Write the result of one bam; written to a temporary file then renamed, so a kill
    never leaves a half-written checkpoint."""
    path = _path(run_dir, result[0])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.tmp"
    with open(tmp, "wb") as fh:
        pickle.dump({"bam_file": bam_file, "result": result}, fh, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, path)


def load(run_dir: str, bam_file: str, bam_name: str) -> tuple | None:
    """The saved result of *bam_file*, or None when it has no usable checkpoint."""
    path = _path(run_dir, bam_name)
    if not os.path.isfile(path):
        return None
    try:
        with open(path, "rb") as fh:
            saved = pickle.load(fh)
    except Exception:
        return None
    return saved["result"] if saved.get("bam_file") == bam_file else None
