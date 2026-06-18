#!/usr/bin/env python3
"""P3 direct IDTxl PythonKraskovCMI audit.

This script uses IDTxl v1.6.0's pure-Python Kraskov conditional mutual
information estimator directly, without the full IDTxl network-inference layer.
It is intended to close part of the reviewer concern that the binned plug-in TE
result might be a discretisation artefact.

Boundary: this is not a full JIDT run. The current machine has no Java runtime,
so JIDT-backed estimators cannot execute locally.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np


SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = Path("/Users/vincent/Documents/顶刊论文工作流搭建")
DEFAULT_IDTXL_ROOTS = [
    Path(os.environ["IDTXL_ROOT"]) if "IDTXL_ROOT" in os.environ else None,
    SCRIPT_DIR / "external_tools" / "IDTxl",
    ROOT / "external_tools_20260531" / "IDTxl",
]
IDTXL_ROOT = next((p for p in DEFAULT_IDTXL_ROOTS if p is not None and p.exists()), ROOT / "external_tools_20260531" / "IDTxl")
PACKAGE = Path(os.environ.get("P3_PACKAGE", str(SCRIPT_DIR if (SCRIPT_DIR / "benchmark_te.py").exists() else Path("/Volumes/小满/期刊投稿/_论文主稿合集_20260530/P3_P4_anonymous_review_package_20260531/P3_directional_rci"))))
OUT_JSON = Path("/Users/vincent/Desktop/中文母稿_一区_20260614/_science/p3_ksg_nperm300.json")
OUT_MD = Path("/Users/vincent/Desktop/中文母稿_一区_20260614/_science/p3_ksg_nperm300.md")
DEAD_ZONE = 0.02


def load_modules():
    sys.path.insert(0, str(IDTXL_ROOT))
    sys.path.insert(0, str(PACKAGE))
    from idtxl.estimators_python import PythonKraskovCMI  # type: ignore
    import benchmark_te as B  # type: ignore

    return PythonKraskovCMI, B


def git_revision(path: Path) -> str:
    try:
        return subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        return "unavailable"


def command_status(cmd: list[str]) -> dict[str, object]:
    exe = shutil.which(cmd[0])
    if not exe:
        return {"path": None, "returncode": None, "stdout": "", "stderr": "not found", "available": False}
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=10)
        return {
            "path": exe,
            "returncode": proc.returncode,
            "stdout": proc.stdout.strip(),
            "stderr": proc.stderr.strip(),
            "available": proc.returncode == 0,
        }
    except Exception as exc:
        return {"path": exe, "returncode": None, "stdout": "", "stderr": repr(exc), "available": False}


def label(value: float) -> str:
    if value > DEAD_ZONE:
        return "sound→body"
    if value < -DEAD_ZONE:
        return "body→sound"
    return "none"


def make_estimator(PythonKraskovCMI, seed: int):
    return PythonKraskovCMI(
        {
            "kraskov_k": 4,
            "base": 2,
            "normalise": True,
            "noise_level": 1e-8,
            "rng_seed": seed,
            "knn_finder": "scipy_kdtree",
            "num_threads": 1,
        }
    )


def te_idtxl(PythonKraskovCMI, source: np.ndarray, target: np.ndarray, lag: int, seed: int) -> float:
    source = np.asarray(source, dtype=float)
    target = np.asarray(target, dtype=float)
    source_past = source[:-lag, None]
    target_future = target[lag:, None]
    target_past = target[:-lag, None]
    estimator = make_estimator(PythonKraskovCMI, seed)
    return float(estimator.estimate(source_past, target_future, target_past))


def net_te_idtxl(PythonKraskovCMI, source: np.ndarray, target: np.ndarray, lag: int, seed: int) -> float:
    return te_idtxl(PythonKraskovCMI, source, target, lag, seed) - te_idtxl(PythonKraskovCMI, target, source, lag, seed + 10000)


def cyclic_surrogate_p(PythonKraskovCMI, source: np.ndarray, target: np.ndarray, obs: float, lag: int, nperm: int, seed: int) -> float:
    rng = np.random.default_rng(seed)
    hits = 0
    threshold = abs(obs)
    for idx in range(nperm):
        shift = int(rng.integers(50, len(source) - 50))
        shifted = np.roll(source, shift)
        null_value = net_te_idtxl(PythonKraskovCMI, shifted, target, lag, seed + 20000 + idx)
        if abs(null_value) >= threshold:
            hits += 1
    return float((hits + 1) / (nperm + 1))


def run() -> dict:
    PythonKraskovCMI, B = load_modules()
    rng = np.random.default_rng(42)
    scenarios = {
        kind: B.sim(kind, 3000, 2, 0.6, 0.4, rng)
        for kind in ("sound_drives_body", "body_drives_sound", "independent")
    }
    expected = {
        "sound_drives_body": "sound→body",
        "body_drives_sound": "body→sound",
        "independent": "none",
    }
    rows = []
    for sidx, (kind, (x, y)) in enumerate(scenarios.items()):
        lag_rows = []
        for lag in (1, 2, 3):
            value = net_te_idtxl(PythonKraskovCMI, x, y, lag, seed=61000 + sidx * 100 + lag)
            node = {
                "lag": lag,
                "netTE_idtxl_pythonkraskov": value,
                "direction": label(value),
                "matches_expected": label(value) == expected[kind],
            }
            if lag == 2:
                node["cyclic_shift_p_nperm_300"] = cyclic_surrogate_p(
                    PythonKraskovCMI,
                    x,
                    y,
                    value,
                    lag=lag,
                    nperm=300,
                    seed=72000 + sidx,
                )
            lag_rows.append(node)
        rows.append({"scenario": kind, "expected_direction": expected[kind], "lags": lag_rows})

    java_status = command_status(["java", "-version"])
    javac_status = command_status(["javac", "-version"])
    local_state = {
        "python": sys.version.split()[0],
        "java": java_status,
        "javac": javac_status,
        "idtxl_git_revision": git_revision(IDTXL_ROOT),
        "idtxl_source": "https://github.com/pwollstadt/IDTxl tag v1.6.0 cloned locally",
        "jidt_status": "not_executed_java_unavailable" if not java_status["available"] else "not_executed_java_present_no_infodynamics_jar",
    }
    return {
        "note": "Direct audit using IDTxl v1.6.0 PythonKraskovCMI. This reduces the discretisation-artifact concern but is not a full JIDT-backed IDTxl network-inference run.",
        "headline_parameters": {"n": 3000, "synthetic_lag": 2, "coupling": 0.6, "noise": 0.4, "seed": 42},
        "estimator": {"toolkit": "IDTxl", "class": "PythonKraskovCMI", "kraskov_k": 4, "base": 2, "normalise": True, "noise_level": 1e-8, "knn_finder": "scipy_kdtree"},
        "surrogate": {"type": "cyclic_shift_on_source", "nperm": 300, "lag": 2, "p_value": "add-one two-sided on |NetTE|"},
        "rows": rows,
        "local_state": local_state,
    }


def write_md(payload: dict) -> None:
    lines = [
        "# P3 IDTxl PythonKraskovCMI Audit",
        "",
        "This audit uses IDTxl v1.6.0's pure-Python `PythonKraskovCMI` estimator directly. It does not run the JIDT-backed estimator because Java is not available on the current machine.",
        "",
        "| Scenario | Expected | Lag | IDTxl PythonKraskov NetTE | Direction | Match? | Cyclic-shift p (lag 2, nperm=300) |",
        "|---|---|---:|---:|---|---|---:|",
    ]
    for row in payload["rows"]:
        for lag_node in row["lags"]:
            p = lag_node.get("cyclic_shift_p_nperm_300")
            lines.append(
                "| {scenario} | {expected} | {lag} | {value:.4f} | {direction} | {match} | {pval} |".format(
                    scenario=row["scenario"],
                    expected=row["expected_direction"],
                    lag=lag_node["lag"],
                    value=lag_node["netTE_idtxl_pythonkraskov"],
                    direction=lag_node["direction"],
                    match="yes" if lag_node["matches_expected"] else "no",
                    pval="" if p is None else f"{p:.4f}",
                )
            )
    lines.extend(
        [
            "",
            "## Interpretation Boundary",
            "",
            "- A matching sign at the synthetic lag reduces the risk that the binned result is purely a discretisation artefact.",
            "- The nperm=300 cyclic-shift p-values are a local audit, not a definitive production significance test.",
            "- A full JIDT-backed IDTxl or JIDT run remains a submission-strengthening step once Java is available.",
            "",
            "## Local Execution State",
            "",
            f"- Python: {payload['local_state']['python']}",
            f"- IDTxl revision: {payload['local_state']['idtxl_git_revision']}",
            f"- Java executable: {payload['local_state']['java']['path']}",
            f"- Java available: {payload['local_state']['java']['available']}",
            f"- Java stderr: {str(payload['local_state']['java']['stderr']).splitlines()[0] if payload['local_state']['java']['stderr'] else ''}",
            f"- JIDT status: {payload['local_state']['jidt_status']}",
            "",
        ]
    )
    OUT_MD.write_text("\n".join(lines), encoding="utf-8")


def main() -> int:
    payload = run()
    OUT_JSON.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    write_md(payload)
    print(json.dumps(payload, ensure_ascii=False, indent=2))
    print(OUT_JSON)
    print(OUT_MD)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
