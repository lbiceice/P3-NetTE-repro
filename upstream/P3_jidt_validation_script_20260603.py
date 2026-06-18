#!/usr/bin/env python3
"""P3 JIDT (Java) KSG transfer-entropy cross-check (2026-06-03).

Runs the field-standard JIDT Kraskov-Stoegberger-Grassberger (KSG) transfer
entropy estimator on the SAME synthetic known-direction series that P3's
existing cross-tool benchmark already uses (binned NetTE / IDTxl / Granger /
lagged correlation). This is a like-for-like methods cross-check.

Boundary (unchanged): this is NOT CauseMe, NOT a repository DOI, NOT field-data
validation, and makes NO ritual-directionality claim. It only asks: does the
field-standard JIDT KSG estimator agree with the paper's binned NetTE on the
KNOWN information-flow direction of the synthetic generator?

JIDT class used:
  infodynamics.measures.continuous.kraskov.TransferEntropyCalculatorKraskov

Series construction matches build_p3_cross_tool_known_direction_benchmark_20260602.py
exactly (same make_series, SEED=42, N=3000, LAG=2, COUPLING=0.6, NOISE=0.4),
so the comparison is apples-to-apples. The KSG embedding mirrors the IDTxl
direct estimator the paper already reports: source_past=source[:-LAG],
target_future=target[LAG:], target_past=target[:-LAG], k=4, base-2 (nats->bits).
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
JAR = ROOT / "external_tools_20260531" / "IDTxl" / "idtxl" / "infodynamics.jar"
BUILD = ROOT / "build_p3_cross_tool_known_direction_benchmark_20260602.py"
OUT = ROOT / "P3_JIDT_local_validation_20260603"

LAG = 2
KRASKOV_K = 4
SEED = 42  # used by make_series (paper default)
DEAD_ZONE = 0.02
NATS_TO_BITS = 1.0 / np.log(2.0)

SCENARIOS = [
    ("sound_drives_body", "sound_to_body"),
    ("body_drives_sound", "body_to_sound"),
    ("independent", "none"),
]

JIDT_TE_CLASS = "infodynamics.measures.continuous.kraskov.TransferEntropyCalculatorKraskov"


def load_make_series():
    """Import the paper's exact make_series generator (no reimplementation)."""
    spec = importlib.util.spec_from_file_location("p3_build", BUILD)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["p3_build"] = mod
    # The build module imports heavy deps (matplotlib, statsmodels, a custom
    # figure-style module). Those are not needed for make_series, so if the
    # import fails we fall back to a byte-identical local copy below.
    try:
        spec.loader.exec_module(mod)
        return mod.make_series, "imported_from_build_script"
    except Exception as exc:  # pragma: no cover
        print(f"[info] could not import build module ({exc!r}); using vendored make_series", file=sys.stderr)
        return _vendored_make_series, "vendored_copy_identical_to_build_script"


def _vendored_make_series(kind: str, seed: int = SEED):
    """Byte-for-byte copy of make_series from the build script (fallback only)."""
    import pandas as pd
    from scipy import stats

    N = 3000
    NOISE = 0.4
    COUPLING = 0.6
    rng = np.random.default_rng(seed)
    t = np.arange(N)
    base_sound = np.sin(2 * np.pi * t / 12.0) + NOISE * rng.normal(size=N)
    base_body = np.sin(2 * np.pi * t / 17.0) + NOISE * rng.normal(size=N)
    sound_noise = rng.normal(size=N)
    body_noise = rng.normal(size=N)
    sound = np.empty(N)
    body = np.empty(N)
    if kind == "sound_drives_body":
        sound[:] = base_sound
        body[:] = base_body
        for i in range(1, N):
            lagged = sound[i - LAG] if i >= LAG else 0.0
            body[i] = COUPLING * lagged + 0.3 * body[i - 1] + 0.3 * body_noise[i]
    elif kind == "body_drives_sound":
        body[:] = base_body
        sound[:] = base_sound
        for i in range(1, N):
            lagged = body[i - LAG] if i >= LAG else 0.0
            sound[i] = COUPLING * lagged + 0.3 * sound[i - 1] + 0.3 * sound_noise[i]
    elif kind == "independent":
        sound[:] = base_sound
        body[:] = base_body
    else:
        raise ValueError(kind)
    return pd.DataFrame({"sound": stats.zscore(sound), "body": stats.zscore(body)})


def start_jvm():
    import jpype
    import jpype.imports  # noqa: F401

    if not jpype.isJVMStarted():
        jpype.startJVM(classpath=[str(JAR)])
    return jpype


def jidt_te_ksg(jpype, source: np.ndarray, target: np.ndarray) -> float:
    """JIDT KSG transfer entropy (bits) with embedding matched to IDTxl route.

    TransferEntropyCalculatorKraskov with:
      k_HISTORY (target embedding length) = 1, but we feed the LAG-delayed
      source so that the source->target delay equals the generator LAG.
    We use SOURCE_LAG (DELAY) = LAG and target history k=1, source dim l=1.
    JIDT returns TE in NATS for the Kraskov estimator; we convert to bits to
    match the paper's base-2 reporting.
    """
    from infodynamics.measures.continuous.kraskov import TransferEntropyCalculatorKraskov

    calc = TransferEntropyCalculatorKraskov()
    # k = destination embedding history length; tau = 1; we set source delay = LAG.
    calc.setProperty("k_HISTORY", "1")
    calc.setProperty("l_HISTORY", "1")
    calc.setProperty("DELAY", str(LAG))      # source->dest delay matches generator LAG
    calc.setProperty("k", str(KRASKOV_K))    # Kraskov number of nearest neighbours
    calc.setProperty("NORMALISE", "true")
    calc.setProperty("NOISE_LEVEL_TO_ADD", "1e-8")
    calc.initialise()
    src = jpype.JArray(jpype.JDouble)(np.ascontiguousarray(source, dtype=np.float64))
    dst = jpype.JArray(jpype.JDouble)(np.ascontiguousarray(target, dtype=np.float64))
    calc.setObservations(src, dst)
    te_nats = float(calc.computeAverageLocalOfObservations())
    return te_nats * NATS_TO_BITS  # report bits


def direction_from_value(value: float) -> str:
    if value > DEAD_ZONE:
        return "sound_to_body"
    if value < -DEAD_ZONE:
        return "body_to_sound"
    return "none"


def main() -> int:
    OUT.mkdir(exist_ok=True)
    make_series, series_source = load_make_series()
    jpype = start_jvm()

    java_version = str(jpype.java.lang.System.getProperty("java.version"))

    rows = []
    for scenario, truth in SCENARIOS:
        df = make_series(scenario)
        sound = df["sound"].to_numpy()
        body = df["body"].to_numpy()

        te_sound_to_body = jidt_te_ksg(jpype, sound, body)   # sound drives body
        te_body_to_sound = jidt_te_ksg(jpype, body, sound)   # body drives sound
        net = te_sound_to_body - te_body_to_sound
        call = direction_from_value(net)
        rows.append(
            {
                "scenario": scenario,
                "truth": truth,
                "jidt_te_sound_to_body_bits": te_sound_to_body,
                "jidt_te_body_to_sound_bits": te_body_to_sound,
                "jidt_net_te_bits": net,
                "jidt_called_direction": call,
                "jidt_correct": call == truth,
            }
        )
        print(
            f"[{scenario}] truth={truth} | TE(sound->body)={te_sound_to_body:.6f} bits | "
            f"TE(body->sound)={te_body_to_sound:.6f} bits | net={net:+.6f} | call={call} | "
            f"correct={call == truth}"
        )

    result = {
        "date": "2026-06-03",
        "jidt_class": JIDT_TE_CLASS,
        "jar_path": str(JAR),
        "java_version": java_version,
        "series_source": series_source,
        "seed": SEED,
        "params": {"n": 3000, "lag": LAG, "coupling": 0.6, "noise": 0.4,
                   "kraskov_k": KRASKOV_K, "base": 2, "dead_zone": DEAD_ZONE},
        "rows": rows,
        "n_correct": sum(1 for r in rows if r["jidt_correct"]),
        "n_total": len(rows),
        "boundary": ("Same-generator known-direction methods cross-check only. "
                     "Does NOT close CauseMe, repository DOI, or field-data validation."),
    }
    (OUT / "p3_jidt_validation_results_20260603.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps({"jidt_class": JIDT_TE_CLASS, "java_version": java_version,
                      "n_correct": result["n_correct"], "n_total": result["n_total"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
