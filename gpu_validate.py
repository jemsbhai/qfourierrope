"""GPU validation of the full quantum pipeline at population scale.

Study 3 (exp_dedup.py) scores all 4,000,000 cross-silo pairs by the
exact overlap formula and checks only a small sample through the actual
SWAP-test circuit, because one 25-qubit circuit run costs seconds of
CPU time. This script closes that gap on a GPU: it runs the real
circuit (state preparation plus SWAP test, Aer statevector) for every
planted duplicate and a large distinct-pair sample, with and without
the p = 0.02 depolarizing model, and reports the referee's decision
statistics from measured (shot) values only.

Methodology fixes (2026-12-12, after an external review; the run the
user launched that morning predates them and its output, if used at
all, must be read as v1-format):

  - Estimates are UNCLIPPED, with per-pair raw counts and 95% Wilson
    intervals stored. The pre-fix code clipped at 0, biasing
    near-zero overlaps upward by ~0.00623 at 4096 shots. Aggregates
    are computed from the unclipped estimates; a clipped
    mean-abs-error is kept alongside for comparability.
  - The backend of EACH condition is recorded in that condition's
    block, read from the simulator object (backend name, method,
    device, cuStateVec flag). The pre-fix code recorded one label,
    taken from the noiseless simulator only, and the label asserted
    cuStateVec without checking it.
  - Circuits are transpiled ONCE, against the noiseless simulator,
    and the identical transpiled circuits are run under both
    conditions.

Requirements (Linux or WSL2; qiskit-aer-gpu has no native Windows
wheels): an NVIDIA GPU and
    pip install qiskit-aer-gpu
which pulls the cuQuantum runtime Aer uses. If no GPU backend is
available the script falls back to CPU, and each condition's recorded
backend says so.

Run:
    python gpu_validate.py                # default workload
    python gpu_validate.py --distinct 2000 --noise-pairs 400

Outputs gpu_validation_results.json next to this file.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
from qiskit import transpile
from qiskit_aer import AerSimulator

from exp_dedup import N_A, N_B, N_DUP, RECORD_LEN, SEED, load_genome, overlap_matrix, sample_records
from qfourierrope import spectral_angles
from qfourierrope.qnoise import depolarizing
from qfourierrope.quantum_verify import backend_description, overlap_estimates, swap_test_circuit

SHOTS = 4096


def make_simulator(noise_p: float) -> tuple[AerSimulator, dict]:
    """GPU simulator if the backend really runs, else a CPU fallback.

    Returns the simulator and its backend description, read from the
    simulator object itself after the probe run.
    """
    kwargs = {"method": "statevector", "seed_simulator": SEED}
    if noise_p > 0:
        kwargs["noise_model"] = depolarizing(noise_p)
    try:
        sim = AerSimulator(device="GPU", **kwargs)
        sim.run(transpile(swap_test_circuit(np.zeros(2), np.zeros(2)), sim), shots=8).result()
        return sim, backend_description(sim)
    except Exception:
        sim = AerSimulator(**kwargs)
        return sim, backend_description(sim)


def hardest_distinct_pairs(ov: np.ndarray, is_dup: np.ndarray, k: int) -> list[tuple[int, int]]:
    """The k highest-overlap non-duplicate pairs, coordinates intact.

    Duplicates are masked in place (as exp_dedup.py does) so argsort
    indices stay in full-matrix coordinates. Boolean-mask indexing
    (ov[~is_dup]) shortens the array and shifts every later index,
    selecting the wrong pairs; that was the pre-e578c36 bug, and
    tests/test_regressions.py pins this behaviour.
    """
    masked = np.where(is_dup, -1.0, ov)
    flat = np.argsort(masked.ravel())[::-1][:k]
    return [(int(a), int(b)) for a, b in np.array(np.unravel_index(flat, ov.shape)).T]


def build_circuits(pairs, angles_a, angles_b, target_sim) -> list:
    """Transpile each pair's SWAP-test circuit once, against target_sim."""
    return [transpile(swap_test_circuit(angles_a[a], angles_b[b]), target_sim) for a, b in pairs]


def run_pairs(sim: AerSimulator, circuits, shots: int = SHOTS) -> list[dict]:
    """Run pre-transpiled circuits; return per-pair estimate records.

    Each record carries the raw counts, the unclipped estimate with
    its 95% Wilson interval, and the clipped estimate (see
    qfourierrope.quantum_verify.overlap_estimates).
    """
    counts_list = sim.run(circuits, shots=shots).result().get_counts()
    if isinstance(counts_list, dict):  # a single circuit was passed
        counts_list = [counts_list]
    return [overlap_estimates(c, shots) for c in counts_list]


def summarize_block(details: list[dict], exact: list[float], kind: str) -> dict:
    """Aggregate per-pair records the way the v1 results did, but from
    the unclipped estimates; clipped mean-abs-error kept alongside."""
    unc = np.array([d["measured_overlap_unclipped"] for d in details])
    clip = np.array([d["measured_overlap_clipped"] for d in details])
    ex = np.array(exact)
    return {
        "pairs": len(details),
        "measured_min": float(np.min(unc)) if kind == "duplicate" else None,
        "measured_max": float(np.max(unc)) if kind != "duplicate" else None,
        "mean_abs_error_vs_exact": float(np.mean(np.abs(unc - ex))),
        "mean_abs_error_vs_exact_clipped": float(np.mean(np.abs(clip - ex))),
    }


def run_condition(sim: AerSimulator, backend: dict, work, shots: int = SHOTS) -> dict:
    """Run one condition (one simulator) over its work list.

    work is a list of (kind, pairs, circuits, exact) tuples with the
    circuits already transpiled. The returned block records THIS
    condition's backend, per-kind aggregates, and per-pair records.
    """
    block: dict = {"backend": backend}
    t0 = time.time()
    for kind, pairs, circuits, exact in work:
        details = run_pairs(sim, circuits, shots=shots)
        agg = summarize_block(details, exact, kind)
        agg["pairs_detail"] = [
            {"pair": [int(a), int(b)], "exact": float(e), **d}
            for (a, b), e, d in zip(pairs, exact, details)
        ]
        block[kind] = agg
    block["seconds"] = round(time.time() - t0, 1)
    return block


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--distinct", type=int, default=500, help="random distinct pairs to validate")
    ap.add_argument("--noise-pairs", type=int, default=200, help="pairs re-run under p=0.02 noise")
    args = ap.parse_args()

    genome = load_genome()
    rng = np.random.default_rng(SEED)
    silo_a = sample_records(genome, N_A, RECORD_LEN, rng)
    dup_idx = rng.choice(N_A, size=N_DUP, replace=False)
    fresh_b = sample_records(genome, N_B - N_DUP, RECORD_LEN, rng)
    silo_b = [silo_a[i] for i in dup_idx] + fresh_b
    rng.shuffle(silo_b)
    planted = {(int(a), silo_b.index(silo_a[a])) for a in dup_idx}

    angles_a = np.array([spectral_angles(r) for r in silo_a])
    angles_b = np.array([spectral_angles(r) for r in silo_b])
    ov = overlap_matrix(angles_a, angles_b)
    is_dup = np.zeros_like(ov, dtype=bool)
    for a, b in planted:
        is_dup[a, b] = True

    dup_pairs = sorted(planted)
    rng2 = np.random.default_rng(SEED + 1)
    rand_distinct = [(int(rng2.integers(N_A)), int(rng2.integers(N_B))) for _ in range(args.distinct)]
    rand_distinct = [(a, b) for a, b in rand_distinct if not is_dup[a, b]]
    hardest = hardest_distinct_pairs(ov, is_dup, 100)

    all_pairs = {"duplicate": dup_pairs, "distinct_random": rand_distinct, "distinct_hardest": hardest}
    exact = {kind: [float(ov[a, b]) for a, b in pairs] for kind, pairs in all_pairs.items()}

    sims = {}
    for label, noise_p in [("noiseless", 0.0), ("depolarizing_p_0.02", 0.02)]:
        sims[label] = make_simulator(noise_p)
    reference_sim = sims["noiseless"][0]
    circuits = {kind: build_circuits(pairs, angles_a, angles_b, reference_sim)
                for kind, pairs in all_pairs.items()}

    results: dict = {"shots": SHOTS, "workload": {"duplicates": len(dup_pairs), "distinct_random": len(rand_distinct), "distinct_hardest": len(hardest)}}

    for label, noise_p in [("noiseless", 0.0), ("depolarizing_p_0.02", 0.02)]:
        sim, backend = sims[label]
        if label == "noiseless":
            kinds = ["duplicate", "distinct_random", "distinct_hardest"]
            work = [(kind, all_pairs[kind], circuits[kind], exact[kind]) for kind in kinds]
        else:
            n = args.noise_pairs
            work = [
                ("duplicate", dup_pairs[:n], circuits["duplicate"][:n], exact["duplicate"][:n]),
                ("distinct_hardest", hardest[:n], circuits["distinct_hardest"][:n], exact["distinct_hardest"][:n]),
            ]
        results[label] = run_condition(sim, backend, work)

    Path(__file__).with_name("gpu_validation_results.json").write_text(json.dumps(results, indent=2))
    print(json.dumps({k: v for k, v in results.items() if k != "shots"}, indent=2, default=str)[:2000])


if __name__ == "__main__":
    main()
