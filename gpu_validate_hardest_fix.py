"""Corrected hardest-100 validation pass.

The original gpu_validate.py selected its "distinct_hardest" pairs with
boolean-mask indexing (ov[~is_dup]), which shortens the array before
argsort and shifts the surviving indices, so the pairs it ran were not
the hardest distinct pairs (verified on the real setup: selected
overlaps 0.0000-0.3688, mean 0.0037, vs the true hardest 0.2438-0.7555,
mean 0.3097; only 1 of 100 pairs coincided). The duplicate and
random-distinct blocks of the original run are unaffected.

This script reproduces the identical seeded setup, selects the true
100 hardest distinct pairs the way exp_dedup.py does (mask in place,
coordinates preserved), and runs just those pairs, noiseless and under
the p = 0.02 depolarizing model. Results go to
gpu_validation_hardest_fix.json next to this file; the
distinct_hardest blocks there supersede the ones in
gpu_validation_results.json.

Run (after the main gpu_validate.py run has finished):
    python gpu_validate_hardest_fix.py
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from exp_dedup import N_A, N_B, N_DUP, RECORD_LEN, SEED, load_genome, overlap_matrix, sample_records
from gpu_validate import SHOTS, build_circuits, hardest_distinct_pairs, make_simulator, run_pairs
from qfourierrope import spectral_angles


def main() -> None:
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

    hardest = hardest_distinct_pairs(ov, is_dup, 100)
    assert not any(is_dup[a, b] for a, b in hardest), "a planted duplicate was selected"
    sel = [float(ov[a, b]) for a, b in hardest]
    print(f"selected 100 hardest distinct pairs: overlap min {min(sel):.4f} max {max(sel):.4f}")

    results: dict = {"shots": SHOTS, "workload": {"distinct_hardest": len(hardest)},
                     "note": "Corrected selection; supersedes distinct_hardest in gpu_validation_results.json."}
    sims = {label: make_simulator(noise_p)
            for label, noise_p in [("noiseless", 0.0), ("depolarizing_p_0.02", 0.02)]}
    circuits = build_circuits(hardest, angles_a, angles_b, sims["noiseless"][0])
    for label, (sim, backend) in sims.items():
        t0 = time.time()
        details = run_pairs(sim, circuits)
        exact = [float(ov[a, b]) for a, b in hardest]
        unc = np.array([d["measured_overlap_unclipped"] for d in details])
        results[label] = {"backend": backend, "distinct_hardest": {
            "pairs": len(hardest),
            "measured_min": None,
            "measured_max": float(np.max(unc)),
            "mean_abs_error_vs_exact": float(np.mean(np.abs(unc - np.array(exact)))),
            "pairs_detail": [
                {"pair": [int(a), int(b)], "exact": float(e), **d}
                for (a, b), e, d in zip(hardest, exact, details)
            ],
        }, "seconds": round(time.time() - t0, 1)}

    Path(__file__).with_name("gpu_validation_hardest_fix.json").write_text(json.dumps(results, indent=2))
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
