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
from gpu_validate import SHOTS, make_simulator, run_pairs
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

    masked = np.where(is_dup, -1.0, ov)
    hardest_flat = np.argsort(masked.ravel())[::-1][:100]
    hardest = [(int(a), int(b)) for a, b in np.array(np.unravel_index(hardest_flat, ov.shape)).T]
    assert not any(is_dup[a, b] for a, b in hardest), "a planted duplicate was selected"
    sel = [float(ov[a, b]) for a, b in hardest]
    print(f"selected 100 hardest distinct pairs: overlap min {min(sel):.4f} max {max(sel):.4f}")

    results: dict = {"shots": SHOTS, "workload": {"distinct_hardest": len(hardest)},
                     "note": "Corrected selection; supersedes distinct_hardest in gpu_validation_results.json."}
    for label, noise_p in [("noiseless", 0.0), ("depolarizing_p_0.02", 0.02)]:
        sim, device = make_simulator(noise_p)
        results.setdefault("backend", device)
        t0 = time.time()
        measured = run_pairs(sim, hardest, angles_a, angles_b)
        exact = [float(ov[a, b]) for a, b in hardest]
        results[label] = {"distinct_hardest": {
            "pairs": len(hardest),
            "measured_min": None,
            "measured_max": float(np.max(measured)),
            "mean_abs_error_vs_exact": float(np.mean(np.abs(np.array(measured) - np.array(exact)))),
        }, "seconds": round(time.time() - t0, 1)}

    Path(__file__).with_name("gpu_validation_hardest_fix.json").write_text(json.dumps(results, indent=2))
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
