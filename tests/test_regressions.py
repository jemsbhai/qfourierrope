"""Regression tests for the defects an external review found (2026-12).

Each test pins one defect so it stays fixed:

1. gpu_validate.py's hardest-pair selection used boolean-mask
   indexing (ov[~is_dup]), which shortened the array before argsort
   and shifted the surviving indices, so it selected the wrong pairs
   (and could select planted duplicates). Fixed in e578c36 by masking
   in place; the selection now lives in
   gpu_validate.hardest_distinct_pairs.
2. The overlap estimator clipped at 0, biasing true-zero overlaps
   upward by ~0.00623 at 4096 shots, and raw counts were discarded.
   qfourierrope.quantum_verify.overlap_estimates now returns the raw
   counts and the unclipped estimate (clipped kept, labeled).
3. gpu_validate.py recorded a single backend label, taken from the
   noiseless simulator. Each condition's block now records its own
   backend, read from the simulator object.
4. exp_noise.py transpiled separately per condition, so the noisy
   and noiseless arms could differ by gate decomposition. Circuits
   are now transpiled once and the identical object runs both arms.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np  # noqa: E402

SHOTS = 4096
# E[max(0, X)] for X ~ N(0, sigma), sigma = 2*sqrt(0.25/4096) = 0.015625
CLIPPED_BIAS_AT_ZERO = 0.015625 / np.sqrt(2 * np.pi)  # ~= 0.006233


def test_hardest_pair_selection_returns_true_topk_without_duplicates():
    from gpu_validate import hardest_distinct_pairs

    ov = np.array([
        [0.10, 0.90, 0.20, 0.30],
        [0.40, 0.99, 0.50, 0.60],
        [0.70, 0.15, 0.80, 0.25],
        [0.35, 0.45, 0.55, 0.65],
    ])
    is_dup = np.zeros_like(ov, dtype=bool)
    is_dup[1, 1] = True  # 0.99: the global max is a planted duplicate
    is_dup[2, 2] = True  # 0.80: third-largest overall is also planted

    got = hardest_distinct_pairs(ov, is_dup, 3)

    candidates = sorted(
        ((float(ov[a, b]), a, b) for a in range(4) for b in range(4) if not is_dup[a, b]),
        reverse=True,
    )[:3]
    expected = [(a, b) for _, a, b in candidates]
    assert got == expected, f"selected {got}, true top-3 non-duplicate pairs are {expected}"
    assert got == [(0, 1), (2, 0), (3, 3)]  # 0.90, 0.70, 0.65 by hand
    assert not any(is_dup[a, b] for a, b in got)


def test_unclipped_estimator_unbiased_clipped_matches_analytic_bias():
    from qfourierrope.quantum_verify import overlap_estimates

    rng = np.random.default_rng(20261212)
    reps = 100_000
    counts0 = rng.binomial(SHOTS, 0.5, size=reps)  # true overlap 0 -> p0 = 0.5
    unclipped = np.empty(reps)
    clipped = np.empty(reps)
    for i, c in enumerate(counts0):
        est = overlap_estimates({"0": int(c), "1": int(SHOTS - c)}, SHOTS)
        unclipped[i] = est["measured_overlap_unclipped"]
        clipped[i] = est["measured_overlap_clipped"]
        assert est["counts"] == {"0": int(c), "1": int(SHOTS - c)}

    # Unclipped: unbiased, Monte Carlo standard error ~5e-5.
    assert abs(unclipped.mean()) < 0.001, unclipped.mean()
    # Clipped: mean sits at the analytic bias sigma/sqrt(2*pi) ~= 0.00623.
    assert abs(clipped.mean() - CLIPPED_BIAS_AT_ZERO) < 0.0005, clipped.mean()
    assert abs(CLIPPED_BIAS_AT_ZERO - 0.00623) < 0.0001


def test_results_record_backend_for_each_condition():
    from gpu_validate import build_circuits, make_simulator, run_condition

    angles_a = np.array([[0.1, 0.2], [0.3, 0.4], [0.5, 0.6]])
    angles_b = angles_a.copy()
    pairs = [(0, 0), (1, 2)]
    exact = [1.0, 0.5]

    blocks = {}
    reference_sim = None
    for label, noise_p in [("noiseless", 0.0), ("depolarizing_p_0.02", 0.02)]:
        sim, backend = make_simulator(noise_p)  # CPU fallback in the test env
        if reference_sim is None:
            reference_sim = sim
        circuits = build_circuits(pairs, angles_a, angles_b, reference_sim)
        blocks[label] = run_condition(
            sim, backend, [("duplicate", pairs, circuits, exact)], shots=64)

    for label, block in blocks.items():
        assert "backend" in block, f"{label} block has no backend entry"
        for key in ("backend_name", "method", "device"):
            assert block["backend"][key], f"{label} backend missing {key}"
    # The per-condition entries are distinct records, and the noise
    # flag reflects each condition's own simulator.
    assert blocks["noiseless"]["backend"] is not blocks["depolarizing_p_0.02"]["backend"]
    assert blocks["noiseless"]["backend"]["noise_model"] is False
    assert blocks["depolarizing_p_0.02"]["backend"]["noise_model"] is True
    # Raw counts survive into the per-pair records.
    detail = blocks["noiseless"]["duplicate"]["pairs_detail"][0]
    assert sum(detail["counts"].values()) == 64
    assert "measured_overlap_unclipped" in detail and "overlap_ci95" in detail


def test_fixed_circuit_identical_gate_multiset_across_conditions():
    from exp_noise import make_simulators, run_conditions, transpile_fixed
    from qfourierrope.quantum_verify import swap_test_circuit

    sims = make_simulators()
    qc_t = transpile_fixed(
        swap_test_circuit(np.array([0.3, 1.1]), np.array([0.9, 0.2])),
        sims["noiseless"],
    )
    counts, gate_ops = run_conditions(qc_t, sims, shots=128)

    expected = dict(qc_t.count_ops())
    assert gate_ops["noiseless"] == expected
    assert gate_ops["p0.02"] == expected
    assert gate_ops["noiseless"] == gate_ops["p0.02"]
    for label in sims:
        assert sum(counts[label].values()) == 128


if __name__ == "__main__":
    test_hardest_pair_selection_returns_true_topk_without_duplicates()
    print("hardest-pair selection: passed")
    test_unclipped_estimator_unbiased_clipped_matches_analytic_bias()
    print("estimator bias: passed")
    test_results_record_backend_for_each_condition()
    print("per-condition backend: passed")
    test_fixed_circuit_identical_gate_multiset_across_conditions()
    print("fixed-circuit gate multiset: passed")
    print("4 passed")
