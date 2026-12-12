"""Noise behaviour of qfourierrope: monolithic vs per-coefficient circuits.

qhashrope's lesson: under depolarizing noise the monolithic circuit's
signal contracts below threshold, and the fix is decomposition plus
decision-level recombination. qfourierrope's overlap factorises over
the 12 spectral coefficients, so it has a natural decomposition: 12
independent 3-qubit SWAP tests (ancilla + one coefficient qubit from
each party), each estimating cos^2(dtheta_j / 2) = 2*P(0)_j - 1, with
the overlap estimate the product of the per-coefficient values.

Version 2 (2026-12-12), rerun after an external review of v1
(2026-11-10, noise_results.json, left untouched). What changed:

  - Each circuit is transpiled ONCE, against the noiseless reference
    simulator, and the identical transpiled circuit object is run
    under both conditions. v1 transpiled separately per condition,
    so the two arms could in principle have differed by gate
    decomposition as well as by noise.
  - Estimates are reported UNCLIPPED with 95% intervals, from raw
    counts that are stored in the output. v1 clipped every estimate
    at 0, which biases a true-zero overlap upward by ~0.00623 at
    4096 shots. The clipped estimator is still reported, labeled,
    for comparability with v1.
  - The decomposed arm runs at two shot budgets: 4096 shots per
    circuit (v1's configuration, "per-circuit matched": 49,152
    shots per pair in total) and 341 shots per circuit (4,092 in
    total, "total-budget matched" against the monolithic arm's
    4096).
  - The backend of EACH condition is recorded in the output, read
    from the simulator object (backend name, method, device,
    cuStateVec flag, noise-model presence), not asserted as a label.
  - Intervals: Wilson interval on p0 for the monolithic arm,
    transformed through 2*p0 - 1; seeded parametric bootstrap over
    the per-coefficient binomial counts for the decomposed product.

Settings: monolithic (25 qubits) and decomposed (12 x 3 qubits),
each noiseless and at depolarizing p = 0.02 (the qhashrope noise
model and level), Aer MPS, seed_simulator 20261110 as in v1.
Output: noise_results_v2.json. No threshold is applied anywhere.
"""

import json

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator

from qfourierrope import qnoise
from qfourierrope.quantum_verify import (
    backend_description,
    fingerprint_circuit,
    overlap_estimates,
    swap_test_circuit,
)

DNA_A = (b"ACGTGCAATGCCGTTAACGGATCCTAGGCAATCGGATCCATTAACCGG" * 4)
DNA_1SUB = DNA_A[:17] + b"T" + DNA_A[18:]
DNA_10SUB_B = bytearray(DNA_A)
for i in range(0, len(DNA_10SUB_B), 19):
    DNA_10SUB_B[i] = ord("T") if DNA_10SUB_B[i] != ord("T") else ord("A")

PAIRS = [
    ("DNA identical", DNA_A, DNA_A, True),
    ("DNA 1 substitution", DNA_A, DNA_1SUB, False),
    ("DNA 10 substitutions", DNA_A, bytes(DNA_10SUB_B), False),
    ("benzene vs cyclohexane", b"c1ccccc1", b"C1CCCCC1", False),
]
SHOTS = 4096
SHOTS_DECOMPOSED_TOTAL_MATCHED = 341  # 341 x 12 = 4092 total, vs monolithic 4096
P_NOISE = 0.02
SEED = 20261110
BOOTSTRAP_SEED = 20261212
BOOTSTRAP_REPS = 2000


def make_simulators() -> dict:
    """The two conditions, identical except for the noise model."""
    return {
        "noiseless": AerSimulator(method="matrix_product_state", seed_simulator=SEED),
        "p0.02": AerSimulator(
            method="matrix_product_state", seed_simulator=SEED,
            noise_model=qnoise.depolarizing(P_NOISE),
        ),
    }


def transpile_fixed(qc: QuantumCircuit, reference_sim: AerSimulator) -> QuantumCircuit:
    """Transpile once, against the reference (noiseless) simulator.

    The returned circuit object is what gets run under every
    condition, so any difference between conditions is the noise
    model and nothing else.
    """
    return transpile(qc, reference_sim)


def run_conditions(qc_t: QuantumCircuit, sims: dict, shots: int):
    """Run one transpiled circuit object under every condition.

    Returns (counts_by_label, gate_ops_by_label); the gate multiset
    is read off the circuit object at each arm so callers (and the
    regression tests) can verify both arms ran the identical circuit.
    """
    counts, gate_ops = {}, {}
    for label, sim in sims.items():
        gate_ops[label] = dict(qc_t.count_ops())
        counts[label] = sim.run(qc_t, shots=shots).result().get_counts()
    return counts, gate_ops


def decomposed_circuits(angles_a, angles_b) -> list[QuantumCircuit]:
    circuits = []
    for j in range(len(angles_a)):
        qc = QuantumCircuit(3, 1)
        qc.compose(fingerprint_circuit(angles_a[j:j + 1]), qubits=[1], inplace=True)
        qc.compose(fingerprint_circuit(angles_b[j:j + 1]), qubits=[2], inplace=True)
        qc.h(0)
        qc.cswap(0, 1, 2)
        qc.h(0)
        qc.measure(0, 0)
        circuits.append(qc)
    return circuits


def _product(counts_list: list[dict], shots: int, clipped: bool) -> float:
    factors = []
    for c in counts_list:
        est = 2.0 * c.get("0", 0) / shots - 1.0
        factors.append(min(1.0, max(0.0, est)) if clipped else est)
    return float(np.prod(factors))


def _product_bootstrap_ci(counts_list: list[dict], shots: int, clipped: bool,
                          rng: np.random.Generator) -> list[float]:
    """Seeded parametric bootstrap: resample each coefficient's count
    from Binomial(shots, observed p0) and recompute the product."""
    p0_hat = np.array([c.get("0", 0) / shots for c in counts_list])
    draws = rng.binomial(shots, p0_hat, size=(BOOTSTRAP_REPS, len(counts_list)))
    factors = 2.0 * draws / shots - 1.0
    if clipped:
        factors = np.clip(factors, 0.0, 1.0)
    products = np.prod(factors, axis=1)
    lo, hi = np.percentile(products, [2.5, 97.5])
    return [float(lo), float(hi)]


def monolithic_entry(counts: dict, shots: int) -> dict:
    est = overlap_estimates(counts, shots)
    return {
        "counts": est["counts"],
        "shots": shots,
        "p0": est["p0"],
        "overlap_unclipped": est["measured_overlap_unclipped"],
        "overlap_ci95": est["overlap_ci95"],
        "overlap_clipped": est["measured_overlap_clipped"],
    }


def decomposed_entry(counts_list: list[dict], shots: int, rng: np.random.Generator) -> dict:
    return {
        "counts_per_coefficient": [
            {str(k): int(v) for k, v in c.items()} for c in counts_list
        ],
        "shots_per_circuit": shots,
        "n_circuits": len(counts_list),
        "total_shots": shots * len(counts_list),
        "overlap_unclipped": _product(counts_list, shots, clipped=False),
        "overlap_ci95_unclipped": _product_bootstrap_ci(counts_list, shots, False, rng),
        "overlap_clipped": _product(counts_list, shots, clipped=True),
        "overlap_ci95_clipped": _product_bootstrap_ci(counts_list, shots, True, rng),
    }


def main() -> None:
    from qfourierrope.spectral import classical_overlap, spectral_angles

    sims = make_simulators()
    reference_sim = sims["noiseless"]
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    results = []
    for name, a, b, _ in PAIRS:
        ang_a, ang_b = spectral_angles(a), spectral_angles(b)
        row = {"pair": name, "exact_overlap": classical_overlap(ang_a, ang_b)}

        mono_t = transpile_fixed(swap_test_circuit(ang_a, ang_b), reference_sim)
        mono_counts, _ = run_conditions(mono_t, sims, SHOTS)
        row["monolithic"] = {
            label: monolithic_entry(mono_counts[label], SHOTS) for label in sims
        }

        dec_t = [transpile_fixed(qc, reference_sim) for qc in decomposed_circuits(ang_a, ang_b)]
        for budget_label, per_circuit in [
            ("decomposed_per_circuit_matched", SHOTS),
            ("decomposed_total_budget_matched", SHOTS_DECOMPOSED_TOTAL_MATCHED),
        ]:
            per_label = {label: [] for label in sims}
            for qc_t in dec_t:
                counts, _ = run_conditions(qc_t, sims, per_circuit)
                for label in sims:
                    per_label[label].append(counts[label])
            row[budget_label] = {
                label: decomposed_entry(per_label[label], per_circuit, rng) for label in sims
            }
        results.append(row)
        print(row["pair"],
              "| mono noisy unclipped", round(row["monolithic"]["p0.02"]["overlap_unclipped"], 4),
              "| dec total-matched noisy unclipped",
              round(row["decomposed_total_budget_matched"]["p0.02"]["overlap_unclipped"], 4))

    out = {
        "study": "Study 2 v2: noise, monolithic vs per-coefficient (fixed-basis rerun)",
        "date": "2026-12-12",
        "p_noise": P_NOISE,
        "method": "matrix_product_state",
        "seed_simulator": SEED,
        "bootstrap": {"seed": BOOTSTRAP_SEED, "reps": BOOTSTRAP_REPS,
                      "kind": "parametric, per-coefficient binomial"},
        "backends": {label: backend_description(sim) for label, sim in sims.items()},
        "budgets": {
            "monolithic_total_shots": SHOTS,
            "decomposed_per_circuit_matched": {
                "shots_per_circuit": SHOTS, "total_shots": SHOTS * 12},
            "decomposed_total_budget_matched": {
                "shots_per_circuit": SHOTS_DECOMPOSED_TOTAL_MATCHED,
                "total_shots": SHOTS_DECOMPOSED_TOTAL_MATCHED * 12},
        },
        "pairs": results,
    }
    with open("noise_results_v2.json", "w") as f:
        json.dump(out, f, indent=2)
    print("wrote noise_results_v2.json")


if __name__ == "__main__":
    main()
