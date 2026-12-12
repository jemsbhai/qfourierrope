"""SWAP-test comparison of qfourierrope spectral phase fingerprints.

Each fingerprint qubit is prepared as (|0> + e^{i theta_j} |1>) / sqrt(2)
(Hadamard, then a phase rotation by theta_j). A standard SWAP test on
the two K-qubit fingerprints estimates |<psi(a)|psi(b)>|^2 as
P(0) = (1 + |<psi(a)|psi(b)>|^2) / 2 on the ancilla.

No decision threshold is fixed in this module: measuring the overlap
distribution of identical vs distinct records (and where a defensible
threshold sits) is the open empirical question of the project.
"""

from __future__ import annotations

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator

from .spectral import classical_overlap, spectral_angles

Z95 = 1.959963984540054  # 97.5th percentile of the standard normal


def wilson_interval(successes: int, trials: int, z: float = Z95) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion."""
    if trials == 0:
        return (0.0, 1.0)
    p = successes / trials
    denom = 1.0 + z * z / trials
    centre = (p + z * z / (2 * trials)) / denom
    half = z * np.sqrt(p * (1 - p) / trials + z * z / (4 * trials * trials)) / denom
    return (float(max(0.0, centre - half)), float(min(1.0, centre + half)))


def overlap_estimates(counts: dict, shots: int) -> dict:
    """Overlap estimates from raw SWAP-test counts.

    The estimator is 2*p0 - 1 with p0 = counts["0"] / shots. The
    unclipped value is the primary estimate: clipping at 0 (the
    pre-2026-12 behaviour) biases near-zero overlaps upward, by
    E[max(0, X)] = sigma / sqrt(2*pi) ~= 0.00623 at 4096 shots for a
    true overlap of 0. The clipped value is kept under its own name
    for comparability with results produced before the fix. The
    interval is the Wilson interval on p0, transformed through
    2*p0 - 1 (so its endpoints may lie outside [0, 1]).
    """
    n0 = int(counts.get("0", 0))
    p0 = n0 / shots
    unclipped = 2.0 * p0 - 1.0
    lo, hi = wilson_interval(n0, shots)
    return {
        "counts": {str(k): int(v) for k, v in counts.items()},
        "shots": int(shots),
        "p0": float(p0),
        "measured_overlap": float(unclipped),
        "measured_overlap_unclipped": float(unclipped),
        "measured_overlap_clipped": float(max(0.0, unclipped)),
        "overlap_ci95": [float(2.0 * lo - 1.0), float(2.0 * hi - 1.0)],
    }


def backend_description(sim: AerSimulator) -> dict:
    """Describe a simulator from the simulator object itself.

    Nothing here is a hardcoded label: backend name, method, device,
    the cuStateVec flag and noise-model presence are all read off the
    AerSimulator instance, so a silent CPU fallback (or a run without
    cuStateVec) is recorded as what it actually was.
    """
    opts = sim.options
    return {
        "backend_name": sim.configuration().backend_name,
        "method": opts.get("method"),
        "device": opts.get("device"),
        "cuStateVec_enable": bool(opts.get("cuStateVec_enable")),
        "noise_model": opts.get("noise_model") is not None,
    }


def fingerprint_circuit(angles: np.ndarray, name: str = "fp") -> QuantumCircuit:
    qc = QuantumCircuit(len(angles), name=name)
    for j, theta in enumerate(angles):
        qc.h(j)
        qc.p(float(theta), j)
    return qc


def swap_test_circuit(angles_a: np.ndarray, angles_b: np.ndarray) -> QuantumCircuit:
    k = len(angles_a)
    qc = QuantumCircuit(1 + 2 * k, 1)
    anc = 0
    reg_a = list(range(1, 1 + k))
    reg_b = list(range(1 + k, 1 + 2 * k))
    qc.compose(fingerprint_circuit(angles_a), qubits=reg_a, inplace=True)
    qc.compose(fingerprint_circuit(angles_b), qubits=reg_b, inplace=True)
    qc.h(anc)
    for x, y in zip(reg_a, reg_b):
        qc.cswap(anc, x, y)
    qc.h(anc)
    qc.measure(anc, 0)
    return qc


def estimate_overlap(
    data_a: bytes, data_b: bytes, shots: int = 4096, seed: int = 20261110
) -> dict:
    """Run the SWAP test in simulation and return measured + exact values.

    Returns the raw counts, the unclipped overlap estimate (the
    "measured_overlap" field) with its 95% Wilson interval, and the
    clipped estimate under "measured_overlap_clipped" (the value
    returned as "measured_overlap" before 2026-12; kept for backward
    compatibility).
    """
    angles_a = spectral_angles(data_a)
    angles_b = spectral_angles(data_b)
    qc = swap_test_circuit(angles_a, angles_b)
    sim = AerSimulator(seed_simulator=seed)
    counts = sim.run(transpile(qc, sim), shots=shots).result().get_counts()
    out = overlap_estimates(counts, shots)
    out["exact_overlap"] = classical_overlap(angles_a, angles_b)
    out["backend"] = backend_description(sim)
    return out
