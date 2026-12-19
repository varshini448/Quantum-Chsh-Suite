#!/usr/bin/env python3
"""
Quantum Entanglement Certification Suite
========================================
Bell states, CHSH & Mermin inequality tests, and a noise-threshold analysis
(Quantum Computing Internship - Advanced-level handbook Project 26, extended).

What this script does
---------------------
1. Builds all four Bell states and a 3-qubit GHZ state and verifies them.
2. Sweeps a measurement angle (theta) and computes the CHSH witnesses S1, S2
   (a) exactly with Qiskit's StatevectorEstimator and
   (b) the "experimental" way: finite shots on AerSimulator.
3. Proves the classical bound |S| <= 2 by brute force over every local
   deterministic strategy, and converts S into a CHSH-game win probability.
4. Stress-tests entanglement under hardware-style noise
   (CX depolarizing error, readout error, both together) and finds the
   error rate at which the CHSH violation is lost.
5. Extension: Mermin inequality on a GHZ state (quantum 4 vs classical 2).

Run:   python quantum_chsh_suite.py            (full run, ~1-3 minutes)
       python quantum_chsh_suite.py --quick    (fast smoke test)
Output: ./results/*.png, results.json, summary.txt

Requires: qiskit>=2.0, qiskit-aer, numpy, matplotlib (pylatexenc for circuit PNG)
"""
import argparse
import itertools
import json
import os

import matplotlib
matplotlib.use("Agg")  # no display needed (works in Colab / servers)
import matplotlib.pyplot as plt
import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit import Parameter
from qiskit.primitives import StatevectorEstimator
from qiskit.quantum_info import SparsePauliOp, Statevector
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, ReadoutError, depolarizing_error

SQRT2 = np.sqrt(2.0)
TSIRELSON = 2 * SQRT2          # quantum maximum of CHSH  (~2.828)
CLASSICAL = 2.0                # local-hidden-variable limit
THETA = Parameter("theta")     # symbolic measurement-rotation angle


# --------------------------------------------------------------------------
# 1. STATE FACTORY
# --------------------------------------------------------------------------
def create_bell_state(label: str = "phi+") -> QuantumCircuit:
    """Return a 2-qubit circuit preparing one of the four Bell states."""
    qc = QuantumCircuit(2, name=label)
    qc.h(0)          # |00> -> (|00>+|10>)/sqrt2   (superposition)
    qc.cx(0, 1)      # -> (|00>+|11>)/sqrt2         (entanglement)
    if label in ("phi-", "psi-"):
        qc.z(0)      # flips the relative phase
    if label in ("psi+", "psi-"):
        qc.x(1)      # swaps 00/11 -> 01/10
    if label not in ("phi+", "phi-", "psi+", "psi-"):
        raise ValueError(f"unknown Bell state '{label}'")
    return qc


def create_ghz_state(n: int = 3) -> QuantumCircuit:
    """(|0...0> + |1...1>)/sqrt2 on n qubits."""
    qc = QuantumCircuit(n, name=f"ghz{n}")
    qc.h(0)
    for q in range(1, n):
        qc.cx(0, q)
    return qc


EXPECTED_STATES = {
    "phi+": np.array([1, 0, 0, 1]) / SQRT2,
    "phi-": np.array([1, 0, 0, -1]) / SQRT2,
    "psi+": np.array([0, 1, 1, 0]) / SQRT2,
    "psi-": np.array([0, 1, -1, 0]) / SQRT2,   # Qiskit ordering |q1 q0>
}


def verify_states(shots: int, seed: int):
    """Check fidelity against the textbook vector and sample measurement counts."""
    sim = AerSimulator(seed_simulator=seed)
    out = {}
    for label in EXPECTED_STATES:
        qc = create_bell_state(label)
        fid = abs(np.vdot(EXPECTED_STATES[label], Statevector(qc).data)) ** 2
        m = qc.copy(); m.measure_all()
        counts = sim.run(transpile(m, sim), shots=shots).result().get_counts()
        out[label] = {"fidelity": float(fid), "counts": counts}
    ghz = create_ghz_state(3)
    fid = abs(Statevector(ghz).data[[0, 7]] @ np.array([1, 1]) / SQRT2) ** 2
    m = ghz.copy(); m.measure_all()
    counts = sim.run(transpile(m, sim), shots=shots).result().get_counts()
    out["ghz3"] = {"fidelity": float(fid), "counts": counts}
    return out


# --------------------------------------------------------------------------
# 2. OBSERVABLES AND CHSH WITNESSES
#    Convention: an observable label is (op on qubit 0 = Alice, op on qubit 1 = Bob).
#    Qiskit Pauli strings are little-endian (rightmost char = qubit 0) so we
#    reverse the tuple when building a SparsePauliOp.
# --------------------------------------------------------------------------
PAIRS = [("Z", "Z"), ("Z", "X"), ("X", "Z"), ("X", "X")]


def pauli_string(ops):
    return "".join(reversed(ops))


def chsh_circuit(prep: QuantumCircuit) -> QuantumCircuit:
    """Bell state followed by a parameterized Ry(theta) on qubit 0."""
    qc = prep.copy()
    qc.ry(THETA, 0)
    return qc


def combine_chsh(E: dict):
    """E maps (alice_op, bob_op) -> expectation value."""
    s1 = E[("Z", "Z")] - E[("Z", "X")] + E[("X", "Z")] + E[("X", "X")]
    s2 = E[("Z", "Z")] + E[("Z", "X")] - E[("X", "Z")] + E[("X", "X")]
    return s1, s2


def exact_chsh_sweep(angles):
    """Noise-free S1(theta), S2(theta) using StatevectorEstimator."""
    qc = chsh_circuit(create_bell_state("phi+"))
    obs = [SparsePauliOp(pauli_string(p)) for p in PAIRS]
    pub = (qc, obs, np.asarray(angles).reshape(-1, 1, 1))
    evs = StatevectorEstimator().run([pub]).result()[0].data.evs  # (n_angles, 4)
    s1 = np.array([combine_chsh(dict(zip(PAIRS, row)))[0] for row in evs])
    s2 = np.array([combine_chsh(dict(zip(PAIRS, row)))[1] for row in evs])
    return s1, s2


# --------------------------------------------------------------------------
# 3. SHOT-BASED ("EXPERIMENTAL") MEASUREMENT ON AER
# --------------------------------------------------------------------------
def _basis_change(qc, qubit, basis):
    if basis == "X":
        qc.h(qubit)
    elif basis == "Y":
        qc.sdg(qubit); qc.h(qubit)       # rotates Y eigenbasis onto Z


def correlator(prep, bases, backend, shots, seed):
    """<P_0 P_1 ... P_{n-1}> estimated from counts; returns (value, std. error)."""
    n = prep.num_qubits
    qc = QuantumCircuit(n, n)
    qc.compose(prep, inplace=True)
    for q, b in enumerate(bases):
        _basis_change(qc, q, b)
    qc.measure(range(n), range(n))
    tqc = transpile(qc, backend, optimization_level=0)   # keep gate structure
    counts = backend.run(tqc, shots=shots, seed_simulator=seed).result().get_counts()
    total = sum(counts.values())
    val = sum((-1) ** bin(int(k, 2)).count("1") * v for k, v in counts.items()) / total
    return val, float(np.sqrt(max(1 - val ** 2, 1e-12) / total))


def chsh_shots(prep, backend, shots, seed):
    """Run the 4 measurement settings and return (S1, S2, std. error of S)."""
    E, se2 = {}, 0.0
    for i, p in enumerate(PAIRS):
        E[p], se = correlator(prep, p, backend, shots, seed + i)
        se2 += se ** 2
    s1, s2 = combine_chsh(E)
    return s1, s2, float(np.sqrt(se2))


def build_noise_model(cx_error=0.0, readout_error=0.0, oneq_error=0.0):
    nm = NoiseModel()
    if cx_error > 0:
        nm.add_all_qubit_quantum_error(depolarizing_error(cx_error, 2), ["cx"])
    if oneq_error > 0:
        nm.add_all_qubit_quantum_error(depolarizing_error(oneq_error, 1), ["sx", "x"])
    if readout_error > 0:
        r = readout_error
        nm.add_all_qubit_readout_error(ReadoutError([[1 - r, r], [r, 1 - r]]))
    return nm


def noisy_backend(seed, **kw):
    return AerSimulator(noise_model=build_noise_model(**kw), seed_simulator=seed)


# --------------------------------------------------------------------------
# 4. CLASSICAL BOUND PROOF + CHSH GAME
# --------------------------------------------------------------------------
def classical_bound_bruteforce():
    """Try every deterministic local strategy (a0,a1,b0,b1 in {+1,-1}).
    Shared randomness is just a mixture of these, so it cannot do better."""
    best = 0
    for a0, a1, b0, b1 in itertools.product([1, -1], repeat=4):
        s = a0 * b0 - a0 * b1 + a1 * b0 + a1 * b1
        best = max(best, abs(s))
    return best


def game_win_probability(S):
    """Winning probability of the CHSH game implied by a CHSH value S."""
    return 0.5 + abs(S) / 8


# --------------------------------------------------------------------------
# 5. MERMIN INEQUALITY (extension): M = XXX - XYY - YXY - YYX on GHZ
#    local hidden variables: |M| <= 2     quantum (GHZ): M = 4
# --------------------------------------------------------------------------
MERMIN_TERMS = [("XXX", +1), ("XYY", -1), ("YXY", -1), ("YYX", -1)]


def mermin_value(backend, shots, seed):
    prep, total, se2 = create_ghz_state(3), 0.0, 0.0
    for i, (bases, sign) in enumerate(MERMIN_TERMS):
        v, se = correlator(prep, bases, backend, shots, seed + i)
        total += sign * v; se2 += se ** 2
    return total, float(np.sqrt(se2))


# --------------------------------------------------------------------------
# PLOTTING HELPERS
# --------------------------------------------------------------------------
def style_bounds(ax):
    ax.axhline(CLASSICAL, color="crimson", ls="--", lw=1.4, label="Classical limit  |S| = 2")
    ax.axhline(-CLASSICAL, color="crimson", ls="--", lw=1.4)
    ax.axhspan(CLASSICAL, TSIRELSON, color="seagreen", alpha=0.10)
    ax.axhspan(-TSIRELSON, -CLASSICAL, color="seagreen", alpha=0.10)
    ax.axhline(TSIRELSON, color="seagreen", ls=":", lw=1.4, label="Tsirelson bound  2\u221a2")
    ax.axhline(-TSIRELSON, color="seagreen", ls=":", lw=1.4)


def crossing(x, y, level):
    """x where the (decreasing) curve y first crosses `level` (linear interp)."""
    x, y = np.asarray(x), np.asarray(y)
    for i in range(len(x) - 1):
        if (y[i] - level) * (y[i + 1] - level) <= 0 and y[i] != y[i + 1]:
            return float(x[i] + (level - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i]))
    return None


# --------------------------------------------------------------------------
# MAIN EXPERIMENT PIPELINE
# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="fewer shots / grid points")
    ap.add_argument("--out", default="results")
    ap.add_argument("--seed", type=int, default=2026)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    SH = 2000 if a.quick else 8192          # shots per measurement setting
    R = {}                                    # everything we report goes in here
    log = []

    def say(msg=""):
        print(msg); log.append(msg)

    say("=" * 66)
    say(" QUANTUM ENTANGLEMENT CERTIFICATION SUITE  (CHSH + Mermin)")
    say("=" * 66)

    # ---- Step 1: states -----------------------------------------------------
    st = verify_states(1024, a.seed)
    R["state_verification"] = {k: v["fidelity"] for k, v in st.items()}
    say("\n[1] State verification (fidelity with textbook vector, 1024 shots)")
    for k, v in st.items():
        say(f"    {k:5s} fidelity = {v['fidelity']:.4f}   counts = {v['counts']}")

    fig, axs = plt.subplots(1, 5, figsize=(17, 3.2))
    for ax, (k, v) in zip(axs, st.items()):
        keys = sorted(v["counts"]); ax.bar(keys, [v["counts"][x] for x in keys], color="#4c72b0")
        ax.set_title(k.replace("phi", "\u03a6").replace("psi", "\u03a8").upper() if k != "ghz3" else "GHZ (3 qubits)")
        ax.set_ylim(0, 700)
    axs[0].set_ylabel("counts (1024 shots)")
    plt.tight_layout(); plt.savefig(f"{a.out}/fig1_bell_ghz_counts.png", dpi=160); plt.close()

    try:
        chsh_circuit(create_bell_state("phi+")).draw("mpl", filename=f"{a.out}/fig0_circuit.png")
    except Exception as e:                                # pylatexenc missing
        say(f"    (circuit PNG skipped: {e})")
    with open(f"{a.out}/circuit.txt", "w") as f:
        f.write(str(chsh_circuit(create_bell_state("phi+")).draw("text")))

    # ---- Step 2: ideal sweep -------------------------------------------------
    n_ang = 21 if a.quick else 41
    angles = np.linspace(0, 2 * np.pi, n_ang)
    s1, s2 = exact_chsh_sweep(angles)
    a1, a2 = 2 * (np.cos(angles) + np.sin(angles)), 2 * (np.cos(angles) - np.sin(angles))
    R["ideal_max_abs_error_vs_analytic"] = float(max(np.abs(s1 - a1).max(), np.abs(s2 - a2).max()))
    R["ideal_S1_at_pi_over_4"] = float(exact_chsh_sweep([np.pi / 4])[0][0])
    R["ideal_S2_at_3pi_over_4"] = float(exact_chsh_sweep([3 * np.pi / 4])[1][0])
    say("\n[2] Ideal CHSH sweep (StatevectorEstimator)")
    say(f"    S1(pi/4)  = {R['ideal_S1_at_pi_over_4']:.4f}   (Tsirelson = {TSIRELSON:.4f})")
    say(f"    S2(3pi/4) = {R['ideal_S2_at_3pi_over_4']:.4f}")
    say(f"    max |numerical - analytic 2(cos\u00b1sin)| = {R['ideal_max_abs_error_vs_analytic']:.2e}")

    # shot-based version (noise free)
    ang_sh = np.linspace(0, 2 * np.pi, 21 if a.quick else 25)
    sim = AerSimulator(seed_simulator=a.seed)
    sh = [chsh_shots(chsh_circuit(create_bell_state("phi+")).assign_parameters({THETA: t}), sim, SH, a.seed)
          for t in ang_sh]
    s1_sh = np.array([x[0] for x in sh]); s2_sh = np.array([x[1] for x in sh]); se_sh = np.array([x[2] for x in sh])
    exact_at = np.array([2 * (np.cos(t) + np.sin(t)) for t in ang_sh])
    R["shot_sweep_rms_dev_from_exact"] = float(np.sqrt(np.mean((s1_sh - exact_at) ** 2)))
    say(f"    shot-based sweep ({SH} shots/setting): RMS deviation from exact = {R['shot_sweep_rms_dev_from_exact']:.4f}")

    fig, ax = plt.subplots(figsize=(9, 5))
    style_bounds(ax)
    ax.plot(angles, s1, "-", c="#1f77b4", lw=2, label="S\u2081(\u03b8) exact")
    ax.plot(angles, s2, "-", c="#ff7f0e", lw=2, label="S\u2082(\u03b8) exact")
    ax.errorbar(ang_sh, s1_sh, se_sh, fmt="o", c="#1f77b4", ms=4, capsize=2, label=f"S\u2081 simulated ({SH} shots)")
    ax.errorbar(ang_sh, s2_sh, se_sh, fmt="s", c="#ff7f0e", ms=4, capsize=2, label=f"S\u2082 simulated ({SH} shots)")
    for t in (np.pi / 4, 3 * np.pi / 4):
        ax.axvline(t, color="gray", lw=0.8, ls="-.")
    ax.set_xticks([0, np.pi / 2, np.pi, 3 * np.pi / 2, 2 * np.pi])
    ax.set_xticklabels(["0", "\u03c0/2", "\u03c0", "3\u03c0/2", "2\u03c0"])
    ax.set_xlabel("rotation angle \u03b8 (rad)"); ax.set_ylabel("CHSH value S")
    ax.set_title("CHSH violation on |\u03a6\u207a\u27e9: quantum curves leave the classical band")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), fontsize=8, ncol=3); ax.grid(alpha=0.25)
    plt.tight_layout(); plt.savefig(f"{a.out}/fig2_chsh_curves.png", dpi=160); plt.close()

    # ---- Step 3: classical bound & game -------------------------------------
    R["classical_bruteforce_max"] = classical_bound_bruteforce()
    R["game_win_classical"] = 0.75
    R["game_win_quantum_ideal"] = float(game_win_probability(TSIRELSON))
    say("\n[3] Classical bound proof (16 deterministic local strategies)")
    say(f"    max |S| over all strategies = {R['classical_bruteforce_max']}")
    say(f"    CHSH-game win probability: classical <= 75.00%, quantum = {100 * R['game_win_quantum_ideal']:.2f}%")

    # ---- Step 4: CX depolarizing sweep --------------------------------------
    prep_pi4 = chsh_circuit(create_bell_state("phi+")).assign_parameters({THETA: np.pi / 4})
    cx_grid = np.linspace(0, 0.35, 8 if a.quick else 15)
    cx_S, cx_se = [], []
    for i, p in enumerate(cx_grid):
        s, _, se = chsh_shots(prep_pi4, noisy_backend(a.seed, cx_error=p), SH, a.seed + 10 * i)
        cx_S.append(s); cx_se.append(se)
    cx_S = np.array(cx_S)
    analytic_cx = TSIRELSON * (1 - cx_grid)
    p_star_sim = crossing(cx_grid, cx_S, 2.0)
    p_star_th = 1 - 1 / SQRT2
    R["cx_threshold_simulated"] = p_star_sim
    R["cx_threshold_theory"] = float(p_star_th)
    R["S_at_cx_15pct_simulated"] = float(np.interp(0.15, cx_grid, cx_S))
    R["S_at_cx_15pct_theory"] = float(TSIRELSON * 0.85)
    say("\n[4] CX depolarizing-noise sweep  (S1 at theta = pi/4)")
    say(f"    theory  S = 2\u221a2 (1-p)  ->  entanglement lost at p* = 1 - 1/\u221a2 = {p_star_th:.4f}")
    say(f"    simulated crossing of S = 2 at p* = {p_star_sim:.4f}")
    say(f"    S at p = 15%:  simulated {R['S_at_cx_15pct_simulated']:.3f}  vs theory {R['S_at_cx_15pct_theory']:.3f}")

    # ---- Step 5: readout error sweep ----------------------------------------
    ro_grid = np.linspace(0, 0.15, 8 if a.quick else 13)
    ro_S = np.array([chsh_shots(prep_pi4, noisy_backend(a.seed, readout_error=r), SH, a.seed + 100 + 10 * i)[0]
                     for i, r in enumerate(ro_grid)])
    r_star_th = (1 - 2 ** -0.25) / 2
    R["readout_threshold_simulated"] = crossing(ro_grid, ro_S, 2.0)
    R["readout_threshold_theory"] = float(r_star_th)
    say("\n[5] Readout (measurement) error sweep")
    say(f"    theory  S = 2\u221a2 (1-2r)\u00b2  ->  r* = {r_star_th:.4f};  simulated r* = {R['readout_threshold_simulated']:.4f}")

    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    for ax, x, y, th, xl, ttl in [
        (axs[0], cx_grid, cx_S, analytic_cx, "CX depolarizing error p", "Gate noise"),
        (axs[1], ro_grid, ro_S, TSIRELSON * (1 - 2 * ro_grid) ** 2, "readout error r (per qubit)", "Measurement noise")]:
        ax.axhline(2, color="crimson", ls="--", label="classical limit 2")
        ax.axhline(TSIRELSON, color="seagreen", ls=":", label="Tsirelson 2\u221a2")
        ax.plot(x, th, "k-", lw=1.2, label="theory")
        ax.plot(x, y, "o", c="#1f77b4", label="simulation")
        ax.fill_between(x, 0, 2, color="crimson", alpha=0.07)
        ax.set_xlabel(xl); ax.set_ylabel("S\u2081(\u03c0/4)"); ax.set_title(ttl); ax.grid(alpha=.25); ax.legend(fontsize=8)
    axs[0].axvline(p_star_th, color="gray", ls="-."); axs[1].axvline(r_star_th, color="gray", ls="-.")
    plt.tight_layout(); plt.savefig(f"{a.out}/fig3_noise_thresholds.png", dpi=160); plt.close()

    # ---- Step 6: 2-D heat-map -------------------------------------------------
    cxg = np.linspace(0, 0.30, 7 if a.quick else 13)
    rog = np.linspace(0, 0.10, 6 if a.quick else 11)
    H = np.zeros((len(rog), len(cxg)))
    for j, r in enumerate(rog):
        for i, p in enumerate(cxg):
            H[j, i] = chsh_shots(prep_pi4, noisy_backend(a.seed, cx_error=p, readout_error=r),
                                 SH, a.seed + 1000 + 97 * j + i)[0]
    fig, ax = plt.subplots(figsize=(8, 5.2))
    im = ax.imshow(H, origin="lower", aspect="auto", cmap="RdYlGn", vmin=0.8, vmax=TSIRELSON,
                   extent=[cxg[0], cxg[-1], rog[0], rog[-1]])
    ax.contour(cxg, rog, H, levels=[2.0], colors="k", linewidths=2)
    pp = np.linspace(0, 1 - 1 / SQRT2, 200)                       # analytic S = 2 boundary
    ax.plot(pp, (1 - (SQRT2 * (1 - pp)) ** -0.5) / 2, "w--", lw=2, label="theory: S = 2")
    ax.set_xlim(cxg[0], cxg[-1]); ax.set_ylim(rog[0], rog[-1]); ax.legend(loc="upper right", fontsize=8)
    ax.set_xlabel("CX depolarizing error p"); ax.set_ylabel("readout error r")
    ax.set_title("CHSH value S\u2081(\u03c0/4): black = simulated S = 2, dashed = theory")
    plt.colorbar(im, label="S"); plt.tight_layout(); plt.savefig(f"{a.out}/fig4_noise_heatmap.png", dpi=160); plt.close()
    R["heatmap_fraction_violating"] = float((H > 2).mean())

    # ---- Step 7: realistic-hardware preset ----------------------------------
    preset = dict(cx_error=0.01, oneq_error=0.0005, readout_error=0.02)
    s_dev, _, se_dev = chsh_shots(prep_pi4, noisy_backend(a.seed, **preset), 4 * SH, a.seed + 5)
    R["device_like_S"] = float(s_dev); R["device_like_se"] = se_dev
    R["device_like_sigma_above_2"] = float((s_dev - 2) / se_dev)
    say("\n[6] Device-like preset (CX 1 %, 1-qubit 0.05 %, readout 2 %)")
    say(f"    S = {s_dev:.3f} \u00b1 {se_dev:.3f}  ->  {R['device_like_sigma_above_2']:.0f} \u03c3 above the classical limit")

    # ---- Step 8: Mermin on GHZ ------------------------------------------------
    m_grid = np.linspace(0, 0.30, 7 if a.quick else 13)
    m_vals = np.array([mermin_value(noisy_backend(a.seed, cx_error=p), SH, a.seed + 2000 + 10 * i)[0]
                       for i, p in enumerate(m_grid)])
    R["mermin_ideal"] = float(mermin_value(AerSimulator(seed_simulator=a.seed), SH, a.seed)[0])
    R["mermin_threshold_simulated"] = crossing(m_grid, m_vals, 2.0)
    say("\n[7] Mermin inequality on GHZ (local limit 2, quantum 4)")
    say(f"    ideal M = {R['mermin_ideal']:.3f};  violation lost at CX error p = {R['mermin_threshold_simulated']:.4f}")
    fig, ax = plt.subplots(figsize=(7, 4.4))
    ax.axhline(2, color="crimson", ls="--", label="local hidden-variable limit 2")
    ax.axhline(4, color="seagreen", ls=":", label="quantum maximum 4")
    ax.plot(m_grid, m_vals, "o-", c="#6a3d9a", label="Mermin M (simulated)")
    ax.set_xlabel("CX depolarizing error p"); ax.set_ylabel("M"); ax.grid(alpha=.25); ax.legend(fontsize=8)
    ax.set_title("GHZ state is more fragile than a Bell pair")
    plt.tight_layout(); plt.savefig(f"{a.out}/fig5_mermin.png", dpi=160); plt.close()

    # ---- Save --------------------------------------------------------------
    R["config"] = {"shots_per_setting": SH, "seed": a.seed, "quick": a.quick}
    with open(f"{a.out}/results.json", "w") as f:
        json.dump(R, f, indent=2, default=lambda o: None if o is None else float(o))
    with open(f"{a.out}/summary.txt", "w") as f:
        f.write("\n".join(log))
    say(f"\nSaved figures, results.json and summary.txt in ./{a.out}/")


if __name__ == "__main__":
    main()
