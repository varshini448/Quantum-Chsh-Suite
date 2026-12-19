# Quantum Entanglement Certification Suite

**Bell-state, CHSH and Mermin inequality tests with a hardware-noise threshold analysis (Qiskit)**

- **Author:** Varshini P, B.Tech Information Technology (3rd year), Easwari Engineering College
- **Program:** Quantum Computing Virtual Internship, project submission
- **Project level:** Advanced (Internship Handbook, Project 26: *Bell State Generator & CHSH Inequality Violation Experiment*), extended with additional features
- **Tested with:** Python 3.12, Qiskit 2.6.3, qiskit-aer 0.18.4

---

## 1. Problem statement

Classical physics assumes *local realism*: objects carry pre-set properties and nothing influences a distant object faster than light. In 1969 Clauser, Horne, Shimony and Holt showed that any such model must satisfy

> **|S| ≤ 2**, where S = ⟨A₀B₀⟩ − ⟨A₀B₁⟩ + ⟨A₁B₀⟩ + ⟨A₁B₁⟩

Quantum mechanics allows an entangled pair to reach **|S| = 2√2 ≈ 2.828** (Tsirelson's bound). Measuring S is therefore a direct test of whether a device produces *genuine* entanglement rather than classical correlation.

Real quantum hardware is noisy. This project asks two questions:

1. Can we reproduce the CHSH violation in Qiskit and match theory exactly?
2. **How much gate noise and readout noise can the entanglement survive before the violation disappears?**

## 2. What the project does

| Stage | Module | Output |
|---|---|---|
| 1 | State factory | Circuits for all four Bell states and a 3-qubit GHZ state, verified by fidelity and counts |
| 2 | Parameterised CHSH circuit | Bell pair followed by a symbolic `Ry(theta)` on qubit 0 |
| 3 | Measurement engine | Exact values with `StatevectorEstimator`, plus finite-shot "experimental" values on `AerSimulator` with standard errors |
| 4 | Classical-bound check | Brute force over all 16 deterministic local strategies, and the implied CHSH-game win probability |
| 5 | Noise stress test | CX depolarizing error, readout error and both together, with thresholds found numerically and compared with theory |
| 6 | Mermin extension | 3-qubit GHZ state, M = ⟨XXX⟩ − ⟨XYY⟩ − ⟨YXY⟩ − ⟨YYX⟩ (local limit 2, quantum 4) |
| 7 | Interactive prototype | Web page with live sliders for angle, gate error, readout error and shots |

### Beyond the handbook (what is new in this submission)

- A **computational proof** of the classical bound (all 16 local strategies) instead of only quoting it.
- **Shot-based CHSH with error bars** built from raw counts (basis changes plus parity), cross-checked against the Estimator.
- A **2-D noise map** (gate error × readout error) with the theoretical S = 2 boundary overlaid.
- **Mermin inequality on GHZ** showing that larger entangled states are more fragile.
- An **interactive prototype** for demonstrating the result live.
- **Verification of the handbook's reference table** (see section 6).

## 3. Quantum computing concepts used

- **Superposition**: Hadamard gate.
- **Entanglement**: CNOT after H produces Bell states `|Φ±⟩`, `|Ψ±⟩` and the GHZ state.
- **Measurement in rotated bases**: `Ry(θ)` for the angle sweep, `H` to measure X, `S†` then `H` to measure Y.
- **Pauli observables and expectation values**: ⟨ZZ⟩, ⟨ZX⟩, ⟨XZ⟩, ⟨XX⟩ via `SparsePauliOp` and via counts parity.
- **Bell/CHSH and Mermin inequalities**, Tsirelson's bound.
- **Noise models**: two-qubit depolarizing error and symmetric readout (bit-flip) error.

## 4. Theory used to validate the code

With `|Φ⁺⟩` and `Ry(θ)` on qubit 0 (labels are *(Alice = qubit 0, Bob = qubit 1)*):

- ⟨ZZ⟩ = cos θ, ⟨ZX⟩ = −sin θ, ⟨XZ⟩ = sin θ, ⟨XX⟩ = cos θ
- S₁(θ) = ⟨ZZ⟩ − ⟨ZX⟩ + ⟨XZ⟩ + ⟨XX⟩ = **2(cos θ + sin θ)**, S₂(θ) = **2(cos θ − sin θ)**
- Gate noise: S = 2√2 (1 − p)  → violation lost at **p\* = 1 − 1/√2 ≈ 0.2929**
- Readout noise: S = 2√2 (1 − 2r)²  → violation lost at **r\* = (1 − 2^(−1/4))/2 ≈ 0.0796**
- GHZ with two noisy CX gates: M = 4(1 − p)²  → also lost at p\* ≈ 0.2929
- CHSH game win probability = ½ + S/8 (classical ≤ 75%, quantum 85.36%)

## 5. How to run

```bash
python -m venv venv && source venv/bin/activate      # Windows: venv\Scripts\activate
pip install -r requirements.txt
python quantum_chsh_suite.py            # full run (about 30 seconds)
python quantum_chsh_suite.py --quick    # fast smoke test
```

Google Colab: upload `quantum_chsh_suite.py`, then run `!pip install qiskit qiskit-aer pylatexenc` followed by `%run quantum_chsh_suite.py`.

Outputs are written to `results/`: six PNG figures, `results.json`, `summary.txt` and `circuit.txt`. A fixed random seed (`--seed 2026`) makes every number reproducible.

The interactive prototype is `prototype/chsh_entanglement_lab.html`. Open it in any browser, or publish the folder with GitHub Pages.

## 6. Results (8192 shots per setting, seed 2026)

| Quantity | Result | Theory |
|---|---|---|
| Bell and GHZ state fidelity | 1.0000 for all five states | 1 |
| S₁(π/4) ideal (Estimator) | 2.8284 | 2√2 = 2.8284 |
| Max gap between Estimator and 2(cos θ ± sin θ) | 8.9 × 10⁻¹⁶ | 0 |
| RMS gap of shot-based sweep from exact curve | 0.011 | shot noise only |
| Max \|S\| over 16 local strategies | 2 | 2 |
| CHSH game win rate (quantum, ideal) | 85.36% | 85.36% |
| S at 15% CX error | 2.403 | 2.404 |
| CX error where S falls to 2 | 29.1% | 29.3% |
| Readout error where S falls to 2 | 8.3% | 8.0% |
| Device-like preset (CX 1%, 1-qubit 0.05%, readout 2%) | S = 2.567 ± 0.008 (67σ above 2) | about 2.57 |
| Mermin M for GHZ, ideal | 4.000 | 4 |
| Mermin violation lost at CX error | 29.1% | 29.3% |
| Share of the tested noise grid that still violates CHSH | 42% | n/a |

Simulated thresholds are found by linear interpolation between grid points, which explains the small difference from theory.

### Note on the handbook reference table

The handbook's benchmark table lists S₁ ≈ 1.98 at θ = π/4 with about 15% CX depolarizing noise. With Qiskit's `depolarizing_error(p, 2)` convention, simulation and theory both give **2.40** at 15%, and S reaches 1.98 near p ≈ 30%. The handbook value probably uses a different noise definition. All other rows of its ideal-value table (θ = 0, π/4, π/2, 3π/4, π) are reproduced exactly.

### Figures

| File | Content |
|---|---|
| `results/fig0_circuit.png` | CHSH circuit (H, CX, Ry(θ)) |
| `results/fig1_bell_ghz_counts.png` | Measurement counts for four Bell states and GHZ |
| `results/fig2_chsh_curves.png` | S₁(θ), S₂(θ): exact and shot-based, against the classical and quantum bounds |
| `results/fig3_noise_thresholds.png` | S against CX error and against readout error, simulation versus theory |
| `results/fig4_noise_heatmap.png` | S over gate error × readout error, with theory boundary |
| `results/fig5_mermin.png` | Mermin value for GHZ against CX error |

## 7. Challenges and how they were handled

- **Qubit ordering.** Qiskit Pauli strings are little-endian. Observable labels are defined as (Alice, Bob) and reversed once when building `SparsePauliOp`. A mix-up flips a sign and hides the violation.
- **Estimator broadcasting.** Sweeping one parameter over four observables needs angles reshaped to `(n, 1, 1)`.
- **Noise disappearing in transpilation.** Circuits are transpiled with `optimization_level=0` so every CX keeps its error channel.
- **Reference mismatch.** The handbook's 15% benchmark did not reproduce, so the analysis was re-derived analytically and checked by simulation.

## 8. Limitations

- Simulator study only: not yet run on a real IBM Quantum backend.
- Simple noise models (no T1/T2 relaxation, crosstalk, drift or coherent errors); measurement rotations are noiseless.
- Simulation cannot close the locality or detection loopholes of a real Bell test.
- Only 2 and 3 qubits are studied.

## 9. Future scope

- Run on an IBM Quantum device through `EstimatorV2` and compare with the simulated thresholds.
- Add thermal relaxation (T1/T2) and readout-error mitigation to see how much of the violation can be recovered.
- Scale the Mermin test to n-qubit GHZ states.
- Connect to device-independent cryptography (Ekert91): the CHSH value bounds the secret key rate.

## 10. Project structure

```
quantum-chsh-suite/
├── quantum_chsh_suite.py          # all code, commented
├── requirements.txt
├── README.md
├── SUBMISSION_CHECKLIST.md
├── results/                       # figures, results.json, summary.txt
├── prototype/chsh_entanglement_lab.html
└── presentation/Quantum_Entanglement_Certification_Suite.pptx
```

## 11. References and acknowledgements

- Quantum Computing Internship Handbook, Project 26 (Bell State Generator and CHSH Inequality Violation Experiment)
- IBM Quantum documentation: CHSH inequality tutorial
- Qiskit and Qiskit Aer documentation
- J. F. Clauser, M. A. Horne, A. Shimony, R. A. Holt, *Proposed Experiment to Test Local Hidden-Variable Theories*, Phys. Rev. Lett. 23, 880 (1969)
- B. S. Tsirelson, *Quantum generalizations of Bell's inequality*, Lett. Math. Phys. 4, 93 (1980)
- N. D. Mermin, *Extreme quantum entanglement in a superposition of macroscopically distinct states*, Phys. Rev. Lett. 65, 1838 (1990)
- **AI assistance:** Claude (Anthropic) was used to help draft the code, this report and the slides. All code was run by the author and the results above come from that run.
