# Tensor-Product and Commuting-Operator Quantum Values of the $K_n$ Colouring Game Below $p_{\mathrm{th}}$

Self-contained exact-arithmetic strategies, rational NPA level-`1+AB` sum-of-squares certificates, and standalone zero-dependency Python verification scripts for the complete-graph colouring game of W. Bolduc and M. Jennings, *Quantum Coloring Games on Complete Graphs*, preprint [`arXiv:2611.19002v1`](https://arxiv.org/abs/2611.19002v1) (2026).

---

## Evidence Classes & Terminology

Every statement in this repository carries one of four evidence classes:

1. **Proved exactly:** Verified from committed data in exact integer, rational, and cyclotomic arithmetic (zero floating-point operations, no external solver) by `scripts/coloring_game_verify.py` and `scripts/coloring_game_results.py`.
2. **Certified two-sided bounds:** Lower bounds from exact finite-dimensional strategies and upper bounds from exact rational sum-of-squares certificates (extended between adjacent certified points by convexity); **no exact value is claimed on these intervals**.
3. **Numerical evidence only:** Floating-point SDP scans (`data/coloring_game/npa_scan_*.json`) and seesaw runs (`data/coloring_game/seesaw_n4_m3.json`), included solely as context and never used as proof.
4. **Published by others:** Prior results from `arXiv:2611.19002v1` (the synchronous strategy of Section 4.1, Theorem 4.3.2, Theorem 4.4.6, and the Section 4.5 dumping strategy beating synchronous strategies at small $p$) and the classical optimum for $0 < p < 2/(m+2)$ formalized in Lean in `the-omega-institute/trureturing` (issue `#33102`, PR `#33142`, 2026-11-22).

Throughout this repository, **"quantum value"** always names the correlation set: the **tensor-product quantum value** (finite-dimensional strategies), the **commuting-operator quantum value**, or **both tensor-product and commuting-operator quantum values** where both coincide.

---

## Problem Statement (Source: `arXiv:2611.19002v1`)

In the $K_n$ colouring game with $m$ colours ($2 \le m < n$) and diagonal weight $p \in [0, 1]$ (`arXiv:2611.19002v1`, Section 1.2):
- Alice and Bob receive inputs $x, y \in [n]$ with $\pi(x, x) = p / n$ and $\pi(x, y) = (1 - p) / (n(n - 1))$ for $x \neq y$, and output colours $a, b \in [m]$, winning when $(x = y) \leftrightarrow (a = b)$.
- Writing $\xi = \sum_x P(a = b \mid x, x)$ and $\mu' = \sum_{x \neq y} P(a = b \mid x, y)$, the winning probability is $1 - p + p\,\xi/n - (1 - p)\,\mu' / (n(n - 1))$.
- **Published by others (`arXiv:2611.19002v1`):**
  - The quantum synchronous value (Theorem 4.3.2, attained by the Fourier-basis strategy of Section 4.1) is $p + (1 - p)\bigl(1 - \frac{n - m}{m(n - 1)}\bigr)$.
  - Theorem 4.4.6 proves synchronous optimality for $p \ge p_{\mathrm{th}} := \frac{2n - m}{(m + 2)n - 2m}$ ($5/14$ for $(4, 3)$, $7/19$ for $(5, 3)$, and $3/11$ for $(5, 4)$). Section 5.1 leaves open optimal quantum strategies below $p_{\mathrm{th}}$ and the threshold below which synchronous strategies cease to be optimal.
  - Section 4.5 exhibits a deterministic dumping strategy with $\xi = m - 2$, $\mu' = 0$, winning with probability $1 - p + p\,(m - 2)/n$, which strictly beats the synchronous value for $p < 4/31$ at $(4, 3)$, $p < 5/29$ at $(5, 3)$, and $p < 5/53$ at $(5, 4)$. **This suboptimality of synchronous strategies at small $p$ follows from Section 4.5 of `arXiv:2611.19002v1` and is not new.**
- **Published by others (`the-omega-institute/trureturing`, PR `#33142`):** The classical optimum for $0 < p < 2 / (m + 2)$ is proved in Lean (e.g., $\max(5/6 + p/6,\, 1 - 3p/4)$ for $(4, 3)$), while explicitly noting that the quantum clause remains open.

---

## Quick Verification

Requirements: Python 3.10+ (standard library only for full exact verification; `pytest` optional for the test suite).

```bash
./verify.sh
```

Using exact Python integers and `Fraction` arithmetic only (no floats, no external solver; about 5 minutes on one core, most of it the four $256 \times 256$ Gram matrices of $(5, 4)$), `./verify.sh` checks:
1. `scripts/coloring_game_verify.py`: builds the Section 4.1 Fourier strategies exactly over $\mathbb{Q}(\zeta_N)$ ($N = \mathrm{lcm}(n, m) \in \{12, 15, 20\}$), verifies PVMs and exact $(\xi, \mu')$, verifies the Section 4.5 dumping strategies, cross-checks exhaustive classical enumeration against the closed form of `trureturing` PR `#33142` on the grid $p = k/200 < 2/(m+2)$ (`0` mismatches), and verifies all **19 rational NPA level-`1+AB` sum-of-squares certificates** (`\lambda \cdot 1 - W_p = \sum_{ij} G_{ij} u_i^\dagger u_j` in canonical normal form + exact pivoted $LDL^\top$ positive semidefiniteness), matching `data/coloring_game/verification.json` exactly.
2. `scripts/coloring_game_results.py`: rebuilds `data/coloring_game/results.json` from verified certificates and strategies and checks exact equality.
3. `tests/test_coloring_game.py` (algebra, Hadamard family, 6 mutation tests, integer-vs-`Fraction` $LDL^\top$, consistency, and hygiene checks when `pytest` is installed; run `python3 -m pytest -q tests/` to also re-run all 19 `test_certificate_exact` cases via `pytest`).

---

## Summary of Results

### Overview Table

| $(n, m)$ | Paper $p_{\mathrm{th}}$ (Thm. 4.4.6, published by others) | Synchronous line (proved here over $\mathbb{Q}(\zeta_N)$) | Proved exact synchronous optimality — **both tensor-product and commuting-operator quantum values** (**proved exactly**) | Synchronous suboptimal via Section 4.5 dumping line (**published by others**) | Undecided intermediate range | Largest certified two-sided gap below proved threshold (**certified two-sided bounds**) |
|---|---:|---|---|---|---|---:|
| $(4, 3)$ | $5/14 \approx 0.3571$ | $8/9 + \frac{1}{9}p$ | $[143/1000,\, 1)$ (`cert_n4_m3_p143_1000_tight.json`) | $p < 4/31 \approx 0.1290$ | $[4/31,\, 143/1000)$ | $\le 0.007499$ |
| $(5, 3)$ | $7/19 \approx 0.3684$ | $5/6 + \frac{1}{6}p$ | $[181/1000,\, 1)$ (`cert_n5_m3_p181_1000_tight.json`) | $p < 5/29 \approx 0.1724$ | $[5/29,\, 181/1000)$ | $\le 0.003165$ |
| $(5, 4)$ | $3/11 \approx 0.2727$ | $15/16 + \frac{1}{16}p$ | $[13/100,\, 1)$ (`cert_n5_m4_p13_100_tight.json`) | $p < 5/53 \approx 0.0943$ | $[5/53,\, 13/100)$ | $\le 0.013177$ |

*(Every tight certificate at $p_1$ certifies $\omega_{\mathrm{qc}}(p_1) \le \omega_{\mathrm{sync}}(p_1)$; because both the tensor-product quantum value and the commuting-operator quantum value are convex in $p$, at most $1$ at $p = 1$, and bounded below by the affine Section 4.1 strategy line which equals $1$ at $p = 1$, both quantum values equal the synchronous line on the entire interval $[p_1, 1]$.)*

### 1. $(n, m) = (4, 3)$

- **Baseline (proved exactly):** Section 4.1 Fourier strategy over $\mathbb{Q}(\zeta_{12})$ ($\xi = 4$, $\mu' = 4/3$, value $8/9 + p/9$) matches tight level-`1+AB` certificates at $p = 5/14$ ($\lambda = 13/14$) and $p = 1/2$ ($\lambda = 17/18$); classical enumeration agrees with `trureturing` PR `#33142` across all `79` grid points $k/200 < 2/5$ (`0` mismatches).
- **Proved exactly on $[143/1000, 1)$:** both tensor-product and commuting-operator quantum values equal $8/9 + p/9$ (tight certificate `cert_n4_m3_p143_1000_tight.json`, $\lambda = 8143/9000$, Gram size `81`, rank `54`, `123` orbit parameters).
- **Certified two-sided bounds on $[0, 143/1000]$ (no exact value claimed):** between adjacent certified points $(0, 1)$, $(1/10, 12100013/13000000)$, $(1/8, 4567313/5000000)$, $(4/31, 9107239/10000000)$, $(27/200, 2267933/2500000)$, $(13/94, 9056551/10000000)$, $(7/50, 9050879/10000000)$, $(71/500, 2261853/2500000)$, $(1/7, 9047629/10000000)$, and $(143/1000, 8143/9000)$, $\max(\text{sync line}, \text{dump line}) \le \text{tensor-product quantum value} \le \text{commuting-operator quantum value} \le \text{linear interpolation of } \lambda$, with largest gap at most **`0.007499`** (occurring at $p = 4/31$; down to $\le 0.000001$ on $[1/7, 143/1000]$).
- **Numerical evidence only (not proofs):**
  - Symmetry-reduced NPA level `1+AB` (`data/coloring_game/npa_scan_n4_m3.json`): bisection exceeds the synchronous line by $> 2 \times 10^{-7}$ at $p = 0.142797$ and coincides to solver accuracy at $p = 0.142844$; at $p \in \{1/100, 1/20, 1/10\}$ the slope $(1 - \text{NPA})/p$ is within `1.9e-7` of `9/13` (numerical identification only).
  - Seesaw over POVMs in local dimensions `2, 3, 4` (`data/coloring_game/seesaw_n4_m3.json`, `24` runs of `4` restarts): no strategy exceeding $\max(\text{sync line}, \text{dump line})$ was found (largest difference `-4.1e-9`).
  - Failed attempt (`data/coloring_game/npa_scan_n4_m3_level2.json`): SCS at NPA level 2 stopped `optimal_inaccurate` at $p = 1/20$ with `0.961873 < 0.9625` (below the exact dumping strategy value), so it is not a valid upper bound and is archived only as a failed attempt.

### 2. $(n, m) = (5, 3)$

- **Proved exactly on $[181/1000, 1)$:** both tensor-product and commuting-operator quantum values equal $5/6 + p/6$ (Section 4.1 strategy over $\mathbb{Q}(\zeta_{15})$, $\xi = 5, \mu' = 10/3$; tight certificate `cert_n5_m3_p181_1000_tight.json`, $\lambda = 1727/2000$, Gram size `121`, rank `68`, `123` orbit parameters).
- **Certified two-sided bounds on $[0, 181/1000]$ (no exact value claimed):** certified points $(0, 1)$, $(1/10, 4603311/5000000)$, $(5/29, 8652339/10000000)$, $(9/50, 67448/78125)$, and $(181/1000, 1727/2000)$; largest gap at most **`0.003165`** (at $p = 5/29$; $\le 0.000002$ on $[9/50, 181/1000]$).
- **Numerical evidence only (`data/coloring_game/npa_scan_n5_m3.json`):** level-`1+AB` bisection leaves the synchronous line between $p = 0.179310$ and $p = 0.180172$; small-$p$ slope is within `4.7e-6` of `96/121`.

### 3. $(n, m) = (5, 4)$

- **Proved exactly on $[13/100, 1)$:** both tensor-product and commuting-operator quantum values equal $15/16 + p/16$ (Section 4.1 strategy over $\mathbb{Q}(\zeta_{20})$, $\xi = 5, \mu' = 5/4$, plus exact verification of the 1-parameter $4 \times 4$ complex Hadamard family in `tests/test_coloring_game.py`; tight certificates `cert_n5_m4_p13_100_tight.json`, $\lambda = 1513/1600$, and `cert_n5_m4_p3_20_tight.json`, $\lambda = 303/320$, Gram size `256`, rank `144`, `132` orbit parameters).
- **Certified two-sided bounds on $[0, 13/100]$ (no exact value claimed):** certified points $(0, 1)$, $(1/20, 2442471/2500000)$, $(5/53, 9565731/10000000)$, and $(13/100, 1513/1600)$; largest gap at most **`0.013177`** (at $p = 5/53$).
- **Numerical evidence only (`data/coloring_game/npa_scan_n5_m4.json`):** SCS level-`1+AB` bisection leaves the synchronous line between $p = 0.122170$ and $p = 0.125649$.

---

## Repository Layout

```text
.
├── README.md
├── LICENSE                                          # MIT License
├── pyproject.toml
├── .gitignore
├── verify.sh                                        # One-command zero-dependency exact verifier
├── src/qc_lab/
│   ├── __init__.py
│   └── coloring_game.py                             # Exact cyclotomic strategies, canonical algebra, exact LDL^T
├── scripts/
│   ├── coloring_game_verify.py                      # Exact re-verifier for all 19 certificates & strategies
│   └── coloring_game_results.py                     # Rebuilds results.json from verified data
├── tests/
│   └── test_coloring_game.py                        # Algebra, baseline, 19-cert, 6-mutation & hygiene tests
└── data/coloring_game/
    ├── certificates/cert_*.json                     # 19 exact rational NPA level-1+AB SOS certificates
    ├── verification.json                            # Committed output of coloring_game_verify.py
    ├── results.json                                 # Committed output of coloring_game_results.py
    ├── npa_scan_n4_m3.json                          # Numerical evidence only (not proof)
    ├── npa_scan_n4_m3_level2.json                   # Failed attempt / numerical evidence only (not proof)
    ├── npa_scan_n5_m3.json                          # Numerical evidence only (not proof)
    ├── npa_scan_n5_m4.json                          # Numerical evidence only (not proof)
    └── seesaw_n4_m3.json                            # Numerical evidence only (not proof)
```

---

## References

- **W. Bolduc and M. Jennings**, *Quantum Coloring Games on Complete Graphs*, preprint [`arXiv:2611.19002v1`](https://arxiv.org/abs/2611.19002v1) (2026-11-13; e-print gzipped tar SHA-256 `a05dd80e5044f905c364262a55ae26541dbf7254917c5aa923022c0d392ec3ee`).
- **M. Navascués, S. Pironio, and A. Acín**, *A convergent hierarchy of semidefinite programs characterizing the set of quantum correlations*, New J. Phys. **10**, 073013 (2008), [`arXiv:0803.4290`](https://arxiv.org/abs/0803.4290).
- **The Omega Institute (`the-omega-institute/trureturing`)**, Lean formalization of the classical optimum for $0 < p < 2/(m + 2)$, issue `#33102` and PR `#33142` (merged 2026-11-22).
