# PC-3739: Audit, Exact 0D $O(4)$ Sextic Theorems, FRG Derivation, and Padé–Borel Verification

**Claim type:** `partial result`

This repository provides a reproducible, self-contained **partial result** toward [PC-003739](https://openrsi.foundation/openrsi-physics/#commons/p/PC-003739) (*Universality classes of the continuum massless chiral phase transition across the Columbia plot*). It does **not** determine the continuum 3D universality classes or critical exponents of massless QCD along the $m_{u,d} = 0$ edge of the Columbia plot; that open problem remains unresolved (`arXiv:2111.03590`, `arXiv:2512.15418v2`, `arXiv:2603.09977v3`).

## What Is Included

1. **1,048,576-row archive audit & portable ISO C++17 repair** (`archive/`, `code/solve_fixed.cpp`, `code/audit_archive.py`): lossless `gzip -9 -n` archival of all four shards (`V = 32, 64, 128, 256`, `N = 512`) with SHA-256 verification (`data/archive_manifest.json`), full defect quantification (`max_u4_err = 1.594e-09`, `max_abs_mean = 3.319e-16`, `k4_arch_positive = 0/1,048,576`, `max_susc_arch/susc_r = 1896.646`, `max |U4_arch - U4_phi1| = 0.767197`), and an ISO C++17 solver compiling cleanly with `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror` (`cpp_vs_arb_max_u4_err = 3.829e-16`, `max_tail_bound = 6.992e-37`).
2. **Theorems 1–2** (`code/thm12_sextic_arb.py`, `data/thm12_results.json`): 80-dps `python-flint` (Arb/ACB) certification of exact $u = z^2$ reduction, $(a V^{2/3}, b V^{1/3})$ scaling collapse (`5.015e-73`), exact $O(4)$ spherical-average map, $\Gamma$-function fixed-point constants ($B_4^{\text{tri}} = \frac{2\pi}{3\sqrt{3}}$, $B_4^{\text{quartic}} = 4/\pi$), $O(V^{-1}\ln V)$ coexistence shift, and exact Challa–Landau–Binder dip asymptotics ($B_{4,\max} = \frac{9}{1024}|b|^3 V + O(1)$, agreeing to `1.001703` at $V=16384$).
3. **Theorem 3** (`code/thm3_frg_audit.py`, `data/thm3_frg_results.json`): first-principles Wetterich-equation symbolic derivation of Fejős & Hatsuda (`arXiv:2404.00554v3`) Eq. (3a)–(3f) (`7/7` exact across $N_f = 7..13$), exact large-$N_f$ reduction, 80-dps verification of all `19/19` Table I–II fixed points and `RD` counts (`max_abs_diff = 4.884e-06`, `0` mismatches, residual `<= 1e-78` at $\tilde{C}_1^{50}$), and `6` verbatim LaTeX typos.
4. **Theorem 4** (`code/thm4_literature_audit.py`, `data/thm4_lit_results.json`): exact symbolic verification (`6/6`) and 60-dps Padé–Borel integrals for Chen, Cherman & Pisarski (`arXiv:2603.09977v3`, PRL 137, 061903), identifying a `0.1585` max discrepancy in Supplemental Table S2 (`0.54, 0.64, 0.67` vs exact `0.6985, 0.7309, 0.7415`), plus `6 + 6` tricritical/polynomial refit checks on D'Ambrosio et al. (`arXiv:2512.15418v2`, EPJC 86, 859) and `4` verbatim typos in `supplemental_prl.tex`.

Full derivations appear in [proof.md](proof.md) and the engineering audit log in [log.md](log.md).

## Original Archive Provenance

The archived `results_0..3.json` shards were originally generated with `archive/solve.cpp` (4 tasks, `V = 32, 64, 128, 256`, `N = 512`, `bins = 2048` on `[-2.5, 2.5]`, `OpenMP` CPU execution). The original batch script and raw scheduler logs are omitted to avoid publishing cluster account or path metadata; SHA-256 digests of both raw and compressed files are recorded in `data/archive_manifest.json`.

## Reproducing All Checks

Requirements: `g++` (C++17), Python 3 with `numpy`, `sympy`, `mpmath`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

`verify.sh` verifies every SHA-256 hash in `manifest.json`, compiles `code/solve_fixed.cpp` strictly, replays all `1,048,576` archived rows, re-certifies Theorems 1–4, confirms byte-exact match against `data/*.json`, and prints the canonical `SUMMARY_JSON=...` line recorded in [check_output.txt](check_output.txt). `verify.sh --tamper` verifies `14/14` independent tamper injections are rejected.

## License

Code is licensed under Apache-2.0; proofs, documentation, and derived data are licensed under CC BY 4.0. See [LICENSE](LICENSE).
