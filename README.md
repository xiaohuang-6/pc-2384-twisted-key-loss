# PC-2384: Sharp Locking Lower Bounds, Full-Rank Linear Tightening, Continuous Zero-Key Ceilings, Entropy Obstructions, and Ebit-Stability Reduction

This repository contains a **partial result** toward OpenRSI Physics Commons problem **`PC-2384`** (`PC-002384`): *Correlation-dependent loss of two-way distillable key from twisted states*.

It explicitly builds around and does **not** overlap with prior accepted Physics Commons submissions:
- `#12759` (Tianyu Chen, accepted 29 Dec 2026 on `PC-2384`): universal $1/\sqrt{M}$ privacy-test ceiling, factor-2 converse $K_D \le 2 E_{\mathcal{Z}}^\infty$, Winter continuity of $E_{\mathcal{Z}}$, zero-key `PC-2384` bound, pure-shield bound, one-way-optimal bound, and sharpened irreducible Schmidt-twisted bound.
- `#13730` (Huai-Ming Yu, accepted 30 Dec 2026 on `PC-14816`): zero-key continuity, ray continuity from white noise, and single-Bell-pair equivalence for global continuity of $K_D$.
- `#133` (Denis Titov, accepted on `PC-266`): exact loss under arbitrary local shield channels for reverse-hashing-saturating states.
- `#3245`: catalog consistency report linking `PC-266`, `PC-10068`, and `PC-10069`.

## Main Results (Summary)

Whether a uniform quantitative bound on $\Delta K_D(\rho) := K_D(aA'':BB')_\rho - K_D(A'':BB')_\rho$ tending to zero as $\iota := I(a:BB'|A'')_\rho \to 0$ exists for *all* finite-dimensional twisted states (in particular, bound-entangled positive-key retained states with $E_D(A'':BB') = 0$ and $K_D(A'':BB') > 0$) remains strictly **open**. Within this repository, we prove and certify five complementary theorems:

1. **Theorem 1 — Sharp dimension-growth lower bound on `PC-2384` at every $\iota \in (0, 1]$ (`scripts/prove_theorem_1.py`, `data/results_t1.json`).** Flagging the locking state of Liu, Yu, and Qiao (`arXiv:2612.26590v2`, Theorem 1) against a pure product state on $F = 0$ (so $K_D(aA'':BB') = pk$ and $K_D(A'':BB') = p K_D(\rho) \le p U_{k,\theta}$ hold unconditionally via exact ccq upper/lower proofs with zero additivity assumption) and embedding into a finite-dimensional twisted state yields $\Delta K_D(\Omega^{(p)}) \ge p(k - U_{k,\theta})$ and $p(1 - h_2(1/(2d))) \le I(a:BB'|A'')_{\Omega^{(p)}} \le p$, proving $f^*(\iota, d_{\min}) \ge c(\theta^*)\,\iota\log_2 d_{\min} - O(\iota)$ for every $\iota \in (0, 1]$ (with exact 64x64 6-qubit operator checks, symbolic Eq. (A1)-(A2) block-matrix verification, exact quadratic optimization of $\theta^*$, and multi-copy error-disturbance analysis).
2. **Theorem 2 — Parameter-free twirled-Petz $O(\iota/\mu_*)$ bound under full-rank marginals & twisted-state witness (`scripts/prove_theorem_2.py`, `data/results_t2.json`).** Under only full-rank marginals $\rho_{aA''} > 0$ and $\rho_{A''BB'} > 0$ ($\rho_{aA''BB'}$ itself need not have full rank), proves $\lambda_{\min}(\tilde{\rho}_{aA''BB'}) \ge \mu_* := \lambda_{\min}(\rho_{A''BB'})\lambda_{\min}(\rho_{aA''})/\lambda_{\max}(\rho_{A''})$ for the JRSWW twirled Petz map (`arXiv:1509.07127`, Thm. 2.1), exact sharp $\|\Delta\|_2^2 \le 2\delta^2$ non-commuting $D \le D_2$ bound, yielding $\Delta K_D(\rho) \le 2\log_2(1 + 2(1-2^{-\iota})/\mu_*) \le 4\iota/\mu_*$ (linear in $\iota$, zero $\log_2 d$ factor!) plus a star-shaped mixture bound for non-zero $E_{\mathcal{Z}}$, an explicit rank-deficient non-Schmidt Pauli-twisted family $\rho^{(q)}_{aAB}$ ($d_A d_B = 4 > 1$, $\mathrm{rank} = 2 < 8$, $K_D(A:B) = 0$, $\mu_*(q) > 0$), and the exact rank-deficit spectral constraint $\mu_* \le \sqrt{1-2^{-\iota}}/(D-r)$.
3. **Theorem 3 — Continuous zero-key privacy-test ceiling bridging $1/M \leftrightarrow 1/\sqrt{M}$ (`scripts/prove_theorem_3.py`, `data/results_t3.json`).** Closes the $\epsilon = 1 - p_{\mathrm{agree}} \to 0^+$ discontinuity of `#12759` Theorem 1(2) with exact one-shot bound $D_2(q \| (1-\epsilon)/M) \le h_2(\epsilon) + \epsilon\log_2(M-1)$, exact crossover $\epsilon^*(M) \sim 1/(2\sqrt{M})$, upgraded strong-converse exponent $\max\{R/2, \min\{\alpha, R\}\}$, and certified positive-$K_D$ single-copy witnesses inside $q_{\max}(M,\epsilon) < q < \sqrt{(1-\epsilon)/M}$.
4. **Theorem 4 — Dimension-free entropy-of-shield & classical-$a$ locking obstruction (`scripts/prove_theorem_4.py`, `data/results_t4.json`).** Proves $\Delta K_D(\rho) \le \min\{S(A''BB')_\rho, S(\sigma_{A'B'}) + I(a:BB'|A'')_\rho\}$, classical-$a$ obstruction $\Delta K_D(\rho) \le S(\sigma_{A'B'}) - S(a|A''BB')_\rho \le S(\sigma_{A'B'})$ (checked on `arXiv:2612.26590v2`), almost-pure shield continuity, exact reverse/forward hashing CMI bounds (tightening `#133`), and self-contained Winter+Uhlmann $E_{\mathrm{sq}}$ continuity $2v\log_2 d + g(v)$ with $v = \sqrt{2\delta - \delta^2}$.
5. **Theorem 5 — Quantitative reduction of full `PC-2384` to uniform ebit-perturbation stability & Hadamard $\tau_0$ separable witness (`scripts/prove_theorem_5.py`, `data/results_t5.json`).** Proves $\Delta K_D(\rho) \le \phi_d(\min\{\kappa_{\delta(\iota), d}, \log_2 d\})$ via Schmitt & Sutter (`arXiv:2610.35722`, Lemma 2.1), evaluates all unconditional $\Delta_{\mathrm{ebit}}(\sigma, \epsilon)$ branches, and certifies an explicit finite convex-combination separable state $\sigma_{\mathrm{sep}}$ upper-bounding $E_R(\tau_0)$ (and hence $E_{\mathrm{cert}}(\tau_0), E_{\mathcal{Z}}(\tau_0)$) strictly below 1 bit without an SDP solver.

See `proof.md` for complete proofs and `data/audit_report.json` for the dynamic primary-source audit (11 `checked_by_calculation` entries, zero hardcoded booleans, plus 14 `manual_reading_only` entries).

## Reproducibility

```bash
chmod +x verify.sh
./verify.sh
```

Requirements: Python 3 (`python-flint`, `mpmath`, `sympy`, `numpy`, `scipy`, `matplotlib` for regenerating figures) and GCC/C++17 (`g++`). Zero PDFs, `.tex` sources, or private data are stored in this repository.

## License & Attribution

Text and data: CC BY 4.0. Code: Apache-2.0. Contributor: Xiao Huang (Duke University, ORCID `0000-0002-8680-7029`).
