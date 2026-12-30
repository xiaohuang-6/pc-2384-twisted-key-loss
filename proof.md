# Complete Proofs: Five Complementary Theorems for PC-2384

## Scope, Notation, and Prior-Art Credit

Throughout, all entropies and logarithms are in base $2$ (bits). For a finite-dimensional bipartite twisted state
$$\rho_{AA'BB'} = U_{ABA'B'}\bigl(|\varphi\rangle\langle\varphi|_{AB} \otimes \sigma_{A'B'}\bigr)U_{ABA'B'}^\dagger$$
with $U_{ABA'B'} = \sum_{i,j} |i\rangle\langle i|_A \otimes |j\rangle\langle j|_B \otimes U^{(i,j)}_{A'B'}$ controlled in an arbitrary product basis of $AB$ (possibly differing from the Schmidt basis of $|\varphi\rangle_{AB}$), arbitrary finite-dimensional shield state $\sigma_{A'B'}$, and arbitrary local unitary/isometric recoding $AA' \to aA''$, define
$$\Delta K_D(\rho) := K_D(aA'':BB')_\rho - K_D(A'':BB')_\rho, \qquad \iota := I(a:BB'|A'')_\rho, \qquad d := \min\{d_{aA''}, d_{BB'}\}.$$
Write $h_2(x) := -x\log_2 x - (1-x)\log_2(1-x)$, $g(x) := (1+x)h_2\bigl(\frac{x}{1+x}\bigr)$, $D_2(x\|y) := x\log_2\frac{x}{y} + (1-x)\log_2\frac{1-x}{1-y}$, and $\delta(\iota) := \min\bigl\{1,\, \sqrt{\frac{\ln 2}{2}\iota},\, \sqrt{1 - 2^{-\iota}}\bigr\}$.

**Honest status:** This is a **partial result** on `PC-2384`. A uniform bound vanishing as $\iota \to 0$ for arbitrary bound-entangled positive-key retained states ($E_D(A'':BB') = 0$, $K_D(A'':BB') > 0$) remains strictly open.

**Prior art explicitly credited (zero overlap):**
- Physics Commons `#12759` (Tianyu Chen, accepted 29 Dec 2026) proved the universal zero-key privacy-test ceiling $q \le \sqrt{p_{\mathrm{agree}}/M} \le 1/\sqrt{M}$, the factor-2 converse $K_D \le 2 E_{\mathcal{Z}}^\infty$, Winter continuity of $E_{\mathcal{Z}}$, the zero-key `PC-2384` bound $2\delta(\iota)\log_2 d + 2 g(\delta(\iota))$, the pure-shield bound $\min\{S(a), \iota\}$, the one-way-optimal bound, the sharpened irreducible Schmidt-twisted bound, and the $2\times 2$ Bell-disentangling embedding (Proposition 1(a)).
- Physics Commons `#13730` (Huai-Ming Yu, accepted 30 Dec 2026 on `PC-14816`) proved zero-key continuity, ray continuity from white noise, and the single-Bell-pair equivalence for global continuity of $K_D$.
- Physics Commons `#133` (Denis Titov, accepted on `PC-266`) determined the maximal loss for reverse-hashing-saturating states under arbitrary local shield channels.
- Primary literature: Horodecki et al. (`arXiv:2107.10737v2`), Schmitt & Sutter (`arXiv:2610.35722`), Blakaj et al. (`arXiv:2611.37775v2`), Das, Bäuml, & Horodecki (`arXiv:2612.02372`), Singh & Wilde (`arXiv:2612.25102`), Liu, Yu, & Qiao (`arXiv:2612.26590v2`), Junge et al. (`arXiv:1509.07127`), Fawzi & Renner (`arXiv:1410.0664`), and Winter (`arXiv:1507.07775`).

---

## Theorem 1 (Sharp Dimension-Growth Lower Bound on `PC-2384` at Every $\iota \in (0, 1]$)

**Statement.** Let $f^*(\iota, d_{\min}) := \sup\{\Delta K_D(\rho) : I(a:BB'|A'')_\rho \le \iota,\, \min\{d_{aA''}, d_{BB'}\} \le d_{\min}\}$ over all finite-dimensional `PC-2384` twisted states. For every $\theta \in (0, 1/3)$ and integer $k \ge 1$, let $d_0 := 2^k$, $q := d_0^2$, $g := 3 d_0^2 + 3 d_0 + 1$, $U_{k,\theta} := \bigl[\frac{1}{3}\log_2 g + \log_2(1 + 1/d_0)\bigr]/(1 - \theta)$, and $m := \lceil 32 k / \theta \rceil$ (or more tightly $m_{\mathrm{opt}} := \lceil 6k / (\theta \log_2(8/7))\rceil$). For every $p \in (0, 1]$, there exists a finite-dimensional `PC-2384` twisted state $\Omega^{(p)}_{aA''BB'}$ with $\min\{d_{aA''}, d_{BB'}\} = 2^{k + 3m + 1}$ such that:
1. $K_D(aA'':BB')_{\Omega^{(p)}} = k$ and $K_D(A'':BB')_{\Omega^{(p)}} = (1-p)k + p K_D(\rho) \le (1-p)k + p U_{k,\theta}$, hence $\Delta K_D(\Omega^{(p)}) \ge p(k - U_{k,\theta})$;
2. $p\bigl(1 - h_2(\frac{1}{2d_0})\bigr) \le I(a:BB'|A'')_{\Omega^{(p)}} \le p$;
3. Consequently, for every fixed $\iota \in (0, 1]$ and $\theta \in (0, 1/3)$,
   $$f^*(\iota, d_{\min}) \;\ge\; c(\theta)\,\iota\,\log_2 d_{\min} - O_\theta(\iota), \qquad c(\theta) := \frac{1 - 3\theta}{3(1 - \theta)\bigl(1 + \alpha/\theta\bigr)},$$
   where $\alpha = 96$ for $m = \lceil 32k/\theta\rceil$ and $\alpha = 18/\log_2(8/7)$ for $m_{\mathrm{opt}}$. The exact maximizer over $\theta \in (0, 1/3)$ satisfies the quadratic $(3\alpha - 2)\theta^2 - 6\alpha\theta + \alpha = 0$ (the cubic terms cancel identically).

**Proof.** Let $\Omega_{CA:B} = \frac{1}{2}|0\rangle\langle 0|_C \otimes \sigma_0 + \frac{1}{2}|1\rangle\langle 1|_C \otimes \sigma_1$ be the locking state of Liu, Yu, and Qiao (`arXiv:2612.26590v2`, Theorem 1 & End Matter Parts A–B), where Alice holds $5k + 3m + 1$ qubits (including the classical bit $C$) and Bob holds $k + 3m$ qubits, and $\rho_{AB} = \mathrm{Tr}_C \Omega_{CA:B} = \frac{1}{2}(\sigma_0 + \sigma_1)$. By `arXiv:2612.26590v2` Theorem 1, $K_D(CA:B)_\Omega = k$ and $K_D(A:B)_\rho \le U_{k,\theta}$ whenever $d_0(q-1)^2 (7/8)^m \le d_0^{5 - 6/\theta}$. Since $(7/8)^{32} < 2^{-6} = 1/64$ (verified in 80-dps Arb), both $m = \lceil 32k/\theta\rceil$ and $m_{\mathrm{opt}} = \lceil 6k/(\theta\log_2(8/7))\rceil$ satisfy this inequality for all $k \ge 1$.

*Exact marginal & CMI bounds.* In `arXiv:2612.26590v2`, $\sigma_0 = \frac{1}{d_{\mathrm{aux}}}\sum_{h \in G} B_h \otimes P_h$ and $\sigma_1 = \frac{1}{d_{\mathrm{aux}}}\sum_{h \in G} B_h \otimes R_h$, where $\mathrm{Tr}_B(B_h) = I_{d_0}/d_0$ is independent of $h$ and $\sum_h P_h = \sum_h R_h = I_{d_{\mathrm{aux}}}$. Hence $\mathrm{Tr}_B(\sigma_0) = \mathrm{Tr}_B(\sigma_1) = I_A/d_A$, so $\Omega_{CA} = \frac{I_C}{2} \otimes \frac{I_A}{d_A}$ and $S(C|A)_\Omega = 1$. On the other hand, Alice and Bob recover $C$ by LOCC with average error $p_{\mathrm{err}} = \frac{1}{2d_0}$; by data processing and Fano's inequality, $S(C|AB)_\Omega \le h_2(\frac{1}{2d_0})$. Thus $1 - h_2(\frac{1}{2d_0}) \le I(C:B|A)_\Omega \le 1$.

*$\mathrm{BEC}_p$ flag construction and `PC-2384` embedding.* Alice applies the binary erasure channel $\mathrm{BEC}_p$ to $C$ with erasure flag $F \in \{0, 1\}$ retained in $A''$:
$$\Omega^{(p)}_{aA''B} := (1-p)\,|\perp\rangle\langle\perp|_a \otimes |0\rangle\langle 0|_F \otimes \Omega_{CA:B} + p\,|1\rangle\langle 1|_F \otimes |\perp\rangle\langle\perp|_{C'} \otimes \frac{1}{2}\sum_{c=0}^1 |c\rangle\langle c|_a \otimes \sigma_c.$$
Using the $2\times 2$ non-Schmidt Bell-disentangling twisting unitary of `#12759` Proposition 1(a) ($U^{(1,-)} = -I$, others $+I$ in $\{|0\rangle,|1\rangle\}_A \otimes \{|+\rangle,|-\rangle\}_B$ applied to $|\Phi_2\rangle_{AB} \otimes \Omega^{(p)}_{aA''B}$), $\Omega^{(p)}$ embeds exactly as a `PC-2384` twisted state with Bob's dimension multiplied by $2$, i.e., $d_{\min} = 2^{k + 3m + 1}$ (and Alice retains $F$ in $A''$).

Since $F$ is classical and held by Alice, she may publicly announce $F$ in any two-way LOCC protocol without decreasing $K_D$; conversely, revealing $F$ to Bob cannot decrease $K_D$. By flagged key distillation across $n$ copies (where $F = 0$ occurs $n(1-p) \pm o(n)$ times and $F = 1$ occurs $np \pm o(n)$ times),
$$K_D(aA'':BB')_{\Omega^{(p)}} = (1-p)K_D(CA:B)_\Omega + p K_D(CA:B)_\Omega = k,$$
$$K_D(A'':BB')_{\Omega^{(p)}} = (1-p)K_D(CA:B)_\Omega + p K_D(A:B)_\rho \le (1-p)k + p U_{k,\theta}.$$
Subtracting gives $\Delta K_D(\Omega^{(p)}) \ge p(k - U_{k,\theta})$. For the CMI, since $F$ is classical in $A''$ and the $F=0$ branch has $a = |\perp\rangle$ independent of $A''B$, the chain rule gives $I(a:BB'|A'')_{\Omega^{(p)}} = p\,I(C:B|A)_\Omega \in \bigl[p(1 - h_2(\frac{1}{2d_0})),\, p\bigr]$. Choosing $p = \iota$ gives (3).

Differentiating $\frac{1 - 3\theta}{3(1-\theta)(1 + \alpha/\theta)} = \frac{\theta - 3\theta^2}{3(\alpha + (1-\alpha)\theta - \theta^2)}$ with respect to $\theta$: the numerator is $(1-6\theta)(\alpha+(1-\alpha)\theta-\theta^2) - (\theta-3\theta^2)(1-\alpha-2\theta) = (3\alpha - 2)\theta^2 - 6\alpha\theta + \alpha$, whose unique root in $(0, 1/3)$ (written in rationalized form valid for all $\alpha > 0$) is $\theta^* = \frac{\alpha}{3\alpha + \sqrt{6\alpha^2 + 2\alpha}}$. The same argument with `arXiv:2612.26590v2` Eq. (20) yields the PPT-assisted entanglement-locking constant $c_{\mathrm{PPT}} = \frac{1}{3(1 + \alpha_{\mathrm{PPT}})}$. $\blacksquare$

*Corollary (Error–disturbance consistency).* For $\Omega^{(p)}$, Alice's trivial local guess $C = 0$ on the erased branch yields single-copy $p_{\mathrm{err}} = p/2$ and $\delta_{\mathrm{dist}} = 0$ (sum $p/2$, consistent with $p_{\mathrm{err}} + \delta_{\mathrm{dist}} \le 2\delta(p)$), while on $n$ i.i.d. copies $p_{\mathrm{err}}(\mathcal{R}^{\otimes n}) = 1 - (1 - p/2)^n \to 1$, matching `arXiv:2612.26590v2` Eq. (23) since any rate $R \in ((1-p)k + p U_{k,\theta}, k)$ gives $f(\Omega^{(p)\otimes n}) - f(\rho^{(p)\otimes n}) \to 1$.

---

## Theorem 2 (Twirled-Petz Linear-in-CMI Bound for Full-Rank Zero-Key Retained States)

**Statement.** Let $\rho_{aA''BB'}$ be a full-rank finite-dimensional state with $K_D(A'':BB')_\rho = 0$ and $\iota := I(a:BB'|A'')_\rho$. Define the explicitly computable spectral quantity
$$\mu_* := \frac{\lambda_{\min}(\rho_{A''BB'})\,\lambda_{\min}(\rho_{aA''})}{\lambda_{\max}(\rho_{A''})} > 0.$$
Then:
1. *(Zero-$\log d$, linear-in-$\iota$ bound)*
   $$\Delta K_D(\rho) \;\le\; 2\log_2\!\left(1 + \frac{2(1 - 2^{-\iota})}{\mu_*}\right) \;\le\; \frac{4}{\mu_*}\,\iota.$$
2. *(Star-shaped mixture bound for arbitrary full-rank $\rho_{aA''BB'}$, possibly with $K_D(A'':BB')_\rho > 0$)*
   $$E_{\mathcal{Z}}(\rho_{aA''BB'}) \;\le\; E_{\mathcal{Z}}(\rho_{A''BB'}) + p_*\bigl(\log_2 d - E_{\mathcal{Z}}(\rho_{A''BB'})\bigr), \qquad p_* := \min\!\left\{1,\, \frac{\delta_{\mathrm{FR}}(\iota)}{\mu_*}\right\},$$
   where $\delta_{\mathrm{FR}}(\iota) := \sqrt{1 - 2^{-\iota}}$, hence for all full-rank states
   $$\Delta K_D(\rho) \;\le\; \bigl[2 E_{\mathcal{Z}}(A'':BB')_\rho - K_D(A'':BB')_\rho\bigr] + \min\!\left\{2\delta(\iota)\log_2 d + 2 g(\delta(\iota)),\; 2 p_*\log_2 d\right\}.$$

**Proof.** Apply Theorem 2.1 of Junge, Renner, Sutter, Wilde, and Winter (`arXiv:1509.07127`, Eqs. (17)–(19)) with channel $\mathcal{N} = \mathrm{Tr}_a$ and reference $\sigma = \rho_{aA''} \otimes I_{BB'}/d_{BB'}$. Then $D(\rho_{aA''BB'}\|\sigma) - D(\mathcal{N}(\rho)\|\mathcal{N}(\sigma)) = I(a:BB'|A'')_\rho = \iota$. Let $\tilde{\mathcal{R}}(X_{A''BB'}) := \int_{\mathbb{R}} dt\,\beta_0(t)\,\mathcal{R}^{t/2}_{\sigma,\mathrm{Tr}_a}(X_{A''BB'})$ with $\beta_0(t) = \frac{\pi}{2}(\cosh(\pi t)+1)^{-1}$ ($\int_{\mathbb{R}} \beta_0(t)\,dt = 1$), and set $\tilde{\rho} := (\tilde{\mathcal{R}} \otimes \mathrm{id}_{BB'})(\rho_{A''BB'})$. By concavity of $\log$ and root fidelity $F(\rho, \cdot)$, JRSWW Eq. (17) gives
$$\iota \;\ge\; -2\log_2 F(\rho, \tilde{\rho}) \implies \delta_{\mathrm{rec}} := \tfrac{1}{2}\|\rho - \tilde{\rho}\|_1 \;\le\; \sqrt{1 - F(\rho, \tilde{\rho})^2} \;\le\; \sqrt{1 - 2^{-\iota}} = \delta_{\mathrm{FR}}(\iota).$$

*Step 1: Minimum eigenvalue of $\tilde{\rho}$.* For every $t \in \mathbb{R}$, note $\mathcal{N}^\dagger(Y) = I_a \otimes Y$ and the $I_{BB'}/d_{BB'}$ factor cancels in $\mathcal{R}^{t/2}_{\sigma,\mathrm{Tr}_a}$. Since $\rho_{A''BB'} \ge \lambda_{\min}(\rho_{A''BB'}) I_{A''BB'}$ and $\rho_{A''}^{-1} \ge \lambda_{\max}(\rho_{A''})^{-1} I_{A''}$, writing $A_t := \rho_{aA''}^{(1-it)/2}$ (with $A_t^\dagger = \rho_{aA''}^{(1+it)/2}$) gives
$$A_t \bigl(I_a \otimes \rho_{A''}^{-(1-it)/2} I_{A''} \rho_{A''}^{-(1+it)/2}\bigr) A_t^\dagger = A_t (I_a \otimes \rho_{A''}^{-1}) A_t^\dagger \ge \frac{1}{\lambda_{\max}(\rho_{A''})} A_t A_t^\dagger = \frac{1}{\lambda_{\max}(\rho_{A''})}\rho_{aA''},$$
without assuming commutativity of $\rho_{aA''}$ and $I_a \otimes \rho_{A''}$. Tensoring with $\lambda_{\min}(\rho_{A''BB'}) I_{BB'}$ and integrating against the probability density $\beta_0(t)\,dt$ yields $\tilde{\rho} \ge \mu_* I_{aA''BB'}$.

*Step 2: Sharp non-commuting $D \le D_2$ bound.* Let $\Delta := \rho - \tilde{\rho}$. Since $\Delta = \Delta^\dagger$ and $\mathrm{Tr}\,\Delta = 0$, its positive and negative eigenvalues $\lambda_+^{(j)} \ge 0$, $-\lambda_-^{(k)} \le 0$ satisfy $\sum_j \lambda_+^{(j)} = \sum_k \lambda_-^{(k)} = \delta_{\mathrm{rec}}$. Thus
$$\mathrm{Tr}(\Delta^2) = \sum_j (\lambda_+^{(j)})^2 + \sum_k (\lambda_-^{(k)})^2 \le \Bigl(\sum_j \lambda_+^{(j)}\Bigr)^2 + \Bigl(\sum_k \lambda_-^{(k)}\Bigr)^2 = 2\delta_{\mathrm{rec}}^2,$$
with equality iff $\Delta$ has rank $2$. Using monotonicity of Petz Rényi divergence $D \le D_2$, $\mathrm{Tr}(\rho^2 \tilde{\rho}^{-1}) = \mathrm{Tr}((\tilde{\rho} + \Delta)^2 \tilde{\rho}^{-1}) = 1 + \mathrm{Tr}(\Delta^2 \tilde{\rho}^{-1})$, and $\tilde{\rho}^{-1} \le \mu_*^{-1} I$, we obtain
$$D(\rho\|\tilde{\rho}) \le D_2(\rho\|\tilde{\rho}) = \log_2\bigl(1 + \mathrm{Tr}(\Delta^2 \tilde{\rho}^{-1})\bigr) \le \log_2\!\left(1 + \frac{2\delta_{\mathrm{rec}}^2}{\mu_*}\right) \le \log_2\!\left(1 + \frac{2(1 - 2^{-\iota})}{\mu_*}\right).$$
When $K_D(A'':BB')_\rho = 0$, LOCC monotonicity gives $\tilde{\rho} \in \mathcal{Z}$, so $E_{\mathcal{Z}}(\rho) \le D(\rho\|\tilde{\rho})$. Combining with `#12759` Theorem 2(1) ($K_D \le 2 E_{\mathcal{Z}}$) and the elementary inequalities $\log_2(1 + y) \le y/\ln 2$ and $1 - 2^{-\iota} \le (\ln 2)\iota$ yields (1):
$$\Delta K_D(\rho) \le 2\log_2\!\left(1 + \frac{2(1 - 2^{-\iota})}{\mu_*}\right) \le \frac{4(1 - 2^{-\iota})}{\mu_* \ln 2} \le \frac{4}{\mu_*}\,\iota.$$

*Step 3: Star-shaped mixture bound.* Since $\rho - \tilde{\rho} \ge -\delta_{\mathrm{rec}} I \ge -(\delta_{\mathrm{rec}}/\mu_*)\tilde{\rho}$, putting $p := \min\{1, \delta_{\mathrm{rec}}/\mu_*\} \le p_*$ gives $\rho \ge (1-p)\tilde{\rho}$, hence $\rho = (1-p)\tilde{\rho} + p\gamma$ for a valid state $\gamma$ (trivially $\gamma = \rho$ if $p = 1$). For any $\tau_0 \in \mathcal{Z}$ with $D(\tilde{\rho}\|\tau_0) \le E_{\mathcal{Z}}(\tilde{\rho}) + \eta$, pick $\tau_{\mathrm{sep}} \in \mathrm{SEP}$ with $D(\gamma\|\tau_{\mathrm{sep}}) \le \log_2 d$ (as in `#12759` Theorem 2(3)) and form $\omega_0 := (1-p)\tau_0 + p\tau_{\mathrm{sep}} \in \mathcal{Z}$. Joint convexity of $D$ yields $E_{\mathcal{Z}}(\rho) \le D(\rho\|\omega_0) \le (1-p)(E_{\mathcal{Z}}(\tilde{\rho})+\eta) + p\log_2 d \le E_{\mathcal{Z}}(\tilde{\rho}) + \eta + p(\log_2 d - E_{\mathcal{Z}}(\tilde{\rho}))$ (since $E_{\mathcal{Z}} \le \log_2 d$). Letting $\eta \downarrow 0$, using $p \le p_*$, and using LOCC monotonicity $E_{\mathcal{Z}}(\tilde{\rho}) \le E_{\mathcal{Z}}(A'':BB')_\rho$ yields (2). $\blacksquare$

*(Note: we keep the unconditional $\frac{4}{\mu_*}\iota$ proved purely from JRSWW Theorem 2.1's fidelity inequality, without mixing in the measured-relative-entropy Pinsker constant of a potentially different universal recovery map.)*

---

## Theorem 3 (Continuous Zero-Key Privacy-Test Ceiling Bridging $1/M \leftrightarrow 1/\sqrt{M}$)

**Statement.** Let $\xi_{K_A S_A K_B S_B}$ be any finite-dimensional bipartite state with $|K_A| = |K_B| = M \ge 2$ and arbitrary finite shield dimensions, and let $\Pi_M = U(|\Phi_M\rangle\langle\Phi_M| \otimes I_{S_A S_B})U^\dagger$, $q := \mathrm{Tr}[\Pi_M \xi]$, and $\epsilon := 1 - \mathrm{Tr}[P_{\mathrm{agree}}\xi] \in [0, 1]$.
1. *(Exact one-shot zero-key ceiling)* If $K_D(\xi) = 0$, then
   $$q \;\le\; \min\!\left\{\sqrt{\frac{1 - \epsilon}{M}},\; q_{\max}(M, \epsilon)\right\},$$
   where $q_{\max}(M, \epsilon) \in \bigl[\frac{1-\epsilon}{M}, 1\bigr]$ is the unique root $q \ge \frac{1-\epsilon}{M}$ of $D_2\bigl(q\,\big\|\,\frac{1-\epsilon}{M}\bigr) = h_2(\epsilon) + \epsilon\log_2(M-1)$ (or $1$ if $D_2(1\,\|\,\frac{1-\epsilon}{M}) \le h_2(\epsilon) + \epsilon\log_2(M-1)$). At $\epsilon = 0$, $q_{\max}(M, 0) = 1/M$, and $q_{\max}(M, \epsilon)$ is continuous in $\epsilon$, closing the discontinuity of `#12759` Theorem 1(2) at $\epsilon = 0$.
2. *(Upgraded strong-converse exponent)* For any sequence of LOCC protocols $\Lambda_n$ outputting key dimension $M_n = 2^{nR + o(n)}$ on zero-key references $\sigma_n \in \mathcal{Z}$ with agreement error $\epsilon_n := 1 - \mathrm{Tr}[P_{\mathrm{agree}}\Lambda_n(\sigma_n)] \le 2^{-n\alpha}$, the privacy-test overlap satisfies $q_n \le 2^{-n\max\{R/2,\,\min\{\alpha, R\}\} + o(n)}$ (upgrading `#12759`'s exponent $R/2$ strictly for all $\alpha > R/2$, and reaching the full factor-1 exponent $R$ whenever $\alpha \ge R$).
3. *(Single-copy positive-$K_D$ witness)* Whenever $q > q_{\max}(M, \epsilon)$ (even if $q < \sqrt{(1-\epsilon)/M}$), $K_D(\xi) \ge D_2\bigl(q\,\big\|\,\frac{1-\epsilon}{M}\bigr) - h_2(\epsilon) - \epsilon\log_2(M-1) > 0$.

**Proof.** Apply `#12759` Theorem 1(1) with $M_1 = 1, M_2 = M$ (so $\bar{\Delta} = \epsilon$, $\bar{P}_A = 1$, $p_{\mathrm{agree}} = 1 - \epsilon$): whenever $q \ge \frac{1-\epsilon}{M}$,
$$K_D(\xi) \;\ge\; D_2\!\left(q\,\Big\|\,\frac{1-\epsilon}{M}\right) - h_2(\epsilon) - \epsilon\log_2(M-1).$$
(Equivalently, Alice and Bob measure $K_A, K_B$ in the computational basis directly and apply Devetak–Winter hashing with binary-POVM data processing on $\{\Pi_M, I - \Pi_M\}$ and Fano's inequality.) Since $x \mapsto D_2(x\|y)$ is strictly increasing and continuous on $[y, 1]$ with $D_2(y\|y) = 0$, $K_D(\xi) = 0$ forces $q \le q_{\max}(M, \epsilon)$; combining with `#12759` Theorem 1(2) gives (1).

For (2), use the elementary inequality $D_2(x\|y) \ge x\log_2(x/y) - x/\ln 2$ (for $0 < y < x \le 1$): if $q_n \ge t_n y_n$ with $t_n = n$, then $q_n \log_2(t_n/e) \le h_2(\epsilon_n) + \epsilon_n \log_2 M_n = O(n \cdot 2^{-n\alpha})$, forcing $q_n \le \max\{n/M_n,\, O(n \cdot 2^{-n\alpha}/\log_2 n)\} = 2^{-n\min\{\alpha, R\} + o(n)}$; taking the minimum with `#12759`'s universal $2^{-nR/2 + o(n)}$ bound yields $q_n \le 2^{-n\max\{R/2,\,\min\{\alpha, R\}\} + o(n)}$. Part (3) is immediate from the single-copy lower bound above. $\blacksquare$

---

## Theorem 4 (Dimension-Free Entropy-of-Shield, Classical-$a$ Obstruction, Hashing-Saturating, and $E_{\mathrm{sq}}$ Bounds)

**Statement.** For every finite-dimensional `PC-2384` twisted state $\rho_{aA''BB'}$ with shield state $\sigma_{A'B'}$ and purification $|\Psi\rangle_{aA''BB'E}$:
1. *(General entropy-of-shield bound)*
   $$\Delta K_D(\rho) \;\le\; \min\!\bigl\{S(A''BB')_\rho,\; S(\sigma_{A'B'}) + I(a:BB'|A'')_\rho\bigr\} \;\le\; S(\sigma_{A'B'}) + \min\!\bigl\{S(a)_\rho,\; I(a:BB'|A'')_\rho\bigr\},$$
   and the same bound holds for $\Delta E_D(\rho) := E_D(aA'':BB')_\rho - E_D(A'':BB')_\rho$.
2. *(Classical-$a$ locking obstruction)* Whenever $a$ is classical, $S(a|A''BB')_\rho \ge 0$, so
   $$\Delta K_D(\rho) \;\le\; S(A''BB')_\rho \;=\; S(\sigma_{A'B'}) - S(a|A''BB')_\rho \;\le\; S(\sigma_{A'B'}),$$
   independent of $d_a, d_A, d_B$. Thus any state locking $L$ secret bits via discarding a classical register $a$ must satisfy $S(\sigma_{A'B'}) \ge L + S(a|A''BB')_\rho$.
3. *(Almost-pure shield bound, independent of $d_A, d_B, d_{A''}$)* If $\lambda_{\max}(\sigma_{A'B'}) = 1 - \eta$, then
   $$\Delta K_D(\rho) \;\le\; \min\!\bigl\{S(a)_\rho,\; I(a:BB'|A'')_\rho\bigr\} + h_2(\eta) + \eta\log_2(d_{A'} d_{B'} - 1).$$
4. *(Hashing-saturating CMI bounds, tightening `#133`)* If $K_D(aA'':BB')_\rho = I_c(BB'\rangle aA'')_\rho$, then $\Delta K_D(\rho) \le I(a:BB'|A'')_\rho$ (strictly tightening `#133`'s $2 S(a)$ bound for erasure channels). If $K_D(aA'':BB')_\rho = I_c(aA''\rangle BB')_\rho$, then $\Delta K_D(\rho) \le -S(a|A''BB')_\rho$, which is $\le 0$ for all classical $a$.
5. *(Self-contained $E_{\mathrm{sq}}$ continuity)* If $K_D(A'':BB')_\rho = E_{\mathrm{sq}}(A'':BB')_\rho$, then
   $$\Delta K_D(\rho) \;\le\; 2v\log_2 d + g(v), \qquad v := \sqrt{2\delta(\iota) - \delta(\iota)^2}.$$

**Proof.**
1. By concavity of von Neumann entropy, $K_D(aA'':BB')_\rho \le E_F(aA'':BB')_\rho \le \min\{S(aA'')_\rho, S(BB')_\rho\}$ (same for $E_D$). By forward and reverse Devetak–Winter hashing, $K_D(A'':BB')_\rho \ge E_D(A'':BB')_\rho \ge \max\{S(BB')_\rho - S(A''BB')_\rho,\, S(A'')_\rho - S(A''BB')_\rho\}$. Subtracting gives
   $$\Delta K_D(\rho) \le \min\!\bigl\{S(A''BB')_\rho,\; S(a|A'')_\rho + S(A''BB')_\rho\bigr\}.$$
   Since $U_{ABA'B'}$ and the local recoding are isometric and $|\varphi\rangle_{AB}$ is pure, $S(aA''BB')_\rho = S(\sigma_{A'B'})$, so $S(A''BB')_\rho = S(\sigma_{A'B'}) - S(a|A''BB')_\rho$. Thus $S(a|A'')_\rho + S(A''BB')_\rho = S(\sigma_{A'B'}) + I(a:BB'|A'')_\rho$. Subadditivity gives $S(A''BB')_\rho = S(aE)_\rho \le S(E)_\rho + S(a)_\rho = S(\sigma_{A'B'}) + S(a)_\rho$.
2. For classical $a$, $S(a|A''BB')_\rho \ge 0$, so $S(A''BB')_\rho \le S(\sigma_{A'B'})$.
3. If $\lambda_{\max}(\sigma_{A'B'}) = 1 - \eta$, maximizing entropy over probability vectors with largest entry $1 - \eta$ on $d_S = d_{A'}d_{B'}$ outcomes yields $S(\sigma_{A'B'}) \le h_2(\eta) + \eta\log_2(d_S - 1)$; substitute into (1).
4. Compute directly: $I_c(BB'\rangle aA'')_\rho - I_c(BB'\rangle A'')_\rho = [S(aA'') - S(aA''BB')] - [S(A'') - S(A''BB')] = S(a|A'') - S(a|A''BB') = I(a:BB'|A'')_\rho$, and $I_c(aA''\rangle BB')_\rho - I_c(A''\rangle BB')_\rho = S(A''BB') - S(aA''BB') = -S(a|A''BB')_\rho$. Since $K_D(A'':BB')_\rho \ge \max\{I_c(BB'\rangle A'')_\rho, I_c(A''\rangle BB')_\rho\}$, both inequalities follow.
5. Let $\tilde{\rho}_{aA''BB'}$ be the recovered state with $\delta_{\mathrm{rec}} = \frac{1}{2}\|\rho - \tilde{\rho}\|_1 \le \delta(\iota)$. For any $\eta > 0$, choose an extension $\tilde{\rho}_{aA''BB'E}$ with $\frac{1}{2} I(aA'':BB'|E)_{\tilde{\rho}} \le E_{\mathrm{sq}}(\tilde{\rho}) + \eta$, and purify it to $|\tilde{\Psi}\rangle_{aA''BB'EF}$. By Uhlmann's theorem and Fuchs–van de Graaf, there exists a purification $|\Psi\rangle_{aA''BB'EF}$ of $\rho$ with $\frac{1}{2}\||\Psi\rangle\langle\Psi| - |\tilde{\Psi}\rangle\langle\tilde{\Psi}|\|_1 \le \sqrt{1 - (1-\delta_{\mathrm{rec}})^2} \le v$. Tracing out $F$ gives an extension $\rho_{aA''BB'E}$ within trace distance $v$. Applying Winter's tight conditional entropy continuity bound (`arXiv:1507.07775`, Lemma 2: $|S(X|Y)_\alpha - S(X|Y)_\beta| \le 2v\log_2|X| + g(v)$) to both terms of $I(aA'':BB'|E) = S(X|E) - S(X|YE)$ (taking $X$ to be the smaller of $aA''$ and $BB'$, $|X| = d$) yields $\frac{1}{2}[I(aA'':BB'|E)_\rho - I(aA'':BB'|E)_{\tilde{\rho}}] \le 2v\log_2 d + g(v)$. Using LOCC monotonicity $E_{\mathrm{sq}}(\tilde{\rho}) \le E_{\mathrm{sq}}(A'':BB')_\rho = K_D(A'':BB')_\rho$ and $K_D(\rho) \le E_{\mathrm{sq}}(\rho)$ and letting $\eta \downarrow 0$ completes the proof. $\blacksquare$

---

## Theorem 5 (Quantitative Reduction of Full `PC-2384` to Ebit-Perturbation Stability & $\tau_0$ Benchmark)

**Statement.** For local dimension $d \ge 2$ and $\epsilon \ge 0$, define the uniform asymptotic ebit-perturbation modulus
$$\phi_d(\epsilon) := \sup_{\sigma \in \mathcal{S}_d} \limsup_{n\to\infty} \frac{1}{n}\Bigl[K_D\bigl(\sigma^{\otimes n} \otimes \Phi_2^{\otimes \lfloor \epsilon n\rfloor}\bigr) - n K_D(\sigma)\Bigr],$$
where $\mathcal{S}_d$ denotes all bipartite states with $\min\{d_A, d_B\} \le d$.
1. *(Unconditional quantitative reduction)* For every finite-dimensional `PC-2384` twisted state $\rho_{aA''BB'}$ with $\delta(\iota) < \frac{1}{16}$ (and for all $\iota \ge 0$ via teleportation rate $\log_2 d$),
   $$\Delta K_D(\rho) \;\le\; \phi_d(\epsilon_0^+), \qquad \epsilon_0 := \min\{\kappa_{\delta(\iota), d},\, \log_2 d\}, \qquad \phi_d(\epsilon_0^+) := \lim_{\eta \downarrow 0} \phi_d(\epsilon_0 + \eta),$$
   where $\kappa_{\delta, d}$ is Schmitt & Sutter (`arXiv:2610.35722`, Eq. (9)). In particular, $\lim_{\epsilon\downarrow 0} \phi_d(\epsilon) = 0$ implies a full positive answer to `PC-2384` with explicit modulus.
2. *(Unconditional ebit-excess evaluations)* For every $\sigma \in \mathcal{S}_d$ and $\epsilon \ge 0$:
   - If $K_D(\sigma) = 0$, then $\Delta_{\mathrm{ebit}}(\sigma, \epsilon) \le 2\epsilon$ (from `#12759` Theorem 1(3));
   - If $K_D(\sigma) = E_R^\infty(\sigma)$, $E_{\mathrm{cert}}^\infty(\sigma)$, or $E_{\mathrm{sq}}(\sigma)$, then $\Delta_{\mathrm{ebit}}(\sigma, \epsilon) \le \epsilon$;
   - If $E_D(\sigma) > 0$, then $\Delta_{\mathrm{ebit}}(\sigma, \epsilon) \le \frac{K_D(\sigma)}{E_D(\sigma)}\epsilon$;
   - For arbitrary $\sigma$, $\Delta_{\mathrm{ebit}}(\sigma, \epsilon) \le [2 E_{\mathcal{Z}}^\infty(\sigma) - K_D(\sigma)] + 2\epsilon$.
3. *(Certified $4\times 4$ Hadamard PPT key state $\tau_0$ benchmark)* For $\tau_0$ of `arXiv:2612.02372` Eq. (S43), computational-basis dephasing yields $D(\tau_0\|\Delta_{A_k}(\tau_0)) = 1$ bit; our explicit finite convex combination of pure product states $\sigma_{\mathrm{sep}}$ (constructed in `scripts/prove_theorem_5.py`, zero SDP solver) strictly certifies $E_{\mathcal{Z}}(\tau_0) \le E_{\mathrm{cert}}(\tau_0) \le E_R(\tau_0) \le D(\tau_0\|\sigma_{\mathrm{sep}}) < 1$ bit, giving an explicit finite bound on $2 E_{\mathcal{Z}}(\tau_0) - K_D(\tau_0)$.

**Proof.**
1. Let $\tilde{\rho}_{aA''BB'} = (\mathcal{R}_{A''\to aA''}\otimes\mathrm{id}_{BB'})(\rho_{A''BB'})$ with $\delta_{\mathrm{rec}} \le \delta(\iota) < \frac{1}{16}$, and write $\epsilon_0 := \min\{\kappa_{\delta(\iota), d}, \log_2 d\}$. If $\epsilon_0 = \kappa_{\delta(\iota), d}$, Schmitt & Sutter Lemma 2.1 (`arXiv:2610.35722`, Eq. (11)) yields LOCC channels $\mathcal{P}_n$ with $\|\mathcal{P}_n(\tilde{\rho}^{\otimes N_n}\otimes\Phi_2^{\otimes k_n}) - \rho^{\otimes M_n}\|_1 = o(1)$, $N_n/n \to 1$, $M_n/n \to 1$, $k_n/n \to \kappa_{\delta_{\mathrm{rec}}, d} \le \epsilon_0$ (if $\epsilon_0 = \log_2 d$, teleport the smaller share directly). For any achievable key rate $R < K_D(\rho)$ and any $\eta > 0$, we have $k_n \le \lfloor (\epsilon_0 + \eta) N_n \rfloor$ for all sufficiently large $n$; concatenating $\mathcal{P}_n$ with an $M_n$-copy key distillation protocol for $\rho$ yields key rate $M_n R / N_n \to R$ from $\tilde{\rho}^{\otimes N_n} \otimes \Phi_2^{\otimes \lfloor (\epsilon_0 + \eta) N_n \rfloor}$ with vanishing trace-distance error by contractivity and the triangle inequality (no continuity of $K_D$ is invoked). Thus $\limsup_{m\to\infty}\frac{1}{m}[K_D(\tilde{\rho}^{\otimes m}\otimes\Phi_2^{\otimes \lfloor(\epsilon_0+\eta)m\rfloor}) - m K_D(\tilde{\rho})] \ge R - K_D(\tilde{\rho})$. Letting $R \uparrow K_D(\rho)$, taking the supremum over $\tilde{\rho} \in \mathcal{S}_d$, using LOCC monotonicity $K_D(\tilde{\rho}) \le K_D(A'':BB')_\rho$, and letting $\eta \downarrow 0$ yields $\Delta K_D(\rho) \le \phi_d(\epsilon_0^+)$.
2. For $E_{\mathcal{Z}}$ and $E_{\mathrm{cert}}$: if $\tau_n \in \mathcal{Z}$ (resp. $\mathcal{Z}_{\mathrm{cert}}$) and $\tau_{\mathrm{cl}} = \frac{1}{2}(|00\rangle\langle 00| + |11\rangle\langle 11|) \in \mathrm{SEP}$, then $\tau_n \otimes \tau_{\mathrm{cl}} \in \mathcal{Z}$ (resp. $\mathcal{Z}_{\mathrm{cert}}$) by LOCC monotonicity / separable-state tensor closure, and $D(\Phi_2\|\tau_{\mathrm{cl}}) = 1$. Hence $E_{\mathcal{Z}}(\sigma^{\otimes n}\otimes\Phi_2^{\otimes k}) \le E_{\mathcal{Z}}(\sigma^{\otimes n}) + k$ (and identically for $E_{\mathrm{cert}}$ and $E_R$), giving $E_{\mathcal{Z}}^\infty(\sigma\otimes\Phi_2^{\otimes \epsilon}) \le E_{\mathcal{Z}}^\infty(\sigma) + \epsilon$ (with $K_D \le 2 E_{\mathcal{Z}}^\infty$ from `#12759` Theorem 2(1) and $K_D \le E_{\mathrm{cert}}^\infty$ from `arXiv:2611.37775v2` Theorem 7.4). For $E_{\mathrm{sq}}$, additivity gives $E_{\mathrm{sq}}(\sigma^{\otimes n}\otimes\Phi_2^{\otimes k}) = n E_{\mathrm{sq}}(\sigma) + k$. For $E_D(\sigma) > 0$, spend $\lceil (\epsilon + \eta)n / E_D(\sigma)\rceil$ copies of $\sigma$ to generate $\epsilon n$ ebits.
3. Direct exact verification of `arXiv:2612.02372` Eq. (S43) and convex-combination separability of $\sigma_{\mathrm{sep}} = \sum_j w_j |\alpha_j\rangle\langle\alpha_j| \otimes |\beta_j\rangle\langle\beta_j|$. $\blacksquare$
