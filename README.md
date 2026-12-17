# Full Resampling Crossover for Critical Survival in the Heavy-Tailed Derrida–Retaux Model

**PC-90217 · Statistical physics & disordered systems**

Consider the binary hierarchical Derrida–Retaux recursion $X_{j+1} = (X_{j,1} + X_{j,2} - 1)^+$ initialized at the $2^n$ leaves with independent copies of a critical heavy-tailed nonnegative integer law $X_0$ satisfying

$$\mathbb{E}\big[(X_0 - 1)2^{X_0}\big] = 0, \qquad 2^k \Pr(X_0 = k) \sim c\, k^{-(2 + b)} \quad (k \to \infty), \qquad c > 0,\quad 0 < b \le 2.$$

Let $q_n = \Pr(X_n > 0)$ and $P_n = \prod_{j=0}^{n-1} \mathbb{E}[2^{X_j}]$, and for fixed $s \ge 0$ let $X'_n$ be the root energy after independently retaining each leaf with probability $z = \exp(-s / P_n)$ and redrawing otherwise.

We prove unconditionally that **for every such initial law (including the logarithmic borderline $b = 2$)** there exists a continuous function $C : [0, \infty) \to [0, 1]$ with $C(0) = 1$, $0 < C(s) < 1$ for $0 < s < \infty$, and $\lim_{s \to \infty} C(s) = 0$ such that

$$\lim_{n \to \infty} C_n(s) = \lim_{n \to \infty} \frac{\Pr(X_n > 0,\; X'_n > 0) - q_n^2}{q_n(1 - q_n)} = C(s) \qquad \text{for every fixed } s \ge 0,$$

realized as the Laplace transform $C(s) = \mathbb{E}[e^{-s W}]$ of a unique probability law on $(0, \infty)$.

## Proof Architecture

[PROOF.md](PROOF.md) establishes the theorem in nine sections:

1. **Conjugate-circle tilt and single-copy string uniqueness (§§2–4):** Because any retained leaf makes $\mathbb{E}[u^{X_j} v^{X'_j}]$ diverge whenever $uv > 2$, we work on the conjugate boundary circle $(u, v) = (\sqrt{2} e^{-i\theta}, \sqrt{2} e^{i\theta})$, where $B_j(k, l) = 2^{(k+l)/2}\Pr(X_j = k, X'_j = l) \le 2^{-|k-l|/2} w_j(\max(k, l))$. Single-copy product bounds $P_j \asymp (j+1)^b / L(j+1)$ and Krein–Kotani string inverse spectral uniqueness (`arXiv:1304.6786v1`, Theorem 1) identify the marginal scaling limit $u(t, x)$ and $n^2 q_n \to b(b+2)/2$ across all $0 < b \le 2$.
2. **Difference-frequency coalescence equations and threshold entrance data (§§5–7):** Fourier transformation over $d = l - k \in \mathbb{Z}$ produces continuous real nonnegative profiles $0 \le F_s(t, x; \theta) \le u(t, x)$ solving the coalescence integral equation (17) at every frequency $\theta \in [-\pi, \pi]$. Marked open-leaf second-moment bounds control the quadratic noise remainder while exact transport of nested threshold covariances $L_j(k, k+d)$ identifies the small-time first-moment deficit $M_1(u - F_s)(t) = s\,\kappa(\theta)t^b + O(s^2 t^{2b})$ with $\kappa(\theta) > 0$ strictly positive (25).
3. **Dyadic overlap uniqueness, large-noise vanishing, and tightness (§§8–9):** A dyadic-time positivity overlap bound on $[R, R+1]$ forces uniqueness of $F_s$ from its leading first-moment entrance coefficient, yielding exact dilation $F_s(t, x; \theta) = t^{-2} F_{s t^b}(1, x/t; \theta)$ and Poisson-kernel recovery of $C(s)$ (32). Passing $s \to \infty$ in the limiting profiles gives $0 = \frac{d}{dt} M_1 f_\infty = (m - 1) a_0 / t$ with $m < 1$, forcing $F_\infty(1, 0; \theta) = 0$ and $\lim_{s \to \infty} C(s) = 0$; open-leaf first-moment tightness of $K_n / P_n$ then yields continuity at $s = 0$ and $0 < C(s) < 1$ on $(0, \infty)$.

## Offline Verification

Exact symbolic identities, conditional-covariance transport checks, 64 outward-rounded dyadic interval enclosures at depths $n \in \{35, 40, 45, 50\}$ (width $< 10^{-18}$), formal verification of [PC90217.lean](PC90217.lean) in Lean 4.35.0 (Mathlib `v4.35.0`, standard axioms only), and 3,512 two-family threshold checks:

```sh
python3 -B verify_pc90217.py --grid
sh check_lean.sh
python3 -B two_family_threshold_crosscheck.py
shasum -a 256 -c SHA256SUMS.txt
```

If Mathlib `.olean` artifacts are not pre-populated in `MATHLIB_CACHE`, run `lake exe cache get && lake build` before `sh check_lean.sh`.
