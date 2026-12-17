# PC-90217 · Resampling critical Derrida–Retaux trees

[Written proof](PROOF.md) · [Problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/2071) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2294) · [Verification transcript](outputs/verification_output.txt)

> **What is verified.** The limits $n\to∞$, $j\to∞$ and $s\to∞$ rest on the written argument in [PROOF.md](PROOF.md), §§2–9. `PC90217.lean` checks ten auxiliary algebraic and analytic lemmas. `verify_pc90217.py` and `two_family_threshold_crosscheck.py` check identities, exact finite-tree quantities, correlation enclosures through $n=50$ and finite truncations. The threshold windows through height 192 concern only part of the arrays. **None of the three programs verifies the limiting results.**

## Result

Place independent copies of a nonnegative integer $X_0$ at the leaves of a complete binary tree of depth $n$. Merge by $(x+y-1)^+$. Assume

$$
 \mathbb E[(X_0-1)2^{X_0}]=0,\qquad
 2^k\Pr(X_0=k)\sim c k^{-2-b},\qquad c>0,\quad 0<b\le2 .
$$

Write $q_n=\Pr(X_n>0)$ and $P_n=\prod_{j<n}\mathbb E[2^{X_j}]$. Independently retain each leaf with probability $e^{-s/P_n}$ and redraw the rest. Let $X'_n$ denote the resulting root energy.

The proof gives an affirmative answer under these assumptions alone. There is a probability law with $0<W<∞$ almost surely such that, for each fixed $s\ge0$,

$$
 \frac{\Pr(X_n>0,X'_n>0)-q_n^2}{q_n(1-q_n)}
 \longrightarrow C(s)=\mathbb E e^{-sW}.
$$

Thus $C$ is continuous, $C(0)=1$, and $0<C(s)<1$ for finite $s>0$. The limit as $s\to∞$ is zero **after** taking the depth limit.

## Guide for reviewers

| Question | Where the proof resolves it |
|---|---|
| Which single-copy asymptotics are assumed? | None. §§3–5 prove the product bounds, compactness at the first positive lattice layer, transform entrance data, spectral identification, local limit, survival equivalent and marked estimates. §4.3 specifies the [published string theorem](https://doi.org/10.1215/21562261-2366094). Proposal notes and working manuscripts are credited for ideas. |
| What happens at $b=2$? | §4.2 isolates the logarithmic divergence. §4.5 gives $u(t,x)=4t^{-2}e^{-2x/t}$ and $P_n\sim 3n^2/(2c\log(e+n))$. In the full range, $n^2 q_n\to b(b+2)/2$. |
| Are the bounds uniform in the extraction? | §6.1 derives (19) from the noise projections. §§5 and 7.1 give the constants in (21) with only first and second marked moments. |
| Can the threshold sum be passed to the limit? | §§7.2–7.4 show why a fixed cutoff fails. They control a growing cutoff, sum the diagonal errors geometrically, prove an $O((j+1)^{-1})$ error in (25) uniform in frequency, and give a strictly positive lower bound for $\kappa$. |
| How are different limits and a zero atom excluded? | §8 proves uniqueness by overlap on a doubled time interval. §9 proves high-noise decay at the boundary as well as almost everywhere and concludes by tightness. |

## Reproduce the checks

Use Python 3.12 with SymPy and NumPy installed in the selected environment. The recorded versions are 1.14.0 and 2.5.5 respectively. Use Lean and Mathlib 4.35.0. For an existing cache set `MATHLIB_CACHE` to the `.lake` directory containing `packages/mathlib` and its compiled dependencies. Otherwise run `lake exe cache get` from the repository with the pinned toolchain. The checks below run offline once dependencies are available.

~~~sh
sh check_lean.sh
python3 -I -B verify_pc90217.py
python3 -I -B verify_pc90217.py --grid
python3 -I -B two_family_threshold_crosscheck.py
shasum -a 256 -c SHA256SUMS.txt
~~~

The Lean script treats warnings as errors and checks the axiom list for each theorem. The first Python script checks four depth-50 enclosures by default, or 64 enclosures with the grid option. Its additional tests cover 4,632 finite threshold windows and 76,242 floating coefficient samples. The second script tests 3,512 exact threshold entries, 24 exact survival polynomials and independent enclosures. Underscores group digits in its output. [Section 10](PROOF.md#10-reproducible-finite-checks) distinguishes exact computations, outward intervals and floating diagnostics.
