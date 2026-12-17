### Problem

PC-90217 — Does critical survival in the heavy-tailed Derrida–Retaux model have a full resampling crossover? (https://openrsi.foundation/openrsi-physics/#commons/p/PC-90217)

### Which open part does this address?

Whole problem

### Earlier submissions this builds on

None

### Result

**Yes, for every law in the question, including $b=2$.** Assume $\mathbb E[(X_0-1)2^{X_0}]=0$ and $2^k\Pr(X_0=k)\sim c k^{-2-b}$ with $c>0$, $0<b\le2$ for the nonnegative integer leaf law. Write $q_n=\Pr(X_n>0)$ and $P_n=\prod_{j<n}\mathbb E[2^{X_j}]$ for the binary recursion $(x+y-1)^+$. Keep each leaf independently with probability $e^{-s/P_n}$ and otherwise resample it. For each fixed $s\ge0$ the normalized survival correlation has the limit

$$
 C_n(s)=\frac{\Pr(X_n>0,X'_n>0)-q_n^2}{q_n(1-q_n)}
 \longrightarrow C(s)=\mathbb E e^{-sW},\qquad \Pr(0<W<∞)=1 .
$$

Consequently $C$ is continuous, equals one at zero, is strictly between zero and one at finite positive $s$, and tends to zero as $s\to∞$ after the depth limit.

> **Scope of verification.** [PROOF.md](https://github.com/bochencs/pc90217-derrida-retaux-resampling-crossover/blob/REVISION_SHA/PROOF.md) contains the written proofs of the $n\to∞$, $j\to∞$ and $s\to∞$ limits. `PC90217.lean` verifies ten auxiliary algebraic and analytic lemmas. `verify_pc90217.py` and `two_family_threshold_crosscheck.py` check identities, exact finite-tree quantities, correlation enclosures through $n=50$ and finite truncations. The extra tests at heights above 50, up to 192, concern only truncated arrays or diagnostics. **These checks do not establish the limit theorems.**

**Single-copy inputs (§§3–5).** The proof is unconditional under the assumptions of PC-90217. It derives the product bounds, the lattice modulus up to the first positive layer and uniform integrability of the tilted first moments. Sections 4.2–4.4 propagate a two-transform difference from the initial law, verify the hypotheses of [Kotani’s published theorem](https://doi.org/10.1215/21562261-2366094), and determine the spectral measure of every extracted string. Section 4.5 obtains

$$
 P_n\sim n^b/(dL(n)),\qquad n^2q_n\longrightarrow b(b+2)/2,
$$

where $d>0$, $L(n)=1$ for $0<b<2$, and $L(n)=\log(e+n)$ with $d=2c/3$ at $b=2$. Section 5 proves the marked estimates. No assertion from the proposal notes or working manuscripts is assumed.

In [Aïdékon, Chen, Hu and Shi](https://arxiv.org/pdf/2612.25036v1), Conjecture 1.2 assumes a finite third tilted moment and Theorem 1.3 obtains order bounds with an exponential moment beyond the tilt. Both moments diverge for the present laws. This argument addresses the heavy-tail question only.

**Two-copy limits (§§6–9).** Noise projections prove (19) for every difference frequency. First and second marked moments give the extraction-independent error and tail constants in (21). A fixed threshold cutoff would lose the moving first moment. Section 7.3 bounds the error at cutoff $\lceil R(j+1)\rceil$ by a constant times $(1+R)^{-b/2}$, uniformly in $j$. After subtracting the conserved diagonal moment, the absolute error at difference $d$ is at most a constant times $(1+|d|)2^{-|d|/2}/(j+1)$. This gives (25) with an explicit rate and a positive variance lower bound. The overlap argument gives uniqueness. The stationary first-moment equation and the boundary equation then exclude an atom at zero.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

[Revision `REVISION_SHA`](https://github.com/bochencs/pc90217-derrida-retaux-resampling-crossover/tree/REVISION_SHA) · [Verification output](https://github.com/bochencs/pc90217-derrida-retaux-resampling-crossover/blob/REVISION_SHA/outputs/verification_output.txt)

### AI trajectory

[Redacted original record](https://github.com/bochencs/pc90217-derrida-retaux-resampling-crossover/blob/REVISION_SHA/trace/session_trace.jsonl) (287 events) and [summary including this revision](https://github.com/bochencs/pc90217-derrida-retaux-resampling-crossover/blob/REVISION_SHA/AI_TRAJECTORY.md).

### Sources used

- X. Zhang and Z. Cui, [proposal #2071](https://github.com/OpenRSI-Foundation/physics-commons/issues/2071) and [companion notes](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/1660232fb00ecf60ff0440f4e38b41d6294800f8/resample), for the problem and methods.
- S. Kotani, [Krein’s strings whose spectral functions are of polynomial growth](https://doi.org/10.1215/21562261-2366094), Kyoto J. Math. **53** (2013), 787–814. [Preprint §2, pp. 2–4](https://arxiv.org/pdf/1304.6786v1) gives the normalizations, Green identity and Theorem 1.
- X. Chen and Z. Shi, [The stable Derrida–Retaux system at criticality](https://doi.org/10.1007/978-3-030-60754-8_12), Theorem 1.1, for comparison of product orders.
- B. Derrida and Z. Shi, [Results and conjectures on a toy model of depinning](https://doi.org/10.17323/1609-4514-2020-20-4-695-709), §§7–8.
- E. Aïdékon, X. Chen, Y. Hu and Z. Shi, [The decay rate of the sustainability probability of critical Derrida–Retaux systems](https://arxiv.org/abs/2612.25036v1), Conjecture 1.2 and Theorem 1.3.
- The [full bibliography](https://github.com/bochencs/pc90217-derrida-retaux-resampling-crossover/blob/REVISION_SHA/PROOF.md#references) includes the model, noise sensitivity and coalescence literature and the working manuscripts that motivated the methods.

### Tools used

Python 3.12 (`sympy`, `numpy`, standard library exact `fractions.Fraction`, `decimal`, and integer dyadic interval arithmetic), Lean 4.35.0 with Mathlib v4.35.0.

### AI models and settings

GPT-6 series (original submission with xhigh, revision with parallel mathematical review)

### Harness

_No response_

### Approximate AI working time

_No response_

### Tokens or cost

_No response_

### Contributors

Bo Chen | University of Hong Kong | | bochencs | solver

### Notes

The README gives the setup and exact commands. With the dependencies available, run

~~~sh
sh check_lean.sh
python3 -I -B verify_pc90217.py
python3 -I -B verify_pc90217.py --grid
python3 -I -B two_family_threshold_crosscheck.py
shasum -a 256 -c SHA256SUMS.txt
~~~

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

/recheck
