# The full resampling crossover for binary critical Derrida–Retaux trees

> **Scope of verification.** The written proof in §§2–9 establishes the limits $j\to∞$ in the threshold calculation, $n\to∞$ at fixed noise, and finally $s\to∞$. `PC90217.lean` verifies auxiliary algebraic and analytic lemmas under their stated hypotheses. `verify_pc90217.py` and `two_family_threshold_crosscheck.py` check identities, exact finite-tree quantities and rigorous correlation enclosures through $n=50$, plus finite truncations and numerical diagnostics. The larger threshold windows reach height 192. **None of these programs verifies the limit theorems.**

## 1. Statement and strategy

Let the leaves of a binary tree have independent copies of a nonnegative integer variable $X_0$. Form every parent by $(x+y-1)^+$ and write $X_j$ for the result at height $j$. Suppose

$$
 \mathbb E[(X_0-1)2^{X_0}]=0,\qquad
 2^k\Pr(X_0=k)\sim c k^{-2-b},\qquad c>0,\quad 0<b\le2.
$$

Write $q_j=\Pr(X_j>0)$, $g_j=\mathbb E2^{X_j}$ and $P_j=\prod_{i<j}g_i$.
At depth $n$, independently keep each leaf with probability $\exp(-s/P_n)$, otherwise replace it by a fresh independent copy. Call the second root $X'_n$.

**Theorem.** For every such law

$$
 C_n(s)=\frac{\Pr(X_n>0,X'_n>0)-q_n^2}{q_n(1-q_n)}
 \ \longrightarrow\ C(s)\qquad(0\le s<∞).
$$

The limit is the Laplace transform of a probability on $(0,∞)$. In particular it is continuous, equals one at zero, belongs to $(0,1)$ at positive finite arguments and tends to zero at infinity.

Here is the main idea. Tilt by $2^{(k+l)/2}$, retain the integer difference $l-k$, and scale the common height by $n$. Fourier transformation of the difference gives a family of scalar nonnegative profiles bounded by the single-copy profile $u$. The first spatial moment of the deficit of each profile from $u$ has an explicit leading coefficient at small times. It comes from a single redraw applied to the observable $\sqrt k\,2^{k/2}e^{i\theta k}$. A cancellation estimate over successive factors of two in time makes this one coefficient sufficient for uniqueness. The large-noise limit then follows from the first-moment equation and scaling.

**Inputs and attribution.** The only specialized external inputs are the Green identity and inverse uniqueness for entrance strings [K], stated in the form needed in §4.3. We use standard general analysis (including compactness, integration and polynomial approximation). All model-specific bounds and limit statements are proved here. The two-transform method, block estimates and marked estimates follow ideas in the proposal materials [P], which in turn credit [W], [D] and [H]. Those unrefereed sources are credited for ideas only. No result from them is assumed.

**Why the single-copy constants need a proof.** In [ACHS] the sharp equivalent is Conjecture 1.2 under a finite third tilted moment. Theorem 1.3 obtains two-sided bounds under a moment beyond the critical tilt. The proof integrates bounds for pivotal counts as the initial positive mass varies. Such comparisons do not determine the limiting amplitude. In particular their Proposition 3.3 uses a tilt strictly above the critical one and §6.2 cuts off a third tilted moment. For the present tail every tilt above two diverges, and the third tilted moment has summands asymptotic to $c k^{1-b}$, divergent also at $b=2$. Our theorem makes no assertion about their light-tail conjecture. In the notation $\alpha=2+b$ of [DS, §8], the survival value is a prediction there. The product order of [CS, Theorem 1.1] requires $2<\alpha<4$. In particular one cannot extend the comparison in [DS, (42)] to $\alpha=4$ on that basis.

Our proof obtains a lattice modulus **before** identifying the limit. The two-transform difference in §4.2 retains the tail information even when one transform by itself contains a larger analytic term. The spectral inversion is performed on each extracted limit, so no convergence theorem for a sequence of strings or unproved Tauberian converse is required. Sections 5–9 use these conclusions to identify the two-copy entrance coefficient, prove uniqueness and exclude a residual atom at zero.

## 2. Exact recursion and the domain of the tilt

Use a fixed keep probability $z$ throughout a given tree. With $G_j(v)=\mathbb E v^{X_j}$, put $\Phi_j(u,v)=\mathbb E[u^{X_j}v^{X'_j}]$, using $0^0=1$. Then

$$
 \Phi_0(u,v)=zG_0(uv)+(1-z)G_0(u)G_0(v).
$$

For integers $m\ge0$, $u\,u^{(m-1)^+}=u^m+(u-1)0^m$. Multiply the identities for the two sums of child energies and use independence between child pairs. This gives

$$
 uv\Phi_{j+1}(u,v)=\Phi_j(u,v)^2+(u-1)\Phi_j(0,v)^2+
 (v-1)\Phi_j(u,0)^2+(u-1)(v-1)\Phi_j(0,0)^2.                 \tag{1}
$$

This is a power series identity, valid also at points of absolute convergence of the displayed expectations. For example, writing $B_j(u)=[v^1]\Phi_j(u,v)$, extraction of the linear term in $v$ gives

$$
 u\Phi_{j+1}(u,0)=2\Phi_j(u,0)B_j(u)+2(u-1)\Phi_j(0,0)B_j(0)
       +\Phi_j(u,0)^2+(u-1)\Phi_j(0,0)^2.
$$

Also $\Phi_j(0,0)=1-2q_j+\Pr(X_j>0,X'_j>0)$.

The **joint generating function diverges at $(2,2)$** for $z>0$. A particular kept leaf of value $k$ forces each root to have energy at least $k-j$. Thus for real $u,v>1$ with $uv>2$ the expectation diverges by the given tail. At $(2,2)$ the formal four-square formula has infinite sides. The useful boundary is

$$
 u=\sqrt2\,e^{-i\theta},\qquad v=\sqrt2\,e^{i\theta}.
$$

Cauchy–Schwarz bounds the absolute moment there by $g_j$. We will use the positive-interior coefficients of (1), with an optional additional Laplace weight on the scaled height.

## 3. Single-copy estimates and a compactness lemma

**Marginal result proved in §§3–4.** Under precisely the assumptions of §1 there are a positive number $d$ and a continuous profile $u$ on $(0,∞)\times[0,∞)$ such that, locally uniformly for $t>0,x\ge0$,

$$
 N^2 2^k\Pr(X_{\lfloor Nt\rfloor}=k)\longrightarrow u(t,x),
 \qquad k=1+\lfloor Nx\rfloor .
$$

The profile scales as $u(t,x)=t^{-2}u(1,x/t)$. Equations (12) and (13) give the product and survival equivalents. Section 3 obtains compactness and §4 determines every limit. In particular, the compactness proof needs no a priori assumption of an asymptotic survival probability.

Put $w_j(k)=2^k\Pr(X_j=k)$, $\zeta_j=w_j(0)=1-q_j$, $a=b/2$ and

$$
 L(x)=\begin{cases}1&0<b<2,\\ \log(e+x)&b=2.\end{cases}
$$

All constants in §§3–5 may depend on the initial law (including $b$). In estimates on compact sets they may also depend on the set, and a subscript such as $p$ allows dependence on a fixed transform parameter. They are independent of the extraction. Write $\asymp$ for comparability by two positive constants.

### 3.1. Product bounds

We first prove

$$
 P_j\asymp (j+1)^b/L(j+1),\qquad g_j-1\asymp (j+1)^{-1}. \tag{2}
$$

The first comparison for $0<b<2$ also follows from [CS, Theorem 1.1] with tail exponent $2+b$. We give one proof covering the logarithmic endpoint as well.

**Criticality.** By the tail assumption $\sum_k(1+k)w_0(k)<∞$. The bound on a parent by the sum of its independent inputs propagates this finiteness. The recursion
$uG_{j+1}(u)=G_j(u)^2+(u-1)\zeta_j^2$
gives, for $H_j(v)=(1+v)G_j(2/(1+v))$, $v\ge0$,

$$
 2H_{j+1}(v)=H_j(v)^2+(1-v^2)\zeta_j^2.
$$

The right derivative $H_j'(0+)=\sum_k(1-k)w_j(k)$ follows by domination by $(1+k)w_j(k)$, and $H_{j+1}'(0+)=g_jH_j'(0+)$. Thus at every height

$$
 \sum_k k w_j(k)=g_j,\qquad \sum_{k\ge2}(k-1)w_j(k)=\zeta_j .
$$

Unbounded support persists since one input can force arbitrarily high output. Hence $\zeta_j>0$, $q_j>0$ and $g_j>1$. Also $g_j\le2$, since $w_j(1)\le2(1-\zeta_j)$ and $\sum_{k\ge2}w_j(k)\le\zeta_j$.

**A difference of two transforms.** For $v>0$ subtract the affine Taylor polynomial of each summand of $H_j$ at zero. The linear terms sum to zero, giving

$$
 \begin{aligned}
 D_j(v)&=\frac{H_j(v)-g_j}{v^2}=\sum_{k\ge2}w_j(k)B_k(v),\\
 B_k(v)&=\frac{(1+v)^{1-k}-1+(k-1)v}{v^2}
 =k(k-1)\int_0^1 (1-r)(1+vr)^{-k-1}\,dr .
 \end{aligned}
$$

Thus $D_j$ is decreasing. Also $vB_k(v)$ is the secant slope from zero of a convex numerator, increasing to $k-1$, so $vD_j(v)$ increases to $\zeta_j$. Subtract the value at zero in the recursion for $H_j$ and divide by $2v^2$ to get

$$
 D_{j+1}=g_jD_j+\tfrac12(v^2D_j^2-\zeta_j^2). \tag{3}
$$

For $k\ge2$ and $0<v\le1$ one has

$$
 0\le B_k(v)\le \min(k^2,k/v),\qquad
 B_k(v)-B_k(2v)\asymp\min(vk^3,k/v).
$$

The first bound follows from the integral and the numerator respectively. The difference of the powers in the two integrals lies between
$(k+1)vr(1+2vr)^{-k-2}$ and $(k+1)vr$.
For $kv\le1$ integrate the upper bound and restrict the lower bound to $1/4\le r\le1/2$, where $(1+2vr)^{-k-2}\ge e^{-2}$. For $kv\ge1$ the upper bound $k/v$ suffices. On $1/(4kv)\le r\le1/(2kv)$ the lower bound on the power difference is at least $e^{-2}/4$, and $1-r\ge1/2$, yielding the required order $k/v$.

Let $E_j(v)=D_j(v)-D_j(2v)$. Since
$B_k(v)^2/k\le \min(k^3,k/v^2)$, Cauchy–Schwarz gives

$$
 D_j(v)^2\le \Big(\sum_{k\ge2} k w_j(k)\Big)
 \sum_{k\ge2}w_j(k)\frac{B_k(v)^2}{k}\le C E_j(v)/v .
$$

In the difference of (3) at $v,2v$, the two $\zeta_j^2$ terms cancel. The remaining correction
$v^2(D_j(v)^2-4D_j(2v)^2)/2$
lies between $-2v^2D_j(v)^2$ and zero by both monotonicities. For an absolute $C_0>0$ this proves

$$
 (g_j-C_0v)E_j(v)\le E_{j+1}(v)\le g_j E_j(v).
$$

**Upper bound and tightness of the first moment.** Since $w_0(k)\sim c k^{-2-b}$, the sum for $E_0(v)$ up to $1/v$ has order
$v\sum_{2\le k\le1/v} k^{1-b}$ as $v\downarrow0$. Omitting finitely many terms for the lower bound does not change this order since the sum without $v$ diverges. The remaining range has order
$v^{-1}\sum_{k>1/v}k^{-1-b}\asymp v^{b-1}$.
The lower range has order $v^{b-1}$ for $b<2$ and $v\log(1/v)$ for $b=2$. Thus
$E_0(v)\asymp v^{b-1}L(1/v)$
at zero. Choose fixed $0<\epsilon\le1$ with $C_0\epsilon\le1/2$. For $n\ge1$, $v=\epsilon/n$, using $g_j\ge1$,

$$
 1/v\ge E_n(v)\ge P_n(1-C_0v)^n E_0(v)
             \ge \tfrac12 P_n E_0(v).
$$

This gives the product upper bound for large $n$, and enlargement of the constant covers all $n$. Conversely the **upper** inequality for $E_{j+1}$ and the large-$kv$ lower kernel bound give, for real $R\ge2$,

$$
 \sum_{k\ge R}k w_j(k)
 \le C E_j(1/R)/R
 \le C_* P_j L(R)/R^b . \tag{4}
$$

Here the bound for $E_0(1/R)$ extends to bounded $R\ge2$ by $E_0(1/R)\le R$.

**Lower bound.** Write $p(n)=n^b/L(n)$ for $n\ge1$. Fix $\delta\in(0,1)$ with $\exp(1/(16\delta))>9$ and choose $\eta>0$ so $C_*\eta\delta^{-b}\le1/2$. If $\delta n\ge2$ and $P_n<\eta p(n)$, then $P_j\le P_n$ for $j\le n$. By (4) at $R=\delta n$ and monotonicity of $L$,
$\sum_{1\le k<R}k w_j(k)\ge g_j-1/2\ge1/2$
for all these $j$. Consequently

$$
 g_j-1=\sum_{k\ge1}(1-2^{-k})w_j(k)\ge \frac1{4\delta n}.
$$

With $m=\lfloor n/2\rfloor$, summing $\log g_j\ge(g_j-1)/2$ for $m\le j<n$ shows
$P_n/P_m\ge\exp(1/(16\delta))>9\ge p(n)/p(m)$.
Choose a positive $c_*$ at most $\eta$ and at most $P_i/p(i)$ for every integer $1\le i<2/\delta$. Induction gives $P_n\ge c_*p(n)$, either directly or by the preceding ratio and the bound at $m$. Comparability of $p(n)$ and $p(n+1)$ and $P_0=1$ finish this part of (2).

**The individual factors.** Take $R=K(j+1)$ in (4). For $x\ge1$ and $K\ge1$ we have $L(Kx)/L(x)\le1+\log K$ since $e+Kx\le K(e+x)$. The tail is at most $C K^{-b}(1+\log K)$, uniformly in $j$. Choose $K\ge2$ to make this at most $1/2$. The preceding first-moment argument gives $v_j:=g_j-1\ge1/(4K(j+1))$.
Since $2g_{j+1}=g_j^2+\zeta_j^2$, we have
$v_{j+1}\le v_j+v_j^2/2$ and hence $1/v_j\le1/v_{j+1}+1/2$.
For $n\ge2$, $h=\lfloor n/2\rfloor$,

$$
 2\log\frac{1+(h+1)v_n/2}{1+v_n/2}
 \le\sum_{i=1}^h\frac1{1/v_n+i/2}
 \le\sum_{i=1}^h v_{n-i}
 \le 2\log(P_n/P_{n-h})\le C .
$$

The first inequality integrates the decreasing summand from $1$ to $h+1$. The last uses both product bounds. Since $v_n\le1$, this bounds $nv_n$, completing (2).

### 3.2. Local upper bound

Write $w_j^+$ for the restriction to positive integers extended by zero elsewhere, and $W_j=\sum w_j^+\le2(g_j-1)$. The marginal recursion gives, for $k\ge1$,

$$
 w_{j+1}^+(k)=\zeta_j w_j^+(k+1)+\tfrac12(w_j^+*w_j^+)(k+1).
$$

**Smoothing over a block.** For integers $0\le r<n$ put $f_j(i)=w_j^+(i-j+r)$, $r\le j\le n$. On all integers,

$$
 f_{j+1}(i)\le f_j(i)+\tfrac12(f_j*f_j)(i+j-r).
$$

This includes the region where the left side is zero. Hence the envelope $B(i)=\max_{r\le j\le n}f_j(i)$ has mass at most
$W_r+\tfrac12\sum_{j=r}^{n-1}W_j^2\le C/(r+1)$,
by summing the increments on the right. For each fixed $i$ the arguments $i+j-r$ are distinct, so

$$
 f_n(i)\le f_r(i)+\tfrac12\sum_{j=r}^{n-1}(B*B)(i+j-r)
          \le f_r(i)+\tfrac12\|B\|_1^2 .
$$

Taking $i=n+k-r$ yields

$$
 w_n(k)\le w_r(n+k-r)+C/(r+1)^2,\qquad k\ge1. \tag{5}
$$

**Propagation of the pointwise tail.** We claim that for $d=n+k$, $k\ge1$,

$$
 w_n(k)\le M e^{A n/d}P_n L(d)d^{-2-b}. \tag{6}
$$

The constants $A,M$ will be fixed independently of $n,k$. The initial law gives the case $n=0$ for large enough $M$. Assume the assertion at all earlier times for every positive input.

When $n/d\le1/A$, put $j=n-1$. By symmetry the full convolution, including indices zero, gives

$$
 w_n(k)=\tfrac12(w_j*w_j)(k+1)
 \le\sum_{0\le i\le(k+1)/2}w_j(i)w_j(k+1-i).
$$

The index $k+1-i$ is positive and its corresponding denominator at time $j$ is $d-i$. Relative to $M e^{Aj/d}P_j L(d)d^{-2-b}$ the inductive bound on that factor is at most

$$
 (1-i/d)^{-2-b}\exp\!\left(\frac{Aj}{d}\frac{i}{d-i}\right)
 \le 1+C_1 i/d .
$$

Indeed $L(d-i)\le L(d)$, $Aj/d\le1$ and $i/d\le1/2$, so $C_1$ can be the maximum derivative of $(1-x)^{-4}\exp(x/(1-x))$ on $[0,1/2]$. Summation costs at most $g_j(1+C_1/d)$ by the first-moment identity. Choose $A\ge\max(2,C_1)$, so this is bounded by $g_j e^{A/d}$ as needed.

For $n<d<An$, (2) gives

$$
 \frac{P_r}{P_n}\le C\left(\frac{r+1}{n+1}\right)^a,\qquad 0\le r\le n ,
$$

since $1+\log y\le C_b y^{b-a}$ for $y\ge1$. Choose $\epsilon\in(0,1/2)$ with $C(2\epsilon)^a\le1/2$. Then $r=\lfloor\epsilon n\rfloor$ has $P_r/P_n\le1/2$ for $n\ge1/\epsilon$. The first term in (5) uses at most half the proposed bound, by induction at $r$ with the same $d$. The remainder is at most $C/(\epsilon n)^2$, while
$P_n L(d)d^{-2-b}\ge c_A/n^2$
by (2), $d\ge n+1$ and $d<An$. Increasing $M$ absorbs the remainder and the finitely many cases $n<1/\epsilon$, $n<d<An$. This proves (6).

Use $L(d)/L(j+1)\le C_b(d/(j+1))^{b-a}$ in (6) at depth $j$. Then, with a fixed $C_w\ge1$,

$$
 w_j(k)\le C_w\frac{(j+1)^a}{(j+k)^{2+a}}\quad(k\ge1),
 \qquad q_j\le C_w/(j+1)^2 . \tag{7}
$$

The second bound sums the first against $2^{-k}$. No spatial smoothness, monotonicity or rate of convergence of the original lattice tail was assumed.

### 3.3. Compactness along the diagonal

We prove a lemma for dimensions one and two, used again in §6. Work on the strictly positive integer orthant and extend arrays $B_j$ by zero outside it. Put $m(k)=\min_i k_i$, and define $SB(k)=B(k+\mathbf{1})$ on the orthant and zero outside. Suppose

$$
 |B_j(k)|\le C(j+1)^a/(j+m(k))^{2+a},\qquad
 \|B_j\|_1\le C/(j+1),\qquad
 \sum_{m(k)=1}|B_j(k)|\le C/(j+1)^2 ,
$$

$$
 B_{j+1}=SB_j+\tfrac12 SV_j+e_j,\qquad V_j=B_j*B_j,\qquad
 \|e_j\|_{∞}\le C/(j+1)^4. \tag{8}
$$

The constants in the following estimates depend only on $C,a$, so the lemma also works for arrays depending on the scale $N$ with common bounds.

**Shift estimates.** By $\|V_j\|_{∞}\le\|B_j\|_1\|B_j\|_{∞}$ we have $\|V_j\|_{∞}+\|B_{j+1}-SB_j\|_{∞}\le C'/(j+1)^3$. We claim

$$
 V_{j+1}(k)=V_j(k+2\mathbf{1})+Q_j(k),\qquad
 |Q_j(k)|\le C''/(j+1)^4\quad(m(k)\ge1).
$$

Replacing $B_{j+1}*B_{j+1}$ by $(SB_j)*(SB_j)$ costs at most
$\|B_{j+1}-SB_j\|_{∞}(\|B_{j+1}\|_1+\|SB_j\|_1)$.
Changing the latter convolution to $V_j(k+2\mathbf{1})$ adds just the terms where one or both inputs have minimum one. Their total absolute value is bounded by
$2\|B_j\|_{∞}\sum_{m(i)=1}|B_j(i)|$.

Iterate (8) from $r$ to $n$, $0\le r\le n$. For $k$ in the orthant,

$$
 B_n(k)=B_r(k+(n-r)\mathbf{1})+\tfrac12 D_{r,n}(k)+O((r+1)^{-3}),
 \qquad D_{r,n}(k)=\sum_{j=r}^{n-1}V_j(k+(n-j)\mathbf{1}).
$$

The error sums $(j+1)^{-4}$. In $D_{r,n}(k+\mathbf{1})$ replace each summand by
$V_{j+1}(k+(n-j-1)\mathbf{1})-Q_j(k+(n-j-1)\mathbf{1})$.
Then

$$
 D_{r,n}(k+\mathbf{1})-D_{r,n}(k)
 = V_n(k)-V_r(k+(n-r)\mathbf{1})-\sum_{j=r}^{n-1}Q_j(k+(n-j-1)\mathbf{1}).
$$

The right side is $O((r+1)^{-3})$. Comparing the iterated formulas at $k+h\mathbf{1}$ and $k$, with $h\ge0$ integral, now yields

$$
 |B_n(k+h\mathbf{1})-B_n(k)|\le C'\left(
 \frac{(r+1)^a}{(n+m(k))^{2+a}}+\frac{h+1}{(r+1)^3}\right).
$$

In particular this controls differences right up to the first positive lattice layer. For $h<n$ put $\delta=((h+1)/n)^{1/(3+a)}$ and $r=\lfloor n\delta\rfloor$. Since $n\delta\le r+1\le2n\delta$, multiplying by $n^2$ gives a bound $C''((h+1)/n)^{a/(3+a)}$. The same bound works for $h\ge n\ge1$ by the supremum bound. Changing time by $h$ adds at most $C'h/(n+1)^3$ before scaling, since
$\|B_{n+h}-S^h B_n\|_{∞}\le C'\sum_{i=n}^{n+h-1}(i+1)^{-3}$.

**Extraction.** For any fixed coordinate difference in dimension two (or no such index in dimension one), use $m(k)=1+\lfloor Nx\rfloor$ and $n=\lfloor Nt\rfloor$. On $0<\tau\le t\le T$, $0\le x\le R$, the functions $N^2 B_n(k)$ are uniformly bounded. For two points $(t,x),(t',x')$ there, their difference is bounded by

$$
 C_{\tau,T,R}\big(|x-x'|+|t-t'|+1/N\big)^{a/(3+a)}
$$

for $N\ge 2/\tau$, by comparing first in space and then forward in time. Piecewise linear interpolation on the grid (bilinear on rectangles) differs from the step functions by $O_{\tau,T,R}(N^{-a/(3+a)})$, using the same bound on a slightly larger rectangle. The interpolations are equicontinuous by the bound for large $N$ and continuity of any finite initial family. Arzelà–Ascoli and diagonal extraction on expanding rectangles and countably many differences give continuous locally uniform subsequential limits of the original step functions.

**Marginal passage.** Take $B_j=w_j^+$. Equations (2), (7) verify the size bounds and (8) holds with $e_j=(\zeta_j-1)Sw_j^+$. Denote any limit by $u(t,x)$. For $j=\lfloor Nv\rfloor$ and $k=1+\lfloor Ny\rfloor$,

$$
 N^3 V_j(k)=\frac1N\sum_{i=1}^{k-1}
      [N^2 w_j^+(i)] [N^2 w_j^+(k-i)]
 \longrightarrow \int_0^y u(v,z)u(v,y-z)\,dz .
$$

Indeed for $v$ in compact positive intervals and $y$ in bounded intervals the two spatial arguments differ from $i/N$ and $y-i/N$ by at most $1/N$. Local uniform convergence and uniform continuity bound the summand errors by $o(1)$ uniformly, and the Riemann sums converge uniformly by the same modulus, including the empty sum at zero. Iteration from $\lfloor Nr\rfloor$ to $\lfloor Nt\rfloor$ has scaled error $O_r(1/N)$. The convolution term becomes a time Riemann sum since $N^2 V_j=N^{-1}(N^3 V_j)$ and the spatial argument along the shift differs from $x+t-j/N$ by at most $2/N$. We obtain, with $*$ denoting spatial convolution on $[0,∞)$ at the same time,

$$
 u(t,x)=u(r,x+t-r)+\tfrac12\int_r^t(u*u)(v,x+t-v)\,dv,
 \qquad 0<r<t,\quad x\ge0. \tag{9}
$$

From (7) and the first-moment identity we have

$$
 0\le u(t,x)\le C_w t^a/(t+x)^{2+a},\quad
 \int_0^∞ x u(t,x)\,dx=1,\quad
 N(g_{\lfloor Nt\rfloor}-1)\longrightarrow A(t)=\int_0^∞ u(t,x)\,dx .
$$

In detail, for $t\in[\tau,T]$, $j=\lfloor Nt\rfloor$, $R\ge1$,

$$
 N\sum_{k>RN}w_j(k)\le C_T' R^{-1-a},\qquad
 \sum_{k>RN}k w_j(k)\le C_T' R^{-a}
$$

by comparison with the sums of $k^{-2-a}$ and $k^{-1-a}$. The limit density has the analogous integral bounds. On bounded intervals use Riemann sums with mesh $1/N$, multiplying $N^2 w_j(k)$ by $1$ and $k/N$ respectively. Their full sums are $N(g_j-1+q_j)$ and $g_j$, with $Nq_j\to0$, $g_j\to1$ by (7), (2). This proves the claims locally uniformly in positive time and shows that $A$ is continuous. In particular the local limit has retained the full first moment.

Finally set $Y_N(t)=N^b/(L(N)P_{\lfloor Nt\rfloor})$. By (2), along a further subsequence $Y_N(1)\to y_1\in(0,∞)$. Uniformly on compact positive time intervals,

$$
 \log Y_N(t)-\log Y_N(1)
 =-\sum_{i=N}^{\lfloor Nt\rfloor-1}\log g_i
 \longrightarrow -\int_1^t A(v)\,dv ,
$$

where sums reverse sign when the upper time is earlier. Replacing $\log g_i$ by $g_i-1$ costs $O(1/N)$ by (2), and the rest is the preceding uniform convergence and a Riemann sum. Thus $Y_N$ converges locally uniformly to $Y(t)=y_1\exp(-\int_1^t A(v)\,dv)$ with $Y'=-AY$. Applying (2) at each fixed $t$ and using $L(\lfloor Nt\rfloor+1)/L(N)\to1$ yields $Y(t)\asymp t^{-b}$ on the entire positive half-line, with the same comparison constants for every extraction.

## 4. Identifying the marginal limit

We prove (12) and (13) for the laws of Section 1. No sharp survival, product or local asymptotic is assumed. The key information specific to the present tail is a difference of two transforms at time zero.

### 4.1. The equation at positive times

Fix any joint extraction of $u,Y$ from Section 3.3. For $p>0$ define

$$
 U(t,p)=\int_0^∞ e^{-px}u(t,x)\,dx,\qquad
 Z(t,p)=\int_0^∞(e^{-px}-1+px)u(t,x)\,dx=U(t,p)-A(t)+p.
$$

We have $0<Z(t,p)\le p$ since $\int xu(t,x)\,dx=1$ and the kernel is strictly positive for $x>0$ and at most $px$. For $j=\lfloor Nt\rfloor$,

$$
 p^2 D_j(p/N)/N
 =N(H_j(p/N)-g_j)
 =p g_j+(1+p/N)N\sum_{k>0}w_j(k)\big((1+p/N)^{-k}-1\big).
$$

This converges to $Z(t,p)$ locally uniformly for $t>0$. On $k\le RN$ the factors $(1+p/N)^{-k}$ differ from $e^{-pk/N}$ by $O_{p,R}(1/N)$, and the remaining sum after multiplication by $N$ is bounded by $C'_T R^{-1-a}$ on $0<t\le T$, $R\ge1$, by (7). On compact positive time intervals $N\sum_{k>0}w_j(k)$ stays bounded by (2), so the error in the compact Riemann sum tends uniformly to zero. By (3),

$$
 D_{j+1}(p/N)-D_j(p/N)
 =N(g_j-1)\frac{D_j(p/N)}{N}
   +\frac12\left(p^2\left(\frac{D_j(p/N)}N\right)^2-\zeta_j^2\right).
$$

On compact positive time intervals the right side tends uniformly to $AZ/p^2+(Z^2/p^2-1)/2$ since $N(g_j-1)\to A$ and $\zeta_j\to1$. Sum between the two mesh indices of any such interval and divide by $N$. The resulting integral identity has a continuous integrand, so

$$
 Z_t=AZ+(Z^2-p^2)/2.                                             \tag{10}
$$

### 4.2. Initial data and propagation to small positive times

For $p,q>0$ write $B(p,x)=(e^{-px}-1+px)/p^2$. We first prove

$$
 \frac{N^{b-1}}{L(N)}\big(D_0(p/N)-D_0(q/N)\big)\longrightarrow
 K(p,q)=
 \begin{cases}
 c\displaystyle\int_0^∞ (B(p,x)-B(q,x))x^{-2-b}\,dx,&0<b<2,\\
 c(q-p)/6,&b=2.
 \end{cases}
$$

For $k\ge2$ the integral representation of $B_k$ in Section 3.1 and the bound $B_k(v)\le k/v$ give

$$
 |B_k(p/N)-B_k(q/N)|\le C_{p,q}\min(k^3/N,kN).
$$

Indeed differentiation of the power in the integral costs at most $(k+1)r$. On $\epsilon N\le k\le RN$, $N^{-2}B_k(p/N)-B(p,k/N)$ tends to zero uniformly, directly from the defining numerator. Also $w_0(k)/(c k^{-2-b})\to1$ uniformly there for fixed $0<\epsilon<1<R$. If $b<2$, this gives the integral on $[\epsilon,R]$. Since $w_0(k)\le Ck^{-2-b}$, the two omitted parts are bounded respectively by

$$
 C_{p,q} N^{b-2}\sum_{2\le k<\epsilon N} k^{1-b}\le C'_{p,q}\epsilon^{2-b},
 \qquad
 C_{p,q} N^b\sum_{k>RN} k^{-1-b}\le C'_{p,q}R^{-b}.
$$

The limiting integrand satisfies corresponding bounds by $C_{p,q}x^{1-b}$ at zero and $C_{p,q}x^{-1-b}$ at infinity. This proves the first case with absolute convergence.

At $b=2$ the contribution above $N$ before normalization is $O_{p,q}(N^{-1})$. On $2\le k\le N$ Taylor expansion at $v=0$ in the integral for $B_k(v)$ gives

$$
 B_k(p/N)-B_k(q/N)
 =\frac{(q-p)k(k-1)(k+1)}{6N}+O_{p,q}(k^4/N^2).
$$

Here $\int_0^1r(1-r)\,dr=1/6$ and the second derivative of the power is bounded by $(k+1)(k+2)r^2$ for $v\ge0$. The errors summed against $w_0(k)$ are $O_{p,q}(N^{-1})$. For each $\epsilon>0$ all sufficiently large $k$ satisfy $|k(k-1)(k+1)w_0(k)-c/k|\le\epsilon/k$. Summing this inequality and dividing by $\log N$ proves the weighted cubic sum is $c\log N+o(\log N)$. Since $L(N)/\log N\to1$, this proves the second case without a rate assumption on the tail equivalence.

To pass from this initial calculation to the extracted limit, fix $p>0$ and $0\le j\le N$. Equation (3) implies
$D_i/P_i\le D_{i+1}/P_{i+1}+1/(2P_{i+1})$ at the common argument $p/N$. Since $(p/N)D_N(p/N)\le\zeta_N\le1$,

$$
 D_j(p/N)\le P_j\left(\frac{N}{pP_N}+\frac12\sum_{i=j}^{N-1}\frac1{P_{i+1}}\right).
$$

Put $m=j+1$. For $0<b<1$, (2) bounds the right side by $C_p m^b N^{1-b}$ by summing the power. At $b=1$ the bound is $C_p m(1+\log((N+1)/m))$. For $b>1$, the terms $P_j/P_{i+1}$ on $2^h m\le i+2<2^{h+1}m$ cost in total at most $C m(1+h)2^{(1-b)h}$ since $L(2^{h+1}m)/L(m)\le1+(h+1)\log 2$. These bounds sum to $O(m)$. Also $N P_j/P_N\le C m ((N+1)/m)^{1-b}(1+\log((N+1)/m))=O(m)$ in this range. Consequently, using boundedness of $x^{1/2}(1+\log(1/x))$ on $(0,1]$ at $b=1$,

$$
 \frac{D_j(p/N)}N\le C_p\left(\frac{j+1}N\right)^\gamma,\qquad
 \gamma=\begin{cases}
 b,&0<b<1,\\
 1/2,&b=1,\\
 1,&1<b\le2 .
 \end{cases}
$$

Thus $2\gamma\ge b$, and at fixed $0<t\le1$ passage to the limit gives $Z(t,p)\le C'_p t^\gamma$. Write $\Delta_j=D_j(p/N)-D_j(q/N)$. Subtraction in (3) cancels $\zeta_j^2$ and gives exactly

$$
 \frac{\Delta_{j+1}}{P_{j+1}}-\frac{\Delta_j}{P_j}
 =\frac{p^2D_j(p/N)^2-q^2D_j(q/N)^2}{2N^2P_{j+1}}.
$$

For $n=\lfloor Nt\rfloor$, $0<t\le1$, it follows from (2) and boundedness of $L(j+2)/L(N)$ for $j<N$ that

$$
 \left|Y_N(t)\frac{\Delta_n}{N}
       -\frac{N^{b-1}}{L(N)}\Delta_0\right|
 \le \frac{C_{p,q}}N\sum_{j<n}
      \left(\frac{j+1}N\right)^{2\gamma-b}
 \le C_{p,q} t^{1+2\gamma-b}.
$$

The constants are independent of the extraction. Taking the limit at fixed $t$ first gives the same error relative to $K(p,q)$. The exponent is positive, including at $b=2$, so

$$
 \lim_{t\downarrow0} Y(t)\big(Z(t,p)/p^2-Z(t,q)/q^2\big)=K(p,q).   \tag{11}
$$

The extraction was of $u,Y$, so all the identities just obtained hold for every $p,q>0$ on this same extraction.

### 4.3. The string and its boundary conditions

We state the external inverse spectral input precisely. We use the Green identity and translation uniqueness for entrance strings from Kotani [K] (see the preprint, §2, (2.1)–(2.4), p. 4 and Theorem 1). The following is the special case we need. Let $M$ be a nonzero nondecreasing right-continuous string on the real line, with $M(-∞)=0$, finite up to but excluding its right endpoint $\ell$ (possibly $+∞$), infinite on and beyond any finite right endpoint, and $M(\ell-)=∞$. Suppose $\int_{-∞}^{a_0}|y|\,dM(y)<∞$ for an interior support point $a_0$. The entrance solution and the right solution are normalized by

$$
 \varphi_\lambda(\xi)=1-\lambda\int_{-∞}^\xi(\xi-y)\varphi_\lambda(y)\,dM(y),
 \qquad
 f_\lambda(\xi)=\varphi_\lambda(\xi)\int_\xi^\ell\frac{dy}{\varphi_\lambda(y)^2}
 \quad(\lambda<0\text{ for }f_\lambda).
$$

We only need strings supported on a single interval with positive continuous density in its interior and no left atom. The spectral measure $\sigma$ on $[0,∞)$ in the sense of [K, (2.2)] is unique and satisfies the diagonal Green identity at each interior point

$$
 \varphi_{-z}(\xi) f_{-z}(\xi)
 =\int_{[0,∞)}\frac{\varphi_v(\xi)^2}{v+z}\,d\sigma(v),\qquad z>0.
$$

Two such strings with the same spectral measure agree up to translation. Infinite mass excludes the nonuniqueness case (2.3) of [K]. We apply these facts to each limiting string separately and prove the required spectral limit below.

Define

$$
 \xi(t)=\int_1^t Y(v)\,dv,\qquad
 M(\xi(t))=\int_0^t\frac{dv}{Y(v)},\qquad 0<t<∞.
$$

The map $\xi$ is strictly increasing, with range $(\ell_-,\ell)$, and $\omega(\xi(t)):=M'(\xi(t))=Y(t)^{-2}$ is positive and continuously differentiable. In fact $\omega'(\xi(t))=2A(t)Y(t)^{-3}\ge0$. Extend $M$ by zero at and below any finite $\ell_-$, and by infinity at and above any finite $\ell$. Since $Y(t)\asymp t^{-b}$ for all $t>0$, the left endpoint is finite precisely for $b<1$ and the right endpoint precisely for $b>1$. There is no atom at a finite left endpoint, $M(\xi(t))\asymp t^{1+b}$, and the total mass is infinite. Near zero the bound for $|\xi(t)|$ is $O(1)$ for $b<1$, $O(1+|\log t|)$ at $b=1$ and $O(t^{1-b})$ for $b>1$. With $dM=dt/Y(t)$ this gives

$$
 \int_{-∞}^{0}(1+y^2)\,dM(y)<∞.
$$

Indeed the integrand after substitution is bounded near zero by a constant times $t^b$ for $b<1$, $t(1+\log^2 t)$ for $b=1$, and $t^b+t^{2-b}$ for $1<b\le2$. In particular $a_0=\xi(1)=0$ satisfies the entrance condition even at $b=2$.

Here are the entrance estimates we shall use. Write $J(\xi)=\int_{-∞}^\xi(\xi-y)\,dM(y)$ for $\xi<\ell$. The iterated integral of order $m$ in the entrance equation has absolute value at most $|\lambda|^m J(\xi)^m/m!$. Indeed the variables are ordered, and each increment ending at $y$ in the descending chain is at most $\xi-y$. Symmetry on the product region gives the factorial since the measure has no atoms there. These bounds give locally uniform convergence of the series, also on compact parameter sets. Iterating the homogeneous equation for a difference bounded near the left end gives zero by the same factorial estimate. Summation and differentiation in the integral equation now give

$$
 |\varphi_\lambda(\xi)-1|\le e^{|\lambda|J(\xi)}-1,\qquad
 \varphi_\lambda'(\xi)=-\lambda\int_{-∞}^\xi\varphi_\lambda(y)\,dM(y).
$$

In particular $\varphi_{-z}\ge1$ for $z>0$. As $\xi\downarrow\ell_-$, $J(\xi)\to0$ and $(1+|\xi|)J(\xi)\to0$. For a finite left endpoint this follows by continuity. For $\xi\to-∞$ use $(1+|\xi|)(\xi-y)\le(1+|y|)|y|$ when $y\le\xi<0$ and the square integral above. Also $\varphi_\lambda'=O_\lambda(M)$ near the left end and $(1+|\xi|)M(\xi)\to0$ by the same tail estimate.

For $p>0$ put $z=p^2/4$ and

$$
 R(t,p)=\exp\left(-\tfrac12\int_0^t Z(v,p)\,dv\right),\qquad
 \widetilde f_p(\xi(t))=2Y(t) Z(t,p) R(t,p)/p^2 .
$$

By $Y'=-AY$ and (10), $(YZR)_t=-p^2 YR/2$. Thus, with primes now in the string coordinate,

$$
 \widetilde f_p'(\xi(t))=-R(t,p),\qquad
 \widetilde f_p''(\xi(t))=\frac{Z(t,p)R(t,p)}{2Y(t)}
               =z\,\omega(\xi(t))\widetilde f_p(\xi(t)).
$$

We have $\widetilde f_p>0$ and $\widetilde f_p(\ell-)=0$ since $Y(t)\to0$, $Z\le p$ and $R\le1$ at large times. At the left end $\widetilde f_p'= -R\to-1$ and $\widetilde f_p=O_p(1+|\xi|)$ by the slope bound. If $\ell_-$ is finite, extend $\widetilde f_p$ linearly to the left with slope $-1$, while $\varphi_{-z}$ extends as the constant one. The respective derivatives match because the measure has no atom there. Both solutions satisfy $f''=z\omega f$ on the interior. Their Wronskian $\widetilde f_p\varphi_{-z}'-\widetilde f_p'\varphi_{-z}$ is constant there by differentiation and equals one by the left-end estimates. Therefore $(\widetilde f_p/\varphi_{-z})'=-\varphi_{-z}^{-2}$. Integrating to $\ell$, using $\widetilde f_p/\varphi_{-z}\to0$, proves $\widetilde f_p=f_{-z}$ with exactly the normalization in [K].

### 4.4. Recovering the spectral measure

Write $\mathcal G_z(\xi)=\varphi_{-z}(\xi)f_{-z}(\xi)$. The estimate $(1+|\xi|)J(\xi)\to0$ gives $\mathcal G_z(\xi)-\widetilde f_p(\xi)\to0$ at the left end. Also $Z(t,p)=O_p(t^\gamma)$ implies

$$
 0\le1-R(t,p)\le\tfrac12\int_0^t Z(v,p)\,dv=O_p(t^{1+\gamma}),\qquad
 Y(t)Z(t,p)(1-R(t,p))=O_p(t^{1+2\gamma-b})=o(1).
$$

Hence for $z=p^2/4$ and $w=q^2/4$, (11) gives

$$
 \lim_{\xi\downarrow\ell_-}\big(\mathcal G_z(\xi)-\mathcal G_w(\xi)\big)=2K(p,q).
$$

We justify the corresponding limit in the spectral integrals. For real $v>0$ the entrance solution is real and satisfies $\varphi_v''=-v\omega\varphi_v$ on the open density interval, so

$$
 \frac{d}{d\xi}\left(\varphi_v^2+\frac{(\varphi_v')^2}{v\omega}\right)
 =-\frac{\omega'(\varphi_v')^2}{v\omega^2}\le0 .
$$

For each fixed $v$ the expression in parentheses tends to one at the left end, since $\varphi_v\to1$, $\varphi_v'=O_v(M)$ and $M(\xi(t))^2/\omega(\xi(t))=O(t^2)$. It follows that $|\varphi_v(\xi)|\le1$ uniformly in $v\ge0$ and in $\xi$ on that interval, including $v=0$ by $\varphi_0=1$.

For $z\ne w$ subtract the two finite Green identities and divide by $w-z$. The result is the integral of $\varphi_v(\xi)^2/((v+z)(v+w))$ against $\sigma$. First take $z=1,w=2$. Fatou's lemma along any sequence approaching the left endpoint gives
$\int ((v+1)(v+2))^{-1}\,d\sigma(v)<∞$ by the finite difference limit. Hence $d\mu(v)=(v+1)^{-2}d\sigma(v)$ is a finite measure. For arbitrary fixed $z,w>0$ the integrand is at most $\max(1,z^{-1})\max(1,w^{-1})(1+v)^{-2}$. Dominated convergence now proves

$$
 \int_{[0,∞)}\frac{d\sigma(v)}{(v+z)(v+w)}
 =\frac{2K(2\sqrt z,2\sqrt w)}{w-z},\qquad z\ne w.
$$

Taking $w=1$ determines the integral of $(1+(z-1)y)^{-1}$ against the image of $\mu$ by $y=1/(1+v)$ for every $z>0$ other than one. For $|z-1|\le r<1$ its geometric series converges uniformly on $0\le y\le1$. Continuity at one and uniqueness of power series therefore determine all moments of this image, including its mass. Polynomials are dense in $C[0,1]$, so the finite image measure is unique. The inverse map $v=1/y-1$ on $(0,1]$ recovers $\mu$, then multiplication by $(1+v)^2$ recovers $\sigma$. Thus every extraction has the same spectral measure.

By inverse uniqueness the strings differ at most by translation. To undo the change of variable observe that

$$
 t=\int_{\ell_-}^{\xi(t)}\sqrt{\omega(y)}\,dy,\qquad
 Y(t)=1/\sqrt{\omega(\xi(t))}.
$$

The first identity follows by substitution from any positive lower time and then decreasing that time to zero. The integral is strictly increasing from zero to infinity and is invariant under simultaneous translation of the density and endpoints. The continuous positive densities of translated strings agree after the shift, so both identities recover the same $Y(t)$, and $A=-Y'/Y$ is unique as well.

For completeness, boundedness already determines $Z$ from $A$. For two candidate functions $Z_1,Z_2$ at the same $p$, their difference satisfies

$$
 (Z_1-Z_2)(t)=(Z_1-Z_2)(r)\frac{Y(r)}{Y(t)}
  \exp\left(\frac12\int_r^t(Z_1+Z_2)(v,p)\,dv\right),\qquad t>r>0.
$$

This follows by subtracting (10). The factor multiplying the initial difference tends to infinity with $t$, whereas both functions lie in $[0,p]$, so the difference vanishes. Hence $U=Z-p+A$ is fixed. Pushing $u(t,x)\,dx$ forward by $e^{-x}$, its mass and positive integer moments are $A(t)$ and $U(t,k)$, respectively. Polynomial density and the inverse map give uniqueness of the measure, and continuity gives uniqueness of $u(t,x)$ at every $x\ge0$. Since every subsequence admits a further extraction and all such limits agree, the convergences of Section 3.3 for the marginal and $Y_N$ hold along the full sequence in the indicated locally uniform sense.

### 4.5. Product, local and survival limits

For $h>0$ replace $N$ by $N'=\lfloor hN\rfloor$. At fixed $t>0,x\ge0$ the new indices are the original indices at $(N't/N,N'x/N)$. These arguments converge to $(ht,hx)$ and stay on a compact rectangle. The marginal normalization changes by $(N'/N)^2$ and that of $Y_N$ by $(N'/N)^b L(N)/L(N')\to h^b$, including for $L(N)=\log(e+N)$. Thus $u(ht,hx)=h^{-2}u(t,x)$ and $Y(ht)=h^{-b}Y(t)$. In particular $Y(t)=d\,t^{-b}$ with $d=Y(1)\in(0,∞)$, and

$$
 P_n\sim n^b/(dL(n)),\qquad A(t)=b/t,\qquad
 \frac{P_{\lfloor nt\rfloor}}{P_n}\longrightarrow t^b.           \tag{12}
$$

Now $A$ is differentiable. Substituting $Z=U+p-A$ into (10) gives

$$
 U_t=pU+U^2/2+A'-A^2/2.
$$

On $0<\delta\le t\le T$ the marginal bound gives $U=O_\delta(1/p)$ and
$pU=\int_0^∞ e^{-y}u(t,y/p)\,dy\to u(t,0)$ uniformly. Indeed the part above $B$ costs at most $C_\delta e^{-B}$ and the part below $B$ uses uniform continuity on $[\delta,T]\times[0,1]$ once $p\ge B$. Integrate the equation over any compact positive time interval before taking $p\to∞$. The integral of $u(t,0)+A'-A^2/2$ vanishes over every such interval, hence the continuous integrand vanishes. For each fixed $k\ge1$, $n^2w_n(k)\to u(1,0)$ by the local limit at $x=(k-1)/n$ and continuity at zero. Since $n^2 w_n(k)\le C$ by (7), sum with weights $2^{-k}$ to obtain

$$
 u(t,0)=\frac{b(b+2)}{2t^2},\qquad
 n^2 q_n\longrightarrow u(1,0).                                \tag{13}
$$

In particular the conditional probabilities at $k\ge1$ given $X_n>0$ converge to $2^{-k}$, with convergence in total variation by the same domination and (13).

At the logarithmic endpoint there is a further check on the normalization. For $b=2$ substitution verifies that $Z=t p^2/(2+pt)$ satisfies (10) and lies in $[0,p]$, so bounded uniqueness gives this formula. Then $U=4/(t(2+pt))$, giving $u(t,x)=4t^{-2}e^{-2x/t}$ by the transform calculation. In (11) the left side becomes $d(q-p)/4$, hence $d=2c/3$ and $P_n\sim 3n^2/(2c\log(e+n))$.

Finally $u$ is strictly positive everywhere. By continuity at $(1,0)$ and (13) it is positive at time one on some interval $[0,R_0)$. If positivity holds there, take any $0<x<2R_0$. In (9) with $t=1$, the convolution inputs $y,x+1-v-y$ are both near $x/2$ when $v$ is just below one and $y$ is close to $x/2$. By continuity the product is bounded below by a positive number on a rectangle of positive area inside the integration region. This proves positivity on $[0,2R_0)$. Iteration and scaling extend it to all $t>0,x\ge0$.

## 5. Two bounds on open leaves

A leaf is open if the input sum is at least one at every merge on its path, including equality. Let $N_j$ count such leaves at height $j$, with $N_0=1$. This is the convention of [DS, §7]. We derive the estimates from the tree recursion.

### 5.1. Transport and survival

Use the full $w_j$, including the atom at zero. For nonnegative arrays on the nonnegative integers define

$$
 T_jh(k)=\frac{(h*w_j)(k+1)}{g_j},\qquad
 M(h)=\sum_{k\ge0}(k+1)h(k),\qquad V(h)=\sum_{k\ge0}h(k).
$$

Here $M$ denotes a moment. Let $J_j$ have law $w_j/g_j$, so $\mathbb E J_j=1$. Regard $h(i)$ as mass at position $i+1$. It moves to $i+J_j$, and mass landing at zero is killed. This is exactly $T_j$, with independent jumps for successive steps. Thus $V(T_jh)\le V(h)$ and

$$
 M(T_jh)=\sum_{i\ge0}h(i)\sum_{l\ge0}(i+l)w_j(l)/g_j=M(h),
$$

since the killed term has weight zero. All sums are nonnegative.

For $m=\lfloor n/2\rfloor$ and $n\ge1$,

$$
 V(T_{n-1}\cdots T_mh)\le C_T M(h)/(n+1). \tag{14}
$$

Indeed choose $C_g\ge1$ with $g_j-1\le C_g/(j+1)$ from (2). Each jump variable $J_j$ for $m\le j<n$ is positive with probability $W_j/g_j\le4C_g/(n+1)$. If $i+1\le n-m$, survival from $i+1$ requires at least one such positive value among the first $i+1$ steps, as otherwise the walk hits zero. The union bound gives $4C_g(i+1)/(n+1)$. If $i+1>n-m$, use $1\le2(i+1)/(n+1)$. Summing over the starting masses proves (14) with $C_T=4C_g$, valid also at $n=0$ with the identity operator.

### 5.2. Marked moments

We prove with finite constants $C_{\mathrm{mark}},C_h$ independent of $j,k$ that

$$
 \mathbb E[(X_j+1)2^{X_j}N_j^2]\le C_{\mathrm{mark}} P_j^2,\qquad
 h_j(k):=\frac{2^k}{P_j}\mathbb E[N_j\,;\,X_j=k]
 \le C_h\frac{(j+1)^a}{(j+1+k)^{2+a}},\quad k\ge0. \tag{15}
$$

Given child energies $x,y$ and counts $N_j^{(1)},N_j^{(2)}$, the parent count is
$(N_j^{(1)}+N_j^{(2)})\mathbf{1}_{\{x+y\ge1\}}$.
Thus for any $k\ge0$, including zero, the parent contributes to the marked expectations only through $x+y=k+1$. The weight $2^k$ is $2^x2^y/2$ there. Summing the two child terms cancels the factor $1/2$, giving
$h_0=w_0$, $h_{j+1}=T_jh_j$.
Consequently

$$
 M(h_j)=M_*:=2g_0,\qquad V(h_j)\le C_T M_* /(j+1)
$$

by criticality at zero and (14) starting from $h_{\lfloor j/2\rfloor}$.

Set $l_j(k)=2^k\mathbb E[\binom{N_j}2\,;\,X_j=k]/P_j^2$. Counting pairs within each child and across children separately gives

$$
 l_0=0,\qquad
 l_{j+1}=g_j^{-1}T_jl_j+\frac{(h_j*h_j)(\,\cdot+1)}{2g_j^2}.
$$

The last term has $M$ equal to

$$
 \frac1{2g_j^2}\sum_{x,y\ge0}(x+y)h_j(x)h_j(y)
 =\frac{(M_*-V(h_j))V(h_j)}{g_j^2}
 \le \frac{C_T M_*^2}{j+1}.
$$

By (2) choose $c_g\in(0,1]$ with $g_j-1\ge c_g/(j+1)$. Since $g_j\le2$,
$1/g_j\le1-c_g/(2(j+1))$. Induction now gives $M(l_j)\le 2C_T M_*^2/c_g$ for every $j$. The first bound of (15) follows from $N_j^2=2\binom{N_j}2+N_j$ and $P_j\ge1$, with $C_{\mathrm{mark}}=4C_T M_*^2/c_g+M_*$.

### 5.3. Pointwise marked bound

Induct on $n$ with constant $B$ in place of $C_h$. At $n=0$ the bound is true for sufficiently large $B$ since $b\ge a$. For $n=j+1\ge1$ write $d=n+1+k$ and split

$$
 h_n(k)=\sum_{i=0}^{k+1}\frac{w_j(i)}{g_j}\,h_j(k+1-i).
$$

On $i\le d/2$ the inductive bound on the last factor is $B n^a(d-i)^{-2-a}$. Since $(1-x)^{-2-a}\le1+48x$ for $0\le x\le1/2$ by the derivative bound, and $\mathbb E J_j=1$, this part costs at most $B n^a d^{-2-a}(1+48/d)$. For $i>d/2$, (7) gives $w_j(i)\le 2^{2+a} C_w n^a d^{-2-a}$. Summing $h_j$ bounds this part by $C_2 n^{a-1}d^{-2-a}$, with $C_2=2^{2+a}C_w C_T M_*$. Choose $D>2$ and $B$ large enough that $48/D+C_2/B\le2^a-1$. When $d\ge Dn$ these bounds suffice, since by concavity on $[0,1]$,
$(1+1/n)^a\ge1+(2^a-1)/n$.

For $d<Dn$ use (7) again, separating the zero jump. For all $p,k\ge0$,

$$
 h_{p+1}(k)\le h_p(k+1)+\sup_{i\ge1}w_p(i)\,V(h_p)
 \le h_p(k+1)+ C_w C_T M_* /(p+1)^3 .
$$

Iteration from $m=\lfloor n/2\rfloor$, using $m+1\ge(n+1)/2$, gives

$$
 h_n(k)\le h_m(k+n-m)+8 C_w C_T M_* /(n+1)^2.
$$

The first term by induction is at most $(2/3)^a B(n+1)^a d^{-2-a}$, since $m+1+k+n-m=d$ and $(m+1)/(n+1)\le2/3$. The error is absorbed by increasing $B$ to satisfy
$(1-(2/3)^a)B\ge 8 C_w C_T M_* D^{2+a}$,
since $d<D(n+1)$. This choice leaves the first region valid and completes (15) with $C_h=B$. For an explicit choice set $\delta_a=2^a-1$, $D=96/\delta_a$ and

$$
 C_h=\max\left\{
 \sup_{k\ge0}(1+k)^{2+a}w_0(k),\quad
 \frac{2C_2}{\delta_a},\quad
 \frac{8C_w C_T M_*D^{2+a}}{1-(2/3)^a}
 \right\}.
$$

The supremum is finite by the initial tail. All these choices work for $a=1$ as well as $0<a<1$. The logarithm at $b=2$ was already accounted for in (7).

## 6. Two copies and their Fourier modes

Fix $s\ge0$. For each scale $N$ use keep probability $z_N=e^{-s/P_N}$ at **all** heights $j$, also for $j>N$. Dependence on $s,N$ is suppressed in the arrays. Set $\rho=2^{-1/2}$ and

$$
 B_j(k,l)=2^{(k+l)/2}\Pr(X_j=k,X'_j=l),\quad k,l\ge1 ,
$$

extending by zero. The marginal at the larger coordinate gives the essential uniform bound

$$
 B_j(k,l)\le \rho^{|k-l|} w_j(\max(k,l)).                         \tag{16}
$$

The same bound holds for the tilted weights $A_j$ on the two axes excluding the origin. Put $B_\circ=(1+\rho)/(1-\rho)$. Summing first on each difference and then over differences gives

$$
 \|A_j\|_1\le (B_\circ-1)C_w/(j+1)^2,\qquad
 \|B_j\|_1\le B_\circ W_j,\qquad
 \sum_{\min(k,l)=1} B_j(k,l)\le B_\circ C_w/(j+1)^2.
$$

Indeed on the union of the axes there is just one site for each nonzero difference, and on the first positive layer just one for each signed difference. Elsewhere each larger coordinate occurs at most once on any prescribed diagonal. Both supremum norms are bounded by $C_w/(j+1)^2$ and (16) gives the pointwise hypothesis of §3.3. The joint origin mass $\pi_j$ satisfies $1-\pi_j\le2q_j$. For positive output coordinates both input sums are at least two. Consequently

$$
 B_{j+1}=\pi_j S B_j+\tfrac12 S(B_j*B_j)+S(A_j*B_j)+\tfrac12 S(A_j*A_j).
$$

Here the factor $1/2$ is the cost of decreasing both coordinates by one in the tilt. An origin paired with an axis cannot contribute to a positive pair. The supremum error relative to $SB_j+\tfrac12 S(B_j*B_j)$ is at most

$$
 2q_j\|B_j\|_{∞}+\|A_j\|_1\big(\|B_j\|_{∞}+\tfrac12\|A_j\|_{∞}\big)
 \le \big(2+\tfrac32(B_\circ-1)\big)C_w^2/(j+1)^4.
$$

Thus (8) applies uniformly for all $N,j$ and all $s\ge0$.

Take an arbitrary subsequence and extract locally uniform limits $H_d(t,x)$ of $N^2B_j(k,l)$ for $j=\lfloor Nt\rfloor$, $\min(k,l)=1+\lfloor Nx\rfloor$, $l-k=d\in\mathbb Z$. They obey

$$
 H_{-d}=H_d,\qquad 0\le H_d(t,x)\le \rho^{|d|}u(t,x).
$$

The equality follows from exchangeability, which holds at the leaves and is preserved by the recursion. In (16) the larger coordinate differs from the minimum by $|d|$, negligible on the scale $N$ for fixed $d$. Write

$$
 F_s(t,x;\theta)=\sum_{d\in\mathbb Z}e^{i d\theta}H_d(t,x),\qquad -\pi\le\theta\le\pi.
$$

For now $F_s$ may depend on the extracted subsequence. Symmetry and locally uniform absolute summability make it real and jointly continuous in $t,x,\theta$. At each frequency it satisfies

$$
 F_s(t,x)=F_s(r,x+t-r)+\tfrac12\int_r^t (F_s*F_s)(v,x+t-v)\,dv,\qquad 0<r<t. \tag{17}
$$

To check the convolution passage, fix output difference $d$ and partition the inputs by differences $e,d-e$. Writing $p$ for the first coordinate of the first input, the two inputs have the form $(p,p+e)$ and $(k-p,l-p-e)$ at output $(k,l)$ of the convolution. For fixed $e,d$, positivity changes the endpoints of the sum $0\le p\le k$ by bounded amounts and each minimum differs from its first coordinate by a bounded amount. The scaled sum $N^3$ times this part tends to $(H_e*H_{d-e})(t,x)$ by local uniformity. On compact positive time and bounded height intervals it is bounded by $C\rho^{|e|+|d-e|}$ by (16), since $1\le p\le k-1$ and $1\le p+e\le l-1$ leave at most $\min(k-1,l-1)$ terms, uniformly even when $d$ is unbounded. At the first layer the sum is empty, consistent with convolution at zero. Bounded unit shifts in (8) change the scaled endpoints by $O(1/N)$. The majorant is summable over $(d,e)$ since $(e,d-e)$ ranges bijectively over $\mathbb Z^2$. Iteration as in (9) and absolutely convergent Fourier summation give (17).

### 6.1. Positivity from the noise operator

Let $E_i$ integrate out leaf $i$, keeping all the others fixed. On complex $L^2$ of the leaves these are commuting self-adjoint projections by independence and Fubini. For a function $f$ of the $2^j$ leaves write
$f_S=\prod_{i\in S}(I-E_i)\prod_{i\notin S}E_i f$.
Distinct products are orthogonal since they contain $E_i$ and $I-E_i$ at a coordinate on which the subsets differ. Their sum is the identity by expanding the product of $E_i+(I-E_i)$. Conditional on the original leaves, the expectation of the noisy copy $f'$ is $\prod_i(zI+(1-z)E_i)f$. On the range indexed by $S$ this operator is multiplication by $z^{|S|}$. Thus for $0\le z\le1$,

$$
 \mathbb E[\overline f f']=\sum_S z^{|S|}\|f_S\|_2^2,\qquad
 \mathcal L_z(f):=\mathbb E|f|^2-\mathbb E[\overline f f']
             =\sum_S(1-z^{|S|})\|f_S\|_2^2 .                    \tag{18}
$$

In particular the first expectation is real, nonnegative, bounded by $\mathbb E|f|^2$, and nondecreasing in $z$. The constants in these inequalities are exactly zero and one, independently of the number of leaves.

Fix $t>0$, $j=\lfloor Nt\rfloor$, $\alpha=\sqrt2\,e^{i\theta}$. Take $f=\alpha^{X_j}\psi(X_j/N)$, where $\psi$ is real continuous with compact support in $(0,∞)$ and extended by zero at zero. In $N\mathbb E[\overline f f']$ the axes vanish. For a signed difference $d$ set $k=m+(-d)^+$, $l=m+d^+$ with $m\ge1$. The contribution, apart from the phase $e^{id\theta}$, is

$$
 \frac1N\sum_{m\ge1}N^2 B_j(k,l)\psi(k/N)\psi(l/N)
 \ \longrightarrow\ \int_0^∞ H_d(t,x)\psi(x)^2\,dx .
$$

For fixed $d$ both arguments of $\psi$ differ from $(m-1)/N$ by at most $(1+|d|)/N$. Uniform continuity and the extracted local uniform convergence give the displayed Riemann sum. Write $C_w$ for a constant in (7) bounding $w_j(k)$. By summing the decreasing power there, $\sum_{h\ge1}w_j(h)\le 2C_w/(j+1)$. Therefore by (16) the absolute sum on this diagonal is at most

$$
 \rho^{|d|}N\|\psi\|_{\sup}^2\sum_{h\ge1}w_j(h)
 \le \frac{2 C_w}{t}\|\psi\|_{\sup}^2\rho^{|d|}.
$$

The omitted differences $|d|>D$ thus cost at most $4 C_w\|\psi\|_{\sup}^2\rho^{D+1}/(t(1-\rho))$, uniformly in $N,s,\theta$ and in the extraction. Summing yields $\int\psi^2 F_s(t,x;\theta)\,dx$. The corresponding marginal Riemann sum gives $N\mathbb E|f|^2\to\int\psi^2 u(t,x)\,dx$. By (18) both $\int\psi^2 F_s$ and $\int\psi^2(u-F_s)$ are nonnegative. If either continuous real integrand before multiplication by $\psi^2$ were negative at an interior point it would be negative on an open interval, contradicting a nonzero test supported there. Continuity up to zero gives

$$
 0\le F_s(t,x;\theta)\le u(t,x)\qquad (t>0,\ x\ge0).             \tag{19}
$$

This holds for every frequency on the same extraction, with no exceptional set. For $s_1\le s_2$ extract for both parameters on a common subsequence. Then $z_N(s_1)\ge z_N(s_2)$, so the very same tests give $F_{s_1}\ge F_{s_2}$ pointwise. After uniqueness, this orders the full limits for any pair.

We also need $f=\sqrt{X_j}\,\alpha^{X_j}$, whose squared norm is $g_j\le2$. For this test,

$$
 \lim_{N\to∞}\mathcal L_{z_N}(f)
       =\int_0^∞ x\big(u(t,x)-F_s(t,x;\theta)\big)\,dx .          \tag{20}
$$

More generally, multiplying this $f$ by any bounded continuous real $\psi(X_j/N)$ multiplies the limiting integrand by $\psi(x)^2$. Indeed now there is no factor $N$ outside the expectation. The Riemann sum above has the extra factor $\sqrt{kl}/N$, which converges to $x$ uniformly on compact intervals for fixed $d$ since it lies between $m/N$ and $(m+|d|)/N$. The axes again vanish. By (16) the absolute diagonal sum is at most
$\rho^{|d|}\|\psi\|_{\sup}^2\sum_{h\ge1} h w_j(h)\le2\rho^{|d|}\|\psi\|_{\sup}^2$.
For the part with $\max(k,l)>RN$ one can replace the sum in this bound by

$$
 \sum_{h>RN} h w_j(h)
 \le \frac{C_w}{a}\left(\frac{j+1}{j+\lfloor RN\rfloor}\right)^a
 \le \frac{C_w}{a}\left(\frac{2(T+1)}R\right)^a
 \qquad(t\le T,\ RN\ge2),
$$

by integration of $(j+y)^{-1-a}$. The same estimate controls the marginal tail. Thus one may first discard large differences by geometric summation, then large heights by this bound, and finally pass to the Riemann limits on the remaining compact intervals. These controls use only the law, $\|\psi\|_{\sup}$ and the specified time range. In particular (20) holds with $\psi=1$.

### 6.2. The generating function at the finite tilt

For clarity, let $p\ge0$ and put

$$
 u_N=\sqrt2 e^{-i\theta-p/(2N)},\qquad v_N=\sqrt2 e^{i\theta-p/(2N)},\qquad
 j=\lfloor Nt\rfloor.
$$

Along the same extraction,

$$
 N\big(\Phi_j(u_N,v_N)-1\big)\longrightarrow
 U_s(t,p;\theta)=\int_0^∞ e^{-px} F_s(t,x;\theta)\,dx.
$$

Indeed the origin correction and axes have size $O_t(N^{-2})$ before multiplication by $N$. In the interior the exponential is $e^{-p(k+l)/(2N)}$, so (16), (7) and the local limits give the integral, with tails controlled by the integrable bound of Section 3.3. The exact limiting equation is

$$
 \partial_t U_s=pU_s+\tfrac12 U_s^2-F_s(t,0;\theta).
$$

To see this, apply the Laplace integral to (17). The transform of $f(x+h)$ is $e^{ph}\int_h^∞ e^{-py}f(y)\,dy$, whose derivative in $h$ is $p$ times that expression minus $f(h)$. Differentiate the translated terms using continuity and uniform integrability on compact time intervals. Their subtracted boundary terms add to $F_s(t,0;\theta)$ by (17) at $x=0$, and the upper time endpoint contributes $U_s^2/2$. This is the transform form of the coalescence equation of [CDDS, (1)] for each difference frequency.

## 7. Entrance data for the Fourier modes

Fix a frequency. Write $D_s=u-F_s$, $M_1h=\int_0^∞ xh(x)\,dx$ and $M_0h=\int_0^∞ h(x)\,dx$. Use constants $C_T\ge1$ in (14) and $C_{\mathrm{mark}},C_h$ in the first and second estimates of (15), respectively. All three are fixed by the initial law, independently of the scale $N$. We prove the following inequalities for **every** extracted limit, $s\ge0$, $t>0$ and $R\ge1$, with the same strictly positive $\kappa(\theta)$ given in (25).

$$
 \begin{split}
 0&\le s\,\kappa(\theta)t^b-M_1D_s(t)\le 8C_{\mathrm{mark}} s^2t^{2b},\\
 \int_{Rt}^∞ x D_s(t,x)\,dx&\le \frac{4C_h}{a}\,s t^b R^{-a}.
 \end{split}                                                    \tag{21}
$$

### 7.1. Moment orders and the remainder

Let $I_m(f)=\sum_S |S|^m\|f_S\|_2^2$ for $m=1,2$. For a set $B$ of $r\ge1$ distinct leaves, form the alternating sum $\Delta_B f$ over the $2^r$ choices of original or independently redrawn values on $B$, using the same remaining leaves throughout. Then

$$
 \sum_{S\supseteq B}\|f_S\|_2^2
  =\Big\|\prod_{i\in B}(I-E_i)f\Big\|_2^2
  =2^{-r}\mathbb E|\Delta_B f|^2 .
$$

The first identity follows from the projections in (18). For the second, conditioning on all other coordinates, the mean squared difference of two independent evaluations equals twice the conditional mean squared deviation from their mean, also for complex values. Apply this in one coordinate at a time. Differences and averages in distinct coordinates commute, giving one factor of two per coordinate.

Suppose $f=f(X_j)$ with $|f(k)|^2\le H(k)$ for a nonnegative nondecreasing function $H$. If $\Delta_B f\ne0$, then in each coordinate some edge of the cube changes the root energy, since otherwise subtracting in that direction would give zero. At the larger endpoint of that edge the corresponding path must be open. A zero input sum on it would also be zero at the smaller endpoint by monotonicity, making the two roots equal. Openness persists when any leaf increases. Thus the corner formed by the larger of the two draws in every coordinate of $B$ has **all** these paths open. Write $X^*$ for its root. Bounding each of the $2^r$ terms by $\sqrt{H(X^*)}$ gives
$|\Delta_B f|^2\le 4^r H(X^*)\mathbf{1}_{\{B\ \mathrm{open\ at\ that\ corner}\}}$.
A maximum of two independent draws has mass at $k$ equal to $\Pr(X_0=k)(\Pr(X_0\le k)+\Pr(X_0<k))\le2\Pr(X_0=k)$. The independent maxima therefore cost at most $2^r$ in expectation of this nonnegative bound, canceling the factor $2^{-r}$. Summing over $B$ counts subsets on both sides and yields

$$
 \sum_S\binom{|S|}{r}\|f_S\|_2^2
 \le 4^r\mathbb E\left[H(X_j)\binom{N_j}{r}\right].              \tag{22}
$$

Only $r=1,2$ are needed. For $H(k)=k2^k$, (22) and (15) give $I_1(f)\le4P_j\sum k h_j(k)\le4M_*P_j$, with $M_*=2g_0$. Since $m^2=m+2\binom m2$ and $4m+32\binom m2\le16m^2$ for integers $m\ge0$,

$$
 I_2(f)\le16\,\mathbb E[X_j2^{X_j}N_j^2]\le16 C_{\mathrm{mark}} P_j^2.
$$

These inequalities apply in particular to $f(k)=\sqrt{k}\,\alpha^k$ and to its cutoffs of modulus at most one. For every $j\ge0,N\ge1$, applying $0\le y-1+e^{-y}\le y^2/2$ to $y=s|S|/P_N$ in (18) gives

$$
 0\le \frac{s}{P_N}I_1(f)-\mathcal L_{z_N}(f)
          \le \frac{s^2}{2P_N^2} I_2(f).                       \tag{23}
$$

The elementary inequality follows by integrating $0\le1-e^{-v}\le v$.

For the tail set $j=\lfloor Nt\rfloor$, $K=\lceil RtN\rceil\ge1$ and take
$f(k)=\sqrt{k}\,\alpha^k\psi(k/N)$ with $0\le\psi\le1$ continuous of compact support in $(Rt,∞)$. Use $H(k)=k2^k\mathbf{1}_{\{k\ge K\}}$ in (22). Then

$$
 I_1(f)\le4P_j\sum_{k\ge K} k h_j(k)
 \le \frac{4 C_h P_j}{a}\left(\frac{j+1}{j+K}\right)^a .
$$

Indeed $k/(j+1+k)^{2+a}\le(j+1+k)^{-1-a}$ and the sum of these last powers is at most $\int_{j+K}^∞ y^{-1-a}dy$. From (23), $\mathcal L_{z_N}(f)\le s I_1(f)/P_N$. Now (20) with the cutoff and (12) give
$\int x\psi(x)^2D_s(t,x)\,dx\le(4C_h/a)s t^b(1+R)^{-a}$,
since $(j+1)/(j+K)\to1/(1+R)$. Take cutoffs converging pointwise to the indicator of the open interval, for instance piecewise linear cutoffs equal to one on $[Rt+2/m,Rt+m]$ and zero outside $[Rt+1/m,Rt+m+1]$ for integers $m\ge2$. Domination by $xu$ from (19) and the null endpoint give the second assertion of (21).

### 7.2. Transport of threshold covariances

Put $f_k=\mathbf{1}_{\{X_j>k\}}$ and

$$
 L_j(k,l)=2^{(k+l)/2}\sum_i\mathbb E[(I-E_i)f_k\,(I-E_i)f_l],
       \qquad k,l\ge0 .
$$

With all but leaf $i$ fixed, write $p_m=E_i f_m$. For $k\le l$ the conditional covariance is $p_l(1-p_k)$, between zero and $p_l(1-p_l)$. Thus $L_j$ is symmetric, nonnegative and satisfies
$L_j(k,k+d)\le\rho^d L_j(k+d,k+d)$ for $d\ge0$.

For $t_m=\Pr(X_0\ge m)$ and $d\ge0$ the one-leaf formula and its first moment are

$$
 L_0(k,k+d)=2^{k+d/2} t_{k+d+1}(1-t_{k+1}),\qquad
 m_d=\sum_{k\ge0}(k+1)L_0(k,k+d)\le\rho^d .                    \tag{24}
$$

Indeed replacing $1-t_{k+1}$ by one and writing $h=k+d+1$ bounds $m_d$ by $\rho^d\sum_{h\ge d+1}(h-d)2^{h-1}t_h$. The sum without the shift, $\sum_{h\ge1}h2^{h-1}t_h$, equals one by Tonelli, the identity $\sum_{h=1}^x h2^{h-1}=1+(x-1)2^x$, and criticality.

For a leaf in one child, condition on its sibling subtree having energy $i$. A parent threshold $k\ge0$ becomes the child threshold $k+1-i$. For $i>k+1$ the first indicator is certain, giving zero covariance. At $i=k+1$ the thresholds are $0,d$ and must be retained. The two possible affected children and the tilt ratio contribute $2\cdot 2^{k+d/2}/2^{k+1-i+d/2}=2^i$. Independence of the sibling gives

$$
 L_{j+1}(k,k+d)=\sum_{i=0}^{k+1}w_j(i)L_j(k+1-i,k+d+1-i).
$$

Consequently $\Lambda_{j,d}(k)=L_j(k,k+d)/P_j$ satisfies $\Lambda_{j+1,d}=T_j\Lambda_{j,d}$. Since $T_j$ preserves $M$ and (14) applies from $\lfloor j/2\rfloor$ to $j$,

$$
 \sum_{k\ge0}(k+1)\Lambda_{j,d}(k)=m_d,\qquad
 \sum_{k\ge0}\Lambda_{j,d}(k)\le\frac{C_T m_d}{j+1}.
$$

The second inequality at $j=0$ uses $C_T\ge1$. A further bound will control truncation in the thresholds. By (18), $I_1(f)=\sum_i\|(I-E_i)f\|_2^2$, because the component indexed by $S$ occurs once for each $i\in S$. For $m=k+d$, applying (22) with the envelope $\mathbf{1}_{\{x>m\}}$ and then (15) gives

$$
 \begin{aligned}
 \Lambda_{j,d}(k)
 &\le \rho^d\,2^m I_1(f_m)/P_j\\
 &\le 4\rho^d \sum_{h>m}2^{m-h}h_j(h)
 \le \frac{4 C_h \rho^d(j+1)^a}{(j+2+m)^{2+a}} .
 \end{aligned}
$$

Here $\sum_{h>m}2^{m-h}=1$.

### 7.3. Removing the threshold cutoff and taking the height limit

For $f(k)=\sqrt{k}\,\alpha^k$ put

$$
 a_k=2^{-k/2}(f(k+1)-f(k))
      =e^{ik\theta}(\alpha\sqrt{k+1}-\sqrt k),\qquad
 A_* =1+\sqrt2,\quad B_\rho=\sum_{d\in\mathbb Z}(1+|d|)\rho^{|d|}
      =\frac{2}{(1-\rho)^2}-1 .
$$

First truncate at $k<K$. Telescoping gives $f(\min(X_j,K))=\sum_{0\le k<K}2^{k/2}a_k f_k$, so the finite expansion for its $I_1$ is $\sum_{k,l<K}\overline{a_k}a_l L_j(k,l)$. At each fixed $j$ the truncations converge in mean square by domination of their squared moduli by $X_j2^{X_j}$, whose expectation is $g_j$. Each $I-E_i$ is bounded and there are finitely many leaves at this height. Thus the left side converges to $I_1(f(X_j))$.

For $d\ge0$, $|a_k|\le A_*\sqrt{k+1}$ and $k+1+d\le(k+1)(1+d)$ give

$$
 \sum_{k\ge0}|\overline{a_k}a_{k+d}|\Lambda_{j,d}(k)
 \le A_*^2\sqrt{1+d}\,m_d\le A_*^2\sqrt{1+d}\,\rho^d .
$$

The negative diagonal is the conjugate of its positive counterpart. This summable majorant, independent of $j,\theta$, gives the exact absolutely convergent expansion
$I_1(f(X_j))/P_j=\sum_{k,l\ge0}\overline{a_k}a_l L_j(k,l)/P_j$.

**Uniform truncation on the height scale.** The portion of this absolute series with $\max(k,l)\ge K$, on a nonnegative diagonal $d$, is bounded by

$$
 4A_*^2 C_h\sqrt{1+d}\,\rho^d (j+1)^a
 \sum_{m\ge K}(j+2+m)^{-1-a}.
$$

Indeed set $m=k+d$, use the last bound of Section 7.2 and $k+1\le j+2+m$, and enlarge the summation range. Integrating the decreasing power and adding all signed diagonals gives at most

$$
 \frac{4A_*^2 C_h B_\rho}{a}
       \left(\frac{j+1}{j+1+K}\right)^a .
$$

Thus $K=\lceil R(j+1)\rceil$ costs at most $(4A_*^2 C_h B_\rho/a)(1+R)^{-a}$ at every height. A fixed cutoff cannot be used to pass termwise to the height limit. Indeed the mass at each fixed $k,d$ tends to zero by the bound on $\sum\Lambda_{j,d}$. The next calculation retains the conserved moment before taking that limit.

**Quantitative limit on each diagonal.** Write $b_k=e^{-ik\theta}a_k$ and $c_k=(\alpha-1)\sqrt{k+1}$. Rationalizing the differences of square roots gives
$|b_k-c_k|\le1/\sqrt{k+1}$ and
$|b_{k+d}-c_k|\le(\sqrt2\,d+|d-1|)/\sqrt{k+1}\le A_*(1+d)/\sqrt{k+1}$.
Since $|b_k|,|c_k|\le A_*\sqrt{k+1}$, subtracting the products in two steps yields

$$
 \left|\overline{a_k}a_{k+d}
       -e^{id\theta}|\alpha-1|^2(k+1)\right|
 \le |b_k|\,|b_{k+d}-c_k|+|b_k-c_k|\,|c_k|
 \le 2 A_*^2(1+d).
$$

Integrating the leading term against $\Lambda_{j,d}$ gives exactly $e^{id\theta}|\alpha-1|^2m_d$. Integrating the error costs at most $2 A_*^2(1+d)C_T\rho^d/(j+1)$. Summing over signed diagonals gives

$$
 \begin{aligned}
 \kappa(\theta)&:=|\alpha-1|^2
       \sum_{d\in\mathbb Z}e^{id\theta}m_{|d|},\\
 \left|\frac{I_1(f(X_j))}{P_j}-\kappa(\theta)\right|
      &\le \frac{2 A_*^2 C_T B_\rho}{j+1}\ \longrightarrow\ 0.
 \end{aligned}                                                   \tag{25}
$$

In particular, given $\epsilon>0$, choose $R$ so that the uniform threshold error above is below $\epsilon/3$, then $D$ so that $A_*^2\sum_{|d|>D}\sqrt{1+|d|}\,\rho^{|d|}<\epsilon/3$. The finite threshold expansion with $K=\lceil R(j+1)\rceil$ and $|d|\le D$ differs from $\kappa(\theta)$ by less than $\epsilon$ once $j+1>6 A_*^2 C_T B_\rho/\epsilon$. This controls both sums while allowing the threshold mass to move with $j$.

### 7.4. Positivity and the entrance estimate

For $r\ge0$ put $Z_r=\sum_{k\ge r}\alpha^k\mathbf{1}_{\{X_0>k\}}$. Its truncations converge in mean square, since their moduli are bounded by $2^{X_0/2}/(\sqrt2-1)$ by geometric summation. Write $\operatorname{Var}Z=\mathbb E|Z-\mathbb E Z|^2$. Expanding the finite variances and then removing the cutoffs gives

$$
 \sum_{r\ge0}\operatorname{Var} Z_r
 =\sum_{k,l\ge0}(\min(k,l)+1)e^{i(l-k)\theta} L_0(k,l)
 =\sum_{d\in\mathbb Z}e^{id\theta}m_{|d|}.
$$

Each pair occurs for $0\le r\le\min(k,l)$, and the absolute sum over $r,k,l$ is $\sum_{d\in\mathbb Z}m_{|d|}\le(1+\rho)/(1-\rho)$ by (24), justifying the expansion and rearrangement. In particular $\kappa(\theta)\le A_*^2(1+\rho)/(1-\rho)$. The term $r=0$ gives the uniform lower bound

$$
 \kappa(\theta)\ge |\alpha-1|^2\operatorname{Var}Z_0
   =\operatorname{Var}(\alpha^{X_0})
   \ge \zeta_0 q_0(\sqrt2-1)^2>0 .
$$

For the last inequality write the variance as half the mean squared difference of two independent copies. When exactly one energy is zero, the modulus of the difference is at least $\sqrt2-1$.

Finally use $j=\lfloor Nt\rfloor$ in (23) with this $f$. By (25) the linear term differs from $s(P_j/P_N)\kappa(\theta)$ by at most
$2A_*^2 C_T B_\rho\,s(P_j/P_N)/(j+1)$. The quadratic upper bound is at most $8C_{\mathrm{mark}}s^2(P_j/P_N)^2$. At fixed $t>0$ the ratio tends to $t^b$ by (12), and the loss converges by (20). This proves the first assertion of (21). All constants there are independent of $t,s,\theta$ and of the extraction. In particular one may now send $t$ down to zero for fixed $s$.

## 8. Uniqueness from a first moment and overlap

Fix $s,\theta$ and let $F,G$ be two limits. We use only (17), (19), (21) and the properties of $u$. Write $w=F-G$, $K=(F+G)/2$. Subtracting (17) gives linear evolution with kernel $K$,

$$
 w(t,x)=w(r,x+t-r)+\int_r^t (K(v)*w(v))(x+t-v)\,dv,
       \qquad 0\le K\le u.                                     \tag{26}
$$

Define $\mathcal T_K(r,t)$ by this formula for arbitrary initial data. We record the details of the evolution and its moment bounds.

For $0<r<T<∞$, translations $S_h f(x)=f(x+h)$, $h\ge0$, are strongly continuous contractions on $L^1((1+x)\,dx)$ (first check continuous compactly supported functions and use density). Convolution has norm bounded by the product of norms there since $1+x+y\le(1+x)(1+y)$. The kernels are continuous in that space with bounded norms on $[r,T]$ by (19) and the marginal bound. Iterating the integral equation gives a convergent series of operators, the term with $m$ time integrals bounded by $B^m(t-r)^m/m!$ for $B$ a bound on the kernel norm. The same estimate on the iterated difference proves uniqueness among continuous solutions in that space. Each term is positive on nonnegative data and decreases if the kernel is decreased. Thus for $h\ge0$,

$$
 0\le \mathcal T_K(r,t)h\le \mathcal T_u(r,t)h.
$$

For a mild evolution $v(t)=S_{t-r}h+\int_r^t S_{t-y}J(y)\,dy$ with continuous source in the same space,

$$
 \frac{d}{dt} M_1 v(t)=-M_0 v(t)+M_1 J(t).                      \tag{27}
$$

Indeed $M_1 S_h f=\int_h^∞(x-h)f(x)\,dx$ has derivative $-M_0 S_h f$, so differentiation under the time integral is justified by bounded norms. For $J=u*v$, Fubini gives $M_1 J=M_0 u\,M_1v+M_1u\,M_0v$. By $M_1u=1$ and $M_0u=b/t$ we get

$$
 M_1\mathcal T_u(r,t)h=(t/r)^b M_1 h .                          \tag{28}
$$

In particular $B(t):=t^{-b}M_1|w(t)|$ is nonincreasing by domination. It is bounded near zero by (21), and

$$
 t^{-b}M_1 w(t)\longrightarrow0,\qquad
 t^{-b}\int_{Rt}^∞ x |w(t,x)|\,dx\le 2Cs R^{-a},           \tag{29}
$$

because $|F-G|\le D_s^F+D_s^G$ and the two coefficients in (21) agree. More precisely, in (29) one can take $C=4C_h/a$, and $t^{-b}|M_1w(t)|\le16C_{\mathrm{mark}}s^2t^b$.

**Overlap on a factor of two in time.** For $R\ge1$ there is a number $\eta_R>0$ such that for $h\ge0$,

$$
 (\mathcal T_u(1,2)h)(x)\ge\eta_R\int_0^R y h(y)\,dy
             \qquad(R\le x\le R+1)                              \tag{30}
$$

almost everywhere. Retain just the term with one convolution in the positive series. It equals

$$
 \int_1^2\int_0^{x+2-v} u(v,x+2-v-z)\, h(z+v-1)\,dz\,dv
 =\int_0^{x+1}h(y)\int_1^{1+\min(1,y)}u(v,x+1-y)\,dv\,dy .
$$

For $0\le y\le R$ the time length is at least $y/R$ and the argument of $u$ lies in $[1,R+2]$. Its strictly positive minimum on $[1,2]\times[1,R+2]$ divided by $R$ suffices. This is the reason first-moment control works even for starting positions very close to zero.

Suppose now $B(0+)=\beta>0$. For each sufficiently small $r$ set

$$
 h(x)=r^{2-b}w(r,rx),\qquad W(v,x)=r^{2-b}w(rv,rx),\quad 1\le v\le2 .
$$

By (26) the kernel for $W$ is $r^2 K(rv,rx)\le u(v,x)$ by scaling. We have $M_1|h|=B(r)$ and $M_1 h=o(1)$ by (29). Choose $R\ge1$ with $2CsR^{-a}<\beta/8$ using (29), and take $r$ small enough that each full sign moment is at least $3\beta/8$. Then both $h_+=\max(h,0)$ and $h_-=\max(-h,0)$ have first moment at least $\beta/4$ on $[0,R]$ for all sufficiently small $r$, since their full moments tend to $\beta/2$.

Let $P,Q$ be the outputs from $h_+,h_-$ at time two under the full kernel $u$, and $p,q$ their outputs for the scaled kernel of $W$. Then $0\le p\le P$, $0\le q\le Q$. Even if some transported mass has been lost,

$$
 |W(2,x)|=|p-q|\le\max(P,Q)=P+Q-\min(P,Q).
$$

By (30), $\min(P,Q)\ge\eta_R\beta/4$ throughout $[R,R+1]$ almost everywhere. Equations (28) and the scaling give

$$
 2^b B(2r)\le 2^b B(r)-(\eta_R\beta/4)\int_R^{R+1}x\,dx .
$$

Letting $r\downarrow0$ contradicts the common finite limit. Thus $B(0+)=0$, so $B$ vanishes identically. Continuity gives $F=G$ including at zero.

This proves uniqueness at every frequency. Fourier inversion now fixes every $H_d$, so the compactness argument gives full local convergence. The same proof compares any continuous profiles satisfying (17), (19) and (21) with the same coefficient and finite bounds. In particular, for $\lambda>0$, the rescaled profile $\lambda^2 F_s(\lambda t,\lambda x;\theta)$ satisfies those conditions with $s$ replaced by $s\lambda^b$, since the marginal is invariant under this scaling. Hence

$$
 F_s(t,x;\theta)=t^{-2} F_{s t^b}(1,x/t;\theta).                \tag{31}
$$

At $s=0$ the copies agree and $F_0=u$.

## 9. Survival, continuity and disappearance of the residual correlation

At height $N$, with positive minimum $k$ and signed difference $d$, undoing the tilt costs $2^{-k}\rho^{|d|}$. The rescaled contribution $N^2$ times this probability is at most $C_w2^{-k}\rho^{2|d|}$ by (7), (16), summable in both indices. For each fixed pair the scaled array tends to $H_d(1,0)$ since $(k-1)/N\to0$. Consequently

$$
 \lim_{N\to∞}N^2\Pr(X_N>0,X'_N>0)
 =\sum_{d\in\mathbb Z}\rho^{|d|} H_d(1,0).
$$

In fact for each difference the sum over the positive minimum $k$ has weight $\sum_{k\ge1}2^{-k}=1$. By (13), $N^2q_N(1-q_N)\to u(1,0)>0$ and $q_N/(1-q_N)\to0$. Fourier inversion and absolute summation therefore give the pointwise limit of the normalized correlation

$$
 C(s)=\frac1{2\pi u(1,0)}
 \int_{-\pi}^\pi \frac{1-\rho^2}{1-2\rho\cos\theta+\rho^2}
           F_s(1,0;\theta)\,d\theta.                             \tag{32}
$$

The kernel is the absolutely convergent Fourier series of $\rho^{|d|}$. In particular $C(0)=1$.

We next pass to large $s$ **after** taking the depth limit. By (18)–(19) and uniqueness the profiles decrease pointwise in $s$ and have a limit $F_∞$ for each frequency. Measurability follows by taking integer $s$, and monotonicity makes this the full limit. Pairwise comparisons suffice, with no simultaneous extraction over uncountably many parameters. For any fixed $0<r<t$ and $x\ge0$, the convolution integral in (17) has domain $r\le v\le t$, $0\le y\le x+t-v$. Both factors lie between zero and $C_w/r^2$ by (19). Dominated convergence on this finite region gives (17) pointwise, including for $x=0$. Taking the limit in (31) at each $t>0$ gives $F_∞(t,x)=t^{-2}f_∞(x/t)$, with $f_∞(x)=F_∞(1,x)$ at this frequency. Put $m=M_1 f_∞$, $a_0=M_0 f_∞$. Then $0\le m\le1$ and $m<1$. Indeed fix $s>0$ and take $t>0$ so small that $8C_{\mathrm{mark}}s t^b<\kappa(\theta)/2$, possible by §7.4. Then by (21) and monotonicity,

$$
 m=M_1 F_∞(t)\le M_1 F_s(t)\le1-\tfrac12 s\kappa(\theta)t^b<1 .
$$

The scaled functions $t^{-2} f_∞(\cdot/t)$ are continuous in $L^1((1+x)\,dx)$ for $t>0$, by approximation by continuous compactly supported functions and the local boundedness of dilation in that norm. Indeed the operator norm of this dilation is at most $\max(1,1/t)$ by substitution. The convolution source $J=F_∞*F_∞/2$ is continuous in that norm by the convolution inequality of §8. Its translated time integral is absolutely integrable in the weighted space on compact positive time intervals, so the pointwise equation agrees there with the mild equation by Fubini. Thus (27) applies. It yields

$$
 0=\frac{d}{dt}m=(m-1)a_0/t .
$$

Therefore $a_0=0$ and $f_∞=0$ almost everywhere. To include the boundary value, the convolution is then zero at every argument for each time, because the functions are locally bounded and zero almost everywhere. By (17) $F_∞(1,0)=F_∞(r,1-r)=r^{-2}f_∞((1-r)/r)$ for every $0<r<1$. Choose $y>0$ in the zero set and $r=1/(1+y)$. This gives $F_∞(1,0)=0$. Dominated convergence in (32) proves $\lim_{s\to∞}C(s)=0$.

Finally with $f=\mathbf{1}_{\{X_n>0\}}$ the nonempty components in (18), divided in squared norm by $q_n(1-q_n)$, give a probability distribution on subsets. For its cardinality $K_n$, $C_n(s)=\mathbb E e^{-s K_n/P_n}$. The single-coordinate maximum argument of (22), with the increasing bound $\mathbf{1}_{\{k>0\}}$ in place of $k2^k\mathbf{1}_{\{k\ge K\}}$, gives

$$
 I_1(f)\le4\mathbb E[N_n\,;\,X_n>0]
   =4P_n\sum_{k\ge1}2^{-k}h_n(k)\le C P_n/(n+1)^2
$$

by (15). Hence $\sup_n\mathbb E[K_n/P_n]<∞$ by (13). For each $R>0$ the probability of exceeding $R$ is at most this uniform mean bound divided by $R$. Thus the laws are tight on $[0,∞)$ and every subsequence has a weakly convergent further subsequence by the usual tightness theorem for probability measures on a closed half-line. Its limit has transform (32) by bounded continuous testing. Such a probability is unique by polynomial density applied to the image under $x\mapsto e^{-x}$. Its atom at zero is $\lim_{s\to∞}C(s)=0$. Thus it is supported on $(0,∞)$ in the sense of having full mass there. Its transform is continuous by domination and strictly between zero and one at every finite $s>0$. This proves the theorem.

## 10. Reproducible finite checks

These computations are independent checks of formulas in the argument. The arbitrary-depth conclusion follows from Sections 2–9.

For the diagnostic use the family in the README of [P], extended to the two half-integer choices. Write $a_k=k^{-b}$, $d_k=a_k-2a_{k+1}+a_{k+2}$, and $t_k=2^{1-k}d_k$ for $k\ge1$. Set $\Pr(X_0\ge k)=t_k$. In fact $d_k=\int_0^1\int_0^1 b(b+1)(k+x+y)^{-2-b}dx\,dy$ is positive and decreasing, $d_1<1$, and $2^k\Pr(X_0=k)=2d_k-d_{k+1}\sim b(b+1)k^{-2-b}$. Summation by tails gives $g_0=1+\sum d_k=2-2^{-b}$ and $\mathbb E[(X_0-1)2^{X_0}]=-1+\sum k d_k=0$, since both sums telescope and $k(a_k-a_{k+1})\to0$.

Cap at $n+1-j$ at height $j$. Any input at the cap forces the next output to reach its new cap even with a zero sibling. Therefore capping is exact for root survival in both coordinates. The zero probability remains exact at all levels. Use the uncapped identity $g_{j+1}=(g_j^2+\zeta_j^2)/2$ for $P_n$.

The standalone checker uses integers with unit $2^{-232}$. It bounds $k^{-b}$ by integer square roots, stores each capped PMF entry rounded down, and bounds the error of any event by the missing mass. It propagates intervals for $g_j,P_j$ monotonically. For $x=s/P_n$ the two successive alternating partial sums of orders 67 and 68 at $x/128\le1$ bound $\exp(-x/128)$, followed by seven outward-rounded squares. Lower bounds for $z$ and $1-z$ give a subprobability for the leaf pair. The two-dimensional convolution is an exact integer square with padded rows and digit blocks larger in radix than the squared total mass. It traps decimal rounding. At each capped merge it checks total mass before rounding the entries down. At the root let $J$ denote joint survival. For positive lower numerator the enclosing bounds used are

$$
 \frac{J_- - q_+^2}{q_+(1-q_-)}
 \le C_n(s)\le
 \frac{J_+ - q_-^2}{q_-(1-q_+)} .
$$

The grid checks use unrounded interval widths below $10^{-18}$. Here are outward display bounds of width $10^{-16}$ for $n=50$, $s=1$.

| $b$ | lower | upper |
|---|---:|---:|
| $1/2$ | 0.5535202134995550 | 0.5535202134995551 |
| $1$ | 0.6638311713091409 | 0.6638311713091410 |
| $3/2$ | 0.7464566816619292 | 0.7464566816619293 |
| $2$ | 0.8065011343278048 | 0.8065011343278049 |

### 10.1. Threshold windows and coefficient checks

The new window calculation in `verify_pc90217.py` uses a different unit $1/T=2^{-384}$. For the same four laws and $d\in\{0,1,2,7,16,33\}$ it encloses the entries $k=0,\ldots,255-j$ at every height $0\le j\le192$ of

$$
 w_j(k),\qquad H_j^d(k)=\rho^{-d}\Lambda_{j,d}(k).
$$

Here $H_j^d$ is a discrete array used only in this check. At height zero $w_0(0)=1-d_1$, $w_0(k)=2d_k-d_{k+1}$ for $k\ge1$, and $H_0^d(k)=d_{k+d+1}(1-t_{k+1})$. Integer square roots enclose $a_k$ to one unit and the signed second difference to two units on either side. Thus the initial positive $w_0(k)$ have error at most six units. All factors are nonnegative. Use the lower numerator and upper denominator for the lower endpoint of the shifted convolution $H_{j+1}^d=T_jH_j^d$, and the reverse choices for the upper endpoint. The positive part of $w_{j+1}$ uses the shifted square divided by two, and $\zeta_{j+1}=\zeta_j(\zeta_j+w_j(1))$. The scalar $g_j$ is propagated separately. Each output at $k$ needs inputs only up to $k+1$, so the shrinking windows have no unaccounted boundary terms. The polynomial products use a radix exceeding $16T^2$, with both integer input sums checked at most $4T$.

For these laws $\rho^{-d}m_d\le\sum_{r\ge1}r d_{r+d}=a_{d+1}$ by telescoping. With $m=\lfloor j/2\rfloor$, the proof of (14) gives the more direct multiplier

$$
 D_j^*=\max\big(\{1/(j-m+1)\}\cup
       \{1-\zeta_i/g_i:m\le i<j\}\big)
$$

in place of $C_T/(j+1)$. The program checks upper sums for the window moment, mass and moment below position nine against outward upper bounds for $a_{d+1}$, $D_j^*a_{d+1}$ and $8D_j^*a_{d+1}$ respectively. There are $4\cdot6\cdot193=4632$ such comparisons of triples. Floating samples of the absolute and centered coefficient inequalities in §7.3 are separate diagnostics.

### 10.2. Independent checks

The second program uses shifted powers and a perturbed mixture. Write $R_k(x)=2^{-40-2k}\lfloor 2^{40+2k}x\rfloor$. In family A take $a_k=R_k((2/(k+1))^b)$. In family B before mixing take $a_1=1$ and $a_k=R_k(k^{-b})+(-1)^k/(4096k^6)$ for $k\ge2$. Mix this law with weights $1/4,3/4$ with the critical law of masses $16/17,1/17$ at $0,3$, whose sequence is $1,10/17,4/17,0,\ldots$.

To see admissibility, each smooth unperturbed second difference is at least $3/(4(k+3)^4)$ by integrating the second derivative. So is $2d_k-d_{k+1}$ by monotonicity. Both change by at most twelve times the largest sequence error at indices at least $k$. For $k\ge2$,
$12(k+3)^4(2^{-40-2k}+1/(4096k^6))<0.03$
by evaluation at two and decrease of both terms. At one the sequence error vanishes and the same bound starting at two suffices. The unperturbed $d_1\le1-a_2\le3/4$ leaves positive mass at zero. The errors are of smaller order than $k^{-2-b}$. Telescoping still gives criticality, and taking the mixture preserves it.

At depths $3,5,6$ the code enumerates the capped bivariate law as polynomials in $z$ with exact integer numerators. It checks symmetry, marginals, endpoint laws, nonnegative normalized spectral coefficients and the two inequalities (23) for these spectra at four noise values. A separate distinguished-leaf pair shares every sibling and redraws just that leaf. Conditional on the other leaves, for $k\le l$ the probability of $X_j\le k,\widehat X_j>l$ is $p_l(1-p_k)$ in the notation of §7.2. Multiplying its expectation by $2^{k+j}$ gives $\rho^{l-k}L_j(k,l)$ by symmetry. This tests the transport including both endpoint indices and gives the derivative of the joint survival polynomial at one for $k=l=0$. For the depth-50 enclosures the independent code uses exact integer row products, with Bernoulli bounds $(1-x/M)^M\le e^{-x}\le (1+x/M)^{-M}$ for $0\le x<M=2^{144}$ and outward squaring.

For clarity the finite computations of the coefficient in (25) also include two truncations with explicit tail bounds at $\alpha=\pm1+i$. With $G=\mathbb E\alpha^{X_0}$ they use

$$
 \rho^{-d}m_d=a_{d+1}-\sum_{k\ge1} k d_{k+d}t_k,\qquad
 \kappa=2g_0-1-2\Re\frac{g_0-\overline G}{\alpha-1}
 -\sum_{r\ge0}\left|\mathbb E[(\alpha^{X_0}-\alpha^r)\mathbf{1}_{\{X_0>r\}}]\right|^2.
$$

The first identity follows from (24) by telescoping. For the second multiply the random sum in §7.4 by $\alpha-1$, expand the uncentered squares and sum over $0\le r<X_0$. The three terms use $\mathbb E[X_0 2^{X_0}]=g_0$, $\sum_{r<X_0}2^r=2^{X_0}-1$ and the geometric series for $\sum_{r<X_0}\alpha^r$. Then subtract the squared means.

Let $K=144$ and $\epsilon=\rho^K$. Since $a_{d+1}\le1$ and $t_k\le2^{-K}$ for $k>K$ (use $d_k\le1$ from $\sum k d_k=1$), truncating the first correction at $k=K$ costs at most $\epsilon^2$ per rescaled diagonal. Removing $|d|\ge K$ and summing yields total error at most $|\alpha-1|^2(8\epsilon^2+8\epsilon)$ in the first calculation. In the second calculation discarding $X_0\ge K$ changes $G$ by at most $2\epsilon$ since $g_0\le2$. Each mean with $r<K$ changes by at most $4\epsilon$ and both moduli are bounded by four. The means at $r\ge K$ have modulus at most $4\rho^r$. Thus the total error is at most $(36+32K)\epsilon$, since $|\alpha-1|\ge1$. The resulting intervals test two representations of the same coefficient. The separate floating calculation through height 128 substitutes the leading coefficient for missing moment mass and is only a diagnostic.

### 10.3. Reproduction and limits of the evidence

Run `python3 -I -B verify_pc90217.py --grid` for depths $35,40,45,50$ and noise values $1/10,1,10,100$ for the four original laws. Run `python3 -I -B two_family_threshold_crosscheck.py` for the independent comparisons, including 3,512 threshold entries. Run `sh check_lean.sh` for the ten Lean lemmas and their axiom reports. The formal diagonal lemmas take the indicated mass, moment or coefficient bounds as hypotheses. The probabilistic inputs, compactness, spectral identification, uniqueness and limiting crossover require the mathematical arguments in §§2–9.

## References

- **[P]** X. Zhang and Z. Cui, [Physics Commons proposal 2071](https://github.com/OpenRSI-Foundation/physics-commons/issues/2071), accepted as PC-90217, and [pinned resampling materials](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/1660232fb00ecf60ff0440f4e38b41d6294800f8/resample), 17 December 2026. The proposal notes motivated the two-frequency, block, string and marked-leaf arguments in §§3–5 and the comparison in (22). The proofs here require no assertion from the notes. The notes leave subsequence uniqueness and mass at zero open.
- **[K]** S. Kotani, *Krein's strings whose spectral functions are of polynomial growth*, [arXiv:1304.6786v1](https://arxiv.org/abs/1304.6786v1), [doi:10.1215/21562261-2366094](https://doi.org/10.1215/21562261-2366094), Kyoto J. Math. **53** (2013), 787–814. See §2 of the preprint, pp. 2–4, for the entrance normalization, Green identity and Theorem 1 (inverse uniqueness).
- **[D]** R. Ding, Z. He, Y. Liang, D. Wang and Y. Zheng, *Exact critical asymptotics for Derrida–Retaux recursions*, [working manuscript, pinned revision e1432b1](https://github.com/iyalice/DR_Yaglom_lean/blob/e1432b127851396b7b449823fdbffdf0ccd35247/DR_Yaglom.tex). String identification for finite tilted third moment.
- **[W]** ChatGPT, directed by I. Kortchemski, *The critical window of the Derrida–Retaux model*, [Hexagon 2612.02330v2](https://hexagonmath.org/pdf/2612.02330v2), 2026, (1.2), Corollary 1.2 and §§2–3. Its local critical window uses a finite tilted third moment.
- **[H]** *Derrida–Retaux criticality research notes*, [pinned revision 78276a4, H40–H41](https://github.com/jackelinemontalvo221-cyber/derrida-retaux-criticality/blob/78276a4f774d9b5bccebddac46a4ede821e31cb3/progress.md), 2026. Marked paths and conditioned open counts under finite tilted third moment.
- **[DR]** B. Derrida and M. Retaux, *The depinning transition in presence of disorder: a toy model*, [arXiv:1401.6919v1](https://arxiv.org/abs/1401.6919v1), 2014, (6). Shifting their variable by one at cost one gives the recursion here.
- **[DS]** B. Derrida and Z. Shi, *Results and conjectures on a toy model of depinning*, [arXiv:2005.10208v1](https://arxiv.org/abs/2005.10208v1), [doi:10.17323/1609-4514-2020-20-4-695-709](https://doi.org/10.17323/1609-4514-2020-20-4-695-709), §§7–8, 2020. Stable profiles and open-branch predictions.
- **[CDDS]** X. Chen, V. Dagard, B. Derrida and Z. Shi, *The critical behaviors and the scaling functions of a coalescence equation*, [arXiv:2001.00853v1](https://arxiv.org/abs/2001.00853v1), 2020, (1)–(2). The scalar continuum equation is prior work.
- **[HS]** Y. Hu and Z. Shi, *The free energy in the Derrida–Retaux recursive model*, [arXiv:1705.03792v3](https://arxiv.org/abs/1705.03792v3), [doi:10.1007/s10955-018-2066-1](https://doi.org/10.1007/s10955-018-2066-1), 2018. Criticality and free energy.
- **[CS]** X. Chen and Z. Shi, *The stable Derrida–Retaux system at criticality*, [arXiv:2006.06140v1](https://arxiv.org/abs/2006.06140v1), [doi:10.1007/978-3-030-60754-8_12](https://doi.org/10.1007/978-3-030-60754-8_12), Theorem 1.1. The product order in (2) for $b<2$ is already known there.
- **[CDDHLS]** X. Chen, V. Dagard, B. Derrida, Y. Hu, M. Lifshits and Z. Shi, *The Derrida–Retaux conjecture on recursive models*, [arXiv:1907.01601v3](https://arxiv.org/abs/1907.01601v3), [doi:10.1214/20-AOP1457](https://doi.org/10.1214/20-AOP1457), Proposition 5.1. Weighted conservation for open paths.
- **[CHS]** X. Chen, Y. Hu and Z. Shi, *The sustainability probability for the critical Derrida–Retaux model*, [arXiv:2108.05610v1](https://arxiv.org/abs/2108.05610v1), [doi:10.1007/s00440-021-01091-z](https://doi.org/10.1007/s00440-021-01091-z), Theorem 1.2 and §2. Pivotal vertices and survival.
- **[ACHS]** E. Aïdékon, X. Chen, Y. Hu and Z. Shi, *The decay rate of the sustainability probability of critical Derrida–Retaux systems*, [arXiv:2612.25036v1](https://arxiv.org/abs/2612.25036v1), December 2026, Theorem 1.3. Its survival bounds assume an exponential moment beyond the critical tilt.
- **[S]** Y. Shmalo, *Critical Derrida–Retaux recursions with nonuniversal survival probabilities*, [doi:10.5281/zenodo.24238463](https://doi.org/10.5281/zenodo.24238463), 2026, Theorems 1.1–1.3. Sparse examples and brackets for single-copy survival.
- **[BKS]** I. Benjamini, G. Kalai and O. Schramm, *Noise sensitivity of Boolean functions and applications to percolation*, [arXiv:math/9811157v2](https://arxiv.org/abs/math/9811157v2), [doi:10.1007/BF02698830](https://doi.org/10.1007/BF02698830), 1999. Background on noise sensitivity.

