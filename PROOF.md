# The full resampling crossover for binary critical Derrida–Retaux trees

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
 \ \longrightarrow\ C(s)\qquad(0\le s<\infty).
$$

The limit is the Laplace transform of a probability on $(0,\infty)$. In particular it is continuous, equals one at zero, belongs to $(0,1)$ at positive finite arguments and tends to zero at infinity.

Here is the main idea. Tilt by $2^{(k+l)/2}$, retain the integer difference $l-k$, and scale the common height by $n$. Fourier transformation of the difference gives a family of scalar nonnegative profiles bounded by the single-copy profile $u$. The first spatial moment of the deficit of each profile from $u$ has an explicit leading coefficient at small times. It comes from a single redraw applied to the observable $\sqrt k\,2^{k/2}e^{i\theta k}$. A cancellation estimate over successive factors of two in time makes this one coefficient sufficient for uniqueness. The large-noise limit then follows from the first-moment equation and scaling.

**Attribution.** Sections 3–5 give the single-copy and marked estimates needed below, with proofs based on the proposal's pinned notes [P], including their two-frequency argument. The block and convolution ideas are from [W], the string method from [D] and [K], and marked-leaf antecedents include [H]. We make no priority claim for those estimates. The joint scaling, identification of the frequency-dependent entrance coefficient, uniqueness and exclusion of residual correlation are the two-copy argument here. All model-specific inputs are derived below. The external inverse spectral theorem used in Section 4 is stated there with its hypotheses.

## 2. Exact recursion and the domain of the tilt

Use a fixed keep probability $z$ throughout a given tree. With $G_j(v)=\mathbb E v^{X_j}$, put $\Phi_j(u,v)=\mathbb E[u^{X_j}v^{X'_j}]$, using $0^0=1$. Then

$$
 \Phi_0(u,v)=zG_0(uv)+(1-z)G_0(u)G_0(v).
$$

For $m\ge0$, $u\,u^{(m-1)^+}=u^m+(u-1)0^m$. Multiply the identities for the two sums of child energies and use independence between child pairs. This gives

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

There is **no finite expansion around $(2,2)$** for $z>0$. A particular kept leaf of value $k$ forces each root to have energy at least $k-j$. Thus for real $u,v>1$ with $uv>2$ the expectation diverges by the given tail. At $(2,2)$ the formal four-square formula has infinite sides. The useful boundary is

$$
 u=\sqrt2\,e^{-i\theta},\qquad v=\sqrt2\,e^{i\theta}.
$$

Cauchy–Schwarz bounds the absolute moment there by $g_j$. We will use the positive-interior coefficients of (1), with an optional additional Laplace weight on the scaled height.

## 3. Single-copy estimates and a compactness lemma

Use $w_j(k)=2^k\Pr(X_j=k)$, $\zeta_j=w_j(0)$, $a=b/2$, and $L(x)=1$ for $b<2$, $L(x)=\log(e+x)$ for $b=2$. Constants in estimates may depend on the initial law. Throughout, $\asymp$ means upper and lower bounds by positive constant multiples.

### 3.1. Product bounds

We prove

$$
 P_j\asymp (j+1)^b/L(j+1),\qquad g_j-1\asymp (j+1)^{-1}.       \tag{2}
$$

The single-variable recursion is $uG_{j+1}(u)=G_j(u)^2+(u-1)\zeta_j^2$. The first tilted moment stays finite by the sum bound on the parent and independence. Set
$H_j(v)=(1+v)G_j(2/(1+v))$. Then

$$
 2H_{j+1}=H_j^2+(1-v^2)\zeta_j^2.
$$

Thus $H_j'(0+)=0$ propagates, so $\sum k w_j(k)=g_j$ and $\sum_{k\ge2}(k-1)w_j(k)=\zeta_j$. In particular $1\le g_j\le 2$ since $w_j(1)\le2(1-\zeta_j)$ and $\sum_{k\ge2}w_j(k)\le\zeta_j$. Unbounded support and positive zero mass persist, so $g_j>1$ and $0<q_j<1$.

For $v>0$ set $D_j(v)=(H_j(v)-g_j)/v^2$. By the zero derivative,

$$
 D_j(v)=\sum_{k\ge2}w_j(k)B_k(v),\qquad
 B_k(v)=\frac{(1+v)^{1-k}-1+(k-1)v}{v^2}
 = k(k-1)\int_0^1(1-r)(1+vr)^{-k-1}dr.
$$

Here and below constants in $O_p$ may depend on a fixed transform parameter $p$. The function $D_j$ decreases and $vD_j(v)$ increases to $\zeta_j$ by the convexity of each numerator and its slope at infinity. Also

$$
 D_{j+1}=g_jD_j+\tfrac12(v^2D_j^2-\zeta_j^2).                 \tag{3}
$$

For $0<v\le1$ and $k\ge2$,

$$
 B_k(v)\le\min(k^2,k/v),\qquad B_k(v)-B_k(2v)\asymp\min(vk^3,k/v).
$$

For $kv\le1$ use the mean value theorem under the integral, restricting to $1/4\le r\le1/2$ for the lower bound. For $kv\ge1$ the upper bound is immediate. On $1/(4kv)\le r\le1/(2kv)$ the difference of the two powers is at least $(k+1)vr(1+2vr)^{-k-2}\ge e^{-2}/4$, giving the lower bound.

Put $E_j(v)=D_j(v)-D_j(2v)$. Cauchy–Schwarz gives $D_j(v)^2\le2\sum_{k\ge2}w_j(k) B_k(v)^2/k\le C E_j(v)/v$. Subtraction in (3) and monotonicity of $vD_j(v)$ give

$$
 (g_j-Cv)E_j(v)\le E_{j+1}(v)\le g_j E_j(v).
$$

Splitting the initial sum at $1/v$ gives $E_0(v)\asymp v^{b-1}L(1/v)$ at zero, since the lower range contributes order $v\sum_{k\le1/v}k^{1-b}$ and the upper range order $v^{b-1}$. At $v=\epsilon/n$ for sufficiently small fixed $\epsilon$, $1/v\ge E_n(v)\ge(1-Cv)^nP_nE_0(v)$. This proves the product upper bound. For $R\ge2$ the other inequality yields

$$
 \sum_{k\ge R} k w_j(k)\le C E_j(1/R)/R\le C P_j L(R)/R^b.    \tag{4}
$$

If $P_n<\eta n^b/L(n)$, take $R=\delta n$ with $\delta>0$ fixed small and then $\eta>0$ sufficiently small. For large $n$, (4) gives $\sum_{1\le k<R} k w_j(k)\ge1/2$ for every $j\le n$. Hence $g_j-1=\sum_{k>0}(1-2^{-k})w_j(k)\ge1/(4\delta n)$ and $P_n/P_{\lfloor n/2\rfloor}\ge\exp(1/(16\delta))$. Choose $\delta$ so this is greater than 16. The ratio of $n^b/L(n)$ to its value at $\lfloor n/2\rfloor$ is at most 9 for $n\ge2$, proving the lower bound by induction with a sufficiently small constant.

Taking $R=K(j+1)$ in (4) with $K$ large now gives the lower bound for $g_j-1$ by the same first-moment argument (the ratio of the logarithms is $O(1+\log K)$). For $v_j=g_j-1$, the recursion gives $v_{j+1}\le v_j+v_j^2/2$, hence $v_{n-i}\ge(1/v_n+i/2)^{-1}$. Summing for $1\le i\le\lfloor n/2\rfloor$ gives a lower bound growing without bound if $nv_n$ is unbounded, by integral comparison. Yet the sum is at most $2\log(P_n/P_{\lfloor n/2\rfloor})=O(1)$. This proves (2).

### 3.2. Local upper bound

Let $w_j^+$ be $w_j$ restricted to strictly positive integers, extended by zero elsewhere, with mass $W_j\le2(g_j-1)$. For $k\ge1$,

$$
 w_{j+1}^+(k)=\zeta_j w_j^+(k+1)+\tfrac12(w_j^+*w_j^+)(k+1).
$$

First, for $r<n$ translate along the drift by setting $f_j(i)=w_j^+(i-j+r)$, $r\le j\le n$. Then
$f_{j+1}(i)\le f_j(i)+(f_j*f_j)(i+j-r)/2$ on all integers. The envelope $B(i)=\max_{r\le j\le n} f_j(i)$ has mass at most $W_r+\sum_{j\ge r} W_j^2/2\le C/(r+1)$ by summing those increments. At fixed $i$ the arguments $i+j-r$ are distinct. Bounding the convolution by $B*B$ and summing gives

$$
 w_n(k)\le w_r(n+k-r)+C/(r+1)^2,\qquad k\ge1.                 \tag{5}
$$

We claim, for $d=n+k$ and $k\ge1$,

$$
 w_n(k)\le M e^{A n/d}P_n L(d)d^{-2-b}.                         \tag{6}
$$

Choose $A\ge2$ first. When $n/d\le1/A$, apply induction at $j=n-1$ to the larger input $k+1-i$ of the convolution, $i\le(k+1)/2$, using symmetry to cancel $1/2$. Relative to $M e^{A j/d}P_j L(d)d^{-2-b}$ the bound on that input is at most
$(1-i/d)^{-2-b}\exp((Aj/d)i/(d-i))\le1+C_0i/d$
by bounded derivative on $[0,1/2]$, with $C_0$ independent of $A$. Including the zero input, the bound is thus multiplied by at most $g_j(1+C_0/d)$, using $\sum i w_j(i)=g_j$. Take $A\ge C_0$.

In the remaining region $n<d<An$, (2) implies $P_r/P_n\le C((r+1)/(n+1))^a$ for $r\le n$, absorbing the possible log ratio into a power. Choose $r=\lfloor\epsilon n\rfloor$ with $\epsilon$ small so this ratio is at most $1/2$ for large $n$. Use (5) and induction at $r$ with the same $d$. The remainder fits by increasing $M$, since $P_n L(d)d^{-2-b}\ge c_A/n^2$. Finitely many small $n$ in this region and the initial tail are covered by the same choice. Consequently

$$
 w_j(k)\le C\frac{(j+1)^a}{(j+k)^{2+a}}\quad(k\ge1),
 \qquad q_j=O((j+1)^{-2}),                                     \tag{7}
$$

where in (6) one uses $L(d)/L(j+1)\le C(d/(j+1))^{b-a}$.

### 3.3. Compactness along the diagonal

Here is a common argument in dimensions one and two. Let $B_j$ be arrays supported on strictly positive coordinates, extended by zero, with $m(k)=\min_i k_i$. Write $S B(k)=B(k+\mathbf1)$ on this orthant and zero outside. Assume

$$
 |B_j(k)|\le C(j+1)^a/(j+m(k))^{2+a},\quad
 \|B_j\|_1\le C/(j+1),\quad
 \sum_{m(k)=1}|B_j(k)|\le C/(j+1)^2,
$$

$$
 B_{j+1}=SB_j+\tfrac12 SV_j+e_j,\qquad V_j=B_j*B_j,\qquad
 \|e_j\|_\infty\le C/(j+1)^4.                                  \tag{8}
$$

When these hypotheses hold uniformly over another parameter, so do the estimates below. Then $\|V_j\|_\infty\le C/(j+1)^3$ and $\|B_{j+1}-SB_j\|_\infty\le C/(j+1)^3$. Furthermore

$$
 V_{j+1}(k)=V_j(k+2\mathbf1)+Q_j(k),\quad
 |Q_j(k)|\le C/(j+1)^4\quad(m(k)\ge1).
$$

Indeed replacing $B_{j+1}$ by $SB_j$ costs the supremum error times the sum of their masses. The convolution of the shifted arrays misses terms with an input on $m=1$, costing at most twice its absolute mass times $\|B_j\|_\infty$.

Iteration from $r$ to $n$ gives $B_r(k+(n-r)\mathbf1)$ plus half the sum of $V_j(k+(n-j)\mathbf1)$ for $r\le j<n$, with error $O((r+1)^{-3})$. The forward difference of that sum in direction $\mathbf1$ telescopes to

$$
 V_n(k)-V_r(k+(n-r)\mathbf1)-\sum_{j=r}^{n-1}Q_j(k+(n-j-1)\mathbf1).
$$

It is $O((r+1)^{-3})$. Thus for integer $h\ge0$,

$$
 |B_n(k+h\mathbf1)-B_n(k)|\le C\left(
 \frac{(r+1)^a}{(n+m(k))^{2+a}}+\frac{h+1}{(r+1)^3}\right).
$$

For $h<n$ take $r=\lfloor n((h+1)/n)^{1/(3+a)}\rfloor$, allowing $r=n$. This gives a modulus $C((h+1)/n)^{a/(3+a)}$ after multiplication by $n^2$. The one-step shift estimate iterated $h$ times adds at most $Ch/n$ to this modulus for time changes. These estimates give local uniform subsequential convergence of $N^2B_{\lfloor Nt\rfloor}(k)$ on $t>0,x\ge0$ with $m(k)=1+\lfloor Nx\rfloor$ and each fixed coordinate difference, by interpolation and Arzelà–Ascoli. The step functions have the same limits. Countably many differences can be handled by diagonal extraction.

For $B_j=w_j^+$, (7) gives (8), with $e_j=(\zeta_j-1)Sw_j^+$. Denote any resulting limit by $u(t,x)$. With $*$ now convolution on $[0,\infty)$ at the same time, iteration of (8) from $\lfloor Nr\rfloor$ to $\lfloor Nt\rfloor$ gives

$$
 u(t,x)=u(r,x+t-r)+\tfrac12\int_r^t(u*u)(v,x+t-v)\,dv,\quad 0<r<t. \tag{9}
$$

Indeed the scaled convolutions $N^3 V_j$ are Riemann sums on bounded height intervals and the accumulated scaled error is $O_r(1/N)$. By (7),

$$
 0\le u(t,x)\le Ct^a/(t+x)^{2+a},\qquad \int_0^\infty x u(t,x)\,dx=1,
 \qquad N(g_{\lfloor Nt\rfloor}-1)\longrightarrow A(t)=\int_0^\infty u(t,x)\,dx .
$$

The tails in both Riemann sums are uniformly integrable on compact positive time intervals, and $Nq_{\lfloor Nt\rfloor}\to0$. Along a further subsequence $Y_N(t)=N^b/(L(N)P_{\lfloor Nt\rfloor})$ converges locally uniformly to $Y(t)\asymp t^{-b}$ by (2) and summing $\log g_j$ from time one (in either direction). In particular $Y'=-AY$.

## 4. Identifying the marginal limit

We give the argument to avoid relying on conjectured heavy-tail local limits or a finite cubic moment. Let

$$
 Z(t,p)=\int_0^\infty(e^{-px}-1+px)u(t,x)\,dx,\qquad p>0.
$$

Then $0<Z\le p$, and $D_{\lfloor Nt\rfloor}(p/N)/N\to Z(t,p)/p^2$ locally uniformly in positive time. Indeed $N(H_j(p/N)-g_j)=p g_j+(1+p/N)N\sum_{k>0}w_j(k)((1+p/N)^{-k}-1)$. Taking Riemann sums in (3) between positive times yields

$$
 Z_t=AZ+(Z^2-p^2)/2.                                           \tag{10}
$$

For $p,q>0$, define $K(p,q)$ for $b<2$ by

$$
 c\int_0^\infty
 \left(\frac{e^{-px}-1+px}{p^2}-\frac{e^{-qx}-1+qx}{q^2}\right)x^{-2-b}\,dx,
$$

and set $K(p,q)=c(q-p)/6$ for $b=2$. Then

$$
 \frac{N^{b-1}}{L(N)}(D_0(p/N)-D_0(q/N))\longrightarrow K(p,q).
$$

For $b<2$ this follows by scaling $k/N=x$ in $B_k/N^2$. The unscaled kernel difference is bounded by $C_{p,q}\min(k^3/N,kN)$ by its integral and linear bounds. Thus the two ends of the Riemann sums are controlled by $x^{1-b}$ and $x^{-1-b}$. For $b=2$ the contribution of $k>N$ before normalization is $O(1/N)$. On $2\le k\le N$ the difference is
$(q-p)k(k-1)(k+1)/(6N)+O_{p,q}(k^4/N^2)$ by Taylor's formula in the integral. The summed error is $O(1/N)$ and the weighted cubic sum is asymptotic to $c\log N$.

For $0\le j\le N$, running (3) backwards gives

$$
 D_j(p/N)\le P_j\left(\frac{N}{pP_N}+\tfrac12\sum_{i=j}^{N-1} P_{i+1}^{-1}\right).
$$

By (2) this is $O_p((j+1)^b N^{1-b})$ for $b<1$, $O_p((j+1)(1+\log((N+1)/(j+1))))$ for $b=1$, and $O_p(j+1)$ for $b>1$ (sum over dyadic blocks, the possible log ratio being at most linear in the block number). Put $\gamma=b,1/2,1$ in the three respective cases. Then
$D_j(p/N)/N\le C_p((j+1)/N)^\gamma$, $2\gamma\ge b$, and $Z(t,p)=O_p(t^\gamma)$ at zero. Subtract (3) at $p/N,q/N$, divide by $P_{j+1}$ and telescope. After multiplication by $N^{b-1}/L(N)$ the deviation from the initial difference is bounded for $n=\lfloor Nt\rfloor\le N$ by

$$
 C_{p,q}\frac{N^{b-1}}{L(N)}
 \sum_{j<n}\frac{((j+1)/N)^{2\gamma}}{P_{j+1}}
 \le\frac{C'_{p,q}}N\sum_{j<n}((j+1)/N)^{2\gamma-b}
 \le C''_{p,q}t^{1+2\gamma-b}.
$$

The $\zeta_j^2$ terms cancel. The expression at level $n$ is exactly
$Y_N(t)(D_n(p/N)-D_n(q/N))/N$.
First pass to the extracted limit at fixed $t$ and then send $t$ to zero. This gives

$$
 \lim_{t\downarrow0}Y(t)\left(Z(t,p)/p^2-Z(t,q)/q^2\right)=K(p,q). \tag{11}
$$

**String theorem used.** We use the following published results of Kotani [K, pp. 2–4, (1.1), (2.1)–(2.4), Theorem 1]. For a nonzero nondecreasing right-continuous string $M$ on the real line with $M(-\infty)=0$, possible infinite right endpoint value, $\int_{-\infty}^{a_0}(1+\xi^2)\,dM<\infty$ for an interior $a_0$, and infinite total mass, the spectral measure $\sigma$ is unique. Let $\ell=\sup\{\xi:M(\xi)<\infty\}$. For $\lambda<0$ write $\varphi(\xi)=1-\lambda\int_{-\infty}^\xi(\xi-y)\varphi(y)\,dM(y)$ for the entrance solution and $f(\xi)=\varphi(\xi)\int_\xi^\ell\varphi(y)^{-2}\,dy$. Then

$$
 h(\lambda)=\lim_{\xi\to-\infty}(\xi+f(\xi))=
 c_*+\int_0^\infty\left(\frac1{v-\lambda}-\frac{v}{1+v^2}\right)d\sigma(v).
$$

Strings with identical spectral measures agree up to translation. The square-integrability condition just stated implies the weaker entrance condition of that uniqueness theorem.

To apply this result put

$$
 \xi(t)=\int_1^t Y(v)\,dv,\qquad M(\xi(t))=\int_0^t\frac{dv}{Y(v)} .
$$

On the range $(\ell_-,\ell)$ the density is $Y(t)^{-2}$. Extend by zero to the left and infinity to the right if the corresponding endpoint is finite. The total mass is infinite since $Y(t)\asymp t^{-b}$. Near zero $|\xi(t)|\le C(1+|\log t|+t^{1-b})$, so the required integral is finite by $dM=dt/Y(t)$ and $b\le2$.

For $\lambda=-p^2/4$ set

$$
 R(t,p)=\exp\!\left(-\tfrac12\int_0^t Z(v,p)\,dv\right),\qquad
 f_p(\xi(t))=2Y(t) Z(t,p)R(t,p)/p^2 .
$$

Using (10) gives $f_p'=-R$ and $f_p''=-\lambda M'f_p$ in the string coordinate. Also $f_p\to0$ at the right since $Y\to0$ and $Z\le p$. Extend linearly with slope $-1$ at a finite left endpoint, where the value exists by bounded slope. The entrance solution is positive, nondecreasing and tends to one on the left by its integral equation (successive nonnegative iterations there are bounded by the exponential of $|\lambda|\int_{-\infty}^\xi(\xi-y)dM(y)$, using ordered integration). Thus $\varphi'=O(M)$ there. Since $f_p=O(1+|\xi|)$ on the left and $(1+|\xi|)M(\xi)\to0$, the Wronskian (constant since both functions solve the same equation without a first derivative term and both derivatives match across any finite left endpoint) $f_p\varphi'-f_p'\varphi$ equals one. Integrating $(f_p/\varphi)'=-1/\varphi^2$ up to $\ell$ identifies $f_p=f$.

Near $t=0$, $1-R=O_p(t^{1+\gamma})$, so $YZ(R-1)=O_p(t^{1+2\gamma-b})=o(1)$. Equation (11) therefore gives
$h(-p^2/4)-h(-q^2/4)=2K(p,q)$, including for a finite left endpoint since $\xi+f_p$ is then constant to its left. For $z>0$, $z\ne1$, these values fix

$$
 \frac{h(-z)-h(-1)}{1-z}=\int_0^\infty \frac{d\sigma(v)}{(v+1)(v+z)} .
$$

The integral at $z=2$ implies finiteness of $d\sigma/(1+v)^2$. Expanding near $z=1$ gives every moment of the pushforward of this finite measure by $v\mapsto1/(1+v)$, determining it by polynomial density on $[0,1]$. Thus $\sigma$ is fixed.

Translation of the string leaves $Y$ unchanged since $t=\int_{\ell_-}^{\xi(t)}\sqrt{M'(y)}\,dy$ and $Y(t)=1/\sqrt{M'(\xi(t))}$ on the positive continuous density interval. Hence $A=-Y'/Y$ is unique. The right solution and $f_p'=-R$ recover $Z=-2\partial_t\log R$. Laplace uniqueness and continuity now determine $u$ since its transform is $U=Z-p+A$. This proves convergence along the full sequence.

Rescaling $N$ to $\lfloor hN\rfloor$ for fixed $h>0$ in the definitions, using slow variation of $L$ and the local moduli, yields $Y(ht)=h^{-b}Y(t)$ and $u(ht,hx)=h^{-2}u(t,x)$. Thus for $d=Y(1)>0$,

$$
 P_n\sim n^b/(dL(n)),\qquad A(t)=b/t,\qquad
 \frac{P_{\lfloor nt\rfloor}}{P_n}\longrightarrow t^b.           \tag{12}
$$

The equation for $U$ from (10) is $U_t=pU+U^2/2+A'-A^2/2$. Integrate on any compact positive time interval and let $p\to\infty$. Then $U\to0$ and $pU\to u(t,0)$ uniformly by continuity and (7). It follows that

$$
 u(t,0)=\frac{b(b+2)}{2t^2},\qquad
 n^2 q_n\longrightarrow u(1,0)                                 \tag{13}
$$

by geometric domination in the sum over positive energies. Moreover $u(t,x)>0$ everywhere. At time one positivity holds on an initial interval by continuity. If it holds on $[0,R_0)$ then at each $0<x<2R_0$ use (9) near $v=1$ with the two convolution inputs close to $x/2$. This extends positivity to $[0,2R_0)$, and iteration and scaling finish the claim.

## 5. Two bounds on open leaves

Call a leaf open if the sum at every merge on its path is at least one, allowing equality. Let $N_j$ count such leaves, with $N_0=1$. Define for arrays on $k\ge0$

$$
 T_j h(k)=(h*w_j)(k+1)/g_j,\quad
 M(h)=\sum_{k\ge0}(k+1)h(k),\quad V(h)=\sum_{k\ge0}h(k).
$$

Here $w_j$ includes zero and $M$ now denotes a moment. On nonnegative inputs $T_j$ preserves $M$ and decreases $V$ weakly. Indeed it takes a particle at $k+1$ to $k+J_j$ with $J_j$ distributed as $w_j/g_j$, killing at zero. The mean increment is zero and killing loses zero first moment. Use independent increments. For $m=\lfloor n/2\rfloor$,

$$
 V(T_{n-1}\cdots T_m h)\le C M(h)/(n+1).                        \tag{14}
$$

Starting at $k+1\le n-m$, survival requires at least one positive jump variable among the first $k+1$ steps, each with probability $O(1/(n+1))$ by (2). For higher starts use the trivial bound.

We need

$$
 \mathbb E[(X_j+1)2^{X_j}N_j^2]\le C P_j^2,\qquad
 h_j(k):=\frac{2^k}{P_j}\mathbb E[N_j\,;\,X_j=k]
 \le C\frac{(j+1)^a}{(j+1+k)^{2+a}} .                           \tag{15}
$$

Indeed $h_0=w_0$ and $h_{j+1}=T_j h_j$ by adding open counts when the input sum is positive. Hence $M(h_j)=M(w_0)$ and $V(h_j)\le C/(j+1)$ by (14). For $l_j(k)=2^k\mathbb E[\binom{N_j}2\,;\,X_j=k]/P_j^2$ the same split gives

$$
 l_{j+1}=g_j^{-1}T_j l_j+(h_j*h_j)(\,\cdot+1)/(2g_j^2).
$$

The last term has $M$ at most $M(h_j)V(h_j)$ by distributing the sum of the two indices. Since $1/g_j\le1-c'/(j+1)$ by (2), induction gives bounded $M(l_j)$. The identity $N_j^2=2\binom{N_j}2+N_j$ proves the first bound.

For the pointwise bound induct with constant $B$ and $d=j+2+k$ at step $j+1$. In $T_j$ the inputs with jump $i\le d/2$ contribute at most $B(j+1)^a d^{-2-a}(1+C_0/d)$ by $(1-i/d)^{-2-a}\le1+C_0i/d$ and $\mathbb E J_j=1$. For $i>d/2$ use (7) and $V(h_j)$, giving at most $C_1(j+1)^{a-1}d^{-2-a}$. Since $(1+1/(j+1))^a\ge1+(2^a-1)/(j+1)$, this closes for $d\ge D(j+1)$ with $D,B$ large. For $n=j+1$ and $d<Dn$, (7) and $V(h_i)$ show
$h_{i+1}(k)\le h_i(k+1)+C/(i+1)^3$ by separating the zero jump. Iterate from $m=\lfloor n/2\rfloor$ to get $h_n(k)\le h_m(k+n-m)+C/(n+1)^2$. The first term uses at most $(2/3)^a$ of the inductive bound, the denominator being unchanged. Increase $B$ to absorb the rest and cover $h_0$. This proves (15).

## 6. Two copies and their Fourier modes

Fix $s\ge0$. For each scale $N$ use keep probability $z_N=e^{-s/P_N}$ at **all** heights $j$, also for $j>N$. Dependence on $s,N$ is suppressed in the arrays. Set $\rho=2^{-1/2}$ and

$$
 B_j(k,l)=2^{(k+l)/2}\Pr(X_j=k,X'_j=l),\quad k,l\ge1 ,
$$

extending by zero. The marginal at the larger coordinate gives the essential uniform bound

$$
 B_j(k,l)\le \rho^{|k-l|} w_j(\max(k,l)).                         \tag{16}
$$

The same bound holds for the tilted weights $A_j$ on the two axes excluding the origin. Thus $\|A_j\|_1=O((j+1)^{-2})$, $\|B_j\|_1=O((j+1)^{-1})$ and (7) gives the other size bounds of Section 3.3. The joint origin mass $\pi_j$ satisfies $1-\pi_j\le2q_j$. For positive output coordinates both input sums are at least two. Consequently

$$
 B_{j+1}=\pi_j S B_j+\tfrac12 S(B_j*B_j)+S(A_j*B_j)+\tfrac12 S(A_j*A_j).
$$

Here the factor $1/2$ is the cost of decreasing both coordinates by one in the tilt. The terms besides $SB_j+\tfrac12 S(B_j*B_j)$ are $O((j+1)^{-4})$ in supremum norm by (7), (16) and the axis mass bound. Thus (8) applies.

Take an arbitrary subsequence and extract locally uniform limits $H_d(t,x)$ of $N^2B_j(k,l)$ for $j=\lfloor Nt\rfloor$, $\min(k,l)=1+\lfloor Nx\rfloor$, $l-k=d\in\mathbb Z$. They obey

$$
 H_{-d}=H_d,\qquad 0\le H_d(t,x)\le \rho^{|d|}u(t,x).
$$

Write

$$
 F_s(t,x;\theta)=\sum_{d\in\mathbb Z}e^{i d\theta}H_d(t,x),\qquad -\pi\le\theta\le\pi.
$$

For now $F_s$ may depend on the extracted subsequence. It is real and continuous. At each frequency it satisfies

$$
 F_s(t,x)=F_s(r,x+t-r)+\tfrac12\int_r^t (F_s*F_s)(v,x+t-v)\,dv,\qquad 0<r<t. \tag{17}
$$

To check the convolution passage, fix output difference $d$ and partition the inputs by differences $e,d-e$. Writing $p$ for the first coordinate of the first input, the two inputs have the form $(p,p+e)$ and $(k-p,l-p-e)$ at output $(k,l)$ of the convolution. For fixed $e,d$, positivity changes the endpoints of the sum $0\le p\le k$ by bounded amounts and each minimum differs from its first coordinate by a bounded amount. The scaled sum $N^3$ times this part tends to $(H_e*H_{d-e})(t,x)$ by local uniformity. On compact positive time and bounded height intervals it is bounded by $C\rho^{|e|+|d-e|}$ by (16), as there are $O(N)$ terms. This also handles the extra unit shifts in (8). Iteration as in (9) and absolutely convergent Fourier summation give (17).

### 6.1. Positivity from the noise operator

For any complex square-integrable function $f$ of the leaves let $E_i$ average leaf $i$. The projections
$\prod_{i\in S}(I-E_i)\prod_{i\notin S}E_i$ are orthogonal with sum the identity, by commutation and idempotence. Write $f_S$ for their outputs. For a noisy copy $f'$ with keep $z$ the conditional expectation operator is $\prod_i(zI+(1-z)E_i)$. Thus

$$
 \mathbb E[\overline f f']=\sum_S z^{|S|}\|f_S\|_2^2,\qquad
 \mathcal L_z(f):=\mathbb E|f|^2-\mathbb E[\overline f f']
             =\sum_S(1-z^{|S|})\|f_S\|_2^2 .                  \tag{18}
$$

Apply this at height $j=\lfloor Nt\rfloor$ to $f=\alpha^{X_j}\psi(X_j/N)$, with $\alpha=\sqrt2 e^{i\theta}$ and $\psi$ real continuous of compact support inside $(0,\infty)$. Multiplying by $N$, the first expression converges to $\int\psi^2 F_s(t,x)\,dx$, and $N\mathbb E|f|^2\to\int\psi^2 u(t,x)\,dx$. Indeed for each fixed difference the two arguments of $\psi$ coalesce, and (16) sums the remaining differences uniformly. Thus

$$
 0\le F_s(t,x;\theta)\le u(t,x)                                \tag{19}
$$

pointwise including $x=0$ by continuity. For two noise parameters taken along the same subsequence, $F_s$ is decreasing in $s$ in the sense of these tests by (18) and hence pointwise by continuity. This comparison applies to any two parameters after uniqueness.

We also use $f=\sqrt{X_j}\,\alpha^{X_j}$. In this case

$$
 \lim_{N\to\infty}\mathcal L_{z_N}(f)=
       \int_0^\infty x\big(u(t,x)-F_s(t,x;\theta)\big)\,dx .     \tag{20}
$$

No multiplier $N$ is used here. The axes give zero. At fixed difference the weight $\sqrt{kl}/N$ tends to $x$, and the sum of the absolute weighted terms for difference $d$ is bounded by $\rho^{|d|}\sum_m m w_j(m)\le2\rho^{|d|}$. The part with $\max(k,l)>RN$ is uniformly small as $R\to\infty$ by (7). These observations justify the full Riemann sum.

### 6.2. The generating function at the finite tilt

For clarity, let $p\ge0$ and put

$$
 u_N=\sqrt2 e^{-i\theta-p/(2N)},\qquad v_N=\sqrt2 e^{i\theta-p/(2N)},\qquad
 j=\lfloor Nt\rfloor.
$$

Along the same extraction,

$$
 N\big(\Phi_j(u_N,v_N)-1\big)\longrightarrow
 U_s(t,p;\theta)=\int_0^\infty e^{-px} F_s(t,x;\theta)\,dx.
$$

Indeed the origin correction and axes have size $O_t(N^{-2})$ before multiplication by $N$. In the interior the exponential is $e^{-p(k+l)/(2N)}$, so (16), (7) and the local limits give the integral, with tails controlled by the integrable bound of Section 3.3. The exact limiting equation is

$$
 \partial_t U_s=pU_s+\tfrac12 U_s^2-F_s(t,0;\theta).
$$

To see this, apply the Laplace integral to (17). The transform of $f(x+h)$ is $e^{ph}\int_h^\infty e^{-py}f(y)\,dy$, whose derivative in $h$ is $p$ times that expression minus $f(h)$. Differentiate the translated terms using continuity and uniform integrability on compact time intervals. Their subtracted boundary terms add to $F_s(t,0;\theta)$ by (17) at $x=0$, and the upper time endpoint contributes $U_s^2/2$. This is the transform form of the coalescence equation of [CDDS, (1)] for each difference frequency.

## 7. Entrance data for the Fourier modes

Let $D_s=u-F_s$ and write $M_1 h=\int_0^\infty x h(x)\,dx$, $M_0 h=\int_0^\infty h(x)\,dx$. We prove for each frequency that

$$
 \begin{split}
 M_1 D_s(t)&=s\,\kappa(\theta)t^b+O(s^2t^{2b}),\qquad \kappa(\theta)>0,\\
 \int_{Rt}^\infty xD_s(t,x)\,dx&\le C s t^b R^{-a}\qquad(R\ge1).
 \end{split}                                                    \tag{21}
$$

The constants are uniform in the extraction. The common leading coefficient will force uniqueness.

### 7.1. Controlling the quadratic remainder

Put $I_m(f)=\sum_S |S|^m\|f_S\|_2^2$ for $m=1,2$. For any set $B$ of $r$ leaves, take the alternating difference $\Delta_B$ over their original and independently redrawn values, holding all other leaves fixed. Then

$$
 \sum_{S\supset B}\|f_S\|_2^2
  =\Big\|\prod_{i\in B}(I-E_i)f\Big\|_2^2
  =2^{-r}\mathbb E|\Delta_B f|^2 .
$$

The last equality follows successively from twice the conditional variance being the mean squared difference of two independent samples, also for complex functions.

For $f=f(X_j)$ a nonzero mixed difference requires, for **each** coordinate in $B$, some edge in its direction changing the root energy. At the higher endpoint its path must be open, since a zero input sum there would persist at the lower endpoint, erasing the change. By monotonicity all these paths are open at the corner of coordinatewise maxima. Denote the root there by $X^*$. For $|f(k)|^2\le k2^k\mathbf1_{k\ge K}$, the squared difference is bounded by $4^r X^* 2^{X^*}\mathbf1_{X^*\ge K}$ times the indicator of these open paths. A maximum of two draws assigns mass at most twice the original mass to each value. Independence and summation over $B$ now give

$$
 \sum_S\binom{|S|}r\|f_S\|_2^2
 \le 4^r\mathbb E\left[X_j2^{X_j}\mathbf1_{X_j\ge K}\binom{N_j}r\right]. \tag{22}
$$

In particular $I_2(\sqrt{X_j}\alpha^{X_j})\le C P_j^2$ by (15) with $r=1,2$. Since $0\le y-1+e^{-y}\le y^2/2$ for $y\ge0$,

$$
 0\le \frac{s}{P_N}I_1(f)-\mathcal L_{z_N}(f)
          \le \frac{s^2}{2P_N^2} I_2(f).                       \tag{23}
$$

For the tail in (21), multiply $\sqrt{X_j}\alpha^{X_j}$ by $\psi(X_j/N)$ with $0\le\psi\le1$ continuous of compact support in $(Rt,\infty)$. By (22) with $r=1$,

$$
 I_1(f)\le4P_j\sum_{k\ge RtN} k h_j(k)\le C P_j R^{-a}
$$

for $j=\lfloor Nt\rfloor$ large by (15). Pass to the limit as in (20) with the additional factor $\psi^2$, using (23) and (12), and exhaust the open interval. This proves the second assertion in (21).

### 7.2. Exact linear term by threshold covariances

Write $f_k=\mathbf1_{\{X_j>k\}}$ and introduce the nonnegative symmetric array

$$
 L_j(k,l)=2^{(k+l)/2}\sum_i\mathbb E[(I-E_i)f_k\,(I-E_i)f_l],
       \qquad k,l\ge0 .
$$

The entries are nonnegative by conditional covariance of nested events. Put $t_m=\Pr(X_0\ge m)$ for positive integer $m$. For $d\ge0$,

$$
 L_0(k,k+d)=2^{k+d/2} t_{k+d+1}(1-t_{k+1}),\qquad
 m_d=\sum_{k\ge0}(k+1)L_0(k,k+d)\le C\rho^d .                   \tag{24}
$$

The bound follows from $t_m\le C2^{-m}m^{-2-b}$. At a merge, if the unaffected sibling has energy $i>k+1$ the first indicator is constant. Otherwise both thresholds become $k+1-i,k+d+1-i$. Both choices of the affected child contribute equally. In the ratio of tilt weights this gives $2\cdot 2^{k+d/2}/2^{k+1-i+d/2}=2^i$. Thus exactly

$$
 L_{j+1}(k,k+d)=\sum_{i=0}^{k+1}w_j(i)L_j(k+1-i,k+d+1-i).
$$

It follows that the sequence in $k$ given by $L_j(k,k+d)/P_j$ evolves by $T_j$. Its $M$ is $m_d$ and its $V$ is at most $C m_d/(j+1)$ by (14), including small $j$ by increasing $C$.

In particular the exact first moment on a fixed difference survives the shift and killing. For $f(k)=\sqrt k\,\alpha^k$, set

$$
 a_k=2^{-k/2}(f(k+1)-f(k))
      =e^{ik\theta}(\alpha\sqrt{k+1}-\sqrt k).
$$

Orthogonality gives $I_1(f(X_j))=\sum_i\|(I-E_i)f(X_j)\|_2^2$ since a component indexed by $S$ occurs once for every $i\in S$. Expand $f(X_j)=\sum_{k\ge0}2^{k/2}a_k f_k$. This gives

$$
 I_1(f(X_j))=\sum_{k,l\ge0}\overline{a_k}a_l L_j(k,l).
$$

For justification, truncating the threshold sum at $k<K$ gives $f(\min(X_j,K))$, converging in $L^2$ by domination by $X_j2^{X_j}$ for the squared modulus. There are finitely many leaves at each fixed $j$. The double sum divided by $P_j$ is absolutely bounded on each difference $d\ge0$ by $C\sqrt{1+d}\,m_d$ since $|a_k|\le C\sqrt{k+1}$, and similarly at negative differences. For each fixed $d$,

$$
 \frac{\overline{a_k}a_{k+d}}{k+1}\longrightarrow
           e^{id\theta}|\alpha-1|^2.
$$

The normalized $M$ mass on every bounded set of indices tends to zero by the $V$ bound. Therefore

$$
 \lim_{j\to\infty} I_1(f(X_j))/P_j
   =\kappa(\theta):=|\alpha-1|^2
       \sum_{d\in\mathbb Z}e^{id\theta}m_{|d|}.                   \tag{25}
$$

To see strict positivity, the sum after the prefactor equals

$$
 \sum_{r\ge0}\operatorname{Var}\left(\sum_{k\ge r}\alpha^k
        \mathbf1_{\{X_0>k\}}\right).
$$

Here complex variance is the centered squared $L^2$ norm. Expanding gives $\min(k,l)+1$ copies of the tilted threshold covariance with phase $e^{i(l-k)\theta}$, exactly (24). The series expansion is justified by $\sum_d m_{|d|}<\infty$ and $L^2$ convergence of each truncated geometric sum, bounded in modulus by $C2^{X_0/2}$. For $r=0$ the variable is zero at zero, which has positive mass by criticality and the tail, and nonzero at every positive value since $|\alpha|>1$. This proves strict positivity. Now (20), (23), (25) and $P_j/P_N\to t^b$ prove the first assertion of (21).

## 8. Uniqueness from a first moment and overlap

Fix $s,\theta$ and let $F,G$ be two limits. We use only (17), (19), (21) and the properties of $u$. Write $w=F-G$, $K=(F+G)/2$. Subtracting (17) gives linear evolution with kernel $K$,

$$
 w(t,x)=w(r,x+t-r)+\int_r^t (K(v)*w(v))(x+t-v)\,dv,
       \qquad 0\le K\le u.                                     \tag{26}
$$

Define $\mathcal T_K(r,t)$ by this formula for arbitrary initial data. We record the details of the evolution and its moment bounds.

For $0<r<T<\infty$, translations $S_h f(x)=f(x+h)$, $h\ge0$, are strongly continuous contractions on $L^1((1+x)\,dx)$ (first check continuous compactly supported functions and use density). Convolution has norm bounded by the product of norms there since $1+x+y\le(1+x)(1+y)$. The kernels are continuous in that space with bounded norms on $[r,T]$ by (19) and the marginal bound. Iterating the integral equation gives a convergent series of operators, the term with $m$ time integrals bounded by $B^m(t-r)^m/m!$ for $B$ a bound on the kernel norm. The same estimate on the iterated difference proves uniqueness among continuous solutions in that space. Each term is positive on nonnegative data and decreases if the kernel is decreased. Thus for $h\ge0$,

$$
 0\le \mathcal T_K(r,t)h\le \mathcal T_u(r,t)h.
$$

For a mild evolution $v(t)=S_{t-r}h+\int_r^t S_{t-y}J(y)\,dy$ with continuous source in the same space,

$$
 \frac{d}{dt} M_1 v(t)=-M_0 v(t)+M_1 J(t).                      \tag{27}
$$

Indeed $M_1 S_h f=\int_h^\infty(x-h)f(x)\,dx$ has derivative $-M_0 S_h f$, so differentiation under the time integral is justified by bounded norms. For $J=u*v$, Fubini gives $M_1 J=M_0 u\,M_1v+M_1u\,M_0v$. By $M_1u=1$ and $M_0u=b/t$ we get

$$
 M_1\mathcal T_u(r,t)h=(t/r)^b M_1 h .                          \tag{28}
$$

In particular $B(t):=t^{-b}M_1|w(t)|$ is nonincreasing by domination. It is bounded near zero by (21), and

$$
 t^{-b}M_1 w(t)\longrightarrow0,\qquad
 t^{-b}\int_{Rt}^\infty x |w(t,x)|\,dx\le 2Cs R^{-a},           \tag{29}
$$

because $|F-G|\le D_s^F+D_s^G$ and the two coefficients in (21) agree.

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

By (26) the kernel for $W$ is $r^2 K(rv,rx)\le u(v,x)$ by scaling. We have $M_1|h|=B(r)$ and $M_1 h=o(1)$ by (29). Choose $R$ fixed large using the second part of (29). Then both $h_+=\max(h,0)$ and $h_-=\max(-h,0)$ have first moment at least $\beta/4$ on $[0,R]$ for all sufficiently small $r$, since their full moments tend to $\beta/2$.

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

By (7), (16) and dominated summation at height $N$,

$$
 \lim_{N\to\infty}N^2\Pr(X_N>0,X'_N>0)
 =\sum_{d\in\mathbb Z}\rho^{|d|} H_d(1,0).
$$

In fact for each difference the sum over the positive minimum $k$ has weight $\sum_{k\ge1}2^{-k}=1$. From (13) the pointwise limit of $C_N$ is

$$
 C(s)=\frac1{2\pi u(1,0)}
 \int_{-\pi}^\pi \frac{1-\rho^2}{1-2\rho\cos\theta+\rho^2}
           F_s(1,0;\theta)\,d\theta.                             \tag{32}
$$

The kernel is the absolutely convergent Fourier series of $\rho^{|d|}$. In particular $C(0)=1$.

We next pass to large $s$ **after** taking the depth limit. By (18)–(19) and uniqueness the profiles decrease pointwise in $s$ and have a limit $F_\infty$ for each frequency. The limit is measurable, bounded by $u$, satisfies (17) by dominated convergence on compact positive time intervals, and by (31) has form $t^{-2}f_\infty(x/t)$. Put $m=M_1 f_\infty$, $a_0=M_0 f_\infty$. Then $0\le m\le1$ and $m<1$ since for any fixed $s>0$, (21) and $\kappa(\theta)>0$ give $M_1 F_s(t)<1$ at some small $t$, and $M_1 F_\infty(t)=m$.

The scaled functions $t^{-2} f_\infty(\cdot/t)$ are continuous in $L^1((1+x)\,dx)$ for $t>0$, by approximation by continuous compactly supported functions and the local boundedness of dilation in that norm. Thus (27) applies to (17) with $J=F_\infty*F_\infty/2$. It yields

$$
 0=\frac{d}{dt}m=(m-1)a_0/t .
$$

Therefore $a_0=0$ and $f_\infty=0$ almost everywhere. To include the boundary value, the convolution is then zero at every argument for each time, because the functions are locally bounded and zero almost everywhere. By (17) $F_\infty(1,0)=F_\infty(r,1-r)=r^{-2}f_\infty((1-r)/r)$ for every $0<r<1$. Choosing an argument in the full-measure zero set gives $F_\infty(1,0)=0$. Dominated convergence in (32) proves $\lim_{s\to\infty}C(s)=0$.

Finally with $f=\mathbf1_{\{X_n>0\}}$ the nonempty components in (18), divided in squared norm by $q_n(1-q_n)$, give a probability distribution on subsets. For its cardinality $K_n$, $C_n(s)=\mathbb E e^{-s K_n/P_n}$. The single-coordinate maximum argument of (22), with the increasing bound $\mathbf1_{\{k>0\}}$ in place of $k2^k\mathbf1_{\{k\ge K\}}$, gives

$$
 I_1(f)\le4\mathbb E[N_n\,;\,X_n>0]
   =4P_n\sum_{k\ge1}2^{-k}h_n(k)\le C P_n/(n+1)^2
$$

by (15). Hence $\sup_n\mathbb E[K_n/P_n]<\infty$ by (13). These laws are tight by Markov's inequality, and any weak subsequential limit on $[0,\infty)$ has transform (32) by bounded continuous testing. Such a probability is unique by polynomial density applied to the image under $x\mapsto e^{-x}$. Its atom at zero is $\lim_{s\to\infty}C(s)=0$. Thus it is supported on $(0,\infty)$ in the sense of having full mass there. Its transform is continuous by domination and strictly between zero and one at every finite $s>0$. This proves the theorem.

## 10. Reproducible finite checks

These computations are independent checks of formulas in the argument. The arbitrary-depth conclusion follows from Sections 2–9.

For the diagnostic use the family in the README of [P], extended to the two half-integer choices. Write $a_k=k^{-b}$, $d_k=a_k-2a_{k+1}+a_{k+2}$, and $t_k=2^{1-k}d_k$ for $k\ge1$. Set $\Pr(X_0\ge k)=t_k$. In fact $d_k=\int_0^1\int_0^1 b(b+1)(k+x+y)^{-2-b}dx\,dy$ is positive and decreasing, $d_1<1$, and $2^k\Pr(X_0=k)=2d_k-d_{k+1}\sim b(b+1)k^{-2-b}$. Summation by tails gives $g_0=1+\sum d_k=2-2^{-b}$ and $\mathbb E[(X_0-1)2^{X_0}]=-1+\sum k d_k=0$, since both sums telescope and $k(a_k-a_{k+1})\to0$.

Cap at $n+1-j$ at height $j$. Any input at the cap forces the next output to reach its new cap even with a zero sibling. Therefore capping is exact for root survival in both coordinates. The zero probability remains exact at all levels. Use the uncapped identity $g_{j+1}=(g_j^2+\zeta_j^2)/2$ for $P_n$.

The standalone checker uses integers with unit $2^{-232}$. It bounds $k^{-b}$ by integer square roots, stores each capped PMF entry rounded down, and bounds the error of any event by the missing mass. It propagates intervals for $g_j,P_j$ monotonically. For $x=s/P_n$ the two successive alternating partial sums of orders 67 and 68 at $x/128\le1$ bound $\exp(-x/128)$, followed by seven outward-rounded squares. Lower bounds for $z$ and $1-z$ give a subprobability for the leaf pair. The two-dimensional convolution is an exact integer square with padded rows and digit blocks larger in radix than the squared total mass. It traps decimal rounding. After each capped merge it rounds down and checks total mass before rounding. At the root let $J$ denote joint survival. For positive lower numerator the enclosing bounds used are

$$
 \frac{J_- - q_+^2}{q_+(1-q_-)}
 \le C_n(s)\le
 \frac{J_+ - q_-^2}{q_-(1-q_+)} .
$$

For example, at $n=50$ and $s=1$ the certified intervals are

| $b$ | lower | upper |
|---|---:|---:|
| $1/2$ | 0.5535202134995550 | 0.5535202134995551 |
| $1$ | 0.6638311713091409 | 0.6638311713091410 |
| $3/2$ | 0.7464566816619292 | 0.7464566816619293 |
| $2$ | 0.8065011343278048 | 0.8065011343278049 |

Run `python3 -B verify_pc90217.py --grid` for all four depths $35,40,45,50$ and all four parameters $1/10,1,10,100$, and `sh check_lean.sh` for the Lean 4.35.0 verification of `PC90217.lean` (proving the countable complex PGF identity under absolute convergence, the critical weighted transport identity, and the overlap, dyadic-loss, and stationary-mass lemmas under standard axioms only). `two_family_threshold_crosscheck.py` independently verifies 3,512 exact threshold covariance checks and depth-50 outward-rounded enclosures across two additional initial-law families.

## References

- **[P]** X. Zhang and Z. Cui, [Physics Commons proposal 2071](https://github.com/OpenRSI-Foundation/physics-commons/issues/2071), accepted as PC-90217, and [pinned resampling materials](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/1660232fb00ecf60ff0440f4e38b41d6294800f8/resample), 17 December 2026. The product, local, entrance and identification arguments of Sections 3–4 are adapted from these notes. The open-leaf and noise notes supply the methods of Section 5, (18), and the mixed-difference comparison underlying (22). The notes leave subsequence uniqueness and mass at zero open.
- **[K]** S. Kotani, *Krein's strings whose spectral functions are of polynomial growth*, [arXiv:1304.6786v1](https://arxiv.org/abs/1304.6786v1), [doi:10.1215/21562261-2366094](https://doi.org/10.1215/21562261-2366094), 2013. The representation and inverse theorem used in Section 4 are on pp. 2–4 of the preprint.
- **[D]** R. Ding, Z. He, Y. Liang, D. Wang and Y. Zheng, *Exact critical asymptotics for Derrida–Retaux recursions*, [working manuscript, pinned revision e1432b1](https://github.com/iyalice/DR_Yaglom_lean/blob/e1432b127851396b7b449823fdbffdf0ccd35247/DR_Yaglom.tex). String identification for finite tilted third moment.
- **[W]** I. Kortchemski, *The critical window of the Derrida–Retaux model*, [Hexagon 2612.02330v2](https://hexagonmath.org/pdf/2612.02330v2), 2026, (1.2), Corollary 1.2 and §§2–3. Its local critical window uses a finite tilted third moment.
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

