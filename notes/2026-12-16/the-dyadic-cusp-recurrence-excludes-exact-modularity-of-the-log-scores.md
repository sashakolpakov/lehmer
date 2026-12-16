# The dyadic cusp recurrence excludes exact modularity of the log scores

The normalized cusp coefficients of the dyadic log-score series satisfy

~~~math
             4D_r-D_{r+1}=3(2g_{r-1}-g_r),\qquad r\ge1.                 \tag{1}
~~~

They cannot be eventually periodic. On any finite-index modular group the corresponding cusp coefficients of a weight-two modular form are eventually periodic. This rules out exact classical modularity for this series, whether the degree-ten benchmark wins or a first drop occurs. Its approximation by forms of increasing level still distinguishes the two possibilities.

## The score measured by the cusps

For a nontorsion algebraic unit with minimal polynomial $P$, let $P^{[m]}$ have the $m$th powers of its roots, with multiplicities. Write $M(P)$ for its Mahler measure and $\|P\|_1$ for the sum of its absolute coefficients. Set

~~~math
 G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1,\qquad
 w_j=64\cdot2^j,\qquad g_j=\ln G_{w_j},\qquad h=\inf_P\ln M(P).
~~~

Use $q=e^{2\pi iz}$ and $\sigma_1(u)=\sum_{d\mid u}d$. The completion of the dyadic coefficients, its Eisenstein summand, and its normalized cusp coefficients are

~~~math
 F(z)=\sum_{j\ge0}g_j E(2^jz),\qquad
 E(z)=\sum_{u\ge1,\ u\text{ odd}}\sigma_1(u)q^u,\qquad
 D_r=-24\cdot4^r\lim_{y\downarrow0}y^2F(2^{-r}+iy).
~~~

The coefficient of $F$ at $q^{2^j}$ is exactly $g_j$. Each summand $E(2^jz)$ has weight two and level $2^{j+2}$. To recover (1), use $24E(z)=-E_2(z)+3E_2(2z)-2E_2(4z)$, with $E_2$ normalized to have constant term one. Its transformation law gives

~~~math
 64\lim_{y\downarrow0} y^2 E(2^j(2^{-r}+iy))
    =4^{-j}\big(\mathbf1_{j\ge r}-\mathbf1_{j=r-1}\big).
~~~

Indeed at a reduced rational $a/c$ the leading radial coefficient of $E_2(dz)$ is $-\gcd(c,d)^2/(cd)^2$. The limit may be taken term by term. Testing any fixed polynomial gives $g_j=O(2^j)$, and $\sup_{x\in\mathbb R,y>0}y^2|E(x+iy)|$ is finite. For this last bound, positivity puts the maximum at $x=0$ for each $y$, where $E(iy)$ is $O(y^{-2})$ by the displayed Eisenstein identity at the cusp zero and decays exponentially as $y\to\infty$. Consequently

~~~math
 D_r=\frac38\left(4g_{r-1}-\sum_{k\ge0}4^{-k}g_{r+k}\right)
     =\frac34\sum_{k\ge0}4^{-k}(2g_{r-1+k}-g_{r+k}).
~~~

Subtracting one consecutive weighted sum from four times its predecessor gives (1). [Eisenstein transformation law, Zagier](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf) · [Cusp calculation for the dyadic completion](a-quasimodular-limit-for-the-actual-dyadic-scores.md#a-cusp-bound-that-would-exclude-the-first-drop)

## Why the arithmetic cusp data cannot repeat

For a winner of degree $d$ at width $w_j$, the product $P^{[w_j]}(T)P^{[w_j]}(-T)=\pm P^{[2w_j]}(T^2)$ gives $G_{2w_j}\le 2^{-d}G_{w_j}^2$. Thus

~~~math
                    u_j=2g_j-g_{j+1}\ge d\ln2>0.                       \tag{2}
~~~

In particular every $D_r$ is strictly positive. Each polynomial also satisfies

~~~math
 m\ln M(P)+d\ln2
 \le\ln\big(2^d\|P^{[m]}\|_1\big)
 \le m\ln M(P)+2d\ln2 .
~~~

The lower bound uses $M(P^{[m]})\le\|P^{[m]}\|_1$. The upper bound follows by multiplying the one-norms of its linear factors. Testing each fixed polynomial and taking the infimum gives $g_j/w_j\to h$.

Suppose $D_r$ eventually repeats with period $t\ge1$. Equation (1) gives the same property for $u_j$. Boundedness in (2) bounds all late winning degrees. The measures of their polynomials are uniformly bounded by the score inequalities, and bounded degree and measure bound each integral coefficient. One polynomial therefore wins along a subsequence and has log measure $h$. In particular $e^h>1$ by Kronecker's theorem. Moreover $e^h$ is an algebraic unit. The measure of a monic unit polynomial is the product of its roots outside the unit circle, with one overall sign chosen to account for negative real roots. Each factor is an algebraic unit.

On the periodic tail put $\delta_j=g_{j+t}-g_j$. The equality $u_{j+t}=u_j$ gives $\delta_{j+1}=2\delta_j$. Therefore $\delta_j/w_j$ is constant on this tail. Its limit is $(2^t-1)h$, so

~~~math
           (e^h)^{w_j(2^t-1)}=\frac{G_{w_{j+t}}}{G_{w_j}}.
~~~

The left side is an algebraic unit exceeding one. The right side is rational, and the only rational algebraic units are $1$ and $-1$. This proves the claimed nonperiodicity.

## Cusp behavior at every finite index

Suppose a scalar modular form $f$ of integral weight $k$, meromorphic on the upper half-plane and at all cusps, agreed with $F$ up to an additive constant. A finite-order character can be removed by passage to its kernel. With $c=2^r$ put

~~~math
 V=\begin{pmatrix}1&0\\1&1\end{pmatrix},\qquad
 \gamma_r=V^c,\qquad z=1/c+iy,\qquad
 \gamma_r^{-1}z=-1/c+i/(c^2y).
~~~

For the weight-$k$ slash action the factor relating $f(z)$ to $(f|_k\gamma_r)(\gamma_r^{-1}z)$ is $(i/(cy))^k$. A pole in the local Fourier expansion of $f|_k\gamma_r$ would give exponential growth. A zero constant term in a holomorphic local expansion would give exponential decay after multiplication by any fixed power of $y$. Since $y^2 f(1/c+iy)$ has a finite, nonzero limit, the expansion must have a nonzero constant term $a_r$, and $k=2$. In that case

~~~math
                   -c^2\lim_{y\downarrow0}y^2 f(1/c+iy)=a_r .
~~~

The functions $f|_2\gamma_r$ depend only on the cosets $\Gamma V^{2^r}$. There exists $s\ge1$ with $V^s\in\Gamma$ by finite index. Thus these cosets depend only on $2^r$ modulo $s$, an eventually periodic sequence. Their constant terms $a_r=D_r/24$ must inherit this periodicity. The arithmetic argument excludes it. This proves the obstruction for meromorphic modular forms of every integral weight and every finite-index subgroup. [Modular forms and cusp expansions, Milne, Chapter I.4](https://www.jmilne.org/math/CourseNotes/MF.pdf#page=49)

The same cusp argument excludes pure weight-two holomorphic quasimodular forms on a congruence subgroup. Each is $f_2+bE_2$ for a holomorphic modular form $f_2$ and a constant $b$. At each $1/c$ the leading normalized radial coefficient of $E_2$ is $-c^2\lim y^2E_2(1/c+iy)=1$. Adding it changes the normalized cusp sequence by a constant, preserving eventual periodicity. [Weight-two quasimodular decomposition](https://doc.sagemath.org/html/en/reference/modfrm/sage/modular/quasimodform/ring.html)

## How close increasing levels come

For $N=2^{J+2}$ measure distance to $M_2(\Gamma_0(N))$ in the norm $\|f\|_*=\sup_{x\in\mathbb R,y>0}y^2|f(x+iy)|$, and denote this distance by $d_N(f)$. Let $\tau$ be the measure of the degree-ten benchmark $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. The series centered at its growth rate is

~~~math
 R(z)=\sum_{j\ge0}(g_j-w_j\ln\tau-15\ln2) E(2^jz).
~~~

Truncation through $j=J$ is an optimal approximant to $R$ at this level. The exact asymptotic is $N d_N(R)\to4(\ln\tau-h)$. If the benchmark always wins on the grid, the bound sharpens to $d_N(R)\le5\ln2/(12N^2)$. Hence an independent $o(1/N)$ bound even along an unbounded subsequence would establish benchmark optimality. The nonperiodicity proved here holds in both cases and leaves this approximation bound open. [Exact best approximation and change of exponent](a-quasimodular-limit-for-the-actual-dyadic-scores.md#the-exact-best-approximant-and-the-change-of-exponent)

## Relative approximation at the actual score scale

The same cusp coefficient $D_{J+1}$ measures the error on the **whole upper half-plane** when the series is normalized by its own score. Let $U(\sum b_nq^n)=\sum b_{2n}q^n$ and put

~~~math
 L(z)=\frac{E_2(2z)-E_2(z)}{24},\qquad
 a_J=\frac{g_J}{w_J},\qquad
 e_J=\left\|L-\frac{U^J F}{g_J}\right\|_* .
~~~

Then

~~~math
 96g_J e_J=D_{J+1},\qquad
 \sum_{J\ge0}e_J<\infty\ \Longleftrightarrow\ h>0,\qquad
 e_J=O(2^{-J})\ \Longleftrightarrow\ h\text{ is attained}.             \tag{3}
~~~

Unconditionally, $\sum_{0\le j<J}e_j=O(\ln(2+J))$. In particular $U^jF/g_j$ converges in the indicated norm to the same nonzero quasimodular function $L$ along a set of indices of natural density one. This holds even in the event $h=0$.

To prove these claims, first use the disjoint Fourier supports of the dilates of $E$. They give $U^J F=\sum_{k\ge0}g_{J+k}E(2^kz)$, and comparing odd-part divisor sums gives $L=\sum_{k\ge0}2^k E(2^kz)$. From (2), $a_J$ decreases to $h$. All weights in the difference defining $e_J$ are consequently nonnegative. The exact norm $\|E\|_*=1/64$ is approached at $z=iy$ as $y\downarrow0$, by the Jacobi theta identity and inversion. The dilates approach their norms at this same cusp. Hence

~~~math
 s_J:=64e_J=\sum_{k\ge1}2^{-k}(1-a_{J+k}/a_J).
~~~

Multiplying by $g_J$ gives $\sum_{k\ge1}4^{-k}(2^kg_J-g_{J+k})$. Use $2^kg_J-g_{J+k}=\sum_{i=0}^{k-1}2^{k-1-i}u_{J+i}$. The coefficient of $u_{J+i}$ in the resulting sum is $4^{-i}/2$, so $g_Js_J=2D_{J+1}/3$. This proves the first identity in (3). [Exact theta norm at cusp zero](a-quasimodular-limit-for-the-actual-dyadic-scores.md#a-limit-on-the-whole-upper-half-plane)

Write $t_J=1-a_{J+1}/a_J$. All $t_J$ lie in $[0,1)$. The product of $1-t_i$ over $J\le i<J+k$ equals $a_{J+k}/a_J$. Hence

~~~math
                t_J\le s_J\le\sum_{i\ge0}2^{-i}t_{J+i}.
~~~

The lower bound follows from monotonicity and $\sum_{k\ge1}2^{-k}=1$. The upper bound sums $1-\prod (1-t_i)\le\sum t_i$ against the geometric weights. Thus $\sum e_J$ is finite exactly when $\sum t_J$ is finite, or equivalently when $\lim a_J/a_0=\prod_{i\ge0}(1-t_i)>0$. For a finite prefix, summing the upper bound yields

~~~math
      \sum_{j<J}s_j\le2\sum_{j<J}t_j+2
             \le 2\ln(a_0/a_J)+2 .
~~~

Here the omitted geometric tail costs at most two because $t_i\le1$. The degree-height bound gives $a_J\gg(\ln J/J)^3$ for large $J$, yielding the asserted logarithmic bound. For example, outside a density-zero set one even has $e_j\le 2j^{-1/2}$ eventually. Indeed on $2^k\le j<2^{k+1}$ the bound on the sum makes the number of exceptions to $e_j\le 2^{-k/2}$ at most $O((k+1)2^{k/2})$. The union of these exceptions has density zero. [Lower bound for the normalized log score](the-dyadic-local-factor-of-the-unthresholded-score-series.md#why-the-dyadic-coefficients-detect-the-singularity)

If $e_J=O(2^{-J})$, its summability gives $h>0$. Also $t_J=O(2^{-J})$, so $a_J-h=\sum_{i\ge J}a_i t_i=O(2^{-J})$. The lower score inequality now gives bounded winning degrees, and the subsequence argument above proves attainment. Conversely a polynomial of degree $d$ attaining $h$ gives $0\le a_J-h\le 2d\ln2/w_J$. Since $a_J\ge h>0$, the expression for $s_J$ gives $e_J=O(2^{-J})$.

For the specific benchmark, $96g_J e_J\le30\ln2$ at every dyadic index if it always wins. A first drop implies $96g_J e_J\ge56\ln2$ at every sufficiently late index. In the first case the degree-ten score bounds give $u_J\le30\ln2$. In the second, persistence and the degree census give winning degree at least $56$ on the tail, hence $u_J\ge56\ln2$ there. The $D_{J+1}$ formula is a weighted mean with total weight one. Proving $\liminf_J 96g_J e_J<56\ln2$ would therefore exclude a first drop. The unconditional mean estimate allows both outcomes. [First-drop persistence and degree census](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)
