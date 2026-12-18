# Rotated self-resultants and the small prime divisors of angular frequencies

The primitive twists of one polynomial give simultaneous information on the **frequency indices** carrying its angular energy. At a cutoff just above the one forced by small measure, nearly all the energy must occur at indices with many distinct small prime divisors. More generally, any event on the set of small prime divisors has energy share at most twice its ordinary integer density, up to a vanishing error. At the same cutoff, two coprime powers cannot both lose much more than half of the energy.

Let $Q$ be the minimal polynomial of a nontorsion algebraic unit of degree $d$. Assume that no ratio of distinct roots is a root of unity. Write $H=\ln M(Q)$ and use the folded moments
~~~math
 x_i=\begin{cases}
 \alpha_i& |\alpha_i|\le1,
 \\ 1/\overline{\alpha_i}&|\alpha_i|>1,
 \end{cases}
 \qquad s_n=\sum_{i=1}^d\overline{x_i}^{\,n}
~~~
of the roots $\alpha_i$. Fix $0<\eta\le1/3$. For small $H$ take
~~~math
 K=\lceil d H^{1/3-\eta}\rceil,\qquad
 L=\ln\ln(1/H),\qquad Y=H^{-\eta/(200L)}.
~~~
For an integer $n$ put $`D_Y(n)=\{p\le Y:p\text{ prime},\ p\mid n\}`$. The comparison law $\mathbb P_0$ takes each prime $p\le Y$ independently with probability $1/p$. This is the exact law of $D_Y$ on a uniform residue modulo the product of these primes.

## Two consequences at the cutoff

For **any** family $\mathcal B$ of subsets of the primes up to $Y$ with $\mathbb P_0(\mathcal B)\le1/4$,
~~~math
 \boxed{\displaystyle
 \sum_{\substack{1\le n\lt K\\ D_Y(n)\notin\mathcal B}}
               \frac{|s_n|^2}{n}\gg d H^{-1/3}.}                       \tag{1}
~~~
The family can depend on $Q$. In particular, for every fixed $\epsilon>0$, (1) holds with just the terms satisfying
~~~math
             (1-\epsilon)L\le |D_Y(n)|\le(1+\epsilon)L.
~~~
This removes, among others, all frequencies supported on boundedly many primes. It also removes arbitrary exceptional sets of divisor patterns of small density.

There is a separate conclusion at the powers of the same unit. Fix an integer $J\ge2$ and $0<\beta<\eta/J$. Among **any pairwise coprime** integers $2\le m\le H^{-\beta}$, at most $J-1$ can fail
~~~math
 \boxed{\displaystyle
       \sum_{1\le j\lt K/m}\frac{|s_{mj}|^2}{j}
              \ \ge\ (1-1/J-o(1))\,d\mathcal A
              \ \gg\ dH^{-1/3},}                                      \tag{2}
~~~
where $\mathcal A$ is the original weighted energy per degree defined below. The $o(1)$ is uniform as $H\to0$. With $J=2$ and $K=d$ this leaves at most one exceptional prime up to $H^{-1/6+\epsilon}$ for any fixed $0<\epsilon<1/6$. The left side measures the powered polynomial at its own indices below $K/m$. The lower bound retains the original $H^{-1/3}$ even for growing $m$, while the individual small-measure estimate would use $(mH)^{-1/3}$.

## A finite Fourier minorant with nonnegative coefficients

For any integer $K\ge2$ set
~~~math
 w_n=n\int_0^1 \frac{r^{n-1}-r^{2K-n-1}}{(1+r^K)^2}\,dr
                         \quad (1\le n\lt K).
~~~
We have $(1-n/K)/4\le w_n\le1$ by bounding the denominator and integrating. For every complex $z$ in the closed unit disk,
~~~math
        -\ln|1-z|\ge-\frac{\ln2}{K}
                    +\mathop{\rm Re}\sum_{n=1}^{K-1} w_n z^n/n .        \tag{3}
~~~
For the proof on the circle use the Poisson kernel
$P_r(t)=(1-r^2)/|1-re^{it}|^2$. The polynomial
~~~math
 T_r(t)=P_r(t)\left(1-\frac{2r^K(1+\cos Kt)}{(1+r^K)^2}\right)
~~~
is at most $P_r(t)$. Multiplication of the Fourier series gives coefficients
$(r^{|n|}-r^{2K-|n|})/(1+r^K)^2$ for $|n|<K$ and zero otherwise. Integrate $T_r-1\le P_r-1$ against $dr/(2r)$ from zero to one. The constant term on the left is
$`-\int_0^1r^{K-1}/(1+r^K)\,dr=-(\ln2)/K`$, and the right side is $-\ln|1-e^{it}|$. Poisson extension gives (3) in the open disk.

Write
~~~math
 a_n=\frac{w_n|s_n|^2}{dn},\qquad
 \mathcal A=\sum_{1\le n\lt K}a_n,\qquad
 \mathcal A_m=m\sum_{\substack{1\le n\lt K\\m\mid n}}a_n,\qquad
 \delta=2H+\frac{d\ln2}{K}.
~~~
At our choice of $K$, the [angular cutoff estimate (10)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree) and the bound on $w_n$ give
~~~math
             \mathcal A\gg H^{-1/3},\qquad
             \delta/\mathcal A\ll H^\eta.                              \tag{4}
~~~
Indeed, $K$ eventually exceeds twice the cutoff used there. The quadratic maximum there is at most half the sum of $|s_n|^2/n$ through that smaller cutoff.

## The arithmetic inequalities

Let $c_q(n)=\sum_{1\le b\le q,\ (b,q)=1}e^{2\pi ibn/q}$ denote the real Ramanujan sum, with $c_1(n)=1$. Write $\phi$ for Euler's totient. Then for every $q>1$,
~~~math
 \boxed{\displaystyle
 b_q:=\sum_{1\le n\lt K}a_n c_q(n)\le \delta\phi(q)-\Lambda(q),}            \tag{5}
~~~
where $\Lambda(p^v)=\ln p$ for prime powers with $v\ge1$ and $\Lambda(q)=0$ otherwise.

Indeed take the product of $\alpha_i-\zeta\alpha_j$ over all ordered pairs and all primitive $`q`$th roots of unity $\zeta$. The off-diagonal part is a nonzero rational algebraic integer by Galois invariance and the hypothesis on ratios. The diagonal part has absolute value $\Phi_q(1)^d$ since the constant coefficient is a unit. The identity $\ln\Phi_q(1)=\Lambda(q)$ follows from $\prod_{r\mid q,\ r>1}\Phi_r(1)=q$ by induction.

For each factor,
~~~math
 |\alpha_i-\zeta\alpha_j|\le
   \max(1,|\alpha_i|)\max(1,|\alpha_j|)
                          |1-\zeta\overline{x_i}x_j|.
~~~
For roots on opposite sides of the circle there is equality. For two on the same side use $|1-\bar u v|^2-|u-v|^2=(1-|u|^2)(1-|v|^2)$ in the disk. Apply (3), sum the logarithms and divide by $d$. Summing $(\overline{x_i}x_j)^n$ over $i,j$ gives $|s_n|^2$, proving (5).

## Coprime powers share the available loss

Set $b_1=\mathcal A$ and $h_q=\delta\phi(q)-b_q$ for $q>1$. These numbers are nonnegative, with $h_{p^v}\ge\ln p$. The sum of $c_q(n)$ over $q\mid m$ is $m1_{m\mid n}$ by partitioning the $`m`$th roots of unity. Thus
~~~math
 \mathcal A-\mathcal A_m+\delta(m-1)
                   =\sum_{\substack{q\mid m\\q>1}}h_q\ge\ln m.          \tag{6}
~~~
In particular the left side is superadditive on taking products of coprime positive integers. For pairwise coprime $m_1,\ldots,m_J$ with product $M$, the nontrivial divisor lists are disjoint. Since $\mathcal A_M\ge0$,
~~~math
           \sum_{i=1}^J(\mathcal A-\mathcal A_{m_i})
                              \le \mathcal A+\delta(M-1).
~~~
At least one $\mathcal A_{m_i}$ is therefore at least
$(1-1/J)\mathcal A-\delta H^{-J\beta}/J$. Equation (4) makes the last term $o(\mathcal A)$ uniformly in the indicated range. Since
$d\mathcal A_m=\sum_{j<K/m} w_{mj}|s_{mj}|^2/j$, this proves (2).

## Comparing squares of divisor tests

Give $1\le n<K$ the probability $a_n/\mathcal A$ and denote this law by $`\mathbb P_*`$. For any real coefficients and integer $X\ge1$ set
~~~math
                     F(n)=\sum_{q\le X}u_qc_q(n).
~~~
Use $\mathbb E_0$ for ordinary periodic averaging, taking any common period. Then
~~~math
 \boxed{\displaystyle
       \mathbb E_* F^2
         \le 2\left(1+\frac{\delta X^2}{\mathcal A}\right)
                              \mathbb E_0 F^2.}                         \tag{7}
~~~
To see this first assume $u_q\ge0$. Each product $c_qc_r$ is a nonnegative integer combination of Ramanujan sums. It counts sums modulo one of reduced fractions of denominators $q,r$. For each resulting denominator the number of representations is constant over reduced numerators by multiplying by units modulo $`\mathop{\mathrm{lcm}}(q,r)`$. The constant term is $1_{q=r}\phi(q)$. Thus $F^2=\sum_v t_vc_v$ has $t_v\ge0$ and $t_1=\mathbb E_0 F^2=\sum_{q\le X}\phi(q)u_q^2$. Equation (5) gives
~~~math
      \mathbb E_*F^2\le t_1+\frac{\delta}{\mathcal A}F(0)^2.
~~~
Cauchy–Schwarz gives $F(0)^2\le t_1\sum_{q\le X}\phi(q)\le t_1 X^2$. For arbitrary coefficients split into their positive and negative parts. Bound the squared difference by twice the sum of squares and use the orthogonality of the two parts under periodic averaging. This proves (7).

## Arbitrary events on the set of small prime divisors

We claim the uniform bound
~~~math
 \mathbb P_*(D_Y\in\mathcal B)
       \le (2+o(1))\mathbb P_0(\mathcal B)+O(e^{-10L}).                 \tag{8}
~~~
Let $l=\lceil40L\rceil$, $X=\lfloor Y^l\rfloor$. By (4), $\delta X^2/\mathcal A=o(1)$. Let $f$ be the indicator of $\mathcal B$ on the subsets of primes up to $Y$, and set
~~~math
 u_T=\sum_{U\subseteq T}(-1)^{|T|-|U|}f(U),\qquad
 F(n)=\sum_{\substack{T\subseteq D_Y(n)\\ |T|\le l}}u_T,\qquad
 G(n)=\binom{|D_Y(n)|}{l}.
~~~
Both functions are in the span in (7). Each term $1_{T\subseteq D_Y(n)}$ is the indicator of divisibility by $m=\prod_{p\in T}p\le X$, expressible by the Ramanujan identity used in (6).

Write $v=|D_Y(n)|$. When $v\le l$ we have $F(n)=f(D_Y(n))$ by inclusion-exclusion. When $v>l$ we have $G(n)\ge1$. Therefore $f(D_Y(n))\le F(n)^2+G(n)^2$ everywhere. Moreover $|F(n)|\le3^v$ by $|u_T|\le2^{|T|}$ and $G(n)\le2^v$. Consequently
~~~math
 \mathbb E_0(F^2+G^2)\le\mathbb P_0(\mathcal B)
               +2 e^{-l}\mathbb E_0(9e)^v
 \le \mathbb P_0(\mathcal B)
               +2\exp\left(-l+(9e-1)\sum_{p\le Y}\frac1p\right).
~~~
Here we used the independent divisibility law from the Chinese remainder theorem. Since $\sum_{p\le Y}1/p=\ln\ln Y+O(1)=(1+o(1))L$, the last term is $O(e^{-10L})$. Applying (7) to both polynomials proves (8).

For completeness, the reciprocal-prime estimate here follows by comparing the Euler product up to $Y$ with the harmonic sum through $Y$ from below and the full series $\sum_{n\ge1}n^{-1-1/\ln Y}\ll\ln Y$ from above after shifting the exponent. The change in log product is $O((\ln Y)^{-1}\sum_{p\le Y}(\ln p)/p)=O(1)$. The last bound follows by dyadic summation from $\sum_{p\le y}\ln p\ll y$, obtained by bounding the product of the primes in $(m,2m]$ by $\binom{2m}m\le4^m$.

By (8) the complement of any event of ordinary probability at most $1/4$ retains a positive fraction of $\mathcal A$. This proves (1) using (4) and $w_n\le1$. Under the ordinary law the count $v$ has mean $(1+o(1))L$ and variance at most the mean, which proves the assertion on the number of distinct prime divisors.

These conclusions restrict where a small unit must put its angular energy. They leave open a conflicting upper bound on the frequencies that survive (1).
