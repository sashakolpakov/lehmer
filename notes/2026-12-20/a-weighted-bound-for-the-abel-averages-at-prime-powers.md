# A weighted bound for the Abel averages at prime powers

Let $p$ be an $n$-bit prime. Put

~~~math
 L=\ln n,\qquad \rho=\frac{\ln L}L,\qquad
 D=\frac{n\ln2}L,\qquad
 \mathcal Q=\{q\text{ prime}:L\ln L\le q\le 2L\ln L\}.
~~~

For $y$ of multiplicative order at least $n$ modulo $p$, take the set $A_y$ of binary subset sums of $1,y,\ldots,y^{n-1}$. For $b$ an integer between $n/(2L)$ and $n$, define

~~~math
 \begin{aligned}
      g_j(y)&=\ln\frac{|(j+1)A_y|}{|jA_y|},
      \\ U_b(y)&=\frac{\ln b}{n\ln2}
         \max\left\{\sum_{j\ge1}\frac jb e^{-j/b}g_j(y),
             \ \log_2\frac{|2bA_y|}{|bA_y|},
             \ b\min_{b-\lceil b/\ln b\rceil\le j\lt b}g_j(y)\right\}.
 \end{aligned}
~~~

Use zero for $U_b(y)$ at smaller orders. Define the deficit

~~~math
             u(y)=1-\max_{n/(2L)\le b\le n} U_b(y).
~~~

The [individual saving (2) and (7)](a-strict-saving-before-the-matching-threshold.md#recovering-the-saving-in-actual-counts) gives $u(y)\gg\rho^{3/4}$ for every $y$. In particular all denominators below are positive.

## A bound at the same prime

**Theorem.** At every sufficiently large prime and every nonzero $x$,

~~~math
               \boxed{\displaystyle
                \rho^2\sum_{q\in\mathcal Q}\frac1{u(x^q)}
                                \ll u(x).}                             \tag{1}
~~~

All constants are absolute. The prime number theorem gives $|\mathcal Q|\sim L$. Thus for every $v>0$,

~~~math
   \frac{\#\{q\in\mathcal Q:u(x^q)\le v\}}{|\mathcal Q|}
                         \ll \frac{u(x)v L}{(\ln L)^2}.                \tag{2}
~~~

In particular either $u(x)\gg(\ln L)/\sqrt L$ or at least half the primes in the interval satisfy $u(x^q)\gg(\ln L)/\sqrt L$. When $u(x)=O(\rho^{3/4})$, at least half have deficit $\gg(\ln L)^{5/4}/L^{1/4}$. The scale and the choice among the three counts may be made separately at each power.

A graph consequence uses

~~~math
        m=\left\lfloor\left(1-\gamma\frac{\ln L}{\sqrt L}\right)
                                      \frac nL\right\rfloor
~~~

for a sufficiently small absolute $\gamma>0$. If $x$ has order at least $n$ and admits [two disjoint choices per sum](two-disjoint-choices-after-adding-one-copy.md#a-finite-graph-question) at $m$, then for at least half the primes $q\in\mathcal Q$ either the order of $x^q$ is below $n$ or

~~~math
                |(j+1)A_{x^q}|<2|jA_{x^q}|
         \quad\text{for some }m-\lceil m/\ln m\rceil\le j\lt m .
~~~

Indeed a matching at $x$ gives $g_j(x)\ge\ln2$ throughout that interval. So $u(x)\le1-m\ln m/n\le 2\gamma(\ln L)/\sqrt L$. The same bound holds for any eligible power failing the strict inequality throughout. Apply (2).

## One polynomial for each large value

For any $y$ with $u(y)\le 1/20$ choose a maximizing $b$ and set $t=\ln b-10\ln\ln b$. Let $r$ be the codimension of a greatest-rank minimizer of

~~~math
      \ln\det M+t(n-\mathop{\mathrm{rank}}M)
~~~

over sublattices of the integer relations on $1,y,\ldots,y^{n-1}$, with Euclidean covolume in the span and $\det 0=1$. By the [interval and Abel bounds (6)–(7)](a-strict-saving-before-the-matching-threshold.md#recovering-the-saving-in-actual-counts) each entry in the maximum defining $U_b$, before normalization, is at most $r+O(n/L^2)$. Therefore $r\ge(1-u(y)-O(\rho))D$.

The [equal widths argument (4)–(5)](a-strict-saving-before-the-matching-threshold.md#the-dimension-that-can-survive-to-a-large-scale) supplies a monic integer polynomial $F_y$ with degree $D_y$, divisible by a monic irreducible polynomial $P_y$ of a nontorsion unit vanishing at $y$ modulo $p$. Write $d_y=\deg P_y$ and $H_y=\ln M(P_y)$. If $T_J(k)$ is the volume of the first $k$ coefficient shifts of $J$, this argument gives a width $w\ge n-D_y$ with

~~~math
    r\le D_y\le\frac{\ln p}t,\qquad
    \ln T_{F_y}(w-D_y)\le\ln p-D_y t .
~~~

Since $\rho=o(u(y))$ uniformly, Jensen's inequality and the same degree comparison imply for large $n$

~~~math
 \begin{aligned}
  0.93D\le D_y\le 1.02D,\qquad
      d_y&\ge0.60D,
  \\ H_y&\ll u(y),\qquad
      \ln T_{F_y}(\lfloor n/2\rfloor)\ll n u(y).
 \end{aligned}                                                        \tag{3}
~~~

The shift volume is nondecreasing because each new shift has coefficient one in a new coordinate.

Moreover $P_y$ is unique among monic irreducible relations of degree at most $1.1D$ and log measure at most $L/16$. The [proof at (5)](the-polynomial-for-a-matching-and-its-powers.md#the-degree-and-uniqueness-at-every-prime) needs only the optimizing lattice at this width. In detail, a candidate $J$ of degree $e$ and log measure $H_J$ not dividing $F_y$ would give

~~~math
       D_y t\le (D_y+e-1)H_J+\tfrac e2\ln w .
~~~

This is impossible since $0.93>2.12/16+0.55$. If it divides $F_y$, testing its shifts gives $e\ge D_y(t-H_J)/(t+\tfrac12\ln w)>D_y/2$. Hence only one such irreducible can occur.

Write $u=u(x)$. By the individual saving, the left side of (1) is $O(L\rho^{5/4})=o(1/\ln L)$. Thus we can suppose $u\le c_0/\ln L$ for an arbitrarily small fixed $c_0>0$. Terms with $u(x^q)>1/20$ cost $O(L\rho^2)=o(u)$ in total. Retain the other terms, with index set $I$ and $v_q=u(x^q)$.

Let $\alpha$ be a root of $P_x$. For $q\in I$ the minimal polynomial of $\alpha^q$ vanishes at $x^q$, has degree at most $1.02D$ and log measure at most $qH_x\le L/16$ by (3) and the choice of $c_0$. Hence it equals $P_{x^q}$. A proper degree drop would give degree at most $0.51D$. Consequently

~~~math
      d_{x^q}=d_x,\qquad H_{x^q}=qH_x,\qquad
                         P_{x^q}\equiv P_x\pmod q.                    \tag{4}
~~~

The last identity follows by Frobenius on elementary symmetric functions, since the full list of powered conjugates occurs once. The positive heights in (4) are distinct. Each $F_y$ contains its own $P_y$ exactly once and contains none of the other marked factors by (3).

## Integer weights for the resultants

For integers $a\ge1$, $m_q\ge0$ with $a+\sum_{q\in I}m_q\le L/2$, we claim

~~~math
       a\rho\sum_{q\in I}m_q
          \le C\left(a^2u+\sum_{q\in I}m_q^2v_q\right)                \tag{5}
~~~

for an absolute $C\ge1$. Set $W=\lfloor n/2\rfloor$ and write $t_W(J)=\ln T_J(W-\deg J)$. Start at $B=F_x^a$ and adjoin each $G=F_{x^q}^{m_q}$ with $m_q>0$ by taking $`B'=\mathop{\mathrm{lcm}}(B,G)`$. Each degree fits at width $W$ since $1.02DL/2<W$ for large $n$.

For $J=\gcd(B,G)$ the [lattice sum and intersection estimate (5)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#charging-the-degree-at-each-step) gives

~~~math
       \ln|\mathop{\mathrm{Res}}(B/J,G/J)|
                       \le t_W(B)+t_W(G)-t_W(B').
~~~

We have $P_x^a\mid B/J$ and $P_{x^q}^{m_q}\mid G/J$ by the last observation after (4). The two marked polynomials have resultant divisible by $q^{d_x}$, since multiplication by $P_{x^q}$ on $\mathbb Z[T]/(P_x)$ has all entries divisible by $q$. All other resultant factors have absolute value at least one. Thus the left side is at least $a m_q d_x\ln q$.

Sum and discard the nonnegative final log volume. For any positive multiplicity $l$ used at $y$, the [finite Toeplitz power inequality (4)](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial) gives

~~~math
          t_W(F_y^l)\le l^2(\ln T_{F_y}(W)+D_y/2)
                              \ll l^2 n u(y)
~~~

by (3). Now $d_x\ln q\gg n\rho$ proves (5).

## Choosing the multiplicities without losing a logarithm

Use

~~~math
        a=\left\lfloor\frac{L\rho}{100Cu}\right\rfloor,\qquad
        m_q=\left\lfloor\frac{a\rho}{2Cv_q}\right\rfloor .
~~~

We have $a\to\infty$, $a=o(L)$ and $\max m_q=o(a)$ by the individual bound. For every partial list with $a+\sum m_q\le L/2$, apply (5) with zero multiplicities on the other indices. Since $C m_q^2 v_q\le a\rho m_q/2$, this yields

~~~math
                \sum m_q\le 2Cau/\rho\le L/50 .
~~~

If the total sum reached $L/4$, the first partial sum reaching it would still fit, a contradiction. Thus the entire list fits. Using the floors in the reverse direction now gives

~~~math
           \rho^2\sum_{q\in I}\frac1{v_q}
                 \le\frac{2C\rho}{a}\left(|I|+\sum_{q\in I}m_q\right)
                 \ll u .
~~~

This proves (1). The reciprocal weight counts all levels of the deficits at once.

## What would give a fixed gap

For any fixed positive integer $k$ the following condition is equivalent to uniform exponential growth of the ordinary binary subset sums,

~~~math
           \liminf_{n\to\infty}\ \min_{p,x}
                    \max_{1\le j\le k}u(x^j)>0 .                       \tag{6}
~~~

The minimum uses $n$-bit primes and nonzero multipliers. Indeed a positive height gap gives the individual saving by the [sharp limits for the averages](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime) and the [dimension upper bound](the-largest-doubling-of-repeated-ordinary-subset-sums.md#comparing-the-two-caps-and-all-earlier-ones) applied with the interval estimate at a maximizing choice of scale. For the converse, if the height infimum is zero then for every fixed $3/4<c<1$ the [simultaneous construction](the-matching-transition-for-roots-of-a-fixed-unit.md#prescribing-the-matched-powers) produces $x$ for which all $x^j$, $1\le j\le k$, admit a matching at $\lfloor cn/L\rfloor$ at arbitrarily large bit lengths. This gives $u(x^j)\le1-c+o(1)$ for each. Let $c$ increase to one.

The estimate (1) uses growing exponents and gives a shrinking saving. It leaves (6) open.
