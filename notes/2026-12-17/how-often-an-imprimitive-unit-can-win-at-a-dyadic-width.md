# How often an imprimitive unit can win at a dyadic width

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit $`\alpha`$. Write $`d=\deg P`$, $`H=\ln M(P)`$ and $`L=\ln2`$. Raise all roots to their $`m`$th powers with multiplicity to form $`P^{[m]}`$, and sum the absolute values of its coefficients to obtain $`\|P^{[m]}\|_1`$. Define

~~~math
 g_m=\min_P\ln(2^d\|P^{[m]}\|_1),\qquad s_j=2^{-j}g_{2^j},\qquad
 h=\inf_P\ln M(P).
~~~

Call $`\alpha`$ **primitive** if its class in $`\mathcal O_K^\times/\mu(K)`$ is primitive, where $`K=\mathbb Q(\alpha)`$ and $`\mu(K)`$ is its group of roots of unity. Thus an imprimitive unit is $`\zeta\beta^r`$ with $`\zeta\in\mu(K)`$, $`\beta\in\mathcal O_K^\times`$ and $`r\ge2`$. Let $`E`$ be the indices $`j\ge0`$ at which **at least one** imprimitive unit attains $`g_{2^j}`$. This counts ties with primitive units.

**Theorem.** For all integers $`0\le A\le B`$,

~~~math
 |E\cap[A,B]|\le\frac1L\ln\frac{s_A s_{A+1}}{s_{B+1}s_{B+2}}.       \tag{1}
~~~

In particular $`|E\cap[0,J]|\le (6/L)\ln(J/\ln J)+O(1)`$ as $`J\to\infty`$. If $`h>0`$, even when it is unattained, the number of exceptional indices from $`A`$ onward is at most $`L^{-1}\ln(s_A s_{A+1}/h^2)`$.

## Each imprimitive winner forces a decrease two doublings later

At width $`m`$ the log score of a degree-$`d`$ unit of log measure $`H`$ lies between $`mH+dL`$ and $`mH+2dL`$. These bounds follow by taking the measure of the powered polynomial and by multiplying the one-norms of its linear factors. In particular $`g_m/m\to h`$. Testing a winner at twice its width gives $`g_{2m}\le2g_m-dL`$, since $`P^{[m]}(T)P^{[m]}(-T)`$ is $`P^{[2m]}(T^2)`$ up to sign. Thus $`s_j`$ decreases to $`h`$. [Root-squaring estimate](the-slope-of-the-dyadic-fourier-coefficients-of-the-score-series.md#the-level-two-coefficient-identity)

Suppose $`m=2^j`$ and an imprimitive winner is $`\alpha=\zeta\beta^r`$. The degree of $`\beta`$ is at most $`d`$. Its absolute logarithmic Weil height is that of $`\alpha`$ divided by $`r`$, so its log Mahler measure is at most $`H/r`$. Testing $`\beta`$ at $`4m`$ gives

~~~math
 s_{j+2}\le H/r+\frac{2dL}{4m}
            \le\frac12(H+dL/m)\le\frac{s_j}{2}.                  \tag{2}
~~~

Every $`j\in E`$ therefore contributes at least $`L`$ to $`\sum_{j=A}^B\ln(s_j/s_{j+2})`$, and every other term is nonnegative. Telescoping proves (1). For the unconditional count, the degree of a winner at $`m`$ is $`O(m)`$ by comparison with a fixed unit. Louboutin's degree bound, together with finiteness at bounded degree and measure, gives $`s_j\gg(\ln j/j)^3`$ for large $`j`$. Substitution into (1) yields the asserted coefficient $`6/L`$. If $`h>0`$, sending $`B`$ to infinity gives the finite tail bound. [Degree estimate at dyadic widths](a-quadratic-gap-test-using-only-dyadic-fourier-coefficients.md#the-exact-tails) · [Louboutin's bound in Smyth, §4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

## What changes when only primitive units are allowed

Write $`g_m^{\rm prim}`$ for the restricted minimum and $`s_j^{\rm prim}=2^{-j}g_{2^j}^{\rm prim}`$. These equal their unrestricted values at every dyadic index outside $`E`$. There is an unconditional bound on the full coefficient difference,

~~~math
 0\le\sum_{j\ge A}(s_j^{\rm prim}-s_j)\le2(s_A-h).               \tag{3}
~~~

To prove it, take a winner at $`m=2^j`$ and express its class in the finitely generated free group $`\mathcal O_K^\times/\mu(K)`$ as $`r`$ times a primitive vector, allowing $`r=1`$. A representing unit $`\beta`$ is also primitive in its own field, since any further division there would give a division in $`K`$. Testing it at $`m`$ gives $`g_m^{\rm prim}\le mH/r+2dL`$. By the lower bound for the winner and the root-squaring inequality,

~~~math
 0\le s_j^{\rm prim}-s_j\le dL/m\le2(s_j-s_{j+1}).
~~~

Summation proves (3). Hence the normalized score series $`\sum_{j\ge0}s_j^{\rm prim}z^j`$ and $`\sum_{j\ge0}s_jz^j`$ have an absolutely and uniformly convergent difference on $`|z|\le1`$. If $`h>0`$, their difference is a polynomial in $`z`$, and so is the difference for the unnormalized coefficients $`g_{2^j}^{\rm prim}`$ and $`g_{2^j}`$. In fact at all sufficiently large ordinary widths every winner is primitive in that case. An imprimitive winner would have $`H\ge2h`$ by testing its root, whereas $`H\le g_m/m\to h`$.

At a primitive winner one can apply the exact radical degree formula with unit content one. Over the maximal abelian extension of $`K`$, a $`t`$th root of $`\alpha`$ has degree $`t/\gcd(t,|\mu(K)|)`$. Any polynomial relation at this root with coefficients in that abelian extension splits separately in the exponent classes modulo this degree. This restriction holds for every winner outside the set counted in (1). Estimates (1) and (3) hold also at $`h=0`$ and leave the positivity of $`h`$ open. [Radical degree formula and binary sums](../2026-12-14/one-finite-root-level-for-all-binary-sums-above-a-center.md)

## What the threshold theta period keeps

Fix $1<t\le6/5$. Let $D(t)$ be the first power of two with $g_{D(t)}<D(t)\ln t$, and define $D_{\rm prim}(t)$ using the primitive minimum. Regard a missing first width as infinite. Then the two thresholds hold or fail together, and at every failing threshold

~~~math
                  D_{\rm prim}(t)\in\{D(t),\,2D(t)\}.                 \tag{4}
~~~

Indeed at any width $m$ a primitive representative $\beta$ obtained from a winner as above has degree at most $d$ and log measure at most $H$. Hence $g_{2m}^{\rm prim}\le2mH+2dL\le2g_m$. Restriction also gives $g_m\le g_m^{\rm prim}$. Together these inequalities prove (4).

Let $Q(t)$ be the rational period of the filtered weight-one-half theta series formed from the threshold bits $\mathbf1_{g_m\ge m\ln t}$. Form $Q_{\rm prim}(t)$ by the same rule using the primitive scores. The period valuation theorem applies to both classes. Its proof only uses the bounds $mH+dL\le g_m(P)\le mH+2dL$ for each admissible competitor and the ability to test the same competitor at every future width. At any failing threshold $v_2(Q)=1-\log_2 D$ for the corresponding class. Thus

~~~math
                 v_2(Q(t))-v_2(Q_{\rm prim}(t))\in\{0,1\}.           \tag{5}
~~~

At a holding threshold both periods vanish. This bounds the change in an actual modular period uniformly over the thresholds, including under a zero gap. In particular the two period generating series sampled at $t_j=1+2^{-j}$ for $j\ge3$ have identical $2$-adic radii of convergence by the root test. [Definition of the theta period and valuation proof](the-dyadic-denominator-and-two-radii-of-a-threshold-theta-period.md#reading-the-first-failed-dyadic-width)

The thresholds at which (5) takes the value one can be located exactly. With $u=\ln t$, they form the disjoint intervals $(s_j,s_j^{\rm prim}]$ intersected with $(0,\ln(6/5)]$. In fact $s_{j+1}^{\rm prim}\le s_j$ by the same doubled-width estimate, and both normalized sequences decrease to $h$. On such an interval the first failures are exactly $2^j$ and $2^{j+1}$. Conversely a delay by one doubling requires exactly those strict and weak inequalities. For large $J$ with $s_J^{\rm prim}\le\ln(6/5)$, the total length of these intervals for $j\ge J$ is consequently at most $2(s_J-h)$ by (3).

There is also a finite comparison for the degree-ten benchmark itself. Let $\lambda=\ln\tau$ and let $D$ be its first strict loss on the dyadic grid from 64. The benchmark unit is primitive since its proper unit root would have degree at most ten and measure strictly below $\tau$, excluded by the low-degree census. If $D$ is finite, write $D_{\rm prim}$ for the analogous first strict loss after restriction. Then $D\le D_{\rm prim}\le4D$. Indeed if the winner at $m=D$ is imprimitive, testing its primitive representative at $4m$ as in (2) gives $g_{4m}^{\rm prim}/(4m)\le g_m/(2m)\le\lambda/2+10L/m<\lambda$ at $m\ge128$. The certified dyadic prefix gives $D\ge512$. If a primitive unit wins at $D$, it already gives equality of the two first widths.

For sufficiently large $D$ one even has $D_{\rm prim}\le2D$. For an imprimitive winner use $g_{2m}^{\rm prim}\le mH+2dL\le2g_m-mH$. The benchmark gives $g_m\le m\lambda+20L$, and its score at $2m$ is at least $2m\lambda+10L$. Since $d=O(m)$, the degree bound on the log measure gives $mH\to\infty$ uniformly for these winners. Thus $mH>30L$ suffices for a strict primitive loss at $2m$. None of these comparisons asserts that the benchmark loses. [Certified prefix, persistence and the census](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)
