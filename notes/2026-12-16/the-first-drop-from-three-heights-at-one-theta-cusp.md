# The first drop from three heights at one theta cusp

The logarithms of the actual dyadic minima give a generating function with an unconditional two-term expansion at the cusp zero. Its second term measures the infimum of log Mahler measures. After canceling both terms with three evaluations on the imaginary axis, what remains is a positive average of the losses between successive scores. Jacobi's four-square identity gives the exact weight assigned to every tail of that average.

For the minimal polynomial $P$ of a nontorsion algebraic unit, let $d=\deg P$, let $P^{[m]}$ raise its roots to their $m$th powers with multiplicity, and let $\|\cdot\|_1$ sum the absolute coefficients. Define
~~~math
 G_m=\min_P 2^d\|P^{[m]}\|_1,\qquad h=\inf_P\log M(P),\qquad
 m_j=64\cdot2^j,\qquad g_j=\log G_{m_j}.
~~~
Here $M(P)$ is the product of $\max(1,|\alpha|)$ over the roots. Set $E(z)=\sum_{n\ge1,\ n\ {\rm odd}}\sigma_1(n)e^{2\pi i n z}$, where $\sigma_1$ sums the positive divisors, and use the score series
~~~math
 F(z)=\sum_{j\ge0}g_j E(2^jz).
~~~
In particular its coefficient at $2^j$ is exactly $g_j$. The theta series $16E(z)=\vartheta_2(0\mid 2z)^4$ is a weight-two modular form at level four. Finite truncations of $F$ are thus genuine modular approximants at growing levels. [Definition, transformation law and optimal global approximation](a-quasimodular-limit-for-the-actual-dyadic-scores.md)

## Two terms for the unrestricted series

As $y\downarrow0$, one has
~~~math
 F(iy)=\frac{a}{y^2}-\frac{8h}{\pi y}+o(y^{-1}),\qquad
 a=\frac1{64}\sum_{j\ge0}4^{-j}g_j.                                      \tag{1}
~~~
Any power saving in the remainder of this two-term expansion, even along a sequence $y\downarrow0$, would prove $h>0$. A bounded remainder along one such sequence is equivalent to attainment of the infimum by a polynomial. Equation (1) determines both coefficients, even when the approximation is given with unspecified constants.

To see this, write $u_j=g_j/m_j$. Testing each fixed polynomial between $2^d M(P)^m$ and $4^d M(P)^m$ gives $u_j\to h$. Doubling a winner of degree $d$ gives $2g_j-g_{j+1}\ge d\log2$, so $u_j$ decreases. Define
~~~math
 L(z)=\sum_{j\ge0}2^j E(2^j z)=\frac{E_2(2z)-E_2(z)}{24},
 \qquad V(t)=\frac1{64t^2}-E(it).
~~~
Here $E_2(z)=1-24\sum_{n\ge1}\sigma_1(n)e^{2\pi i n z}$, and the identity for $L$ follows by comparing odd divisor sums. Theta inversion gives $64t^2 E(it)=\vartheta_4(0\mid i/(2t))^4$. Its product formula places this fourth power strictly between zero and one. Thus $V>0$, with $V(t)=O(t^{-2}e^{-\pi/(2t)})$ as $t\downarrow0$ and $V(t)=O(t^{-2})$ as $t\to\infty$. The transformation of $E_2$ gives $L(iy)=1/(32y^2)-1/(8\pi y)+O(y^{-2}e^{-\pi/y})$. [Jacobi inversion](https://dlmf.nist.gov/20.7.viii) · [Theta product](https://dlmf.nist.gov/20.5) · [Eisenstein transformation, Zagier](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf)

Put $e_j=g_j-m_jh\ge0$. Subtracting $64hL$ leaves the exact expansion
~~~math
 \frac{a}{y^2}-\frac{8h}{\pi y}-F(iy)
       =\sum_{j\ge0} e_j V(2^j y)+O(hy^{-2}e^{-\pi/y}).                  \tag{2}
~~~
Since $e_j=o(2^j)$ and $\sum_{j\in\mathbb Z}(2^j y)V(2^j y)$ is uniformly bounded by the two endpoint estimates, the right side is $o(y^{-1})$. Indeed any fixed prefix is exponentially small and the tail is at most $\epsilon/y$ times that bounded sum once $e_j\le\epsilon 2^j$. This proves (1).

If $h=0$, choose $j$ so $1\le2^j y<2$. The term $e_j V(2^j y)$ alone, using positivity and the positive minimum of $V$ on $[1,2]$, gives for all small $y$
~~~math
 \frac{a}{y^2}-F(iy)\ \gg\ \frac1y
       \left(\frac{\log\log(1/y)}{\log(1/y)}\right)^3.                   \tag{3}
~~~
Here the degree of a winner is $O(m_j)$ by testing the degree-ten benchmark, and the Dobrowolski height bound gives $g_j/m_j\gg(\log\log m_j/\log m_j)^3$. Bounded degrees obey the same estimate after decreasing the constant. Formula (3) excludes an error $O(y^{-1+\delta})$ for any $\delta>0$. More generally, in an asserted expansion $a'/y^2+b'/y+O(y^{-1+\delta})$, (1) fixes both constants and (3) forces $b'<0$. [Height bound, Voutier](https://arxiv.org/pdf/1211.3110#page=2) · [Application to the score degrees](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

If a degree-$D$ polynomial attains $h$, then $0\le e_j\le2D\log2$. The dyadic sum of $V(2^j y)$ is bounded uniformly in $y$, proving the bounded-remainder assertion in this direction. Conversely $e_j\ge d_j\log 2$ for the least winning degree $d_j$. If (2) is bounded along any sequence approaching zero, its term with $1\le2^j y<2$ gives bounded $d_j$ on an unbounded sequence of widths. Those winners have bounded measure, hence range over finitely many integer polynomials. A recurring one attains $h$.

In particular the comparison in (1) can use the fixed space spanned by $E_2(z)$ and $E_2(2z)$. Their two leading coefficients at zero are respectively $(-1,6/\pi)$ and $(-1/4,3/\pi)$, which are linearly independent. Some element of this two-dimensional quasimodular space matches $F$ to $o(1/y)$ unconditionally. Matching to $O(1)$ along a sequence is equivalent to attainment. Matching to $O(y^{-1+\delta})$ for any $\delta>0$ suffices for a positive gap. An ordinary holomorphic weight-two modular form at a fixed congruence level has zero $1/y$ coefficient at this cusp, so (1) and (3) exclude that last approximation by such a form in every case.

## How much of a first drop is visible at a finite height

Put $A(t)=E(it)-4E(2it)$ and define
~~~math
 D(y)=8\left[6F(2iy)-8F(4iy)-F(iy)+g_0 A(y)\right].                    \tag{4}
~~~
The benchmark is the score of $P_0=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. If it always wins at widths $m_j$, then $0\le D(y)\le30\log2$ for every $y>0$. If it first loses at $m_J$, then for every $y>0$, with $v=2^{J+1}y$,
~~~math
           D(y)\ \ge\ 56\log2\,[1-\vartheta_4(0\mid 2iv)^4].          \tag{5}
~~~
In particular $D(y)>49\log2$ whenever $y\le2^{-J-3}$, and $\liminf_{y\downarrow0}D(y)\ge56\log2$. Thus $D(y)\le49\log2$ at one height excludes a first drop at every grid width through $8/y$. An upper bound strictly below $56\log2$ along a sequence approaching zero would exclude every first drop.

For the proof, put $b_j=2g_j-g_{j+1}$. Canceling the $y^{-2}$ and $y^{-1}$ terms by the indicated dilations gives an exact series identity
~~~math
                       D(y)=8\sum_{j\ge0}b_j A(2^{j+1}y).               \tag{6}
~~~
The $g_0 A(y)$ in (4) corrects the lower endpoint when shifting the index. For $\Theta(t)=\vartheta_4(0\mid 2it)^4$, Jacobi's four-square formula gives
~~~math
       8A(t)=\Theta(2t)-\Theta(t),\qquad
       8\sum_{k\ge0}A(2^k v)=1-\Theta(v).                              \tag{7}
~~~
Indeed the coefficient of $q^n$ in $\Theta(t)$, with $q=e^{-2\pi t}$, is $(-1)^n 8\sum_{d\mid n,\,4\nmid d}d$ for $n>0$. Comparing the odd parts at $n$ and $n/2$ proves the first identity, and telescoping proves the second. The theta product shows that $\Theta(t)$ increases strictly from zero to one. Thus the weights in (6) are positive, and the sum over all integer $j$ is one. [Jacobi's four-square formula, Zagier, Proposition 11](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=27) · [Product for the fourth theta function](https://dlmf.nist.gov/20.5.E4)

If the benchmark wins everywhere, the elementary score bounds for its degree ten give $b_j\le30\log2$. After its first strict loss, persistence and the low-degree comparison give winning degree at least 56 at every width $m_j$ with $j\ge J$. Hence $b_j\ge56\log2$ there. Since all earlier $b_j$ are nonnegative, (7) gives (5). When $v\le1/4$, inversion gives $\Theta(v)\le\Theta(1/4)=64E(i)<1/8$. For the last inequality bound $E(i)$ by $\sum_{n\ge1}n^2 q^n=q(1+q)/(1-q)^3$ at $q=e^{-2\pi}<1/530$. [Benchmark persistence and degree comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## A logarithmic bound sufficient for a positive gap

Fix any $y_0>0$ and let $y=y_0 2^{-k}$ tend to zero on this ray. Put $X=\log(1/y)$. A vanishing gap would force
~~~math
  \limsup_{k\to\infty}
     \frac{yD(y) X^4}{(\log X)^3}\ \ge\ \frac{432\log 2}{\pi}.           \tag{8}
~~~
In particular the bound $D(y)=O(1/(yX^4))$ on just one such ray would prove a positive gap. The implicit constant may be arbitrarily large. This test permits the three-height difference to grow almost as fast as $1/y$ and uses the actual scores without subtracting an unknown term.

For the proof, let $C(y)=F(iy)-4F(2iy)$, $P(y)=(\pi/8)y C(y)$ and $K(t)=8\pi t A(t)$. Then
~~~math
 P(y)=\sum_{j\ge0}u_j K(2^j y),\qquad
 \sum_{j\in\mathbb Z}K(2^j y)=1.
~~~
For the second identity, sum over $j\ge -m$ using $L$ from the first section. The resulting expression is $8\pi v[L(iv)-4L(2iv)]$ at $v=2^{-m}y$, which tends to one by its cusp expansion. The weights are positive by (7). They have exponentially small tails in $t$ and $1/t$ up to polynomial factors, by the expansions of $E$ at infinity and zero. Hence the sum over $2^j y$ outside $[2^{-R},2^R]$ tends to zero as $R\to\infty$, uniformly in $y$. In particular $P(y)\to h$. There is an unconditional sum rule at every starting height.
~~~math
 \sum_{k\in\mathbb Z} 2^k y_0 D(2^k y_0)
    =\frac1\pi\sum_{j\ge0}2^{-j-1}b_j
    =\frac{g_0-64h}{\pi}.
~~~
For the first equality sum the positive terms in (6), using the bilateral identity for $K$. The second equality telescopes. Thus $yD(y)$ is already summable along the ray. Estimate (8) concerns the rate at which its terms decay.

Suppose $h=0$. The winning degrees tend to infinity and are $O(m_j)$, as in the proof of (3). Louboutin’s asymptotic version of the height bound then gives
~~~math
 u_j\ge(9/4-o(1))\left(\frac{\log\log m_j}{\log m_j}\right)^3 .
~~~
For $2^{-R}\le 2^j y\le 2^R$, one has $\log m_j=X+O_R(1)$. Summing just these terms and then letting $R\to\infty$ shows that $\liminf_{y\downarrow0}P(y)(X/\log X)^3\ge9/4$. [Louboutin’s bound, Smyth, §4.2](https://arxiv.org/pdf/math/0701397#page=5)

On the other hand,
~~~math
 P(2y)-P(y)=\frac{\pi}{64}\,y[D(y)-8g_0 A(y)] .
~~~
If the left side of (8) is finite, call it $B$. Telescope this last identity from zero to $y$ along the fixed ray, using $P(0)=h=0$ by continuity. Bound the right sides from above by omitting the nonnegative correction $8g_0 A$. For $y$ sufficiently small this gives
~~~math
 P(y)\le\frac{\pi(B+o(1))}{64}\sum_{l\ge1}
       \frac{(\log(X+l\log2))^3}{(X+l\log2)^4}
   =\left(\frac{\pi B}{192\log2}+o(1)\right)
             \left(\frac{\log X}{X}\right)^3 .
~~~
The last step is the integral test on a grid of spacing $\log2$. Comparison with the lower limit proves (8).

The constant in (8) is sharp for the theta identities and the stated lower bound on $u_j$ alone. To see this, choose comparison weights $\widetilde g_j=m_j c f(\log m_j)$ for all sufficiently large $j$, where $c>0$ and $f(X)=(\log X/X)^3$. They may also be replaced by $\log\lceil\exp(\widetilde g_j)\rceil$, since the resulting error tends to zero exponentially in $\widetilde g_j$. Any prescribed finite prefix of positive decreasing normalized scores can be retained by starting this choice sufficiently late and taking decreasing intermediate normalized weights. Write $\widetilde D$ for (4) formed from these weights. Differentiation of $f$ at $X_j=\log m_j$ gives
~~~math
  2\widetilde g_j-\widetilde g_{j+1}
    \sim 6c(\log2)m_j\frac{(\log X_j)^3}{X_j^4},\qquad
  y\widetilde D(y)\frac{X^4}{(\log X)^3}
    \longrightarrow \frac{192c\log2}{\pi}.
~~~
For the second formula substitute the first into (6). When $t=2^{j+1}y$, one has $ym_j=32t$, $X_j=X+\log(32t)$, and the bilateral sum of $tA(t)$ equals $1/(8\pi)$. On $|\log(32t)|\le\sqrt X$ the slowly varying factors at $X_j$ and $X$ have ratio tending uniformly to one. Outside this window $t A(t)$ decays faster than any fixed power of $X^{-1}$ in the dyadic sum, while the ratio of the factors is $O(X^4)$ for all $j\ge0$. Finite changes of weights contribute exponentially little. With $c=9/4$ the limit equals the right side of (8), and the normalized comparison scores tend to zero. The model uses adjustable weights in the same modular forms. Beating its bound for the true minima requires information about the competing polynomials.

The theta identities give the signs and the fraction of a possible drop visible at each height. The remaining arithmetic estimate for a positive gap is to bound the left side of (8) strictly below the stated constant on one ray. For the sharper degree-ten benchmark it suffices to bound $D(y)$ strictly below $56\log2$ in the limit inferior.
