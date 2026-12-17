# The logarithmic slope of the first missing Eisenstein term

For a monic minimal polynomial $`P`$ of a nontorsion algebraic unit, let $`P^{[k]}`$ raise its roots to their $`k`$th powers with multiplicity. Put $`G_k=\min_P 2^{\deg P}\|P^{[k]}\|_1`$, where the norm sums the absolute coefficients. Set

~~~math
 S=\{m\ge1:G_{64m^6}/1024\text{ is odd}\},\qquad I=\{m\ge1:31\nmid m\}.
~~~

Use the positive real parameter $`t=-\log q`$. Write $`C=5/4`$ and

~~~math
 w_m(t)=\frac{m}{e^{tm}-1},\qquad
 L(t)=C+\sum_{m\in S}w_m(t),\qquad E(t)=C+\sum_{m\in I}w_m(t).
~~~

Here $`E(t)`$ is the weight-two Eisenstein series $`(31E_2(31z)-E_2(z))/24`$ at $`z=it/(2\pi)`$. The roots of the degree-ten benchmark modulo two have order 31. If it persists at every dyadic width starting at 64, $`S=I`$. If it first loses, $`S`$ contains every eligible index before its first omission $`M`$, and every member of $`S`$ is smaller than $`(17/6)^{1/6}M<6M/5`$. In particular $`M\ge2`$. These are the arithmetic inputs. [First omission and transition interval](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval) · [Eisenstein series and their Fourier expansions](https://wstein.org/books/modform/modform/eisenstein.html)

## A differential inequality at every real height

At a finite first omission put $`R=L/E`$. Then $`0<R<1`$ and

~~~math
 D(t):=\frac{d}{dt}\log\frac{R(t)}{1-R(t)}
      =\frac{L'(t)E(t)-L(t)E'(t)}{L(t)(E(t)-L(t))}
      \ \ge\ \frac{M}{6}\qquad(t>0).                                      \tag{1}
~~~

Thus $`R`$ increases strictly from zero to one. In particular a transition from $`R=1/4`$ to $`R=3/4`$ takes at most $`6\log(9)/M`$ in the variable $`t`$. This controls relative changes even when the missing part is arbitrarily small.

To prove (1), let $`O=I\setminus S`$. The negative logarithmic derivative of a summand is

~~~math
 \psi(m)=-w_m'/w_m=\frac{m}{1-e^{-tm}}=m+w_m .
~~~

As a function of positive real $`m`$, it satisfies $`1/2\le\psi'(m)\le1`$. The upper bound follows since $`w_m`$ decreases in $`m`$. For the lower bound, write $`\psi(m)=m/2+(m/2)\coth(tm/2)`$ and differentiate, using $`\sinh u\cosh u\ge u`$. The rate for $`E-L`$ is the weighted mean of $`\psi(m)`$ on $`O`$, hence is at least $`\psi(M)`$. The rate for $`L`$ is at most the uniform mean of $`\psi(m)`$ over $`S`$. Indeed the weights $`w_m`$ decrease, the readings $`\psi(m)`$ increase, and the extra constant has zero rate. Differentiation of the series is justified by exponential convergence locally on $`t>0`$.

Let $`l=\lceil6M/5\rceil-1-M\le(M-1)/5`$. Below $`M`$, every eligible $`m`$ supplies at least $`(M-m)/2`$ to the sum of $`\psi(M)-\psi(m)`$. Multiples of 31 remove at most $`1/31`$ of the sum of $`M-m`$ over $`1\le m<M`$, by grouping in blocks ending at each multiple of 31. Above $`M`$ the total loss is at most $`l(l+1)/2`$. Therefore

~~~math
 \sum_{m\in S}(\psi(M)-\psi(m))
 \ge (M-1)\left(\frac{15M}{62}-\frac{M+4}{50}\right).
~~~

Since $`M\notin S`$, the size of $`S`$ is at most $`6(M-1)/5`$. Division gives at least $`M/6`$ for $`M\ge4`$. For $`M=2,3`$ all the retained terms lie below $`M`$ and the uniform mean gap is at least $`M/4`$. This proves (1). As $`t\to\infty`$ both $`E,L\to C`$. As $`t\downarrow0`$, $`L=O_S(1/t)`$ and $`E\gg1/t^2`$ by summing the eligible terms with $`1/t\le m\le2/t`$. These endpoint limits justify the two transition heights.

## The best modular approximation throughout a Fricke interval

Choose any $`0<t_-<t_+`$ with $`t_-t_+=4\pi^2/31`$. Every weight-two form $`F`$ with trivial character on $`\Gamma_0(31)`$ has the same value of $`F/E`$ at these two heights. Indeed the Fricke operator acts by $`-1`$ on the Eisenstein line and on both conjugates of the unique newform orbit. Write $`F(t)`$ for evaluation at $`it/(2\pi)`$. Then, on the **whole interval**,

~~~math
 \inf_{F\in M_2(\Gamma_0(31))}
    \max_{t_-\le t\le t_+}\frac{|L(t)-F(t)|}{E(t)}
      =\frac{R(t_+)-R(t_-)}2 .
~~~

The endpoints force this lower bound by the triangle inequality. The scalar multiple $`(R(t_-)+R(t_+))E/2`$ attains it throughout by monotonicity. At persistence the error is zero. After a drop the error increases strictly as these intervals expand and tends to $`1/2`$ as they exhaust the positive axis. This extends the endpoint formula to the optimum on every such interval. [Endpoint formula and Fricke action](the-best-relative-modular-approximation-at-two-fricke-related-heights.md#the-distance-at-two-points) · [Level-31 newform data](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/31/2/a/a/)

## The first missing index from one derivative

At $`t_0=\log16`$ the derivative in (1) determines the exact integer $`M`$.

~~~math
                  M-\tfrac18 < D(t_0) < M+\tfrac14.                    \tag{2}
~~~

This second estimate works for **any** proper subset of $`I`$ with first omission $`M`$, even if it has no upper cutoff. To see this, write $`u=1/16`$. The mean rate on $`O`$ is at least $`M`$. Its excess above $`M`$ is at most

~~~math
 w_1+\sum_{j\ge1} j\frac{w_{M+j}}{w_M}
 \le \frac{u}{1-u}+\sum_{j\ge1}j(1+j)u^j
 =\frac{u}{1-u}+\frac{2u}{(1-u)^3}<\tfrac14 .
~~~

The rate on $`L`$ is nonnegative and is at most

~~~math
 \frac1C\sum_{m\ge1}w_m\psi(m)
 \le \frac{u(1+u)}{C(1-u)^5}<\tfrac18 .
~~~

Subtracting the two rates proves (2). It also gives a finite implication without dividing by a potentially vanishing quantity. Suppose one can prove directly from the scores that, at $`t_0`$, for a known $`B\ge0`$,

~~~math
        L'E-LE'\ \le\ B L(E-L).                                      \tag{3}
~~~

Then the whole benchmark is decided by the eligible indices $`m\le\lfloor B+1/8\rfloor`$. Under persistence (3) holds identically. Under a drop it implies $`M<B+1/8`$ by (2). Absolute error in evaluating $`E-L`$ does not supply (3). At $`t_0`$ its size is between $`M16^{-M}`$ and a fixed constant times $`M16^{-M}`$, by the same geometric sum. A bound $`B`$ obtained independently of the first omission remains open.

## A threshold for a positive uniform gap

Fix $`1<\theta\le2`$ and instead take $`S_\theta=\{m\in I:G_{m^6}\ge\theta^{m^6}\}`$. If every unit has measure at least $`\theta`$, all indices of $`I`$ qualify. Otherwise the set is finite by testing any fixed polynomial of measure less than $`\theta`$. At its first omission $`M`$, a minimizing polynomial of degree $`d`$ and measure $`\mu`$ satisfies $`2^d\mu^{M^6}<\theta^{M^6}`$, by the lower score bound. At any width $`k\ge2M^6`$ the upper score bound $`4^d\mu^k<\theta^k`$ therefore holds. Thus $`S_\theta\subset\{m:1\le m<2^{1/6}M\}\subset\{m:1\le m<6M/5\}`$, and $`1\in S_\theta`$. The same inequalities (1)–(3) apply with the same constants. Here an independent (3) and a passing finite prefix at **one** threshold $`\theta>1`$ would give a positive uniform gap. [Score bounds](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## How small can a nonzero modular defect be?

For this application use the **ordinary** widths $`S(\lambda)=\{m\in I:\log G_m\ge\lambda m\}`$ for $`0<\lambda<\log2`$. Write $`L_\lambda`$ for their Lambert series with the same constant $`C`$, and put $`A_\lambda=E(t_0)-L_\lambda(t_0)`$ at $`t_0=\log16`$. If $`A_\lambda>0`$, let $`M_\lambda`$ be its first missing index. The proof of (2) needs no transition interval and gives

~~~math
 M_\lambda16^{-M_\lambda}\le A_\lambda
       \le 2 M_\lambda16^{-M_\lambda}.
~~~

Indeed $`w_M\ge M16^{-M}`$ and the sum of all weights from $`M`$ on is at most $`M16^{-M}/(1-1/16)^3`$. If $`A_\lambda=0`$, positivity gives $`S(\lambda)=I`$. Since any fixed unit of log measure below $`\lambda`$ fails the threshold at all sufficiently large widths, $`A_\lambda=0`$ is equivalent to every unit having log measure at least $`\lambda`$.

If the log-measure infimum vanishes, then $`A_\lambda>0`$ for every $`\lambda`$ and

~~~math
 \liminf_{\lambda\downarrow0}
 \frac{\lambda^{1/3}\log\log(1/A_\lambda)}{\log(1/\lambda)}
 \ \ge\ \frac13\left(\frac94\right)^{1/3}.                           \tag{4}
~~~

Each finite list of score slopes is positive, so $`M=M_\lambda\to\infty`$. The established degree estimate for winning polynomials gives $`\log G_m/m\ge(9/4-o(1))(\log\log m/\log m)^3`$. Indeed the winning degree is at most $`m`$ for large $`m`$, and Louboutin's lower bound applies, with bounded degrees handled separately. At $`M`$ the slope is strictly below $`\lambda`$. For each $`0<c<9/4`$ and small $`\lambda`$, write $`v=\log M`$ and $`z=(c/\lambda)^{1/3}`$. Then $`v>z\log v`$, which gives $`v>z\log z`$ once $`v>e`$. Finally the bounds on $`A_\lambda`$ give $`\log\log(1/A_\lambda)=\log M+O(1)`$. Let $`c`$ increase to $`9/4`$ to obtain (4). [Degree estimate for the actual minima](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes) · [Voutier on Louboutin's bound, p. 2](https://arxiv.org/pdf/1211.3110#page=2)

Consequently a sufficient arithmetic estimate is the following separation at the single nome $`q=1/16`$. For some finite $`K>0`$ and some sequence $`\lambda\downarrow0`$, prove

~~~math
        A_\lambda=0\qquad\text{or}\qquad
        A_\lambda\ge\exp\!\big(-\exp(K\lambda^{-1/3})\big).
~~~

Under zero infimum the positive alternative violates (4) at all sufficiently small $`\lambda`$. A positive infimum gives the zero alternative eventually. Thus the separation is also necessary in this precise sense. It asks for a lower bound only when the defect is nonzero, and already allows doubly exponential smallness. Establishing this separation from the unrestricted arithmetic is open.
