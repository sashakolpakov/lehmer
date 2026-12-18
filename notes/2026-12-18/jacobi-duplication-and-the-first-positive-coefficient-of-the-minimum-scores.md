# Jacobi duplication and the first positive coefficient of the minimum scores

Let $G_m$ be the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over monic minimal polynomials of nontorsion algebraic units. The polynomial $P^{[m]}$ raises the roots to their $`m`$th powers with multiplicity. The norm sums the absolute coefficients. Write $T_m$ for the score of the degree-ten Lehmer polynomial, $H_0$ for its logarithmic Mahler measure, and $h$ for the infimum of the logarithmic measures. Set $b=4096$ and use the actual score ratios

~~~math
 w_0=1,\qquad w_n=G_{bn^2}/T_{bn^2}\quad(n\ge1),\qquad
 F(q)=\sum_{n\in\mathbb Z}w_{|n|}q^{n^2}.
~~~

If $h=H_0$, all the weights equal one. Indeed the benchmark wins through degree 19 at every sampled width, and every candidate of degree at least 20 has score at least $2^{20}e^{mH_0}\ge T_m$ in this case. In either case the elementary bounds $`2^d M(P)^m\le 2^d\|P^{[m]}\|_1\le4^d M(P)^m`$ give

~~~math
 \lim_{n\to\infty}\frac{-\ln w_n}{n^2}=\delta,\qquad \delta=b(H_0-h).
~~~

For the minimum, the lower score bound holds for every competitor and the upper limit follows by testing each fixed competitor. A first strict drop on the original dyadic grid is equivalent to $\delta>0$. [Ordinary-width comparison and dyadic persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## A positive part of the duplication error

With $q=e^{2\pi iz}$, define the error in the classical theta duplication identity by

~~~math
 D(q)=F(q^2)^2-F(q^4)^2-\big(F(q)-F(q^4)\big)^2,\qquad c_j=[q^j]D.
~~~

When all weights equal one, $F$ is the classical weight-one-half theta function and $D=0$. The identity follows by sending $(u,v)$ to $(u+v,u-v)$ and separating pairs that are both even from pairs that are both odd. [Jacobi duplication formulas](https://dlmf.nist.gov/20.7#iii)

For the unrestricted minima, every $c_{4N+1}$ is nonnegative. More precisely,

~~~math
 c_{4N+1}=
 2\sum_{\substack{u,v\in\mathbb Z\\u\ {\rm odd},\ u^2+4v^2=4N+1}}
      w_{|u|}\big(w_{|v|}-w_{2|v|}\big).
~~~

To see the arithmetic sign, $w_{2n}\le w_n$ at every index. This holds when $w_n=1$ by comparison with the benchmark. At a strict loss at width $m=bn^2$, any winner has degree $d\ge56$. The product over fourth roots of unity gives $G_{4m}\le2^{-3d}G_m^4$. The two benchmark score bounds give $T_m^4/T_{4m}\le2^{70}$, hence $w_{2n}\le2^{70-3d}w_n^4<w_n$. For the coefficient formula only the last square in $D$ contributes at an odd index. One coordinate in a representation by two squares must be odd and the other even. In $F(q)-F(q^4)$ their coefficients per signed coordinate are $w_{|u|}$ and $w_{2|v|}-w_{|v|}$ respectively. The two orderings give the factor two. [Degree and powered-score inputs](../2026-12-17/forty-six-binary-digits-of-the-score-ratios-away-from-31.md#the-degree-cutoff-and-the-residue)

If a strict decrease $w_t>w_{2t}$ occurs, take its least positive index $t$. The first positive coefficient in this progression is exactly $c_{4t^2+1}$, from the four choices $u=\pm1$, $v=\pm t$ and the two orderings. Earlier coefficients vanish. This locates a decrease on the square-width sample. The first dyadic loss in the original arithmetic problem can occur at a different width.

More generally, a first drop implies the exact rate along every sufficiently large integer $n$,

~~~math
 c_{4n^2+1}>0,\qquad
 \lim_{n\to\infty}\frac{-\ln c_{4n^2+1}}{bn^2}=H_0-h .
~~~

Indeed $c_{4n^2+1}\ge8w_1(w_n-w_{2n})$, and $w_{2n}/w_n=\exp(-3\delta n^2+o(n^2))$. For the upper bound, for every $0<\eta<\delta$ there is a constant $C_\eta$ with $w_j\le C_\eta e^{-(\delta-\eta)j^2}$ for all $j\ge0$. Each term in the positive formula is bounded by $2C_\eta^2 e^{-(\delta-\eta)(u^2+v^2)}$. The equation forces $u^2+v^2\ge n^2$, and there are $O(n)$ pairs. Letting $\eta$ decrease to zero proves the limit. In particular zeros at arbitrarily large indices $4n^2+1$ alone would exclude a first drop.

## A uniform tolerance on the positive coefficients

Set $J(q)=\sum_{N\ge0}c_{4N+1}q^{4N+1}$. The actual scores satisfy a separation independent of how late the first decrease occurs,

~~~math
 \sup_{s>0}\frac{sJ(e^{-s})}{w_1^2}
 \ \begin{cases}
 =0 &\text{if the benchmark persists},
 \\ \ge \dfrac{8(1-2^{-42})}{153e} &\text{after any first drop}.
 \end{cases}
~~~

The full progression factors into two one-dimensional series, each nonnegative on the real radius,

~~~math
 J(e^{-s})=
 2\left(\sum_{u\ {\rm odd}} w_{|u|}e^{-su^2}\right)
  \left(\sum_{v\in\mathbb Z}(w_{|v|}-w_{2|v|})e^{-4sv^2}\right).
~~~

This follows by summing the coefficient identity over $N$. In particular an upper bound of $1/100$ on the displayed normalized supremum would prove persistence. Let $L$ be the least positive integer with $w_L<1$. It exists after a drop by the score limit. A degree-$`d`$ winner at width $bL^2$ satisfies $d\ge56$ and $(M(P)e^{-H_0})^{bL^2}<2^{20-d}$. Testing this same polynomial at $bn^2$ gives

~~~math
 w_n\le 2^{2d-10-(d-20)n^2/L^2}\le2^{-42}\qquad(n\ge2L).
~~~

Suppose $L\ge2$. For every integer $\lceil L/2\rceil\le v<L$ the two nonnegative differences at $v$ and $2v$ sum to $w_v-w_{4v}\ge1-2^{-42}$. The indices $v$ and $2v$ run over disjoint sets. Pair each with every odd positive $u<L$, for which $w_u=1$. There are at least $L/3$ choices of each of $u,v$. All exponents in these contributions are below $17L^2$. At $s=1/(17L^2)$ the damping is at least $1/e$. Counting all signs and the two orderings gives $sJ(e^{-s})\ge8(1-2^{-42})/(153e)$. Here $w_1=1$.

If $L=1$, the fourth-power bound gives $w_2\le 2^{-98}w_1^4$. At $s=1/5$ the term $c_5=8w_1(w_1-w_2)$ alone gives a larger lower bound after division by $w_1^2$. The open estimate concerns the unrestricted minimum over all heights.

There is also an unconditional upper bound $\pi/2$ for the normalized supremum. Every positive-index weight is at most $w_1$. When $w_1<1$, testing its winner gives $w_n\le 2^{2d-10-(d-20)n^2}w_1^{n^2}\le w_1$ for $n\ge2$. The second factor in parentheses is at most $w_1\sqrt\pi/(2\sqrt s)$ by the Gaussian integral, since its constant term vanishes. For the first factor, Poisson summation on the odd integers gives
~~~math
 \sum_{u\ {\rm odd}}e^{-su^2}
 =\frac{\sqrt\pi}{2\sqrt s}\sum_{k\in\mathbb Z}(-1)^k e^{-\pi^2 k^2/(4s)}
 \le\frac{\sqrt\pi}{2\sqrt s}.
~~~
The alternating sum is at most one by pairing consecutive terms for positive $k$. Combining the bounds proves the assertion. [Theta transformation](https://dlmf.nist.gov/20.7#viii)

### A fixed tolerance for the positive gap alone

For any $\lambda>1$, replace the weights by $v_0=1$ and $v_n=\min(1,G_{bn^2}/\lambda^{bn^2})$. Let $J_\lambda$ denote the same progression of the duplication error with these weights. Then

~~~math
 \sup_{s>0}\frac{sJ_\lambda(e^{-s})}{v_1^2}
 \ \begin{cases}
 =0 &\text{if }h\ge\ln\lambda,
 \\ \ge \dfrac{8(1-1/16)}{153e} &\text{if }h<\ln\lambda .
 \end{cases}
~~~

This version uses only the score inequalities and the degree lower bound two. In the first case $G_m\ge e^{mh}$ gives $v_n=1$ throughout. Otherwise let $L$ be the first loss, which exists by the score limit. Its degree-$`d`$ winner has $(M(P)/\lambda)^{bL^2}<2^{-d}$, so $v_n\le2^{2d-dn^2/L^2}\le1/16$ at every $n\ge2L$. At every strict loss the fourth-power inequality gives $v_{2n}\le2^{-3d}v_n^4\le v_n^4/64$. The same positive lattice sum and the same count at $s=1/(17L^2)$ prove the bound for $L\ge2$. The coefficient at five suffices when $L=1$. Thus proving a bound of $1/100$ for any single $\lambda>1$ would give $h\ge\ln\lambda$ independently of the benchmark.

## The sign and scale of the theta inversion error

Write $a_n=w_n$ for the benchmark comparison or $a_n=v_n$ for the comparison with a fixed $\lambda>1$. In both cases $a_0=1$ and $0<a_n\le1$. Set

~~~math
 f(s)=\sum_{n\in\mathbb Z}a_{|n|}e^{-sn^2},\qquad
 E(s)=f(\pi^2/s)-\sqrt{s/\pi}\,f(s)\qquad(0\lt s\le\pi).
~~~

If all the weights equal one, $E$ vanishes by theta inversion. In either comparison, if a loss occurs, $E(s)>0$ at every $0\lt s<\pi$ and $E(s)\to1$ as $s\downarrow0$. More precisely,

~~~math
 E(s)=2\sum_{n\ge1}(1-a_n)
 \left(\sqrt{s/\pi}\,e^{-sn^2}-e^{-\pi^2 n^2/s}\right),
 \qquad 0\le E(s)\le1-\sqrt{s/\pi}.
~~~

Subtract the full Gaussian identity to obtain the formula. With $u=\pi/s>1$, the logarithm of the ratio of the first kernel in parentheses to the second is $\pi n^2(u-u^{-1})-\tfrac12\ln u>0$, since $u-u^{-1}\ge2\ln u$. Replacing all the deficits by one gives the upper bound by the same Gaussian identity. Thus each strict loss contributes with the same sign at every height below the fixed point. [Jacobi inversion](https://dlmf.nist.gov/20.7#viii)

There is a uniform estimate for the first index $L$ with $a_L<1$. Put $S=1+2\sum_{n\ge1}a_n$. After a loss,

~~~math
 2L-1\le S<4.03L,\qquad
 \lim_{s\downarrow0}\sqrt{\pi/s}\,(1-E(s))=S.
~~~

Indeed the competitor at $L$ gives $a_n\le 2^{-4-8(n-2L)/L}$ for every $n\ge2L$. For the threshold weights this follows from the bound $2^{2d-dn^2/L^2}$ above and $d\ge2$. For the benchmark weights use $2^{2d-10-(d-20)n^2/L^2}$ and $d\ge56$. All indices below $L$ have weight one. Summing the geometric tail and using $1/(1-e^{-x})\le1+1/x$ gives

~~~math
 S\le4L-1+\tfrac18(1+L/(8\ln2))<4.03L .
~~~

Hence $f(s)\to S$ while $f(\pi^2/s)=1+O(e^{-\pi^2/s})$. This gives the stated limit and identifies the scale at which the inversion error becomes large. For example,

~~~math
 E\!\left(\frac{\pi}{100L^2}\right)>\frac12,\qquad
 E(s)<\frac18\quad\text{whenever }sL^2\ge\pi,\quad 0\lt s\le\pi .
~~~

The first estimate uses $f(\pi^2/s)\ge1$ and $f(s)\le S$. For the second, discard the negative exponential in the positive kernel and sum from $L$. Integral comparison gives $E(s)\le(2\sqrt{s/\pi}+1/(L\sqrt{\pi s}))e^{-sL^2}\le(2+1/\pi)e^{-\pi}<1/8$. Continuity now puts a half-height crossing between $\pi/(100L^2)$ and $\pi/L^2$.

For the positive-gap question, it suffices to find one fixed $\lambda>1$, a constant $\eta>0$ and arbitrarily small $s$ for which $E(s)\le1-\eta$. Indeed $h<\ln\lambda$ forces a loss and hence $E(s)\to1$, whereas $h\ge\ln\lambda$ gives $E=0$. The required arithmetic bound on the weights at this cusp remains open.

## Where 48 binary digits of the modular identity survive

Suppose no prime congruent to one modulo four divides $n$. This includes every $n=2^j$. A different progression gives an exact rational coefficient,

~~~math
 c_{4n^2}=4w_n(w_n-1).
~~~

Indeed $u^2+v^2=n^2$ and $u^2+v^2=4n^2$ have only axis solutions. The equation $u^2+v^2=2n^2$ has just the four signed copies of $(n,n)$. A prime equal to three modulo four dividing a sum of two squares divides both variables. Remove those factors of $n$ and then use that a sum of two squares divisible by four has both variables even. Thus the first squared series contributes $4w_n^2$, the second contributes $4w_n$, and the last square has no constant and cannot use an axis solution.

If also $31\nmid n$, then $c_{4n^2}\in2^{48}\mathbb Z_2$ on either outcome. At equality the coefficient vanishes. At a strict loss the winning score is divisible by $2^{56}$, while $T_{bn^2}$ has binary valuation exactly ten. [Benchmark valuation and degree bound](../2026-12-17/forty-six-binary-digits-of-the-score-ratios-away-from-31.md)

Write $\mathrm{den}$ for the positive reduced denominator, with $\mathrm{den}(0)=1$. For $B_n=\mathrm{den}(w_n)$ we have $\mathrm{den}(c_{4n^2})=B_n^2/\gcd(4,B_n^2)$. Indeed for $w_n=A_n/B_n$ in lowest terms both $A_n$ and $A_n-B_n$ are coprime to $B_n$. Along any unbounded sequence of the allowed $n$, put

~~~math
 L=\liminf_{n\to\infty}\frac{\ln\mathrm{den}(c_{4n^2})}{2bn^2}.
 \qquad H_0-L\ \le\ h\ \le\ H_0,\qquad 0\le L\le H_0 .
~~~

This follows from $1/w_n\le B_n\le T_{bn^2}$. Any strict saving $L<H_0$ therefore proves a positive gap. Subexponential denominators along a subsequence give the sharp benchmark. Since $B_n=T_{bn^2}/\gcd(G_{bn^2},T_{bn^2})$, the strict saving asks for a positive upper limit of $(bn^2)^{-1}\ln\gcd(G_{bn^2},T_{bn^2})$. The 48 binary digits impose no such control on the odd denominators.

## What an algebraic relation would imply

If the benchmark persists, the three distinct dilations above satisfy the quadratic identity $D=0$. After a first drop all distinct positive integer dilations $F(q^k)$ are algebraically independent over $\mathbb C(q)$. In fact the radius of $F$ is then $R=e^\delta>1$, and after rescaling to that radius its exponents $n^2$ satisfy $n^2/n\to\infty$. Fabry's gap theorem makes the whole circle a natural boundary. Thus $F(q^k)$ has natural boundary at radius $R^{1/k}$. [Fabry's gap theorem](https://encyclopediaofmath.org/wiki/Fabry_theorem)

Order finitely many dilations by increasing $k$. The earlier functions are holomorphic across the last function's circle of convergence. Inductively, a dependence would give the last function a separable minimal polynomial over the field generated by the earlier ones and $q$. Its coefficients are meromorphic across the last circle. Choose a boundary point avoiding their poles and the zeros of the discriminant and leading coefficient. The distinct roots extend there as holomorphic local branches, so the last function would extend across this point, a contradiction. The first induction step uses the field $\mathbb C(q)$.

An identity for the unrestricted series, a strict saving in the denominator exponent, and a proof of zeros at arbitrarily large shifted squares all remain open.
