# How much coefficient mass of the Euler product lies on pentagonal numbers

For a finite set $S$ of positive integers write $F(q)=\prod_{m\in S}(1-q^m)=\sum_{n=0}^D a(n)q^n$, where $D=\sum_{m\in S}m$. Let $\mathcal P=\{k(3k-1)/2:k\in\mathbb Z\}$. The full Euler product has coefficient $(-1)^k$ at $k(3k-1)/2$ and zero at every other index. We estimate the fraction of the squared coefficient norm of a finite product on this same set. [Euler's pentagonal identity](https://dlmf.nist.gov/27.14)

Assume $R\to\infty$ and

~~~math
 S=\{1,\ldots,R\}\cup B,\qquad B\subset(R,2R+2],\qquad |B|=o(R).
~~~

Then $D=(1/2+o(1))R^2$. Put $I=\sum_n|a(n)|^2$ and $p_R(n)=|a(n)|^2/I$, extended by zero off $[0,D]$. The fraction has the sharp asymptotic below, proved in (5).

~~~math
                 \sum_{n\in\mathcal P}p_R(n)\sim \frac{2\sqrt{2/3}}R .              \tag{1}
~~~

For the unrestricted score threshold $S=\{m:\ln G_m\ge m\lambda\}$ these hypotheses hold when $\lambda$ decreases to an unattained infimum $h$ from above, with $R=\lfloor\min_{H_P<\lambda}(\deg P)\ln2/(\lambda-H_P)\rfloor$. Here $G_m=\min_P2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion algebraic units, $P^{[m]}$ raises their roots to the $m$th power, $H_P=\ln M(P)$, and $h=\inf_P H_P$. For $0<\lambda\le h$ the full product has pentagonal fraction one in every finite cutoff. [Threshold prefix and angular concentration](central-coefficients-of-the-squared-euler-product-at-a-score-threshold.md#which-parts-the-scores-retain)

## An upper bound from the spacing of the indices

Use $e(x)=e^{2\pi ix}$ and let $\|x\|$ denote distance to the nearest integer. The angular estimates for the prefix and its $o(R)$ extra factors give a constant $K>0$ such that $I=\exp((2K+o(1))R)$ and $\sup_\theta|F(e(\theta))|\le\exp((K+o(1))R)$. Outside the two arcs $\bigl|R|\theta|-u_*\bigr|<1/12$ in $[-1/2,1/2]$ the exponent in the latter estimate is smaller by a fixed positive multiple of $R$. Here $1/2<u_*<5/6$. The two arcs together fit in an interval of diameter less than $2/R$. [Angular estimates and the lower bound for $I$](central-coefficients-of-the-squared-euler-product-at-a-score-threshold.md#the-angular-distribution-survives-the-extra-parts)

The characteristic function of $p_R$ therefore satisfies

~~~math
 \widehat p_R(x)=\sum_n p_R(n)e(nx)
   =\frac1I\int_0^1 F(e(\theta+x))\overline{F(e(\theta))}\,d\theta,
 \qquad
 \sup_{2/R\le\|x\|\le1/2}|\widehat p_R(x)|\le e^{-cR}                 \tag{2}
~~~

for an absolute $c>0$ and sufficiently large $R$ along the family. At these shifts at least one of the two factors in the integral is outside both arcs.

Take a fixed smooth function $\phi$ supported in $(-4,4)$, equal to one on $[-2,2]$. Extend $\phi(Rx)$ periodically from $[-1/2,1/2]$, and let $K_R(j)$ be its $j$th Fourier coefficient. Direct integration and two integrations by parts give

~~~math
 |K_R(j)|\le \frac CR(1+|j|/R)^{-2},\qquad
 p_R(n)=\sum_{u\in\mathbb Z}p_R(u)K_R(n-u)+O(e^{-cR}).
 \tag{3}
~~~

The error bound follows by Fourier inversion from (2) because the multiplier equals one near zero. For any subset of $[0,D]$ whose distinct points are separated by at least $\delta R$, the sum of $|K_R(n-u)|$ on it is $O_\delta(1/R)$ uniformly in $u$. Indeed, each interval of length $R$ contains at most $1+\delta^{-1}$ points, and the bounds for successive intervals on either side of $u$ are summable.

The small indices carry exponentially small mass. Taking $r=e^{-1/\sqrt n}$ for $n\ge1$ gives

~~~math
 |a(n)|\le r^{-n}\prod_{j\ge1}(1+r^j)
          \le\exp\bigl(\sqrt n+(e^{1/\sqrt n}-1)^{-1}\bigr)
          \le e^{2\sqrt n}.
~~~

Since $a(0)=1$, it follows that $\sum_{n<\epsilon R^2}p_R(n)\le e^{-c' R}$ for fixed $\epsilon>0$ with $4\sqrt\epsilon<2K$ and an appropriate $c'>0$. Beyond that cutoff the positive generalized pentagonal numbers occur in consecutive pairs $(3k^2-k)/2,(3k^2+k)/2$ with successive gaps $k$ and $2k+1$. Every surviving index has $k\gg_\epsilon R$, so the separated-set bound in (3) applies. Summing (3) on these indices, using $\sum_u p_R(u)=1$ and the polynomial bound on $D$, proves the upper bound of order $1/R$ in (1).

## A sufficient arithmetic lower bound and the dyadic first drop

For the ordinary threshold product write $a_\lambda(n)=[q^n]F_\lambda$ and define, for every $X\ge0$,
~~~math
 P_\lambda(X)=
 \frac{\sum_{0\le n\le X,\ n\in\mathcal P}|a_\lambda(n)|^2}
      {\sum_{0\le n\le X}|a_\lambda(n)|^2}.
~~~
If the positive gap fails, then $h=0$ is unattained. The first unselected width $M$ satisfies $R<M\le R+|B|+1$, so (1) gives pentagonal fraction of order $1/M$ at $X=D$. Since the limiting fractions refer to squared Fourier coefficients, they also quantify approximation by a series with arbitrary coefficients supported on the pentagonal indices. Orthogonal projection retains exactly the displayed fraction of the norm squared.

Write $d$ for the degree of a source realizing $T$ in the definition of $R=\lfloor T\rfloor$. Since $R+1>T\ge d\ln2/\lambda$ and $d\to\infty$, the upper bound in (1) is $o(\lambda)$ when $h=0$. The degree-height estimate gives the stronger bound
~~~math
 \lim_{X\to\infty}P_\lambda(X)=P_\lambda(D)
 \ \ll\ \exp\!\left(-c\lambda^{-1/3}\log(1/\lambda)\right).           \tag{4}
~~~
Indeed $H_P<\lambda$ gives $\log d\gg\lambda^{-1/3}\log(1/\lambda)$. Hence a lower bound $\lim_{X\to\infty}P_\lambda(X)\ge e^{-A\lambda^{-1/3}}$ with fixed $A>0$ along a sequence $\lambda\downarrow0$ would already prove a positive gap. The cutoff limit exists at every threshold because the selected set is either finite or full. In the positive-gap case the fraction equals one at every cutoff once $\lambda\le h$. An independent lower bound for the arithmetic scores is still missing. [Degree-height estimate at a vanishing threshold](the-total-variation-of-a-jacobi-period-for-the-first-drop.md)

At the degree-ten benchmark, retain the part $j\ge1$ when its polynomial wins at width $2^{j+5}$. Persistence gives either all positive integers or exactly $\{1,\ldots,R\}$ up to the first strict loss, with $R\ge3$ from the known widths $64,128,256$. Formula (1) applies with no extra parts. At every finite $R\ge3$ the fraction is strictly below one. Indeed the coefficients at $0,1,2$ are $1,-1,-1$, so the coefficients at $D,D-1,D-2$ are all nonzero by reciprocity. Once $D\ge6$, three consecutive indices ending at $D$ cannot all be generalized pentagonal numbers. Thus the discrepancy already exists for small drops, and a late drop leaves only order $1/R$ of the squared norm on the support of eta. This assertion about the benchmark concerns its optimality, which is stronger than existence of a positive gap. [Dyadic first-drop theorem and persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## The exact limiting fraction

Under the same hypotheses, including arbitrary choices of the $o(R)$ extra parts,
~~~math
          \lim_{R\to\infty}R\sum_{n\in\mathcal P}p_R(n)
                              =2\sqrt{2/3}.                             \tag{5}
~~~
The constant is the local density of the two pentagonal sequences at the center $D/2$. Their oscillatory contributions vanish there.

First fix a small $\delta>0$. Some $c_\delta>0$ satisfies
~~~math
 \sum_{|n-D/2|>\delta R^2}p_R(n)\le e^{-c_\delta R}                     \tag{6}
~~~
for all sufficiently large $R$. To prove this, tilt the radius to $r=e^{s/R}$ with small real $s$. The centered circle product is
~~~math
 r^{-D/2}|F(r e(\theta))|
 =\prod_{m\in S} 2\sqrt{\sin^2(\pi m\theta)+\sinh^2(sm/(2R))}.
~~~
Choose fixed neighborhoods of $\pm u_*$ in the coordinate $R\theta$ whose absolute values are contained in $[a,b]\subset(0,1)$. There $|\sin(\pi m\theta)|\gg m/R$ for each $m\le R$. Tilting therefore increases the logarithm of the prefix product by at most $Cs^2R$. The extra factors each cost $O(1)$ in the upper bound since $m\le 2R+2$.

Outside these neighborhoods the prefix keeps a fixed exponential saving for all sufficiently small $|s|$. Here are details of uniformity at the logarithmic singularities. Put $f_L(v)=\max(\ln|2\sin(\pi v)|,-L)$. Each tilted prefix logarithm is bounded above by $f_L(m\theta)+\tfrac12\ln(1+4e^{2L}\sinh^2(s/2))$. If there were a sequence $R\to\infty$, $s\to0$ outside the neighborhoods with mean log product tending to $K$ or larger, pass to a subsequence for the circle distributions of $m\theta$, $1\le m\le R$. For each fixed $L$ the limit of the error is zero, and $f_L$ is continuous. Letting $L\to\infty$ gives the same upper bound for each limiting distribution as in the proof of angular concentration. The irrational and drifting rational limits give zero, and a bounded drift at a denominator $b'\ge2$ gives at most $K/b'$. At denominator one the excluded neighborhoods separate the drift from both maximizers, while a zero drift gives $-\infty$. These alternatives contradict the assumed sequence. Thus for some $s_0>0$, all fixed $|s|<s_0$ give
~~~math
 \sup_\theta r^{-D/2}|F(r e(\theta))|
                   \le\exp\big((K+Cs^2+o(1))R\big).
~~~
Integrating its square and dividing by $I$ bounds the exponential moment of $2s(n-D/2)/R$ under $p_R$ by $\exp((2Cs^2+o(1))R)$. Markov's inequality at small fixed $s$ of each sign, with $C|s|<\delta$, proves (6). [Classification of the limiting circle distributions](central-coefficients-of-the-squared-euler-product-at-a-score-threshold.md#the-angular-distribution-survives-the-extra-parts)

Normalize the coefficients by $v_n=a(n)/\sqrt I$. Project the normalized circle polynomial onto the arc $|R\theta-u_*|\le\epsilon$ and shift its center to zero, writing $c_n$ for the resulting Fourier coefficients. Reality of the original coefficients supplies the conjugate arc. For each fixed sufficiently small $\epsilon>0$, the angular concentration estimate and Parseval give
~~~math
 v_n=e(-u_*n/R)c_n+\overline{e(-u_*n/R)c_n}+b_n,\qquad
 \sum_n|b_n|^2\le e^{-c_\epsilon R}.
~~~
Here $\sum_n|c_n|^2\le1$. Cauchy–Schwarz on the arc of length $2\epsilon/R$ gives $\sup_n|c_n|^2\le2\epsilon/R$. Its frequency width gives $\|\Delta c\|_2\le2\pi\epsilon/R$ for $\Delta c_n=c_{n+1}-c_n$. Therefore each of the sequences $|c_n|^2$ and $c_n^2$ has total variation at most $2\|c\|_2\|\Delta c\|_2\ll\epsilon/R$. By Cauchy–Schwarz the $b_n$ terms have exponentially small effect on any sum of $|v_n|^2$, also after multiplication by $R$.

Let $I_\delta$ be the consecutive integers $|n-D/2|\le\delta R^2$. The partial sums of $e(-2u_*n/R)$ over consecutive integers are $O(R)$. Summation by parts against $c_n^2$, including the endpoint bound above, gives
~~~math
        \sum_{n\in I_\delta}|c_n|^2=\tfrac12+O(\epsilon)+o(1).           \tag{7}
~~~
Indeed the expansion of $|v_n|^2$ has nonoscillatory term $2|c_n|^2$, and (6) gives total central mass $1-o(1)$.

Write $t_k^\pm=(3k^2\pm k)/2$ for $k\ge1$. On $I_\delta$, each branch has $k/R=1/\sqrt6+O(\delta)+o(1)$ and consecutive spacing $h_k=t_{k+1}^\pm-t_k^\pm=(\sqrt{3/2}+O(\delta)+o(1))R$. On each interval $[t_k^\pm,t_{k+1}^\pm)$ replace $|c_n|^2$ by its value at the left endpoint. The summed errors are bounded by $\max h_k$ times the total variation of $|c_n|^2$, hence by $O(\epsilon)$. The two incomplete end intervals cost at most $O(R)\sup|c_n|^2=O(\epsilon)$. Thus, on each branch separately,
~~~math
 \sqrt{3/2}\,R\sum_{t_k^\pm\in I_\delta}|c_{t_k^\pm}|^2
        =\sum_{n\in I_\delta}|c_n|^2+O(\epsilon+\delta)+o(1).           \tag{8}
~~~

For the oscillatory term on either branch the successive phase increments in absolute value are $2u_*h_k/R=\sqrt6\,u_*+O(\delta)+o(1)$. The number $\sqrt6\,u_*$ lies strictly between one and two. To verify the upper endpoint, let $f(v)=\ln|2\sin(\pi v)|$ and use the derivative numerator $g(x)=x f(x)-\int_0^x f$. By symmetry and $\int_0^1 f=0$,
~~~math
  g(4/5)\le \tfrac45\ln(2\sin(\pi/5))
                   +\tfrac15\big(\ln(2\pi/5)-1\big)<0.
~~~
The integral bound uses $\sin(\pi v)\le\pi v$ on $[0,1/5]$. For the strict sign use $2\sin(\pi/5)=\sqrt{10-2\sqrt5}/2<1.18$, $2\pi/5<1.26$, and $\ln(1+x)\le x$. Uniqueness of the critical maximum on $(1/2,1)$ now gives $1/2<u_*<4/5$.

Take $\delta$ small enough that the increments stay in a fixed compact subinterval of $(1,2)$. They increase monotonically with $k$, so the partial sums of $z_k=e(-2u_* t_k^\pm/R)$ are $O(1)$. Indeed sum $z_k=(z_k-z_{k+1})/(1-e(-2u_* h_k/R))$ by parts. The denominator is bounded away from zero and its reciprocal has bounded total variation on this interval. A second summation by parts against $c_{t_k^\pm}^2$, using both its supremum and variation $O(\epsilon/R)$, bounds the sampled cross term by $O(\epsilon/R)$. Now (7) and (8) give $R$ times the mass on each central branch as $\sqrt{2/3}+O(\epsilon+\delta)+o(1)$. The original coefficient mass on all remaining indices is exponentially small by (6). Letting $R\to\infty$ and then $\epsilon,\delta\downarrow0$ proves (5).

## The sign of the correlation between matched pentagonal coefficients

For the actual threshold coefficients define

~~~math
 C_\lambda=\lim_{L\to\infty}
 \frac{2\sum_{k=1}^L a_\lambda(t_k^-)\,a_\lambda(t_k^+)}
 {\sum_{k=1}^L\big(a_\lambda(t_k^-)^2+a_\lambda(t_k^+)^2\big)},
 \qquad t_k^\pm=(3k^2\pm k)/2 .
~~~

For $0<\lambda\le\log2$, the factor $1-q$ is present, so the first denominator is positive. At full selection both members of pair $k$ have coefficient $(-1)^k$ and every ratio is one. At finite selection all sums eventually stabilize. If $h=0$, the limit as $\lambda\downarrow0$ exists and satisfies

~~~math
          \lim_{\lambda\downarrow0} C_\lambda
                 =\cos(2\pi u_*/\sqrt6)=-0.44285\ldots .               \tag{9}
~~~

Consequently a nonnegative $\limsup_{\lambda\downarrow0} C_\lambda$ would prove $h>0$. Conversely $h>0$ gives $C_\lambda=1$ for every sufficiently small positive $\lambda$. This criterion requires only a sign. The nonnegative upper limit for the arithmetic coefficients remains open.

In fact, for every finite family considered in (5),

~~~math
 \frac{R}{I}\sum_{k\ge1}a(t_k^-)\,a(t_k^+)
       \longrightarrow \sqrt{2/3}\cos(2\pi u_*/\sqrt6).                \tag{10}
~~~

To prove this, normalize by $\sqrt I$ as above. Only pairs whose two indices belong to $I_\delta$ need be kept. By (6) and Cauchy–Schwarz the contribution from the others stays exponentially small even after multiplication by $R$. The omitted remainder $b_n$ in the two-arc projection satisfies the same bound for each fixed $\epsilon$. On the retained pairs the intervals $[t_k^-,t_k^+]$ are disjoint and have length $k\ll R$. Hence

~~~math
 \sum_k |c_{t_k^+}-c_{t_k^-}|^2
       \ll R\sum_n|\Delta c_n|^2\ll\epsilon^2/R.
~~~

By (8) the sum of $|c_{t_k^-}|^2$ is $O(1/R)$. Replacing $c_{t_k^+}$ by $c_{t_k^-}$ in the products thus costs $O(\epsilon/R)$. The product of the two real projections at index $k$ becomes

~~~math
 2\cos(2\pi u_* k/R)|c_{t_k^-}|^2
     +2\operatorname{Re}\!\left(e(-3u_* k^2/R)c_{t_k^-}^2\right).
~~~

The second terms sum to $O(\epsilon/R)$. Their phase increments have absolute value $3u_*(2k+1)/R=\sqrt6\,u_*+O(\delta)+o(1)$, so precisely the bounded partial sums and variation argument after (8) applies. In the first terms $k/R=1/\sqrt6+O(\delta)+o(1)$. Restricting (8) on the minus branch to pairs wholly in $I_\delta$ loses at most one endpoint of weight $O(\epsilon/R)$. Equations (7) and (8) now give (10) by taking the same limits as in (5). Removing $n=0$ from (5) costs only $1/I$, which proves (9). The strict sign follows without numerical evaluation. With $f$ and $g$ as above,

~~~math
       g(2/3)\ge(2/3)\ln\sqrt3-(1/6)\ln2>0.
~~~

Here $\int_0^{1/2} f=0$ and $f\le\ln2$ on $[1/2,2/3]$. Therefore $2/3<u_*<4/5$, and $1/4<u_*/\sqrt6<1/2$.

There is even one matched pair with opposite signs and both coefficients of size $\exp((K+o(1))R)$. Indeed only $O(R)$ pairs can have nonzero product. By (10) one of their products is at most $-cI/R^2$ for an absolute $c>0$ and every sufficiently large $R$. Since $I=\exp((2K+o(1))R)$ and each coefficient is at most $\sqrt I$, both coefficients have the asserted exponential size. This also applies to the dyadic benchmark encoding along any sequence of late first drops.
