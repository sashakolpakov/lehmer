# One coefficient of the Cayley distance polynomial at linear radius

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x$ have order at least $n$ modulo $p$. Use the additive group of the field with steps $\pm x^i$ for $0\le i<n$, with repetitions allowed. Write $D$ for the diameter, $d(v)$ for distance from zero, and

~~~math
 Z(z)=\sum_v z^{d(v)},\qquad a_k=[z^k]Z(z),\qquad V_k=\sum_{j=0}^k a_j .
~~~

The [Abel derivative test](../2026-12-19/one-abel-derivative-of-the-cayley-distance-polynomial.md#the-graph-question) uses every distance. Here we recover the optimal log measure from one coefficient per input. On all inputs capable of lowering the exponent, its index is exactly the bit length.

## The finite bound

Set $c_0=(\ln2)/3$. Let $\mathcal P(p,x)$ consist of monic irreducible integer polynomials $P$ of degree $d_P<n/2$, with unit constant term, no root of unity, $P(x)=0\bmod p$ and $H_P=\ln M(P)<c_0$. This is a finite list, since the coefficient of degree $i$ has absolute value at most $\binom{d_P}i M(P)$. Use infinity for the minimum of the empty set.

**Theorem.** For $n\ge20000$ and every integer $k\ge n$,

~~~math
 \boxed{\displaystyle
 \ln V_k\ \ge
 \ \min\left\{n c_0,\ \min_{P\in\mathcal P(p,x)}
             \left(nH_P+d_P\left(\ln(k/n)+\frac3{100}\right)\right)
        \right\}.}                                                     \tag{1}
~~~

When $2k\le D$, the same lower bound holds for $\ln(2k a_k)$. In particular if that last quantity is below $n c_0$, the single coefficient gives a polynomial at the **same prime and multiplier**. There is a positive charge for its degree even at $k=n$.

For $J=\min(n,\lfloor D/2\rfloor)$ the estimate for $\ln(2J a_J)$ always holds with the right side of (1) evaluated at $k=n$. Thus if $h$ is the infimum of the log Mahler measures of nontorsion algebraic units,

~~~math
 \boxed{\displaystyle
  h=\lim_{n\to\infty}
       \min_{\substack{2^{n-1}\lt p<2^n\\ \mathop{\mathrm{ord}}_p x\ge n}}
                        \frac{\ln a_J}{n}
   =\lim_{n\to\infty}
       \min_{\substack{2^{n-1}\lt p<2^n\\ \mathop{\mathrm{ord}}_p x\ge n}}
                        \frac{\ln V_n}{n}.}                            \tag{2}
~~~

In particular an absolute positive exponential lower bound on the one coefficient is equivalent to uniform exponential growth of the ordinary binary sums. The following stronger finite conclusion removes even the factor $2J$. For $n\ge20000$,

~~~math
 \boxed{\displaystyle
     \ln a_J\ \ge\ \min\left\{n c_0,
        \min_{P\in\mathcal P(p,x)}
           \left(n H_P+\frac{d_P}{1000}\ln\frac{\mathrm e n}{d_P}\right)
                          \right\}.}                                    \tag{10}
~~~

The [proof of (10)](#removing-the-factor-in-the-individual-coefficient) increases the permitted length in a small number of orthogonal directions. In particular a single violation of $a_J\ge\theta^n$ for $1<\theta\le2^{1/3}$ at any bit length $n\ge20000$ forces a unit of measure strictly below $\theta$. Conversely any such unit forces violations at every sufficiently large bit length by (8). In particular (2) also holds with the limit over bit lengths replaced by the infimum over all $n\ge20000$. The bound still depends on the measures of units of growing degree.

## A probability distribution on a finite quotient

First let $\Lambda\subseteq\mathbb Z^N$ be any full-rank lattice, with word distance on $\mathbb Z^N/\Lambda$ given by the signed coordinate steps. Use Euclidean covolume in the real span and put

~~~math
 B_t=\min_{M\subseteq\Lambda}
    \big(\ln\det M+t(N-\mathop{\mathrm{rank}}M)\big),\qquad \det 0=1 .
~~~

**Rounding lemma.** For $t\ge0$ there is an integer random vector $W$ such that

~~~math
 \begin{aligned}
 \max_y\Pr(W\bmod\Lambda=y)&\le e^{-B_t},
 \\ \mathbb E\|W\|_1&\le \frac{\sqrt{\mathrm e}}{\pi}N e^t,\qquad
 \mathop{\mathrm{Var}}(\|W\|_1)\le
             N\left(\frac{\mathrm e}{2\pi}e^{2t}+\frac14\right).
 \end{aligned}                                                        \tag{3}
~~~

This uses the [stable filtration and lattice lift of Letwin, Reis and Rothvoss, pages 2–3](https://arxiv.org/pdf/2610.29238#page=2). In the orthogonal spaces of the successive quotients of the filtration write the quotient lattices as $s_i L_i$ with increasing $s_i>0$, where $L_i$ is stable of rank $r_i$. Thus $L_i$ is unimodular and all its sublattices have determinant at least one. The same holds for the dual by dualizing orthogonal quotients. For $b_i=\min(s_i,e^t)$ we have

~~~math
                    \prod_i b_i^{r_i}\ge e^{B_t}
~~~

by testing the filtration prefix through the scales at most $e^t$.

By [Theorem 1.1](https://arxiv.org/pdf/2610.29238#page=3), in the space of each $L_i$ there is a symmetric $(2\pi/\mathrm e)$-strongly log-concave density $f_i$ whose periodization over $L_i$ equals one. Choose independent vectors of these laws and multiply them by $b_i$ in their respective orthogonal spaces. Denote the resulting vector by $X$, of density $f$.

The crucial bound is pointwise. By symmetry and log concavity, $f_i$ is decreasing in the weak sense along rays. Thus for the orthogonal components $y_i$ of $y$,

~~~math
   f(y)\le\prod_i b_i^{-r_i} f_i(y_i/s_i),\qquad
   \sum_{\lambda\in\Lambda} f(y+\lambda)
                     \le\prod_i b_i^{-r_i}\le e^{-B_t}.              \tag{4}
~~~

Indeed take a basis adapted to the primitive filtration. With all later coefficients fixed, summing over the first block of basis coefficients sums the first density over a translate of $L_1$, giving one. It does not affect later components. Continue in this order through the last block. This also accounts for lattices whose filtration does not split as an orthogonal lattice sum.

Round each real coordinate of $X$ independently conditional on $X$ to one of the two adjacent integers, preserving its conditional mean. Integral coordinates stay fixed. For $w\in\mathbb Z^N$ the conditional probability is $\psi(X-w)$, where

~~~math
                   \psi(z)=\prod_{j=1}^N(1-|z_j|)_+ .
~~~

Since $\int\psi=1$, integrating (4) against the translated function $\psi$ proves the atom bound in (3).

The law of $X$ is symmetric and $\alpha$-strongly log concave for $\alpha=(2\pi/\mathrm e)e^{-2t}$. By [Lemma 2.1(ii),(v) of the same paper](https://arxiv.org/pdf/2610.29238#page=6), with $G$ a standard Gaussian vector,

~~~math
  \mathbb E\|X\|_1\le\alpha^{-1/2}\mathbb E\|G\|_1
                  =\frac{\sqrt{\mathrm e}}{\pi}Ne^t,\qquad
  \mathop{\mathrm{Var}}(\|X\|_1)\le N/\alpha .
~~~

The variance inequality follows by smooth approximation of the norm, whose Lipschitz constant is $\sqrt N$. The two rounding choices never have opposite strict signs. Hence the conditional mean of $`\|W\|_1`$ is exactly $`\|X\|_1`$, and conditional independence bounds its conditional variance by $N/4$. This proves (3).

For the quotient ball counts and distance polynomial we obtain both a sharp cutoff estimate and an Abel estimate,

~~~math
 \begin{aligned}
  V_k &\ge (1-100/N)\exp B_{1/2+\ln(k/N)} &&(k\ge N),
  \\ \ln Z(e^{-s})&\ge B_t-\frac{\sqrt{\mathrm e}}{\pi}sN e^t
                               &&(s>0,\ t\ge0).
 \end{aligned}                                                        \tag{5}
~~~

Indeed the first choice of $t$ gives mean at most $(\mathrm e/\pi)k$ and variance at most $(\mathrm e^2/(2\pi)+1/4)k^2/N$. Chebyshev gives probability at most $100/N$ beyond $k$. Divide the retained probability by the atom bound. For the second assertion use the atom bound to get $`Z(e^{-s})\ge e^{B_t}\mathbb E e^{-s\|W\|_1}`$, then use Jensen's inequality.

## Charging the degree at the same prime

Take $\Lambda_m$ to be the integer kernel of evaluation at $x$ on the first $m$ positions, and write $B_t(m)$ for its lattice minimum. For fixed $t>0$, this is nondecreasing in $m$. Indeed intersect a trial lattice with the last-coordinate hyperplane. If the rank drops, the last orthogonal length was at least one by integrality of the last coordinate. Otherwise the codimension drops by one.

Suppose

~~~math
                  B_t(n)<\min(\ln p,nt/2).
~~~

At each width use the greatest-rank minimizer. The codimensions are positive because a full-rank lattice costs at least $\ln p$. They are at most $b=\lfloor B_t(n)/t\rfloor<n/2$. From width $b+1$ on, each minimizing span is nonzero. Both zero paddings of that span belong to the next one by the [minimizer inclusions](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Thus ranks increase by at least one and codimensions cannot increase.

Take the last consecutive widths $w,w+1$ with equal codimension $j$. They exist since there are at least $b$ transitions from width $b+1$ to $n$ and at most $b-1$ strict decreases. After the equal pair all steps are strict, hence $n-w\le j$. By the [equal-dimension argument](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter), the span at width $w$ consists of the first $w-j$ shifts of a primitive integer polynomial $F$ of degree at most $j$ and their linear combinations. Indeed adjoining the translate grows the dimension by exactly one. The minimizing lattice is saturated in the ambient integers. Its index in its saturation divides $p$ by primitivity in $\Lambda_w$, and index $p$ would cost at least $\ln p$. Thus $F(x)=0\bmod p$ and the indicated shifts form an integer basis by Gauss's lemma.

Choose an irreducible primitive factor $P$ vanishing at $x$. Its constant term is nonzero. The volume of the shifts is at least $M(F)^{w-j}$ by Jensen and Parseval, since the orthogonal residual at every step is $F$ times a real monic polynomial. If $P$ is cyclotomic, its root has order at least $n$, since its order is a multiple of the order of $x$. The rows therefore annihilate a list of $w$ distinct roots of unity and have log covolume at least $(w-j)c_0$ by the [cycle bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle).

Put $h_P=c_0$ in that cyclotomic case and $h_P=\ln M(P)$ otherwise. We have proved

~~~math
 B_t(n)\ge B_t(w)\ge (n-2j)h_P+jt
                 =nh_P+j(t-2h_P),\qquad 1\le d_P\le j\lt n/2 .         \tag{6}
~~~

In particular $h_P<t/2$ by the strict assumption on $B_t(n)$.

Now set $t=1/2+\ln(k/n)$. If $B_t(n)\ge\min(\ln p,nt/2)$, then it is at least $n/4$. If (6) holds with $h_P\ge c_0$, use $n-2j>0$ to bound its right hand side below by $n c_0+(1/2-2c_0)$. Otherwise $M(P)<2$, so both extreme coefficients are signs and, after normalization, $P\in\mathcal P(p,x)$. In this case

~~~math
        B_t(n)\ge nH_P+d_P\big(\ln(k/n)+1/2-2c_0\big).
~~~

Since $1/2-2c_0>0.037$ and $-\ln(1-100/n)<0.006$ for $n\ge20000$, the first inequality of (5) proves (1). This proof uses a degree penalty even when the order has very small totient.

## Passing to individual coefficients

In any finite abelian group with a symmetric generating list of $m$ signed steps, for $1\le k\le D/2$ we have

~~~math
          \boxed{\displaystyle
               \frac{V_k}{2k}\le a_k\le\frac{m}{k+m}V_k .}          \tag{7}
~~~

For the lower bound take a shortest path from zero to distance $2k$. Translate it by every vertex at distance at most $k$. Each such translated path meets the sphere of radius $k$, since it starts at distance at most $k$ and ends at distance at least $k$. For each of its $2k+1$ times a sphere point has at most one preimage. In fact one can omit the final time. A path starting at distance $k$ already meets the sphere at time zero, and one starting closer ends at distance at least $k+1$.

For the upper bound take one shortest monomial per vertex, breaking ties lexicographically in the $m$ multiplicities. Every divisor of a chosen monomial is chosen, since an improvement to a divisor would improve the original representative. Count deletions from degree $j$ with multiplicity. Each chosen monomial of degree $j-1$ receives at most $(j-1)+m$ deletions from the next level. Thus $j a_j\le(j+m-1)a_{j-1}$. The ratios $a_j/\binom{j+m-1}{m-1}$ are nonincreasing. Summation up to $k$ proves (7), with the upper bound valid even beyond $D/2$.

In our graph take $m=2n$. When $D<2n$, put $J=\lfloor D/2\rfloor$. Since any shortest path splits into two parts of length at most $J$ and at most one extra step, $p\le(2n+1)V_J^2$. Thus $\ln V_J\ge(\ln p-\ln(2n+1))/2>nc_0$ in the stated range, and $J\ge1$ since $p>2n+1$. This proves the asserted bound at $J$ in both cases.

## The exact limiting exponent

For every minimal polynomial $P$ of a nontorsion unit vanishing at $x$ modulo $p$ and all $k\ge1$ we have the [native packing estimate](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

~~~math
                   \ln V_k\le nH_P+d_P\ln(3k).                       \tag{8}
~~~

Indeed use the distinct values at a root of $P$, scaling each embedding by the inverse of the largest modulus of a power in the list there. All scaled values have maximum norm at most $k$, and distinct values have separation at least $\exp(-(n-1)H_P/d_P)$ by the nonzero integral norm of their difference. Packing in real dimension $d_P$ gives (8).

We have $h<c_0$ by the [degree-ten example](../2026-12-18/one-reversible-pair-for-the-exact-binary-growth-threshold.md). By (1) and (7) both lower limits in (2) are at least $h$. For the other direction fix any nontorsion unit of log measure $H<c_0$. Its minimal polynomial has [eligible reductions in every sufficiently large bit interval](../2026-12-18/counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial). For these reductions (8) gives $\ln a_J\le\ln V_n\le nH+O_P(\ln n)$. In fact $D>2n$ eventually by (8) at $2n$. Taking the infimum over the fixed units proves (2).

The [binary comparison with the least lattice slope](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) gives uniform exponential growth of ordinary subset sums when $h>0$. Conversely each ordinary sum lies in the radius-$`n`$ ball, so uniform binary growth implies $h>0$ by (2).

## Moving the coefficient and the finite degree cutoff

For $u\ge0$ put $k_n(u)=\lceil n e^{un}\rceil$. Use the global function

~~~math
   G(u)=\min\left\{\ln2,\ \inf_P(H_P+u d_P)\right\}
~~~

over all minimal polynomials of nontorsion units. For $u>0$ the capped value is a finite calculation. It suffices to keep $d_P<(\ln2)/u$ and $M(P)<2$. Any polynomial tying the cap can be omitted. At zero we have $G(0)=h$. The function is continuous, including from the right at zero by testing any fixed polynomial with $H_P$ arbitrarily close to $h$.

Use the minima over the same inputs as in (2). Then

~~~math
 \boxed{\begin{aligned}
    \min_{p,x}\frac{\ln V_{k_n(u)}}n &\longrightarrow G(u),
    \\ \min_{p,x}\frac{\ln Z(\exp(-1/k_n(u)))}n &\longrightarrow G(u),
    \\ \min_{p,x:\ D\ge 2k_n(u)}\frac{\ln a_{k_n(u)}}n
                                  &\longrightarrow G(u)-u
                                  &&\text{if }G(u)<\ln 2 .
 \end{aligned}}                                                       \tag{9}
~~~

The first two limits hold uniformly for all $u\ge0$, the last uniformly on compact subintervals of $G(u)<\ln2$. Before any limit is taken, (1) gives

~~~math
          \ln V_{k_n(u)}\ge n\min(c_0,G(u))\qquad(n\ge20000).
~~~

For the full lower bound at fixed $u>0$ use (5) with $t=1/2+\ln(k_n(u)/n)$. If $B_t(n)<\ln p$, then for large $n$ we have $B_t(n)<nt/2$, and (6) applies with $j\le (\ln p)/t\le(\ln2)/u$. In particular $h_P<(\ln p)/n<\ln2$, since $t>2(\ln p)/n$. A cyclotomic factor is impossible eventually, because roots of unity of bounded degree have bounded order. The marked factor is a unit polynomial and (6) gives

~~~math
         B_t(n)\ge n(H_P+u d_P)-O_u(1)\ge nG(u)-O_u(1).
~~~

The alternative $B_t(n)=\ln p$ also suffices. The upper bound follows from (8) at each fixed polynomial with eligible reductions, together with $V_k\le p$. At zero use (2).

For the Abel value the elementary comparisons at $k=k_n(u)$ are

~~~math
            e^{-1}V_k\le Z(\exp(-1/k))\le V_{nk}+p e^{-n}.
~~~

The same upper bound (8) at $nk$ adds only $d_P\ln n$ for a fixed polynomial. Both normalized minima are nondecreasing in $u$, with continuous limit. A finite partition according to the oscillation of that limit proves uniform convergence on compact intervals. Since $G(u)=\ln2$ for $u\ge\ln2$ and both minima are at most $\ln2$, convergence is uniform on the whole ray.

Finally the minimum log count at $2k$ has the same normalized limit as at $k=k_n(u)$, uniformly. This follows by squeezing between the minima at $k_n(u)$ and $k_n(u+(\ln 3)/n)$, using uniform continuity of $G$. On a compact interval where $G<\ln2$ the minimizing input at $2k$ therefore has $V_{2k}<p$, hence $D>2k$. Its count at $k$ is no larger. Thus the minimum normalized log ball count at $k$ subject to $D\ge2k$ is squeezed between the unrestricted minima at $k$ and $2k$. Apply (7) and use $\ln(k_n(u))/n=u+O(\ln(2n)/n)$ to obtain the last limit.

The subtraction of $u$ measures the cost of asking for one distance instead of all shorter ones. At positive $u$ the term $u d_P$ bounds the degrees needed to compute $G(u)$. Proving a positive lower bound as $u$ decreases to zero is the unresolved step.

## Removing the factor in the individual coefficient

We prove (10) for $n\ge20000$. If $D<2n$, the estimate $p\le(2n+1)V_J^2$ and (7) give $\ln a_J>nc_0$ directly. Take $D\ge2n$, so $J=n$.

### Spending the available second moment

Repeat each filtration scale according to its dimension. For the width $n$ lattice let

~~~math
       S(t)=\sum_{i=1}^n\min(s_i^2,e^{2t}),\qquad
       r(t)=\#\{i:s_i>e^t\}.
~~~

Here $r(t)$ is the codimension of the greatest-rank minimizer. Indeed a trial lattice induces a lattice in each filtration quotient by intersecting with successive filtration terms and projecting. Its covolume is at least the product of the induced covolumes, by orthogonal projection. Each factor of rank $q$ is at least $s_i^q$ by stability. Thus the prefix used in (4) is optimal, and a minimizer cannot use any dimension of a block with $s_i>e^t$.

Starting at $t_0=1/2$, increase $t$ until $S(t)=13n/4$ or all scales are reached, whichever happens first. This is possible since $S(t_0)\le \mathrm e n$. In the construction of (3) let $A$ act on the orthogonal blocks by their clipped scales at $t$. Apply Gaussian comparison to the unscaled product with the norm $`\|A\,\cdot\,\|_1`$. With $e_i$ the original coordinate vectors, we have

~~~math
  \mathbb E\|W\|_1=\mathbb E\|X\|_1
   \le\frac{\sqrt{\mathrm e}}{\pi}\sum_{i=1}^n\|A e_i\|_2
   \le\frac{\sqrt{\mathrm e}}{\pi}\sqrt{n S(t)}<0.95n .
~~~

Thus Markov and the atom bound give $\ln V_n\ge B_t(n)-3$ since $\ln20<3$. If $B_t(n)\ge0.24n$, then $0.24n-3-\ln(2n)>nc_0$ in our range and (7) suffices. This includes the case of reaching all scales, where $B_t(n)=\ln p$.

### Keeping one factor across all lower thresholds

Otherwise apply (6) at $t$, obtaining $w,j,P$ and $h_P<0.24$. At the same width $w$ the minimizing lattice for every $\tau\in[t_0,t]$ is contained in that for $t$ by nesting. Its codimension is at least $j$ and also at least $r(\tau)$. Indeed $B_\tau(n)\le B_t(n)<0.24n$ gives codimension below $0.48n$ at every width. Thus codimensions are nonincreasing from $w>n/2$ onward by the padding argument.

All rows at width $w$ at the lower threshold $t_0$ vanish at the marked root. If their rank is $w-a$, their log covolume is at least $(w-a)h_P$. For a cyclotomic root use the same cycle bound. In the other case order an integral echelon basis by increasing top degree. The orthogonal residuals are multiples of $P$ over the reals with leading coefficients unchanged. By Gauss's lemma the leading coefficients of the quotients have absolute value at least one, so Jensen and Parseval give the claim.

The right derivative of $B_\tau(w)$ equals the codimension there, since it is a minimum of affine functions, taking greatest rank at a tie. Hence, putting $`U=\int_{t_0}^t(r(\tau)-j)_+\,d\tau`$,

~~~math
 \begin{aligned}
 B_t(n)&\ge B_t(w)\ge B_{t_0}(w)+j(t-t_0)+U
 \\ &\ge(n-j)h_P+a(1/2-h_P)+j(t-t_0)+U
 \\ &\ge nh_P+j(t-2h_P)+U .
 \end{aligned}
~~~

The second moment spent on raising $t$ satisfies

~~~math
 (13/4-\mathrm e)n\le S(t)-S(t_0)
     =\int_{t_0}^t 2 e^{2\tau}r(\tau)\,d\tau
     \le e^{2t}(j+2U).
~~~

Taking logarithms and using $\ln(1+2U/j)\le 2U/j$ bounds $jt+U$ from below by $(j/2)\ln((13/4-\mathrm e)n/j)$. Also $t\ge1/2$. Together, since $(\ln(13/4-\mathrm e))/2-0.48>-0.8$, we get

~~~math
   \ln V_n\ge nh_P+j\,b(\ln(n/j))-3,\qquad
                  b(v)=\max(0.02,v/2-0.8).
~~~

### Paying for the sphere

We first show $j\ge d_P\ge4$. A cyclotomic root of degree at most three has order at most six, whereas a cyclotomic factor vanishing at $x$ has roots of order at least $n$. For a noncyclotomic factor, $h_P<0.24$ makes $P$ a unit polynomial up to sign. A nontorsion unit of degree at most two has measure at least the golden ratio by the quadratic formula.

For completeness, suppose $P$ is cubic. If all roots are real, two have the same sign and their moduli lie in $[e^{-0.24},e^{0.24}]$ by the unit condition. Evaluating at the corresponding sign gives a nonzero integer of modulus at most $(e^{0.24}-1)^2(e^{0.24}+1)<1$. If there is a nonreal pair, take reciprocals and change signs if necessary so the real root $\alpha$ exceeds one and the monic polynomial has constant term $-1$. The conjugate pair has squared modulus $1/\alpha$. Consequently

~~~math
           |P(1)P(-1)|\le(\alpha^2-1)(1+1/\alpha)^2
                 =(\alpha-1)(\alpha+1)^3/\alpha^2<2 ,
~~~

where the final expression increases on $[1,e^{0.24}]$ and $e^{0.24}<1.272$. Both values are negative integers, hence both equal $-1$. This forces $P=T^3-T-1$, negative throughout $[1,1.272]$, a contradiction.

For $4\le j<n/2$ we claim

~~~math
            j\, b(\ln(n/j))-3-\ln(2n)
                   \ge \frac{j}{1000}\ln(\mathrm e n/j).
~~~

Indeed for $\ln(n/j)\le1.64$ the difference between $b(v)$ and $(1+v)/1000$ is at least $0.017$, so we can use $0.017n e^{-1.64}$. On $4\le j\le n e^{-1.64}$ the expression $j(0.499\ln(n/j)-0.801)$ is concave, so its minimum occurs at an endpoint. The same bound applies at the right endpoint. At the left endpoint $4(0.499\ln(20000/4)-0.801)>13.79>3+\ln(40000)$, and the margin increases with $n$. The linear bound $0.017n e^{-1.64}$ also exceeds $3+\ln(2n)$ throughout.

Apply (7) and use that $y\ln(\mathrm e n/y)$ increases for $0<y<n$. If $h_P\ge c_0$ we have reached the cap. Otherwise $P$ after normalization belongs to the list in (1), proving (10).
