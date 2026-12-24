# The ranked sizes of equal-sum classes

## An inverse square root over the full range of ranks

Let $\beta$ be a nontorsion algebraic unit of degree $D$ and log Mahler measure $H>0$. Fix a constant $`0<\eta\le1`$ and take $H$ sufficiently small depending on this constant and the fixed cutoffs below. In $[0,n)$ take **any** set $J$ of $m\ge\eta n$ positions. Among its $N=\binom mr$ subsets of size $r$, group together those with the same sum of powers of $\beta$. List the nonempty class sizes in decreasing order,

~~~math
                         b_1\ge b_2\ge\cdots\ge b_R\ge1.
~~~

Take $nH^6\le r\le nH^2$ with $D\ln(20n)\le r$. Define

~~~math
             L=\ln(1/H),\qquad \sigma=\frac{\ln(n/r)}{L}.
~~~

Thus $2\le\sigma\le6$. For a constant $C$ depending only on $\eta$ we have

~~~math
 \boxed{\begin{aligned}
             &e^{-Cr}N\le R\le N,
             \\ &\left|\ln b_i-\frac1\sigma\ln(N/i)\right|\le Cr
                                      \qquad(1\le i\le R).
 \end{aligned}}                                                       \tag{1}
~~~

The log of $N$ is $`\sigma rL+O_\eta(r)`$, so the error in (1) is small compared with the full log range. At $r\sim nH^2$ the exponent is $1/2$ up to a change absorbed by the error. The same estimates hold for $r$ between fixed positive multiples of the endpoints, with constants also depending on those multiples.

For every fixed integer $a\ge6$, the lower cutoff can be decreased to $nH^a$ on a set of at least $`c_a n`$ sites and **every** subset of it of size at least $\eta n$. Here $C$ can depend on $a$ as well. No condition on the number, arguments or relative sizes of the expanding conjugates is needed.

This is a finite estimate. It applies unchanged in a prime cycle if the power sums agree exactly under reduction. In particular [failure of uniform exponential growth](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list) would force (1) along one sequence of arbitrarily long reductions, with $H\to0$. A test stated entirely in the prime cycle is given below.

## Upper bounds at the critical order

We give the proof with $2\le\sigma\le a$ whenever $J$ has no nonempty signed return on fewer than $a$ positions. For $a=6$ this is automatic when $H$ is sufficiently small. Indeed for at most four terms use the [short exclusions](all-fixed-powers-after-removing-short-zero-subsums.md#short-exclusions-and-root-moments) at a reciprocal unit. Small enough measure implies reciprocity by the [nonreciprocal gap](../2026-12-18/two-distinct-four-term-relations-force-exponential-binary-growth.md#the-shape-forced-by-four-sites). Five terms are excluded by the [signed five-term factor gap](../../research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md).

For general $a$, join sites in a common primitive signed return with fewer than $a$ terms. The [rank-one bound (3)](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations) bounds the maximum degree solely in terms of $a$, since one exponent anchors the relative pattern. A greedy independent set has at least $`c_a n`$ sites and the required exclusion, inherited by all its subsets.

Set $u=cH$ with $c>0$ sufficiently small in terms of $a$. The signed return sum at weight $u$ per occupied site satisfies

~~~math
              Z_J(u)\le \exp(C nH^a)\le \exp(Cr)                     \tag{2}
~~~

by [the estimate after excluding short returns (1)](all-fixed-orders-at-a-positive-fraction-of-the-log-measure.md). At every prescribed target the corresponding signed sum is bounded by $`Z_J(u)`$. Indeed on the character torus the product of the factors $`1+2u\cos y_i`$ is nonnegative. Its Fourier coefficient at any target has modulus bounded by its mean.

For a uniform $r$-subset $A$ let $B(A)$ be the size of its class and $`B_j(A)`$ count alternatives which remove exactly $j$ of its positions. We have

~~~math
 \begin{aligned}
         \max_A B_j(A)&\le\binom rj u^{-j}Z_J(u),
         \\ \mathbb E B_j(A)&\le
             \frac{\binom{m-2j}{r-j}}{\binom mr} u^{-2j} Z_J(u).
 \end{aligned}                                                       \tag{3}
~~~

For the first bound choose the removed positions and count positive subsets at their sum by the signed target estimate. For the second choose the disjoint difference of the two subsets and then the positions they have in common. The binomial ratio is at most $(r/m)^j$ by bounding the numerator by $\binom{m-j}{r-j}$.

Since $\sigma\ge2$, the inequality
$`\mathbb E B_j^{\sigma-1}\le(\max B_j)^{\sigma-2}\mathbb E B_j`$
and (3) give

~~~math
   \mathbb E B_j^{\sigma-1}
           \le e^{O(r)}\left(\frac r{m u^\sigma}\right)^j
           \le e^{O(r)}.
~~~

Here $r/n=H^\sigma$ exactly. Sum over $j$ by convexity to obtain

~~~math
             \boxed{\displaystyle
                \sum_{i=1}^R b_i^\sigma
                          =N\,\mathbb E B^{\sigma-1}\le N e^{Cr}.}    \tag{4}
~~~

This gives the upper half of (1) by the first $i$ terms, and the lower bound on $R$ by Hölder since $`\sum_i b_i=N`$.

## A lower bound at every intermediate size

Write $F(y)=\Pr(\ln B(A)\ge y)$. For some $`C_0,C_1`$ depending only on $a,\eta$,

~~~math
       e^{-(\sigma-1)y-C_1r}\le F(y)
                     \le e^{-(\sigma-1)y+C_1r}
                       \qquad(0\le y\le r L-C_0 r).                  \tag{5}
~~~

The upper bound follows from (4). We prove the lower bound first at $`y=j L-C_2 r`$ for each $1\le j\le r$ and a suitable constant $`C_2`$.

Choose an interval of $w=\lceil j/H\rceil$ consecutive positions in $[0,n)$ containing at least $\eta w/2$ sites of $J$. For example average over cyclic intervals of that length, then if necessary keep the more populated of the two parts at a wrap and extend it to length $w$. We have $w/n=O(H)$ and its number $`m_0`$ of available sites is between $\eta w/2$ and $w$. Subsets choosing exactly $j$ of their positions in the interval have probability

~~~math
           \binom{m_0}j\binom{m-m_0}{r-j}\bigg/\binom mr
                 =\exp\big(-(\sigma-1)j L+O_\eta(r)\big).            \tag{6}
~~~

Indeed $`\ln\binom{m_0}j=jL+O_\eta(j)`$, $`\ln\binom mr=\sigma rL+O_\eta(r)`$ and $`\ln\binom{m-m_0}{r-j}=\sigma(r-j)L+O_\eta(r)`$, using $(r-j)\ln(r/(r-j))=O(r)$ and the endpoint convention.

The initial choice within the interval has at most $\exp(C r)$ possible sums by [the box estimate (3)](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list), after translating its positions. This uses $wH\le j+H$ and $D\ln(20n)\le r$. At least half of these $`\binom{m_0}j`$ choices belong to interval classes of size at least $`\binom{m_0}j/(2\exp(Cr))`$, by counting all smaller classes together. Keeping the outside fixed, each such choice has $`\ln B(A)\ge jL-C_2r`$. Now use (6).

For arbitrary $y$ in (5) take $`j=\lceil(y+C_2r)/L\rceil`$. Take $`C_0>C_2`$ so $j\le r$. The rounding error costs $`O_a(L)=O_a(r)`$ since $r\ge\ln(20n)$ and $r\le nH^2$. This proves (5).

To deduce a lower bound for the **number of classes**, let $M(y)$ count classes of size at least $e^y$. Hölder and (4) give

~~~math
          NF(y)\le M(y)^{1-1/\sigma}(N e^{Cr})^{1/\sigma}.
~~~

Thus $`M(y)\ge N\exp(-\sigma y-C_3r)`$ throughout (5). Choose $`y=\sigma^{-1}\ln(N/i)-C_4 r`$ with $`C_4`$ sufficiently large. This lies below $`rL-C_0r`$ by the bound for $\ln N$. When $y>0$ we have $M(y)\ge i$, and when $y\le0$ we already have $`\ln b_i\ge0`$ for every $i\le R$. This proves (1).

If the cutoffs have fixed additional factors, clip $\sigma$ to $[2,a]$ in (2)–(4). The ratio $r/(m u^\sigma)$ stays bounded. The change in $\sigma$ is $O(1/L)$, costing $O(r)$ in (5)–(6) and in the rank estimates since $\ln N=O(r L)$.

## A single rank in a prime cycle

Let $p$ be an odd prime, $`n=\lceil\log_2 p\rceil`$ and $x$ of order at least $n$ modulo $p$. Write $S$ for the natural log of the number of distinct binary sums of the first $n$ powers. Put

~~~math
                         r=\lfloor S^2/n\rfloor .
~~~

For any set $J$ of $m\ge2r$ of these positions define $N=\binom mr$ and rank the class sizes as above using equality modulo $p$. Extend the list by zeros.

**Criterion.** Uniform exponential growth is equivalent to the existence of a constant $\eta>0$ such that at every sufficiently large eligible input with $r\ge1$ and $S\le\eta n$ there is a $J$ with $m\ge\eta n$, $m\ge2r$, satisfying

~~~math
                     b_{\lceil\sqrt N\rceil}\le N^{1/5}.             \tag{7}
~~~

Indeed uniform growth allows $\eta$ below the growth rate. Conversely if growth fails use the [long reductions](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list), for which $S\sim nH$ and $D\ln(20n)=o(nH^2)$. Uniformly on **every** choice with $m\ge\eta n$ we have $`\ln N=2rL+O_\eta(r)`$ and $`R\ge N e^{-O_\eta(r)}>\lceil\sqrt N\rceil`$. Hence (1) gives

~~~math
                     b_{\lceil\sqrt N\rceil}=N^{1/4+o(1)} .
~~~

One may replace $1/5$ by any fixed exponent in $[0,1/4)$. An equivalent version applying at all inputs asks for constants $c,\eta>0$ and one set $J$ of size at least $\eta n$ on which (7) holds simultaneously for every $1\le r\le cm$, taking $c\le1/2$. Under uniform growth the [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum) gives a set of linear size on which every class has size one. Under failure the same choice $r=\lfloor S^2/n\rfloor$ eventually lies in this range for all allowed sets.

The full rank conclusion leaves room to vary the test. For example, one can instead ask for one rank $i$ anywhere in $[N^{1/4},N^{3/4}]$ at which the class size is smaller than $\sqrt{N/i}$ by a factor of $N^{1/20}$. It suffices to find one such index and one such set of positions. Proving the requisite saving remains open.

## The next term at the matching size

For this refinement take all $n$ positions, $r\sim K nH^2$ with fixed $K>0$ and $D\ln(20n)=o(r)$. Define

~~~math
       F_K(t)=t\ln(4K)-t-(1-t)\ln(1-t)\qquad(0\le t\le1).
~~~

Whenever $y/(rL)\to t\in(0,1)$ we have

~~~math
                  \liminf\frac{\ln F(y)+y}{r}\ge F_K(t).            \tag{8}
~~~

If the normalized expanding log masses are tight, meaning each fixed fraction less than one can be covered by a bounded number of expanding roots, this is a limit and an equality. Under that condition we also have

~~~math
 \boxed{\begin{aligned}
      \ln M(y)&=\ln N-2y+r F_K(t)+o(r),
      \\ \ln b_i&=\tfrac12\ln(N/i)+\tfrac r2 F_K(t)+o(r)
                   \qquad\left(\frac{\ln(N/i)}{2rL}\to t\right).
 \end{aligned}}                                                      \tag{9}
~~~

To prove the lower bound, choose $j/r\to t$ with $w=\lfloor 2j/H\rfloor$. The logarithm of the interval class size guaranteed for at least half the initial choices is bounded below by

~~~math
        \ln\binom wj-2j-D\ln(20n)-\ln2=j(L+\ln 2-1)+o(r).
~~~

We can choose $j$ so that the lower bound is at least $y$ and differs from it by $o(r)$. Indeed take a uniform $o(r)$ bound on the magnitude of the error for $j/r$ in a compact subinterval of $(0,1)$ around $t$, add it to $y$ and divide by $L+\ln2-1$, rounding up. Here $L=o(r)$. Use the first $w$ sites and all choices of the remaining $r-j$ sites outside. By the same binomial calculation as in [the two-interval bound (4)](the-size-of-a-fiber-seen-from-a-collision.md#a-lower-bound-from-two-intervals),

~~~math
       \ln F(y)+y\ge
         \ln\frac{\binom wj\binom{n-w}{r-j}}N
                        +j(L+\ln2-1)+o(r)=rF_K(t)+o(r).
~~~

This proves (8) with no tightness assumption.

Under tightness use the [fractional moment formula (1)](the-size-of-a-fiber-seen-from-a-collision.md#the-two-laws-on-subsets) with $\theta=-\ln(4K(1-t))$. The exponential Markov bound gives

~~~math
          \ln F(y)+y\le
             r(\Psi(4K e^\theta)-\theta t)+o(r)
                      =rF_K(t)+o(r).
~~~

Now $M(y)\le N F(y)e^{-y}$. In the other direction, for every fixed $\epsilon>0$ at least $N[F(y)-F(y+\epsilon r)]$ subsets lie in classes between the two thresholds. The second probability divided by the first is $\exp(-\epsilon r+o(r))$ by the equality just proved. Divide by $e^{y+\epsilon r}$ to count classes and let $\epsilon$ decrease to zero. This proves the first line of (9). To get the second, bracket $`\ln b_i`$ by evaluating the first line at $`\tfrac12\ln(N/i)+\tfrac r2 F_K(t)\pm\epsilon r`$.

As one example at $K=1$ and $y=\tfrac14\ln N$, (8) gives the unconditional lower bound

~~~math
        \Pr(B(A)\ge N^{1/4})\ge
           N^{-1/4}\exp\left(r\left[\tfrac12(\ln8-1)+o(1)\right]\right).
~~~

Consequently it would suffice for uniform exponential growth to bound this probability above by $N^{-1/4}e^{r/2}$ at the prime inputs in (7), taking all $n$ positions. The lower exponent is strictly larger than $1/2$. The upper bound remains open.
