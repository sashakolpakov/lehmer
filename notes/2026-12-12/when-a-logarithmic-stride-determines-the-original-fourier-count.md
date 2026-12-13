# When a logarithmic stride determines the original Fourier count

Put $n=\lceil\log_2p\rceil$ for an odd prime $p$. At a multiplier $x\ne0$, take only the sites $0,g,2g,\ldots,(r-1)g$ of the original binary word, where $r=1+\lfloor(n-1)/g\rfloor$. For $0<t<1$ fixed, let $N_{t,g}$ count the nonzero frequencies $h$ with
```math
                 \prod_{j\lt r}|\cos(\pi h x^{gj}/p)|\ge t.
```
Suppose $x$ is a reduction of a **fixed** nontorsion algebraic unit $\alpha$ of Mahler measure $1<M<2$. At every sufficiently large reducing prime and every choice of root, if $g/\log n\to C\in(0,\infty)$, then
```math
   -\frac1n\log(N_{t,g}/p)
    =\min\left\{\frac{\log M}{e_g},\frac{1}{2C}\right\}+o(1),
   \qquad e_g=[\mathbb Q(\alpha):\mathbb Q(\alpha^g)].                  \tag{1}
```
Here and below unspecified logarithms are natural. For prime strides tending to infinity, $e_g=1$ eventually. Thus when $C\log M\le1/2$, sampling only $\asymp n/\log n$ sites recovers the exponential rate of the full Fourier count. For larger $C$ the number of sampled circle coordinates limits the exponent. The sampled binary word itself has at most $2^r$ values. [Full-word count](counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md)

## The minimum coefficient of a collision

Let $P_g$ be the primitive minimal polynomial of $\beta=\alpha^g$ and write $d=[\mathbb Q(\alpha):\mathbb Q]$. The minimum of $`\|F\|_\infty`$ over nonzero integer polynomials of degree below $r$ vanishing at $x^g\bmod p$ satisfies
```math
 (1-o_\alpha(1)) M^{g/e_g}\le
          \min_F\|F\|_\infty\le 2^d M^{g/e_g}.                          \tag{2}
```
All conjugates of $\beta$ occur with multiplicity $e_g$ in the powered list of the conjugates of $\alpha$. Consequently $M(P_g)=M^{g/e_g}$. Since $P_g$ is monic and has degree at most $d<r$ eventually, its coefficient sum is at most the asserted upper bound. Any candidate up to that height is a native collision: if $F(\beta)\ne0$, its integer norm in $\mathbb Q(\alpha)$ is bounded by $`(r\|F\|_\infty)^d M^{g(r-1)}<p`$ for large $p$, since $M<2$ and $g=O(\log n)$. An actual modular zero would make $p$ divide the norm.

Write a native relation as $F=P_g Q$ with nonzero integral $Q$. Factor out the linear terms of $P_g$ whose roots have modulus different from one. For every finite coefficient sequence $V$ the reverse triangle inequality gives $`\|(T-z)V\|_\infty\ge ||z|-1|\,\|V\|_\infty`$, since the shift preserves the sup norm. The remaining monic factor times $Q$ has leading coefficient a nonzero integer. Therefore
```math
  \|F\|_\infty\ge
  \prod_{P_g(z)=0,\ |z|\ne1} ||z|-1|=(1-o_\alpha(1))M^{g/e_g}.
```
The last estimate is uniform as $g\to\infty$, because each factor comes from a fixed conjugate raised to the $g$-th power. Two distinct conjugates can become equal at a prime power exponent $g$ which is itself prime only when their quotient has order $g$. The fixed list excludes this at all sufficiently large primes $g$. This proves (2).

## A finite-group estimate with bounded digits

The upper bound for the count works for any list $a_1,\ldots,a_s$ in $\mathbb F_p$. Suppose the sums on the list with digits $0,\ldots,H$ are all different, with integer $H\ge2$. Write $U(h)=\prod_i |\cos(\pi h a_i/p)|$. Then
```math
 \frac1p\#\{h:U(h)\ge t\}\le
     \left[\frac{K}{H}\left(1+K H^2\log(1/t)/s\right)\right]^s        \tag{3}
```
with $K$ absolute. Give each digit $j$ probability proportional to $v^j$, $v=e^{-1/H}$. Its Fourier transform at $z=e^{2\pi i\theta}$ is $(1-v)(1-(vz)^{H+1})/((1-vz)(1-v^{H+1}))$. For centered $\theta$ its squared modulus is at least $(1+K H^2\theta^2)^{-1}$, using $|1-(vz)^{H+1}|\ge1-v^{H+1}$. The sum of squared digit probabilities is at most $K/H$. By independence, injectivity and Parseval, the average squared transform of the whole bounded-digit word is at most $(K/H)^s$. On each tested frequency, $\sum_i\theta_i^2\le\log(1/t)/2$ since $|\cos(\pi u)|\le e^{-2u^2}$. The product of the preceding lower bounds is at least $(1+K H^2\log(1/t)/s)^{-s}$ by the arithmetic–geometric mean inequality. This proves (3).

Apply (3) with $s=r$ and $H=\lfloor\min(M^{g/e_g}/3,\sqrt r)\rfloor$. Injectivity follows from (2), since a difference of bounded digits has height at most $H$. The right side is $(K_t/H)^r$. Here $rg/n\to1$ and $r\log r/n\to 1/C$. This proves the lower estimate for the exponent in (1).

## Matching lower bounds on the number of frequencies

For an arbitrary list of $r$ sites, partition its $r$-dimensional phase torus into at most $(K_t\sqrt r)^r$ rectangular boxes of coordinate diameter $c_t/\sqrt r$. Differences of frequencies in the same box have product at least $t$ by the quadratic lower bound on $\log|\cos(\pi u)|$ near zero. Cauchy–Schwarz and division by $p$ bound the number of differences including zero below by $p(K_t\sqrt r)^{-r}$. The zero term costs $1/p$ in normalized counts.

A second bound uses the native word. For $k$ independent copies of the binary row, its native support has size
```math
        O_\alpha\big((1+kr)^d M^{g(r-1)/e_g}\big).
```
Indeed in each embedding of $\mathbb Q(\beta)$ the radius of its values is at most $kr\max(1,|\sigma\beta|)^{r-1}$. The values lie in the maximal order. Enlarge the rectangular Minkowski box by a fixed fundamental domain of that order and compare volumes. The constants may be made uniform in $g$ since the fixed number field $\mathbb Q(\alpha)$ has only finitely many subfields. Complex conjugates count twice in the volume. Reduction only decreases the number of sums. Thus Parseval and Cauchy–Schwarz bound $\mathbb E_h U(h)^{2k}$ below by the reciprocal of this support bound. Take $k=\lceil K_t n\rceil$ so that $t^{2k}<e^{-2n}$. Removing the part $U<t$ and the zero frequency gives $N_{t,g}/p\ge\exp(-n\log(M)/e_g-O_{\alpha,t}(\log n))$ up to a bounded multiplicative constant for large $n$. This contribution dominates $1/p$ exponentially. Combining the two estimates gives exactly the other inequality in (1), including when the first torus bound alone is smaller than $1/p$.

## A prime-field injectivity test equivalent to the ordinary counting problem

Fix $a=1/8$. Say that $x$ is eligible when its order is at least $(\log_2p)(\log_2\log_2\log_2p)$. The following assertion is equivalent to Lehmer's conjecture, hence to the exponential lower bound for ordinary binary sums with the published exceptional-prime quantifiers.

There is a constant $C>1$ such that for each $\epsilon>0$ there is $0<b<1/(3C)$ with the following property outside $O_\epsilon(X^\epsilon)$ primes in each large dyad $[X,2X)$. For every eligible $x$ there is a prime $g\in[C\log n,2C\log n]$ such that all the sums
```math
    \sum_{j=0}^{m-1} c_j x^{gj},\qquad
    0\le c_j\le\lfloor n^a\rfloor,\quad m=\lfloor b n/\log n\rfloor,
                                                                         \tag{4}
```
are distinct modulo $p$. Every sampled exponent is below $n$. This injectivity gives $(1+\lfloor n^a\rfloor)^m=\exp((ab+o(1))n)$ distinct bounded-digit sums and, by (3), a power saving in the fixed-threshold Fourier count for this one row. The digits and number of sites in (4) are part of the test. Its equivalence to the original binary problem uses the following lifting argument. [Original binary counting problem, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

For a dyad split into its at most two possible widths. Make a catalogue of the primitive irreducible factors of all nonzero $F(T^g)$ with $\deg F<m$ and coefficient height at most $H=\lfloor n^a\rfloor$, over the tested primes $g$. Delete contents before factoring, which loses no root modulo $p>H$. The number of factors counted with repetitions is at most $n^{O_C(1)}(2H+1)^m$, their degrees are at most $2C m\log n$, and their individual Mahler measures are at most $H\sqrt m$ by multiplicativity, Jensen and Parseval. Each pair of distinct primitive factors, normalized to positive leading coefficient, has a nonzero integer resultant with log absolute value $O_C(n^2)$, by $|z-w|\le2\max(1,|z|)\max(1,|w|)$ in the root product. Remove the dyadic prime divisors of all these resultants. The count is $\exp((2ab+o(1))n)$, hence at most $O_\epsilon(X^\epsilon)$ for sufficiently small $b$. This last bound is an upper bound throughout.

At any remaining prime where (4) fails for all strides, the polynomials witnessing the collisions have one common irreducible factor $P$ marking $x$. Indeed factors marking $x$ cannot be distinct after the exclusions. Take $P(\gamma)=0$. This is no monomial, and $\deg P\le2Cb n$. If $P$ is cyclotomic of index $q$, the order of $x$ divides $q$, so $\deg P=\varphi(q)\ge\varphi(\mathop{\rm ord}_p x)\gg n$ by eligibility and the totient lower bound. Choose $b$ small enough to exclude this. [Rosser and Schoenfeld, Theorem 15](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=25)

For a generator $\gamma$ of a degree-$`d'`$ number field, the product of $g-1$ over primes $g$ with $\mathbb Q(\gamma^g)\ne\mathbb Q(\gamma)$ is at most $d'$. For completeness, let $B=\mathbb Q(\gamma^g)$ and let $e=[\mathbb Q(\gamma):B]\le g$. If $1<e<g$, taking norms and using Bézout gives a $g$-th root of $\gamma^g$ in $B$, so the larger field contains a nontrivial $g$-th root of unity. If $e=g$ and the larger field contains no such root of unity, its prime-degree extension of $B$ is nonnormal. The subextension obtained by adjoining its own roots of unity to $B$ is Galois, hence is just $B$. Thus this $g$ divides the degree of the larger field over its cyclotomic subfield. For primes dividing the number of roots of unity, the product of their $g-1$ divides the degree of that cyclotomic subfield. Multiplication gives the stated bound. [Field-degree product](which-prime-strides-can-keep-the-original-binary-word-slow.md#a-degree-bound-shared-by-all-generators-of-one-number-field)

By the prime number theorem the product of $g-1$ for all primes in the tested interval is $n^{C+o(1)}>\deg P$. At a prime preserving degree, the absolute logarithmic height and the power rule give
```math
  \log M(P)=\frac{1}{g}\log M(\gamma^g)
       \le\frac{\log(H\sqrt m)}{g}
       \le\frac{a+1/2+o(1)}{C}.                                        \tag{5}
```
Here $\gamma^g$ is a root of the witnessing $F$. The power rule applies also to nonintegral roots. A nonunit has $M\ge2$. Under Lehmer let $h>0$ be an absolute lower bound for $\log M$ over nontorsion algebraic units, decreasing it to at most $\log 2$. Taking $C>(a+1/2)/h$ as well as $C>1$ gives a contradiction. This proves the implication to (4). Unconditionally a failure of (4) at a surviving prime produces the specific nontorsion factor in (5).

Conversely, if Lehmer fails, for any proposed $C>1$ take one nontorsion unit of log measure strictly below $a/(2C)$. At its completely split primes its scalar reductions are eligible except for a density-zero subset, by excluding divisors of the norms of $\alpha^j-1$ for low orders. Each $P_g$ has degree at most the fixed $d$ and height $\le2^d M^g<n^a$ at all the tested strides once $n$ is large. At every $b>0$ it witnesses a failure of (4) at all these strides. This positive-density family contradicts the asserted size of the exceptional set, taking for example $\epsilon=1/2$. [Positive-density reductions and their orders](https://arxiv.org/pdf/1810.13363#page=4)

The identical equivalence holds if one replaces full injectivity in (4) by the existence of a prime stride in the same interval with $N_{1/2,g}\le p^{1-\delta_\epsilon}$ for some $\delta_\epsilon>0$. Injectivity implies the spectral bound by (3), since the full strided subword has at least the $m$ sites in (4) and the omitted factors are at most one. Conversely a fixed unit of sufficiently small log measure defeats the proposed saving at every tested stride by the uniform native moment lower bound above. No comparison with an independently restarted length-$`n`$ word at $x^g$ is needed.

## An unconditional range with nearly every prime stride

Put $h_n=(\log\log n/\log n)^3$ and $G=A\log n/h_n$, with $A$ a sufficiently large absolute constant. For some absolute $b_0>0$, outside $X^{o(1)}$ primes in each dyad, for every eligible $x$ the product of $g-1$ over prime strides $G\le g\le2G$ where the digit box in (4) fails with $m=\lfloor b_0 n/G\rfloor$ is $O(n)$. Hence all but $O(\log n/\log G)$ among the $\asymp G/\log G$ strides give complete injectivity and at least $\exp(c n h_n)$ distinct bounded-digit sums inside the original time window. The fraction of nonzero frequencies passing any one such successful row at fixed $t$ is at most $\exp(-c' n h_n)$ for all sufficiently large $n$ (with the starting threshold depending on $t$). These exponents have the largest possible order $r\log r$ for a fixed-threshold test at this sampling rate, by the torus pigeonhole lower bound.

To prove the claim, use the same catalogue with these parameters. Its exceptional count is $\exp(O(nh_n))=X^{o(1)}$. If at least one stride fails, all failed strides have the same nontorsion factor of degree at most $2b_0 n$, with the cyclotomic case excluded by decreasing $b_0$. Dobrowolski's bound gives $\log M(P)\ge c_0 h_n$ there, including bounded degrees by Northcott and nonunits by their constant gap. At a failed stride preserving degree the upper bound is at most $(a+1/2+o(1))h_n/A$, a contradiction for sufficiently large $A$. Apply the field-degree product to the failed strides. The height and length satisfy $H^2=o(m)$, so (3) proves the fixed-threshold statement. Obtaining a fixed positive exponent at logarithmic strides without assuming a Mahler gap remains open. [Dobrowolski's degree-dependent lower bound](https://doi.org/10.4064/aa-34-4-391-401)
