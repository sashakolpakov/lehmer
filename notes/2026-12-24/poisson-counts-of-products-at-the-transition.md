# Poisson counts of products at the transition

## The fraction of the prime cycle reached

Take an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$. Set

~~~math
      A=\sum_{j=0}^{n-1}\{0,x^j\},\qquad
      B=A\setminus\{0\},\qquad N=|B|,\qquad S=\ln|A|.
~~~

Suppose there is a nontorsion algebraic unit $\alpha$ whose minimal polynomial vanishes at $x$ modulo $p$, with degree $d\to\infty$ and log Mahler measure $H$ satisfying

~~~math
                      T=nH+d\ln n=o(\ln p).
~~~

As in the [second moment estimate](a-projective-bound-for-small-rational-slopes.md#two-terms-in-the-collision-count), this includes every prime with $S=o(n(\ln\ln n/\ln n)^{3/4})$ and the retained near-minima with $S/n\to0$ at any speed.

Choose $u$ uniformly in $`\mathbb F_p`$. For $y\in B$ let $`[u/y]_p`$ denote the representative in $`\{0,\ldots,p-1\}`$. For any fixed disjoint bounded intervals $`J_1,\ldots,J_m`$ in $(0,\infty)$, the counts

~~~math
          Y_j=\#\{y\in B:(N/p)[u/y]_p\in J_j\}
~~~

**converge jointly, with all fixed moments, to independent Poisson variables of means $`|J_j|`$.** We allow an excluded left endpoint zero. For $`I_M=\{1,\ldots,M\}`$ and $MN/p\to t\in(0,\infty)$ this gives, for every fixed $l\ge0$,

~~~math
 \boxed{\begin{aligned}
 \frac1p\#\{u:\#\{(i,y)\in I_M\times B:iy=u\}=l\}
                     &\longrightarrow e^{-t}\frac{t^l}{l!},
                   \\ \frac{|I_M B|}p &\longrightarrow 1-e^{-t}.
 \end{aligned}}                                                         \tag{1}
~~~

At $M=\lfloor p/N\rfloor$ the limiting fraction is about $0.63212$. The proof counts all short relations with multiplicity, including those at exceptional tuples. Bounding the fraction of exceptional tuples alone would not control the moments.

## A finite relation count

Fix an integer $k\ge1$ and a constant $C>0$. Use ordered tuples $`(y_1,\ldots,y_k)\in B^k`$ with $`y_i\ne\pm y_j`$ whenever $i\ne j$. We prove

~~~math
 \boxed{\displaystyle
 \sum_{(y_1,\ldots,y_k)}
   \#\left\{h\in\mathbb Z^k:0<\|h\|_\infty\le CN,\quad
                      \sum_{i=1}^k h_i/y_i=0\bmod p\right\}
                          =o(N^k).}                                    \tag{2}
~~~

In particular the **mean number** of nonzero relations tends to zero.

This gives a test entirely in the original prime group. Take $C=1$ and at each dyadic length $n=2^j$ take just one input minimizing $S$ among eligible $n$-bit inputs, breaking ties arbitrarily. Uniform exponential growth is equivalent to the existence of a fixed $k$ for which the sum on the left of (2) is at least $N^k$ at every sufficiently large such length.

Indeed under uniform growth take $k$ with $N^k>p$ eventually. On every admissible tuple two distinct vectors in $`\{0,\ldots,N\}^k`$ have the same reciprocal sum, producing both signs of a nonzero relation. The number of tuples is $(1-o(1))N^k$. Conversely failure of uniform exponential growth gives [vanishing dyadic minima](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) and [arbitrarily late retained inputs](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds), where (2) applies to every fixed $k$. A uniform lower bound in this test is still open.

## Two estimates on a new entry

Binary readings at $\alpha$ and $x$ correspond bijectively by the norm test. We have $N=p^{o(1)}$ by packing. Also

~~~math
           nH\le S,\qquad d\ln(1+\lfloor n/d\rfloor)\le S,
           \qquad d=o(S),\qquad \ln n=o(S).
~~~

Use the [binary lower bound (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md) since $H\to0$ and $n/d\to\infty$, and the [disjoint bases count](../2026-12-15/an-explicit-all-prime-bound-for-ordinary-binary-words.md#many-distinct-sums-from-consecutive-bases). For the last estimate use $\ln n=\ln d+\ln(n/d)$.

**Variable coefficients.** Given $r$ fixed residues $`a_1,\ldots,a_r`$ and any fixed $D>0$, at most $N^{o(1)}$ elements $z\in B$ satisfy

~~~math
           h_0+\sum_{j=1}^r h_j a_j z=0\bmod p,\qquad
           |h_j|\le N^D,\qquad h_0\ne0                                \tag{3}
~~~

for some integers $`h_0,\ldots,h_r`$ in those bounds. The estimate is uniform in the residues. Use the [one-variable proof of (9)](large-digit-boxes-from-a-fixed-number-of-signed-sums.md#a-range-at-every-prime-without-minimizing) with $`1,a_1 Z,\ldots,a_r Z`$. The combination is a nonzero polynomial because of the constant term. To detail why the same proof works under our hypotheses, its box has log side $DS$, and the number of rows used is $`m_0=\lceil 8(r+1)D dS/\ln p\rceil+2(r+1)+1`$. The determinant comparison uses $T=o(\ln p)$ and $`m_0=o(d)`$. The final log count is

~~~math
     O_{r,D}\big(d+m_0(T/d+\ln n)\big)=o(S),
~~~

since $T/d\le S/d+\ln n=o(S)$ and $d\ln n\le T$. These are the only size comparisons there involving the choice of lift.

**Fixed coefficients.** For any $`a,b,c\in\mathbb F_p^\times`$,

~~~math
        \#\{(y,z)\in B^2:a/y+b/z=c\}\le N^{o(1)}.                    \tag{4}
~~~

To prove this take two distinct solutions if available. Their rows $(z,y,-yz)$ are independent modulo $p$ because the projective row recovers the pair. Lift the entries using their binary readings and take the cross product of the two lifted rows, say $(a',b',c')$. Its reduction is a nonzero multiple of $(a,b,c)$. All solution rows are orthogonal to this cross product upstairs. Indeed the corresponding determinant reduces to zero and has absolute norm at most $`6^d e^{4T}<p`$ by bounding each entry using $`W_\sigma=n\max(1,|\sigma\alpha|)^n`$ for each embedding $\sigma$. With the lifts denoted by the same letters we obtain

~~~math
                      (c'y-a')(c'z-b')=a'b'\ne0 .
~~~

The right side is integral with log absolute norm $O(T)$ by the same embedding bounds.

Here are details of the divisor estimate when $d\ln n$ may be large compared with $S$. Work in the maximal order of $\mathbb Q(\alpha)$. By the [small prime ideal estimate (2)](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit) there are $O(d)$ prime ideals of norm at most $\sqrt d$. The remaining prime ideals dividing $(a'b')$ occur with total multiplicity

~~~math
           O(T/\ln d)=O(d+S/\ln d)=o(S).
~~~

Use $d\ln n=d\ln d+d\ln(n/d)$ for the equality. Thus there are $o(S)$ places including these prime divisors and all archimedean places.

Apply the [valuation profile bound (5)](valuation-profiles-from-high-moments-of-sums.md#a-profile-bound-for-an-arbitrary-finite-set) to the set of first factors $`F=\{c'y-a'\}`$ from solutions, at those places. For fixed $l\ge2$, the log number of profiles is bounded by

~~~math
       \frac{\ln|lF|}{l}+o(S)
                 \le \frac{\lceil\log_2(l+1)\rceil}l S+o(S).
~~~

Indeed $lF$ is contained in a translate of a dilation of $lA$ upstairs, and binary expansion of digits up to $l$ gives the bound. Let $l$ grow after the limit in $n$. Equal profiles give the same principal ideal by divisibility, and the ratios to a fixed factor are units of modulus at most two at every embedding. There are at most $5^d$ such units by packing in the maximum norm, since the difference of distinct algebraic integers has absolute norm at least one. Each first factor determines both entries. This proves (4).

## Counting the relations by rank

Fix a tuple in (2). Take the rational span of all its modular relations with $`\|h\|_\infty\le N^2`$. Its dimension $s$ is less than $k$. Otherwise an integer determinant nonzero over the rationals would vanish modulo $p$ while having absolute value at most $`k!N^{2k}<p`$. For $s=0$ there is nothing to count. Put $r=k-s$.

Let $\lambda$ be the least radius in the maximum norm at which $s$ independent relations occur. Choose $s$ such relations at this radius and any invertible minor on $s$ columns. All nonzero minors involved have absolute value less than $p$. By Cramer's rule the $s$ pivot reciprocals are linear combinations of the $r$ free reciprocals, with rational coefficients of numerator and denominator at most $s!\lambda^s$ in absolute value. These equalities hold in the prime field, and each row has a nonzero coefficient.

For each tuple the count in (2) is

~~~math
                   O_{k,C}\big(N^s/\min(N,\lambda)\big).             \tag{5}
~~~

Indeed let $L=\min(N,\lambda)$. Cover the part of the $s$-dimensional span inside the counting box by $`O_{k,C}((N/L)^s)`$ patches of diameter strictly less than $L$, using a Euclidean net. In each patch differences of counted vectors have rank at most $s-1$ by the definition of $\lambda$. The integer points being counted are at mutual distance at least one. Packing in their affine span gives $`O_k(L^{s-1})`$ points per patch. All counted vectors lie in the span since $CN\le N^2$ eventually.

Fix $`0<\delta<1/(10k^3)`$. Separate three cases.

1. **Large radius, $\lambda\ge N^\delta$.** Choose the free indices and their values in $`O_k(N^r)`$ ways. For each pivot $z$ the relation after clearing the determinant has form (3), with $`a_j`$ the free reciprocals and $D=2k+1$. Thus there are at most $N^{r+o(1)}$ tuples. By (5) their contribution is $O(N^{k-\delta+o(1)})$.

2. **Small radius and a pivot using at least two free entries.** There are $`O_k(N^{2s^2r\delta})`$ possible rational coefficient matrices since each of the $sr$ entries has numerator and denominator bounded by $s!N^{s\delta}$. For a fixed matrix, fix the other $r-2$ free variables and then the value of the designated pivot. The remaining equation is $a/y+b/z=c$ with $a,b\ne0$. For at most one pivot value, $c=0$, allowing at most $N$ choices of $(y,z)$. All other pivot values allow at most $N^{o(1)}$ choices each by (4). Once the free entries are fixed, every other pivot is determined. Thus there are $`O_k(N^{r-1+o(1)})`$ tuples per matrix. Multiplication by the number of matrices and the bound $`O_{k,C}(N^s)`$ in (5) gives $o(N^k)$.

3. **Small radius and one free entry per pivot.** Fix the indices and which free entry each pivot uses. Now the coefficients are ratios in $B/B$. Write $h$ for their maximum rational height after canceling common factors. These heights coincide with the least heights modulo $p$ since $`2(s!N^{2s\delta})^2<p`$. We have $h\le s!\lambda^s$. At height one the tuple is inadmissible because a pivot would agree up to sign with a free entry.

For the third case put $Q=\lfloor e^{(\ln p-2T)/d}/4\rfloor$ as in the [sum over distinct slopes](a-projective-bound-for-small-rational-slopes.md#summing-the-errors-by-distinct-slopes). If $h>Q$, group by $`U<h\le2U`$ with $U=2^jQ$, $j\ge0$. The [projective bound (1)](a-projective-bound-for-small-rational-slopes.md#how-many-different-slopes-can-occur) gives only $U^{o(1)}$ possible lists of ratios, uniformly in $U$, because $s$ is bounded. Each list gives at most $N^r$ tuples. By (5) this range costs

~~~math
        \ll_{k,C} N^k\sum_{j\ge0}(2^jQ)^{-1/s+o(1)}
                                  =o(N^k),
~~~

using $`h^{1/s}\ll_k\lambda`$ and $`h^{1/s}\ll_k N`$.

If $2\le h\le Q$, all the specified ratios lift to the same rationals in the number field. At each height there are $`O_k(h^{2s})`$ lists. For a pair attaining height $h$ the [divisibility bounds (1)](off-diagonal-products-from-common-integer-multiples.md#a-residue-class-and-a-block-of-positions) give at most $N(2/3)^d$ choices if $`h<d^{10}`$ and at most $Ne^Hh^{-d/2}$ otherwise. This works also for a negative ratio since one of the two entries is divisible by $h$. The remaining free entries have at most $N^{r-1}$ choices. After (5) the cost divided by $N^k$ is

~~~math
        \ll_{k,C} d^{10(2s+1)}(2/3)^d+
                   e^H\sum_{h\ge d^{10}}h^{2s-d/2}=o(1).
~~~

This completes (2). The same argument before (5), using (3) for every positive rank, shows that at most $N^{k-1+o(1)}$ tuples have any nonzero relation of size at most $N^2$.

## From relations to factorial moments

For fixed $k$ assign one of the intervals to each of $k$ positions, allowing repeated assignments. To calculate the corresponding mixed falling factorial moment, sum the joint hit probabilities over ordered tuples of distinct elements of $B$. Opposite elements cannot both hit, since the intervals are positive and bounded, so only tuples in (2) are needed.

For a rank-zero tuple the probability equals

~~~math
             N^{-k}\left(\prod_{i=1}^k |J_{j(i)}|+o(1)\right)         \tag{6}
~~~

uniformly, with $j(i)$ the interval assigned to position $i$. Indeed squeeze the indicators by nonnegative smooth compactly supported functions with arbitrarily close integrals. For such a function $f$ use the periodization $`\sum_{a\in\mathbb Z} f(N(t+a))`$, whose Fourier coefficients are $N^{-1}\widehat f(h/N)$ in turns. The upper approximation may wrap across zero, which preserves the inequality. Take the lower functions supported inside the positive intervals. The absolute sums of the Fourier coefficients are bounded and the tails past $N^2$ are $`O_{f,D}(N^{-D})`$ for every fixed $D$. Averaging at $`t=[u/y_i]_p/p`$ over $u$ leaves only modular relations. Up to that cutoff only the constant term survives. Taking $D>k$ and squeezing proves (6).

The positive-rank tuples require a bound with a fixed frequency cutoff proportional to $N$. Choose $R>1$ larger than every interval endpoint and let $L=\lfloor N/(4R)\rfloor$. On $0\le t\le R/N$,

~~~math
         \frac{\pi^2}{4L^2}
                     \left|\sum_{a=0}^{L-1} e^{2\pi\mathrm i a t}\right|^2
                          \ge1
~~~

by the sine formula. This nonnegative majorant has Fourier coefficients bounded by $`O_R(1/N)`$ and supported in $`|h|\le N`$. Multiplying and averaging shows that the sum of probabilities over positive-rank tuples is at most a constant times $N^{-k}$ times their number plus the same factor times the count in (2) with $C=1$. Both contributions tend to zero.

Thus every mixed factorial moment tends to the corresponding product of powers of interval lengths. These moments determine the independent Poisson laws, since their joint moment generating function is finite in a neighborhood of zero. The method of moments proves the assertion. For (1) use $(0,t]$ and squeeze a moving endpoint between $t-\eta$ and $t+\eta$ before sending $\eta$ to zero.
