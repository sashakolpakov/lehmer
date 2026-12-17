# The ordered cross ratios with exceptional binary subset growth

For a prime $`p`$ put $`n=\lceil\log_2p\rceil`$ and let $`Y_n(x)`$ count the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Write $`F_0=0,F_1=1`$ for the Fibonacci initial conditions and $`\varphi=(1+\sqrt5)/2`$.

**Theorem.** There exist absolute constants $`\eta,c,C>0`$ such that, outside at most $`X\exp(-c\ln X/\ln\ln X)`$ primes in each sufficiently large interval $`X<p\le2X`$, the following holds simultaneously. Take four distinct nonzero residues $`a,b,c_1,d`$, each satisfying $`Y_n\le e^{\eta n}`$. In their given order let $`t=(a-c_1)(b-d)/((a-d)(b-c_1))`$. Then

~~~math
 \begin{array}{ll}
 t=-1 &: Y_n(t)=n+1,
 \\ t^4-3t^2+1=0 &: Y_n(t)=F_{n+3}-1,
 \\ \text{otherwise} &: Y_n(t)\ge p\exp(-C\ln p/\ln\ln p).
 \end{array}                                                       \tag{1}
~~~

The equations in the first column are in the prime field. Thus $`\ln\varphi`$ is the sharp lower exponential rate for a nonharmonic ordered cross ratio in this family. Four consecutive fifth roots of unity realize that rate at infinitely many retained primes. The maximizing ordering already gives the third bound at the larger explicit input threshold $`1/55`$. [The six orderings and the pentagon example](near-full-binary-subset-growth-at-a-cross-ratio-of-four-slow-multipliers.md)

## A cross ratio of units of sufficiently small height

At a sufficiently small fixed exponent $`\eta`$, the inputs lift at one common place above $`p`$ to algebraic units $`u_i`$ of arbitrarily small prescribed absolute logarithmic height $`h_0>0`$. For orders below $`n`$ choose roots of unity. Otherwise the full-width inverse gives a marked unit with log Mahler measure $`O(\eta)`$, and its absolute height is no larger. The degrees remain $`O(\ln X)`$ and the Mahler measures are at most two. The input threshold $`\eta`$ is absolute once $`h_0`$ is fixed. [Full-width inverse and marked unit](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

Write $`N=(u_1-u_3)(u_2-u_4)`$, $`D=(u_1-u_4)(u_2-u_3)`$ and $`\lambda=N/D`$. All differences are nonzero at the marked place. Suppose a binary word collision occurs at $`\lambda`$ at some width. The difference polynomial, after dividing by a monomial, has leading and constant coefficients $`\pm1`$ and coefficients in $`\{-1,0,1\}`$. Thus $`\lambda`$ is a unit and all its conjugates $`z`$ satisfy $`1/2<|z|<2`$, by the geometric-series bound for a root and its inverse.

Choose $`h_0=e^{-125}`$. In the joint number field, give each complex embedding equal probability. At one embedding put $`T=\sum_i|\ln|u_i||`$, using the embedded values, so that $`\mathbb ET\le8h_0`$. The determinant with rows $`(1,u_i,\overline u_i,|u_i|^2)`$ gives

~~~math
   2|D|^2|\mathop{\mathrm{Im}}z|
        =|N\overline D-\overline N D|\le12T e^{2T}.                  \tag{2}
~~~

Indeed subtract the first column from the last and expand its cofactors. [Determinant estimate and proof](near-full-binary-subset-growth-at-a-cross-ratio-of-four-slow-multipliers.md)

As $`D`$ is a nonzero algebraic integer, its mean log absolute value is nonnegative. The pointwise bound $`|D|\le4e^T`$ then implies $`\mathbb E\max(0,-\ln|D|)\le\ln4+\mathbb ET`$. Fewer than three percent of the embeddings fail at least one of $`|D|\ge e^{-50}`$ and $`T\le e^{-115}`$, by Markov's inequality and $`(\ln4+8e^{-125})/50+8e^{-10}<0.03`$. On the remaining embeddings (2) gives $`|\mathop{\mathrm{Im}}z|<10^{-5}`$.

Put $`w=(z-z^{-1})^2`$ and $`f(w)=w(w-1)(w-2)`$. At every embedding $`|w|\le(5/2)^2`$ and hence $`|f(w)|<375`$. On the good embeddings take the real $`x`$ of modulus $`|z|`$ with the same sign as $`\mathop{\mathrm{Re}}z`$. Then $`|z-x|\le\sqrt2|\mathop{\mathrm{Im}}z|`$, $`w_0=(x-x^{-1})^2\in[0,9/4]`$, and $`|w-w_0|\le20|z-x|`$ by factoring the difference of squares. On this real interval $`|f|\le45/64`$, by checking the endpoints and the stationary points $`1\pm1/\sqrt3`$. In its complex $`0.001`$-neighborhood $`|f'|<32`$. Thus on the good embeddings $`|f(w)|<3/4`$.

The value $`f((\lambda-\lambda^{-1})^2)`$ is an algebraic integer. If nonzero, its mean log absolute value would be nonnegative, whereas the bounds give at most $`0.97\ln(3/4)+0.03\ln375<0`$. Consequently

~~~math
    (\lambda^2-1)(\lambda^4-3\lambda^2+1)(\lambda^4-4\lambda^2+1)=0.
~~~

The last quartic is incompatible with a collision. Its roots are the signed values of $`(\sqrt6+\sqrt2)/2`$ and its inverse. The square generates $`\mathbb Q(\sqrt3)`$ and the value itself also generates $`\sqrt2`$ by taking the difference with its inverse, up to sign. Thus $`1,\lambda`$ are independent over $`\mathbb Q(\lambda^2)`$. Splitting a signed relation into even and odd exponents would give one for $`\lambda^2`$, which has a conjugate $`2+\sqrt3>2`$. This is impossible. Distinct inputs also exclude $`\lambda=1`$. Therefore when $`t`$ misses the two exceptional equations in (1), its native lift has no signed relation at any width. The uniform fair-word collision estimate in the companion theorem applies simultaneously to every such ordering and proves the last line of (1). [Prime-field transfer](near-full-binary-subset-growth-at-a-cross-ratio-of-four-slow-multipliers.md)

## Exact counts at the exceptional multipliers

For $`t=-1`$ the possible sums are all the integers from $`-\lfloor n/2\rfloor`$ through $`\lceil n/2\rceil`$, giving $`n+1`$ distinct residues for large $`p`$.

At $`\varphi`$ use $`\varphi^2=\varphi+1`$. Replacing the highest adjacent pair of occupied sites $`j,j+1`$ by $`j+2`$ never introduces a duplicate and decreases the number of occupied sites. It yields a word with no adjacent ones. These words have distinct real values: at the largest differing site $`k`$, the total of any nonadjacent set of lower powers is bounded by the finite geometric sum starting at $`\varphi^{k-1}`$ with ratio $`\varphi^{-2}`$, strictly below $`\varphi^k`$. Since the original maximum sum is $`\varphi^{n+1}-\varphi`$, every canonical word uses sites at most $`n`$.

Exactly one of the no-adjacent words on $`0,\ldots,n`$ is absent. This is the alternating set $`n,n-2,n-4,\ldots`$ down to zero or one. If the top site is present and this alternating chain first misses $`n-2j\ge0`$, expand each of its $`j`$ higher powers into the two immediately lower powers. These pairs cover $`[n-2j,n-1]`$ and are disjoint from the unexpanded lower part. The resulting word is on the original $`n`$ sites. If the top site is absent, the original word already works. For the full alternating chain, expanding all but its last term gives all the sites from zero through $`n-1`$ plus an extra $`1`$ when $`n`$ is even. When $`n`$ is odd this gives all sites from one through $`n-1`$ plus $`\varphi`$ in place of $`1`$. Both values exceed the original maximum. There are $`F_{n+3}`$ no-adjacent words on $`n+1`$ sites, proving the native count $`F_{n+3}-1`$.

The roots of $`Z^4-3Z^2+1`$ are $`\pm\varphi,\pm\varphi^{-1}`$. Changing the sign of a multiplier translates the set of binary sums after complementing the odd digits, and inversion reverses and rescales the word. At every sufficiently large prime admitting these roots, the native count survives exactly. Indeed for any signed word $`W`$ of width $`n`$, $`|W(\varphi)|\ll\varphi^n`$ and $`|W(-1/\varphi)|\ll1`$, hence $`|N_{\mathbb Q(\sqrt5)/\mathbb Q}W(\varphi)|\ll\varphi^n<p`$. Vanishing under reduction therefore forces native vanishing. This argument works at every such prime, regardless of the four inputs.

## A bound for each ordering at the explicit input exponent

At $`Y_n\le e^{n/55}`$ the four lifts have heights at most $`h_1=1/50000`$. If $`t\ne-1`$, then every ordering under consideration with this output satisfies $`K_n(t)>e^{0.23n}`$ at the retained primes. Here $`K_n`$ denotes the reciprocal fair collision probability.

Expand $`N-\lambda D=0`$ as eight signed nonzero monomials. Inverting each monomial gives a sum $`(N-\lambda^{-1}D)/(u_1u_2u_3u_4)\ne0`$. Each input appears four times, as does the output. Beukers and Zagier's height theorem gives

~~~math
       \tfrac12\ln\varphi\le4\sum_i h(u_i)+4h(\lambda),\qquad
       h(\lambda)\ge(\ln\varphi)/8-4h_1>1/18 .
~~~

If the output has a signed-word relation it is an algebraic unit. Its Mahler measure is at least the plastic number $`\theta`$, the real root of $`T^3-T-1`$. For nonreciprocal units this is Smyth's theorem. For reciprocal ones of degree at least six it follows from the height estimate, since $`6/18>\ln\theta`$. An irreducible reciprocal polynomial of odd degree has root $`1`$ or $`-1`$. In degree two a reciprocal nontorsion unit has absolute trace at least three. [Beukers and Zagier, Corollary 2.1](https://people.mpim-bonn.mpg.de/zagier/files/acta/79-2/fulltext.pdf#page=3) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

In the remaining reciprocal quartic case write the polynomial as $`T^2Q(T+T^{-1})`$ with $`Q`$ a monic integer quadratic. Suppose its measure is at most $`4/3`$. If one root $`y`$ of $`Q`$ is real outside $`[-2,2]`$, then $`2<|y|\le25/12`$ and the other root has magnitude at most $`25/12`$ as well, by pairing reciprocal roots. At $`v=2\,\mathop{\mathrm{sign}}(y)`$ one gets $`0<|Q(v)|\le49/144<1`$. If the roots of $`Q`$ are nonreal, the quartic roots form a quartet of moduli $`r,r,1/r,1/r`$ with $`1<r\le\sqrt{4/3}`$. Then $`|\mathop{\mathrm{Im}}y|\le r-1/r`$ gives $`0<|\mathop{\mathrm{disc}}Q|\le1/3`$. Both contradict integrality. Finally when both traces are in $`[-2,2]`$ all roots of the quartic lie on the unit circle, giving a root of unity by Kronecker and contradicting the positive height. Thus the reciprocal quartic even has measure greater than $`4/3>\theta`$.

With $`s=\ln M(\lambda)\ge\ln\theta`$, the native largest binary atom at width $`n`$ is at most $`e^{-nI(s)}`$, where $`I(s)=u\,\mathop{\mathrm{arctanh}}(u)-s`$, $`u=\sqrt{1-e^{-2s}}`$. This increasing function satisfies $`I(\ln\theta)>0.23`$. For example $`\theta>1.324`$ by the defining cubic, and $`I(s)\ge u^2/2+u^4/12+u^6/30`$, from integrating the power series for $`\mathop{\mathrm{arctanh}}u`$ in the equivalent entropy expression. The same bound applies to collision probability. When there is no signed relation the native collision probability is exactly $`2^{-n}`$. The common finite-field transfer adds at most $`p^{-1}\exp(O(\ln p/\ln\ln p))`$ in either case, giving the strict assertion for all sufficiently large retained primes. [Native atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
