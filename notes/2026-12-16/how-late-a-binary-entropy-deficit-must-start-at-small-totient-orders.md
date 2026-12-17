# How late a binary entropy deficit must start at small-totient orders

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`r=\mathop{\mathrm{ord}}_p(x)\ge n`$. Let $`E_w(x)`$ denote minus the logarithm of the largest atom of $`\sum_{j<w}\xi_jx^j`$ for independent fair bits $`\xi_j`$, and put $`h=E_n(x)/n`$. Fix $`C>0`$ and suppose $`\varphi(r)\le Cn`$.

There are positive constants $`A,B,c,h_0`$, depending at most on $`C`$, such that for $`h<h_0`$,

~~~math
  0\le\log 2-\frac{E_w(x)}w\le B e^{-c/h}
      \qquad\left(1\le w\le n\exp[-A h\log\log(3r)]\right).            \tag{1}
~~~

In fact every $`m`$-element subset of *any interval* of this length has largest atom at most $`2^{-m}\exp(Bm e^{-c/h})`$. Its support has at least $`2^m\exp(-Bm e^{-c/h})`$ elements. Consequently, for any fixed $`\epsilon,\eta>0`$, a single nonempty mask in an interval of length $`n/(\log n)^\epsilon`$ whose per-bit log support is at most $`\log2-\eta`$ proves $`E_n(x)\gg_{C,\epsilon,\eta} n`$. These assertions hold for all sufficiently large primes, uniformly in the indicated masks and multipliers. The earlier estimate with width $`n/(10\log n)`$ used a direct resultant comparison for every short signed difference. [Earlier prefix estimate, equation (A)](sieving-cyclotomic-relations-at-the-original-binary-width.md)

More quantitatively, if a nonempty mask contained in an interval of width $`w\le n`$ has per-bit peak entropy (or per-bit log support) at most $`\log 2-\eta`$, then

~~~math
        \frac{E_n(x)}n\gg_C
        \min\left\{1,\frac1{\log(2/\eta)},
                       \frac{\log(n/w)}{\log\log(3r)}\right\}.            \tag{1a}
~~~

Indeed either $`h\ge h_0`$, the width exceeds the range in (1), or $`\eta\le Be^{-c/h}`$. When two different binary words on $`m`$ occupied positions give the same residue, their collision gives a peak deficit of at least $`(\log2)/m`$ on that mask. Formula (1a) then replaces the middle term by $`1/\log(2m)`$ up to an absolute factor.

## The degree forced by the order

For $`h`$ sufficiently small the observed-atom lattice lift provides a monic irreducible nontorsion unit polynomial $`P`$ marked by $`P(x)=0\bmod p`$, with degree $`d\ll nh/\log(2+1/h)`$ and logarithmic Mahler measure $`H\ll h`$. The alternative cyclotomic lift would give $`E_n\gg n`$ because $`r\ge n`$. Fix one such $`P`$ constructed from the moving lattice cutoff. [Observed-atom construction and its degree and measure estimates](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Set $`u=n/d`$, $`L=\log\log(3r)`$ and $`y=u^{1/20}`$. Decreasing $`h_0`$ makes $`u`$ arbitrarily large. The integer cyclotomic sieve for the prime divisors of $`r`$ through $`y`$ gives a polynomial $`G`$ vanishing at $`x`$, all of whose complex roots are roots of unity. Its bounds are

~~~math
 \log\|G\|_1\ll u^{2/5}\log(2u),\qquad
 \deg G\ll \varphi(r)\max\{1,L/\log u\}.
~~~

The degree estimate uses the Mertens bound for the omitted prime divisors. Thus $`d\log\|G\|_1/n\ll u^{-3/5}\log(2u)`$ can be made less than $`(\log2)/4`$. The nonzero integer resultant of $`P`$ and $`G`$ is divisible by $`p`$, while $`\log|\mathop{\mathrm{Res}}(P,G)|\le d\log\|G\|_1+H\deg G`$. Since $`\log p/n\to\log2`$, we obtain $`1\ll_C h\max(1,L/\log u)`$. On further decreasing $`h_0`$ this forces

~~~math
                       d\ge n\exp(-A h L).                               \tag{2}
~~~

In particular a hypothetical sequence with $`h\to0`$ in this order range would require $`d\ge n/(\log n)^{o(1)}`$. Indeed $`r\ll_C n\log\log(3r)`$ by the totient bound. [Sieve polynomial and omitted-prime bounds, equations (2) and (5)](sieving-cyclotomic-relations-at-the-original-binary-width.md#an-integer-polynomial-from-upper-sieve-weights)

## The same polynomial at every mask

Let $`J\subseteq\{0,\ldots,n-1\}`$, $`m=|J|\ge1`$. At any fixed value of a binary word supported on $`J`$ modulo $`p`$, the number of distinct evaluations at a complex root $`\alpha`$ of the moving-cutoff polynomial $`P`$ is at most

~~~math
                             \exp(Bm e^{-c/h}).                           \tag{3}
~~~

Here is how the rank in this count is reduced to $`m`$. The scalar lift chooses a plateau for the length-$`t`$ evaluation-kernel lattice with cutoff $`v=(\log2)(\log p)/(8E_n)\asymp1/h`$. Let $`\pi`$ be the projection off its low span and $`\Gamma`$ the projection of the integer evaluation kernel. Every rank-$`i`$ sublattice of $`\Gamma`$ has covolume at least $`e^{vi}`$. Differences of two words in the same modular fiber project, after zero padding, into $`\Gamma\cap U`$, where $`U`$ is the span of the projected coordinate axes from $`J`$. This is a lattice in its span, with rank at most $`m`$ and with the same lower determinant bounds. The projected fiber lies in one translate, within a ball of radius $`\sqrt m/2`$ around the projected cube center. The weakly stable Gaussian estimate at this rank bounds the number of projected points by $`\exp(mK(1+v)e^{-2v})`$, with an absolute $`K`$. Equal projections give the same value at $`\alpha`$ by the plateau construction. This proves (3). Reduction from $`\alpha`$ to $`x`$ is deterministic. The argument is the mask version of the scalar lifting bound, used here with the observed cutoff and the order-$`r\ge n`$ nontorsion alternative. [Mask lifting and projected Gaussian count](../../research/lehmer-mahler-measure/simultaneous-lifting-of-binary-subset-sums-on-every-mask.md#one-projection-for-the-whole-tuple) · [Moving cutoff and scalar plateau](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

For a mask in an interval of width at most $`d`$, all its native binary sums are distinct, as a nonzero polynomial of degree less than $`d`$ cannot vanish at $`\alpha`$. A shift of the interval scales all sums by a nonzero constant at each multiplier. Thus after shifting to start at zero, (3) bounds the number of words in any modular fiber. This proves (1) and the mask statement by (2). For the fixed-$`\epsilon,\eta`$ criterion, $`L\sim\log\log n`$ and $`h`$ sufficiently small give both $`A h L\le\epsilon\log\log n`$ and $`Be^{-c/h}<\eta`$.

## Progressions whose step is a short fraction modulo the order

Write $`b t\equiv a\pmod r`$ with $`a\ne0`$, $`b\ge1`$, and put $`K=|a|+b`$. Suppose $`|a|\le r/n`$ and $`Kh<h_0`$. Then (1) holds with $`E_w(x^t)`$ in place of $`E_w(x)`$, with error $`B\exp[-c/(Kh)]`$, at every $`w\le n\exp[-A Kh L]`$. It holds for every mask there as well. No inverse of $`b`$ modulo $`r`$ is required.

Indeed split the $`n`$ exponents $`j`$ into congruence classes modulo $`b`$. Within one class the powers of $`x^t`$ become a scalar multiple of powers of $`x`$ spaced by $`a`$. Reversing handles negative $`a`$. A class of size $`m_i`$ is contained in $`1+\lfloor |a|(m_i-1)/n\rfloor`$ consecutive original blocks of width $`n`$. Restricting a block to a mask only increases its largest atom. The largest atom of a sum of independent blocks is at least the product of their largest atoms, by choosing a maximizing value in each block. Summing the block counts over all nonempty classes gives $`E_n(x^t)\le Kh n`$. Finally $`\gcd(t,r)\mid a`$, so $`\mathop{\mathrm{ord}}_p(x^t)\ge r/|a|\ge n`$. Its totient is at most $`\varphi(r)`$ since this order divides $`r`$. This proves the claim by using (1) at $`x^t`$ and enlarging its logarithmic scale to $`L`$. The bounds permit $`n/d`$ to grow when $`hL`$ grows. They leave open a uniform positive original-width rate from $`\varphi(r)\le Cn`$ alone.
