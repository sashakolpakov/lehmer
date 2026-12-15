# How far a winning Graeffe degree can fall at later widths

Let $`P`$ range over monic irreducible integer unit polynomials whose roots are not roots of unity. Write $`P^{[m]}(Y)=\prod_{P(\alpha)=0}(Y-\alpha^m)`$, $`L(F)=\sum_i|[Y^i]F|`$, and $`S_m(P)=2^{\deg P}L(P^{[m]})`$. Set $`G_m=\min_P S_m(P)`$. Suppose $`P`$ minimizes $`S_m`$ and $`Q`$ minimizes $`S_{qm}`$ for an integer $`q\ge2`$. Their degrees $`d`$ and $`h`$ satisfy

~~~math
                    h>\frac{q-1}{2q-1}\,d.
~~~

The bound applies to every pair of ties. At widths $`2m,4m,8m`$ the respective lower bounds are $`d/3,3d/7,7d/15`$. At every multiple with $`2q\ge d+1`$ one has $`h\ge\lceil d/2\rceil`$. The same inequalities hold for cardinalities of the minimizing classes of multipliers in the finite cyclic formulation. [Integer Graeffe minimum](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Equality of degrees and class sizes](reading-the-dyadic-degree-from-ordinary-binary-partitions-in-one-prime-cycle.md)

## Comparison by the exact coefficient loss

Write $`H_R=\ln M(R)`$ for log Mahler measure and $`e_m(R)=\ln L(R^{[m]})-mH_R`$. If $`R`$ has degree $`a`$, then $`0<e_m(R)<a\ln 2`$. For the lower bound, the boundary modulus of a polynomial with at least two occupied exponents is strictly below its coefficient one-norm on an open arc. Integrating its logarithm gives the strict inequality. For the upper bound, multiply $`1+|\alpha|^m\le 2\max(1,|\alpha|^m)`$ over the roots. At least one root has modulus different from one by Kronecker's theorem.

Define $`V_{q,m}(R)=q\ln L(R^{[m]})-\ln L(R^{[qm]})`$. This quantity is nonnegative for every integer $`q\ge2`$. Indeed $`\prod_{\zeta^q=1} R^{[m]}(\zeta Y)`$ agrees with $`R^{[qm]}(Y^q)`$ up to a constant of modulus one. The triangle inequality for the coefficient convolution bounds its one-norm by $`L(R^{[m]})^q`$. Also $`V_{q,m}(R)=q e_m(R)-e_{qm}(R)<qa\ln 2`$.

For $`R`$ of degree $`a`$ the exact score obeys

~~~math
 q\ln S_m(R)-\ln S_{qm}(R)=(q-1)a\ln 2+V_{q,m}(R).
~~~

The left side for $`P`$ is at most the left side for $`Q`$ by the two minimizing inequalities. Consequently

~~~math
 (q-1)(d-h)\ln 2\le V_{q,m}(Q)-V_{q,m}(P)\lt qh\ln 2.
~~~

Rearranging gives the claimed strict degree bound. For odd $`d`$ and $`2q\ge d+1`$ its right side reaches at least $`(d-1)/2`$. For even $`d`$ the same condition places it strictly above $`d/2-1`$. Integrality gives the half-degree bound in both cases.

There is also an estimate when the later width $`n>2m`$ is arbitrary. If $`Q`$ wins at $`n`$, the two score comparisons and the bounds on $`e`$ give

~~~math
 (d-2h)\ln 2 < m(H_Q-H_P),\qquad n(H_Q-H_P)<(2d-h)\ln 2.
~~~

It follows that $`h>(n-2m)d/(2n-m)`$. In particular every width $`n\ge4m`$ has all its minimizing degrees greater than $`2d/7`$.

## A measure comparison for the first visit to each degree range

Let $`H_D`$ be the least log measure through degree $`D\ge2`$. This finite minimum exists by the coefficient bounds at bounded degree and measure. For every winner of degree $`d\ge8`$ at width $`m`$, comparison with a unit attaining $`H_{\lfloor d/4\rfloor}`$ gives

~~~math
 \frac{d}{m}<\frac{2}{\ln 2}
       \left(H_{\lfloor d/4\rfloor}-H_d\right).
~~~

Indeed the difference of heights times $`m`$ exceeds $`(d-2\lfloor d/4\rfloor)\ln 2\ge(d/2)\ln 2`$ even if one uses the height of the actual winner in place of $`H_d`$. Thus if $`8\le D\le d<2D`$, the first dyadic width $`m_0`$ whose chosen winning degree lies in this range satisfies $`D/m_0<2(H_{\lfloor D/4\rfloor}-H_{2D})/\ln 2`$. All visits to this range together contribute less than $`4D/m_0`$ to the series of winning degrees divided by their dyadic widths, by summing a geometric series starting at $`m_0`$. A uniform bound of order $`(\ln D)^{-4}`$ for the displayed local measure differences would imply a bound of order $`m/(\ln m)^4`$ for all the winning degrees. To see this, split at $`d=\sqrt m`$. The uniform estimate of those local measure differences remains open.

## A block average of class sizes suffices for a positive gap

Put $`c=\ln 2`$, let $`b_j=t_{2^j}/2^j`$ for the least winning degree, and put $`B(k)=\sum_{k\le j<2k}b_j`$. Suppose that $`B(k)/k\le A/k^4`$ at every $`k=2^r`$ from an explicit onset. This allows individual $`b_j`$ in the block to reach $`A/k^3`$. Only the sum within each block enters the proof. With $`H_*`$ the infimum of the log measures and $`\gamma_m=(\ln G_m)/m`$, the [dyadic inequality and explicit degree floor](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes) give, for $`k=2^r`$ past that onset and $`2^k\ge100000`$,

~~~math
 \gamma_{2^k}-H_*\le 3c\sum_{j>k}b_j
   \le 3c\sum_{s\ge0}B(2^s k)\le\frac{24cA}{7k^3},\qquad
 H_*\ge\frac{1}{k^3}\left(\frac{(\ln(kc))^3}{4c^3}-\frac{24cA}{7}\right).
~~~

Any such $`k`$ with $`(\ln(kc))^3>(96/7)c^4 A`$ gives a positive lower bound. The block estimate itself remains to be proved for the unrestricted classes.

A sharper necessary block size follows if $`H_*=0`$. The asymptotic degree floor $`\gamma_{2^k}\ge(9/4-o(1))(\ln(kc)/(kc))^3`$ in the same reference forces

~~~math
 \limsup_{\substack{k\to\infty\\k=2^r}}
    \frac{k^3 B(k)}{(\ln k)^3}\ \ge\ \frac{21}{32(\ln 2)^4}.
~~~

Indeed if $`B(k)\le a(\ln k)^3/k^3`$ eventually on this grid, the block sum bounding the tail is at most $`(8a/7+o(1))(\ln k)^3/k^3`$. This follows by expanding $`(\ln k+s\ln 2)^3`$ and summing $`8^{-s}`$ and its first three moments. Comparison with the degree floor proves the limsup. In particular, a bound $`B(k)=o((\ln k)^3/k^3)`$ on these blocks suffices.

There is a single-series sufficient condition that also allows exceptional blocks. If

~~~math
                    \sum_{j\ge5}\frac{j^3}{(\ln j)^4}\,b_j<\infty,
~~~

then $`H_*>0`$. To prove it, write $`T_k=\sum_{j\ge k}b_j`$. A vanishing gap would give $`T_k\ge a(\ln k)^3/k^3`$ for some $`a>0`$ and all sufficiently large $`k`$ by the dyadic inequality and the explicit degree floor. Put $`w(j)=j^3/(\ln j)^4`$. Its first differences are positive for sufficiently large $`j`$ and asymptotic to $`3j^2/(\ln j)^4`$. For any sufficiently large $`J`$, summing nonnegative terms in either order gives

~~~math
 \sum_{j\ge J} w(j)b_j
   =w(J)T_J+\sum_{k>J}(w(k)-w(k-1))T_k.
~~~

The terms of the last sum would then bound a positive multiple of $`1/(k\ln k)`$ from below, forcing divergence. The exponent four is an endpoint within this family of logarithmic weights for this tail argument. The numerical sequence $`b_j=(\ln j)^3/j^4`$ has a tail asymptotic to $`(\ln k)^3/(3k^3)`$, while $`\sum j^3b_j/(\ln j)^{4+\epsilon}`$ converges for every $`\epsilon>0`$. This comparison concerns the strength of the tail inequality alone.

## The first width beyond the computed table

At every dyadic width the degree-ten benchmark has exactly ten factors of two. Indeed root squaring preserves every coefficient modulo two by the Graeffe identity, and $`L(F)\equiv F(1)\pmod 2`$. The Lehmer trial has $`P_0(1)=-1`$. Consequently a competitor of degree greater than ten can never tie its score at a dyadic width. More generally, the exponent of two dividing the unrestricted minimum is an upper bound for every winning degree. At a strict decrease below the trial at a dyadic width of at least $`64`$, the winning degree is at least $`56`$, so the score deficit is at least the residue of the trial score modulo $`2^{56}`$. At width $`512`$ this integer is $`1634822300840960`$.

The native integer scores therefore encode the first decrease in a generating function over $`\mathbb F_2`$. At every dyadic width $`2^k`$ with $`k\ge6`$, the integer $`G_{2^k}/1024`$ is odd until the first strict decrease. From that width on it is even by [persistence of a strict decrease](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent). Thus $`\sum_{j\ge0}(G_{2^{6+j}}/1024)z^j`$ modulo two is $`1/(1-z)`$ if there is no decrease, or the polynomial $`(1-z^{K-6})/(1-z)`$ if the first one occurs at $`2^K`$. Bounding the degree of that polynomial in the second case remains open.

The degree-ten trial at width $`512`$ has score $`25153118460299486779910222583251224179712`$. Since $`L(P^{[512]})\ge3`$, every tying or improving competitor has degree at most $`132`$. The low-degree classification through $`55`$ appears in the [Graeffe minimum computation](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-unrestricted-coefficients-through-the-ninth-dyadic-width). For each remaining reciprocal even degree $`d`$, a winner must have log measure below $`h_d=(\ln S_{512}(P_0)-d\ln 2)/512`$, where $`P_0`$ is the trial. Applying the [mixed-signature estimate](../2026-12-14/the-exact-cubic-logarithmic-gram-margin-in-all-signatures.md) at $`h_d`$ excludes all degrees above $`102`$. At degree $`102`$ it leaves only $`1\le c\le6`$, with $`c`$ the number of complex conjugate pairs of embeddings of the trace field. Possible degrees still range from $`56`$ through $`102`$ in steps of two. The verifier checks every signature individually, as well as the exact coefficient-loss comparison on all pairs of previously identified dyadic winners through width $`256`$. [Arb and integer verifier](verify_graeffe_512_degree_bounds.py)
