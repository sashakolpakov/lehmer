# Ordinary growth from polynomial covering caps at one multiplier and its inverse

Let $n=\lceil\log_2 p\rceil$ at an odd prime, and take $x\in\mathbb F_p^\times$ of order at least $n$. Write $S$ for the sums of subsets of $1,x,\ldots,x^{n-1}$, and let $b$ be the least positive $k$ with $kS=\mathbb F_p$. Let $B$ be the least digit cap $k$ at which the pairs $(U(x),U(x^{-1}))$ fill $\mathbb F_p^2$, as the coefficients of the same width-$`n`$ polynomial $U$ run through $0,\ldots,k$. Both caps are finite for $x\ne x^{-1}$.

Fix $\kappa\ge0$, $\epsilon>0$ and put $a=\kappa+1/2$. At every sufficiently large eligible prime,

~~~math
 b\le n^\kappa,\quad B\ge n^{\,1+2\kappa+\epsilon}
 \quad\Longrightarrow\quad
 \frac{\ln |S|}{n}
 \ \ge\ \frac{1-2^{-2\epsilon/(a+\epsilon)}}4-o(1).                    \tag{1}
~~~

The error tends to zero uniformly for fixed $\kappa,\epsilon$. The scalar sumset can already cover the field at a small polynomial cap. The second condition tests the same word at the reciprocal multiplier. No collision failing under reversal is required. For the scalar cap alone a complementary bound below treats an arbitrary dense reversal witness.

## Recovering a common reciprocal factor in the two readings

Write $Q=\ln p$. The paired failed-cap theorem at $w=\ln B-\tfrac12\ln\ln(2n)-C_0$ gives $j\le2Q/w$ and a primitive integer polynomial $F$ with degree at most $j$, marking both roots and satisfying

~~~math
             2Q>(n-2j)\ln M(F)+wj .                                    \tag{2}
~~~

Here $w\ge (2a+\epsilon-o(1))\ln n$, so $j=o(n)$ and all the size hypotheses of that theorem hold. In particular $M(F)<\exp(2Q/n)<4$ since $w>4Q/n$. Its low space in the proof consists of the fitting shifts of $F$ and is invariant under word reversal. After deleting any initial monomial the nonzero roots of $F$ are consequently stable under inversion with multiplicity: indeed this polynomial is the common gcd of the low space, up to a power of $T$, and reversal takes the gcd with nonzero constant term to its reciprocal up to a scalar. [Paired failed-cap theorem, equation (3), and the reversal-invariant low space](../2026-12-17/reading-the-infimum-from-two-covering-caps-with-one-prime-size-threshold.md#a-failed-digit-cap-in-one-and-two-dimensions)

Take a primitive irreducible factor $P$ marking $x$, write $d=\deg P$, $H=\ln M(P)$ and normalize its leading sign. If $P$ differs from its reciprocal up to scalars, then $P$ and its primitive reciprocal both divide $F$. Thus $j\ge2d$, $\ln M(F)\ge2H$ and $M(P)<2$, making both end coefficients units. Equation (2) gives $Q>nH+(w-4H)d$. On the other hand the scalar cover at $b$ gives
$Q\le nH+d\ln(C_1nb)$ by packing the integral endpoints in the embedding box. Therefore $w<\ln(C_1nb)+4H$. This contradicts $b\le n^\kappa$ since $2a+\epsilon>1+\kappa$. The marked $P$ is reciprocal. [Scalar packing bound and its proof](../2026-12-17/reading-the-infimum-from-two-covering-caps-with-one-prime-size-threshold.md#identifying-all-native-factors-seen-at-these-caps)

Now (2) gives $2Q>nH+(w-2H)d>nH+d\ln n$ for large $n$. A signed difference of degree below $n$ agreeing at both marked roots must vanish at a complex root of $P$. Otherwise its nonzero integral resultant with $P$ is smaller than $p^2$ in absolute value, and is divisible by $p^2$: the two distinct common roots modulo $p$ give at least two dimensions in the kernel of the reduced Sylvester matrix. This last assertion also holds when a leading coefficient drops, by using the two independent evaluations as left null vectors. Native equality implies agreement at both marks. Hence the pair partition equals the native one. Since the single supports at $x,x^{-1}$ are reversals of each other up to dilation, the native support has at most $|S|^2$ elements. [Two-root resultant divisibility](../2026-12-13/full-binary-partition-lifting-at-twice-the-resultant-degree-threshold.md#two-readings-at-a-reciprocal-source)

If either end coefficient of $P$ has magnitude greater than one, $P$ divides no nonzero signed difference after its end zeros are trimmed. All $2^n$ native binary sums are distinct and $|S|\ge2^{n/2}$. Otherwise $P$ is monic with unit constant term. The next estimate then applies even before distinguishing roots of unity.

## The scalar volume at the same factor

In the power basis of a root $\alpha$ of $P$, let $A$ be the matrix with the vectors of $\alpha^i$ as columns for $0\le i<n$. The zonotope $Z=A[0,1]^n$ contains the fundamental cube since the first $d$ columns are a basis. The lattice points represented with digit cap $b$, together with their disjoint fundamental cells, are contained in $(b+1)Z$. Thus

~~~math
 \begin{aligned}
 p&\le(b+1)^d\mathop{\mathrm{vol}}Z,
 \\ \mathop{\mathrm{vol}}Z&\le\binom nd^{1/2}\det(AA^\mathsf T)^{1/2}
       \le (en/d)^{d/2} n^{d/2}e^{(n-1)H}.
 \end{aligned}
~~~

The zonotope volume is the sum of the absolute maximal minors, so the first volume inequality is Cauchy–Schwarz and Cauchy–Binet. Multiplying the transpose of $A$ by the square Vandermonde evaluation matrix produces the $n$ power evaluations at each conjugate. Hadamard then gives the second volume bound since the absolute discriminant is a positive integer. [Complementary determinant estimate](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

Put $h=nH/Q$, $z=d\ln n/Q$. Here $d=O_\epsilon(n/\ln n)$, hence $d(1+\ln(n/d))=o(n)$ uniformly by monotonicity. The scalar volume and (2) imply respectively

~~~math
          1\le h+az+o(1),\qquad 2\ge h+(2a+\epsilon)z-o(1).
~~~

Eliminating $z$ gives $h\ge\epsilon/(a+\epsilon)-o(1)$. In particular $P$ is nontorsion. The native binary support has logarithm at least $n(1-e^{-2H})/2$ for every such unit. Together with the pair partition and $Q/n\to\ln2$ this gives (1). [Finite native binary growth estimate](../2026-12-15/an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision)

## Examples with the scalar cap already below the word length

Consider $P_0=T^4-T^3-T^2-T+1$. Its expanding root $\beta$ satisfies $1.7<\beta<1.75$, and $M(P_0)=\beta$. In fact its quadratic trace polynomial is $t^2-t-3$; one trace lies above two and one in $(-2,2)$. The root of the former inverse pair has degree four since the latter trace rules out the quadratic discriminant $t^2-4$ being a square in the real trace field. Put $H_0=\ln\beta$.

On a positive proportion of primes one may choose an eligible multiplier with $b<n$ and $B>n^4$. To see this take primes splitting the quartic completely, and exclude primes $p$ for which $p-1$ has more than $(\ln n)^2$ distinct prime divisors. The excluded integers on each dyad $X<p\le2X$ number $o(X/\ln X)$ by $\sum_{j\le2X}2^{\omega(j)}\le\sum_{j\le2X}\sum_{d\mid j}1=O(X\ln X)$. Choose a prime $r$ in $[0.049n/\ln n,0.05n/\ln n]$ not dividing $p-1$, possible by the prime number theorem. If $z$ is a root of $P_0$ modulo $p$, its unique $`r`$th root $x$ is eligible: $`\mathop{\mathrm{ord}}_p z\ge n`$ follows from $2^4\beta^j<p$ for $j<n$. In characteristic zero $P_0(T^r)$ is irreducible for all sufficiently large prime $r$. Indeed a proper factor would give an extension $\mathbb Q(\beta^{1/r})/\mathbb Q(\beta)$ of degree $f<r$, using any root of the factor over a conjugate of $\beta$. The relative norm and $\gcd(f,r)=1$ would give an $`r`$th root in $\mathbb Q(\beta)$; the heights $h(\beta)/r$ and bounded degrees exclude this for large $r$.

Write $t=\lfloor n/r\rfloor$. In the power order of $\beta^{1/r}$, each word separates into $r$ separate words in the order of $\beta$, of widths $t$ or $t+1$. At either cap $K=p^{o(1)}$ growing polynomially in $n$, the scalar ideal has index $p$ and the joint ideal at $x,x^{-1}$ has index $p^2$ by distinctness and interpolation. At either index $p^s$, the radical covering theorem gives coverage if
$nH_0+4r\ln K >sQ+o(n)$ with a positive margin of order $n$. Its error includes $O(r\ln t+r\ln\ln(2r))=o(n)$. Conversely grid packing in each of the $r$ ordinary embedding boxes gives at most $\exp(nH_0+4r\ln(K+1)+O(r\ln(t+1)))$ native outputs. Therefore, for $K=n-1$ the scalar quotient is covered since $H_0+4(0.049)>\ln2$. At $K=\lceil n^4\rceil$ the joint quotient is incomplete since $H_0+16(0.05)<2\ln2$. These inequalities already follow from $1.7<\beta<1.75$. Thus examples occur inside the polynomial-cap range of (1). This construction is only to verify that the two observations can occur together; theorem (1) uses no prescribed radical. [Covering any radical ideal, equation (2)](../2026-12-09/full-coverage-at-the-critical-width-of-a-fixed-unit.md#a-covering-bound-with-a-logarithmic-loss-in-the-radical-degree) · [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

## A square-root scalar cap suffices when a reversal fails

There are absolute constants $A,C$ such that if $b>C\sqrt n(\ln n)^A$ and any two binary words agree at $x$ but disagree at $x^{-1}$, then

~~~math
                     |S|\ge p^{s_{\rm nr}},\qquad
                     \Pr(U(x)=V(x))^{-1}\ge p^{0.40361289}.
~~~

Here $U,V$ are independent fair binary words, and $s_{\rm nr}$ is the infimum of the limiting base-two native support exponents of nonreciprocal nontorsion units. One has $s_{\rm nr}\le\log_2\theta$ for the plastic number $\theta<4/3$. For every such unit the log inverse collision probability at every width $k$ exceeds $0.40361289k\ln2$, and the finite support exponent is at least $s_{\rm nr}$ by submultiplicativity. [Native nonreciprocal estimates](../2026-12-17/short-failures-of-digit-reversal-force-growth-at-every-prime.md)

Take the scalar failed-cap theorem with $w=\ln b-\tfrac12\ln\ln(2n)-C_0$. At a marked irreducible factor it gives $\ln p>nH+(w-2H)d$ and $H<\ln2$, so its end coefficients are units. When $d\ge n/(\ln n)^2$, the bounded-coefficient resultant estimate gives, for every signed word $D$ of degree below $n$ with nonzero resultant,

~~~math
               \ln|\mathop{\mathrm{Res}}(P,D)|
                  \le nH+d\big(\tfrac12\ln n+C_3\ln\ln n\big).
~~~

Here $C_3$ is absolute. Taking $A>C_3+1$ makes the right side less than $\ln p$. Thus the complete binary partition lifts and a reversal failure makes $P$ nonreciprocal. [Uniform signed resultant estimate, equation (1)](../2026-12-16/bounded-coefficient-resultants-on-the-logarithmic-degree-range.md)

For $d<n/(\ln n)^2$ and $M(P)\le8/5$, the elementary bound $`\ln|\mathop{\mathrm{Res}}(P,D)|\le nH+d\ln n<\ln p`$ gives the same conclusion. In the remaining case one has $8/5<M(P)<2$. The same elementary bound gives exact partition lifting through $k=n-\lceil n/\sqrt{\ln n}\rceil$ since $kH+d\ln n<\ln p$. Here $P$ is automatically nontorsion. The finite native inverse collision probability is at least $\exp(k(1-M(P)^{-2})/2)$ by the largest-atom estimate. The exponent per original site exceeds $\ln(4/3)$ for all sufficiently large $n$, since $(1-(5/8)^2)/2>\ln(4/3)$. Both support and inverse collision probability increase under extension of the word by independent bits. This gives the asserted estimates also at low degree. The uniform exponential bound for arbitrary $b,B$ and reversal behavior is still open. [Finite native largest-atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
