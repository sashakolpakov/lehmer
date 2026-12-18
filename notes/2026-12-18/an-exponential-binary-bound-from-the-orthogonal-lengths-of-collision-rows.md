# An exponential binary bound from the orthogonal lengths of collision rows

Let $p$ be prime and let $y_0,\ldots,y_{N-1}$ be any list in the additive group of the prime field. Write $\pi(v)=\sum_i v_i y_i$ on $\mathbb Z^N$ and let $E_N$ be minus the natural logarithm of the largest point probability of $\pi(B)$ for independent fair bits. The ordinary subset support has at least $e^{E_N}$ elements. The following estimate uses the distribution of individual orthogonal lengths. Its cost can stay small even when their mean square diverges. [Earlier bounds using the mean square](../2026-12-09/how-the-average-weight-of-integer-relations-bounds-the-largest-subset-sum-fiber.md) · [Orthogonalized relation lengths](../2026-12-09/what-the-first-extra-prime-equality-costs-in-the-native-directions.md)

## A finite bound for every ordered family of returns

Take any linearly independent integer vectors $b_1,\ldots,b_m$ in $\ker\pi$ and denote the lengths of their successive Gram–Schmidt vectors by $L_i$. Let $V$ be the integer points in their rational span and let $H=\pi(V)$. Thus $|H|=p$ if even one member of the saturated span has nonzero evaluation. For every integer $k\ge1$ and real $t>0$,

~~~math
 \ln|H|\le kE_N+\frac N2\ln(1+t^2)
        +\sum_{i=1}^m\ln\left(1+\frac{L_i}{2^k t}\right).            \tag{1}
~~~

Let $e_i$ be the unit Gram–Schmidt directions. Starting with any integer representative in $V$ of a member of $H$, subtract integer multiples of $b_m,\ldots,b_1$ successively, each time rounding its current $e_i$ coordinate divided by $L_i$ to the nearest integer. Earlier vectors have zero component in the later directions. The representative remains integral with the same evaluation and ends in the orthogonal box with edge vectors $L_i e_i$, centered at zero.

Put $Q=2^k$. A uniform word with digits from zero to $Q-1$ consists of $k$ independent scaled binary words. If each binary word reaches its most likely endpoint, their combined sum is fixed, so a single $Q$-digit fiber has at least $Q^N e^{-kE_N}$ integer points. Translate this fiber by one boxed representative for every member of $H$. Their evaluations are distinct, so the resulting sets are disjoint. Unit cells at their points have disjoint interiors and fit in the Minkowski sum of a translated cube of side $Q$ and the orthogonal box.

The volume of a zonotope is the sum of the absolute determinants of all choices of $N$ generators. This follows by adding one segment at a time. The volume increment equals its length times the volume of the orthogonal projection of the preceding zonotope onto its normal hyperplane, by integration of the interval fibers. Induction on generator count and dimension gives the formula, also for deficient spans. Fix a set $J$ of $j$ box edges in such a determinant. After division by $Q^N$, summing over the cube edges gives the product of $L_i/Q$ for $i\in J$ times the sum of the absolute $j$-row minors of the orthonormal direction matrix with columns $e_i$ for $i\in J$. Cauchy–Binet says their squares sum to one. Cauchy–Schwarz therefore bounds their absolute sum by
~~~math
 \sqrt{\binom Nj}\le(1+t^2)^{N/2}t^{-j}.
~~~
Summing over $J$ gives the product of $1+L_i/(Qt)$ and the single factor $(1+t^2)^{N/2}$. Comparison with the translated fiber volume proves (1).

## Up to a constant times the width divided by its logarithm in dense rows

Take $n=\lceil\log_2 p\rceil$, $N=n+o(n)$, and fix $s\ge1$ and $0<\epsilon<2\ln2$. Suppose a collection of signed returns of weight at most $s$, together with at most $j$ additional signed returns of arbitrary weight, spans a rational space whose integer points evaluate nontrivially. If
~~~math
 j\le(2\ln2-\epsilon)\frac{n}{\ln n},
~~~
then $E_N\ge c(s,\epsilon)n$ for all sufficiently large $n$ along the family. This holds for every choice of weights $y_i$ meeting the hypotheses. In particular full rational rank suffices when some $y_i$ is nonzero.

Order a basis of the supplied rows by taking the sparse part first. Each such direction has length at most $\sqrt s$, and the remaining at most $j$ directions have length at most $\sqrt N$. In (1), first choose $t>0$ small and then $k$ large, both fixed, so that
~~~math
 \tfrac12\ln(1+t^2)+\ln(1+\sqrt s/(2^k t))<\epsilon/8.
~~~
The exceptional terms total at most $j(\tfrac12\ln N+O_{k,t}(1))\le(\ln2-\epsilon/2+o(1))n$. Since $\ln p>(n-1)\ln2$, (1) leaves $kE_N\ge(3\epsilon/8-o(1))n$. No restriction on angles between the dense rows was used.

## Lifting the full partition from a sparse relation

Now $y_i=x^i$ for $x\in\mathbb F_p^\times$. Assume a nonzero signed polynomial $F$ of weight at most $s$ with $F(x)=0$ has exponent span
~~~math
 r\le(2\ln2-\epsilon)\frac{n}{\ln n}.
~~~
Remove the initial monomial and choose the sign to make $F$ monic. For every sufficiently large prime, either $E_n\ge c'(s,\epsilon)n$, or one monic irreducible integer unit polynomial $P$ with $P(x)=0\bmod p$ divides **every** signed return at the original full width $n$. Then the partitions of the entire binary cube obtained by evaluation at $x$ and at any complex root of $P$ agree exactly. This assertion allows arbitrary multiplicative orders of $x$. At orders at least $n$ one can exclude a cyclotomic $P$ in the slow alternative by decreasing $c'$ if needed, as explained below.

To prove the alternative let $G$ be the monic rational gcd of $F$ and all original signed returns. It is integral with constant term of absolute value one since it divides $F$. If $G(x)\ne0$, work at width $N=n+r$. Use the $n$ independent shifts $T^iF$ for $0\le i<n$. Complete them to a basis of all fitting rational multiples of $G$ with shifts of the original returns, adding at most $r$ rows. Indeed, after division by $G$, the other quotients generate the unit ideal modulo $F/G$. Represent any desired multiple of $G$ by these quotients modulo $F/G$, reducing their polynomial coefficients to degree less than $\deg(F/G)\le r$. Every shift of an original relation used here fits in width $N$. The remainder is a fitting multiple of $F$. When $F/G$ is constant the original $n$ shifts already suffice. The saturated span contains $G$, and the preceding theorem proves $E_N\ge c(s,\epsilon)n$. Allowing $r$ extra bits can increase min-entropy by at most $r\ln2$, because the new bits can all be zero. Since $r=o(n)$, this gives the result at $n$.

Otherwise $G(x)=0$ and a marked irreducible factor $P$ exists by integral factorization. It divides all prime-field returns. Conversely each native equality is a multiple of $P$ and hence reduces to an equality at $x$. For a cyclotomic $P$, its complex root has order at least the order of $x$. When the latter is at least $n$, its first $n$ powers are distinct roots of unity and the native min-entropy is at least an absolute positive constant times $n$ by proportional dissociation. [Dissociation of distinct roots of unity and its consequence for individual atoms](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

## Dense relations of bounded Mahler measure

There is a variant for a monic squarefree integral relation $F$ of degree $r=o(n)$ and $M(F)\le M_0$ for a fixed constant $M_0$. Its coefficients may have arbitrary size. Again take $N=n+r$ and start with the $n$ fitting shifts of $F$. Suppose at most $j$ further signed rows at width $N$ give a saturated span evaluating nontrivially. If
~~~math
 (r+j)\ln N-\ln|\mathop{\mathrm{disc}}F|\le (2\ln2-\epsilon)n,
 \qquad j=o(n),
~~~
then $E_n\ge c(M_0,\epsilon)n$ at every sufficiently large prime along the family.

For the first $n$ lengths, put $M=M(F)$. Each length is the least coefficient two-norm of $F$ times a real monic auxiliary polynomial of the corresponding degree, hence is at least $M$ by Jensen and Parseval. Their product is the square root of the shift Gram determinant. The complementary-minor identity for the power remainder matrix, followed by Hadamard on the power vectors at the roots, gives
~~~math
 \sum_{i=1}^n\ln(L_i/M)
 \le (r/2)\ln N+(r-1)\ln M-\tfrac12\ln|\mathop{\mathrm{disc}}F|.
~~~
The Vandermonde is invertible because $F$ is squarefree. [Proof of the complementary-minor bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

In (1) the first $n$ terms cost at most $n\ln(1+M/(2^k t))+\sum_i\ln(L_i/M)$. The other $j$ cost at most $(j/2)\ln N+O_{k,t}(j)$. Choose $t$ and $k$ as before with $M_0$ in place of $\sqrt{s}$. The discriminant hypothesis leaves a fixed margin below $\ln p$ because $r+j=o(n)$. Transfer to the original width as above. If $F$ has unit constant term and the extra rows come from the gcd construction, one may take $j\le r$. Establishing exponential growth when all original returns lift to a common nontorsion factor of arbitrarily small measure remains open.
