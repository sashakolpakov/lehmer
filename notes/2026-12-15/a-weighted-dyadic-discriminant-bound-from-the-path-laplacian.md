# A weighted dyadic discriminant bound from the path Laplacian

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit, $d=\deg P$, $D=|\mathrm{disc}(P)|$ and $H=\log M(P)$. Uniformly as $H\to0$ one has

~~~math
 \log\frac d{D^{1/d}}
   \ge \left(\frac{4}{\pi^2\log2}-o(1)\right)\log^2(1/H).                \tag{1}
~~~

The bound includes arbitrary losses of degree on taking powers. When most prime powers $\alpha^q$ with $q$ prime through the prescribed cutoff retain degree, a prime sum gives a stronger asymptotic on the original $P$. [Prime-sum estimate and degree hypothesis](a-discriminant-test-at-every-slow-prime-multiplier.md#choosing-the-weights-and-their-cutoff)

At a fixed margin there is an exact integer filter. If the consecutive coefficient-shift Gram determinant ratio of $P$ at any index is at most $11/10$, then

~~~math
                        4^d D < d^d .                                 \tag{2}
~~~

Four distinct powers already give $11^d D<(3d)^d$. Both filters use the discriminant of the original polynomial. For example, (2) excludes every otherwise admissible input with $D^{1/d}/d\ge1/4$ from the full degree generating function of failures at any positive margin through $1/10$. The Gram implication uses $Q_k(P)=\Delta_k(P)/\Delta_{k-1}(P)\ge M(P)^2$. [Gram inequality](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Filtered degree generating function](what-the-variance-of-sliding-arc-counts-forces-in-a-prime-cycle.md#which-degrees-can-contribute-to-the-determinant-generating-function)

## A determinant with freely chosen multiplicities

For $i=1,2,\ldots$ take the degree-$`d`$ polynomials $B_i=V_{i-1}$ from the dyadic resultant construction. They are monic, squarefree, pairwise coprime, and satisfy

~~~math
 |\mathrm{disc}(B_i)|\ge D,\qquad
 \log M(B_i)=2^{i-1}H,\qquad
 2^{di}\mid \mathrm{Res}(B_i,B_j)\quad(i\lt j).                             \tag{3}
~~~

For clarity, if $Q_l$ is the minimal polynomial of $\alpha^{2^l}$ and $e_l=[\mathbb Q(\alpha):\mathbb Q(\alpha^{2^l})]$, use $Q_l(X^{e_l})$ until $2^l/e_l$ changes, indexing the successive values by $2^{i-1}$. When the field degree halves, the polynomial is unchanged. Otherwise $e_l$ is unchanged and the new power order is a suborder of its predecessor. The formula $|\mathrm{disc}(Q(X^e))|=e^{e\deg Q}|\mathrm{disc}(Q)|^e$ for monic unit polynomials gives the discriminant inequality. All roots of the indexed polynomial have absolute logarithmic height $2^{i-1}H/d$, giving coprimality and the measure. The monic characteristic polynomials of $\alpha^{2^l}$ and $\alpha^{2^{l+1}}$ agree modulo $2^{l+1}$ by iterating root squaring. At steps where $e_l$ is unchanged, pulling off the common $e_l$-th power costs exactly $\log_2 e_l$ factors of two in the minimum coefficient valuation of the difference. Thus consecutive distinct polynomials $B_i,B_{i+1}$ agree modulo $2^i$, as do $B_i,B_j$ for every $j>i$. Evaluate their difference at the $d$ roots of $B_i$ and multiply to obtain (3). [Construction and valuation proof](../2026-12-11/dyadic-resultants-and-the-discriminant-of-the-original-unit.md#the-integral-factor-in-each-pairwise-resultant)

Choose nonnegative integers $w_1,\ldots,w_N$, not all zero. Put $W=\sum_i w_i$, $S=\sum_i w_i^2$, $A=\sum_i 2^{i-1}w_i$ and $E=2\sum_{i<j}i w_iw_j$. Form the square confluent Vandermonde on monomials of degrees $0,\ldots,n-1$, with $n=dW$, using Taylor coefficient rows of orders $0,\ldots,w_i-1$ at each root of $B_i$. From (3) its squared determinant has absolute value at least $D^S 2^{dE}$.

At a node $z$ the order-$`j`$ Taylor row has entries $\binom{l}{j}z^{l-j}$ for $j\le l<n$ and zero elsewhere. Its norm is at most $n^{j+1/2}\max(1,|z|)^n$. Multiplying squared norms by Hadamard and taking products over conjugates gives $n^{dS}\exp(2nAH)$. Therefore

~~~math
            \log\frac d{D^{1/d}}
             \ge \frac{E\log2-2W A H}{S}-\log W.                        \tag{4}
~~~

## The leading constant of the dyadic interaction matrix

Let $K_{ij}=\min(i,j)$ for $1\le i,j\le N$. Then $E=w^{\mathsf T}Kw-\sum_i i w_i^2$. The inverse matrix is the tridiagonal path Laplacian with diagonal $(2,\ldots,2,1)$ and adjacent entries $-1$, as follows by multiplying the matrices. Its positive first eigenvector has entries $v_i=\sin(\pi i/(2N+1))$. The first boundary condition is $v_0=0$ and the last is $v_{N+1}=v_N$. The sine addition formula gives the eigenvalue $2-2\cos(\pi/(2N+1))$. Since $K$ has strictly positive entries and $v$ is positive, its largest eigenvalue is

~~~math
             \lambda_N=\frac1{2-2\cos(\pi/(2N+1))}
                        =\frac{4}{\pi^2}N^2+O(N).
~~~

Take $N=\lfloor\log_2(1/H)\rfloor$ and $w_i=\lceil Nv_i\rceil$. The rounding error has Euclidean norm at most $\sqrt N$, while $`\|Nv\|`$ has order $N^{3/2}$, since the last half of the sines are bounded below by an absolute positive constant. It follows by the triangle inequality and $`\|K\|=\lambda_N`$ that $w^{\mathsf T}Kw/S=\lambda_N+O(N)$. The discarded diagonal contributes at most $N$ after division by $S$. Also $W=O(N^2)$, $S$ has order $N^3$, and $A=O(N2^N)$, so $HWA/S=O(1)$. Formula (4) now proves (1). For this $N$-node matrix no choice of nonnegative weights can give an $N^2$ coefficient above $4/\pi^2$ in $E/S$, by the Rayleigh quotient. This optimality concerns the truncated dyadic matrix.

The same estimate holds for the nonnegative sliding-arc variance integral $\mathcal B(P)$ because that integral is at least $\log(d/D^{1/d})$. At the finite prime witnesses of the logarithmic-width reduction one has $H\le12\delta/\gamma$; hence their variance integral is at least $(4/(\pi^2\log2)-o(1))\log^2(\gamma/\delta)$ as $\delta/\gamma\to0$, with the prime and order quantifiers of that reduction. [Variance identity](what-the-variance-of-sliding-arc-counts-forces-in-a-prime-cycle.md#including-the-radial-coordinates-exactly) · [Prime witnesses](what-the-variance-of-sliding-arc-counts-forces-in-a-prime-cycle.md#the-logarithmic-width-problem-at-primes)

## Two rational filters at a ten-percent determinant margin

Use $2H\le\log(11/10)$. In (4) choose $w=(0,1,1,1,1)$, for which $W=S=4$, $A=30$ and $E=32$. This gives $D^{1/d}/d\le(11/10)^{30}/64<3/11$. The latter comparison is $11^{31}<192\cdot10^{30}$.

For the stronger bound keep each node's Taylor rows together. At modulus one the determinant of the Gram matrix of the first $k$ such rows is

~~~math
          \prod_{j=0}^{k-1}\frac{\binom{n+j}{2j+1}}{\binom{2j}{j}}
              \le n^{k^2}c_k,\qquad
          c_k=\prod_{j=0}^{k-1}\frac{(j!)^2}{(2j)!(2j+1)!}.
~~~

The identity follows by discrete Gram–Schmidt on $0,\ldots,n-1$. In the inequality, pair factors $n-l$ and $n+l$ in the numerator. At a node of modulus $r$, Cauchy–Binet bounds the Gram determinant by the unit-circle value times $\max(1,r)^{2kn}$, since each nonzero squared minor has a nonnegative radial exponent at most $2kn$. Orthogonally projecting a row block away from its predecessors can only decrease its Gram determinant. Multiplication of these block bounds thus improves the upper bound used in (4) by the factor $(\prod_i c_{w_i})^d$. [Discrete Gram identity and proof](../2026-12-13/a-degree-cutoff-from-the-confluent-vandermonde-determinant.md#two-gram-determinants-for-one-block)

Take $w=(0,3,4,4,3,1)$ so that $W=15$, $S=51$, $A=134$ and $E=494$. The resulting inequality is

~~~math
       \left(\frac{D^{1/d}}d\right)^{51}
         \le 15^{51}2^{-494}(11/10)^{2010}\prod_i c_{w_i}
         <(1/4)^{51}.
~~~

The strict rational comparisons, including the factorial factor, can be reproduced directly:

~~~python
from fractions import Fraction
from math import factorial, prod

w = (0, 3, 4, 4, 3, 1)
c = prod(Fraction(factorial(j)**2, factorial(2*j)*factorial(2*j+1))
         for k in w for j in range(k))
bound = Fraction(15**51, 2**494) * Fraction(11, 10)**2010 * c
assert 11**31 < 192 * 10**30
assert bound < Fraction(1, 4)**51
~~~

These bounds discard a class of inputs at every degree. They leave open whether the degree series of failures with $4^dD<d^d$ has finite support for some fixed positive margin.
