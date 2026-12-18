# A uniform error for the Mahler measure from joint theta values

At a marked algebraic unit, a ratio of joint and individual Gaussian theta values measures its logarithmic Mahler measure. The error depends only on the degrees and the width. It allows a finite-group test at the exact degree-ten benchmark, including equality.

## An exact finite error for a coefficient lattice

For a monic integer polynomial $`Q`$ of degree $`1\le D<m`$, let $`\Delta_m(Q)`$ be the Euclidean covolume in its span of the integer coefficient vectors of multiples of $`Q`$ of degree below $`m`$. Define

~~~math
 E(m,D)=\frac12\sum_{i=1}^D\sum_{j=1}^D
                \ln\left(1+\frac{m-D}{i+j-1}\right).
~~~

Then

~~~math
 0\le \ln\Delta_m(Q)-(m-D)\ln M(Q)\le E(m,D).                         \tag{1}
~~~

The upper endpoint is attained at $`Q=(T-1)^D`$. The factor can also be written as a ratio of factorials, giving

~~~math
       e^{2E(m,D)}=\prod_{i=1}^D\frac{(m+i-1)!\,(i-1)!}
                                      {(m-D+i-1)!\,(D+i-1)!} .
~~~

The shifts $`Q,TQ,\ldots,T^{m-D-1}Q`$ are an integral basis. Each Gram–Schmidt length is the minimum of $`\|QV\|_2`$ for a real monic polynomial $`V`$ of the corresponding degree. Jensen's formula and Parseval give $`\|QV\|_2\ge M(QV)\ge M(Q)`$. Their product proves the lower bound. [Gram–Schmidt and the complementary minors](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Let $`z_1,\ldots,z_D`$ be the roots, with multiplicities. First suppose they are distinct. The columns of the matrix of the coefficient remainders of $`1,T,\ldots,T^{m-1}`$ modulo $`Q`$, written with one remainder per row, span the orthogonal complement of the shifts. Complementary maximal minors of the two matrices agree up to sign. The exterior products are proportional under the Hodge star, and the initial identity minor of the remainders complements a triangular shift minor of determinant one. Multiplying the remainders by the root Vandermonde evaluates them. An ordered choice of exponents $`0\le j_1<\cdots<j_D<m`$ gives the alternant ratio for the Schur polynomial with parts $`\lambda_{D+1-i}=j_i-i+1`$. Hence Cauchy–Binet gives

~~~math
          \Delta_m(Q)^2=\sum_{\lambda\subseteq ((m-D)^D)}
                                  |s_\lambda(z_1,\ldots,z_D)|^2 .
~~~

The polynomial identities for the minors extend to repeated roots. In the tableau formula each entry occurs at most once per column, giving exponent at most $`m-D`$ for every variable in every monomial. All coefficients are nonnegative. Thus $`|s_\lambda(z)|\le M(Q)^{m-D}s_\lambda(1^D)`$. [Schur alternants and tableaux](https://encyclopediaofmath.org/wiki/Schur_functions_in_algebraic_combinatorics) · [Toeplitz minors and Schur polynomials](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v19i4p22)

To sum the squared dimensions, fill the rectangle $`((m-D)^D)`$ with entries from $`1,\ldots,2D`$. The entries at most $`D`$ occupy a partition $`\lambda`$. Rotate the remaining boxes through $`180`$ degrees and reverse the alphabet to obtain an ordinary tableau of the complementary partition. At $`D`$ ones this complement has the same Schur value as $`\lambda`$ by the Weyl dimension formula: its part differences are those of $`\lambda`$ in reverse order. Consequently the sum of the squared dimensions is the rectangular Schur value at $`2D`$ ones. Evaluating the alternant at equal coordinates gives the product $`\prod_{i<j}(\lambda_i-\lambda_j+j-i)/(j-i)`$ with the rectangular partition padded by zeros. Only the pairs crossing from the first $`D`$ to the last $`D`$ survive, giving exactly $`e^{2E(m,D)}`$. Taking all roots equal to one gives equality. [Schur polynomials and their specializations](https://www.symmetricfunctions.com/schur.htm)

## Joint power readings, including degree loss

Let $`\alpha`$ be a nontorsion algebraic unit, $`d=[\mathbb Q(\alpha):\mathbb Q]`$, and $`H=\ln M(\alpha)`$. For each $`a\ge1`$ let $`Q_a`$ be the minimal polynomial of $`\alpha^a`$, of degree $`d_a`$. Its log measure is $`a d_a H/d`$ by the absolute height formula. Distinct exponents give distinct polynomials since the corresponding absolute heights differ. For a finite set $`I`$ of at least two positive strides put

~~~math
 D=\sum_{a\in I}d_a\lt m,\qquad A=\sum_{a\in I}(D-d_a)\frac{a d_a}{d},
 \qquad U=\frac{\prod_{a\in I}\Delta_m(Q_a)}{\Delta_m(\prod_{a\in I}Q_a)}.
~~~

Applying (1) to each factor and to their product gives the finite bounds

~~~math
          A H-E(m,D)\le\ln U\le A H+\sum_{a\in I}E(m,d_a).             \tag{2}
~~~

For $`I=\{1,\ldots,K\}`$ with $`d_a=d`$ throughout, $`A=dK(K^2-1)/2`$. In that case the absolute error in $`(\ln U)/A`$ is $`O(d\ln m/K)`$. With arbitrary power degrees it is $`O(d^{3/2}\ln m/K)`$ whenever $`K\ge2d`$. Indeed $`E(m,D)\le D^2\ln(m)/2`$ and the sum of the individual errors has the same upper bound. With $`S=\sum_{a=1}^K a d_a`$ we have $`S\ge K^2/2`$ and $`S\ge D^2/(2d)`$: list the $`D`$ strides with their multiplicities, and entry $`j`$ is at least $`j/d`$. Hence $`S\ge KD/(2\sqrt d)`$. As $`D-d_a\ge D/2`$, we obtain $`A\ge KD^2/(4d^{3/2})`$.

For the finite-field observations take $`n=\lceil\log_2p\rceil`$, $`m=\lfloor\sqrt n\rfloor`$, $`K=\lfloor n^{1/4}\rfloor`$, $`I=\{1,\ldots,K\}`$, and $`s=e^{\sqrt n}`$. For $`z\in\mathbb F_p`$ with representative $`z_0`$, and a nonempty subset $`J\subseteq I`$, use

~~~math
 G_s(z)=\sum_{j\in\mathbb Z}\exp[-\pi s^2(j+z_0/p)^2],\qquad
 C_J(s)=\sum_{t\in\mathbb F_p^J}\prod_{j=0}^{m-1}
                     G_s\left(\sum_{a\in J}t_a x^{aj}\right),\qquad
 \mathcal R(s)=\frac{C_I(s)}{\prod_{a\in I}C_{\{a\}}(s)}.
~~~

When $`\alpha`$ reduces to $`x`$, $`d=O(\ln\ln n)`$ and $`H\le2-\delta`$ for fixed $`\delta>0`$, Gaussian lifting gives $`\ln\mathcal R(s)=\ln U+O(e^{-n^2})`$. In the same range $`C_{\{a\}}(s)=(1+O(e^{-n^2}))p s^{-d_a}/\Delta_m(Q_a)`$. Replacing $`s`$ by $`2s`$ changes the norm cutoff by a factor of two and increases the dual Gaussian decay, so the same proof applies. In particular every degree in (2) is observable as the nearest integer to $`\log_2(C_{\{a\}}(s)/C_{\{a\}}(2s))`$, including $`d=d_1`$. Both conclusions hold simultaneously for all the given strides at every sufficiently large marked prime in the stated range. The arithmetic resultant lower bound for this ratio is on the scale $`d\ln(K!)`$ in the degree-preserving case. Formula (2) identifies the distinct scale $`A H`$ relevant to a fixed positive log measure. [Gaussian lifting, the covolume ratio, and the factorial lower bound](the-factorial-lower-bound-for-joint-theta-values-at-power-strides.md)

## A finite-group test at the degree-ten benchmark

Let $`\tau=1.1762808\ldots`$ be the measure of the degree-ten Lehmer polynomial. At each prime retain only $`x`$ of order at least $`n`$ for which all ordinary subset sums of $`1,x,\ldots,x^{n-1}`$ lie in the image of a box $`[-B,B]^r\cap\mathbb Z^r`$ under an additive homomorphism to $`\mathbb F_p`$. Require

~~~math
 1\le r\le\lceil\ln\ln n\rceil,\qquad (2B+1)^r\le p^{1/4},\qquad
 [-\lfloor p^{1/(2r)}\rfloor B,\lfloor p^{1/(2r)}\rfloor B]^r\cap\mathbb Z^r
 \quad\text{maps injectively.}
~~~

Use the measured degrees above to form $`A,D`$. No nontorsion unit has measure below $`\tau`$ if and only if, at every sufficiently large prime and every retained multiplier,

~~~math
                 \ln\mathcal R(s)\ge A\ln\tau-E(m,D)-1 .                \tag{3}
~~~

It suffices for (3) to hold at every retained multiplier on a density-one set of primes. A proof of this universal inequality remains open.

Indeed the box recurrence theorem yields a marked nontorsion unit of degree $`d\le2r`$ for all sufficiently large primes in this test. In detail, its recurrence width is $`r+\lfloor r\ln(3B)/\ln\lfloor p^{1/(2r)}\rfloor\rfloor\le2r`$, so the required enlargement exceeds $`2^{2r}\sqrt n`$ and $`n>8r^2`$. The number $`Y`$ of endpoints is at most $`p^{1/4}<2^{n-2r}`$. Native and modular binary partitions agree through width $`w\ge n-2r`$. The native support at that width has log size at least $`w I(H)`$, where $`I(H)=[(1+v)\ln(1+v)+(1-v)\ln(1-v)]/2`$ and $`v=\sqrt{1-e^{-2H}}`$. Integrating $`\mathop{\mathrm{arctanh}} v\ge v`$ gives $`I(H)\ge v^2/2`$. As $`(\ln Y)/w\le(\ln2)/4+o(1)`$, we have $`H<1`$ eventually. This verifies all hypotheses of the Gaussian transfer. If $`H\ge\ln\tau`$, the lower half of (2) implies (3), with the final unit of slack absorbing the transfer error even at equality. [Proper-box recurrence theorem](the-integer-recurrence-for-the-labeled-powers-of-a-proper-progression.md) · [Finite native binary bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Conversely fix a nontorsion unit with $`H<\ln\tau`$. At each sufficiently large splitting prime a marked root has order at least $`n`$, since $`|N(\alpha^j-1)|\le2^d e^{jH}<p`$ for $`1\le j<n`$. The balanced native box construction at this fixed source has rank $`d`$ and log volume $`nH+O_\alpha(\ln n)`$. As $`\tau^4<2`$ this is below $`(\ln p)/4`$ eventually. Its enlargement by $`\lfloor p^{1/(2d)}\rfloor`$ is proper: a nonzero difference reducing to zero has norm divisible by $`p`$, whereas the construction bounds its absolute norm by $`p^{1/2}\exp(nH+O_\alpha(\ln n))<p`$. Thus these marks pass the finite tests. Both errors in (2) are $`o(A)`$ as $`K\to\infty`$ for this fixed source, and $`A\to\infty`$. The upper half therefore violates (3) for every sufficiently large splitting prime. Such primes have positive density by Chebotarev. [Balanced box and proper enlargement](../2026-12-17/ordinary-endpoints-in-progressions-of-prime-power-volume.md#a-restricted-finite-group-problem-still-sufficient-for-a-gap) · [First-drop and benchmark equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)
