# One antiperiod test on an ordinary binary word in the prime field

Let $`p`$ be prime, put $`n=\lceil\log_2p\rceil`$ and take $`x\in\mathbb F_p^\times`$ of order at least $`n`$. Write $`S_b(x)`$ for the subset sums of $`1,x,\ldots,x^{b-1}`$ and $`Y_b(x)=|S_b(x)|`$. Prescribe **one** integer $`t=t(p)\to\infty`$ with $`2t\le n`$. For example $`t=\lfloor n/2\rfloor`$ uses all but at most one position of the original word. An arbitrarily slowly growing $`t`$ is also allowed.

Put $`j=\lfloor t^{1/4}\rfloor`$ and $`K=2^{\lceil t^{2/3}\rceil}`$. Use the marks with $`Y_j(x)\le e^{j/4}`$. Define a set and a probability entirely in the original prime field,

~~~math
 B=\left\{\sum_{i=0}^{j-1}b_i x^i:\ b_i\in\mathbb Z,\ |b_i|\le K\right\},
 \qquad
 Q_{p,x}=\mathbb P\left[
 \sum_{i=0}^{2t-1}\epsilon_i x^i\in(1+x^t)(S_t(x)+B)\right].       \tag{1}
~~~

The bits are independent and fair. Count a word once if it lands in the indicated set, however many witnesses it has. The factor $`1+x^t`$ imposes the single relation $`T^t=-1`$ in an algebraic quotient. The extra copy of $`S_t(x)`$ makes the test use one ordinary word with positive powers on both halves.

**Theorem.** A uniform positive Mahler-measure gap for nontorsion algebraic units is equivalent to the existence of $`c>0`$ such that $`Q_{p,x}\le e^{-ct}`$ at every sufficiently large prime and every mark passing the short-prefix test. It is also equivalent to this assertion on a set of primes of relative natural density one. This holds for each prescribed rule $`t(p)`$ above.

There is a quantitative comparison at the same multiplier. Write $`g=n^{-1}\ln Y_n(x)`$. If $`g\to0`$ on the specified domain then

~~~math
                       \frac{-\ln Q_{p,x}}{t g}\longrightarrow1 .    \tag{2}
~~~

At general marks, passing the test $`Q_{p,x}\le e^{-ct}`$ forces $`g\ge I(c-o(1))`$ for fixed $`c>0`$, with $`I`$ given below. The count in (1) creates a finite-group target for an exponential estimate. Establishing that estimate uniformly remains open.

## A quotient measured at one period

On this domain the early lifting theorem supplies a nontorsion algebraic unit $`\alpha`$ with monic minimal polynomial $`P`$, $`P(x)=0\bmod p`$, degree $`d<j`$, and $`H=\ln M(P)\le25/44`$. Every binary equality through width $`n`$ holds at $`x`$ exactly when it holds at $`\alpha`$. This uses $`j\to\infty`$ and $`j^2=o(n)`$, both automatic here. Let

~~~math
 A_t=\mathbb Z[\alpha]/(1+\alpha^t)\mathbb Z[\alpha],\qquad
 R_t=|A_t|=\left|\mathrm{Res}(P,T^t+1)\right|.
~~~

The index formula is the determinant of multiplication by $`1+\alpha^t`$ in the power basis. Nontorsion gives $`R_t>0`$. Let $`U,V`$ be the two independent binary row polynomials of length $`t`$ in (1). We claim that its event is **exactly** the equality of their images in $`A_t`$, for every sufficiently large input. [Early marked unit and full-word faithfulness](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md#faithfulness-of-the-cyclic-counts)

For the forward implication, an observed membership gives polynomials $`V'`$ and $`W`$ of widths $`t`$ and $`j`$ having binary digits and digits in $`[-K,K]`$ respectively. The polynomial $`F=U+T^t V-(1+T^t)(V'+W)`$ vanishes at $`x`$. Its degree is below $`2t`$ and its one-norm is at most $`4t+2jK`$. If $`F(\alpha)\ne0`$ its norm would be divisible by $`p`$ and would satisfy

~~~math
         \ln|N(F(\alpha))|\le d\ln(4t+2jK)+2tH
              \le o(n)+(25/44)n<\ln p .
~~~

Thus $`F(\alpha)=0`$. Modulo $`1+\alpha^t`$ this says $`U=V`$.

For the reverse implication take $`w=(U(\alpha)-V(\alpha))/(1+\alpha^t)\in\mathbb Z[\alpha]`$. We need a representative in the *prescribed* box. At each conjugate $`z`$ the two-logarithm bound applied to $`z`$ or its inverse and to $`-1`$ gives

~~~math
    \frac{|1+z^t|}{\max(1,|z|)^t}
        \ge \exp\{-C d^2\ln(2d)\ln(2t)\},                       \tag{3}
~~~

with an absolute constant since $`H\le25/44`$. For the single-root estimate choose an odd $`k`$ nearest to $`t\arg z/\pi`$ after replacing $`z`$ by its inverse if necessary. The nonzero form $`t\log z-k\pi i`$ has imaginary part in $`[-\pi,\pi]`$ and nonpositive real part. On that strip $`|e^v-1|\gg\min(1,|v|)`$. The modified heights of the two logarithms are $`O(1/d)`$. The two-logarithm constant is $`O(d^4\ln(2d))`$, giving (3). [Single-root estimate and both signs in (EB4)](../../research/lehmer-mahler-measure/periods-and-exterior-roots-of-reciprocal-end-blocks.md) · [Baker and Wüstholz](https://doi.org/10.1515/crll.1993.442.19)

Consequently $`|\sigma w|\le t\exp(Cd^2\ln(2d)\ln(2t))`$ at every embedding. Write $`w=W(\alpha)`$ in the integral power basis. In the Lagrange interpolation formula for $`W`$ the one-norm of $`P(T)/(T-z)`$ is at most $`2^d e^H`$. Also $`|P'(z)|^{-1}\le(2e^H)^{(d-1)^2}`$ since the product of the absolute derivatives is the absolute nonzero integral discriminant, and each other derivative is at most $`(2e^H)^{d-1}`$. This bounds $`\ln(1+\|W\|_1)`$ by $`O(d^2\ln(2d)\ln(2t))`$, uniformly smaller than $`\ln K`$ for large $`t`$. Now $`U(\alpha)+\alpha^t V(\alpha)=(1+\alpha^t)(V(\alpha)+W(\alpha))`$. Reducing this equality at $`x`$ proves membership in (1).

## The cost of identifying binary endpoints

Let $`C_t(\alpha)`$ be the collision probability of two independent ordinary $`t`$-bit sums at $`\alpha`$. At each conjugate the trivial upper bound and (3) give

~~~math
    tH-Cd^3\ln(2d)\ln(2t)\le\ln R_t\le tH+d\ln2.                 \tag{4}
~~~

Fix one native $`t`$-word value $`v_0`$ among those projecting to a given class in $`A_t`$. Each other distinct native value $`v`$ in the class gives a distinct algebraic integer $`(v-v_0)/(1+\alpha^t)`$. At the conjugate $`z`$ this integer has modulus at most

~~~math
             r_z=\frac{\sum_{0\le i\lt t}|z|^i}{|1+z^t|}
                   \le\frac{t\max(1,|z|)^t}{|1+z^t|}.
~~~

We also have $`r_z\ge e^{-H}/2>1/4`$ by using the first and the last terms separately. Divide each real coordinate and the two real coordinates of each complex place into intervals of length $`1/3`$. Two different algebraic integers cannot occupy one cell, since their nonzero difference would have absolute norm below one. A coordinate of radius $`r_z`$ meets at most $`6r_z+2\le16r_z`$ intervals. Thus the number of merged native values is at most

~~~math
                   F_t=(16t)^d e^{tH}/R_t .
~~~

The product of the upper radii counts both embeddings of each complex pair. By (4), $`\ln F_t=O(d^3\ln(2d)\ln(2t))`$. Cauchy–Schwarz on each merged fiber now gives the uniform estimate

~~~math
         C_t(\alpha)\ \le\ Q_{p,x}\ \le\ F_t C_t(\alpha).
                                                                         \tag{5}
~~~

In particular $`Q_{p,x}`$ differs from the collision probability at the original $`t`$ positions by a factor with log at most $`O(t^{3/4}\ln^2(2t))`$. This bound holds at positive rates as well as along sequences approaching zero. The identical fiber estimate bounds the loss in log support.

For the connection with the full $`n`$ positions we use the following native inequalities, where $`I`$ is strictly increasing and $`I(h)/h\to1`$ as $`h\downarrow0`$:

~~~math
 I(h)=u\,\mathrm{arctanh}(u)-h,\qquad u=\sqrt{1-e^{-2h}},
 \qquad C_t(\alpha)\le e^{-tI(H)},\qquad
 I(H)\le g\le H+d\ln(8n)/n .
~~~

The probability bound follows from the largest-atom estimate, and the last two inequalities use full-width faithfulness. The degree-height lower bound $`H\gg(\ln(3d))^{-3}`$ shows $`\ln F_t=o(tH)`$ and $`d\ln(8n)/n=o(H)`$ uniformly. Since collision probability in a group of order $`R_t`$ is at least $`1/R_t`$, (4)–(5) give

~~~math
 I(H)-o(H)\le -t^{-1}\ln Q_{p,x}\le H+d\ln2/t .
~~~

These inequalities prove (2) and the stated implication for any fixed observed exponent $`c>0`$. [Binary atom bound and full-width comparison](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md#the-ordinary-growth-rate-when-it-is-small) · [Voutier's degree-height bound](https://arxiv.org/abs/1211.3110)

## The exact infimum for binary collision probabilities

Write $`h_2(\alpha)=\inf_{b\ge1}(-\ln C_b(\alpha))/b`$ and let $`h_{2,*}`$ be its infimum over nontorsion algebraic units. Independent collisions in two consecutive blocks concatenate, so $`-\ln C_b(\alpha)`$ is subadditive and its normalized limit is $`h_2(\alpha)`$. The supremum of the admissible uniform exponents in (1), equivalently the infimum of the lower limits of $`-t^{-1}\ln Q_{p,x}`$ over sequences of eligible marks with $`p\to\infty`$, equals $`h_{2,*}`$. The same value holds after restricting to any set of primes of relative density one.

Indeed (5) gives the lower bound $`h_{2,*}-o(1)`$ on every such sequence. Conversely fix a unit of log measure $`H<1/4`$. At every sufficiently large prime admitting a reduction $`x`$, the norm bound $`|N(\alpha^r-1)|\le2^d e^{rH}`$ implies order at least $`n`$. The native box bound $`Y_j(\alpha)\le(8j)^d e^{jH}`$ ensures the short-prefix condition for every sufficiently large such prime. The early lift is the chosen polynomial. Indeed the chosen polynomial has fixed degree and coefficient norm, the marked degree is below $`j`$, and the nonzero resultant would be too small to be divisible by $`p`$. Equation (5) therefore gives convergence to $`h_2(\alpha)`$. There is a positive density of primes splitting completely in the fixed splitting field, which also proves the assertion upon restriction to any density-one set. [Fixed-source reduction primes and quantifiers](https://arxiv.org/pdf/1810.13363#page=4)

It suffices to take the infimum over $`H<1/4`$. Indeed $`I(1/4)>1/6`$, using $`u^2=1-e^{-1/2}>0.39`$ and $`u\,\mathrm{arctanh}(u)\ge u^2+u^4/3`$. The degree-ten benchmark has log measure below $`1/6`$, and $`h_2(\alpha)\le H`$ follows from $`C_b(\alpha)\ge1/Y_b(\alpha)`$ and the native box bound. Thus sources with $`H\ge1/4`$ cannot lower the infimum. Finally $`I(H)\le h_2(\alpha)\le H`$ proves that $`h_{2,*}>0`$ is equivalent to the full positive gap. The exact binary infimum in this statement concerns collision probability. At general positive heights the comparison with log Mahler measure is by these two inequalities.

The earlier graph tests use an aggregate of periodic counts. Formula (1) uses a single fixed sign and period, ordinary fair bits and one translated set-membership probability, with no search over auxiliary primes. Its equivalence does not require that every individual multiplier with slow full growth pass a prescribed early-width filter. Fixed algebraic sources producing a failure suffice on a positive-density set of primes. [Aggregate counts and their affine graphs](one-prime-field-graph-counts-the-product-of-the-short-periods.md)

## The sharp first-drop threshold with the same period

The same modulus also measures the sharp benchmark, by enlarging the input digit cap. Form $`D_t(x)`$ from words on the first $`t`$ positions with integer digits of absolute value at most $`2^{j+1}`$. On these *residues* declare $`v\sim v'`$ when $`v-v'\in(1+x^t)B`$, with the same set $`B`$ as in (1). For every sufficiently large input this is an equivalence relation and its number $`N_{p,x}`$ of classes is exactly $`R_t`$.

Indeed every equality used in this relation lifts by the preceding norm bound, with the extra factor $`2^{j+2}`$ in the input one-norm costing only $`O(j^2)=o(n)`$ in the log norm. Conversely, for a pair in the same native quotient class, the bound on the absolute values of the quotient at the embeddings gains only the same factor $`2^{j+2}`$. Interpolation again puts its power-basis representative inside $`B`$. This also makes the label independent of the representative of each original residue.

All quotient classes occur. In the ring $`\mathbb Z[T]/(T^t+1)`$ multiplication by $`P`$ has a nonsingular integer matrix $`L`$ of size $`t`$. The quotient by its image is exactly $`A_t`$. Its columns are cyclic translates of the coefficient vector of $`P`$ with a sign change at the boundary. Every absolute row sum is at most $`\|P\|_1\le2^d e^H`$. Given any integer representative $`v`$, subtract $`L`$ times the vector obtained by rounding $`L^{-1}v`$ coordinatewise to the nearest integer. The residual coordinates have magnitude at most $`\|P\|_1/2<2^{j+1}`$, as required.

It follows from (4) that $`\ln N_{p,x}/t=H+o(H)`$ uniformly. Consequently, over these prime-field tests the infimum of the lower limits of $`t^{-1}\ln N_{p,x}`$ equals the infimum of log Mahler measures. The fixed-source realization and the density-one assertion follow as in the preceding section. In particular, if $`\tau`$ is the degree-ten benchmark measure, persistence at every dyadic width starting at 64 is equivalent to having $`\liminf t^{-1}\ln N_{p,x}\ge\ln\tau`$ on every such sequence. A strict drop produces a single fixed source violating this on a positive-density set of primes. The normalized class count retains the measure at general positive heights; (1) retains the ordinary binary collision exponent. [Dyadic first-drop equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)
