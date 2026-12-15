# Multiplicative independence of three-term ordinary subset sums

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`Y_p(x)`$ count the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ for a multiplier $`x`$ of order at least $`n`$. Given any prescribed $`L(p)\to\infty`$, set $`t=\min(\lfloor L(p)\rfloor,\lfloor(n-1)/3\rfloor)`$ and define

~~~math
 U_{p,t}(x)=\left\langle 1+x^j+x^{3j}:1\le j\le t,\quad
                      1+x^j+x^{3j}\ne0\right\rangle\subseteq\mathbb F_p^\times .
~~~

On a set of primes of relative density one, for every fixed $`\epsilon>0`$ and $`0<\delta<1/2`$, every eligible multiplier satisfying $`|U_{p,t}(x)|\le p^{1-\epsilon}`$ has $`Y_p(x)>p^\delta`$ for all sufficiently large retained primes. The set of retained primes can be chosen to work simultaneously for these fixed parameters, with the onset depending on them. Each generator uses exactly three ordinary positions. The estimate allows the three-term sums to generate a group of order $`p^{1-o(1)}`$ even when the binary support is small.

The characteristic-zero ingredient is uniform in the choice of unit. Put $`F(Z)=1+Z+Z^3`$. Given an integer $`m\ge1`$ and a bound $`H_0`$ there is a finite $`J`$ such that for every nontorsion algebraic unit $`\alpha`$ with $`\log M(\alpha)\le H_0`$ one can find $`m`$ indices in $`[1,J]`$ for which the values $`F(\alpha^j)`$ are multiplicatively independent together with $`\alpha`$. The selected indices may depend on $`\alpha`$.

## A family with separate root radii

The real root of $`F`$ is $`-\rho`$ with $`0<\rho<1`$, since the real cubic is strictly increasing and changes sign between $`-1`$ and zero. Its other roots are conjugates of modulus $`\rho^{-1/2}`$. Consequently the two radii for $`F_j(Z)=F(Z^j)`$ are $`\rho^{1/j}`$ and $`\rho^{-1/(2j)}`$. All these radii are distinct across different $`j`$. In particular the $`F_j`$ are pairwise coprime over the rationals, none has a root on the unit circle, and every $`F_j`$ has Mahler measure $`1/\rho`$.

Write $`c=\log(1/\rho)/4`$. For any finite $`J`$ choose disjoint closed annuli of positive thickness about the $`2J`$ circles of these radii, all disjoint from the unit circle and lying where $`|\log |z||\ge c/j`$ for the two circles attached to $`j`$. An index is bad for $`\alpha`$ if one of its conjugates lies in either of those two annuli. Distinct bad indices use different conjugates. Since $`\alpha`$ is a unit, the sum of $`|\log |z||`$ over all conjugates is $`2\log M(\alpha)`$. Therefore

~~~math
                       \sum_{j\ \mathrm{bad}}\frac{c}{j}\le 2H_0 .
~~~

Choose $`J`$ so that $`c\sum_{m\le j\le J}1/j>2H_0`$. At least $`m`$ indices are good. For each good $`j`$, along any sequence of degrees $`d\to\infty`$ and units at this measure bound, the conjugate measures converge to Haar probability on the unit circle by Bilu's theorem, since the absolute logarithmic height is at most $`H_0/d`$. All conjugates lie in the fixed compact annulus between $`e^{-H_0}`$ and $`e^{H_0}`$. On this compact set truncate $`\log|F_j(z)|`$ from below at a fixed level low enough that it is unchanged outside the chosen root annuli and on the unit circle. This continuous test function has integral $`\log(1/\rho)`$ on the circle by Jensen's formula. It coincides with the untruncated function at every conjugate for a good index. The list of indices is finite. Thus, uniformly over the good indices,

~~~math
                   d^{-1}\log|N F_j(\alpha)|=\log(1/\rho)+o(1).
~~~

Here and below norms refer to $`K=\mathbb Q(\alpha)`$. [Bilu's equidistribution theorem for points of small height](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1)

## Common prime ideal factors have small total weight

For distinct fixed indices $`i,j`$ put $`R=|\mathop{\mathrm{Res}}(F_i,F_j)|\ge1`$. For nonzero evaluations their principal ideals in the ring of integers satisfy

~~~math
 \log N\gcd\big((F_i(\alpha)),(F_j(\alpha))\big)
       =O_{i,j,H_0}\!\left(d^{2/3}(\log(2d))^{1/3}\right).
~~~

To see this, the monic irreducible polynomial $`P`$ of $`\alpha`$ has $`1\le|\mathop{\mathrm{disc}}P|\le d^d e^{(2d-2)H_0}`$ by the Vandermonde determinant and Hadamard's inequality. Fix a rational prime $`\ell\mid R`$ and normalize the valuation by $`v_\ell(\ell)=1`$. All $`d`$ roots $`z_s`$ of $`P`$ in an algebraic closure of $`\mathbb Q_\ell`$ are units. A ball $`v_\ell(z-\beta)\ge b>0`$ contains at most $`1+O_{\ell,H_0}(\sqrt{d\log(2d)/b})`$ roots. Each pair inside contributes at least $`2b`$ to the valuation of the discriminant, and all other pairs contribute nonnegatively.

Integral Bézout coefficients for the resultant show $`\min(v_\ell F_i(z_s),v_\ell F_j(z_s))\le v_\ell(R)`$, and the analogous minimum vanishes outside the primes dividing $`R`$. If $`v_\ell F_i(z_s)\ge (\deg F_i)b`$, at least one root $`\beta`$ of the monic $`F_i`$ has $`v_\ell(z_s-\beta)\ge b`$. Take $`b=(\log(2d)/d)^{1/3}`$ in the ball estimate. Summing the minimum valuations over the $`d`$ embeddings and multiplying by $`\log\ell`$ gives the contribution to the displayed log norm. Indeed each prime ideal over $`\ell`$ occurs at its local degree, and the embedding valuation divides its ideal valuation by the ramification index. Adding the finitely many primes proves the assertion in the maximal order.

For good $`j`$, take the vector of finite-prime ideal valuations of $`F_j(\alpha)`$. It is nonnegative. Its sum weighted by the logarithms of ideal norms is $`d\log(1/\rho)+o(d)`$, while every pairwise coordinate minimum has weighted sum $`o(d)`$. If some product with signed integer exponents were a power of $`\alpha`$, choose a nonzero exponent of maximal absolute value, attached to index $`i`$. At each prime ideal the valuation vector of that element is bounded by the sum of the other vectors because the valuation of the product is zero. It is therefore bounded by the sum of its pairwise minima with the other vectors, coordinate by coordinate. The weighted sums contradict each other for large $`d`$. A relation supported only on $`\alpha`$ is excluded by nontorsion.

## Completing the bounded degrees

At bounded degree and bounded Mahler measure there are finitely many possible minimal polynomials by the coefficient bounds from the root product. For each resulting $`\alpha`$, build $`m`$ independent elements inductively. Track all prime ideals over three and all prime ideal divisors of the values selected previously. Choose $`j`$ a multiple of the order of $`\alpha`$ modulo $`\mathfrak p^{v_{\mathfrak p}(3)+1}`$ at every tracked prime. Then $`v_{\mathfrak p}(F(\alpha^j))=v_{\mathfrak p}(3)`$ at all of them, since $`F(1)=3`$. Along these multiples $`|N F(\alpha^j)|\to\infty`$. The factors at exterior conjugates grow at rate $`3j\log M(\alpha)`$ in total logarithm, the factors at inside conjugates tend to one, and those on the circle are bounded above and away from zero. Hence a new prime ideal must divide the value for some arbitrarily large such $`j`$. In a relation, the latest participating element has a prime ideal absent from all earlier elements and from the unit $`\alpha`$. This rules out the relation. Taking a finite maximum of the indices obtained and the large-degree cutoff $`J`$ proves the characteristic-zero assertion.

## Returning to one prime and the original binary width

Fix $`0<\delta<1/2`$. On a dyad $`X<p\le2X`$ outside $`o(X/\log X)`$ primes, every eligible $`x`$ with $`Y_p(x)\le p^\delta`$ lifts to a root of a polynomial in a common list of $`X^{o(1)}`$ monic irreducible nontorsion unit polynomials, each of degree $`O(\log X)`$ and log Mahler measure at most $`H_0(\delta)`$. For orders above $`(\log_2p)^2`$ this is the bounded-measure inverse at width $`\lfloor\log_2p\rfloor`$, whose support is at most the support at the ceiling width. For lower eligible orders the shifted-prime divisor estimate removes orders up to $`4(\log_2X)\log_2(2\log_2X)`$, outside a vanishing fraction of primes. From there through $`(\log_2p)^2`$ the totient exceeds the word length by $`r/\varphi(r)\le1+\log_2r`$. The native cyclotomic word is then dissociated, and the collision comparison at any exponent strictly between $`\delta`$ and $`1/2`$ removes these slow marks outside another vanishing fraction. [Bounded-measure list and inverse](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#apply-the-count-to-a-single-cyclic-group) · [Removal of smaller orders](the-shortest-bilinear-relation-between-two-slow-prime-multipliers.md#applying-the-finite-calculation-at-primes) · [Cyclotomic collision comparison](../2026-12-11/a-square-root-bound-for-ordinary-binary-subset-sums-below-square-root-order.md#comparing-a-single-reading-with-a-complex-root-of-unity)

Fix $`m`$ and select an independent $`m`$-tuple from the bounded prefix $`J(m,H_0)`$ for each catalogue polynomial. This works at every conjugate. Discard the dyadic prime divisors of the norms of the selected elements to keep their reductions nonzero; their total logarithmic cost is $`X^{o(1)}`$. For a nonzero vector of exponents in $`[-T,T]^m`$, clear negative powers and take the difference of the resulting two products. Its norm is a nonzero rational integer by independence. Each conjugate of the difference has absolute value at most $`2(1+e^{JH_0}+e^{3JH_0})^{mT}`$. Thus the combined log norm cost over the list and all the vectors is at most $`A_X T^{m+1}`$ with $`A_X=X^{o(1)}`$. For any fixed $`0<\gamma<1/(m+1)`$ take $`T=\lfloor X^\gamma\rfloor`$. These costs eliminate $`o(X/\log X)`$ primes. At each remaining slow mark all $`(T+1)^m`$ monomials with exponent vectors in $`[0,T]^m`$ are distinct. Eventually the chosen indices are within $`t`$, hence $`|U_{p,t}(x)|\ge(T+1)^m`$.

Choose $`m`$ and then $`\gamma`$ with $`m\gamma>1-\epsilon`$ to obtain the asserted exponential bound on $`Y_p(x)`$ whenever the subgroup is small. For a single density-one set take parameters $`\epsilon=1/k`$ and $`\delta=1/2-1/k`$ for $`k\ge3`$. Choose increasing dyadic thresholds $`h_k`$ so that on every dyad of index $`h\ge h_k`$ the exceptional fraction for the first $`k`$ choices is below $`1/k`$ and their finitely many required indices fit inside $`t`$. On $`h_k\le h<h_{k+1}`$ remove their union. This gives the simultaneous assertion by dyadic summation. The same monomial argument can include $`x`$ itself as one additional coordinate when the group under consideration also contains $`x`$.

## A free set of products at every prime when the binary rate is small

There is also an estimate at every prime, without discarding any primes. Along any sequence of eligible multipliers for which $`g=\log Y_p(x)/n\to0`$, put $`v=\log(1/g)`$. Fix positive constants

~~~math
                 a<\frac{\log2}{\log3},\qquad b<\frac{1}{3\sqrt[3]{4}},
 \qquad k=\lfloor av/g\rfloor,\qquad J=\lfloor\exp(bv/g^{1/3})\rfloor .
~~~

Eventually $`3J<n`$, every $`F_j(x)`$ for $`1\le j\le J`$ is nonzero, and the products

~~~math
         \prod_{j=1}^{J} F_j(x)^{u_j},\qquad
          u_j\ge0,\quad \sum_{j=1}^{J}u_j\le k,
~~~

are all distinct in the prime field. In particular **all the first $`k`$ three-term ordinary sums are multiplicatively dissociated**: two different subsets of these $`k`$ labels have unequal products. On the longer prefix, the generated group has size at least $`\binom{J+k}{k}`$, whose logarithm is at least $`(ab-o(1))v^2/g^{4/3}`$. These products are assembled from ordinary subset sums; the subset-sum count $`Y_p(x)`$ enters through $`g`$.

Here is a degree argument. The all-prime inverse supplies a marked nontorsion unit $`\alpha`$ of degree $`d`$ with $`H=\log M(\alpha)\le(1+o(1))g`$ and $`d/n\le(1+o(1))g/v`$. The degree tends to infinity by finiteness at bounded degree and measure. Voutier's bound gives $`H>\tfrac14(\log\log d/\log d)^3`$. Writing $`D=\log d`$, we have $`D>(4H)^{-1/3}\log D`$, so first $`\log D\ge (1/3-o(1))v`$ and then $`D\ge (1/(3\sqrt[3]{4})-o(1))v/g^{1/3}`$. In particular $`3Jk<d<n`$ eventually. [All-prime marked bounds, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Voutier's height bound](https://arxiv.org/pdf/1211.3110#page=3)

Two distinct nonnegative exponent lists of sum at most $`k`$ give distinct polynomials since the nonconstant monic $`F_j`$ are pairwise coprime. Their difference $`W`$ has degree at most $`3Jk<d`$, so $`W(\alpha)\ne0`$. The log of its absolute norm is at most

~~~math
             d(\log2+k\log3)+3Jk H
                \le (a\log3+o(1))n<\log p .
~~~

Indeed each product has coefficient one-norm at most $`3^k`$, and evaluation costs at most this times $`\max(1,|z|)^{3Jk}`$ at each conjugate $`z`$. The last degree term is at most $`dH=o(n)`$. An equality between the two products modulo $`p`$ would make $`p`$ divide this nonzero norm. Applying the same degree and norm bounds directly to the single polynomial $`F_j`$ excludes zero evaluations. Counting the multisets of at most $`k`$ factors gives the binomial bound; $`\binom{J+k}{k}\ge(J/k)^k`$ and $`\log k=o(\log J)`$ give the stated exponent.
