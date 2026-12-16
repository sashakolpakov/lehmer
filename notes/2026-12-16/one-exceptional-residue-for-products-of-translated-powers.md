# One exceptional residue for products of translated powers

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $\operatorname{ord}_p(x)\ge n$ and $Y$ the number of different subset sums of the first $n$ powers starting at one. Put $g=\ln(Y)/n$. For an $h$-multiset $I$ of indices in $[0,n)$ form the monic polynomial

~~~math
                   F_I(Z)=\prod_{i\in I}(Z-x^i)\in\mathbb F_p[Z].
~~~

At **every prime**, if $g\le1/55$, the following holds for $2\le h\le8$. Choose any monic polynomial $U\in\mathbb F_p[Z]$ of degree $h-1$ with $U(0)\ne0$. Among all remainders $F_I\bmod U$, at most one has two different representations. That exceptional remainder has at most $n$ representations. Thus two distinct repeated remainders for a single $U$ give $Y>\exp(n/55)$. The same conclusion about the remainders holds along $g\to0$ for all $2\le h\le(\ln2-\epsilon)/g$, for each fixed $0<\epsilon<\ln2$ and sufficiently small $g$.

For example, at $h=3$ one may use any two different nonzero shifts, or the product and its first derivative at a single nonzero shift. One can also work at a root of an irreducible quadratic over $\mathbb F_p$. Both the modulus and the colliding tuples can be selected after seeing the powers. The earlier arbitrary-shift theorem gave one exceptional value for a product of two factors. Earlier higher-arity interpolation used several specified scalar arguments on the same two tuples. [Two-factor theorem](at-most-one-repeated-product-after-translating-a-short-power-list.md) · [Shifted interpolation](../2026-12-15/when-shifted-products-of-four-or-six-powers-force-binary-growth.md)

## Parallel differences at the same modulus

Use a reciprocal nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $H$, specializing to $x$. At $g\le1/55$ the fixed-scale inverse supplies $d\le(\ln p)/12$, $H<3/160$ and $\ln p/n>11/16$. Write $P_I(Z)=\prod_{i\in I}(Z-\alpha^i)$. Inversion of $\alpha$ gives an automorphism $\sigma$ on its field. The constant $p_I=P_I(0)$ is nonzero, and formally

~~~math
             Z^h\sigma\big(P_I(1/Z)\big)=P_I(Z)/p_I,                 \tag{1}
~~~

where the automorphism acts on the coefficients. [Marked inverse and the resultant bound](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

Suppose two distinct multisets collide modulo $U$. Their polynomial difference over the prime field is nonzero since the powers are distinct. It has degree at most $h-1$ and is divisible by $U$, so is a nonzero scalar times $U$. Its leading and constant coefficients are nonzero. This holds for each colliding pair. Thus all the modular differences are proportional. To lift their proportionality compare any two rows of difference coefficients, using the column of $Z^{h-1}$ as pivot. Every two-by-two minor on this pivot vanishes modulo $p$. As an integer polynomial in the base, the one-norm of a minor is at most $8h\binom{h}{\lfloor h/2\rfloor}$, and its degree is at most $(h+1)(n-1)$. This follows by expanding the elementary symmetric polynomials, since the pivot has one-norm at most $2h$ and degree at most $n-1$.

At $h\le8$ the logarithm of the norm of any nonzero native minor would be at most

~~~math
 d\ln(8\cdot8\cdot70)+9(n-1)H<\ln p
~~~

by $\ln(4480)/12+9(3/160)(16/11)<1$. Since a modular zero makes $p$ divide the norm, all these minors vanish natively. For growing arity use $H\le(1+o(1))g$ and $d/n=O(g/\ln(1/g))$. The coefficient bound contributes $o(n)$ and the degree term is at most $(\ln 2-\epsilon+o(1))n$ in the stated range. Therefore the same lifting holds. [Varying inverse bound](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

For any colliding pair with native polynomials $P,Q$ and constant coefficients $p_0,q_0$, define

~~~math
                     M_{P,Q}(Z)=\frac{p_0 Q(Z)-q_0 P(Z)}{p_0-q_0}.
~~~

The denominator remains nonzero modulo $p$. This polynomial is monic of degree $h$ and has zero constant term. By (1) it is the monic normalization of $Z^h\sigma((P-Q)(1/Z))$. Since all the native differences are proportional, all the polynomials $M_{P,Q}$ are the same. Modulo $p$, the definition shows that the common residue of $P,Q$ modulo $U$ equals the reduction of $M_{P,Q}$ modulo $U$. This proves uniqueness of the repeated remainder.

In any one fiber with two representatives, every pair of its distinct monic representatives differs by a nonzero multiple of $U$ of degree $h-1$. Their monic gcd is therefore the gcd of the remainder and $U$, the same for the entire fiber. Remove this common divisor. Different residual polynomials now have disjoint root multisets. Each residual polynomial still uses at least one of the original $n$ powers since $\deg U<h$, giving the claimed count. If each original tuple uses $h$ distinct sites and $U$ has no root among the powers, there are at most $\lfloor n/h\rfloor$ such tuples in the fiber.

## Two repeated residues at a nonsplit quadratic

At $p=100003$, $n=17$, $x=5$ use $U=Z^2+24670Z+15374$, irreducible over the prime field. The triples $(2,13,16)$ and $(0,6,15)$ both give $14635Z+73216$. The triples $(3,6,12)$ and $(2,9,13)$ both give $95641Z+50509$. These two repeated remainders certify growth at the original binary width. At the same multiplier all $153$ unordered pair sums of the first $17$ powers are distinct, and all $136$ unordered pair products from $1-x^i$ on the positive sites $1\le i<17$ are distinct. This shows how the quadratic reading can distinguish an input that passes both of those scalar pair tests.
