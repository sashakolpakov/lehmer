# When mean-square approximation forces an exact eta product

At width $`n`$, let $`d_n`$ be the least degree minimizing $`2^{\deg P}\|P^{[n]}\|_1`$ among monic minimal polynomials of nontorsion algebraic units. The roots of $`P^{[n]}`$ are the $`n`$th powers of those of $`P`$, counting multiplicities. Write $`\Pi_d(q)=\prod_{n\ge1}(1-q^n)^{-d_n}`$. For a fixed real, even, periodic sequence $`w_n`$ form $`\Pi_w`$ in the same way. Use logarithms with constant coefficient zero and define

~~~math
 \mathcal E_w(t)=2t\int_0^1
 \left|\log\Pi_d(e^{-t+2\pi i x})-\log\Pi_w(e^{-t+2\pi i x})\right|^2\,dx .
~~~

**Rigidity theorem.** The lower limit of $`\mathcal E_w(t)`$ as $`t\downarrow0`$ is zero if and only if $`d_n=w_n`$ for every sufficiently large $`n`$. Then every $`w_n`$ is an integer, and the exact ratio is the finite rational product $`\prod_n(1-q^n)^{w_n-d_n}`$. The paired residue classes of the periodic product supply generalized eta factors, and the zero residue supplies an ordinary eta factor, up to a rational power of $`q`$. A positive power clears possible half-exponents for a self-opposite residue. [Periodic model and eta factors](the-partition-product-of-the-least-winning-degrees.md#a-quasimodular-form-with-the-same-leading-term-at-every-rational-cusp) · [Eholzer and Skoruppa on modular units](https://arxiv.org/abs/q-alg/9704004)

For the degree-ten benchmark take $`w_n=10`$ and put $`C=\zeta(2)^2\zeta(3)/\zeta(4)=5\zeta(3)/2`$. Under persistence the error tends to zero. A first drop forces

~~~math
                 \liminf_{t\downarrow0}\mathcal E_{10}(t)\ \ge\ 46^2 C .       \tag{1}
~~~

Equality in (1) forces $`d_n=56`$ eventually. An upper bound strictly below $`46^2 C`$ along one sequence of radii tending to one would exclude the first drop. Bounded error along such a sequence against any fixed periodic model already forces attainment of a positive minimum. Establishing either upper bound for the unrestricted sequence remains open.

## Recovering the degree error from the logarithm

Put $`u_n=d_n-w_n`$ and $`b_n=[q^n]\log(\Pi_d/\Pi_w)`$. Expansion, divisor inversion and Parseval give

~~~math
 b_n=\sum_{j\mid n}\frac{u_{n/j}}{j},\qquad
 u_n=\sum_{j\mid n}\frac{\mu(j)}{j}\,b_{n/j},\qquad
 \mathcal E_w(t)=2t\sum_{n\ge1}|b_n|^2e^{-2nt}.
~~~

If the infimum of log Mahler measure is unattained, $`d_n\to\infty`$. Indeed the log minimum score divided by $`n`$ tends to that infimum. Bounded-degree winners have bounded measure and thus come from a finite family, so a bounded-degree subsequence would give an attaining polynomial. Now $`u_n\to\infty`$, and all negative early terms together cost at most $`O(1/n)`$ in $`b_n`$. Thus $`b_n\to\infty`$ and $`\mathcal E_w(t)\to\infty`$. If a degree $`D`$ attains the infimum, the score bounds $`2^d M(P)^n\le 2^d\|P^{[n]}\|_1<4^d M(P)^n`$ put every winning degree below $`2D`$. All late winners then belong to one finite family of attaining polynomials. [Score bounds and attainment](the-partition-product-of-the-least-winning-degrees.md#the-leading-term-at-the-positive-real-cusp)

For a sequence $`v`$ write $`\|v\|_t^2=2t\sum_{n\ge1}|v_n|^2e^{-2nt}`$. In the attained case $`u_n`$ is bounded. Inserting zeros between terms, keeping $`v_{n/j}`$ at multiples of $`j`$, gives norm $`j^{-1/2}\|v\|_{jt}`$. Thus $`\sup_t\|b\|_t\le\zeta(3/2)\sup_t\|u\|_t<\infty`$. In the inverse series the tail over $`j>J`$ has norm at most $`\sup_t\|b\|_t\sum_{j>J}j^{-3/2}`$. Along a sequence with $`\|b\|_t\to0`$, each fixed term in the inverse tends to zero since $`\|b\|_{jt}\le\sqrt j\,\|b\|_t`$. Taking $`J\to\infty`$ gives $`\|u\|_t\to0`$ along the same sequence.

## Why infinitely many sparse exceptions cannot survive

Each score in the finite family is a maximum of finitely many signed sums of the coefficients of $`P^{[n]}`$, including its factor $`2^{\deg P}`$. Each such expression is a sum of powers of nonzero algebraic numbers with constant coefficients. All order comparisons and ties therefore depend on the signs of finitely many real power sums.

Restrict to residue classes $`n=r+Bm`$, taking $`B`$ divisible by the period of $`w`$ and all orders of root-of-unity ratios of distinct bases in these comparisons. Also take it divisible by the number of components in the closure of the powers of the tuple of all their phases. This closure is a compact subgroup of a finite-dimensional torus and has finitely many components. On each progression combine equal powered bases and discard terms with zero coefficient. A comparison with all terms gone is an exact permanent tie.

For any remaining comparison let $`\rho`$ be the maximum modulus among its bases as a function of $`m`$, and let $`V_m`$ be the sum over bases of that modulus. For every $`\epsilon>0`$, eventually

~~~math
                          |V_m|\ \ge\ \rho^m e^{-\epsilon m}.
~~~

Indeed each nonempty sum over a subset of these terms has only finitely many zeros by Skolem–Mahler–Lech, as the distinct bases have no root-of-unity ratios. Use the lower bound for a sum of algebraic $`S`$-units with no vanishing subsum. The maximum at the chosen embedding is comparable to $`\rho^m`$ and conjugate sizes grow at most exponentially. One may clear algebraic denominators by a common positive integer power before applying the bound. Choosing the exponent in that bound sufficiently small and absorbing its constant proves the display. The lower-modulus terms are $`O((\kappa\rho)^m)`$ for some $`\kappa<1`$. Thus eventually the sign agrees exactly with the sign of $`V_m`$, which is nonzero. [Ouaknine and Worrell, Theorem 4.1 and the proof of Proposition 4.2](https://www.cs.ox.ac.uk/people/james.worrell/ultimate4.pdf#page=8)

The signs of all these leading sums at an orbit point remain constant on a relatively open neighborhood of that point in the phase torus, by continuity after division by $`\rho^m`$. The neighborhood has positive Haar measure, and rotation by the tuple of powered phases visits it with positive lower density on the progression. This follows by equidistribution on the orbit closure, for example by using a continuous minorant supported in the neighborhood. On those visits, beyond the finite sign exceptions, the least winning degree is the same. Hence any mismatch $`d_n\ne w_n`$ at a sufficiently late index recurs on a set of positive lower density. The finitely many possible degree errors on that progression have a positive minimum magnitude among nonzero values. Such an error prevents $`\|u\|_t`$ from tending to zero on any sequence, by retaining $`n\le1/t`$ in its squared norm. This proves eventual equality. Conversely, if $`u`$ has finite support then $`b_n=O(1/n)`$, so $`\mathcal E_w(t)=O(t)`$.

## The threshold for the first drop

The benchmark comparison gives $`d_n=10`$ eventually under persistence and $`d_n\ge56`$ eventually following a drop. In the second case write $`b_n=46\sigma_{-1}(n)+c_n`$, where $`c_n`$ are the log coefficients for $`d_n-56`$. Early negative terms give $`c_n\ge-K/n`$ for fixed $`K`$. Their cross-term error in the normalized second moment tends to zero since $`\sigma_{-1}(n)\le1+\log n`$. [Eventual degree floor](the-partition-product-of-the-least-winning-degrees.md#the-leading-term-at-the-positive-real-cusp)

The mean square of $`\sigma_{-1}`$ is $`C`$. On expanding divisors, the mean through $`N`$ tends by domination to $`\sum_{j,k\ge1}(jk\,\mathrm{lcm}(j,k))^{-1}`$. Writing $`j=ga,\ k=gb`$ with $`(a,b)=1`$ gives $`\zeta(3)\zeta(2)^2/\zeta(4)`$ and proves summability. Abel averaging gives the same limit. Consequently

~~~math
                  \mathcal E_{10}(t)\ \ge\ 46^2 C+\mathcal E_{56}(t)-o(1)
                  \quad(t\downarrow0)
~~~

after a drop. This proves (1), and equality in the lower limit gives $`\liminf\mathcal E_{56}(t)=0`$. The rigidity theorem then gives eventual degree 56. The mean-square rigidity theorem also applies with a fixed degree cutoff wherever the allowed family contains a nontorsion unit, since a least measure at bounded degree is attained. Its use at a cutoff supplies no uniform error bound when the cutoff is removed.
