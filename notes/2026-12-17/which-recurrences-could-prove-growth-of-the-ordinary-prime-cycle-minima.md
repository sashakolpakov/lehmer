# Which recurrences could prove growth of the ordinary prime-cycle minima?

At integer width $`n`$ let $`y_n`$ be the **integer** minimum, over primes $`2^{n-1}<p\le2^n`$ and $`x\in\mathbb F_p^\times`$ of order at least $`n`$, of the number of ordinary subset sums of $`1,x,\ldots,x^{n-1}`$. Eligible marks exist at all sufficiently large widths by Bertrand's postulate and cyclicity. Set any missing initial values to one. Write $`h`$ for the infimum of log Mahler measure among nontorsion algebraic units.

For comparison, the published binary formulation calls $`p`$ bad at threshold $`\delta`$ if some $`x`$ of order at least $`(\log_2 p)(\log_2\log_2\log_2 p)`$ has at most $`p^\delta`$ subset sums at every degree through $`\lfloor\log_2 p\rfloor`$. Lehmer's conjecture is equivalent to requiring, for each $`\epsilon>0`$, a $`\delta>0`$ for which the number of such primes up to $`X`$ is $`O_\epsilon(X^\epsilon)`$. At odd primes our $`n`$ positions are exactly the largest of those degree windows. Our dyadic minimum uses the lower order cutoff $`n`$ and retains every prime in each dyad. The argument below establishes the gap-versus-zero dichotomy for that minimum. [Breuillard and Varjú, Definition preceding Theorem 4 and Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

## What would suffice for the integer counts

Let $`b_j`$ be integers satisfying an eventual nonzero fixed-order linear recurrence with polynomial coefficients, allowing complex coefficients. On any fixed progression $`n=aj+b`$ with $`a\ge1`$ the following comparison for some $`c,C>0`$ and all sufficiently large $`j`$ would imply $`h>0`$.

~~~math
                   y_n^{\,c}/n^C\le 1+|b_j|\le n^C y_n^{\,C}.               \tag{1}
~~~

In particular an exact recurrence on just one progression suffices. No model satisfying (1) for the unrestricted minima is established here.

Indeed if $`h=0`$ one has at all large widths

~~~math
 \frac{\log y_n}{n}\longrightarrow0,\qquad
 \log y_n\gg n\left(\frac{\log\log n}{\log n}\right)^3 .                   \tag{2}
~~~

For the first estimate fix a nontorsion unit $`\alpha`$ of degree $`d`$ and log measure $`0<H<\log2`$. Chebotarev's asymptotic for primes splitting completely in its Galois closure supplies one in every sufficiently large dyad. For $`r<n`$, the nonzero norm of $`\alpha^r-1`$ has absolute value at most $`2^d e^{rH}<2^{n-1}`$ eventually. Thus the reduction has order at least $`n`$. Its support is at most the native binary support, itself at most $`C_\alpha n^{C_\alpha}e^{nH}`$ by the conjugate-box estimate. Take $`H`$ arbitrarily small. [Prime splitting and native support bound, Breuillard and Varjú, Lemma 5](https://arxiv.org/pdf/1810.13363#page=4)

For the second estimate write $`g=(\log y_n)/n`$. At a minimizing mark with $`g`$ small the all-prime inverse gives a nontorsion unit of degree $`O(n)`$ with log measure at most $`g+O(e^{-c_0/g})`$. The degree-height bound is $`\gg(\log\log n/\log n)^3`$ uniformly in that range, including bounded degrees by finiteness at bounded measure. A fixed lower bound on $`g`$ suffices at the other marks. [Marked inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Voutier's bound](https://arxiv.org/abs/1211.3110)

By (1) and (2), if $`h=0`$ then $`\sum b_j z^j`$ has radius one and its coefficients grow in magnitude faster than every fixed power of $`j`$. Pólya–Carlson says an integer series of radius one is rational or has the unit circle as a natural boundary. A polynomial-coefficient recurrence gives a linear differential equation with polynomial coefficients, so its generating function can have finite-plane singularities only among the finitely many zeros of a leading coefficient. Rationality would give at most polynomial coefficient growth at radius one by partial fractions. This excludes (1). It also shows that the integer count series itself has a natural boundary on every such progression if the gap vanishes. Conversely, $`h>0`$ gives $`\liminf(\log y_n)/n>0`$ by the marked inverse, and then $`b_j=2^{aj+b}`$ satisfies (1) with suitable constants. [Pólya–Carlson theorem](https://arxiv.org/abs/2206.00862) · [Related criterion for Gram determinants](../2026-12-15/the-mahler-infimum-from-an-integer-generating-function-of-binary-relations.md)

## Rigidity for the logarithms of integers

Let $`A_j\ge1`$ be integers with $`\log A_j=o(j^2)`$. If $`\log A_j`$ satisfies such a recurrence over $`\overline{\mathbb Q}`$, a fixed finite set contains every prime divisor of every term. For each such prime $`\ell`$, its valuations $`\nu_\ell(A_j)`$ are eventually affine functions with rational coefficients on the residue classes of a common period.

To prove this, start past the integer zeros of the leading recurrence coefficient. In each equation expand all logarithms in the finitely many prime logarithms occurring there. These logarithms are independent over $`\mathbb Q`$ by unique factorization and over $`\overline{\mathbb Q}`$ by Baker's theorem. Thus each valuation separately satisfies the recurrence. Primes absent from the finite starting list never appear later. With rational recurrence coefficients the argument needs only unique factorization. [Baker's theorem, Proposition 2.1](https://doi.org/10.4153/S0008439519000468)

Each valuation sequence is integer valued, $`o(j^2)`$ and has a D-finite generating function. Unless finitely supported its radius is one. Pólya–Carlson again gives rationality. The shifts of this rational sequence span a finite-dimensional space over $`\mathbb Q`$, as is seen by taking ranks of finite minors of its integer Hankel matrix. Evaluating at finitely many coordinates embeds the additive group generated by the shifts in $`\mathbb Z^r`$. This group is a lattice in its span. The shift preserves it, and its powers grow at most polynomially on a basis of shifts by evaluation at the chosen coordinates. All its eigenvalues are algebraic integers with every conjugate of modulus at most one. Kronecker makes them zero or roots of unity. Jordan form gives eventual polynomials on residue classes, rational by interpolation. Subquadratic growth restricts their degrees to at most one.

## The log scores admit no such recurrence

Write $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$ and $`g_m=\log G_m`$, where $`P`$ runs over the minimal polynomials of nontorsion units and the transform powers their roots with multiplicity. **For every $`a\ge1`$ and $`b\ge0`$, the sequence $`g_{aj+b}`$ admits no polynomial-coefficient linear recurrence over the algebraic numbers.** At width $`m`$ the log score of a degree-$`D`$ unit of log measure $`H`$ lies between $`mH+D\log2`$ and $`mH+2D\log2`$, and hence $`g_m/m\to h`$.

Under a recurrence the lemma would give $`g_{aj+b}=(aj+b)h+O(1)`$, since every residue class has this same limiting slope per width. The lower score bound would then bound the winning degrees on the progression. Bounded degrees and measures give a finite pool of polynomials, and a recurring winner attains $`h`$. Thus $`h>0`$. On each residue class the slope $`ah`$ per index $`j`$ is also a nonnegative rational linear combination of prime logarithms, since the valuations are nonnegative and eventually affine. Hence $`e^{Nh}`$ is a rational integer greater than one for some positive integer $`N`$. But $`e^h`$ is now the Mahler measure of a monic unit polynomial and is an algebraic unit: pair complex-conjugate outside roots and choose signs for real outside roots to express the measure as a product of units. This is a contradiction.

The level-nine Hecke input $`B(q)=\sum_{3\nmid n}(\sum_{d\mid n}g_d)q^n`$ also fails to be D-finite over $`\overline{\mathbb Q}(q)`$. Its coefficients are logarithms of integers, including $`\log1`$ at multiples of three, and they are $`O(\sigma_1(n))=O(n\log(2n))`$. The lemma would make them eventually affine on residue classes and therefore $`O(n)`$. If $`h>0`$, at indices prime to three the coefficients are at least $`h\sigma_1(n)`$. But $`\sigma_1(n)/n`$ is unbounded even there: take $`n`$ to be the least common multiple of all integers through $`M`$ prime to three and sum reciprocals of those divisors. If $`h=0`$, then $`g_m\to\infty`$, since bounded scores on a subsequence would force bounded degrees, a recurring winner and attainment of zero. At primes $`p\ne3`$ the coefficient $`g_p+g_1`$ is therefore unbounded but $`o(p)`$. Some residue class contains infinitely many such primes, contradicting affinity there.

The Hecke averages of this log input still converge to an explicit modular form. Criterion (1) concerns an integer counting model, for which the recurrence obstruction for log scores does not apply. [Hecke limit](hecke-averages-of-the-minimum-scores-and-the-radius-of-their-generating-function.md) · [Earlier prime-divisor obstruction for dyadic indices](../2026-12-16/prime-divisors-of-the-scores-under-an-exact-modular-dyadic-trace.md)
