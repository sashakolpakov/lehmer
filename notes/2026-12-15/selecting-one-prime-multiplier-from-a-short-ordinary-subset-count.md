# Selecting one prime multiplier from a short ordinary subset count

For $n\ge3$ run through the primes $2^{n-1}<p<2^n$ and the residues $x$ of multiplicative order greater than $p^{1/3}$. Let $Y_j(x)$ be the number of distinct ordinary subset sums of $1,x,\ldots,x^{j-1}$ modulo $p$. With $k=\lfloor\log_2 n\rfloor$, select a pair $(p_n,x_n)$ minimizing **only $Y_k(x)$**. Use the smallest $p$ and then the smallest positive residue to break ties. Every sufficiently large range has eligible pairs.

Let $`s_*`$ be the infimum of the limiting ordinary binary log support per site over nontorsion algebraic units. Then

~~~math
                 \lim_{n\to\infty}\frac{\log Y_n(x_n)}{n}=s_* .         \tag{1}
~~~

The selection needs just $k$ powers at a time. At the selected pair, every diverging sequence of widths $j_n\le n$ with $j_n/k\to\infty$ has the same limit. In particular the convergence is uniform for $k^2\le j\le n$. The prime has exactly $n$ binary digits, so the last measurement is at its natural logarithmic width. A fixed positive lower rate along even one unbounded subsequence of the selected pairs would give the full uniform short-width prime bound. The positivity of (1) remains open.

The construction works also for collisions. Select a pair maximizing the number of equal **ordered** pairs of length-$`k`$ ordinary binary words instead, using the same order and tie rule. Writing $q_j(x)$ for that collision probability, the limit of $-j^{-1}\log q_j(x)$ at these selected pairs equals the infimum $\gamma$ of the native collision exponents, uniformly on the same range. The two choices can select different pairs. [Native support and transfer to every eligible prime at the shorter width](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md) · [Comparison with the selection by rational Gram determinants](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [Published finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## Upper comparison on every interval of primes

Use $b_j=\log Y_j$ for the support problem and $b_j=-\log q_j$ for the collision problem. In each setting the selection minimizes $b_k$. Both sequences are subadditive at a fixed multiplier, in a prime field or in characteristic zero. For collisions, simultaneous collisions of two separate blocks give a collision of the whole word. In either case $0\le b_j\le j\log2$, and $b_j/j$ at a fixed algebraic unit tends to its infimum over $j$.

Every fixed nontorsion algebraic unit $\alpha$ has an eligible reduction in the specified prime interval at every sufficiently large $n$. Write $Q$ for its minimal polynomial. By Chebotarev the completely split primes of its splitting field have positive density in these dyadic intervals. If a root modulo $p$ has order at most $p^{1/3}$, then $p$ divides the product of the nonzero $\mathrm{Res}(Q,X^i-1)$ through $i\le 2^{n/3}$. Each log absolute resultant is at most $(\deg Q)\log2+i\log M(Q)$ by taking the product over complex roots. Thus there are $O_Q(2^{2n/3}/n)$ such exceptional primes in the interval, fewer than the completely split primes there. Native equalities persist on reduction, giving $b_k(x_n)\le b_k(\alpha)$ for each fixed $\alpha$ eventually. Taking the upper limit and then the infimum over $\alpha$ gives $`\limsup_n b_k(x_n)/k\le s_*`$ or $\gamma$ as applicable. [Completely split primes and high-order reductions](../2026-12-14/counting-subset-sum-rates-in-one-interior-interval-at-a-common-order.md)

In particular the selected value eventually satisfies $b_k(x_n)/k<\log(6/5)$. Indeed the degree-ten example has $M<6/5$, and the lattice embedding count bounds the limiting native support rate by $\log M$. The collision rate is at most the support rate by Cauchy–Schwarz.

## Why the same pair works up to the full width

There is now a nonzero signed difference of width $k$ vanishing at $x_n$, since the collision-free value of $b_k/k$ is $\log2$. After trimming and choosing its sign, take a monic irreducible factor $Q$ vanishing at $x_n$ modulo $p_n$. Its degree is at most $k$, it is a unit polynomial, and $M(Q)\le\sqrt k$ by the coefficient norm of the signed difference. A cyclotomic factor through degree $k$ has order at most $2k^2$ by the elementary totient bound. Such a factor cannot vanish at the selected order for large $n$.

Every signed difference $W$ through width $k$ vanishes at $x_n$ exactly when $Q\mid W$ in $\mathbb Z[X]$. Otherwise the nonzero resultant has absolute value at most $k^k(\sqrt k)^k<p_n$, and cannot vanish modulo $p_n$. Thus the entire short partition agrees with that at a root of $Q$. In particular its largest fiber as a proportion of binary words is at least $e^{-b_k}$: use the reciprocal of the support size in the first case, or the collision probability in the second. The binary atom bound makes every such proportion at most $\exp[-k I(\log M(Q))]$. The increasing function $I$ has $I((\log3)/2)>(\log3)/4>\log(6/5)$. Consequently $M(Q)<\sqrt3$.

This gives exactly the saving required at natural width. For every signed difference $W$ of width at most $n$ coprime to $Q$,

~~~math
               0<|\mathrm{Res}(Q,W)|
                    \le n^k(\sqrt3)^n<2^{n-1}\lt p_n
~~~

at large $n$. The comparison with $2^{n-1}$ uses $k\log n=o(n)$ and $\sqrt3<2$. Every partition through width $n$ therefore agrees with the native one for this same $Q$. At all these widths, $b_j(x_n)/j$ is at least the appropriate native infimum. For an upper bound at $j\ge k$, division into blocks gives

~~~math
          \frac{b_j(x_n)}j\le \frac{b_k(x_n)}k+\frac{k\log2}{j}.
~~~

Combining these two comparisons with the fixed-source upper limit proves (1) and its collision analogue. One may use any $k\to\infty$ satisfying $k\log n=o(n)$ in place of the displayed logarithmic schedule. [Binary atom bound including the numerical inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)


For a finite example, at $n=8$ the two rules both select $p=131,x=11$. Direct enumeration at $k=3$ gives seven sums and ten equal ordered pairs, including the eight diagonal pairs. At width eight the numbers are 87 and 914. The order of 11 is 65, and $11^2+11-1=131$. At a complex root of $X^2+X-1$ the width-eight count is 88 sums and 912 equal pairs. Thus equality with the native partition at full width needs the resultant estimate and its sufficiently-large-width condition, even if a relation has already been identified at the probe width. [Exact verification of the selection and all eight boundary counts](verify_cyclic_nonunit_differences.py)

## One boundary count on the selected prime cycle

There is also a test of (1) with a fixed edge direction at each selected pair. Write $S_j$ for its set of ordinary sums. Let $e_j$ be the fraction of $y\in S_j$ with $y+x_n^{-1}\notin S_j$. This is the fraction of endpoints at the end of an occupied run when traversing the prime cycle in steps of $x_n^{-1}$. With $h=\lfloor n/2\rfloor$ the exact limiting mean is

~~~math
                 \lim_n \frac1h\sum_{j=n-h}^{n-1}\log(1+e_j)=s_* .
~~~

Indeed $S_{j+1}=x_n S_j\cup(x_n S_j+1)$, so $1+e_j=Y_{j+1}/Y_j$. The sum telescopes and (1) applies at both end widths. For $0\le e\le1$, one has $e\log2\le\log(1+e)\le e$. Thus a uniform positive rate is equivalent to the following event having probability bounded below along some unbounded sequence of lengths: choose a width uniformly in this last half, then choose an endpoint uniformly from the **distinct** sums at that width, and find its next neighbor missing. The choice of the single prime and multiplier used no boundary data. Proving such a probability bound remains open.

## Why freezing the short width changes the test

Fix a constant $k\ge3$ instead of letting it grow. Then both selection rules above give a **positive** lower rate at width $n$ unconditionally. Indeed a golden-ratio reduction occurs in each sufficiently large prime interval and already has a nontrivial width-three collision. A selected pair must also have a collision, giving a noncyclotomic factor $Q$ from the fixed finite width-$`k`$ list. Put $C_k=\max(2,\sqrt k)$, take any fixed $0<\eta<\min(1,\log2/\log C_k)$, and put $j=\lfloor\eta n\rfloor$. Since $M(Q)\le C_k$, the inequality $j^k C_k^j<2^{n-1}$ eventually transfers the entire width-$`j`$ partition. The minimum of $I(\log M(Q))$ over this finite nonempty list is strictly positive. The width-$`j`$ normalized log support and negative log collision probability are both at least this minimum. Support is nondecreasing with width, and collision probability is nonincreasing by convolution with an independent suffix, so both full-width rates have positive lower limits as well. A bounded short search would give this same answer even if the unrestricted rate vanished. The growing-width quantifier in (1) is essential to the equivalence proved here.
