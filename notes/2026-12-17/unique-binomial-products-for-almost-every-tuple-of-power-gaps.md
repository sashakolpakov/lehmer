# Unique binomial products for almost every tuple of power gaps

Fix an integer $`k\ge1`$ and write $`B_u(z)=\prod_{i=1}^k(1+z^{u_i})`$ for an ordered tuple of positive integers. Use $`B_\varnothing=1`$. At a nonzero complex number $`\alpha`$ of infinite multiplicative order, consider

~~~math
                    B_u(\alpha)=\alpha^t B_v(\alpha),
           \qquad b=|v|\le k,\quad t\in\mathbb Z.                     \tag{1}
~~~

For $`1\le u_i\le W`$, at most $`C_k W^{k-1}`$ solutions have $`b<k`$, $`t\ne0`$, or a different multiset of positive gaps on the right. This counts the **whole ordered triples** $`(u,v,t)`$, allowing the $`v_j`$ and $`|t|`$ to be arbitrarily large. The constant is uniform in $`\alpha`$. Thus, outside these exceptional input tuples, the product determines every gap up to permutation and also determines its monomial shift. The earlier fixed-fiber bound gives a bounded number of representations of each nonzero value. [Fixed-fiber theorem](../2026-12-16/how-many-products-of-ordinary-sparse-sums-can-reach-one-residue.md)

## Native proof

Expand (1), retaining separate labels for equal monomials, and partition the signed terms into minimal vanishing blocks. In each block divide by the negative of a chosen term. The remaining monomial ratios solve a nondegenerate linear equation in a multiplicative group of rank at most $`k+b+1`$. Indeed they are a monomial image of the independent integer coordinates $`(u,v,t)`$ under exponentiation with base $`\alpha`$. The unit-equation theorem bounds the number of possible ratio tuples in that block solely in terms of $`k`$. There are only boundedly many partitions of at most $`2^{k+1}`$ labels. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

Since $`\alpha`$ has infinite order, each fixed ratio gives an integer linear equation on the exponents. For a nonempty system choose an integral solution $`(u^0,v^0,t^0)`$ with positive gaps. The integer solutions form its translate of an integer lattice. In coordinates on this lattice, call the linear parts of the gap and shift coordinates $`U_i,V_j,T`$. Along each vanishing block all monomials acquire the same Laurent monomial. Consequently there is a formal identity

~~~math
 \prod_i(1+\alpha^{u_i^0} Z^{U_i})
   =\alpha^{t^0} Z^T\prod_j(1+\alpha^{v_j^0}Z^{V_j}).               \tag{2}
~~~

Projection to the $`u`$ coordinates is injective on the lattice. Otherwise restrict (2) to a nonzero one-parameter direction in its kernel. The left side is a nonzero constant. On the right every factor must be a Laurent unit, so all $`V_j`$ vanish on that direction, as does $`T`$. This makes the direction zero in every original coordinate.

When the projection has rank $`k`$, the $`U_i`$ are linearly independent. The Newton polytope on the left of (2) is the sum of their $`k`$ segments, a parallelotope of dimension $`k`$. On the right it is a translate of the sum of at most $`k`$ segments. Equality forces exactly one right edge in each left edge direction and the same length for each one. Thus, after permutation, $`V_i=\pm U_i`$. Reorient the negative segments by factoring out their Laurent monomials. Comparing coefficients at a vertex and its $`k`$ neighbors gives $`\alpha^{u_i^0}=\alpha^{\pm v_i^0}`$ with the corresponding signs. Infinite order and positivity give $`v_i^0=u_i^0`$ and all signs positive. Equation (2) then gives $`t^0=0`$ and $`T=0`$. Every solution on this lattice has the claimed permutation form.

On each remaining lattice the projection has rank $`s\le k-1`$. Some $`s`$ of the input coordinates determine the full point, so the input box contains at most $`W^s`$ solutions. Summing over the bounded list of systems and $`0\le b\le k`$ proves the theorem.

## Ordinary subsets at every prime

Let $`n=\lceil\log_2p\rceil`$, let $`x\in\mathbb F_p^\times`$ have order at least $`n`$, and let $`Y_n(x)`$ count the subset sums of $`1,x,\ldots,x^{n-1}`$. If $`Y_n(x)\le e^{n/55}`$ and $`k\le11`$, the same $`O_k(W^{k-1})`$ exception bound holds for modular comparisons (1) whenever the two exponent supports together fit in an interval of span $`k(n-1)`$. This includes products of at most $`k`$ actual two-site sums from the original word on each side. Factoring out the two products of lower powers gives $`t`$ as the difference of their sums of lower exponents. The tuple count concerns these gaps and this shift.

Under the small-support assumption there is a monic irreducible unit polynomial vanishing at $`x`$, with a nontorsion root $`\alpha`$ of degree $`d\le(\log p)/12`$ and $`H=\log M(\alpha)<3/160`$. The small-support assumption already forces $`n\ge256`$. Clear the lowest monomial from the difference of the two products to obtain an integral polynomial $`F`$ with coefficient sum in absolute value at most $`2^{k+1}`$. A nonzero $`F(\alpha)`$ has integral norm divisible by $`p`$ if $`F(x)=0`$, while

~~~math
 \log |N F(\alpha)|\le d(k+1)\log2+k(n-1)H
 <\left(\log2+\frac{33}{160\log2}\right)\log p<\log p .
~~~

Thus every tested equality lifts to this one $`\alpha`$, and the native count applies. In particular, more than the stated number of exceptional input tuples certifies $`Y_n(x)>e^{n/55}`$. [All-prime inverse and product norm bound](../2026-12-16/how-many-products-of-ordinary-sparse-sums-can-reach-one-residue.md)

**Two unshifted factors.** At every slow prime as above, the $`\binom n2`$ products $`(1+x^a)(1+x^b)`$ with $`1\le a\le b<n`$ are all distinct. Indeed the small-support mark is reciprocal, so inversion of $`\alpha`$ is induced by a field automorphism. An equality with a second pair $`c,d`$ lifts by the preceding bound. Apply inversion to the common nonzero product and divide by that product. This gives $`\alpha^{-a-b}=\alpha^{-c-d}`$, hence $`a+b=c+d`$. Expanding now gives equal sums and equal products for the pairs $`\alpha^a,\alpha^b`$ and $`\alpha^c,\alpha^d`$. They are the root multisets of the same monic quadratic. Infinite order recovers the exponent multiset, including repeated entries. Thus a single collision between two different unordered pairs proves $`Y_n(x)>e^{n/55}`$ at the original prime.

## A sufficient test at larger windows

Fix $`k\ge1`$, $`L,A>0`$ and $`0<\eta<1`$. In the shifted test, set $`W=\lfloor Lp^{1/(k+2)}\rfloor`$, allow $`|t|\le kW`$, and test all positive gaps on both sides through $`W`$. In the unshifted test set $`t=0`$ and $`W=\lfloor Lp^{1/(k+1)}\rfloor`$. A multiplier passes a test if at least $`(1-\eta)W^k`$ ordered input tuples have only the permutation representations in (1). A positive exponential lower bound for $`Y_n(x)`$ on a density-one set of primes would suffice for the uniform positive-gap conjecture even if proved only at multipliers passing **both** tests and satisfying

~~~math
                     A\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2 .
~~~

To prove sufficiency, suppose there are nontorsion algebraic units $`\gamma`$ of arbitrarily small positive logarithmic Mahler measure. Fix one, put $`K=\mathbb Q(\gamma)`$, $`d=[K:\mathbb Q]`$, $`\beta=\gamma^2`$, and $`H_K=\sum_{\sigma:K\hookrightarrow\mathbb C}\log^+|\sigma\beta|=2\log M(\gamma)`$. Weight degree-one prime ideals over $`X<p\le2X`$ by $`\log p`$ and let $`x`$ be the image of $`\beta`$ in their residue field. Their total weight is $`(1+o_K(1))X`$ by the prime ideal theorem. Each $`x`$ is a square.

For either test take $`U`$ to be its window at $`2X`$, so $`W\asymp_k U`$ throughout the dyad for large $`X`$. Only $`O_k(U^{k-1})`$ input tuples have exceptional native representations. For each remaining comparison with nonzero native difference, the sum of the weights of ideals killing it is at most its log absolute norm, bounded by $`O_k(d+H_K U)`$. This follows from the coefficient bound above and total span at most $`2kU`$, since every initial monomial is a unit. There are $`O_k(U^{2k+1})`$ shifted comparisons and $`O_k(U^{2k})`$ unshifted ones. An ideal failing its test has at least $`\eta W^k/2`$ different input tuples with a new modular equality for all sufficiently large $`X`$. Dividing the total incidence weight by this threshold gives the bounds

~~~math
  O_{k,\eta}(dU^{k+1}+H_K U^{k+2}) \qquad\text{for the shifted test},
~~~

~~~math
  O_{k,\eta}(dU^k+H_K U^{k+1}) \qquad\text{for the unshifted test}.
~~~

The degree terms are $`o_K(X)`$ at the specified windows. To remove orders at most $`A\sqrt{2X}`$, sum the log norms of the nonzero $`\beta^j-1`$ through that bound. Each costs at most $`d\log2+jH_K`$, giving $`O_A(H_K X)+o_{K,A}(X)`$. Choose $`H_K`$ sufficiently small in terms of the fixed tests. A positive proportion of the ideal weight then passes everything. Each rational prime carries at most $`d\log(2X)`$ weight, so a positive proportion of primes in each large dyad carry a qualifying multiplier.

The native subset sums are algebraic integers satisfying $`|\sigma z|\le n\max(1,|\sigma\beta|)^{n-1}`$ at each embedding. Counting lattice points of $`\mathcal O_K`$ in this box gives $`Y_n(x)\ll_K n^d e^{(n-1)H_K}`$. Taking $`H_K`$ below any proposed positive rate contradicts that rate on a positive proportion of primes. The uniform lower bound for the multipliers passing the tests remains open. [Finite-field formulation](https://arxiv.org/abs/1810.13363) · [Degree-one prime counts at the square-root order cutoff](reversing-local-powers-in-simultaneous-ordinary-subset-sum-tests.md)
