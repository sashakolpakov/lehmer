# Binary growth at the sum and difference of a multiplier and its inverse

For $`x\in\mathbb F_p^\times`$ put $`u=x+x^{-1}`$ and $`v=x-x^{-1}`$. Write $`S_m(y)`$ for the subset sums of $`1,y,\ldots,y^{m-1}`$ and $`\rho_m(y)`$ for their largest probability under independent fair bits. Fix $`C>0`$ and put $`n=\lceil C\log p\rceil`$. Here the bits multiply ordinary powers of each new multiplier. Sums on the list $`x^j+x^{-j}`$ satisfy a separate comparison. [Binary sums of the reciprocal trace powers](binary-subset-sums-of-the-reciprocal-trace-powers.md)

**One of the two parameters has polynomial anti-concentration.** For every $`\eta>0`$ there is $`\delta=\delta(C,\eta)>0`$ such that, outside $`O_{C,\eta}(X^\eta)`$ exceptional primes in $`(X,2X]`$,

```math
       \min\{\rho_n(u),\rho_n(v)\}\lt p^{-\delta}
               \qquad\text{for every pair with }u^2-v^2=4.           \tag{1}
```

This includes the pair above at every order of $`x`$.

**If one member has a heavy atom, the other has nearly maximal growth.** Given $`\epsilon>0`$, choose $`\delta>0`$ sufficiently small in terms of $`C,\epsilon`$. Outside $`O_{C,\epsilon}(X^{1-c})`$ primes per dyad for some $`c>0`$, if one member of the pair has $`\rho_n\ge p^{-\delta}`$, the other member $`y`$ satisfies

```math
        \log|S_n(y)|\ge\big(\min\{C\log2,1\}-\epsilon\big)\log p.   \tag{2}
```

For $`C\log2\lt1`$ the bound strengthens to $`|S_n(y)|=(1-o(1))2^n`$ uniformly after decreasing $`\delta`$. Also all binary words at $`y`$ are distinct through width $`\lfloor(1-\epsilon)\log p/\log3\rfloor`$ when $`0<\epsilon<1`$. The polynomial savings may depend on the fixed margins.

## Why the sign change forces a nonunit

The all-prime lifting theorem supplies an algebraic unit $`\alpha`$ reducing to the heavy input, of degree $`d\ll_C\delta\log p`$ and logarithmic Mahler measure $`H\ll_C\delta`$. It gives $`\rho_n(\alpha)\ge p^{-\delta}e^{-nE}`$ for $`E\ll(1+1/\delta)e^{-c_0/\delta}`$ and an absolute $`c_0>0`$. The order condition in its statement serves to exclude cyclotomic labels. Retaining them gives these bounds at every nonzero input. For input zero use $`\alpha=0`$ and $`d=1`$. [All-prime lift](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#how-many-algebraic-values-can-share-a-modular-sum) · [Height and order](short-power-hits-force-binary-anti-concentration-at-every-prime.md#degree-and-measure-from-a-heavy-atom)

The possible minimal polynomials throughout the dyad form a list of size $`X^{O_C(\delta)+o(1)}`$. Indeed take $`j=\lceil 2\delta\log(2X)/\log2\rceil+1`$. For small fixed $`\delta`$, we have $`j\le n`$ and $`2^{-j}\lt p^{-\delta}e^{-nE}`$. Adding independent later digits cannot increase the largest atom. Thus two distinct length-$`j`$ words coincide at $`\alpha`$, and its polynomial divides one of at most $`3^j`$ nonzero ternary words of length at most $`j`$. These give at most $`j3^j`$ factors in total. Add $`T`$ for input zero.

The house of $`\alpha`$ is at most $`e^H`$ for a unit. Choose $`\delta`$ with $`e^{2H}\lt3`$. For either sign, every root $`\beta`$ of $`Y^2=\alpha^2\pm4`$ is an algebraic integer, and all its conjugates have modulus strictly greater than one since

```math
         |\sigma\beta|^2=|(\sigma\alpha)^2\pm4|
                     \ge 4-|\sigma\alpha|^2>1.                       \tag{3}
```

Thus $`\beta`$ is nonzero and its absolute norm is greater than one. Every nonzero root of a nonzero ternary word is a unit, as its two end coefficients after trimming are $`\pm1`$. Consequently all binary words have distinct values at $`\beta`$, at every width. The same argument includes $`\alpha=0`$.

Every required modular output comes from such a $`\beta`$. Extend the prime of the power order realizing the input reduction to a prime in the splitting field of the quadratic over $`\mathbb Q(\alpha)`$. Its two integral roots reduce to $`\pm y`$ with multiplicity, so choose a root reducing to $`y`$. Each resulting field $`\mathbb Q(\alpha,\beta)`$ has degree at most $`2d`$ and the house of $`\beta`$ is at most $`\sqrt7`$.

If both atoms are heavy, let $`Q`$ be a polynomial on the list for the second input. Its roots are units or zero, so (3) implies $`Q(\beta)\ne0`$. Its absolute norm to $`\mathbb Q`$ is divisible by $`p`$ and has logarithm $`O_C((\log X)^2)`$ by the house and degree bounds. For each ordered pair of labels we test only two signs and two quadratic roots, since conjugation preserves norms. The dyadic prime divisors of all these nonzero norms number at most $`X^{O_C(\delta)+o(1)}`$. This proves (1).

## Transferring binary words to the other parameter

For one native lift $`\beta`$ and a difference word $`F`$ of width $`m=O_C(\log X)`$ with $`F(\beta)\ne0`$, the logarithm of its absolute norm from $`\mathbb Q(\alpha,\beta)`$ is at most $`2d(\log(2m)+m\log\sqrt7)`$. At most $`O_C(\log X)`$ dyadic primes divide it, and each admits at most $`2d`$ pairs of residue values for $`\alpha,\beta`$. For two independent fair words, average this bound over their difference. Summing across the list of labels and the $`O_C(1)`$ possible widths $`n`$, the total probability of collisions from distinct native values, counted over all marked roots at all dyadic primes, is at most $`X^{O_C(\delta)+o(1)}`$. Thus, for fixed $`0<\lambda<1`$, every such extra collision probability is at most $`X^{-1+\lambda}`$ on removing $`O(X^{1-\lambda/2})`$ primes, provided $`\delta`$ is sufficiently small.

By (3) the native collision probability is exactly $`2^{-n}`$. Cauchy–Schwarz gives $`|S_n(y)|\ge(2^{-n}+X^{-1+\lambda})^{-1}`$. Choose $`\lambda`$ below the margin in (2), and below $`1-C\log2`$ for the relative estimate. For exact distinctness, test all nonzero ternary words through width $`\lfloor(1-\epsilon)\log(2X)/\log3\rfloor`$ at once. There are at most $`(2X)^{1-\epsilon}`$ padded words. The same norms remove at most $`X^{1-\epsilon+O_C(\delta)+o(1)}`$ primes, proving the prefix assertion.

## Images of a slow original multiplier

Fix a nonconstant $`f\in\mathbb Z[T,T^{-1}]`$ other than a signed monomial $`\pm T^a`$. Given $`C,\epsilon>0`$, there exist $`R,\delta,c>0`$ such that outside $`O(X^{1-c})`$ primes per dyad, every $`x`$ of order exceeding $`R`$ with $`\rho_n(x)\ge p^{-\delta}`$ satisfies (2) for $`y=f(x)`$. In particular a slow original multiplier gives nearly maximal growth at **both** $`x+x^{-1}`$ and $`x-x^{-1}`$, as well as at $`1+x`$ and $`1-x`$. A finite family of maps admits common cutoffs.

For algebraic units $`\alpha`$ of growing degree $`d`$ and bounded logarithmic Mahler measure, their absolute heights tend to zero. Bilu's theorem gives equidistribution of their conjugates on the unit circle, including for roots of unity of growing degree. Since $`f(\alpha)`$ is integral, its absolute height is the average of $`\log^+|f|`$ over the conjugates of $`\alpha`$, taking zero at zeros of $`f`$. Truncation to a compact annulus about the circle gives

```math
 \liminf h(f(\alpha))\ge \frac1{2\pi}
          \int_0^{2\pi}\log^+|f(e^{it})|\,dt>0 .
```

Indeed Parseval gives $`\int |f|^2\,dt/(2\pi)=\sum_j |f_j|^2>1`$ on the unit circle. Continuity gives an arc on which $`|f|>1`$. Clearing the denominator of $`f`$ shows that $`[\mathbb Q(\alpha):\mathbb Q(f(\alpha))]`$ is at most the degree of the rational map $`f`$. Thus $`\log M(f(\alpha))\to\infty`$. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Consequently the transformed native largest atom is at most $`\exp[-n(\log2-o(1))]`$, uniformly at every width as $`d\to\infty`$. A nonzero nonunit has distinct binary values. For a unit $`\gamma`$ the native estimate is $`\rho_n(\gamma)\le e^{-nI(\log M(\gamma))}`$ with $`I(t)\to\log2`$ as $`t\to\infty`$. For a desired fixed error in this exponent, exclude bounded-degree nontorsion input labels by choosing $`\delta`$ small enough, using Northcott finiteness and $`H\ll_C\delta`$. Bounded-degree roots of unity have bounded order, and the residue order divides the native order. This supplies the stated constant $`R`$. [Finite native atom estimate](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Finally each conjugate of $`\alpha`$ and its inverse has modulus at most $`e^H`$. For $`H\le1`$ the house of $`f(\alpha)`$ is therefore bounded in terms of $`f`$ alone. Repeat the norm count above with $`\beta=f(\alpha)`$. Its native collision probability is at most its native largest atom, while the same dyadic bound applies to the extra collisions. Choosing the native rate error and $`\lambda`$ within the fixed margin proves (2) for $`f(x)`$. A uniform lower bound of positive exponent for every original high-order multiplier remains open.
