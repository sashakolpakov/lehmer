# Testing short relations at one root in characteristic two

Fix $`C>0`$ and use $`n=\lceil C\log p\rceil`$ positions at an odd prime $`p`$. A relation is an integer polynomial $`F`$ of degree below $`n`$ with $`F(x)=0\bmod p`$. Its cost is the sum of its absolute coefficients. Call $`x\in\mathbb F_p^\times`$ eligible when its order is at least $`(\log_2p)^2`$. For a fixed $`0\ne\zeta\in\overline{\mathbb F}_2`$, the test asks for one relation with $`\overline F(\zeta)\ne0`$, where the bar reduces the coefficients modulo two.

Write $`h_\zeta`$ for the infimum of $`\log M(P)`$ over minimal polynomials of nontorsion algebraic units with $`\overline P(\zeta)=0`$. Then:

- If $`C h_\zeta\ge1`$, every eligible multiplier at every sufficiently large prime passes the test at cost at most $`\exp(\sqrt{(\log2)\log p}+O_C(\log\log p))`$.
- If $`C h_\zeta<1`$, at a positive density of primes an eligible multiplier requires cost at least $`p^c`$, for some $`c>0`$ depending on $`C,\zeta`$.

In particular Lehmer's conjecture is equivalent to the existence of a **common** $`C`$ for which every fixed $`\zeta\ne0`$ passes at cost $`p^{o(1)}`$ for all eligible multipliers on a density-one set of primes. Both the cost function and the prime set may depend on $`\zeta`$.

## The threshold for one root

If $`\eta=\zeta^a`$ for a positive integer $`a`$, substituting $`T^a`$ in a polynomial for $`\eta`$ preserves Mahler measure. Some irreducible factor reduces to zero at $`\zeta`$, and every factor is again a nontorsion unit polynomial. Thus $`h_\zeta\le h_\eta`$. In particular the threshold depends only on the odd order of the root, and it decreases weakly under divisibility of orders. The polynomial $`T^3-T^2-T-1`$ vanishes at one modulo two. It has a single real root in $`(1,2)`$ and a nonreal conjugate pair of modulus below one, so $`h_\zeta\le h_1<\log2`$ for every $`\zeta`$. Every unit polynomial has a nonzero root modulo two. It follows that the infimum of all $`h_\zeta`$ is the usual Lehmer infimum, even along roots of orders $`\mathop{\mathrm{lcm}}(1,3,\ldots,2j+1)`$ as $`j`$ increases.

## An elementary proof of the upper bound

Put $`L=\log p`$, $`w=\sqrt{L\log 2}`$, $`U=\lceil e^w\rceil`$, $`d=\lceil L/\log U\rceil`$, $`K=16nU`$ and $`l=\lceil L\rceil`$. Make a random nonnegative word by taking at each position the sum of $`l`$ independent uniform digits in $`\{0,\ldots,K-1\}`$, independently across positions. Every word costs at most $`nl(K-1)`$. If one represents $`1/2`$, call it $`G`$. Then $`1-2G`$ is a relation reducing to one and meets the stated budget. [The half-distance certificate](parity-relations-and-the-distance-to-one-half-in-a-prime-cycle.md#one-parity-class-and-a-square-matrix-of-relations)

Suppose instead that some target is missed. Write $`D_K(t)=K^{-1}\sum_{b=0}^{K-1}\exp(2\pi i b t)`$. Fourier inversion at that target shows that some $`\xi\ne0`$ satisfies $`\prod_{j<n}|D_K(\xi x^j/p)|^l\ge1/(p-1)`$, since the contribution of the trivial character must be cancelled. Each factor before the $`l`$th power is therefore at least $`e^{-1}`$. The geometric series gives $`|D_K(t)|\le1/(2K\|t\|_{\mathbb R/\mathbb Z})`$. All centered representatives $`z_j\equiv\xi x^j\bmod p`$ satisfy $`|z_j|\le ep/(2K)`$.

There are $`(U+1)^d>p`$ digit words on the first $`d`$ positions. Subtract a pair with the same residue and remove any power of $`T`$ from the difference, obtaining a relation $`A`$ of degree below $`d`$ with nonzero endpoints and coefficient cost at most $`dU`$. For large $`p`$, $`d<n/2`$. At each shift within the interval, $`\sum_i A_i z_{i+j}`$ is divisible by $`p`$ and has absolute value below $`p`$, hence is zero. The nonzero endpoints extend the sequence uniquely in both directions over $`\mathbb Q`$. Let $`D`$ be its primitive integral minimal recurrence and $`r=\deg D`$. Then $`1\le r<d`$, and reducing the recurrence at the first position gives $`D(x)=0\bmod p`$.

Set $`h=n-2r+1`$, $`B=(z_{i+j})_{0\le i,j<r}`$ and $`B_h=(z_{h+i+j})_{0\le i,j<r}`$. The first matrix is nonsingular: any dependence gives a shorter recurrence on $`r`$ consecutive shifts and hence everywhere. The columns of both matrices reduce into a single line modulo $`p`$. Each mixed determinant is divisible by $`p^{r-1}`$, as one sees by integral column operations. Thus $`p^{1-r}\det(YB-B_h)`$ is integral. Its roots with multiplicity are the $`h`$th powers of the roots of $`D`$, by the companion matrix identity $`B_h=J^h B`$. Its primitive part is consequently, up to sign, $`\mathrm{Res}_T(D,T^h-Y)`$: this resultant is primitive because no nonzero reduction of $`D`$ can share a factor with $`T^h-Y`$ over a rational function field in $`Y`$. Its Mahler measure is $`M(D)^h`$, including when $`D`$ is nonmonic. Applying Hadamard on $`|Y|=1`$ now gives

```math
       M(D)^{n-2r+1}\le p(e\sqrt r/K)^r .
```

For large $`p`$ one has $`e\sqrt r/K<\exp(-2L/n)`$, whence $`n\log M(D)<L`$. This strict bound includes the critical endpoint. [The centered Hankel determinant](the-relative-kazhdan-constant-of-translation-and-one-dilation.md#long-intervals-with-small-translation-displacement)

Choose an irreducible factor $`Q`$ of $`D`$ vanishing at $`x`$. It has $`\deg Q<d`$ and $`\log M(Q)<L/n\le 1/C`$. Eligibility excludes a cyclotomic factor for large $`p`$: its degree would be at least $`\varphi(\mathrm{ord}_p x)>n`$. If $`C h_\zeta\ge1`$, the bound $`1/C\le h_\zeta<\log2`$ makes $`Q`$ a unit polynomial and forces $`\overline Q(\zeta)\ne0`$. Multiplying the bounds for its linear factors gives $`\|Q\|_1\le 2^{\deg Q}M(Q)\le e^{w+1/C}`$.

There is a smaller simultaneous budget if $`C h_{\mathrm M}\ge1`$, where $`h_{\mathrm M}`$ is the infimum over all nontorsion units. Take a fixed integer $`U>\exp(4/C)`$ in the same construction. Still $`d<n/2`$ and $`e\sqrt r/K<\exp(-2L/n)`$ for large $`p`$. Now the existence of $`Q`$ would contradict $`\log M(Q)<1/C\le h_{\mathrm M}`$. Every residue is therefore represented with nonnegative digits of total cost $`O_C(n^3)`$, at width $`n`$. A single relation reducing to one works for every $`\zeta`$ with this budget.

## The obstruction at a fixed unit

For the converse choose one fixed $`P`$ in the infimum with $`C\log M(P)<1`$. On a set of primes of positive density it splits and its reductions are eligible. Chebotarev gives the splitting density, and the norms of $`\alpha^j-1`$ for a root $`\alpha`$ and $`j\le(\log_2(2X))^2`$ delete only $`O_P((\log X)^4)`$ primes per dyadic interval $`[X,2X]`$. At a remaining reduction $`x`$, any passing $`F`$ cannot be divisible by $`P`$. Its nonzero resultant therefore satisfies

```math
      p\le |\mathop{\mathrm{Res}}(P,F)|
        \le \|F\|_1^{\deg P} M(P)^{n-1}.
```

This gives the lower bound with $`c=(1-C\log M(P))/\deg P`$. Each obstructing polynomial uses just one fixed residue root $`\zeta`$. [Eligible reductions of a fixed unit](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

## Two finite tests

Suppose the nonzero parity reductions of the relations of cost at most $`R`$ have monomial gcd $`T^a`$. One can make a single relation reducing exactly to $`T^a`$ in width at most $`2n`$ and cost at most $`2nR`$. Divide the reductions by $`T^a`$ and choose one, $`q`$, of maximal degree $`k`$. If $`k=0`$ one original relation already works. Otherwise the shifted quotients with shifts $`0,\ldots,k-1`$ span $`\mathbb F_2[T]/(q)`$ since they generate its unit ideal. Use at most $`k`$ such columns to represent one. The discrepancy is a multiple of $`q`$ of degree below $`2k`$, so at most $`k`$ further shifts of $`q`$ correct it. Add the corresponding shifts of the **original** integral relations. Each shift is below $`k`$, which preserves the asserted width and cost even if there are even coefficients below degree $`a`$.

For a direct pigeonhole test put $`f=[\mathbb F_2(\zeta):\mathbb F_2]`$ and suppose $`n\ge f`$. Let $`S_n(x)`$ denote the binary subset sums of the first $`n`$ powers. If $`2^f |S_n(x)|>p`$, a passing word has cost at most $`2n+f`$. Indeed, add each of the $`2^f`$ binary words of width $`f`$ to the doubled support $`2S_n(x)=\{2s:s\in S_n(x)\}`$. Two translates overlap. Their difference vanishes at $`x`$, and its parity evaluates at $`\zeta`$ to the difference of two distinct elements of the residue field, by independence of its first $`f`$ powers. The positive-density resultant obstruction above explains why this argument cannot guarantee subpower cost below the fixed-root threshold.
