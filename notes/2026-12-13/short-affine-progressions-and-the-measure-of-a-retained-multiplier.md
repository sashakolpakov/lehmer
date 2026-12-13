# Short affine progressions and the measure of a retained multiplier

Let $`p`$ be an odd prime and $`n=\lceil\log_2p\rceil`$. Retain $`x\in\mathbb F_p^\times`$ when the $`2n`$ jumps $`\pm x^j`$, $`0\le j<n`$, are distinct and their undirected Cayley graph has distance greater than $`n^3`$ from zero to $`1/2`$. Define $`A`$ from the tail word with jumps $`x,\ldots,x^{n-1}`$ as in the [weighted consecutive-overlap formula](the-weighted-count-of-consecutive-primitive-matches.md).

There is an absolute $`c>0`$ such that the following holds at every sufficiently large retained prime. Suppose three distinct indices $`u,v,w`$ in $`[0,n)`$ satisfy

```math
 \frac{x^w-x^u}{x^v-x^u}=\frac{a}{b}\pmod p,\qquad
 0<\max(|a|,|b|)\le c\,\frac{n^2}{\sqrt{\ln(2n)}},\quad b\ne0.
```

Then

```math
 A\le \frac{1}{2(\theta_0^2-1)},\qquad \theta_0^3-\theta_0-1=0,\quad \theta_0>1.  \tag{1}
```

In particular three powers in *any* dilation and translate of an integer interval of this length give an absolute bound on the run statistic. Equivalently, above the bound (1) every such interval contains at most two powers. The implication also applies to a rational ratio coming from positions scattered across the cycle.

## Three powers and the reciprocal embedding

The retention theorem gives a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$ of degree $`d`$ and measure $`M<2`$, with

```math
   (M^{n-1}/p)^{1/d}\le C\sqrt{\ln(2n)}/n^2.                              \tag{2}
```

For any integer polynomial $`F`$ of degree below $`n`$, its native value has absolute norm at most $`\|F\|_1^d M^{n-1}`$. If $`F(x)=0`$ and that bound is less than $`p`$, then $`F(\alpha)=0`$. In particular this lifts all signed binary comparisons, and the native overlap bound gives $`A\le1/[2(M^2-1)]`$. [Retention theorem, equation (3)](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#from-the-distance-to-an-approximating-character) · [Lifting the overlap statistic](the-weighted-count-of-consecutive-primitive-matches.md)

Apply this to $`F(T)=b(T^w-T^u)-a(T^v-T^u)`$, for which $`\|F\|_1\le4\max(|a|,|b|)`$. If $`\alpha^{-1}`$ were conjugate to $`\alpha`$, the ratio at both embeddings would equal $`a/b`$. Direct division gives

```math
 \frac{\alpha^{-w}-\alpha^{-u}}{\alpha^{-v}-\alpha^{-u}}
  =\alpha^{v-w}\frac{\alpha^w-\alpha^u}{\alpha^v-\alpha^u}.
```

The common ratio is nonzero and $`\alpha^{v-w}\ne1`$. Hence $`\alpha`$ is nonreciprocal and Smyth's theorem gives $`M\ge\theta_0`$, proving (1). Geometrically the pairs $`(\alpha^j,\alpha^{-j})`$ lie on the hyperbola $`XY=1`$, whose intersection with an affine line has at most two points. [Smyth's nonreciprocal measure theorem](https://doi.org/10.1112/blms/3.2.169)

The measure constant is attained in unbounded degrees. The identity $`1+\theta_0^7=2\theta_0^5`$ follows by reducing the powers modulo $`T^3-T-1`$. For each $`k\ge1`$ the polynomial $`T^{3k}-T^k-1`$ has measure $`\theta_0`$, since substitution of $`T^k`$ preserves measure. Every root $`z`$ is nontorsion and satisfies $`1+z^{7k}=2z^{5k}`$. The reciprocal argument just given excludes $`z^{-1}`$ as its conjugate. Every irreducible factor therefore has measure at least $`\theta_0`$. Multiplicativity proves that the polynomial is irreducible of degree $`3k`$. For each fixed $`k`$ there are arbitrarily large reducing primes of this unit, and at all sufficiently large ones the multiplier is retained since $`\theta_0<\sqrt2`$. Its three observable powers have exponents $`0,5k,7k`$. This proves sharpness for the measure conclusion. The overlap bound can be strict. [Reducing primes and retention for a fixed source](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#reaching-the-limiting-value)

## A bounded number of visits in higher rank

For each integer $`r\ge1`$ there are $`C_r,c_r>0`$ with the following property. Consider any progression

```math
 B=g_0+\sum_{i=1}^r[0,L_i)_{\mathbb Z}\,g_i,\qquad
 V=\prod_{i=1}^r L_i\le c_r n^2/\sqrt{\ln(2n)}.
```

If more than $`C_r`$ powers lie in $`B`$, then some positive power $`\alpha^q`$ has degree at most $`r`$. For $`r\ge2`$ let $`m_r`$ be the least measure of a nontorsion algebraic unit of degree at most $`r`$. It exceeds one by Kronecker's theorem and finiteness in bounded degree and bounded measure. The conclusion gives

```math
                    M\ge m_r,\qquad A\le 1/[2(m_r^2-1)].                  \tag{3}
```

For $`r=1`$ no nontorsion rational unit exists, so the number of visits is always bounded. The hypothesis uses the specified presentation volume and allows an improper presentation.

At each visit $`j`$ choose coordinates $`z_{ij}`$ and form the column $`v_j=(1,z_{1j},\ldots,z_{rj})`$. If their rank is $`k`$, choose $`k`$ basis columns and $`k`$ coordinate rows giving a nonzero minor $`D`$. For every visit, Cramer's rule gives $`D v_j=\sum_i D_i v_{j_i}`$ with all determinants bounded in absolute value by $`k!V`$. This bound follows by expanding the minors and using the coordinate lengths on the selected rows. The first coordinates give $`\sum_iD_i=D`$. Projection to the cycle gives the same relation among the powers of $`x`$. By (2) its polynomial of coefficient sum at most $`(k+1)!V`$ vanishes at $`\alpha`$ when $`c_r`$ is small enough. All the visiting native powers thus belong to a rational affine subspace of dimension at most $`k-1\le r`$.

Partition the conjugates of $`\alpha`$ according as their ratio is a root of unity. If there are more than $`r`$ classes, take $`r+1`$ representatives $`\lambda_i`$. Evaluating the rational affine subspace under these embeddings places all the vectors $`(\lambda_1^j,\ldots,\lambda_{r+1}^j)`$ from visits in a proper affine complex hyperplane. Its equation is an exponential sum with at most $`r+2`$ terms, including the possible constant term with base one. All ratios of distinct bases are nontorsion, since the conjugates are nontorsion and come from different classes.

Such a sum has at most $`C_r`$ integer zeros. Discard terms with zero coefficients. For each zero select a minimal vanishing subsum and divide by one of its terms. The resulting nondegenerate unit equation has at most $`r+1`$ variables in the cyclic group generated by the vector of the corresponding base ratios. In each chosen subsum an exponent is determined by its ratio vector, since every individual ratio is nontorsion. The rank-one unit-equation bound and the bounded number of subsums give $`C_r`$. This proves there are at most $`r`$ classes if the visit count exceeds $`C_r`$. Take $`q`$ to be a common multiple of all torsion-ratio orders. The distinct conjugates of $`\alpha^q`$ then correspond exactly to those classes. [Evertse, Schlickewei and Schmidt, linear equations in a multiplicative group](https://annals.math.princeton.edu/2002/155-3/p04)

Let $`K=\mathbb Q(\alpha)`$, $`k_0=\mathbb Q(\alpha^q)`$ and $`y=N_{K/k_0}(\alpha)`$. The unit $`y`$ is nontorsion because $`y^q=(\alpha^q)^{[K:k_0]}`$. Taking products of $`\max(1,|\sigma(\alpha)|)`$ over embeddings extending each embedding of $`k_0`$ gives $`M(y)^{[k_0:\mathbb Q(y)]}\le M(\alpha)`$. This proves (3).

A sequence with unbounded weighted overlaps must therefore avoid even a constant number of visits to each fixed-rank progression in the stated volume range. The arguments leave open whether such dispersed lists can have unbounded overlap.

## Dispersion and distance for an arbitrary jump list

There are lists of $`n`$ jumps whose signed neighbors are all distinct and whose distance from zero to $`1/2`$ exceeds $`n^3`$, with $`\ln|\Sigma|=O(\sqrt n)`$ and $`A\ge\lfloor(n-1)/2\rfloor/4`$. They also satisfy the short-progression restrictions above. In particular those restrictions allow long runs for additive lists without the power recurrence.

Take the first jump to be $`1`$ and put $`q=\lfloor(n-1)/2\rfloor`$. Choose independent integer offsets $`U_i`$ uniformly in $`[1,D]`$ with $`D=\lceil\exp(\sqrt n)\rceil`$. The tail contains the $`q`$ pairs $`U_i,U_i+1`$. Include one further independent offset if another site is needed. The probability of any repeated positive jump or of an additional copy of one is $`O(n^2/D)`$. Negative jumps are distinct from the positive ones for large $`p`$. Every walk of $`n^3`$ steps has an integer lift of magnitude at most $`n^3(D+1)<(p-1)/2`$. All binary sums lie in $`[0,n(D+1)]`$.

Conditional on the sums of the two bits in each pair and on the unpaired bit when it is present, the remaining endpoint is a translate of a binomial law with parameters $`K,1/2`$ where $`K`$ is the number of pairs of total one. The run functional $`A`$ is concave in endpoint mass, since every minimum in its definition is concave. Here all the laws have a common omitted site and their runs have finite lengths. For a binomial law the superlevel intervals all have midpoint $`K/2`$. Total variance and the uniform-interval variance formula give $`A=K/2`$ exactly. Consequently $`A\ge\mathbb E K/2=q/4`$ for the full tail law.

For fixed $`r`$, with probability tending to one, no set of at most $`r+2`$ distinct offsets, each shifted by either zero or one, satisfies a nontrivial integer linear relation with coefficients of magnitude at most $`(r+2)!n^2`$. Conditional on every other offset, a nonzero coefficient leaves at most one permitted value of its remaining offset, with probability $`1/D`$. All relevant sums have modulus below $`p`$ for large $`n`$, so the argument works in the cycle as well. A union bound costs $`n^{O_r(1)}/D`$. Cramer's rule now shows that every translated rank-$`r`$ progression of presentation volume at most $`n^2`$ contains sites from at most $`r+1`$ distinct offsets, and hence at most $`2(r+1)+1`$ sites including the initial jump. A sequence meeting this for every fixed $`r`$ follows by diagonal selection.

More specifically, with probability tending to one there is no triple of distinct sites having a difference ratio of rational height at most $`n^2`$. In an affine relation involving three distinct sites, all three coefficients of such a ratio are nonzero. After grouping by offsets, a nonzero random coefficient remains whenever one offset occurs just once. If the triple consists of a pair and the initial jump, the affine coefficient sum is zero and the initial coefficient is nonzero, so the combined pair coefficient is also nonzero. The same conditioning and union bound apply. Thus even the two-visit restriction for all short translated intervals can hold with linearly growing $`A`$ in these lists.
