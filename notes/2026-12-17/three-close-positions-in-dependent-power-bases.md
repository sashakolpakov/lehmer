# Three positions at fixed differences in dependent power bases

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d\ge3`$. Assume that quotients of distinct conjugates are never roots of unity, equivalently that $`\mathbb Q(\alpha^v)=\mathbb Q(\alpha)`$ for every positive integer $`v`$. Call a set of $`d`$ distinct exponents dependent if their powers of $`\alpha`$ are linearly dependent over $`\mathbb Q`$.

**Theorem.** There is a finite list of patterns $`\{0,a,b\}`$, $`0<a<b`$, such that every dependent set contains a translate of one of the patterns. The list size is bounded solely in terms of $`d`$. Its offsets can depend on $`\alpha`$. The number of dependent ordered tuples of distinct exponents in $`[0,m)`$ is $`O_d(m^{d-2})`$. If the minimal polynomial is reciprocal, the bound improves to $`O_d(m^{d-3})`$.

## From a vanishing determinant to fixed differences

Let $`z_1,\dots,z_d`$ be the conjugates. The embedding matrix of a rational power basis is Vandermonde and invertible. Therefore the exponents $`n=(n_1,\dots,n_d)`$ are dependent exactly when $`\det(z_j^{n_i})=0`$. Its expansion has $`N=d!`$ signed characters of $`\mathbb Z^d`$. Its zero set in $`\mathbb Z^d`$ is a union of at most

~~~math
              N^N \exp\big(N(6N)^{3N}(d+1)\big)
~~~

lattice cosets, each contained in the zero set. Indeed, at each zero partition the terms into minimal vanishing subsums. Within each part divide by one term to get a nondegenerate linear equation with right side one. The unsigned ratio vectors form a multiplicative group of rank at most $`d`$ as the image of $`\mathbb Z^d`$. The theorem of Evertse, Schlickewei and Schmidt bounds the possible ratio vectors per part by $`\exp((6N)^{3N}(d+1))`$, including the one-variable case. The simultaneous preimage of specified ratios for all parts is empty or a lattice coset, and fixing the ratios preserves each vanishing subsum. Counting partitions and choices proves the claim. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/pdf/math/0409604#page=2)

Take a coset $`n^0+H`$ with distinct coordinates at $`n^0`$. Group indices whose coordinate functionals agree identically on $`H`$. Choose $`t\in H`$ with distinct coordinate values on different groups, avoiding finitely many proper rational hyperplanes in its span. Let $`v_j`$ denote the classes of the conjugates in the real vector space obtained by tensoring their multiplicative group modulo torsion with $`\mathbb R`$. They are distinct by assumption. Choose a linear functional $`w`$ taking distinct values at the $`v_j`$.

For a determinant term indexed by a permutation $`\pi`$, consider the weight $`\sum_i t_i w(v_{\pi(i)})`$. Equal characters on $`H`$ have equal weights, by evaluation at $`t`$. By the rearrangement inequality, the maximizing permutations assign the sorted conjugates to the groups in increasing order of $`t_i`$, with arbitrary permutations within each group. This follows also by swapping any strictly inverted pair. All maximizing terms give the **same** restricted character, since coordinates within each group agree on all of $`H`$. The coefficient of that character on $`n^0+H`$ is, up to sign, the product of the embedding minors on the matched blocks evaluated at $`n^0`$. Every other term has smaller weight and belongs to a different character class from the maximizers. Distinct characters on a group are linearly independent as complex-valued functions, so this product must vanish.

Singleton minors never vanish. In a two-element group the minor can vanish only if $`\big(z_j/z_{j'}\big)^{n_i^0-n_{i'}^0}=1`$ for two distinct conjugates and two distinct exponents, excluded by hypothesis. There must be at least three coordinates in one group. Their pairwise differences are fixed everywhere on the coset. Sorting the three exponents at $`n^0`$ supplies one pattern for that coset. Its direction $`H`$ has rank at most $`d-2`$. A rank $`r`$ lattice has an injective projection on some $`r`$ coordinates, so any one of its translates has at most $`m^r`$ points in this box. This proves the first bound.

## Reciprocal units and sharpness

For a reciprocal unit under these hypotheses, any three distinct powers are rationally independent. Two distinct powers are independent since no nonzero power has degree one. A three-term dependence would give $`u+v\alpha^a+w\alpha^b=0`$ for nonzero rationals $`u,v,w`$ and $`0<a<b`$. The equality holds also at $`\alpha^{-1}`$. Multiplying $`u+v\alpha^{a}=-w\alpha^b`$ by its counterpart at the inverse gives

~~~math
              \alpha^a+\alpha^{-a}=\frac{w^2-u^2-v^2}{uv}\in\mathbb Q .
~~~

This would give $`\alpha^a`$ degree at most two.

If $`H`$ had rank $`d-2`$, it would have finite index in the lattice where the three identified coordinates coincide. Fix the three exponents at their values in $`n^0`$. Every remaining coordinate then varies independently in an arithmetic progression of a common positive stride $`v`$, since $`H`$ contains $`v e_j`$ on every remaining coordinate axis. The corresponding progression of powers spans $`\mathbb Q(\alpha)`$ by the degree of $`\alpha^v`$. Starting with the three independent powers, choose the other coordinates in turn to extend them to a basis. This contradicts vanishing on the coset and proves the improved bound.

The reciprocal exponent is attained already in degree four. Take $`P(T)=T^4-3T^3-3T+1`$. Writing $`t=T+T^{-1}`$ reduces it to $`t^2-3t-2=0`$. One root is greater than two and the other lies strictly between minus two and two. Over the real quadratic trace field, $`t^2-4`$ has a negative conjugate and is not a square. Hence $`P`$ is irreducible, with one real root $`\alpha>1`$, its inverse and a unit-circle pair. If a quotient of distinct conjugates were torsion, an automorphism sending its numerator to $`\alpha`$ would send its denominator to a different root of the same modulus. Only one root has that modulus. Translating the exponents $`\{0,1,3,4\}`$ now gives at least $`m-4`$ dependent sets for $`m\ge5`$.

## Boxes at the same prime multiplier

In the fixed-source prime reduction, take the log measure of the power-stable source below both the proposed binary rate and the logarithm of the real root of $`T^3-T-1`$. Smyth's nonreciprocal bound then makes the source reciprocal, and its degree may be required to exceed any fixed cutoff if the infimum is zero. Keep the high-order primes of the fixed-source argument, with $`X=2^{m-1}`$. Choose the side length $`L=\lfloor(X/(A m^4))^{1/d}/2\rfloor`$ for fixed $`A\ge1`$. For each independent $`d`$-subset of positions, each nonzero difference of digits gives a nonzero algebraic integer whose log absolute norm is $`O_\alpha(\ln X)`$. Consequently at most $`O_\alpha((2L)^d)`$ prime ideals in the dyad can spoil that box. All $`d`$-site progressions can be protected at once at cost $`O_\alpha(m(2L)^d)=o(X/\ln X)`$, since their translations use the same test. [Prime selection and norm estimate](on-slow-multipliers-with-nearly-full-digit-boxes-at-scattered-positions.md) · [Smyth's bound, survey §2](https://arxiv.org/abs/math/0701397)

Among the retained ideals, numbering $`\gg_\alpha X/\ln X`$, the mean fraction of failing $`d`$-sets is $`O_\alpha(m^{-3})`$. Dependent sets cost $`O_d(m^{-3})`$ by the theorem and the norm estimate gives $`O_\alpha((2L)^d\ln X/X)=O_\alpha(m^{-3})`$ for each independent set. At least half the ideals meet twice the mean bound, and each rational prime accounts for at most $`d`$ such ideals. Thus a positive relative proportion of primes retains all the high-order and slow-binary conclusions at every sufficiently large width, with a common side satisfying $`L^d\gg_\alpha p/m^4`$ and at least a $`1-O_\alpha(m^{-3})`$ fraction of all $`d`$-sets injective. The dimension here is fixed after the proposed binary rate is specified. The resulting ordinary binary rate still requires a uniform positive lower bound.

A smaller box works simultaneously for every set avoiding the finite list of triples. Translate the least exponent to zero, leaving at most $`m^{d-1}`$ distinct patterns to protect. With $`L'=\lfloor(X/(A' m^d))^{1/d}/2\rfloor`$ the union of their bad ideals costs $`O_\alpha(X/(A'm))`$. Taking $`A'`$ large preserves a positive proportion even after all the preceding restrictions. At each remaining prime every pattern-avoiding set thus has a box of volume at least $`b_\alpha p/m^d`$ for some $`b_\alpha>0`$. For example, let $`C_\alpha`$ bound the diameters of the finitely many triples, taking zero for an empty list. Every $`d`$-set with at most two positions in any interval of diameter $`C_\alpha`$ qualifies. In particular every $`d`$-set in a single residue class modulo $`C_\alpha+1`$ qualifies.

## A sufficient estimate stated entirely in the prime cycle

Let $`m=2^j`$, $`X=2^{m-1}`$, and test the primes $`X<p\le2X`$. It suffices to find a constant $`c>0`$ such that only $`o(X/\ln X)`$ of these primes admit a multiplier $`x`$ satisfying all of the following as $`j\to\infty`$.

* Its order exceeds $`p^{1/2+1/\ln m}`$, and its ordinary binary support has $`Y_m(x)<e^{cm}`$.
* For some integers $`4\le d\le\ln\ln m`$ and $`L\ge2`$ with $`L^d\ge p/m^5`$, all $`d`$-site arithmetic progressions and at least a fraction $`1-m^{-2}`$ of all $`d`$-site sets give distinct sums for the digits $`0,\ldots,L-1`$.

Indeed, if the gap vanished, fix a source for this $`c`$ first. Its dimension then falls in the indicated range for all sufficiently large $`m`$. The constants in $`L^d\gg_\alpha p/m^4`$ and in the exceptional fraction $`O_\alpha(m^{-3})`$ are absorbed by the extra powers of $`m`$. The counterexamples would occupy a positive proportion in every sufficiently large tested dyad. Proving the stated exceptional-prime estimate remains open.
