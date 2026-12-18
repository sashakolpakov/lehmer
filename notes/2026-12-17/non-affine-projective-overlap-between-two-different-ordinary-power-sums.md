# Non-affine projective overlap between two different ordinary power sums

At a prime $`p`$, set $`n=\lceil\log_2p\rceil`$. For $`a\in\mathbb F_p^\times`$ of order at least $`n`$ let $`S_a`$ contain all subset sums of $`1,a,\ldots,a^{n-1}`$. Put $`Y_a=|S_a|`$. Take two such multipliers $`x,y`$, and set $`Y=\max(Y_x,Y_y)`$, $`g=\log(Y)/n`$, $`v=\log(1/g)`$. Write $`I_T=|\{z\in S_x:T(z)\in S_y\}|`$, counting each distinct endpoint once.

**Theorem.** Fix $`\epsilon>0`$. Outside $`O_\epsilon(X^\epsilon)`$ primes up to $`X`$, the following estimate holds simultaneously for every pair with $`g`$ sufficiently small in terms of $`\epsilon`$ and every projectivity $`T\in\mathrm{PGL}_2(\mathbb F_p)`$ that moves infinity,

~~~math
 \frac{\log(2+I_T)}{\log Y}\ll\frac{\log v}{v^{1/5}} .
 \tag{1}
~~~

Thus if $`Y_y\le Y_x`$ and one non-affine projectivity matches at least $`Y_x^\eta`$ distinct endpoints, then $`Y_x\ge\exp(c_{\epsilon,\eta}n)`$ at every sufficiently large retained prime. The source and target multipliers, both translations, and the nonzero product in $`(z-a)(w-b)=t`$ may all vary with the prime. The earlier subpower bound uses one multiplier on both sides. For two different multipliers the earlier positive bound requires nearly full normalized overlap. [One-multiplier subpower bound](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md) · [Two-multiplier high-overlap bound](../2026-12-15/overlap-of-ordinary-subset-sums-in-every-non-affine-projective-coordinate.md)

## Lifting a projectivity between the two fields

Write $`X_0=2^{n-1}`$. Given any small $`\rho>0`$, the small-growth inverse theorem provides the two multipliers with source labels from a common list of size at most $`X_0^\rho`$, when $`g`$ is sufficiently small. Each label is a nontorsion unit $`\alpha_i`$ of degree $`d_i\ll ng_i/\log(1/g_i)`$ and log Mahler measure $`H_i\ll g_i`$, where $`g_i=(\log Y_i)/n`$ and $`i=x,y`$. Each native set of distinct binary endpoints has size at most $`X_0^\rho`$. Select one word representing each of its values. [Sources and catalogue](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Source selection and endpoint bounds](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#lifting-all-the-incidence-relations)

Test every pair of source labels and every pair of conjugates, at most $`O(n^2)`$ conjugate choices per label pair. Write $`K_i=\mathbb Q(\alpha_i)`$ inside the resulting common number field $`F=K_xK_y`$. Discard primes dividing nonzero norms of differences within either endpoint set or determinants with four rows $`(1,z,w,zw)`$ where $`z`$ is a native $`x`$-endpoint and $`w`$ a native $`y`$-endpoint. The number of tests is $`X_0^{10\rho+o(1)}`$. Their log absolute norms are polynomial in $`n`$. Indeed $`[F:\mathbb Q]\le d_xd_y=O(n^2)`$ and each conjugate of each endpoint is bounded by $`n\exp(nH_i)`$. Taking $`10\rho<\epsilon`$ with room to spare gives the claimed exceptional-prime bound on summing dyadic intervals.

At a retained prime choose embeddings of both labels into an algebraic closure of the $`p`$-adic field inducing the prescribed reductions. Such embeddings exist by taking a place over each residue homomorphism on $`\mathbb Z[\alpha_i]`$ and embedding the completion. The resulting pair occurs among the tested conjugate pairs up to isomorphism. Reduction is injective on each native endpoint set. If three or more projective matches occur, take three corresponding pairs of distinct native endpoints as anchors. There is a unique native projectivity between the two triples. Its determinant is nonzero at the chosen place in an integral normalization, since the two triples have distinct reductions. The four-row tests imply that every further modular match lies on this same native graph. Indeed those determinants characterize equality of the projective coordinates of the fourth pair relative to the two triples. Reduction carries the native projectivity to $`T`$.

For a triple $`u_1,u_2,u_3`$ in $`K_i`$ define an integral matrix $`M_i`$ with columns $`(u_3-u_2)(u_1,1)^t`$ and $`(u_1-u_3)(u_2,1)^t`$. It maps infinity, zero and one to the specified triple. Its first column, second column and their sum represent the three anchors. Its determinant is a signed product of the three pairwise differences. Every paired point $`(z,w)`$ has a common parameter

~~~math
 [a:b]=M_x^{-1}[z:1]=M_y^{-1}[w:1]\ \in\mathbb P^1(L),
 \qquad L=K_x\cap K_y .
~~~

This follows because an affine parameter lies in each field, and infinity has coordinates in both. Choose any homogeneous representatives $`a,b\in L`$. Denote the bottom-row linear forms of $`M_i`$ by $`B_i`$. Both $`B_i(a,b)`$ are nonzero because both endpoints are finite.

## Counting the rank before forming the compositum

Let $`\Sigma_i`$ consist of the prime ideal divisors of $`\det M_i`$ in $`K_i`$. At a finite place outside $`\Sigma_i`$, the matrix and its inverse are integral. They preserve the minimum of the two homogeneous coordinate valuations. Since the endpoint is integral, the denominator achieves that minimum. Writing $`\mathop{\mathrm{div}}_i`$ for the finite divisor in $`K_i`$, and $`\iota_i`$ for extension of divisors from $`L`$, we get

~~~math
 \mathop{\mathrm{div}}_i B_i(a,b)=\iota_i D+E_i,\qquad
 D=\min(\mathop{\mathrm{div}}_L a,\mathop{\mathrm{div}}_L b),\qquad
 \mathrm{supp}\, E_i\subseteq\Sigma_i .
~~~

Here the minimum is place by place, with a zero coordinate assigned valuation $`+\infty`$. The divisor $`D`$ is the same for the two source fields.

All ratios $`B_y(a,b)/B_x(a,b)`$ lie in a single multiplicative subgroup of $`F^\times`$ of rank at most

~~~math
 r=d_x+d_y+|\Sigma_x|+|\Sigma_y| .
~~~

To see this, let $`m`$ be the exponent of the finite ideal class group of $`L`$ and take $`\gamma\in L^\times`$ with $`\mathop{\mathrm{div}}_L\gamma=mD`$. Then $`B_i(a,b)^m/\gamma`$ belongs to the $`\Sigma_i`$-unit group of $`K_i`$. The $`m`$th power of each ratio lies in the product of these two unit groups inside $`F^\times`$, since the same $`\gamma`$ cancels. The rank bound follows from the unit theorem, and taking $`m`$th roots preserves rational rank. This argument uses no estimate on the class number or unit rank of $`F`$.

The determinant norms have logarithm $`O(d_i\log(2n)+nH_i)`$ by the three-difference formula and the product over embeddings. The small-prime-ideal estimate for each source field then gives $`d_i+|\Sigma_i|\ll d_i+nH_i/\log n`$. In particular $`r+1\ll ng/v`$. [Prime-ideal bound, equations (2) and (3)](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit)

Write $`A_x`$ for the top row of $`M_x`$. There are scalars $`k,l\in F`$ with $`B_y=kA_x+lB_x`$. Since the lower left entry of $`M_yM_x^{-1}`$ is $`k`$, non-affinity after reduction implies $`k\ne0`$. It follows that $`B_y(a,b)/B_x(a,b)=kz+l`$. The matched inputs therefore lie in an affine image of a rank-at-most-$`r`$ group. The quantitative unit-equation bound for binary endpoints yields, for every integer $`t\ge2`$,

~~~math
 \log I_T
 \le\log2+\frac{\lceil\log_2(t+1)\rceil}{t}\log Y_x
       +4t^3(t+tr+1)\log(8t).
~~~

It applies in $`F`$ with no dependence on its degree. The native input set has exactly $`Y_x`$ endpoints by injective reduction. Taking $`t=\lfloor v^{1/5}\rfloor`$ gives (1) for large $`v`$, and up to two matches already satisfy (1) since $`Y\ge n`$. [Additive estimate for a finite-rank group](../2026-12-16/how-many-ordinary-endpoints-can-factor-a-power-after-two-translations.md#an-additive-bound-for-one-coset-of-units) · [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=26)

## What an affine coincidence implies

For affine $`T`$, additionally exclude primes dividing nonzero three-row determinants on $`(1,z,w)`$. This uses only $`X_0^{8\rho+o(1)}`$ tests. The native map then is affine as well, since all native pairs lie on the line fixed by two anchors. Thus $`(z-z_1)/(z_2-z_1)=(w-w_1)/(w_2-w_1)\in L`$. Write $`e=[L:\mathbb Q]`$. For at least two matches,

~~~math
 I_T\ \le\ \min_{i=x,y}\big(1+2n\exp((n-1)H_i/d_i)\big)^e .
~~~

Indeed the matched inputs in $`K_x`$ lie in an affine $`L`$-line of real dimension $`e`$ after tensoring with $`\mathbb R`$. On the Minkowski space of $`K_x`$ use the norm $`\max_\sigma|\sigma z|/\max(1,|\sigma\alpha_x|)^{n-1}`$. Every native endpoint has norm at most $`n`$, and every nonzero integral difference has norm at least $`\exp(-(n-1)H_x/d_x)`$ by taking its field norm. The intersection of the ambient radius-$`n`$ ball with the affine $`L`$-line may have its center off the line. In the line, place disjoint open balls of half the minimum separation around the matched points. Their union has diameter at most $`2n`$ plus the separation in the induced norm. By Brunn–Minkowski applied to the union and its negative, its $`e`$-volume is at most that of an $`e`$-dimensional ball of this diameter. Comparison of volumes gives the bound. The same argument works in $`K_y`$.

In particular, along $`g\to0`$, bounded intersection degree gives $`\log(2+I_T)=o(\log Y)`$ even for affine maps, including the identity. The degrees $`d_i`$ tend to infinity by bounded-degree finiteness and $`H_i\ll g`$. Also $`\log Y\gg n/(\log(3n))^3`$ by the degree-height bound for either source, because $`d_i\le n`$ and $`H_i\ll g`$. Thus both $`e\log(1+2n)`$ and $`enH_i/d_i`$ are $`o(\log Y)`$ when $`e`$ stays bounded.

A second bound controls the *relative* degrees. For either $`i=x,y`$ and every positive integer $`k\le[K_i:L]`$,

~~~math
 I_T^k\ \le\ (2^{k-1}Y_i)^{\log_2(k+1)} . \tag{2}
~~~

Let $`D`$ be the matched native endpoints in $`K_i`$. Their differences lie in $`uL`$ for one $`u\ne0`$. In $`\sum_{j=0}^{k-1}\alpha_i^jD`$ each ordered tuple gives a different sum, by the $`L`$-linear independence of $`1,\alpha_i,\ldots,\alpha_i^{k-1}`$. Every sum has digits between zero and $`k`$ on the first $`n+k-1`$ positions. The binary support on those positions has size at most $`2^{k-1}Y_i`$. The digit-alphabet inequality gives (2). [Sharp digit-alphabet comparison](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md)

Consequently, for fixed $`\eta>0`$, along a slow sequence with $`I_T\ge Y^\eta`$, both $`[K_x:L]`$ and $`[K_y:L]`$ are eventually smaller than any fixed $`k`$ satisfying $`\log_2(k+1)<k\eta`$. In particular, for $`\eta>(\log_2 3)/2`$ the native fields coincide inside the common field carrying the chosen reductions. The choice $`k=2`$ already forces this. When power-sized overlap holds for any projectivity, (1) first forces that map to be affine, and (2) then applies.

## A short power relation in the original prime field

Fix $`\eta>0`$. At the retained primes, every sufficiently slow pair with $`I_T\ge Y^\eta`$ satisfies

~~~math
 x^u=y^w,\qquad 1\le\min(|u|,|w|)\le\max(|u|,|w|)\le C_\eta(\log(2n))^{14}.
 \tag{3}
~~~

Let $`D=[F:\mathbb Q]`$. The bounds on both relative degrees from (2) imply $`D\le d_x[K_y:L]\ll_\eta d_x`$ and $`D\ll_\eta d_y`$. Thus both absolute logarithmic heights are $`O_\eta(g/D)`$. If the two units were multiplicatively independent, the higher-dimensional height bound of Amoroso and David would give $`\max(h(\alpha_x),h(\alpha_y))\gg D^{-3/4}`$ by taking error exponent $`1/4`$ in dimension two. This is incompatible with sufficiently small $`g`$. [Independent-pair height bound, Amoroso, Theorem 1.4](https://www.numdam.org/item/JTNB_2007__19_1_27_0.pdf#page=5)

Modulo its torsion, the group generated by the two nontorsion units is consequently infinite cyclic. Choose a lift $`\gamma`$ of a generator in the same group. Write $`\alpha_x=\xi_x\gamma^a`$ and $`\alpha_y=\xi_y\gamma^b`$, with nonzero integers $`a,b`$ and roots of unity $`\xi_i\in F`$. Write $`q`$ for the order of $`\xi=\alpha_x^b\alpha_y^{-a}`$. The degree of $`\gamma`$ over $`\mathbb Q(\xi)`$ is at most $`D/\varphi(q)`$. The relative Dobrowolski bound over this abelian field gives $`h(\gamma)\gg\varphi(q)/(D(\log(2D))^{13})`$. On the other hand $`\max(|a|,|b|)h(\gamma)\ll_\eta g/D`$. Therefore

~~~math
 \max(|a|,|b|)\,\varphi(q)\ll_\eta g(\log(2D))^{13}.
~~~

Here $`\varphi(q)\le D`$ and $`\varphi(q)\ge\sqrt{q/2}`$ by the prime-power formula. Ordering the distinct prime factors shows that $`q/\varphi(q)\le1+\omega(q)\ll\log(2q)`$, where $`\omega`$ counts distinct prime factors. In particular $`q/\varphi(q)\ll\log(2D)`$. Reducing $`\alpha_x^{bq}=\alpha_y^{aq}`$ proves (3), since $`D\ll_\eta n`$. [Amoroso and Zannier, Theorem 1.1](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=3)

For a fixed $`x`$ there are at most $`O_\eta((\log(2n))^{42})`$ choices of $`y`$ satisfying (3). Each exponent pair accounts for at most $`|w|`$ roots. Thus if more than $`(\log(2n))^{43}`$ eligible multipliers $`y`$ with $`Y_y\le Y_x`$ each have a projective image matching at least $`Y_x^\eta`$ distinct endpoints of $`S_x`$, then $`Y_x\ge\exp(c_{\eta,\epsilon} n)`$ at all sufficiently large retained primes. One such matching multiplier suffices if the short power relation is absent. Establishing that a witness of either kind must exist for every slow candidate remains open.
