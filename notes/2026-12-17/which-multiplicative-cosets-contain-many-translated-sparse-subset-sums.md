# Which multiplicative cosets contain many translated sparse subset sums?

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`S_n(x)`$ for the set of binary subset sums of $`1,x,\ldots,x^{n-1}`$ and $`Y=|S_n(x)|`$. Let $`\Sigma_k(x)`$ consist of sums of at most $`k`$ signed terms from the same power list, allowing repetitions and the empty sum. Put $`I_x=\{1,x,\ldots,x^{n-1}\}`$. We count distinct residues.

Fix integers $`k\ge1`$, $`\ell\ge2`$ and constants $`0<\delta<1/2`$, $`0<\epsilon<1`$. On a set of primes of relative natural density one, the following hold simultaneously for all eligible $`x`$ with $`Y\le p^{1/2-\delta}`$, all multiplicative subgroups $`H\le\mathbb F_p^\times`$, and all $`t\in\mathbb F_p^\times`$.

1. For any $`a\in S_n(x)`$, if $`|H|\le p^{1-\epsilon}/Y`$, the set $`(a+\Sigma_k(x))\cap tH`$ is contained in the union of at most $`J_{k,\epsilon}`$ dilates $`b_i I_x`$ with $`b_i\ne0`$. The center may be zero and all the sparse changes may overlap.
2. Allow an arbitrary $`c\in\mathbb F_p`$, put $`B=\Sigma_k(x)\cap(c+tH)`$, and suppose $`|H|\le p^{1-\epsilon}`$. If two distinct unordered multisets of $`\ell`$ members of $`B-c`$ have equal product, then $`B-c`$ is contained in a union of at most $`J_{k,\epsilon}`$ such dilates. In particular one repeated pair product suffices. This alternative imposes no lower bound on $`|B|/|H|`$.

Write $`o_H(x)`$ for the order of the coset $`xH`$ in $`\mathbb F_p^\times/H`$. Each of these intersections has size at most

~~~math
                    J_{k,\epsilon}\left(1+\left\lfloor
                              \frac{n-1}{o_H(x)}\right\rfloor\right).       \tag{1}
~~~

**Positive growth.** Fix $`0\le\theta<1/2`$, as well as $`k,\ell,\delta`$ above. On a relative density-one set of primes there is a constant $`J=J_{k,\theta}`$ such that either of the following observations with $`|H|\le p^\theta`$ implies $`Y>p^{1/2-\delta}`$.

* Some $`a\in S_n(x)`$ gives more than $`J`$ distinct points in $`(a+\Sigma_k(x))\cap tH`$.
* Some $`c\in\mathbb F_p`$ gives more than $`J`$ distinct points in $`B`$, and two distinct unordered $`\ell`$-products in $`B-c`$ coincide.

The second test applies to a translate of the sparse input set as well, by subtracting its translate from $`c`$. For $`\ell=2`$ it says that if the number of points exceeds $`J`$ at a slow multiplier, their centered values are multiplicatively Sidon. The earlier all-prime result recovered the center from a pair-product collision and controlled subgroup concentration under a density hypothesis. The earlier one-bit estimate bounded the number of one-bit neighbors of a nonzero center in a small coset. Here a nonzero center, disjoint sites, and a positive subgroup density are unnecessary. [Earlier affine-subgroup theorem](../2026-12-09/how-many-sparse-binary-endpoints-can-lie-in-one-affine-multiplicative-subgroup.md) · [One-bit coset estimate](multiplicative-orders-on-every-hamming-sphere-of-the-original-binary-word.md)

## The algebraic sources and their possible centers

On a dyad $`D=2^{n-1}<p<2D`$, outside $`o(D/\ln D)`$ primes, every eligible mark below the size threshold has a source on a common list of $`D^{o(1)}`$ minimal polynomials of nontorsion algebraic units. Each chosen root $`\alpha`$ has degree $`d\le n`$ and $`d h(\alpha)=O(1)`$ for the absolute logarithmic Weil height $`h`$. For the mark in question there is a prime place at which $`\alpha`$ reduces to $`x`$, and reduction maps $`S_n(\alpha)`$ bijectively onto $`S_n(x)`$. These are the catalogue and stopped-set bounds. Here $`S_n(\alpha)`$ denotes the binary sums in characteristic zero. The chosen residue field may be an extension of $`\mathbb F_p`$; the specified coordinates themselves reduce to the displayed elements of $`\mathbb F_p`$. Only ordinary sums are asserted to lift bijectively. Equalities of the additional tests will be handled separately. [Catalogue and stopped-set proof](multiplicative-orders-on-every-hamming-sphere-of-the-original-binary-word.md#the-list-of-centers-at-one-prime-width)

For the first case, partition sources by the dyadic bands $`U\le |S_n(\alpha)|<2U`$. For a source in that band enumerate fewer than $`2U`$ possible centers $`w\in S_n(\alpha)`$. Its reduction is the additive term $`a`$. Each $`w`$ satisfies $`h(w)\le(n-1)h(\alpha)+\ln(n+1)`$. For either case, let $`s`$ run through the evaluations at $`\alpha`$ of the signed words of weight at most $`k`$. There are $`O_k(n^k)`$ tapes, and $`h(s)\le(n-1)h(\alpha)+\ln(k+1)`$ by the placewise triangle inequalities.

For the second case choose tapes lifting the $`2\ell`$ entries in a product collision. Denote their native values by $`s_i,s_i'`$ and form

~~~math
          f(Z)=\prod_{i=1}^{\ell}(Z-s_i)-\prod_{i=1}^{\ell}(Z-s_i').       \tag{2}
~~~

Its reduction is a nonzero polynomial of degree at most $`\ell-1`$, since the two multisets of residues are distinct. It vanishes at $`c`$. One root $`\beta`$ in characteristic zero reduces to $`c`$ after extending the chosen place. Indeed the integral polynomial (2) has a unit coefficient at this place. On factoring it over the local algebraic closure, normalize each factor at a root $`\xi`$ with $`|\xi|>1`$ to $`1-Z/\xi`$, and each other factor to $`Z-\xi`$. Multiplicativity of the polynomial Gauss norm makes the residual scalar a unit. Reduction now supplies a root with residue $`c`$ among the integral roots. At $`\ell=2`$ the root is simply $`(s_1s_2-s'_1s'_2)/(s_1+s_2-s'_1-s'_2)`$, with denominator nonzero on reduction.

Enumerate all roots of all nonzero nonconstant polynomials (2), taking $`w=-\beta`$. This costs only $`O_{k,\ell}(n^{2k\ell})`$ choices per source, independently of $`c,p`$. Each field $`L=\mathbb Q(\alpha,\beta)`$ has degree at most $`(\ell-1)d`$, and

~~~math
                 h(\beta)\ll_{k,\ell}1+n h(\alpha).
~~~

Indeed the projective coefficient height of (2) has this bound by expanding the two products at all places. The sum of the heights of the roots is at most this coefficient height plus $`\ln(\ell+1)`$, by the Gauss norm at finite places, the coefficient one-norm bound for Mahler measure at archimedean places, and the product formula for the leading coefficient. The centers in the first case use $`L=\mathbb Q(\alpha)`$. In both cases write $`z=w+s`$ for each candidate centered endpoint. Uniformly $`[L:\mathbb Q]h(z)\ll_{k,\ell} n\ln(2n)`$.

## Bounding the rank of the ratios on reduction

Fix $`r`$ with $`(1-\epsilon)(1+1/r)<1`$. For each observed nonempty intersection choose a native representative for each distinct target in $`tH`$, using one fixed source, center and extended place as above. The representatives $`z`$ are nonzero units at that place. Choose one anchor $`z_*`$ among them. Outside a further $`o(D/\ln D)`$ primes, the multiplicative group generated by all ratios $`z/z_*`$ has rank less than $`r`$ in characteristic zero. This statement is uniform over the choices of representatives.

For the proof set $`R=(2D)^{1-\epsilon}/U`$ in a band of the first case, and $`R=(2D)^{1-\epsilon}`$ in the second case. Ignore $`R<1`$. If $`r`$ independent ratios $`y_i=z_i/z_*`$ existed among the chosen ratios, their reductions would lie in the group $`H`$ of size at most $`R`$. Products with exponents between $`0`$ and $`T=\lfloor R^{1/r}\rfloor`$ would give $`(T+1)^r>R`$ tuples. On reduction some nonzero exponent vector $`v`$ with $`\max_i|v_i|\le T`$ would therefore have $`\prod_i y_i^{v_i}=1`$. In characteristic zero the difference $`\gamma=\prod_i y_i^{v_i}-1`$ is nonzero, and $`[L:\mathbb Q]h(\gamma)\ll_{k,\ell,r} (1+T)n\ln(2n)`$. The sum of $`\ln p`$ over rational primes where a nonzero algebraic number reduces to zero at some place is at most its field degree times its height, by the positive-valuation terms in the product formula. This bound allows centers with denominators.

For each source and center there are $`O_{k,r}(n^{k(r+1)})`$ choices of the anchor and selected tapes, and $`O_r(R)`$ integer vectors $`v`$. Count only the nonzero differences. Including the source list, the prime log weight in a band of the first case is at most $`D^{o(1)} U R^{1+1/r}`$, which is at most $`D^{(1-\epsilon)(1+1/r)+o(1)}`$ since $`U\ge1`$. There are $`O(\ln D)`$ bands. In the second case the polynomial number of candidate centers is absorbed by $`D^{o(1)}`$ and the same last exponent holds. Consequently all deletions cost $`o(D)`$ in log weight per dyad. This proves the uniform rank bound. It does not assert that the chosen representatives belong to any finite subgroup in characteristic zero.

## The summand containing the target

Let $`G`$ be generated by the native ratio group, $`z_*,\alpha,-1`$, and $`w`$ if nonzero. Its rank is at most $`r+2`$. To treat a target $`z`$ write $`z=w+\sum_{i=1}^j \epsilon_i\alpha^{e_i}`$ with $`j\le k`$, $`0\le e_i<n`$. Omit $`w`$ if zero. Among the vanishing subsums of the list of terms including $`-z`$, select an inclusion-minimal one containing that term. It has no nonempty proper vanishing subsum, since even a vanishing subsum not containing $`-z`$ could be removed. All terms are nonzero. Dividing by $`z`$ gives a solution to an equation

~~~math
                   u_1+\cdots+u_b=1,\qquad 1\le b\le k+1,
                   \qquad (u_1,\ldots,u_b)\in G^b .
~~~

For each $`b`$ the unit equation theorem bounds the number of ordered nondegenerate solutions in this group by a constant depending only on $`b,r`$, since its rank is at most $`b(r+2)`$. This includes the one-term equation. Fix an ordering with the center term first when it occurs. If the selected subsum contains $`w`$, its first coordinate fixes $`w/z`$, so this type gives only boundedly many values $`z`$. Otherwise one coordinate gives $`\pm\alpha^{e_i}/z`$, so this type gives only boundedly many possible multipliers $`b_0`$ in $`z=b_0\alpha^{e_i}`$. Singleton values from the first case are covered by allowing exponent zero. Each multiplier used has nonzero reduction because $`z`$ and $`\alpha`$ are units at the chosen place. Reducing these finitely many lists gives the asserted cover by dilates of $`I_x`$. This argument permits cancellations inside a sparse word and makes no assumption on its support relative to those of the other words. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

A progression $`bI_x`$ meets $`tH`$ only at exponents in one residue class modulo $`o_H(x)`$, proving (1). For the positive growth statement fix $`\nu=(1/2-\theta)/2`$ and take $`\epsilon=\nu`$. Delete primes where a catalogue source satisfies $`\alpha^j\equiv1`$ at some prime above $`p`$ for $`1\le j\le(2D)^{1/2-\nu}`$. Each nonzero difference has log norm at most $`d\ln2+j d h(\alpha)`$. The log weight of these primes is $`D^{1-2\nu+o(1)}+D^{1/2-\nu+o(1)}=o(D)`$. Every surviving eligible mark of size $`Y\le p^{1/2-\delta}`$ has $`\mathop{\rm ord}_p(x)>p^{1/2-\nu}`$. Hence for $`|H|\le p^\theta`$, $`o_H(x)\ge\mathop{\rm ord}_p(x)/|H|>p^\nu>n`$ for large $`p`$. The subgroup size also satisfies both preceding cutoffs. The right side of (1) is then just $`J_{k,\nu}`$. All removed prime sets have size $`o(D/\ln D)`$ per dyad, which gives the stated relative natural density. Whether every slow mark admits a coset witnessing either observation remains open.
