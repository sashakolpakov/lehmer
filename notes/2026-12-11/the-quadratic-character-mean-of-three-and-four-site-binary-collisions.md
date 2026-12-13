# The quadratic character mean of three- and four-site binary collisions

At fixed width $`m`$, keep the order test $`\mathrm{ord}_p(x^2)>p^{1/3}`$ from the [quadratic residue count](quadratic-residues-among-slow-binary-multipliers.md). Let $`B_{m,s}`$ be the dyadic prime mean of the sum of $`\chi_p(x)`$ over multipliers admitting a collision between distinct binary words that differ on at most $`s`$ sites. Each multiplier is counted once. Then

```math
       B_{m,3}=0,\qquad
       B_{m,4}=2\,\#\{t\ge1:t\text{ odd},\ 4t\le m-1\}
                         =m/4+O(1).                                     \tag{1}
```

Let $`\theta>1`$ be the real root of $`X^3-X-1`$. If the count for $`B_{m,4}`$ also requires the binary support to satisfy $`K_m(x)\lt e^{um}`$, its signed prime mean is exactly zero for every $`m`$ and every $`u\le2\ln\theta`$. This includes $`u=(\ln 2)/4`$. Thus the positive bias in (1) is entirely due to bases outside the slow-support condition at that rate. The full slow-support mean $`D_m(u)`$ still includes bases whose shortest collision uses five or more sites.

## What a square in its own field requires modulo four

For monic $`A(X)`$ of degree $`d`$ define its Graeffe transform $`G(A)`$ to be the monic polynomial on the squares of its roots, with multiplicity. It satisfies

```math
                  G(A)(X^2)=(-1)^d A(X)A(-X).                          \tag{2}
```

If $`\beta=b^2`$ with $`b\in\mathbb Q(\beta)`$ and $`\beta`$ is an algebraic unit, the two elements generate the same number field. Their monic minimal polynomials $`P,A`$ have the same degree, and $`P=G(A)`$. In particular $`A\equiv P\pmod2`$ by (2). If $`A'=A+2R`$ at the same degree, the cross term in $`A'(X)A'(-X)-A(X)A(-X)`$ is $`2(R(X)A(-X)+A(X)R(-X))`$, divisible by four because negation fixes $`X`$ in characteristic two. The necessary test for a contribution to $`D_m(u)`$ is consequently

```math
                P(X^2)\equiv(-1)^d P(X)P(-X)\pmod4.                    \tag{3}
```

For each monic parity pattern there is exactly one coefficientwise lift modulo four satisfying (3). It is $`G(A)\bmod4`$ for any representative $`A`$ of the parity pattern. The condition alone does not certify a square. For example $`P=X^2-15X+1`$ passes, but if a root were $`b^2`$ in its real quadratic field, then $`15=\mathrm{Tr}(b)^2-2\mathrm N(b)`$ with $`\mathrm N(b)=\pm1`$. Neither 13 nor 17 is a square.

For a prime $`\ell`$, the transform $`G_\ell`$ on $`\ell`$th powers of roots has integral polynomial coordinates in the coefficients of a monic input. This follows from the fundamental theorem on symmetric polynomials. Modulo $`\ell`$ each output coordinate is the $`\ell`$th power of the corresponding input coordinate as a polynomial in the coefficients, by Frobenius. Its partial derivatives therefore vanish modulo $`\ell`$. For $`k\ge1`$, congruence of the inputs modulo $`\ell^k`$ implies congruence of the outputs modulo $`\ell^{k+1}`$ by polynomial expansion. If $`\beta`$ is an $`\ell^j`$th power in its own field, its minimal polynomial is accordingly fixed by $`G_\ell`$ modulo $`\ell^{j+1}`$. Indeed $`P=G_\ell^j(A)`$ for its radical's minimal polynomial, and $`G_\ell(A)\equiv A\pmod\ell`$. This supplies integral tests at every fixed radical depth.

## Cancellation for three occupied sites

At fixed $`m`$, remove the common initial monomial from a signed binary difference and normalize its leading coefficient to one. Binomials have only torsion roots. A trinomial becomes $`X^n\pm X^j\pm1`$ with $`0\lt j\lt n`$. Ljunggren's trinomial theorem says that its noncyclotomic part is one or irreducible. This includes arbitrary common divisors of the exponents. [Ljunggren's theorem, Lemma 4.1 and its remark](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/0C82118581459F6857846D6BA21018C1/S1461157014000436a.pdf#page=10) · [Tverberg's proof](https://doi.org/10.7146/math.scand.a-10599)

At each fixed width, the order test removes the cyclotomic roots. For a finite collection of word-difference factors and any restriction on their binary word partitions, the prime-mean argument counts one for each selected irreducible nontorsion factor $`P`$ whose root is a square in its own field. Indeed the signed mean contributed by $`P`$ is the number of irreducible factors of $`P(X^2)`$ minus one. Nonzero fixed resultants ensure that the partitions and the disjointness of root sets are preserved outside finitely many primes. The norm test for small order has zero prime density. [Prime averaging proof](quadratic-residues-among-slow-binary-multipliers.md#what-the-prime-average-counts)

If $`P`$ divides a signed trinomial $`F`$, then $`P(X^2)`$ divides the signed trinomial $`F(X^2)`$. The latter has at most one noncyclotomic factor and all roots of $`P(X^2)`$ are nontorsion. The signed mean is therefore zero. This proves the first part of (1), even with any further restriction depending on the binary word partition. The argument applies to $`X^\ell`$ and the weight $`\#\{y:y^\ell=x\}-1`$ for every prime $`\ell`$.

## All square factors of signed quadrinomials

Suppose $`P`$ is a contributing factor of a normalized four-term $`F`$. Then $`P(X^2)`$ has two distinct noncyclotomic irreducible factors. Mills's corrected quadrinomial theorem implies that $`F(X^2)`$ has one of the following forms with $`z=X^t`$:

```math
 z^8+z^7+z-1,\qquad z^8-z^7-z-1,\qquad
 z^8+z^4+z^2-1,\qquad z^8-z^6-z^4-1.                                  \tag{4}
```

Each has precisely two noncyclotomic factors. Its explicit factorization comprises $`z^2+1`$ and two cubics chosen from $`z^3-z\pm1`$ and $`z^3\pm z^2\mp1`$ up to the signs in Mills's table. Each cubic has no torsion root because it is a sign change or reciprocal of $`z^3-z-1`$. Its substitution $`z=X^t`$ is therefore irreducible by the trinomial theorem. [Mills, Theorem 2](https://journals.msp.org/mscand/article/download/1562/1561/1593#page=7) · [Explicit factorizations](counting-primitive-returns-at-all-roots-of-signed-trinomials-and-quadrinomials.md#factorization-and-the-four-exceptional-families)

If $`t`$ is even, $`F`$ itself is a member of (4) with exponent $`t/2`$. Its two distinct noncyclotomic factors each supply at least one factor after squaring the variable, leaving no room for either to split. Thus $`t`$ is odd. Only the last two forms in (4) then have all exponents even. Taking the square root of the variable gives either

```math
               F_+(X)=X^{4t}-X^{3t}-X^{2t}-1
```

or its monic reciprocal $`-X^{4t}F_+(1/X)`$. This argument also resolves the sparse weight for odd prime exponents. If $`F(X^\ell)`$ is in (4) with $`\ell`$ odd, divisibility of every exponent by $`\ell`$ forces $`\ell\mid t`$ in all four forms. Once again $`F`$ already has two distinct factors and neither can split. The signed mean for at most four occupied sites with the $`\ell`$th-preimage weight is therefore zero for every odd prime $`\ell`$.

Put $`\beta=\theta^2`$ and $`c=\theta^{1/t}>0`$, with $`t`$ odd. Then $`\theta=1/(\beta-1)`$ and $`c^t=\theta`$. The polynomial $`X^{3t}-X^t-1`$ of $`c`$ is irreducible as above. Writing $`\gamma_t=c^2`$ gives

```math
            \gamma_t^t=\beta,\qquad
            c=\frac{\gamma_t^{(1-t)/2}}{\gamma_t^t-1}
                \ \in\mathbb Q(\gamma_t).
```

Thus $`\gamma_t`$ is a square in its field, of degree $`3t`$. Its polynomial is $`G(X^t)`$, where $`G(Z)=Z^3-2Z^2+Z-1`$ is the polynomial of $`\beta`$. This follows from its degree and the identity $`\beta(\beta-1)^2=1`$. Now $`F_+(X)=(X^t+1)G(X^t)`$. The other possibility in (4) yields the reciprocal polynomial of $`\gamma_t`$. The two are distinct since $`G`$ is nonreciprocal. Degrees distinguish distinct $`t`$; in particular the shortest possible four-term span for either polynomial is $`4t`$. Each odd $`t`$ with $`4t\le m-1`$ therefore supplies exactly two polynomials to (1), proving the formula.

## A linear number of disjoint collisions still allows a large support

The real number $`\beta`$ lies strictly between $`2^{1/4}`$ and $`2`$ by $`5/4\lt\theta\lt\sqrt2`$, using its cubic. For any $`1\lt b\le2`$, the interval $`I=[0,1/(b-1)]`$ satisfies $`bI=I\cup(1+I)`$. Iterating gives $`b^jI=S_j(b)+I`$, where $`S_j(b)`$ is the binary sum set. Taking lengths proves $`K_j(b)\ge b^j`$.

The extension $`\mathbb Q(\gamma_t)/\mathbb Q(\beta)`$ has degree $`t`$. The residue classes of the $`m`$ exponents modulo $`t`$ contribute independent power-basis coordinates. Writing $`j_i`$ for their lengths gives

```math
           K_m(\gamma_t)=\prod_{i=0}^{t-1} K_{j_i}(\beta)\ge \beta^m.    \tag{5}
```

Reversing all exponents gives the same support cardinality at $`\gamma_t^{-1}`$. Equation (5) proves that the sparse subcount of $`D_m(u)`$ vanishes for $`u\le\ln\beta`$. For comparison, $`\beta`$ has two conjugates of modulus less than one, so it has Mahler measure $`\beta`$. The ordinary conjugate-box bound gives $`\lim_j j^{-1}\ln K_j(\beta)\le\ln\beta`$. Together with (5) this is equality. For $`\ln\beta\lt u\lt\ln2`$, take a fixed integer $`L\ge5`$ so large that $`K_j(\beta)\lt e^{uj}`$ for every $`j\ge L`$. All odd $`t\le m/L`$ then give a four-site collision and satisfy the deficit by the product formula. Thus $`\ln\beta`$ is also the exact onset of linear bias in this restricted count.

Even a requirement of many disjoint four-site collisions has a linear signed bias of false positives at $`u=(\ln2)/4`$. Within each residue class modulo $`t`$ use disjoint blocks of five consecutive entries. The relation $`\beta^4=\beta^3+\beta^2+1`$ gives two distinct words with the same sum in each block. The total number of disjoint supports is at least $`\sum_i\lfloor j_i/5\rfloor\ge m/5-t`$. All choices of one word or the other independently yield the same sum, producing a single fiber with at least $`2^{m/5-t}`$ words. For any fixed $`0\lt\eta\lt1/5`$, the odd $`t\le\eta m`$ supply linearly many distinct square polynomials with at least $`(1/5-\eta)m`$ disjoint collisions, while (5) excludes every one from the required slow-support event. The remaining quadratic bias at the fixed rate depends on collisions with at least five occupied sites.
