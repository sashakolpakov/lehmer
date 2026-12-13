# Testing a fixed binary rate with one quadratic character

Fix any numerical rate $`0<u<\ln2`$ and weight $`0<w<e^{-u}`$. For a nonzero field element $`x`$, write $`K_m(x)`$ for the number of binary sums of $`1,x,\ldots,x^{m-1}`$. Let $`T(x)`$ be the first positive width with $`K_m(x)<e^{um}`$, taking $`T(x)=\infty`$ and $`w^\infty=0`$ when no width qualifies. For an odd prime $`p`$, let $`\chi_p`$ be the ordinary quadratic character. At every fixed integer depth $`r\ge0`$, the dyadic prime mean

```math
 D_r=\lim_{X\to\infty}\frac{1}{\pi(2X)-\pi(X)}
       \sum_{X\lt p\le2X}
       \sum_{\substack{y\in\mathbb F_p^\times
\\ \mathrm{ord}_p(y^{2^{r+1}})>p^{1/3}}}
                  w^{T(y^{2^r})}\chi_p(y)                               \tag{1}
```

exists and is nonnegative. Its positive depths form an initial segment of the nonnegative integers, possibly empty or infinite. **Lehmer's conjecture holds if and only if one depth has zero mean.** Under failure every depth has strictly positive mean at every fixed $`u,w`$ in the indicated ranges. On each individual prime the inner sum vanishes unless $`p\equiv1\pmod{2^{r+2}}`$.

Write $`H_*=\inf_\alpha \ln M(\alpha)`$ over nontorsion algebraic units. Numbers with leading or constant coefficient of absolute value greater than one already have measure at least two, so $`H_*>0`$ is the usual conjecture. With

```math
 C(u)=\tfrac12\ln\!\left(\log_2\!\left(1+\frac{2}{2e^{-u}-1}\right)\right),
```

the quantitative implications are

```math
       D_r=0\ \Longrightarrow\ H_*\ge u/2^{r+1},\qquad
       D_r>0\ \Longrightarrow\ H_*< C(u)/2^r.                         \tag{2}
```

Thus the rate can be fixed, for example at $`u=(\ln2)/4`$. The depth varies and the same character is used at every depth.

## The prime mean counts splitting in quadratic towers

Let $`f_{p,k}(x)`$ count solutions of $`z^k=x`$ in $`\mathbb F_p^\times`$. Since $`1+\chi_p(y)`$ is the number of square roots of $`y`$, grouping (1) by $`x=y^{2^r}`$ gives the signed factor
$`f_{p,2^{r+1}}(x)-f_{p,2^r}(x)`$, with the common filter $`\mathrm{ord}_p(x^2)>p^{1/3}`$. For the sharper congruence assertion, let $`v=v_2(p-1)\le r+1`$ and take $`\zeta\in\mathbb F_p^\times`$ of exact order $`2^v`$. It is a quadratic nonresidue. The substitution $`y\mapsto\zeta y`$ multiplies the base $`y^{2^r}`$ by $`1`$ or $`-1`$. Changing the sign of a base translates its whole binary support: replace each odd-position digit $`b`$ by $`1-b`$. Thus both $`T`$ and the squared-order filter stay fixed while the character changes sign. The conditional dyadic mean at primes $`p\equiv1\pmod{2^{r+2}}`$ consequently equals $`2^{r+1}D_r`$, by the prime number theorem in that fixed progression.

At any fixed width $`m`$, a strict deficit forces a nonzero signed difference of two binary words to vanish. There are finitely many differences up to this width. After removing monomials their endpoints have coefficients $`\pm1`$, hence every remaining irreducible factor defines an algebraic unit. Outside finitely many primes, the distinct factors reduce with disjoint simple root sets and preserve every word equality through width $`m`$, by their discriminants and nonzero resultants. Thus first widths agree at the reduced roots. Cyclotomic roots have bounded order at these primes. For a fixed nontorsion algebraic root $`\alpha`$, any scalar reduction with $`\mathrm{ord}_p(x^2)\le p^{1/3}`$ has $`\mathrm{ord}_p(x)\le2p^{1/3}`$. On a dyad all such primes divide the product of the nonzero norms of $`\alpha^j-1`$ for $`1\le j\le2(2X)^{1/3}`$. The logarithm of each absolute norm is $`O_\alpha(j+1)`$, excluding $`O_\alpha(X^{2/3}/\ln X)`$ dyadic primes.

For a nontorsion monic irreducible unit polynomial $`P`$ with root $`\alpha`$, put $`K=\mathbb Q(\alpha)`$. Let $`a_j(P)`$ be the number of irreducible factors of $`Z^{2^j}-\alpha`$ over $`K`$, with $`a_0(P)=1`$. At fixed $`m,r`$, Chebotarev and Burnside identify the contribution of $`P`$ of first width $`m`$ to the dyadic mean with $`w^m(a_{r+1}(P)-a_r(P))`$. Indeed the absolute Galois group of $`\mathbb Q`$ acts transitively on the conjugate bases. The total number of orbits on the roots above all those bases equals the orbit count under the stabilizer of one base. At unramified primes avoiding the fixed discriminants these finite Galois sets count exactly the indicated scalar roots. Each irreducible factor at level $`j`$ corresponds to a root $`x`$ up to conjugacy over $`K`$. Its children correspond to the factors of $`Z^2-x`$ over $`K(x)=\mathbb Q(x)`$, since $`\alpha=x^{2^j}`$. It therefore has two children precisely when $`x`$ is a square in its own field, and one otherwise.

For the uniform width tail, draw two fair binary words. A deficient base at width $`m`$ contributes at least $`e^{-um}-2^{-m}\ge(1-e^u/2)e^{-um}`$ to the probability of equal values from distinct words. A nonzero signed difference has at most $`m-1`$ roots in the field. Summing gives at most $`O_u(m e^{um})`$ deficient bases pointwise, both over prime fields and in characteristic zero. The contribution of each base in absolute value before weighting is at most $`2^r`$ by the sum over its $`2^r`$th roots. Since $`we^u<1`$, the tail is summable for each fixed depth, uniformly in the prime. Consequently

```math
       D_r=\sum_{P:\,T(\alpha)<\infty}
               w^{T(\alpha)}(a_{r+1}(P)-a_r(P))                         \tag{3}
```

over nontorsion irreducible unit polynomials. All summands are nonnegative. In particular $`D_0`$ is the sum of the weights of sources which are squares in their own fields. The interchange in (3) holds with $`r`$ fixed while the dyad grows. [Finite-width sources and the full-width tail](an-abel-series-for-pairs-of-power-preimages-of-slow-binary-multipliers.md#the-full-width-finite-field-statistic-has-a-sharp-cutoff)

## A path ending in a split

Write $`x_0=\alpha`$, $`x_{j+1}^2=x_j`$ and $`K_j=\mathbb Q(x_j)`$. These fields are nested. Call an edge split when $`K_{j+1}=K_j`$; otherwise it is a quadratic extension. Any path whose final edge splits contains **at most one** quadratic extension.

To prove this, suppose an extension immediately precedes a split, so $`v^2=x\in F`$ is nonsquare in $`F`$ and $`v=(A+Bv)^2`$ in $`F(v)`$. Comparing the coefficients of $`1,v`$ gives $`2AB=1`$ and $`x=-4A^4`$. Therefore $`i\notin F`$, since otherwise $`x=(2iA^2)^2`$. Yet $`F(v)=F(i)`$. As the fields are nested, there can be at most one transition from a quadratic extension to a split along the path.

Two consecutive extensions immediately before a split are impossible as well. In this case the field $`F`$ just used is a quadratic extension of the preceding field, generated by $`x`$ with $`x^2`$ in that preceding field. Its nontrivial automorphism $`\sigma`$ sends $`x`$ to $`-x`$. Applying it to $`x=-4A^4`$ yields $`(\sigma A/A)^4=-1`$, which would put $`i`$ in $`F`$. A path ending in a split must transition from each block of extensions to a split. Thus there is at most one block and it has length at most one, as claimed.

Suppose $`D_r>0`$. By (3) some contributing base has a path splitting at its last edge. Every earlier split along the same path witnesses positivity at its own depth. If there is an extension, the pre-extension value $`x=-4A^4`$ has the sibling $`-x=(2A^2)^2`$, a square in the same field. If this node has positive depth, choosing the sibling keeps its square and all preceding nodes unchanged, and gives a split at the missing depth. If this is the initial node, changing the base from $`\alpha`$ to $`-\alpha`$ preserves its first width. This proves the initial-segment assertion.

## Quantitative bounds and the missing vanishing estimate

Put $`H(z)=\ln M(z)=[\mathbb Q(z):\mathbb Q]h(z)`$, with $`h`$ the absolute logarithmic Weil height. On descent along a radical edge the height $`h`$ halves. Thus $`H`$ halves at each split and stays constant at each quadratic extension. A contributing path at depth $`r`$ has at least $`r`$ splits among its $`r+1`$ edges, ending in a nontorsion unit $`\gamma`$ with $`H(\gamma)\le2^{-r}H(\alpha)`$ and $`\deg\gamma\le2\deg\alpha`$. At $`r=0`$ it has one split and the factor is $`1/2`$.

For a native base with $`T(\alpha)<\infty`$, the signed-word bound at that width gives $`\vartheta(M(\alpha)^2\ln2)>2e^{-u}`$, where $`\vartheta(t)=\sum_{a\in\mathbb Z}e^{-ta^2}`$. Using $`\vartheta(t)\le1+2/(e^t-1)`$ gives the strict cap $`H(\alpha)<C(u)`$ and the second implication in (2). [Signed-word bound (1)](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

For the other direction start from any nontorsion unit $`z`$. Keep squaring while the field degree drops. Each such drop is quadratic, leaves $`H`$ unchanged and reduces a positive integer degree. Eventually one therefore reaches $`x`$ with $`H(x)=H(z)`$ and $`\mathbb Q(x^2)=\mathbb Q(x)`$. Use the base $`\alpha=x^{2^{r+1}}`$. Its path back through the successive squares of $`x`$ has a split at the final edge. Also $`H(\alpha)\le2^{r+1} H(z)`$. If $`H(z)<u/2^{r+1}`$, the native binary support rate at $`\alpha`$ is at most $`H(\alpha)<u`$, by the usual fixed-field embedding bound. Hence $`T(\alpha)<\infty`$ and (3) gives $`D_r>0`$. This proves the first implication in (2) and the stated equivalence. [Fixed-field binary support bound](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md)

There is a quantitative decay estimate even without the conjecture. For fixed $`u,w`$ as above and all large $`r`$,

```math
             0\le D_r\ll_{u,w}
              \exp\!\left[-c_{u,w}\exp\!\left(c_u r\,2^{r/3}\right)\right]
                                                                         \tag{4}
```

with positive constants. In fact a contribution yields the unit $`\gamma`$ above with $`H(\gamma)<2^{-r}C(u)`$. Northcott and Kronecker exclude bounded degrees for such positive measures as $`r\to\infty`$. With $`D=\deg\gamma`$, Dobrowolski gives $`\ln D/\ln\ln D\gg_u2^{r/3}`$, hence $`\ln D\gg_u r\,2^{r/3}`$. The original base has degree at least $`D/2`$, and its first qualifying width exceeds its degree since its first degree-many powers are independent. At width $`m`$, (3)'s total contribution is at most $`O_u(2^r m (we^u)^m)`$ by the characteristic-zero root count above. Summing from the forced degree bound proves (4). The missing step for Lehmer is exact vanishing at one finite depth. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)
