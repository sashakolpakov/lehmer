# Transferring rich signed representations of an arbitrary prime-field target

For a nonzero field element $x$, write $R_{t,n}(x,y)$ for the number of ways to represent a specified $y\ne0$ by $t$ signed, distinct sites from $1,x,\ldots,x^{n-1}$, with no nonempty subsum zero. Count a signed choice of sites once, irrespective of the order of addition. Define

```math
 D_{\rm alg}=\sup_{\alpha,n,t,y\ne0}R_{t,n}(\alpha,y)^{1/t}
```

over nontorsion algebraic units $\alpha$. Over primes use $n=\lceil\log_2p\rceil$. Let $D_{\rm prime}$ be the infimum of the $K>0$ such that the primes admitting any $x$ of order at least $n$, any $y\ne0$, and any $t$ with $R_{t,n}(x,y)>K^t$ form a set of relative density zero. Allow infinity in both definitions. Then

```math
                   D_{\rm prime}=D_{\rm alg}>77/10 .
```

Both the target and the multiplier in the finite group can be chosen after the prime is known. The same equality holds at order greater than $\sqrt p/(\ln p)^2$ and throughout the polynomially bounded order cutoffs $f(n)$ with $\liminf\ln f(n)/\ln n\ge1$. If this liminf is less than one, the prime-field constant is infinite already for one-term representations. Indeed, on a positive proportion of primes in the relevant dyads there is an eligible order $q\le n^b$ for a fixed $b<1$. At that order the target $1$ has at least $n/q$ one-term representations. [Order cutoff and shifted-prime estimate](the-order-cutoff-for-full-width-primitive-relation-counts.md).

## Three representations determine a resultant

Fix $K>L>2$ and take $X=2^{n-1}<p<2X$. For marks of order greater than $2n^2$, all but

```math
                O_{K,L}\big(n^{O(1)}(1+2/K)^{3n}\big)               \tag{1}
```

dyadic primes have the following property. Whenever $R_{t,n}(x,y)>K^t$, a single nontorsion algebraic unit $\alpha$, with minimal polynomial vanishing at $x$ modulo $p$, captures more than $L^t$ of those representations. They represent one common nonzero target at $\alpha$ and remain nondegenerate there.

Choose one failing family of $B>K^t$ signed polynomials for each exceptional prime. Use every member $F_0$ as a reference. For each $F\ne F_0$, choose a primitive integral irreducible factor $P$ of $F-F_0$ vanishing at $x$ modulo $p$. Such a factor exists, since the content divides two and $x\ne0$. It cannot be cyclotomic by the order cutoff and the degree bound $\deg P<n$. For smaller orders satisfying the condition in the first section, the same exclusion holds outside a further set of relative density zero, by the shifted-prime estimate. [Cyclotomic exclusion](the-order-cutoff-for-full-width-primitive-relation-counts.md#removing-all-cyclotomic-witnesses-near-the-binary-width).

Suppose $P$ divides $G-F_0$ for a subfamily of witnesses $G$. At a root $\alpha$ of $P$ these witnesses all represent $F_0(\alpha)$. A vanishing subsum or a vanishing target there would vanish at $x$ by Gauss's lemma and reduction, which is impossible. If $\alpha$ is not an algebraic unit, this subfamily has at most $2^t$ members. In fact assign random independent signs to all sites. Each witness agrees with the assignment on its support with probability $2^{-t}$. Two distinct witnesses that both agree would give a nonzero polynomial vanishing at $\alpha$ with coefficients in $`\{-1,0,1\}`$. Removing trailing zero coefficients and powers of the variable gives unit leading and constant coefficients, forcing $\alpha$ to be an algebraic unit. Each assignment therefore admits at most one witness.

Consequently, on failure of the asserted capture, at most $L^t$ choices of $G$ have $P\mid G-F_0$, for each reference and each $F$. At least $B(B-1)(B-L^t)\gg_{K,L}K^{3t}$ ordered triples give a nonzero resultant of $P$ and $G-F_0$ divisible by the chosen prime. Each triple costs polynomially many dyadic primes even when all the at most $n$ factors of $F-F_0$ are allowed. Indeed $M(P)\le M(F-F_0)\le2t$ and $`\|G-F_0\|_1\le2t`$. The resultant, including its leading coefficient factor when $P$ is nonmonic, has log absolute value at most $2n\ln(2t)$. There are $2^t\binom nt$ candidate polynomials per slot. Sum the cubed candidate count divided by $K^{3t}$ over $t$ and apply the binomial theorem to obtain (1). All witnesses in the captured subfamily share the original target residue.

If $D_{\rm alg}<L<K$ the capture is impossible. The exponent in (1) is $3\log_2(1+2/K)$ in powers of $X$, less than one when $K>2/(2^{1/3}-1)$. In the reverse direction a fixed finite native family of representations persists at every completely split prime of the unit's splitting field, except finitely many primes dividing the norms of the target or a nonzero subsum. Throwing out primes of order at most $\sqrt p/(\ln p)^2$ for this fixed unit costs density zero. Hence a positive lower relative density exceeds every $K<D_{\rm alg}$. [Fixed-source splitting and order argument](the-worst-primitive-relation-count-at-high-order-prime-multipliers.md#why-the-sieve-threshold-disappears-from-the-final-equality).

## An absolute lower bound above the sieve threshold

Let $B_j(\alpha)$ count primitive zero relations with the least exponent zero and sign positive there. Then $jB_j(\alpha)\le D_{\rm alg}^{j-1}$ for $j\ge2$. Each of the $j$ sites may be marked, moved to exponent zero and given sign minus. The remaining terms represent $1$. Restoring the marked term recovers the marked shape uniquely. For every finite collection one common translation puts all these Laurent words in a finite interval, changing the target to the same power of $\alpha$ throughout.

At Lehmer's number $\lambda$, weights below five are absent and $B_5=6$. There are exactly $B_6=32$ normalized weight-six relations. For the count write the six exponents in increasing order. At the cut after site $i$ divide the upper signed sum by its lowest power. At the expanding place the lower sum gives an upper bound $i\lambda^{-g}$ for its magnitude, with $g$ the gap. Each other place gives the bound $6-i$. This is a nonzero algebraic integer, so $\lambda^g\le i(6-i)^9$. Reversing the relation at the reciprocal conjugate gives the same inequality with $i$ and $6-i$ interchanged. As $\lambda>7/6$, the five successive gaps are bounded by $10,49,71,49,10$. Matching two triples by exact reduction modulo Lehmer's polynomial in this finite range gives the stated count. No six-term return can have a proper vanishing subsum because such a partition would have a part of size at most three. [Five-term enumeration and exclusion at lower weights](the-sharp-random-block-threshold-for-an-ordinary-binary-collision.md#the-two-numerical-intensities-at-lehmers-number) · [Exact six-term enumeration and margin](verify_arbitrary_target_transfer_margin.py).

Assume $D_{\rm alg}\le k=77/10$. For $z=99/1000$ write $u=kz<1$. The primitive collision inequality applied at $\lambda$, with positioned weight-$`j`$ counts bounded by $nB_j$, implies

```math
 \frac{\ln Y_n(\lambda)}n
 \ge \ln(1+2z)-12z^5-64z^6-\frac{2}{k}\sum_{j\ge7}\frac{u^j}{j}.
```

The embedding upper bound gives $\limsup (\ln Y_n)/n\le\ln\lambda$. Put $v=11763/10000>\lambda$ and $a=1-v/(1+2z)$. The difference between the displayed lower bound and $\ln v$ exceeds $1/2000$, using $-\ln(1-a)\ge a+a^2/2$ and bounding the series after degree sixty by $u^{61}/(61(1-u))$. All comparisons are rational, including evaluation of Lehmer's polynomial at $v$ and $(1+2/k)^3<2$. Thus $D_{\rm alg}>77/10>2/(2^{1/3}-1)$ and the sieve proves the asserted equality of constants. [Primitive collision inequality](../2026-12-09/the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md).

## Which uniform bound would suffice

The finite or infinite character of $D_{\rm alg}$ is the same as that of the normalized primitive-zero count base $C_{\rm alg}$. The marked-site argument gives $C_{\rm alg}\le D_{\rm alg}$. For the other direction put $C=\max(1,C_{\rm alg})$. In a family representing any fixed nonzero target retain at least a $2^{-t}$ proportion by aligning all signs with one common assignment. Fix a reference in this subfamily. Subtracting it from any member gives a signed zero relation, which partitions conformally into disjoint primitive relations. Each component uses a removed reference site, since otherwise it would be a zero subsum of the other member. Label each component by its least such reference site. There are at most $2^t$ choices of the anchor set, and at most $2^{2t}$ ordered compositions of total component size at most $2t$ (including the empty case). For each anchor a component of size $s$ has at most $2s C^{s-1}$ choices including its placement and orientation. Their product is at most $(2C)^{2t}$ since $2s\le2^s$ for $s\ge2$. These data determine the member, proving $D_{\rm alg}\le 64 C^2$. The same argument works at any one mark and window for the unweighted quantities. [Primitive count criterion for exponential binary growth](the-worst-primitive-relation-count-at-high-order-prime-multipliers.md#a-power-saving-at-the-order-cutoff-for-binary-subset-sums).

A finite $D_{\rm alg}$ would therefore prove Lehmer's conjecture. Its finiteness remains open. The transfer theorem shows exactly how far allowing all targets changes the counting problem and gives the unconditional lower bound any proposed universal constant must clear.

## Testing a single growing weight for signed representations

For a fixed nontorsion unit $\alpha$, write $U_j(\alpha)=\sup_{n,y\ne0}R_{j,n}(\alpha,y)$. Then $U_{j+k}\ge U_jU_k$. In fact choose finite witness families for the two targets. In an expanding complex embedding, the finitely many nonempty subsums from either family are nonzero. Shift the second family far enough to the right that each of its nonempty subsums has magnitude larger than every subsum from the first. The shifted sites are disjoint. Every union of two representations is nondegenerate and the common new target is nonzero. This proves the inequality for finite witnesses and hence for their suprema. In particular the supremum of $U_j^{1/j}$ is its limit as $j\to\infty$.

More is true in the finite group. In the definition of $D_{\rm prime}$, one may restrict to any single prescribed weight $t=t(n)\to\infty$ with $t=o(n)$, with the same value $D_{\rm alg}$. Fix $K<D_{\rm alg}$ and choose a unit and a family of $B>K^s$ weight-$`s`$ witnesses of bounded width. Allow also a one-site word at its first site for padding. Over an expanding conjugate of modulus $R$ let $a,A$ be the smallest and largest magnitudes of nonempty subsums in these templates. Choose $L$ larger than their width with $A/(R^L-1)<a$. Form $\lfloor t/s\rfloor$ copies of the family on successive blocks separated by stride $L$, followed by $t\bmod s$ one-site blocks. The highest nonempty block of any chosen subsum dominates all preceding ones. The resulting $B^{\lfloor t/s\rfloor}$ representations therefore have the same nonzero target and are all nondegenerate, on $O_{\alpha,B,s,L}(t)=o(n)$ sites.

Every signed subsum of these words which is nonzero at $\alpha$ remains nonzero at every sufficiently large reducing prime. Its log absolute norm is at most $d\ln t+O_{\alpha,B,s,L}(t)\ln M(\alpha)<\ln p$. Thus on a positive lower relative density of high-order split primes the prescribed weight exceeds the threshold $K^t$ for all large widths. The upper direction follows directly by the sparse three-representation sieve, now with only $\exp(o(n))$ triples, followed by the same nonunit bound. It also follows by restriction of the full-width theorem. This concerns the maximum over targets on the complete list. For ordinary unsigned sums on a positive-density choice of sites, the corresponding one-weight criterion is equivalent to the Mahler gap itself. [Ordinary subset criterion and rare high-multiplicity fibers](testing-ordinary-subset-sums-at-one-arbitrarily-slowly-growing-cardinality.md).
