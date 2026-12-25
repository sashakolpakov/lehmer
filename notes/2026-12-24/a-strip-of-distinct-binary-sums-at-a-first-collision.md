# A strip of distinct binary sums at a first collision

## The prime bound and the rate

Let $\alpha$ be a nontorsion algebraic unit with absolute logarithmic height $h(\alpha)$ and log Mahler measure $`H_\alpha`$. Let $D$ be the first span of a signed relation. Thus the binary sums on $0,\ldots,D-1$ at $\alpha$ are distinct and there is a nonzero signed polynomial $F$ vanishing at $\alpha$ of degree $D$ with nonzero constant term. Take **any** such $F$. Denote its number of nonzero terms by $k$ and its root multiplicity at $\alpha$ by $b$. Put

~~~math
        L=\ln(2k),\qquad Q=1/(D h(\alpha)),\qquad
            \mathcal P=\{q\text{ prime}:F(\alpha^q)=0\}.
~~~

**Theorem.** Either $`H_\alpha\gg k^{-3}`$, or the following estimates hold with absolute implied constants. There is an exceptional set of $O(L)$ primes such that

~~~math
   \boxed{\displaystyle
       \sum_{\substack{q\in\mathcal P\\q\ \mathrm{not\ exceptional}}} q
                           \ll kL,\qquad
       \#\mathcal P\ll\sqrt k .}                                    \tag{1}
~~~

Moreover,

~~~math
   \boxed{\displaystyle
           Q\ll(kL)^{3/5},\qquad
           bQ\ll\sqrt k\quad\text{if }b\ge2 .}                       \tag{2}
~~~

In particular for an odd prime $p$, $`n=\lceil\log_2p\rceil`$ and $x$ of order at least $n$ modulo $p$, let $D$ instead denote the first collision span at $x$ and $k$ the number of nonzero terms of any signed relation at that span. Then

~~~math
     \boxed{\displaystyle
        s=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|
         \gg\min\left\{\frac1{k^3},
                    \frac1{(k\ln(2k))^{3/5}\ln(2D)}\right\}.}         \tag{3}
~~~

The [inverse linear bound](an-inverse-linear-bound-for-sparse-signed-relations-at-any-unit.md#what-this-forces-in-a-prime-cycle) also gives $s\gg1/(k\ln(2D))$. When the second term of (3) is smaller than the first, (3) improves the dependence on $k$. The dependence on the first span has not been removed in general.

## Normalization and the simultaneous equations

Every proper nonempty subsum of $F$ is nonzero at $\alpha$. Otherwise one of the subsum and its complement would be a nonzero relation of smaller span. Let $g$ be the gcd of the positive exponents and write

~~~math
       \beta=\alpha^g,\qquad F(X)=f(X^g),\qquad
       f(X)=\sum_{i=0}^{k-1} c_i X^{s_i},\qquad
       0=s_0<\cdots\lt s_{k-1}=M=D/g .
~~~

The $`c_i`$ are signs. The multiplicity at $\beta$ is still $b$ by the chain rule, and $M h(\beta)=1/Q$. The first $M$ powers of $\beta$ are binary injective by the original injectivity. This holds on every interval of $M$ consecutive exponents by translation.

The minimal polynomial of $\beta$ has exponent gcd one. Otherwise it would be a polynomial in $X^l$ for some $l>1$, so grouping the product giving $f$ by residues modulo $l$ makes each group vanish separately at $\beta$. At least two groups occur by the gcd normalization. This contradicts the subsum condition. Consequently the [prime stride bound](a-quadratic-prime-stride-for-all-short-relations.md#excluding-every-relation-at-one-power) gives $q\ll k^2L$ for **all** $q\in\mathcal P$.

We will use the elementary bound

~~~math
                          M h(\beta)\le (k-1)\ln k .                  \tag{4}
~~~

Indeed for each consecutive gap $u$, divide the sum through the term just before the gap by that term's power of $\beta$. At an embedding where $`|\beta|\ge1`$ this is bounded in modulus by $k$. When $`|\beta|<1`$ use the negative of the other part of the relation to bound the modulus by $`k|\beta|^u`$. The divided sum is a nonzero algebraic integer since $\beta$ is a unit. Taking norms gives $u h(\beta)\le\ln k$, proving (4).

Use the [simultaneous hypersurface construction](a-polynomial-bound-on-the-last-lattice-minimum.md#a-simultaneous-model-and-a-separating-direction) at the marked point $`(\beta^{s_1},\ldots,\beta^{s_{k-1}})`$ with the equations indexed by $1$ and the primes in $\mathcal P$. The words are zero and the $k-1$ coordinate vectors, multiplied by the respective indices. Thus the coordinate sizes are polynomial in $k$. We obtain a free quotient $J=\mathbb Z^{k-1}/\Lambda$ of rank $a\ge1$, label images $`g_0=0,g_1,\ldots,g_{k-1}`$ and a homomorphism $\ell:J\to\mathbb Z$ with $`\ell(g_i)=s_i`$. A primitive rationally irreducible Laurent equation $P$ in $\mathbb Z[J]$ divides all the following polynomials and vanishes at the mark $Y^u=\beta^{\ell(u)}$,

~~~math
                A(Y)=\sum_i c_iY^{g_i},\qquad
                         A(Y^q)\quad(q\in\mathcal P).
~~~

The model gives $k-1-a$ independent rows in $\Lambda$ of maximum norm at most $`k^{C_0}`$ for an absolute $`C_0`$. It also gives a separating direction in which $A$ has span at most $\exp(O(kL))$, with unique extreme terms. Thus every nonconstant Laurent factor up to monomials has positive span in this direction, bounded by the same estimate. The equation $P$ is noncyclotomic by construction.

If $a=1$, then $\ell$ is a surjection onto the integers by the exponent gcd. Thus the separating direction gives $\ln M\ll kL$. To return to $\alpha$ without loss in $g$, let $e=[\mathbb Q(\alpha):\mathbb Q(\beta)]$ and take

~~~math
             \gamma=N_{\mathbb Q(\alpha)/\mathbb Q(\beta)}\alpha .
~~~

Then $\gamma^g=\beta^e$, so $h(\gamma)=e h(\alpha)$. It is a nontorsion unit of degree at most $\deg\beta\le M$ and log measure at most $`H_\alpha`$. The [one-variable measure bound](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md), with its numerator $\ln\ln(3\deg\gamma)$, gives $`H_\alpha\gg k^{-3}`$. This proves the first alternative.

## A strip in the free quotient

Assume $a\ge2$. For a Laurent polynomial define its $\ell$-width as the maximum minus minimum of $\ell$ on its support. This is additive on products since the products of the respective extreme parts are nonzero. Put $`w=\mathop{\mathrm{width}}_\ell P`$. The specialization $Y^u\mapsto X^{\ell(u)}$ sends $A$ to $f\ne0$. Thus the specialized $P$ is nonzero and vanishes at $\beta$, so $w\ge1$. We will show

~~~math
                        \boxed{M/w\ll a^2 kL.}                        \tag{5}
~~~

The differences of exponents of $P$ generate $J$, as in the [rotation argument](counting-rotations-of-a-short-relation-in-a-progression.md#a-single-relation-at-several-powers). Indeed, shift $P$ by a monomial to put its support in the subgroup of those differences. Splitting $A$ into components by cosets of that subgroup makes every component divisible by the shifted $P$. If the subgroup were proper there would be at least two components since the labels contain zero and generate $J$. Evaluating at the mark then contradicts the subsum condition.

Choose $a$ differences $`v_1,\ldots,v_a`$ from the support of $P$ maximizing the absolute determinant in a lattice basis of $J$, and denote this positive determinant by $E$. We have $\ln E\ll kL$. To see this, the convex hull of the support of $P$ is a Minkowski summand of the convex hull of the labels, by $P\mid A$ and additivity of extreme values in every linear functional. Thus each $`v_i`$ is a difference of two points of the label hull and admits a real lift to $[-1,1]^{k-1}$ from the standard simplex. Take the determinant of these lifts and the $k-1-a$ bounded rows of $\Lambda$. Replacing the real lifts by integral lifts leaves its magnitude unchanged since the differences are in the real span of $\Lambda$. Its magnitude equals $E$ times the index of the chosen rows in $\Lambda$, by a basis adapted to the saturated lattice. Hadamard gives the bound.

Translate the support of $P$ by one of its exponents to include zero. It then lies in $[-1,1]^a$ in the real coordinates given by the $`v_i`$, by Cramer's rule and maximality of the determinant. For an integer $m\ge1$ define

~~~math
         B_m=\left\{\ell(u):u\in J,\quad
               u=\sum_{i=1}^a t_i v_i,\quad -m\le t_i\lt m\right\},
                       \qquad t_m=|B_m| .
~~~

Thus $`\ln t_m\le \ln E+a\ln(2m)`$ by using the $E$ cosets of the lattice generated by the $`v_i`$. Since $`|\ell(v_i)|\le w`$, the span of $`B_m`$ is at most $2amw$.

For $m\ge2$ we claim

~~~math
               t_{m-1}\ge(1-1/m)^a t_m .
~~~

Enlarge the half-open coordinate intervals one at a time. With the other coordinates fixed, any nonempty fiber of lattice points runs through a translate of the integers in the changing coordinate if $`v_i`$ is primitive. In general decompose the fiber into cosets modulo $`\mathbb Z v_i`$, which gives these same unit steps. Each such coset gives exactly $2(m-1)$ consecutive steps' worth of positions before enlargement and gains one position at each end. If $`\ell(v_i)=0`$ the projected set is unchanged. Otherwise group the projected progressions by residue modulo $`|\ell(v_i)|`$ and rescale to intervals of consecutive integers. In each residue every connected run of the old union has at least $2(m-1)$ points and gains at most two more. The increase factor is at most $m/(m-1)$, proving the claim after all $a$ enlargements.

Choose $m=\lfloor(M-1)/(2aw)\rfloor$. If $`m<2`$ then (5) follows immediately. Otherwise the binary sums on $`B_m`$ are distinct at $\beta$. The rational dimension $r$ of the span of $\beta^j$ for $`j\in B_m`$ satisfies

~~~math
                    r\le t_m-t_{m-1}\le at_m/m .
~~~

Indeed, after the monomial translation above, the specialization of $P$ remains nonzero and vanishes at $\beta$. Every translate of this specialized polynomial by an exponent from $`B_{m-1}`$ is supported in $`B_m`$, even if different characters coalesce under $\ell$. These $`t_{m-1}`$ rows are linearly independent since multiplication by a nonzero Laurent polynomial is injective.

To apply binary injectivity, shift $`B_m`$ into $[0,M)$ and use all embeddings of $\mathbb Q(\beta)$, scaling the coordinate at each $z=\sigma\beta$ by $`\max(1,|z|)^{-M}`$. The binary sums lie in the radius-$`t_m`$ ball of a real space of dimension at most $r$ for the maximum norm on the scaled coordinates. Distinct sums have distance at least $\exp(-M h(\beta))$, since the unscaled difference has nonzero integer norm. Comparing volumes of disjoint balls of half this radius around the sums gives

~~~math
       t_m\ln 2\le r\ln(1+2t_m\exp(Mh(\beta))).
~~~

Using (4) and the bounds on $`r,t_m`$ yields $m\ll a(kL+a\ln(2m))$. As $a\le k$, this first implies $\ln(2m)\ll L$ by absorption and then $m\ll akL$. This proves (5).

## Counting power images with their actual widths

Normalize each absolute irreducible factor of $P$ by shifting its lowest coordinate exponents to zero in a fixed basis and scaling one fixed coefficient to one. These factors are distinct Galois conjugates with common support. Fix one, $R$, and let $t$ be their number. The support differences of $R$ generate $J$ since those of their product do. Thus rotations by characters $`J\to\mu_B`$ act freely on its normalized polynomial for every $B$.

For each $q\in\mathcal P$, the power image of $P$ has rationally irreducible equation $`P_q`$. It divides $A$ since $P\mid A(Y^q)$. These $`P_q`$ are distinct from one another and from $P$, by the [power image argument](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#when-two-power-images-agree). Partition the absolute factors of $P$ by equality of their $q$-th power images. The common fiber size by Galois transitivity is denoted by $`e_q`$. Two factors have the same image precisely when one is a $q$-torsion rotation of the other, since the preimage of an image is the union of those rotations. There are $q^a$ distinct rotations of $R$. The equation of its image, pulled back by the power map, is their product up to a unit by the same argument. Its width before pullback is therefore $q^{a-1}w/t$. The $`t/e_q`$ absolute factors of $`P_q`$ give

~~~math
            \mathop{\mathrm{width}}_\ell P_q=q^{a-1}w/e_q,\qquad
                   \sum_{q\in\mathcal P}q^{a-1}/e_q\le M/w .         \tag{6}
~~~

We show $`\prod_{q\in\mathcal P}e_q\ll k^3 L`$. Put $`B=\prod_{q\in\mathcal P}q`$ and take a finite Galois field containing the coefficients of all normalized factors and $`\mu_B`$. The subgroup of automorphisms taking $R$ to a $B$-torsion rotation of itself acts on this orbit of rotations by affine permutations. In additive notation on $(\mathbb Z/B\mathbb Z)^a$ the maps are $x\mapsto u x+c$, with $u$ a scalar unit given by the action on roots of unity. The translation part records the rotation of $R$.

The image contains no nonidentity pure translation. Otherwise a power gives a translation by a nonzero vector of prime order $q$. The corresponding automorphism fixes the phases and its powers show that the full cyclic orbit of $R$ under this rotation consists of conjugates. Conjugating the automorphism gives the same conclusion for every conjugate of $R$, since scalar units preserve this cyclic group. The rotation thus preserves $P$ up to scalar, impossible since its support differences generate $J$. Consequently projection onto the scalar part is injective on the affine image. This image is abelian.

For each $q\mid B$ consider the subgroup with $c$ supported only in the $q$-component. Its orbit of zero has size $`e_q`$. For $`e_q>1`$ choose a member with $c\ne0$. Its scalar is different from one modulo $q$. Otherwise the chosen automorphism would act on the orbit of $q$-torsion rotations of $R$ by a nonzero pure translation, contradicting the same no-translation argument with $B=q$ alone.

The chosen map has a unique fixed point on that $q$-component. By commutativity every member of the subgroup fixes this point. Every subgroup for a different prime fixes the $q$-component pointwise, since it acts there by scalar multiplication and fixes this nonzero point. Choose zero on components with $`e_q=1`$. It follows that the subgroup generated by the single-prime subgroups fixes the rotation $R'$ of $R$ given by this tuple of points. Its orbit of $R$ has at least $`\prod_q e_q`$ elements by independent composition on the nontrivial components. It also contains the stabilizer of $R$ in the full Galois group, since a stabilizer element has $c=0$. Thus $R'$ has at most $`t/\prod_q e_q`$ conjugates. For an empty prime set the product assertion is immediate.

Let $P'$ be the primitive rational equation of the union of the conjugates of $R'$. For its log measure,

~~~math
              m(P')\le m(P)/\prod_q e_q\le (\ln k)/\prod_q e_q .
~~~

Indeed use the [projective measure definition](a-relative-measure-bound-over-a-prime-cyclotomic-field.md#the-bound-in-one-degree) over the chosen Galois field. The definition, scalar invariance and additivity there use only the product formula and work over any number field. A torsion rotation preserves the measure by Haar invariance at infinity and unit coefficients locally. Thus both rational equations have log measure equal to the same projective measure per absolute factor times the respective number of conjugates. Also $m(P)\le m(A)\le\ln k$ by integral divisibility and Jensen.

The equation $P'$ is noncyclotomic since a torsion rotation preserves the property of being a torsion translate of a character kernel. Its degree in the separating direction is positive and at most that of $P$ by the conjugate count and equality of supports after translation. The same one-variable bound as above gives $m(P')\gg k^{-3}$, proving the product assertion.

At most $O(L)$ primes thus have $`e_q>1`$. For all the others use $q\ll q^{a-1}/a^2$ uniformly for $q\ge2$ and $a\ge2$. Equations (5) and (6) now prove the sum bound of (1). The smallest $j$ distinct primes have sum $\gg j^2\ln(2j)$ by the prime number theorem. This proves the cardinality bound including the exceptions.

## Testing short dilations

We still assume $a\ge2$. For the simple-root estimate take $Q$ large and suppose $Q\ge A(kL)^{3/5}$ with $A$ sufficiently large. We have $Q\ll k$ by the [inverse linear estimate](an-inverse-linear-bound-for-sparse-signed-relations-at-any-unit.md#a-bound-for-each-individual-root). At least a constant times $Q/\ln Q$ primes in $[Q,2Q]$ have $f(\beta^q)\ne0$ by (1), since $Q/\ln Q$ dominates $\sqrt k$.

Use the [block bound (5)](a-stronger-distance-bound-for-binary-collisions-by-blocks.md#assembling-the-blocks) with multiplicity one and $u=\lceil\sqrt{k/(QL)}\rceil$ blocks. Each of these primes contributes $\gg Q$ on the left. Hence

~~~math
            Q^2/\ln Q\ll k^2/(uQ)+u k\ln(2Qu)
                            \ll k^{3/2}\sqrt{L/Q}+kL .
~~~

Since $\ln Q\ll L$, this implies either $Q\ll(kL)^{3/5}$ or $Q\ll\sqrt k L$, proving the first estimate of (2).

For $b\ge2$ put $Y=bQL/48$. Suppose $bQ\ge A\sqrt k$ for a sufficiently large absolute $A$. We have $b\le k-1$ by Vandermonde and $Q\ll k$. Thus $\ln Y\asymp L$, and (1) leaves primes in $[Y,2Y]$ with $f(\beta^q)\ne0$. At each such prime the norm bound is

~~~math
                          q^b e^{-q/Q}\le k .
~~~

Indeed the $b$-th power of the minimal polynomial divides $f$, so $f(\beta^q)$ belongs to $q^b\mathbb Z[\beta]$ by Frobenius. Taking norms and using the coefficient sum proves the inequality. For $b\ge3$ it is impossible since $q e^{-q/(bQ)}\ge Y(2k)^{-1/24}$ and $Y\gg\sqrt k L$. For $b=2$ use the block estimate with one block and multiplicity two. Now $Q\gg\sqrt k$ and each nonzero test contributes at least $Y^3(2k)^{-1/4}$ in that estimate. There are $\gg Y/L$ of them for large enough $A$ by (1). Their total is $\gg Y^4(2k)^{-1/4}/L$, exceeding the upper bound $O(k^2/Q+k\ln(2Q))$ for large $k$. This proves (2), absorbing bounded $k$ by the inverse linear estimate.

## The first span modulo a prime

The first span $D$ at $x$ satisfies $`D<n`$ since $2^n>p$. Any signed relation at this span is primitive by the same complementary subsum argument. Write $`S_j=\ln|\sum_{i=0}^{j-1}\{0,x^i\}|`$, so $`S_D=D\ln2`$.

As in the [transfer at the first span](an-inverse-linear-bound-for-sparse-signed-relations-at-any-unit.md#what-this-forces-in-a-prime-cycle), we may assume $s$ and $sL$ sufficiently small. Otherwise (3) holds immediately. The lift supplies a nontorsion unit $\alpha$ with minimal polynomial vanishing at $x\bmod p$, log measure $`H_\alpha\le2s`$ and degree $`d_0\ll ns/\ln(1/s)`$. The signed relation $F$ vanishes at $\alpha$ by the resultant estimate. Any shorter relation at $\alpha$ would reduce to one at $x$, so firstness holds upstairs. In the first alternative we have $s\gg k^{-3}$. Otherwise the box count $`D\ln2\le D H_\alpha+O(d_0\ln(2D))`$ gives $`d_0\gg D/\ln(2D)`$, hence $`Q=d_0/(D H_\alpha)\gg1/(s\ln(2D))`$. Inserting (2) gives (3). If the lifted multiplicity is at least two, the same argument gives

~~~math
               s\gg\min\{k^{-3},\,b/(\sqrt k\ln(2D))\}.
~~~

In this last assertion one may again assume $sL$ small, since the first entry in the minimum suffices otherwise.

The prime count also transfers in a restricted range. For small enough $sL$, and unless $s\gg k^{-3}$, (1) holds for the primes $q\le c/s^2$ at which $F(x^q)=0\bmod p$, with small enough absolute $c>0$. Indeed $D\ln2\le ns$, so the log resultant cost $`d_0\ln k+qD H_\alpha`$ is strictly below $\ln p$ throughout that range. All these vanishings lift together. In particular, more than a sufficiently large absolute multiple of $\sqrt k$ such primes up to $k^6$ forces $s\gg k^{-3}$ by choosing the constant in a putative upper bound on $s k^3$ small enough.
