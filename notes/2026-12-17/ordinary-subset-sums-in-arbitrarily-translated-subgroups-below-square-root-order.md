# Ordinary subset sums in arbitrarily translated subgroups below square-root order

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. Write $`A=\{\sum_{i=0}^{n-1}e_i x^i:e_i\in\{0,1\}\}`$ and $`Y=|A|`$.

**Theorem.** Fix $`0<\kappa<1/2`$. There are $`s=s(\kappa)>0`$ and a set of primes of relative natural density one such that at all its sufficiently large primes

~~~math
 Y\le p^s\quad\Longrightarrow\quad
 |A\cap(c+uG)|\ll_\kappa \frac{(\ln(2n))^4}{(\ln\ln(5n))^2}
 \qquad(c\in\mathbb F_p,\ u\in\mathbb F_p^\times,
 \ G\le\mathbb F_p^\times,\ |G|\le p^\kappa).                       \tag{1}
~~~

One can take $`s=(1-2\kappa)^2/160`$. In particular a single fixed positive support exponent suffices to bound all the intersections by $`n^\eta`$ eventually, for every fixed $`\eta>0`$. The count gives each distinct sum weight one. Both translations may be chosen after seeing the sum set.

There is an integer $`m\le31/(1-2\kappa)`$ with the following sharper conclusion. Each slow multiplier has a number field $`K`$, the same for all observations, with $`w=|\mu(K)|`$ and $`\varphi(w)\ll(\ln(2n))^4`$. In every intersection with at least $`m`$ members, *all* ratios of differences from its center, anchored at one member, have orders dividing $`w`$. Consequently the intersection has at most $`\gcd(w,|G|)`$ members. When the source field has a real embedding, every intersection has fewer than $`m`$ members.

For example, take $`\kappa=2/5`$. A translate of a coset of **prime order** $`(\ln n)^4<q\le p^{2/5}`$ containing 87 distinct subset sums forces $`Y>p^{1/4000}`$ on the retained primes. Here the proof gives $`r=10`$, $`m=87`$, and $`w=o((\ln n)^4)`$. Thus $`\gcd(q,w)=1`$ for large $`p`$. A hypothetical slow multiplier would have to avoid all such incidences.

## Lifting all hits at one center

Use dyads $`X=2^{n-1}<p<2X`$, and let $`B=(2X)^s`$ with $`s<1/2`$. Outside $`o(X/\ln X)`$ primes on the dyad, every eligible multiplier with $`Y\le p^s`$ has a nontorsion algebraic unit $`\alpha`$ on a list of $`X^{o(1)}`$ source polynomials. Put $`K=\mathbb Q(\alpha)`$. Its degree $`d<n`$ and its log Mahler measure $`H=d h(\alpha)`$ is absolutely bounded, where $`h`$ is the absolute logarithmic Weil height. At a place over $`p`$ sending $`\alpha`$ to $`x`$, reduction identifies the native endpoints $`A'=S_n(\alpha)`$ bijectively with $`A`$. The list and each native endpoint set are chosen before the prime. Only sources of native size at most $`B`$ need further tests. [Catalogue and exact endpoint transfer](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

Here are height bounds for the tests. For a polynomial $`F\in\mathcal O_K[Z]`$ use $`L(F)`$ for the average, over archimedean embeddings, of $`\ln\max(1,\|F^\sigma\|_1)`$, with the coefficient one-norm. Every endpoint satisfies $`|a^\sigma|\le n\max(1,|\sigma\alpha|)^{n-1}`$. For the difference $`F`$ of two products each of at most $`v`$ linear factors $`Z-a`$ at native endpoints, including repetitions, we therefore have

~~~math
 \deg F\le v,\qquad L(F)\le\ln 2+vU,\qquad
 U=\ln(2n+2)+nH/d=O(n).                                                 \tag{2}
~~~

For nonzero $`F`$ the sum of $`[K(b):K]h(b)`$ over its roots up to $`K`$-conjugacy is at most $`L(F)`$. Factor locally, use Gauss norm multiplicativity at finite places and bound the archimedean Mahler measure by the coefficient one-norm. The log leading coefficient cancels by the product formula. Repeated roots can be counted with multiplicity. For any $`G_1\in\mathcal O_K[Z]`$ and any $`b`$, one also has $`h(G_1(b))\le L(G_1)+\deg(G_1)h(b)`$. Consequently for two differences $`F,G_1`$ as in (2) the sum

~~~math
 \sum_{b:\ F(b)=0,\ G_1(b)\ne0}
     [K(b):\mathbb Q]h(G_1(b))\ll d v^2(U+1)                            \tag{3}
~~~

uses one representative per $`K`$-conjugacy class. For a nonzero algebraic number $`z\in E`$ the sum of $`\ln p`$ over rational primes at which $`z`$ has positive valuation at some place of $`E`$ is at most $`[E:\mathbb Q]h(z)`$, by applying the height formula to $`z^{-1}`$. This counts all places and works also when $`b`$ has denominators elsewhere.

Choose an integer $`r`$ so large that $`2\kappa(1+1/r)<1`$ and set $`T=\lfloor(2X)^{\kappa/r}\rfloor`$. For ordered distinct native labels $`a_0,\ldots,a_r`$ and a nonzero $`k\in[-T,T]^r\cap\mathbb Z^r`$, form the polynomial $`F`$ by equating numerator and denominator in

~~~math
             \prod_{i=1}^r\left(\frac{Z-a_i}{Z-a_0}\right)^{k_i}=1
~~~

and taking the difference of the two products after clearing denominators. Each product uses at most $`2rT`$ linear factors. The rational function has order $`k_i`$ at $`a_i`$, so this polynomial is nonzero, also after reduction at an injective mark. For every ordered pair of such tests $`F,G_1`$, delete the primes where $`G_1(b)\ne0`$ reduces to zero at some root $`b`$ of $`F`$. By (3) their total prime log weight on the dyad is

~~~math
 \ll_r X^{o(1)} B^{2r+2} T^{2r+2} d(U+1)
       = X^{(2r+2)s+2\kappa(1+1/r)+o(1)}.                              \tag{4}
~~~

In the bound take the maximum of $`d(U+1)`$ over the list. Choose $`s`$ so the exponent is strictly below one.

Fix $`c,u,G`$ as in (1), and write $`D\subset A'`$ for the lifts of the hits. Suppose $`|D|\ge r+1`$. Choose any $`a_0\in D`$. For every $`r`$ other distinct hits the $`r`$ anchored ratios at $`Z=c`$ reduce into $`G`$, because the multiplicative translate cancels. The $`(T+1)^r>|G|`$ products with exponents in $`[0,T]^r`$ give a nonzero difference vector testing a modular relation. Use one such tuple and relation for the first polynomial $`F`$. Its reduction is a nonzero polynomial vanishing at $`c`$. A root $`\beta`$ of $`F`$ reduces to $`c`$ at a place extending the chosen mark. Indeed, split the homogenized polynomial over a finite local extension and normalize each linear factor to Gauss norm one. Since $`F`$ has a unit coefficient locally, its reduction is the product of the reduced linear forms times a unit. One reduced form vanishes at $`[c:1]`$, giving a finite lift. This argument allows a vanishing leading coefficient and multiple reduced roots.

Fix this single $`\beta`$ and its place. At a surviving prime, every modular relation just selected for any other tuple has $`G_1(\beta)=0`$ by (4). Since $`c`$ is distinct from all the reduced hits, $`\beta-a`$ is a unit at that place for each $`a\in D`$. In $`E=K(\beta)`$ put

~~~math
            z_a=(\beta-a)/(\beta-a_0),\qquad
            \Gamma=\langle z_a:a\in D\rangle\subset E^\times.
~~~

Every $`r`$ distinct non-anchor generators satisfy a nonzero integer relation. Thus $`\Gamma`$ has rank less than $`r`$.

## A bounded number of endpoints specifies the center

For a number field of degree $`e`$, its roots of unity have order at most $`2e^2`$, by $`\varphi(m)\ge\sqrt{m/2}`$. Every nontorsion element has height at least $`\lambda_e=c_0/(e\ln^3(2e))`$ for an absolute $`c_0>0`$, by Voutier and bounded-degree separation. Hence the number of elements of a finitely generated subgroup of rank at most $`r`$ and height at most $`V`$ is bounded by

~~~math
                    2e^2(1+2V/\lambda_e)^r.                            \tag{5}
~~~

Indeed its weighted log absolute value vectors at the finitely many places of support have half their one-norm equal to the height. Their kernel is torsion. Distinct points of the image have distance at least $`\lambda_e`$ in that norm, and their real span has dimension at most $`r`$. Packing disjoint balls of radius $`\lambda_e/2`$ gives (5). [Voutier's degree and height estimate](https://doi.org/10.4064/aa-74-1-81-95)

Choose a fixed $`m`$-element subset of $`D`$ containing $`a_0`$, with $`m`$ specified below. When $`m>r+1`$, multiplicative dependence gives some two different multisets of these labels, of the same size $`t`$, with equal products of the $`z_a`$. To see this, take a nonzero integer dependence among the non-anchor ratios, clear any torsion by a positive power, and pad the shorter side with $`z_{a_0}=1`$. Take the least such $`t`$, necessarily $`t\ge2`$. Cancellation of the common denominator implies that $`\beta`$ is a root of the difference of the two corresponding monic products of $`Z-a`$. Distinct multisets make this a nonzero polynomial, of degree at most $`t-1`$. Thus, by (2),

~~~math
      [E:\mathbb Q]\le dt,\qquad h(\beta)\le\ln 2+tU,
      \qquad \max_{a\in D}h(z_a)\ll tn.                                 \tag{6}
~~~

The last inequality uses $`h(a)\le U`$ and the sum and product inequalities for heights. By minimality of $`t`$, *all* multisets of size $`t-1`$ from the $`m`$ labels give distinct products. These products lie in $`\Gamma`$ and have height $`O(t^2n)`$. Equations (5) and (6) yield, for some $`C_r`$ depending only on $`r`$,

~~~math
       \frac{t^{m-1}}{(m-1)!}\le {t+m-2\choose m-1}
           \ll_r (nt)^{C_r}.                                            \tag{7}
~~~

Importantly, $`C_r`$ is independent of $`m`$. For example $`C_r=8r+4`$ suffices by $`\ln^3(2nt)\ll(nt)^3`$ and $`e\le nt`$. Take $`m=C_r+3`$. This gives $`t\ll_r n^{C_r}`$, so $`[E:\mathbb Q]`$, $`h(\beta)`$, and all ratio heights are at most $`n^{O_r(1)}`$. This conclusion holds whenever $`|D|\ge m`$.

Thus a list of size $`B^m n^{O_r(1)}`$ per source contains a polynomial vanishing at the common center of **every** intersection of size at least $`m`$. Indeed, enumerate the ordered $`m`$ labels and the multiplicity vector for each side of their relation. Each of the $`2m`$ multiplicities is at most the bound $`C(r)n^{C_r}`$ from (7), with $`m`$ fixed. Retain unequal multisets of the same cardinality at most that bound. Each difference $`F`$ is nonzero, has degree at most $`C(r)n^{C_r}`$, and satisfies $`L(F)\le\ln 2+C(r)n^{C_r}U`$. Enumerating multiplicities costs only a power of $`n`$.

## Torsion at the specified centers

For each polynomial $`F`$ on this last list, every pair $`a,b\in A'`$, and $`1\le q\le (2X)^\kappa`$, take $`G_1(Z)=(Z-a)^q-(Z-b)^q`$. At the roots $`v`$ of $`F`$ the sum of $`[K(v):\mathbb Q]h(G_1(v))`$ over the nonzero evaluations up to conjugacy is $`q n^{O_r(1)}`$, by the two height bounds preceding (3). Delete all primes at which any such nonzero evaluation reduces to zero. The total prime log weight is

~~~math
             X^{(m+2)s+2\kappa+o(1)}.                                  \tag{8}
~~~

We may now choose any positive $`s`$ satisfying both strict inequalities in (4), (8), namely $`(2r+2)s+2\kappa(1+1/r)<1`$ and $`(m+2)s+2\kappa<1`$, as well as $`s<1/2`$. For the choice stated in the theorem put $`\theta=1-2\kappa`$, $`r=\lceil2/\theta\rceil`$, $`m=8r+7`$, and $`s=\theta^2/160`$. Then $`2\kappa/r\le\theta/2`$, $`r\le 3/\theta`$, $`(2r+2)s\le\theta/20`$, and $`(m+2)s\le33\theta/160`$. Both inequalities are strict. Each dyad loses $`o(X/\ln X)`$ primes including the preliminary catalogue exceptions. These deletions give relative natural density one.

For any intersection of size at least $`m`$ at a surviving prime, take $`b=a_0`$ and $`q=|G|`$. All anchored ratios reduce to elements of $`G`$. Thus (8) forces $`z_a^q=1`$ in $`E`$ simultaneously for all $`a\in D`$. In fact each $`z_a`$ belongs to $`K`$ once there are three hits. For any two non-anchor hits set $`\zeta=z_a`$, $`\xi=z_b`$. These are distinct roots of unity different from one, with

~~~math
                 R=(\xi-1)/(\zeta-1)=(b-a_0)/(a-a_0)\in K.
~~~

The field $`\mathbb Q(R)`$ is a subfield of an abelian cyclotomic extension, so it is stable under complex conjugation. As $`\overline R/R=\zeta/\xi`$ and $`R\ne0,1`$, we recover $`\xi=(R-1)/(\overline R-1)`$ and $`\zeta=\xi\overline R/R`$. Applying this to every pair places all anchored ratios in the roots of unity of $`K`$. This uses the characteristic-zero identity for three points only. [Three native endpoints in an affine copy of roots of unity](three-ordinary-subset-sums-in-an-affine-copy-of-roots-of-unity.md)

Write $`w`$ for the number of roots of unity in $`K`$. Apply the relative height bound of Amoroso and Delsinne to $`\alpha`$ over the abelian extension $`\mathbb Q(\mu_w)/\mathbb Q`$, at relative degree $`D_0=d/\varphi(w)`$. It yields $`D_0h(\alpha)\gg (\ln\ln(5D_0))^3/(\ln(2D_0))^4`$. Since $`dh(\alpha)=H=O(1)`$ and $`D_0\le n`$, eventual monotonicity of $`(\ln(2v))^4/(\ln\ln(5v))^3`$ gives $`\varphi(w)\ll (\ln(2n))^4/(\ln\ln(5n))^3`$. First $`w\le 2\varphi(w)^2\ll(\ln(2n))^8`$. Then

~~~math
 \frac{w}{\varphi(w)}
 =\prod_{\ell\mid w,\ \ell\ {\rm prime}}(1-\ell^{-2})^{-1}(1+\ell^{-1})
 \le\zeta(2)\sum_{j\mid w}j^{-1}\le\zeta(2)(1+\ln w)\ll\ln\ln(5n).
~~~

The distinct $`z_a`$ belong to $`\mu(K)\cap\mu_q`$, so $`|D|\le\gcd(w,|G|)`$ whenever $`|D|\ge m`$. This gives (1). If $`K`$ has a real embedding then $`w=2`$, excluding intersections of size $`m`$. Any joint order from an intersection of size at least $`m`$ divides this same $`w`$ even as the centers and subgroups vary. [Amoroso and Delsinne, Theorem 1.3](https://iris.unito.it/retrieve/2342a197-c1ea-4cca-9494-25db736adef5/RelativoII16.pdf#page=3)

## Counting the exceptional primes

For each fixed $`0<\kappa<1/2`$ and $`\epsilon>0`$, the cutoff $`s`$ can be taken small enough that at most $`O_{\kappa,\epsilon}(X^{2\kappa+\epsilon})`$ primes up to $`X`$ violate (1). To prove this, use the all-prime inverse catalogue for sufficiently small $`s`$. Its size per dyad is $`X^{O(s^2/\ln(1/s))}`$, and for every eligible mark with $`Y\le p^s`$ it supplies a nontorsion source of bounded log measure and degree at most $`n`$ with native size at most $`Y^2`$. Choose one preimage for each modular endpoint. Distinct selected endpoints still reduce distinctly at the mark, which is all the argument using the two relations needs. The norm sieves can enumerate all native endpoints of each source with at most $`(2X)^{2s}`$ such endpoints. [All-prime inverse catalogue](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Native endpoint bound](multiplicative-orders-of-distinct-rational-images-of-ordinary-endpoints.md#a-power-saving-exceptional-count-for-orders-of-size-polynomial-in-the-support)

Choose $`r`$ with $`2\kappa/r<\epsilon/4`$ and $`2\kappa(1+1/r)<1`$. Set $`m=C_r+3`$ as above. Replacing $`s`$ by $`2s`$ in the endpoint costs of (4) and (8), and adding $`O(s^2/\ln(1/s))`$ for the catalogue, makes both exponents strictly smaller than $`2\kappa+\epsilon`$ for all sufficiently small fixed $`s`$. Polylogarithmic factors are absorbed by the strict margin. Summing the prime counts over dyads proves the assertion.
