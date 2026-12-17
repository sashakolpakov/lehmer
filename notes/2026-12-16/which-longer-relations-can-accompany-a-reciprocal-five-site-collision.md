# Which longer relations can accompany a reciprocal five-site collision

For signs $`s,t\in\{-1,1\}`$ write

~~~math
              F(X,Y)=1+s(X+X^{-1})+t(Y+Y^{-1}).
~~~

Fix an integer $`k\ge3`$. There is a constant $`B_k`$ with the following property. Take $`0<b<a`$, $`a/\gcd(a,b)>B_k`$, and **any** nontorsion complex root $`\alpha`$ of $`F(T^a,T^b)`$. Suppose distinct integer sites $`e_1,\ldots,e_k`$ and signs $`c_i`$ give a primitive relation $`\sum_i c_i\alpha^{e_i}=0`$. Primitive means that no proper nonempty subsum with its assigned signs vanishes. There are integer pairs $`(u_i,v_i)`$ with $`(u_1,v_1)=(0,0)`$ such that

~~~math
 \begin{gathered}
 e_i-e_1=u_i a+v_i b,\qquad
 \max_i\{|u_i|,|v_i|\}\le(k-1)(k-2),\\[2pt]
 F(X,Y)\ \bigm|\ \sum_{i=1}^k c_i X^{u_i}Y^{v_i}
                \quad\text{in }\mathbb Q[X^{\pm1},Y^{\pm1}].
 \end{gathered}\tag{1}
~~~

Thus every such relation is the specialization of an identity on one fixed elliptic curve. For six sites the square in (1) is $`[-20,20]^2`$. A relation using sites in two different classes modulo $`\gcd(a,b)`$ cannot occur. The result allows arbitrary span for the other relation and any number of noncyclotomic factors of the original five-term polynomial. The threshold $`B_k`$ is not evaluated here. An earlier comparable-window count used a unique distinct noncyclotomic factor of the host. [Comparable-window theorem](../2026-12-11/counting-primitive-returns-in-a-window-comparable-to-a-reciprocal-host.md)

## Specializing two equations at the same root

In the torus with character coordinates $`X,Y,Z_2,\ldots,Z_k`$, take the two Laurent polynomials $`F`$ and $`W=c_1+\sum_{i=2}^k c_iZ_i`$. The one-parameter group with exponent vector $`(a,b,e_2-e_1,\ldots,e_k-e_1)`$ specializes these to the two given equations. The image of the point $`\alpha`$ belongs to a common zero component. If this component has codimension at least two, the theorem of Bombieri, Masser and Zannier gives an integral nonzero character of bounded coefficients taking value one at that point. Its bound depends on the component alone. Since $`\alpha`$ is nontorsion, the character annihilates the whole exponent vector. Restrict to the connected kernel of its primitive direction. Repeat on the new torus. [Amoroso, Leroux and Sombra, Theorem 3.1 and Algorithm 4.2](https://www.maia.ub.edu/~sombra/publications/Surdetermine/SparsePolys.pdf#page=11)

At each stage only finitely many fixed varieties and bounded character directions occur, and the dimension decreases. Finitely many terminal tori suffice for all choices of the original exponents, since $`k`$ and the lists of signs are fixed. On a terminal torus the two Laurent polynomials have a common geometric hypersurface through the chosen point. Neither restriction polynomial is zero identically, since its one-variable specialization has distinct terms. If the two restricted characters $`X,Y`$ have rank one, write them as integer powers $`h_1,h_2`$ of a common primitive character. Specialization makes $`a/b=h_1/h_2`$. All such primitive slopes from terminal tori form a finite list. Take $`B_k`$ at least the maximum primitive numerator from this list, or zero if it is empty. Rank zero is impossible since $`a,b>0`$.

On a terminal torus of the remaining kind, the character lattice $`\Lambda`$ contains the rank-two sublattice $`L=\mathbb ZX+\mathbb ZY`$ in additive lattice notation. The Laurent polynomial $`F`$ is irreducible over $`\mathbb C`$ after pullback under every finite monomial covering of this two-torus. This follows from the Kummer computation for the same elliptic curve. In its function field the two coordinate classes generate a copy of $`(\mathbb Z/N\mathbb Z)^2`$ modulo $`N`$th powers for every $`N`$. Sign changes lift through monomial covers. Passing first to the saturation of $`L`$, and then adjoining independent Laurent variables, gives irreducibility in $`\mathbb C[\Lambda]`$. The common hypersurface thus gives $`F\mid W`$ there. [Irreducibility on every monomial covering](../2026-12-11/reciprocal-roots-of-nonreciprocal-signed-pentanomials-come-from-finitely-many-lines.md#two-distinct-symmetric-five-site-relations)

The group algebra $`\mathbb C[\Lambda]`$ is the direct sum of its subspaces supported on individual cosets of $`L`$, and multiplication by $`F`$ preserves each subspace. From $`W=FQ`$ every nonempty coset portion of $`W`$ vanishes at the marked point. Primitivity forces just one portion. The constant term lies there, so this coset is $`L`$ itself. This argument uses $`L`$ even when its index in its saturation exceeds one. Consequently each restricted $`Z_i`$ equals $`X^{u_i}Y^{v_i}`$ for integer exponents and its original section gives $`e_i-e_1=au_i+bv_i`$. Taking the $`L`$ portion of $`Q`$ gives divisibility in $`\mathbb C[L]`$, hence over $`\mathbb Q`$ by faithful scalar extension. A proper subsum vanishing as a function on $`F=0`$ would specialize to a proper zero subsum at $`\alpha`$. The resulting identity in its function field is therefore primitive as well.

There is a second way to exclude a rank-one terminal pair. Write $`m`$ for the gcd of $`a,b`$ and all $`e_i-e_1`$. Condition (1) holds whenever $`\max(a,\max_i|e_i-e_1|)/m`$ exceeds a constant depending only on $`k`$. Indeed when $`X,Y`$ lie in one primitive character direction $`U`$, the common geometric factor of $`F`$ and $`W`$ is $`U-\beta`$ up to a unit. Grouping the terms of $`W`$ modulo $`\mathbb Z U`$ as above and using primitivity puts all $`Z_i`$ in this same direction. All the original coordinate characters generate the terminal character lattice, since the terminal torus is a subtorus of the original one. That lattice consequently has rank one. The normalized joint exponent vector then comes from the finite list of one-dimensional terminal maps, giving the asserted bound.

## A quadratic bound for the character exponents

Sign changes reduce the curve to $`1+X+X^{-1}+Y+Y^{-1}=0`$. As a double cover of the $`X`$-line it branches at the four simple roots of $`(1+X+X^{-1})^2-4`$. Its smooth projective model has genus one by Riemann–Hurwitz. Above $`X=0`$ there are two places with valuation pairs $`(\mathop{\mathrm{ord}}X,\mathop{\mathrm{ord}}Y)=(1,1),(1,-1)`$, as follows from the quadratic for $`Y`$ with product of roots one. The involution $`X\mapsto X^{-1}`$ supplies the pairs $`(-1,1),(-1,-1)`$ at infinity. There are no other zeros or poles of these coordinates. Hence the total pole order of a monomial is

~~~math
                         h(X^uY^v)=|u+v|+|u-v|=2\max(|u|,|v|).
~~~

Divide the signed identity on the curve by $`c_1`$. These $`k-1`$ monomials with their signs give a nondegenerate $`S`$-unit equation with constant term one and $`|S|=4`$. At least one monomial is nonconstant since the specialized exponent sites are distinct. Brownawell–Masser gives each of their heights at most $`\binom{k-1}{2}(2g-2+|S|)=4\binom{k-1}{2}`$. This proves (1). [Brownawell and Masser, *Vanishing sums in function fields*](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/vanishing-sums-in-function-fields/34E7F8E89B830D9CBE606324B7E254D9) · [Fuchs and Zannier, Lemma 2.2, with the explicit constant](https://ems.press/content/serial-article-files/31810#page=8)

The test needs at most one pair per site after enlarging $`B_k`$ to at least $`2(k-1)(k-2)`$. In fact the difference of any two pairs giving the same integer is a multiple of $`(b/\gcd(a,b),-a/\gcd(a,b))`$. For these unique pairs, the minimum and maximum of each list $`(u_i+v_i)_i`$ and $`(u_i-v_i)_i`$ must each occur at least twice. Otherwise exactly one term of the identity has smallest valuation at one of the four places, which precludes cancellation.

## Growth at the original prime

Let $`n=\lceil\log_2 p\rceil`$, let $`x\in\mathbb F_p^\times`$ have order at least $`n`$, and let $`Y_n(x)`$ count ordinary subset sums of $`1,x,\ldots,x^{n-1}`$. Suppose $`F(x^a,x^b)=0`$, $`2a\le24n`$, $`a/\gcd(a,b)>B_k`$, and a primitive signed relation on $`3\le k\le32`$ sites of span at most $`24n`$ holds at $`x`$. If these signed sites fail (1), then **at this prime**

~~~math
                                Y_n(x)>\exp(n/55).                         \tag{2}
~~~

Indeed a failure of (2) gives a single marked nontorsion unit polynomial dividing both integer word polynomials by the short-row resultant inequality. Its root $`\alpha`$ specializes back to $`x`$. A vanished proper subsum at $`\alpha`$ would therefore vanish at $`x`$, so the lifted relation is primitive. Now (1) applies. Testing (1) for the given exponents requires a finite search of the indicated integer square and Laurent polynomial division. Failure already follows if a site misses $`e_1+\{ua+vb:|u|,|v|\le(k-1)(k-2)\}`$. [All-prime lifting of short relations](two-independent-relations-on-five-power-positions-force-ordinary-binary-growth.md#transfer-at-the-given-prime)

A single collision of two binary words on five positions gives a weaker numerical rate on a substantially longer interval. At any eligible prime, if some signed relation on at most five distinct sites of span at most $`16000n`$ holds, then

~~~math
                              Y_n(x)>\exp(n/27172).                         \tag{3}
~~~

Write $`g=\ln Y_n(x)/n`$. For $`n\le255`$ the elementary bound $`Y_n(x)\ge\min(n+1,p)`$ suffices. Otherwise $`g\le1/27172`$ gives the fixed-scale marked unit polynomial of degree $`d\le(\ln p)/12`$ and $`g\ge(1-e^{-2H})/2-10^{-7}`$, where $`H=\ln M(P)`$. It follows that $`H<0.000037`$. For the signed relation $`Q`$ the logarithm of a nonzero resultant would be bounded by

~~~math
 d\ln5+16000nH<\left(\frac{\ln5}{12}
             +16000(0.000037)\frac{256}{255\ln2}\right)\ln p<\ln p.
~~~

It would also be divisible by $`p`$. Thus $`P\mid Q`$. Every nontorsion factor of such a signed polynomial has measure at least $`1+31/840000`$. But $`[1-(840000/840031)^2]/2-10^{-7}>1/27172`$, contradicting the inverse inequality. In particular all 32 subset sums on every five-site set in this interval are distinct if $`g\le1/27172`$. The existing within-word estimate gives $`1/27200`$. [Factor bound for signed five-term polynomials](../../research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md) · [Original-width inverse estimate and earlier within-word bound](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md)

At spans at most $`311n`$ the stronger conclusion is $`Y_n(x)>\exp(n/522)`$. Indeed $`g\le1/522`$ implies $`H<0.00192`$, and $`\ln5/12+311(0.00192)256/(255\ln2)<1`$ still lifts the relation. The sharper five-term factor bound is $`H>1/520`$, giving a contradiction. [Five-term factor bound from a second moment of the radial logarithms](../2026-12-14/how-wide-a-six-term-return-must-be-for-a-small-mahler-factor.md#five-and-six-terms)

For the larger exponent $`1/55`$ a single signed five-site relation already suffices if its span $`D`$ lies in $`1.837n\le D\le31n`$. In fact $`g\le1/55`$ gives $`H<3/160`$, and $`d\ln5+31nH<\ln p`$ by $`\ln5/12+(31\cdot3/160)256/(255\ln2)<1`$. Thus the marked $`P`$ divides the relation and $`D\le70d`$ by the same factor theorem. The first $`d`$ powers of a root of $`P`$ are rationally independent, and $`d\le(\ln p)/12<n`$. The inverse estimate bounds the log native support per site by $`g+10^{-7}`$, so $`D/n\le70(g+10^{-7})/\ln2<1.837`$. This also shows that all nonempty five-site relation spans below $`31n`$ differ by at most a factor of $`70`$ when $`g\le1/55`$, since each is at least $`d`$.
