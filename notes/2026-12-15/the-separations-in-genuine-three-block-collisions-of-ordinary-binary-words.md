# Separations that can occur in binary collisions on three arbitrary blocks

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $`Y(x)`$ the number of subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Write $`g(x)=n^{-1}\log Y(x)`$ and $`h=\lfloor n/(\log n)^8\rfloor`$. A block of width $`k`$ starting at $`s`$ consists of the powers with exponents $`s,\ldots,s+k-1`$. In a *genuine* three-block collision two binary words have the same total and differ on each of three disjoint blocks. We permit starts in $`[0,n]`$; requiring all sites to lie in $`[0,n)`$ only restricts the tests.

On a set of primes of relative density one the following holds for every sufficiently large prime and every sufficiently slow generator $`x`$ of order $`r\ge n`$. There is a generator $`y`$ of the same subgroup at the same prime with

~~~math
 g(y)\le g(x)+Ce^{-c/g(x)}
                   +O\left(\frac{(\log\log n)^2}{(\log n)^3}\right).
 \tag{1}
~~~

There is one rational number $`E`$ such that for every $`1\le k\le h`$, **every distance between two starts in a genuine three-block collision** at $`y`$ belongs to

~~~math
 \mathcal L_k(E)=
  \{R\in[1,n]\cap\mathbb Z: |R-aE|\le2k
               \text{ for some }a\in\mathbb Z,\ |a|\le32k\}.          \tag{2}
~~~

There are at most $`(64k+1)(4k+1)`$ such integers, independently of the possible position of the third block. In particular:

* Fix any two disjoint blocks whose separation lies outside (2). If they admit no two-block collision, **at most $`16k`$ disjoint third starts** fail to give all $`8^k`$ distinct sums. The two-block exclusions are the intervals from the companion result.
* Among three uniformly and independently selected starts in $`[0,n-k]`$, the probability of overlaps or any collision is $`O(k/n+k^4/n^2)`$ for $`k=o(\sqrt n)`$. The estimates hold simultaneously for all eligible orders at their selected generators.
* If at a retained prime **each** generator of an eligible order admits genuine collisions using more than $`(64k+1)(4k+1)`$ distinct distances at some width $`k\le h`$, every generator of that order has $`Y\ge e^{c_0 n}`$ for an absolute $`c_0>0`$. The tested widths may depend on the generator.

The generator can be chosen with rate $`(1+o(1))`$ times the minimum for its order whenever that minimum tends to zero. The proof also bounds the exceptional strides of arbitrarily many equally spaced blocks at each fixed block count. [Same-order two-block intervals](two-intervals-contain-the-exceptional-lags-between-disjoint-binary-blocks.md)

## A quadratic equation for each pair of starts

Work first at a nontorsion algebraic unit $`\alpha`$ whose inverse is conjugate to it. Let its degree be $`d`$. Translate the start of one participating block to zero. A genuine collision has the form

~~~math
 A(\alpha)+B(\alpha)\alpha^R+C(\alpha)\alpha^S=0.
~~~

The three coefficients are nonzero ternary polynomials of degrees below $`k`$. Here $`R`$ can be any prescribed positive pair distance, choosing its lower start as the origin; $`S`$ may be negative. Write $`A^-(T)=A(1/T)`$ and similarly for the others. Multiplication of $`A+BZ=-C\alpha^S`$ by its conjugate at the inverse yields the polynomial constraint on $`Z=\alpha^R`$

~~~math
 A^- B Z^2+(AA^-+BB^--CC^-)Z+AB^-=0\quad\text{at }T=\alpha.       \tag{3}
~~~

After multiplication by $`T^{k-1}`$, the coefficients are integer polynomials of degrees at most $`2k-2`$. If $`d>2k`$, the leading and constant coefficients are nonzero at $`\alpha`$. In particular both roots are finite and nonzero there. A two-block relation gives the simpler linear constraint $`A+BZ=0`$.

We will also use, for $`b`$ equally spaced blocks with stride $`R`$, the direct constraint $`\sum_{j=0}^{b-1}A_j(T)Z^j=0`$ at $`T=\alpha,\ Z=\alpha^R`$. Discard empty outside rows and divide off the initial power of $`Z`$. Each remaining row is ternary of degree below $`k`$, the first and last rows are nonzero, and the $`Z`$-degree is at most $`b-1`$.

## Specializing the branches and bounding their rank

Here is a degree bound for any collection of these constraints. Suppose each bivariate constraint has degrees at most $`H_0`$ in $`T`$ and $`s`$ in $`Z`$, with $`H_0\le2h`$, and nonzero top and bottom coefficients at $`T=\alpha`$. Choose a single place over $`T=\alpha`$ in an algebraic closure of $`\overline{\mathbb Q}(T)`$, fixing the constants. In each equation choose a root $`z_i`$ specializing to the prescribed $`\alpha^{R_i}`$, with $`0\le R_i\le n`$. This is possible simultaneously: the leading and constant coefficients are units at this place, all roots are units, and reducing their linear factorization recovers the full specialized polynomial. The roots chosen are algebraic of degree at most $`s`$ over $`\mathbb Q(T)`$. [Extensions of valuation rings](https://stacks.math.columbia.edu/tag/0ASF)

If $`d>C_s\sqrt{nh}`$, the classes of all these roots have rank at most one modulo nonzero algebraic constants and rational powers of $`T`$. These monomials are taken in the chosen algebraic closure, with constants absorbing choices of roots of unity. To prove the claim, suppose two roots have independent classes. Put $`Q=\lceil\sqrt{n/h}\rceil`$. Among the $`(Q+1)^2`$ labelled sums $`iR_1+jR_2`$, $`0\le i,j\le Q`$, two differ by $`\Delta=uR_1+vR_2`$ with $`|\Delta|\le2n/Q`$, $`|u|,|v|\le Q`$ and $`(u,v)\ne(0,0)`$. Thus

~~~math
                   f=z_1^u z_2^v T^{-\Delta}-1
~~~

is a nonzero function that vanishes at the chosen place. Its norm from $`\mathbb Q(T,z_1,z_2)`$ to $`\mathbb Q(T)`$ has a zero at $`\alpha`$: all conjugates are regular there because all conjugate roots and their inverses are units. The numerator of this nonzero rational norm therefore has degree at least $`d`$.

For the reverse bound, normalize the pole degree of a function on a curve over $`\overline{\mathbb Q}`$ by dividing by the field degree over $`\overline{\mathbb Q}(T)`$. This gives $`T`$ height one and is unchanged upon finite extension. A root of an equation of $`T`$-degree $`H_0`$ has normalized pole degree at most $`H_0`$. Indeed for a nonconstant root $`z`$ on its irreducible plane curve the unnormalized pole degree is $`[\overline{\mathbb Q}(T,z):\overline{\mathbb Q}(z)]`$, the $`T`$-degree of that factor. Constants have pole degree zero. Normalized pole degree is unchanged by inversion, subadditive under multiplication, and unchanged by subtraction of one from a nonconstant function. Hence every conjugate factor in the rational norm has normalized pole degree at most $`(|u|+|v|)H_0+|\Delta|`$. The norm has at most $`s^2`$ factors. Its numerator degree is at most its total pole degree on the projective line, bounded by $`s^2(4Qh+2n/Q)\le10s^2\sqrt{nh}`$. This proves the rank bound, for example with $`C_s=10s^2`$. [Function fields and their nonsingular projective curves](https://stacks.math.columbia.edu/tag/0BXX) · [Degree under finite pullback](https://stacks.math.columbia.edu/tag/0AYZ)

One arithmetic qualification converts function identities into **exact** integer exponent identities. At sufficiently small positive log Mahler measure depending only on $`D`$, a nontorsion unit $`\alpha`$ has no nonzero power of degree at most $`D`$. Indeed if $`K=\mathbb Q(\alpha^t)`$ has that bounded degree, the relative norm of $`\alpha`$ to $`K`$ is a nontorsion unit: its $`t`$th power is $`(\alpha^t)^{[\mathbb Q(\alpha):K]}`$. Its Mahler measure is at most $`M(\alpha)`$ by the triangle inequality on the positive parts of the log moduli over the embeddings. Bounded degree and bounded measure give a finite list of monic integral polynomials by the elementary coefficient bounds, and Kronecker's theorem excludes measure one for nontorsion units.

## One set of integer labels for all quadratic branches

Take the collection (3) at all widths through $`h`$, including linear two-row constraints if desired. Write $`K_0=\overline{\mathbb Q}(T)`$. All squares $`z_i^2`$ belong to a **single** extension $`E_0/K_0`$ of degree at most two. To check this, first omit monomial branches $`z_i=cT^q`$. Their degrees at most two over $`K_0`$ imply $`2q\in\mathbb Z`$, so their squares already belong to $`K_0`$. If all other branches lie in the same quadratic field there is nothing more to show. Otherwise, for any nonrational branch $`z_i`$ choose a nonmonomial branch $`z_j`$ generating a different field. Rank one, with neither class zero, gives $`z_i^a z_j^b=cT^m`$ with integers $`a,b\ne0,m`$ after clearing the monomial exponent. The nontrivial involution of $`K_0(z_i)`$ extends while fixing $`K_0(z_j)`$: distinct quadratic fields intersect in the ground field, and the rational case is immediate. Thus the quotient of its value on $`z_i`$ by $`z_i`$ is a constant $`a`$th root of unity. The involution has order two and fixes constants, so this quotient is $`-1`$. This proves $`z_i^2\in K_0`$. If every nonmonomial branch is rational take $`E_0=K_0`$.

If some branch $`z_0`$ is nonmonomial, there are two places $`v,w`$ of $`E_0`$ such that

~~~math
         a_0=v(T)w(z_0^2)-w(T)v(z_0^2)\ne0.
~~~

Otherwise its divisor would be rationally proportional to that of $`T`$, making a power a monomial times a constant. Use the same two integer-normalized valuations to define $`a_i=v(T)w(z_i^2)-w(T)v(z_i^2)`$ for every branch. For a width-$`k`$ branch, the normalized pole degree of $`z_i`$ is at most $`2k`$, hence the pole degree of its square in $`E_0`$ is at most $`8k`$. Both zero and pole orders are at most this value in magnitude and $`|v(T)|,|w(T)|\le2`$. Therefore $`|a_i|\le32k`$.

Fix also a place over $`T=0`$ in the algebraic closure, and let $`q_i`$ be its order on $`z_i`$ normalized to give $`T`$ order one. Then $`2q_i\in\mathbb Z`$ since the branch degree is at most two. Also $`|q_i|\le2k`$: at least two minimal-order terms in the quadratic equation agree in valuation, and the orders of their nonzero coefficient polynomials differ by at most $`2k`$. By the rank-one assertion and the determinant defining the labels, the divisor of $`z_i^{2a_0}z_0^{-2a_i}`$ is proportional to that of $`T`$. The proportionality factor is $`2(a_0q_i-a_iq_0)\in\mathbb Z`$, by the valuation at zero. Consequently

~~~math
       z_i^{2a_0}z_0^{-2a_i}T^{-2(a_0q_i-a_iq_0)}
                       \quad\text{is constant}.
~~~

This constant has degree at most four over $`\mathbb Q`$ since it belongs to $`\mathbb Q(T,z_i,z_0)`$ of degree at most four over $`\mathbb Q(T)`$. At $`T=\alpha`$ it equals a power of $`\alpha`$. The bounded-degree qualification forces the exponent to vanish. Taking $`E=(R_0-q_0)/a_0`$ gives exactly $`R_i=q_i+a_iE`$, including monomial branches with $`a_i=0`$. If every branch is monomial, the square of each normalized branch gives a constant of degree at most two; the same argument gives $`R_i=q_i`$ and we take $`E=0`$. This proves (2).

## Any fixed number of equally spaced blocks

There is a finite set $`B_b\subset\mathbb Q`$ depending only on $`b\ge2`$ with the following refinement. At the same selected generator, for all sufficiently small rates depending on the fixed $`b`$ and all sufficiently large retained primes, there is one rational $`D_b`$ such that every bad stride $`k\le R\le n/(b-1)`$ for the $`b`$ blocks at $`0,R,\ldots,(b-1)R`$ satisfies

~~~math
                  |R-\lambda D_b|\le k,\qquad \lambda\in B_b.         \tag{4}
~~~

A bad stride means the $`2^{bk}`$ ordinary sums fail to be distinct. Hence there are at most $`|B_b|(2k+1)`$ such strides. The same $`D_b`$ works throughout $`k\le h`$.

Use the direct constraints above with $`s=b-1`$. The leading coefficient of a formal Puiseux root $`z=cT^q(1+\cdots)`$ belongs to a finite set depending only on $`b`$. Indeed the terms of least order in $`\sum A_j(T)Z^j`$ give a nonzero equation of degree at most $`s`$ for $`c`$, with coefficients in $`\{-1,0,1\}`$. The value $`q`$ is a rational of denominator at most $`s`$ and $`|q|\le k`$ by the same minimum-order comparison. If the branch is nonmonomial, write its next term as $`z=cT^q(1+b'T^\lambda+\cdots)`$ for $`\lambda>0`$. Substitute $`Z=cT^q(1+V)`$. For each $`V`$-degree $`l`$, the coefficient of any power of $`T^{1/s!}`$ in the resulting polynomial is of the form $`\sum_{j\le s}\epsilon_j c^j\binom jl`$ with $`\epsilon_j\in\{-1,0,1\}`$: each row can contribute at most one digit at that power. The same least-order argument gives a nonzero polynomial of degree at most $`s`$ for $`b'`$ with coefficients from this finite set. Hence all nonzero first correction coefficients belong to a fixed finite set $`C_b`$. Equivalently these expansions can be taken in a completion of an algebraic function field over $`T=0`$; in characteristic zero an algebraic Puiseux branch has bounded-denominator exponents. [Newton–Puiseux theorem, Theorem 13](https://armj.math.stonybrook.edu/pdf-Springer-final/020-0147.pdf#page=12)

Rank one now gives a particularly small list of slope ratios. For two nonmonomial branches a relation $`z_i^a z_0^{-b}=cT^m`$ with integers $`a,b\ne0,m`$ forces the first positive exponent of their normalized series to agree and $`b'_i/b'_0=b/a\in\mathbb Q`$. Specializing and removing the equal leading valuation gives

~~~math
                   R_i-q_i=(b/a)(R_0-q_0).
~~~

Indeed $`m=aq_i-bq_0`$ and the constant has degree at most $`s^2`$ over $`\mathbb Q`$, so the bounded-degree qualification applies. For a monomial branch first clear its denominator in $`q_i`$; its associated constant has degree at most $`s`$, giving $`R_i=q_i`$. Thus one may take $`B_b=\{0\}\cup((C_b/C_b)\cap\mathbb Q)`$ and $`D_b=R_0-q_0`$, or $`D_b=0`$ in the wholly monomial case. No effective bound uniform in $`b`$ is claimed.

## Selecting the generator and counting the placements

For clarity, the single set of primes can serve every fixed $`b`$. On $`X=2^{n-1}<p<2X`$ use the catalogue of monic irreducible nontorsion unit polynomials of degree at most $`n`$ and log Mahler measure at most one, of size $`\exp(O(n/\log n))`$. Delete prime divisors of all nonzero resultants with every three-block test above and every equally spaced test using at most $`\max(3,\lfloor\log\log n\rfloor)`$ blocks, at widths through $`h`$ and starts through $`n`$. Padding to width $`h`$ bounds the test count by $`n^{O(1)}3^{h\max(3,\lfloor\log\log n\rfloor)}=\exp(o(n))`$. The norm logarithms are polynomial in $`n`$. Thus the deleted primes have relative density zero. At remaining primes each block test vanishes at a marked root exactly when it vanishes at its native source. [Catalogue bound and sparse transfer](two-intervals-contain-the-exceptional-lags-between-disjoint-binary-blocks.md#transferring-just-the-block-tests-and-preserving-the-order)

Use the same-order root extraction from the two-block result, with its target degree replaced by $`\lceil 100(\log\log n)\sqrt{nh}\rceil`$. If the original marked degree exceeds this threshold retain the generator. Otherwise take successive roots in the prime field at a prime $`\ell\le\log\log n`$ with $`\ell\nmid p-1`$ until the first crossing. The resulting degree is at most $`\ell`$ times the threshold there. The log measure never increases and starts at most $`g(x)+Ce^{-c/g(x)}`$. Smyth's nonreciprocal bound therefore ensures reciprocity for small $`g(x)`$. The new generator belongs to the same order and (1) follows from the native support upper bound $`(Cn)^d M^{n-1}`$ at the crossing. The threshold exceeds $`10s^2\sqrt{nh}`$ eventually for every fixed $`s`$. The error in (1) is smaller in order than the eligible lower bound $`g(x)\gg(\log\log n/\log n)^3`$ at vanishing rates. The degree and two-row transfer also give the two-interval statement at this same generator. [Degree crossing and support estimate](two-intervals-contain-the-exceptional-lags-between-disjoint-binary-blocks.md#transferring-just-the-block-tests-and-preserving-the-order) · [Reciprocity at the small-measure cutoff](the-ordinary-subset-sum-determinant-at-a-reducing-prime.md#an-exponential-count-outside-a-short-list-at-every-prime)

A pair distance outside (2) excludes any collision changing all three words. Either of the two other pairs could still collide on its own. For each fixed start the absolute distance to a partner then lies within $`k-1`$ of one of two centers, excluding at most $`4(2k-1)`$ partner locations. For two starts there are at most $`16k`$ such locations. For uniformly random starts, overlaps and two-row collisions thus have probability $`O(k/n)`$. A genuine collision requires both distances from the first start to belong to (2). Conditional on that first start, the other two starts are independent and each passes this test with probability $`O(k^2/n)`$. This proves the stated probability. Finally if every generator has too many distances at some tested width, the existence of the representative just proved excludes any sufficiently slow generator in that subgroup.

These estimates prove complete coverage on most three-block placements of width $`o(\sqrt n)`$, and on most equal-stride placements at each fixed block count and width $`o(n)`$ in the tested range. They do not establish exponential growth of the full $`n`$-site sumset.
