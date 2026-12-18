# Few products of rational images of ordinary subset sums

At a prime $`p`$, put $`n=\lceil\log_2p\rceil`$. For $`x\in\mathbb F_p^\times`$ of order at least $`n`$ write

~~~math
 S_m(x)=\left\{\sum_{i=0}^{m-1}a_ix^i:a_i\in\{0,1\}\right\},
 \quad Y_m=|S_m(x)|,\quad Y=Y_n,\quad g=(\ln Y)/n .
~~~

Write $`V^{(s)}`$ for all products of exactly $`s`$ members of $`V`$, allowing repetition. Fix an integer $`e\ge1`$ and $`0<\eta\le1`$. There is a constant $`c=c(e,\eta)>0`$ with the following properties.

**Full width.** Fix an integer $`s\ge2`$ and $`\epsilon>0`$. For some $`\delta=\delta(e,s,\epsilon)>0`$, all but $`O_{e,s,\eta,\epsilon}(X^\epsilon)`$ primes up to $`X`$ have this property. Whenever $`Y\le p^\delta`$, every $`D\subseteq S_n(x)`$ with $`|D|\ge Y^\eta`$, and every nonconstant rational function $`f`$ over the prime field of degree at most $`e`$ with no zero or pole on $`D`$, satisfy

~~~math
              |f(D)^{(s)}|\ \ge\ \frac{|D|}{2e}\,
                         Y^{c\lfloor\log_2 s\rfloor}.                    \tag{1}
~~~

**All-prime range.** Along any sequence with $`g\to0`$, take any widths $`m\to\infty`$ with $`m\le n`$ and

~~~math
                      \ln(2m)\le c_{e,s}\,\frac{\ln(1/g)}{g}             \tag{2}
~~~

for a sufficiently small $`c_{e,s}>0`$. Eventually (1) holds with $`S_m,Y_m`$ in place of $`S_n,Y`$, uniformly over the indicated $`D,f`$. This includes the entire original width if $`g\ln(2n)/\ln(1/g)\to0`$.

Already $`s=2`$ forces a multiplicative doubling ratio growing as a positive power of $`Y`$. More generally, for any prescribed $`b>0`$, one fixed number of factors suffices to exceed $`Y^b`$ in the small-support range. An observation $`|f(D)^{(s)}|\le Y^b`$ then certifies exponential ordinary growth outside the indicated exceptional primes. The coefficients of the rational function can be chosen after seeing the prime and all the endpoints. Earlier projective tests give stronger output exponents under a more restrictive energy assumption. [Projective energy bounds](../2026-12-15/multiplicative-energy-of-subfamilies-of-cyclic-subset-sums-in-projective-coordinates.md) · [Finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363)

This applies to actual blocks with their other bits fixed. A block of $`m=\lceil n/k\rceil`$ consecutive positions has at least $`Y^{1/k}`$ distinct values, since splitting the whole word into at most $`k`$ blocks gives $`Y\le Y_m^k`$. Fixing every bit outside the chosen block translates its scaled support inside $`S_n(x)`$. Removing up to $`2e`$ zeros and poles leaves at least $`Y^{1/(2k)}`$ endpoints for large primes. Thus for each fixed $`k`$ the product growth in (1) holds for every such block without a separate hypothesis on its occupancy.

## Additive sums of preimages of a finite-rank group

Let $`D`$ be a finite subset of $`\mathbb C`$. Suppose the map has no zero or pole on it and the values $`f(D)`$ lie in a coset of a multiplicative group of rank at most $`r`$, with $`f`$ nonconstant of degree at most $`e`$. For fixed $`h\ge2`$ the additive sumset satisfies

~~~math
                     |hD|\ge |D|^h\exp[-C_{e,h}(r+1)].                 \tag{3}
~~~

Adjoin the coset representative, increasing the rank by at most one. Discard the at most $`e`$ points where $`f(a)=f(\infty)`$. Bounded $`|D|\le2e`$ is immediate. For the remaining points we bound the number of additive collisions on $`N=2h`$ inputs and use Cauchy–Schwarz.

Write $`f=P/Q`$ in reduced form. At targets $`y_i\ne f(\infty)`$ every root $`z_i`$ of $`P(z_i)-y_iQ(z_i)=0`$ is finite. Take the product of $`\sum_i\sigma_i z_i`$, with $`h`$ signs of each kind, over all choices of roots with multiplicities. This product is symmetric separately in each root list. Clearing powers of the leading coefficients gives a polynomial $`F(y_1,\ldots,y_N)`$ of bounded degree in terms of $`e,N`$: the product has bounded total degree in the roots and each elementary symmetric function has a linear numerator and denominator in $`y_i`$. The polynomial is nonzero, since for fixed generic first $`N-1`$ targets only finitely many last targets allow a collision. Away from the excluded leading-coefficient loci, its zero set is exactly the locus admitting a choice of roots with zero signed sum.

At a zero in the product of $`N`$ copies of the group, partition the terms of $`F`$ into minimal vanishing blocks and normalize each block by one term. The unit equation theorem leaves at most $`\exp(C_{e,h}(r+1))`$ combined choices for the monomial ratios, including all partitions. Each choice gives binomial equations with bounded exponents. Smith normal form splits their solution set in the complex torus into boundedly many translates of connected subtori, since only finitely many bounded exponent matrices occur. Each translate lies in $`F=0`$ by the block equations. Drop translates with no surviving tuple. [Evertse, Schlickewei and Schmidt](https://annals.math.princeton.edu/2002/155-3/p04) · [Quantitative scalar form, Lemma 3.2](https://arxiv.org/pdf/2308.04191#page=8)

Parametrize a translate by $`y_i=c_i t^{v_i}`$, where the exponent vectors in $`\mathbb Z^a`$ span a space of dimension $`a`$. Generically none of these coordinates equals $`f(\infty)`$, as witnessed by the surviving tuple. Over the algebraic closure of the function field, the product defining $`F`$ is zero. Thus roots $`z_i`$ exist with $`\sum_i\sigma_i z_i=0`$. A nonzero $`v_i`$ cannot be the only coordinate direction on its rational line. Indeed for every other nonzero line choose an integer vector perpendicular to it and nonperpendicular to $`v_i`$. Apply the associated commuting Euler derivations $`\sum_j b_jt_j\partial_{t_j}`$ in succession, and one extra derivation nonzero on $`v_i`$ to kill constants. Each $`z_j`$ is algebraic over the field of its own monomial. A derivation killing that monomial kills $`z_j`$ by separability. The remaining term is a nonzero constant times a positive power of $`u\,d/du`$ applied to a nonconstant function algebraic over $`\mathbb C(u)`$, for $`u=t^{v_i}`$. This term is nonzero because a nonconstant Puiseux expansion at zero contains some nonzero exponent, which survives all the derivatives. This contradicts the signed sum identity.

Consequently the number of nonzero directions up to proportionality is at most $`h`$, and $`a\le h`$. Some $`a`$ coordinate characters have independent exponents. Projection onto those coordinates has finite fibers of size equal to their lattice index. The size is bounded in terms of $`e,h`$ because the connected subtori come from finitely many exponent matrices. Each translate therefore contributes $`O_{e,h}(|D|^h)`$ target tuples, and each target tuple has at most $`e^N`$ input tuples. The collision bound and (3) follow.

## Multiplying the images of a binary support

Let $`A`$ be a complex binary subset-sum set with $`|A|\le Y^2`$, and let $`D_0\subset A`$ have at least $`Y^\eta/2`$ elements where $`f`$ is finite and nonzero. Every sum of $`h`$ ordinary words has digits in $`[0,h]`$. Reading each digit in binary gives

~~~math
                  |hA|\le |A|^{\lceil\log_2(h+1)\rceil}
                       \le Y^{2\lceil\log_2(h+1)\rceil}.                  \tag{4}
~~~

Put $`V=f(D_0)`$. For every $`k\ge1`$ we show $`|V^{(2k)}|/|V^{(k)}|\ge Y^c`$ for all sufficiently large $`Y`$. Neither $`c`$ nor the size threshold depends on $`k`$.

Write $`W=V^{(k)}`$, $`K=|WW|/|W|`$. A subset $`W_0\subset W`$ of size at least $`|W|/(2K)^C`$ lies in a multiplicative group of rank at most $`C\ln(2K)`$ for an absolute $`C`$. Indeed the finitely generated subgroup spanned by $`W`$ is a product of a free abelian group and a finite cyclic torsion group. Lift the cyclic coordinate to consecutive integer representatives. The lifted set in a free abelian group has doubling at most $`2K`$, since there are at most two lifts of each pair product. Weak polynomial Freiman–Ruzsa gives the stated subset in affine dimension $`O(\ln(2K))`$. The generated group adds at most one to its rank, and mapping it back preserves this rank bound. [Gowers, Green, Manners and Tao, Theorem 1.3](https://arxiv.org/pdf/2311.05762#page=2)

A maximal disjoint family of translates $`wW_0`$, $`w\in W`$, has size at most $`K|W|/|W_0|`$. Their representatives multiplied by $`W_0/W_0`$ cover $`W`$. Since $`W`$ contains a multiplicative translate of $`V`$, some coset of the same rank-bounded group contains the images of at least $`|D_0|/(2K)^{C+1}`$ inputs. Equations (3) and (4) give

~~~math
           Y^{2\lceil\log_2(h+1)\rceil}\ge Y^{\eta h}(2K)^{-C'_{e,h}}.
~~~

Choose $`h`$ with $`\eta h>2\lceil\log_2(h+1)\rceil`$. This forces $`K\ge Y^c`$ for large $`Y`$ and a suitable $`c(e,\eta)>0`$. Iterating at powers of two and multiplying by a fixed nonzero entry for extra factors gives $`|V^{(s)}|\ge |V|Y^{c\lfloor\log_2s\rfloor}`$. This rank argument is related to the proof of many sums or many products over the reals. Here (4) determines which alternative must occur, and (3) allows a rational function with several inverse branches. [Mudgal, §6](https://arxiv.org/pdf/2308.04191#page=14)

## Transferring a rational function chosen at the prime

At sufficiently small $`g`$ the all-prime inverse theorem gives a marked nontorsion algebraic unit $`\alpha`$ reducing to $`x`$, with degree $`d\le n`$ and log Mahler measure $`H=O(g)`$. It satisfies $`d/n\ll g/\ln(1/g)`$ and $`|S_n(\alpha)|\le Y^2`$. On a dyad $`Q_0<p<2Q_0`$ with $`Q_0`$ a power of two, the possible minimal polynomials come from a list of size $`Q_0^{o(1)}`$ under a sufficiently small fixed cap on $`g`$. Conjugate choices give the same bounds on absolute norms. [All-prime inverse and support transfer](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Bounded-measure catalogue](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

Choose one native word above each residue in $`D`$, using the same bits. Distinct residues give distinct native values. On an unknown characteristic-zero rational map impose every modular equality between two $`s`$-fold products of its values. For $`b=\deg f`$, use as variables the coefficients of two binary homogeneous forms $`P,Q`$ of degree $`b`$, together with $`z`$. Include the equation $`1-z\,\mathrm{Res}(P,Q)=0`$ to ensure that the forms give a map of degree $`b`$. Each product equality clears to a polynomial with algebraic-integer coefficients by cross multiplication, using its $`2s`$ native inputs in affine coordinates. The degree in the unknowns is bounded only in terms of $`e,s`$. At the marked prime the observed $`f`$ gives a common solution.

If the system has no solution over the algebraic closure of $`\mathbb Q(\alpha)`$, the effective Nullstellensatz bounds its certificate degree in terms of $`e,s`$ alone, since both the number of variables and the maximum input degree are bounded. Equating monomial coefficients gives a consistent linear system with at most $`R_{e,s}`$ rows. Consistency descends to $`\mathbb Q(\alpha)`$ by equality of ranks. Choose a basis of columns and an invertible square minor on them. Cramer's rule expresses its nonzero determinant as an algebraic-integer polynomial combination of the original equations, including the equations for rows outside the minor by consistency. Hence the determinant vanishes at the marked prime. It involves at most $`2sR_{e,s}`$ native endpoint labels, because each column uses one input polynomial. Its entries and the determinant itself are given by finitely many integral polynomial templates of bounded degree and coefficient norm depending only on $`e,s`$. [Effective Nullstellensatz, Jelonek, Theorem 1.1](https://doi.org/10.1007/s00222-004-0434-8)

At width $`m`$, every such nonzero determinant has absolute norm whose logarithm is at most $`C_{e,s}(d\ln(2m)+mH)`$. Indeed a binary word at a conjugate $`u`$ has absolute value at most $`m\max(1,|u|)^{m-1}`$. Substitute in each fixed template and multiply the bounds over the conjugates. At full width use each catalogue entry with at most $`(2Q_0)^{2\delta}`$ native endpoints. These include the required source when $`Y\le p^\delta`$. Deleting prime divisors of all the possible nonzero determinants costs at most $`Q_0^{4sR_{e,s}\delta+o(1)}`$ primes per dyad by the norm bound. Choose $`\delta`$ small enough for the inverse theorem and so that $`4sR_{e,s}\delta<\epsilon/2`$. Dyadic summation gives the stated exception. In the all-prime range (2) makes the log norm strictly smaller than $`\ln p`$ for small enough $`c_{e,s}`$ and $`g`$, so no deletion is needed. The same norm bound on simple differences at that width gives $`|S_m(\alpha)|=Y_m`$: no nonzero native difference can vanish at the marked prime.

In both ranges the system admits a characteristic-zero solution. Discard the at most $`2e`$ zeros and poles of the resulting map on the chosen native inputs. For sufficiently large widths at least $`|D|/2`$ inputs remain, since $`Y_m\ge m`$. Every modular product equality among their tuples holds natively. Thus the modular product set is at least as large as the native one. The native binary support has size at most $`Y^2`$ at full width or $`Y_m`$ at the shorter width, and the surviving image has size at least $`|D|/(2e)`$ by the degree bound. The complex estimate proves (1) in both cases.

The original question asks for exponential growth of the additive binary support itself. The theorem forces large product sets from any hypothetical small support. Proving that each remaining multiplier supplies a rational image with sufficiently few products would require a further arithmetic argument.
