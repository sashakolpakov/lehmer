# One rotated gcd pattern remains after removing finitely many signed factors

Take a reciprocal, monic, irreducible nontorsion unit polynomial $P$ dividing a nonzero integer polynomial with coefficients equal to zero, one or minus one. Write $P(X)=Q(X^h)$ with $h$ maximal. Among the roots of $Q$, collect two roots in the same class if their quotient is a root of unity. Multiply the roots in each class. Denote the polynomial on the resulting $n$ products by $B$.

**There is a finite set of possible polynomials $Q$ for which the roots of $B$ have any repeated ratio beyond those forced by equality and inversion.** An absolute positive fraction of the original power positions has distinct subset sums for every marked input in this exceptional set, at all widths and for every substitution exponent $h$. This is a finiteness theorem. Its proof does not enumerate the exceptional polynomials or evaluate their minimum percentage.

Every other reciprocal marked input has exactly the following pattern. Here $t_v$ is the degree of the gcd of $B(X)$ and $B(vX)$, and $n$ is the degree after the two normalization steps.

| Rotation | Number of values | Gcd degree |
| --- | ---: | ---: |
| $v=1$ | $1$ | $n$ |
| $v=z^2$ for a root $z$ | $n$ | $1$ |
| Ratio of distinct, noninverse roots | $n(n-2)/2$ | $2$ |
| Other nonzero scalar | all remaining values | $0$ |

The table describes one family in every even degree, and is tested by a single polynomial gcd below. All Salem polynomials have this pattern. The uniform positive fraction within this family remains open. Nonreciprocal unit marks already have a uniform positive fraction by Smyth's theorem and extraction. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Selection at the original width](reciprocal-marked-factors-force-the-shape-of-a-rank-one-test.md#the-original-prime-input-at-every-eligible-multiplier)

## The degree relevant to a signed relation

Put $D=\deg Q$, let $t$ be the size of each root class, and write $H=\ln M(P)=\ln M(Q)$. The classes all have the same size by Galois transitivity. The product in each class differs from the $`t`$th power of any of its members by a root of unity. Distinct classes give products with nontorsion quotient, so the products have one Galois orbit of size $n=D/t$. They are algebraic units, inversion permutes them, and $B$ is their reciprocal monic minimal polynomial. All roots in one class have the same modulus. Thus $\ln M(B)=H$.

If $P$ divides a signed polynomial $F$, decompose $F$ and $F/P$ by exponents modulo $h$. On each residue class the first polynomial equals $Q$ times the second in the variable $Y=X^h$. A nonempty class gives a signed polynomial vanishing on $Q$, regardless of the size of $h$.

These facts give the absolute bound
```math
                         H\ll \ln(2n).                                \tag{1}
```
Indeed for a signed multiple of $Q$, trim its initial zero coefficients and apply Jensen's formula on the circle of radius $\rho$, with $\rho^2=D/(D+1)$. The sum of the contributions of its roots inside that circle is at least $H+D\ln\rho$, since the root contributions from the contracting conjugates at radius one sum to $H$. The sum is at most $-\tfrac12\ln(1-\rho^2)$ by the coefficient square sum. Hence $2H\le 1+\ln(D+1)$. [Radial Jensen bound](../2026-12-12/a-dissociated-product-of-two-conjugate-slow-multipliers.md#from-mahler-measure-to-exact-binary-support)

For the other inequality, take a root $\gamma$ of $Q$. Choose $m$ divisible by the orders of the torsion quotients of its conjugates. Then $K=\mathbb Q(\gamma^m)$ has degree $n$, and the product of its own class is $\beta=N_{\mathbb Q(\gamma)/K}(\gamma)=\zeta\gamma^t$ for a root of unity $\zeta$. Over $F_0=K(\zeta,\mu_t)$ all roots of $X^t-\gamma^t$ lie in $F_0(\gamma)$. The Galois orbit over $F_0$ is $\gamma\mu_q$ for an integer $q\mid t$, by the embedding of this Galois group into $\mu_t$. Conjugating the orbit shows that every conjugate of $\gamma$ comes with all its $\mu_q$ rotations. This would make $Q$ a polynomial in $X^q$, so maximality of $h$ gives $q=1$. Hence the relative degree of $\gamma$ over the cyclotomic field $\mathbb Q(\zeta,\mu_t)$ is at most $n$. The relative height lower bound of Amoroso and Zannier gives $h_{\rm Weil}(\gamma)\gg 1/[n(\ln(2n))^{13}]$. Since $H=nt h_{\rm Weil}(\gamma)$, we have $t\ll H(\ln(2n))^{13}$. Substituting $D=nt$ in the Jensen bound and using $\ln^+H\le H$ proves (1). [Amoroso and Zannier, Theorem 1.1](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/) · [Degree after removing the power substitution](../2026-12-13/multiplicative-coincidences-among-residue-roots-force-binary-growth.md#removing-all-restrictions-on-torsion-ratios)

## A single extra equality forces bounded degree

Use additive notation for the conjugates of a root of $B$ in the multiplicative group modulo torsion. They form a set $S$ of $n$ distinct vectors in a real vector space with a common Euclidean norm. For example average any inner product on their realified lattice over the finite splitting group. Inversion is negation. The midpoint of two distinct points on this sphere lies strictly inside, so $S$ has no three-term arithmetic progression of distinct points. Its ordered additive energy satisfies
```math
          E(S)\le C n^3\exp[-c(\ln(2n))^{1/9}].                     \tag{2}
```
This follows by the polynomial Balog–Szemerédi–Gowers theorem, Ruzsa's modeling lemma and the Bloom–Sisask progression bound. The proof first models a large small-doubling subset inside an interval with density polynomial in $E(S)/n^3$. The progression bound then gives (2). [Full energy deduction](../2026-12-12/bounded-mahler-measure-in-short-multiplicative-relations.md#energy-of-a-set-on-a-sphere) · [Bloom and Sisask, Theorem 1](https://arxiv.org/abs/2309.02353)

Suppose two distinct unordered pairs of roots give the same product, other than two inverse pairs. In $S$ write their vectors as $m+u,m-u$ and $m+v,m-v$. Then $m$ is nonzero. Indeed a zero center would make the two products torsion, and a root with torsion product with $z$ must equal $z^{-1}$ by the distinctness of the torsion classes. The common norm implies $m\perp u,v$ and $`\|u\|=\|v\|`$. A zero half-diagonal or $u=\pm v$ would identify the two unordered pairs. Hence $m,u,v$ are linearly independent, and the first three roots are multiplicatively independent.

Their ordered Galois orbit has size $N$ equal to the degree of their joint field. Each image of the triple extends to an ordered additive quadruple in $S$ using the fourth root. As the roots have distinct vectors, $N\le E(S)$. The product-of-heights theorem in dimension three gives
```math
 \left(\frac{H}{n}\right)^3
       \ge \frac{c_3}{N(\ln(3N))^{A_3}} .
```
Consequently $H\gg \exp[c'(\ln(2n))^{1/9}]/(\ln(3n))^{A_3/3}$. This eventually exceeds any fixed multiple of $\ln(2n)$, contradicting (1). Thus $n$ is absolutely bounded. Now (1) bounds $H$, and $t\ll H(\ln(2n))^{13}$ bounds $D$. The coefficients of $Q$ satisfy $|[X^j]Q|\le\binom Dj e^H$, so there are only finitely many such $Q$. [Amoroso and David, Theorem 1.6](https://doi.org/10.1515/crll.1999.058) · [Tuple bound with general integral exponents](../2026-12-12/bounded-mahler-measure-in-short-multiplicative-relations.md#counting-conjugate-tuples)

The octic example below shows the exceptional set is nonempty. Its least $`H_*>0`$ is positive by Kronecker's theorem. Every original marked list in it retains a fraction at least $`0.67/\lceil\ln(23)/(2H_*)\rceil`$ by signed-support extraction, since the outer substitution preserves the measure. Taking a minimum with a uniform bound on the remaining table would therefore settle the full finite-group problem. [Extraction and transfer](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## One gcd at the input prime

Use the ratio polynomial $L(Y)=\prod_{z,w}(Y-z/w)$ of $B$, with ordered pairs of roots. The diagonal gives $(Y-1)^n$. Inverse pairs give $U(Y)=\prod_z(Y-z^2)$, whose roots are distinct. No mixed pair has the same ratio as an inverse pair, as a difference of two vectors of common norm can equal twice another vector only at antipodal endpoints. Every remaining representation $z/w$ comes with the distinct representation $w^{-1}/z^{-1}$. Hence
```math
                  L(Y)=(Y-1)^n U(Y) R(Y)^2
```
for a monic integer polynomial $R$, obtained by taking one factor for each such two-element orbit. The displayed table is equivalent to $\gcd(R,R')=1$. Any repeated root corresponds to an extra equality in the rectangle proof, by replacing $w$ by $w^{-1}$. Equivalently the sum of squared gcd degrees is exactly $3n(n-1)$ in the table and strictly greater outside it.

For an original prime $p$, width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor\ge20$, the same gcd test works over $\mathbb F_p$. Indeed $n\le\deg P<a$ and $H\le\tfrac12\ln a$. The squarefree part of $L$ has degree at most $n^2$ and logarithmic measure at most $2nH$. The log of the absolute value of its discriminant is at most $2n^2\ln n+4n^3H<\ln p$, so all ratio values remain distinct upon reduction. Also $p>n^2$, so the derivative test preserves multiplicities. Computing $B$ uses the characteristic-zero torsion classes of $Q$; torsion in the residue field alone cannot define these classes. [Discriminant bound at the original prime](the-sum-of-squared-rotated-gcds-at-the-original-prime.md#why-the-original-prime-preserves-every-ratio-multiplicity)

For Salem roots choose one root of each inverse pair. In any relation up to torsion send the selected member of a given pair to the exterior real root or its inverse. Every other selected root then has modulus one. Absolute values force that pair's exponent to vanish, and repeating the argument proves independence. Thus all Salem factors lie in the squarefree case. The openness concerns a positive lower bound independent of degree on this one pattern. [Salem ratio calculation and an unbounded-degree family with half the positions retained](the-sum-of-squared-rotated-gcds-at-the-original-prime.md#from-rank-to-a-fraction-at-all-widths)

The same finiteness argument goes beyond pair ratios. Fix $s\ge3$. If at most $s$ distinct inverse-pair labels carry any multiplicative dependence modulo torsion, pass to a minimal dependence of length $k\le s$. Distinct lines force $k\ge3$. The tuple bound cited above gives $H^{k-1}\gg_k\exp[c_k(\ln(2n))^{1/9}]/(\ln(3n))^{C_k}$, since the normalized entries are conjugates of the same degree. Again (1) bounds $n$ and leaves only finitely many $Q$, even with unbounded coefficients in the relation. This supplies a uniform percentage on every such exception for each fixed $s$. The inverse-pair table itself uses only the four-root test.

## A one-third bound within the remaining pattern

Here is a positive bound for part of the squarefree case. At the original prime of width $a\ge20$, suppose some integer $T\ge1$ satisfies
```math
    \deg\gcd(\bar B(Y),Y^T-1)\ge3,\qquad
    2n\lfloor\sqrt T\rfloor\le\ln p-n^2\ln2.                      \tag{3}
```
Then at least **one third of the original positions** have distinct sums. The same conclusion holds outside that pattern too. The first threshold is an absolute count of three roots, even if their fraction of the degree tends to zero.

The roots of $B$ stay distinct modulo $p$. Among three there are two from different inverse pairs. Their characteristic-zero lifts $u,v$ are multiplicatively independent: a dependence modulo torsion would have exponents equal in absolute value by equality of the positive heights. This would identify $u$ with $v$ or $v^{-1}$ up to torsion, which the normalization excludes. Write $b=\lfloor\sqrt T\rfloor$. The $(b+1)^2>T$ values $u^iv^j$ for $0\le i,j\le b$ reduce into the same cyclic group of at most $T$ elements. Two coincide there, giving a unit $w=u^k v^l\ne1$ congruent to one, with $|k|,|l|\le b$. Its field degree is at most $n^2$, and its height is at most $2bH/n$. Its nonzero integral norm at $1-w$ is divisible by $p$. Consequently
```math
             \ln p\le n^2\ln2+2bnH.
```
By (3) this forces $H\ge1$. The signed-support extraction bound gives a fraction at least $0.67/\lceil\ln(23)/2\rceil=0.335>1/3$. The hypothesis is testable from $B$ modulo the given $p$ without lifting the individual roots. Whether one can obtain a uniform percentage for all inputs in the squarefree case, including those without (3), remains open. [Higher-rank subgroup bounds](the-only-rotated-gcd-profile-left-at-small-measure.md)

## An exceptional signed input with an explicit fraction

Take the irreducible reciprocal polynomial
```math
          Q=X^8+X^7-X^6-X^5+X^4-X^3-X^2+X+1 .
```
Its ratio polynomial has irreducible factors of degrees $1,6,8,12$, with multiplicities $8,4,1,2$ respectively. Only $Y-1$ is cyclotomic, so $B=Q$. In particular the degree-six factor gives six genuine rotations of gcd degree four. The degree-twelve factor has opposite signs at $8/5$ and $2$. Some positive ratio therefore exceeds $8/5$. By reciprocity every ratio is a product of two conjugates, so the largest conjugate modulus $r$ satisfies $r^2>8/5$, whence $r^3>2$.

Every third power now has distinct subset sums. At that conjugate the largest term in any nonzero signed relation on these positions would exceed the sum of the absolute values of all earlier terms. This gives at least one position in three at every marked width. The same fraction works for each irreducible substitution $Q(X^h)$: if $\alpha$ is a root then $1,\alpha,\ldots,\alpha^{h-1}$ are independent over $\mathbb Q(\alpha^h)$ by the field degree. One can take every third position within each residue class modulo $h$.

For a concrete input let $x=2^{70}+90$ and $p=Q(x)$. Here $p$ is prime, $\lceil\log_2 p\rceil=561$, the order exceeds 560 and the width is nine. Exactly eight of the nine sites can be retained. A signed relation $F$ on these sites gives an integer $F(x)$ divisible by $p$. Since $|F(x)|\le\sum_{j=0}^8x^j<2p$ and balanced digits of magnitude at most one give unique words in this base, the only nonzero signed relations are $Q$ and $-Q$. Both use every site.

The following PARI/GP commands check the factorization data, the rational sign test, primality and the order test.

```gp
P=x^8+x^7-x^6-x^5+x^4-x^3-x^2+x+1;
if (!polisirreducible(P),error("irreducibility"));
A=factor(polresultant(P,subst(P,x,y*x),x));
if (vector(4,i,[poldegree(A[i,1],y),A[i,2]])!=[[1,8],[6,4],[8,1],[12,2]],error("ratio profile"));
if (vector(4,i,poliscyclo(A[i,1]))!=[1,0,0,0],error("torsion"));
v=Mod(y,A[2,1]);
if (poldegree(gcd(P,subst(P,x,v*x)),x)!=4,error("rotation"));
if (subst(A[4,1],y,8/5)*subst(A[4,1],y,2)>=0,error("real ratio"));
w=2^70+90; p=subst(P,x,w);
if (!isprime(p)||logint(p,2)+1!=561,error("input"));
if (sum(j=1,560,Mod(w,p)^j==1),error("order"));
```
