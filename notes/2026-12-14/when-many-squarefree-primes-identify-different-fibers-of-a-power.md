# When many squarefree primes identify different fibers of a power

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d$ and put $H=\ln M(P)$. Fix a stride $s\ge1$ and a trial degree $1\le k<[\mathbb Q(\alpha^s):\mathbb Q]$. At every prime $\ell$ where $\bar P$ is squarefree, count how many of its distinct geometric roots $z$ satisfy $z^s=w$. Write this count as $m_{\ell,w}$. The image values may lie in extensions of arbitrary degree and may have arbitrary multiplicative orders.

Define the finite sum
```math
 \Gamma_{k,s}=
 \sum_{\ell\, :\, \bar P\ {\rm squarefree}} (\ln\ell)
 \sum_w\left(\frac{m_{\ell,w}}{d}-\frac1{k+1}\right)_+ .
```
Then
```math
 \frac{sk}{d}H\ \ge\ \Gamma_{k,s}-\frac12\ln(k+1).                 \tag{1}
```
Any subset of primes gives the same inequality with the restricted sum. A surplus of $c>0$ when $sk\le Ad$ therefore proves $H\ge c/A$. At a marked prime prefix of width $a$, it certifies at least $2a/(5\lceil A\ln(3)/c\rceil)$ original positions with distinct binary sums. No single fiber need contain a positive fraction of the roots. Contributions from different primes can come from entirely different values of $w$. [Original-position selection and transfer](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

## Computing the entire sum from integer polynomials

Put $Q=\minpoly(\alpha^s)$, $n=\deg Q$, and $h=d/n$. The polynomial on the $`s`$th powers of all $d$ conjugates, counted with multiplicity, is $Q^h$. Compute it as a resultant or as the characteristic polynomial of the $`s`$th power of the companion matrix. At a squarefree prime for $P$, the multiplicity of each $w$ in $\overline{Q^h}$ is exactly $m_{\ell,w}$. At every prime coprime to the discriminant of $Q$, each power fiber therefore has $h$ roots. Since $k+1\le n$, these primes contribute zero. It suffices to factor the discriminant of $Q$ and discard the primes dividing the discriminant of $P$. For each remaining prime, a monic irreducible factor of degree $u$ and multiplicity $v$ in $\bar Q$ contributes $u(v/n-1/(k+1))_+\ln\ell$. Partial factorizations already give valid lower bounds.

## Proof by one simultaneous approximation

For each contributing prime prescribe the monic squarefree polynomial $G_\ell(Y)$ on all the $w$ with $m_{\ell,w}>d/(k+1)$. Its coefficients lie in $\mathbb F_\ell$ because the choice respects Frobenius. Its degree $t_\ell$ is at most $k$, as the sum of all fiber counts is $d$. Write $g_\ell$ for the sum of the selected counts. By squarefreeness, $g_\ell=\deg\gcd(\bar P,G_\ell(X^s))$.

In the integer lattice of polynomial coefficients of degree at most $k$, require $G_\ell\mid\bar W$ at all these primes. Its index is $I=\prod_\ell\ell^{t_\ell}$ by division with remainder and the Chinese remainder theorem. The evaluation norm on the vector of conjugates $z_i$ of $\alpha$ is
```math
    \|W\|^2=\frac1d\sum_i\frac{|W(z_i^s)|^2}{\max(1,|z_i|)^{2sk}} .
```
Its real Gram matrix is positive definite by the power-degree hypothesis and has determinant at most one by the column norms. Minkowski's convex body theorem supplies a nonzero admissible $W$ with $`\|W\|\le\sqrt{k+1} I^{1/(k+1)}`$, since the Euclidean ball of radius $\sqrt{k+1}$ contains the unit cube of side two. The algebraic integer $W(\alpha^s)$ is nonzero. Multiplication on the integral power basis has nullity at least $g_\ell$ modulo each prime, so its absolute norm is divisible by $\prod_\ell\ell^{g_\ell}$. The quadratic-mean bound on the same norm is $`e^{skH}\|W\|^d`$. Taking logarithms proves (1) since $g_\ell/d-t_\ell/(k+1)$ is exactly the displayed local excess. [Single-prime lattice proof with multiplicities](how-spread-out-the-residue-roots-of-a-small-measure-unit-must-be.md#an-integer-norm-estimate-at-an-arbitrary-frobenius-stride)

There is also a test in which the individual primes choose different strides. Suppose every power through $S$ has degree greater than $k$. Choose any finite set of squarefree primes for $P$ and an integer $h_\ell\le S$ for each. Let $u_\ell$ be the local excess without the logarithm at stride $h_\ell$. Then
```math
     \frac{k(S+1)}{2d}H\ \ge
       \sum_\ell\frac{\lfloor S/h_\ell\rfloor}{S}u_\ell\ln\ell
                -\frac12\ln(k+1) .
```
Indeed the excess cannot decrease at multiples of the chosen stride. Merging two fibers of sizes $a,b$ can only increase the sum of the positive parts above a given threshold. Average (1) over the strides $1,\ldots,S$, retaining every specified prime at all multiples of its own stride.

## Counting all depths at a prime

The same inequality reads the full depths of the collisions. At each prime where $\bar P$ is squarefree, all $d$ roots $z_i$ have unramified integral lifts by Hensel's lemma. Use those lifts as the $z_i$ and put $y_i=z_i^s$. At depth $r\ge1$, partition the $d$ labels by equality of $y_i$ modulo $\ell^r$ in the integers of an unramified splitting field. If $\mathcal B_{\ell,r}$ denotes this partition, (1) holds with the larger score
```math
 \Gamma^*_{k,s}=\sum_{\ell\, :\, \bar P\ {\rm squarefree}}
       (\ln\ell)\sum_{r\ge1}\sum_{B\in\mathcal B_{\ell,r}}
             \left(\frac{|B|}{d}-\frac1{k+1}\right)_+ .             \tag{2}
```
Its first level gives exactly $\Gamma_{k,s}$. The sum is still finite. At sufficiently great depth each cluster contains just the $h=d/n$ copies of a single conjugate of $\alpha^s$, below or equal to the threshold. Only primes dividing the discriminant of $Q$ can contribute.

At a fixed prime call a cluster heavy when its displayed excess is positive. Each heavy cluster has a heavy parent through all earlier levels. Require $W(y_i)\equiv0\pmod{\ell^r}$ at each heavy cluster at level $r$. Relative to the preceding lattice, these conditions cost an index of at most $\ell$ per geometric cluster. In detail, take one representative from each Frobenius orbit of the heavy clusters. If the orbit has length $f$, its representative value $y$ is fixed modulo $\ell^r$ by the $`f`$th power of the unramified Frobenius. On the preceding lattice, $W(y)/\ell^{r-1}$ is integral and its reduction belongs to $\mathbb F_{\ell^f}$. Requiring this one residue to be zero has index at most $\ell^f$ and imposes the condition on all $f$ clusters in its orbit. At level one the preceding lattice is the full lattice.

Multiply these upper bounds for the lattice index over levels and primes. On any resulting polynomial, each heavy cluster contributes one more digit of divisibility to every one of its labels. These increments add to a lower bound on the valuation of the field norm. The same Minkowski and quadratic-mean estimates as in (1) now prove (2).

At the full trial degree $k=n-1$, suppose at a particular squarefree prime for $P$ that each root of $\bar Q$ has multiplicity at most two. Every depth class contains one or two *distinct* conjugates of $\alpha^s$, each repeated $h$ times among the $d$ labels. A paired class gives excess $1/n$ and a singleton gives zero. The number of paired classes summed over all depths is the sum of the valuations of pairwise differences of the distinct conjugates, exactly $`v_\ell(\mathrm{disc}\,Q)/2`$. Thus this prime contributes
```math
                 \frac{v_\ell(\mathrm{disc}\,Q)\ln\ell}{2n}
```
to (2), however deep the pairs are. Both $\bar P$ and the factors of $\bar Q$ can have arbitrarily large geometric root sets.

## How weak the separate conditions can be

For example, let $k$ grow, take $s=2d/k$ integral, and assume the power degree exceeds $k$. Suppose each prime in a set of squarefree reductions supplies just one value $w$ with $s$ preimages. Each such fiber accounts for only $2/k$ of the roots. Other fibers may all be discarded. If the sum of the logarithms of these primes is at least
```math
        \frac{\tfrac12\ln(k+1)+2c}{2/k-1/(k+1)},
```
then $H\ge c$. At primes of size polynomial in $k$ the contribution of any *single such fiber* is $O(\ln k/k)$, below the archimedean cost at all trial degrees. The contributing roots need not have a common short period.

The local data can occur with unbounded degree at genuine Salem polynomials. For even $k\ge6$, choose $s$ so that $d=ks/2$ is even. Prescribe primes $\ell>d+3$ prime to $s$, in any finite number, choosing $c_\ell\in\mathbb F_\ell^\times$ different from $\pm1$. Let $C_s$ be the monic polynomial satisfying $C_s(X+X^{-1})=X^s+X^{-s}$. The trace polynomial $C_s(Y)-(c_\ell+c_\ell^{-1})$ has $s$ distinct roots, none equal to $\pm2$. Indeed they are obtained by pairing inverses among the $2s$ distinct roots of $(X^s-c_\ell)(X^s-c_\ell^{-1})$. Complete it to a monic squarefree polynomial of degree $d/2$ avoiding $\pm2$, using distinct unused linear factors in the prime field.

Prescribe the resulting trace polynomials at all these primes and the Eisenstein residue $Y^{d/2}+2$ modulo four. Take a monic integer $J$ of degree $d/2-1$ with simple roots in $(-2,2)$, for example $U_{d/2-1}(Y/2)$ for the Chebyshev polynomial of the second kind. Set $T=(Y-B)J+E$ with $B$ a large positive multiple of four and of all prescribed primes. Choose the coefficients of $E$, of degree below $d/2$, by the Chinese remainder theorem. For large $B$, $T$ has $d/2-1$ roots in $(-2,2)$ by sign changes near the roots of $J$, and its remaining root is greater than two by the sum of roots. It is irreducible by Eisenstein. The reciprocal lift $X^{d/2}T(X+X^{-1})$ is irreducible since the discriminant $t^2-4$ of the quadratic lift is negative at a real embedding of the trace field. The lift is Salem, hence all its powers preserve its degree by uniqueness of its exterior conjugate. At each prescribed prime all its residue roots are distinct and the fiber at $c_\ell$ has exactly $s$ roots, the maximum possible. This constructs the arithmetic profiles. The following computation tests the estimate on a signed polynomial.

## A certificate on six squarefree reductions of a signed polynomial

Let $P=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$, $s=30$, and use the primes $3,11,29,31,59,151$. All six are squarefree for $P$. Its thirtieth power still has degree ten. At $3,29$ exactly one geometric image has multiplicity two, and at each of the other primes exactly two images have multiplicity two. Every remaining image has multiplicity one. At $k=9$, inequality (1) gives
```math
 M(P)^{270}\ \ge\ \frac{3\cdot29(11\cdot31\cdot59\cdot151)^2}{10^5}
                    > (25/23)^{270}.
```
This certifies at least $a/35$ original positions at the first depth. The six valuations of the discriminant of $Q$ in the indicated order are $4,8,2,4,4,4$. These are all its prime divisors other than the prime dividing the discriminant of $P$. By (2) with all depths,
```math
       M(P)^{270}\ \ge\ \frac{291469122523513341}{10^5}
                                    >(10/9)^{270}.
```
This certifies at least $2a/55$ original positions. At each prime separately even the all-depth right side of (2) is nonpositive for *every* admissible $k$. Indeed the contribution at any $k$ is the number of paired classes summed over depths times $(1/5-1/(k+1))_+\ln\ell$. The sign checks use integers throughout.

```gp
p=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
if(!polisirreducible(p),error("minimal polynomial"));
q=minpoly(Mod(x,p)^30,'y); if(poldegree(q)!=10,error("power degree"));
pv=[3,11,29,31,59,151]; dv=[1,2,1,2,2,2];
test(i)={my(l=pv[i],f=factormod(q,l),b=dv[i]);if(poldisc(p)%l==0,error("input squarefreeness"));if(vecmax(Vec(f[,2]))!=2 || sum(j=1,matsize(f)[1],(f[j,2]==2)*poldegree(f[j,1]))!=b,error("fibers"));for(k=1,9,my(t=valuation(poldisc(q),l)/2*max(0,1/5-1/(k+1)));if(l^(2*numerator(t))>(k+1)^denominator(t),error("individual excess")))};
for(i=1,#pv,test(i));
e=prod(i=1,#pv,pv[i]^dv[i]);
if(e*23^270<=10^5*25^270 || 25^14<=3*23^14,error("selection"));
dep=vector(#pv,i,valuation(poldisc(q),pv[i]));
if(dep!=[4,8,2,4,4,4],error("depths"));
e2=prod(i=1,#pv,pv[i]^(dep[i]/2));
if(e2!=291469122523513341 || abs(poldisc(q))!=e2^2*abs(poldisc(p)),error("prime support"));
if(e2*9^270<=10^275 || 10^11<=3*9^11,error("depth selection"));
```

## A signed family with a half-width selection and zero score on prescribed strides

For every multiple $N$ of six put
```math
     P_N=X^N-X^{N-1}-\cdots-X+1,\qquad
     F_N=(X-1)P_N=X^N(X-2)+2X-1 .
```
These $P_N$ are irreducible Salem polynomials. At every marked occurrence all even positions have distinct binary sums, giving at least $a/2$ original positions. Yet **the entire all-prime, all-depth score vanishes at every stride $s\mid N$ and every admissible trial degree**. In particular one can prescribe any finite list of strides, then let $N$ grow through multiples of them all.

To see the vanishing, write $Y=z^N$ at a residue root of $P_N$. Then $z(Y+2)=2Y+1$. At every prime other than three the denominator is nonzero, so $z$ is determined by $Y$, hence by $z^s$ for every $s\mid N$. Each squarefree reduction therefore has singleton power fibers. At three, $F_N=(X+1)(X^N-1)$ modulo three, and the multiplicity at one in $P_N$ is at least two.

In fact the original reductions can remain diffuse at all primes simultaneously. The polynomial identity
```math
 X(X-2)F_N'-(N(X-2)+X)F_N=-2NX^2+(5N-3)X-2N
```
has nonzero right side modulo every prime other than three since $N$ is even. It follows that $\deg\gcd(\bar P_N,\bar P_N')\le2$ at all such primes. At three the explicit factorization gives maximum multiplicity at most $3^{v_3(N)}+1$. Once the list of prescribed strides is chosen, one may hold $v_3(N)$ fixed and let $N$ increase. Then the maximum mass of a single root tends to zero uniformly over *all* primes. One can even let the list grow, by taking $N_j$ a multiple of $`6\mathop{\mathrm{lcm}}(1,\ldots,j)`$ with $3^{v_3(N_j)}/N_j\to0$.

For irreducibility, $X^N(X-2)-t(1-2X)$ has exactly one exterior root for $0\le t<1$ by Rouché's theorem, since $|X-2|=|1-2X|$ on the unit circle. Passing to $t=1$ leaves at most one exterior root counted with multiplicity. The values of $F_N$ at $3/2$ and $2$ have opposite signs, so one simple real root lies in $(3/2,2)$. All nontorsion irreducible factors of the monic unit polynomial $P_N$ require an exterior root by Kronecker's theorem.

It remains to exclude cyclotomic factors. If $z$ is a root of unity on $F_N$, put $Y=z^N$, $\eta=-Y$, and let $q$ be the order of $\eta$. Now $z\in\mathbb Q(Y)$ and $(Y+2)(2-z)=3$. Thus the positive integer $\Phi_q(2)$ is a power of three, allowing one. For $q>1$ it exceeds one because $|2-\zeta|>1$ at each primitive $`q`$th root. If it is divisible by three, reduction of $\Phi_q$ at three shows $q=2\cdot3^b$: the prime-to-three part of $q$ is the order of $2$ in the residue field, namely two. For $b\ge1$ write $c=2^{3^{b-1}}$. The value $\Phi_q(2)=c^2-c+1$ is three modulo nine because $c=-1$ modulo three. For $b\ge2$ it is greater than three. Consequently $q$ is $1,2$ or $6$, and $z$ belongs to $\mathbb Q(\zeta_6)$, whose roots of unity have orders dividing six. Since $6\mid N$, this forces $Y=1$ and $z=1$. But $P_N(1)=3-N\ne0$. There is therefore just one irreducible factor of $P_N$ with multiplicity one. Reciprocity supplies the contracting inverse and leaves all other roots on the circle.

At the exterior root the even-position ratio is greater than $(3/2)^2>2$, so each last power dominates all its even predecessors. The marked-factor transfer gives the same positions at the original prime. For each fixed $N$ the marked family occurs at infinitely many eligible inputs: infinitely many primes divide values of $P_N$ by the elementary prime-divisor argument for nonconstant polynomials with constant term one. For a reducing root of order $j$ one has $p\le |\mathrm{Res}(P_N,X^j-1)|\le2^N M(P_N)^j$. Since $M(P_N)<2$, this gives the required order at all sufficiently large such primes. [Prime realization and exact transfer](when-rotating-the-residue-roots-recovers-an-exact-factor-of-the-power-word.md#a-reciprocal-family-at-which-every-prime-has-many-roots)

A uniform lower bound on the surplus in (1), or on enough original positions when that surplus is small at every stride, remains open.
