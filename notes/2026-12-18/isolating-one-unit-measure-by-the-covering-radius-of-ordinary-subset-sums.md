# Isolating one unit measure by the covering radius of ordinary subset sums

At a prime $p$ put $n=\lceil\log_2p\rceil$ and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $S$ for the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ and $b$ for the least $k$ for which the $k$-fold sumset $kS$ is the whole field. Equivalently, $kS$ allows each digit from zero to $k$.

Fix a positive real algebraic unit $1\le u<2$, put $\theta=1-\log_2u$, and fix $0<\epsilon<1$. Uniformly for all sufficiently large primes, all eligible $x$, and all integers

~~~math
 1\le D\le (1-\epsilon)\theta\,\frac{2\ln\ln n}{\ln3} ,
~~~

put $k_-=\lfloor p^{\theta/D}/n^2\rfloor$ and $k_+=\lceil n^2p^{\theta/D}\rceil$. Then

~~~math
 k_-S\ne\mathbb F_p,\quad k_+S=\mathbb F_p
 \quad\Longleftrightarrow\quad
 \begin{gathered}
 \text{there is a monic irreducible polynomial of a nontorsion unit}
 \\ P(x)=0\bmod p,\qquad \deg P=D,\qquad M(P)=u .
 \end{gathered}                                                        \tag{1}
~~~

If the two readings occur, the partition of all binary words by their values at $x$ equals their partition at a complex root of $P$. In particular,

~~~math
                        |S|\ge\exp\!\left(\frac{1-u^{-2}}2\,n\right).
~~~

At the benchmark $u=\tau=1.176280818\ldots$ the lower exponent exceeds $0.1386$, independently of the tested $D$. Taking $u=1$ excludes all the indicated windows about $p^{1/D}$ for the covering cap. The threshold on $p$ can depend on $u,\epsilon$. No polynomial or order factorization is an input to the two sumset readings.

## The degree and height information in a covering cap

Put $Q=\ln p$. If $\ln b/\ln(2n)\to\infty$, the scalar failed-cap theorem gives a marked monic irreducible nontorsion unit polynomial $P$ with degree $d$, $H=\ln M(P)<Q/n$, and

~~~math
 d\le \frac{Q}{w},\qquad
 w=\ln b-\tfrac12\ln\ln(2n)-C,\qquad Q>nH+(w-2H)d .                    \tag{2}
~~~

Here $C$ is absolute. These estimates follow by taking the marked irreducible factor of the polynomial in the scalar inverse theorem. Its proof excludes cyclotomic factors by the order and degree bounds. At any marked monic unit polynomial there is also the direct packing bound

~~~math
                 p\le (C_1nb)^d M(P)^{n-1}.                             \tag{3}
~~~

Indeed the natural radii for the embedding coordinates at digit cap $b$ have product $(nb)^dM(P)^{n-1}$. Distinct algebraic integers have differences of nonzero integral norm, so after dividing by those radii, cubes of side less than half the reciprocal $`d`$th root of the product contain at most one point. This gives an absolute grid constant per real dimension. Reduction can only decrease the count. Thus (2) and (3) give

~~~math
 \frac{Q-nH}{d}-\ln(C_1n)\le\ln b
 \le\frac{Q-nH}{d}+\tfrac12\ln\ln(2n)+C+2\ln2 .                        \tag{4}
~~~

[Scalar failed-cap theorem, factor selection and packing estimate](../2026-12-17/reading-the-infimum-from-two-covering-caps-with-one-prime-size-threshold.md#a-failed-digit-cap-in-one-and-two-dimensions)

## Why the approximate measure must be exactly the prescribed one

Suppose the two readings in (1) hold. Then $\ln b=\theta Q/D+O(\ln n)$ and (2) applies. Uniformly on this range $d\le (D/\theta)(1+o(1))\le (1-\epsilon/2)2\ln\ln n/\ln3$. Put $m=M(P)$, so $1<m<2$. Since $0\le n\ln2-Q<\ln2$, (4) gives

~~~math
 \left|D\ln m-d\ln u-(D-d)\ln2\right|
                    \le C_u\,dD\,\ln n/n.                              \tag{5}
~~~

The number $m$ is an algebraic unit. Up to a sign it is the product of the roots of $P$ outside the unit circle. Its conjugates have absolute value at most $m$, since each is, up to sign, a product of distinct roots. Put $h=[\mathbb Q(m):\mathbb Q]$. We claim $(D+d)h=o(\ln n)$ uniformly.

If $P$ is reciprocal, a conjugate of $m$ uses at most one member of each inverse pair. The possible products number at most $3^{d/2}$, which gives the claim by the upper bound on $d$. Otherwise Smyth's theorem gives $m\ge\rho=1.324717\ldots$, the plastic number. Equation (5) implies $d\le (D/\theta)(1-\log_2\rho)+o(1)$. Here $2(1-\log_2\rho)\ln2/\ln3<1$ since $\rho>2/\sqrt3$. The crude bound $h\le2^d$ now suffices. The field $E=\mathbb Q(m,u)$ has degree at most $[\mathbb Q(u):\mathbb Q]h$. [Nonreciprocal lower bound](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7)

Set $A=2^{\max(d-D,0)}m^D$ and $B=2^{\max(D-d,0)}u^d$. They are positive algebraic integers and (5) bounds $|\ln(A/B)|$. Every conjugate of each has modulus at most $\exp(C_u(D+d))$. If $A-B\ne0$, its nonzero integral norm implies

~~~math
             |A-B|\ge\exp\big(-C'_u(D+d)h\big).
~~~

The lower bound is $n^{-o(1)}$, whereas (5) and $B\le\exp(C_u(D+d))$ give $|A-B|\le n^{-1+o(1)}$. Hence $A=B$. Now $m^D/u^d=2^{D-d}$ is a rational algebraic unit, forcing $D=d$, then $m=u$. At $u=1$ this contradicts nontorsion by Kronecker's theorem.

Conversely suppose $P_0$ of degree $D$ and measure $u$ marks $x$. Equation (3) gives $b>k_-$ for all sufficiently large $p$. Thus (2) produces a marked $P$ with $d=O_u(D)$ and $M(P)<2$. Two distinct marked polynomials would have nonzero resultant divisible by $p$ of absolute value at most $2^{dD}M(P)^D u^d<p$. This follows from the product over pairs of roots. Therefore $P=P_0$ and (4) gives $b\le k_+$. Under (1), a binary difference $F$ of width $n$ has $`|\mathop{\mathrm{Res}}(P,F)|\le n^d u^{n-1}<p`$. If $F(x)=0$ this resultant must vanish. The binary partitions agree, and the finite characteristic-zero support bound gives the exponent in the theorem. [Native binary support estimate](../2026-12-15/an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision)

The proof extends to a wider range if the degree of $m=M(P)$ for the marked factor in (2) is known. The separation argument needs $(D+d)[\mathbb Q(m):\mathbb Q]=o(\ln n)$ and $D,d=o(\ln n)$ together with (5). In particular it works through $D=o(\sqrt{\ln n})$ if $[\mathbb Q(m):\mathbb Q]=O(d)$. A Salem source has this property. The unconditional test (1) uses no such signature hypothesis.

## How much uncertainty the two readings tolerate

For the same growing degrees in (1), the equivalence still holds if the caps are widened to

~~~math
       k_-=\left\lfloor p^{\theta/D}e^{-n^{1-\delta}}\right\rfloor,\qquad
       k_+=\left\lceil p^{\theta/D}e^{n^{1-\delta}}\right\rceil
       \qquad(0<\delta<1\ \text{fixed}).
~~~

The error in $\ln b$ is now $O(n^{1-\delta})$. It is still $o(Q/D)$. Its contribution to (5) is $O_u(dD n^{-\delta})=o(1)$, so both bounds on $d$ and the conclusion $(D+d)h=o(\ln n)$ retain uniform slack. The upper bound on $|A-B|$ becomes $n^{-\delta+o(1)}$, still smaller than the norm lower bound $n^{-o(1)}$. The reverse direction already holds in the narrower window.

For each fixed $D$ there even exists $\eta_{u,D}>0$ such that the caps $\lfloor p^{\theta/D-\eta_{u,D}}\rfloor$ and $\lceil p^{\theta/D+\eta_{u,D}}\rceil$ give the same equivalence at every sufficiently large prime. First take $\eta<\theta/(2D)$. A mark passing those readings belongs by (2) to the finite list of units of degree $d\le 3D/\theta$ and measure below two. Each contributes the limiting exponent $(1-\log_2 m)/d$ by (4). Equality with $\theta/D$ implies $m^D/u^d=2^{D-d}$, hence $d=D$ and $m=u$. Take $\eta$ below half the distance to all distinct exponents in the finite list, retaining the original upper bound. This isolates an open interval of coverage exponents at fixed $D$.

## A second measurement counts the conjugates on the unit circle

Let $d,\ m=M(P)<2$ be fixed. Write $s(P)$ for the number of conjugates on the unit circle, counting both members of a complex pair. At every reducing root of $P$ the covering cap satisfies

~~~math
 b\asymp_P p^{(1-\log_2m)/d} n^{-s(P)/d}.                               \tag{6}
~~~

This fixed-source estimate compares the volume of the box of algebraic endpoints with the index-$`p`$ kernel of reduction. Its $n$-factor at each unit-circle embedding comes from the sum of $n$ terms of modulus one. [Covering and zonotope estimate](../2026-12-15/the-fraction-of-a-prime-cycle-filled-below-the-covering-digit-cap.md#counts-from-a-fixed-polynomial-up-to-the-covering-cap)

At fixed $D$ when (1) passes, the nearest integer to

~~~math
          \frac{\theta\ln p-D\ln b}{\ln n}
~~~

equals $s(P)$ eventually. The constants in (6) are uniform here because (1) leaves only finitely many polynomials. Two caps also suffice. For any integer $0\le s\le D$ put $t_-=\lfloor p^{\theta/D}n^{-(s+1/3)/D}\rfloor$ and $t_+=\lceil p^{\theta/D}n^{-(s-1/3)/D}\rceil$. Then $t_-S\ne\mathbb F_p$ and $t_+S=\mathbb F_p$ characterize precisely the roots of degree-$`D`$ unit polynomials with measure $u$ and exactly $s$ conjugates on the unit circle, for large primes. These caps already lie within the window of (1).

The mean over primes of the number of multipliers passing this last test equals the number of these irreducible polynomials. Distinct ones have disjoint simple reductions outside finitely many resultant and discriminant primes. Their roots automatically have order at least $n$ at all sufficiently large primes by $`|\mathop{\mathrm{Res}}(P,T^j-1)|\le 2^D u^j<p`$ for $1\le j<n$. Chebotarev identifies the root count with the fixed points of a Frobenius element. The mean fixed-point count on each transitive root set is one. [Chebotarev and root counts](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

For a concrete example, put $\lambda=(1-\log_2\tau)/10$. For all sufficiently large primes, the two readings

~~~math
 \lfloor p^\lambda n^{-5/6}\rfloor S\ne\mathbb F_p,\qquad
 \lceil p^\lambda n^{-23/30}\rceil S=\mathbb F_p
~~~

identify exactly the roots of $P_0(T)$ and $P_0(-T)$ modulo $p$, where $P_0(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. The tests select degree ten, measure $\tau$, and eight unit-circle conjugates. Smyth's theorem gives reciprocity since $\tau$ is below the plastic number. With only two roots off the circle there is exactly one exterior root. It must be real by complex conjugation, and its absolute value is the whole measure. Thus $P$ is the minimal polynomial of $\tau$ or $-\tau$. Both polynomials have the required data, so the limiting prime mean of the number of passing multipliers is exactly two. [Degree-ten source and signature](../2026-12-16/the-first-half-hit-and-full-coverage-at-every-reduction-of-a-fixed-unit.md) · [Smyth's theorem](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7)

At every multiplier selected by these explicit caps the original count itself satisfies $|S|\asymp n^8\tau^n$. Indeed (1) preserves the binary partition at every root. Changing $\tau$ to $-\tau$ only translates the native support after complementing the odd-position bits. The fixed Salem support estimate applies since $\tau<\sqrt2$. Even the lower bound $|S|\ge\tau^n$ follows from the two maps $z\mapsto z/\tau$ and $z\mapsto(1+z)/\tau$. Their images cover $[0,1/(\tau-1)]$. The level-$`n`$ images are intervals scaled by $\tau^{-n}$ with one translation per distinct endpoint, so their number is at least $\tau^n$. [Polynomial factor in the Salem support estimate](../2026-12-09/the-near-unit-frequency-annuli-of-the-ordinary-subset-sum-cayley-graph.md)

The benchmark also occurs at arbitrarily large tested degrees unconditionally. For all sufficiently large primes $q$, $P_0(T^q)$ is irreducible of degree $10q$, still with measure $\tau$. To see this put $K=\mathbb Q(\tau)$. A $`q`$th root of $\tau$ in $K$ would be a unit and would have height $h(\tau)/q$. Only finitely many such roots exist at bounded degree and height, and their heights distinguish the exponents. If $\beta^q=\tau$ and $j=[K(\beta):K]<q$, then $N_{K(\beta)/K}(\beta)^q=\tau^j$. Since $\gcd(j,q)=1$, Bézout gives a $`q`$th root of $\tau$ in $K$. Thus $j=q$ eventually, and the assertion about the measure follows directly from the roots. The tests therefore occur at a positive proportion of primes for each such degree. The uniform lower bound for all eligible multipliers remains open.
