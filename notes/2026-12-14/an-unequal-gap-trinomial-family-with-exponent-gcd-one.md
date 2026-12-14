# Counting the subset sums of an unequal-gap trinomial family

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$ and $x\in\mathbb F_p^\times$. Write $Y_a(x)$ for the number of distinct subset sums of $1,x,\ldots,x^{a-1}$, and $F_a(x)$ for the proportion of frequencies $v\in\mathbb F_p$ with $|\sum_{j=0}^{a-1}e^{2\pi i v x^j/p}|\ge a-1$. Choose
```math
 k=\left\lceil\frac{0.410 a}{\ln a}\right\rceil,\qquad
 D=2k+1,\qquad P_k(T)=T^D-T^k-1 .
```
In every sufficiently large prime dyad $2^{n-1}<p<2^n$, there are primes and roots $x$ of $P_k$ of order at least $n$. At **every** such marked root, uniformly as $n\to\infty$,
```math
  \frac{\ln Y_a(x)}a\longrightarrow I,\qquad
  -\frac{\ln F_a(x)}a\longrightarrow I+0.410,\qquad
  I=\frac2\pi\int_0^{\pi/3}\ln(2\cos u)\,du=0.3230659472\ldots .
```
At least $0.67a/5$ original positions have all their binary subset sums distinct for all sufficiently large $n$. The primitive return $1+x^k=x^{2k+1}$ has successive gaps $k,k+1$ and exponent gcd one. It satisfies both thresholds of the unequal-gap criterion, namely minimum gap at least $0.409a/\ln a$ and $F_a(x)\ge e^{-0.893a}$. [Unequal-gap criterion](reading-the-large-prime-divisors-of-the-exponent-gcd-from-one-subset-collision.md#a-positive-fraction-from-one-separated-collision-at-any-stride)

Replacing $0.410$ in the definition of $k$ by any fixed $c>0$ gives the same ordinary subset-sum rate $I$ and annulus rate $I+c$ by the same proof.

## Counting endpoints as the degree grows

For a monic irreducible unit polynomial $P$ of degree $d\le a$ let $Y_a(P)$ count the residues of binary polynomials of degree below $a$ modulo $P$, and put $H=\ln M(P)$. In the power basis let $v_j$ be the integral coefficient vector of $T^j\bmod P$, $V=[v_0\ \cdots\ v_{a-1}]$, and $B=VV^{\mathsf T}$. Then
```math
 Y_a(P)\le 2^d\binom ad^{1/2}\sqrt{\det B}
      \le 2^d\binom ad^{1/2}
          \frac{a^{d/2} e^{(a-1)H}}{\sqrt{|\mathop{\mathrm{disc}}P|}}.       \tag{1}
```
Indeed the endpoints lie in a translate of the zonotope $Z=\sum_j[-v_j/2,v_j/2]$. Its first $d$ generators give the centered unit cube. The unit cubes about the endpoints have disjoint interiors and fit in a translate of $2Z$. The zonotope volume formula gives $`\mathop{\mathrm{vol}}Z=\sum_{|J|=d}|\det V_J|`$, where $V_J$ selects the columns indexed by $J$. This formula follows by adding one segment at a time, increasing volume by its length times the volume of the orthogonal projection onto its perpendicular hyperplane, and inducting on dimension. Cauchy–Schwarz and Cauchy–Binet give the first inequality. The conjugate Vandermonde matrix $U$ takes $v_j$ to the column $(z^j)_{P(z)=0}$. Hadamard bounds $`\det(UBU^*)`$ by the product of squared row norms, each at most $a\max(1,|z|)^{2(a-1)}$. Since $`|\det U|^2=|\mathop{\mathrm{disc}}P|`$, this proves (1).

Every nontorsion irreducible factor of a signed trinomial satisfies $Y_a(P)\ge e^{aH}$ for every $a$. Thus if $`|\mathop{\mathrm{disc}}P|\ge d^d e^{-C d}`$, (1) and $\binom ad\le(ea/d)^d$ give
```math
 0\le\ln Y_a(P)-aH\le d\ln(a/d)+O_C(d).                               \tag{2}
```
In particular the error is $o(a)$ whenever $d=o(a)$. [Signed-trinomial lower bound, equation (1)](../../research/lehmer-mahler-measure/why-signed-trinomials-attain-the-mahler-rate-for-binary-sums.md)

## The trinomial and its discriminant

No root $z$ of $P_k$ has its inverse as another root. Otherwise the original and inverse equations give $z^D=1+z^k$ and $1=z^{k+1}+z^D$, forcing $z=-1$, which fails the equation. Since $\gcd(k,D)=1$, Ljunggren's trinomial theorem now gives irreducibility. The root is a nontorsion unit, and the exponents of its minimal polynomial have gcd one. [Ljunggren, Theorem 3](https://tidsskrift.dk/math/article/view/10593)

In fact for any primitive signed trinomial $F=T^N+bT^s+c$ with $|b|=|c|=1$, $1\le s<N$ and $\gcd(N,s)=1$ one has
```math
 |\mathop{\mathrm{disc}}F|\ge N^N-s^s(N-s)^{N-s}\ge N^N/2 .               \tag{3}
```
In the resultant with $F'=T^{s-1}(NT^{N-s}+bs)$ the monomial factor has absolute resultant one. At a root $v$ of the binomial factor, $F(v)=c+b(1-s/N)v^s$. The $v^s$ run over a scaled copy of all $`(N-s)`$th roots of unity, so the absolute resultant is $N^N$ times the modulus of one plus or minus $(s/N)^s(1-s/N)^{N-s}$. The latter product is at most $1/2$ since the smaller of $s/N$ and $1-s/N$ is at most $1/2$. Applying (2) with $P=P_k$ gives $\ln Y_a(P_k)=aH_k+o(a)$ for $H_k=\ln M(P_k)$.

The dyadic realization theorem gives this endpoint partition at $2^{n(1-o(1))}$ primes in every stated dyad, at marks of order at least $n$. The displayed trinomial relation holds at each mark since $D<a$ eventually. The same endpoint count transfers at any other root $x$ in such a dyad because a signed difference $W$ of degree below $a$ with $P_k\nmid W$ has nonzero integer resultant of magnitude at most $a^D e^{(a-1)H_k}<p$, using $H_k\le\tfrac12\ln 3$ by Parseval and Jensen. At order at least $n$, no proper subword of the three-term return can vanish, since a vanishing pair would give order at most $2D<n$. [Realizing one partition at the actual width](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#one-prescribed-partition-at-the-actual-width)

## Counting the original annulus

The finite ellipsoid bound for a marked root of $P_k$, with $\kappa_D$ the Euclidean unit ball volume, gives
```math
 F_a(x)\ge\frac{\kappa_D |P_k(1)|\sqrt{|\mathop{\mathrm{disc}}P_k|}}
                {(2\sqrt2\pi\sqrt a)^D e^{(a-1)H_k}} .
```
Here $|P_k(1)|=1$ and $\kappa_D\ge(2/\sqrt D)^D$ by an inscribed cube. Thus (3) gives $-\ln F_a(x)\le(a-1)H_k+(D/2)\ln a+O(D)$. In the other direction, the joint degree and measure estimate gives, for each fixed $0<\epsilon<1$,
```math
 -\ln F_a(x)\ge (1-\epsilon)(a-1)H_k+(D/2)\ln(a-1)-O_\epsilon(D).
```
Its height cutoff can be taken as one since $H_k\le(\ln3)/2$. We have $D/a\to0$ and $D\ln a/(2a)\to0.410$. Dividing by $a$ and then sending $\epsilon$ to zero proves the claimed annulus limit once $H_k\to I$. [Finite ellipsoid estimate (6)](counting-the-original-power-directions-with-bounded-total-angular-defect.md#a-finite-lower-bound-for-varying-degrees) · [Joint degree and measure estimate (2)](how-degree-changes-the-outer-annulus-on-one-list-and-its-strides.md#measuring-degree-on-the-actual-prime-cycle)

## The constant and the retained positions

Put $f(z,w)=zw^2-w-1$. Under $z=e^{it}$ for uniform $t$, the pairs $(z,z^k)$ converge in distribution to Haar measure on the two-torus. Indeed each nonconstant character with fixed exponents $b,c$ has integral zero once $b+kc\ne0$. This gives convergence of the integrals of the continuous truncated logarithm $\ln\max(\delta,|f|)$. Uniformly for the curve and for the torus, $|f|<u$ implies $\bigl||1+w|-1\bigr|<u$, an event of probability $O(u)$ for $0<u<1/2$. The function $2|\cos(t/2)|$ crosses one transversely and $w$ is uniform in both cases. Integrating the sublevel bound against $du/u$ shows that removing the truncation costs $O(\delta)$ uniformly. Since $P_k(z)=f(z,z^k)$, Jensen's formula in $z$ gives $`H_k\to\int\ln^+|1+w|\,dw=I`$, with normalized Haar measure $dw$.

The midpoint rule on the whole interval and the four-panel trapezoid rule bound the integral from above and below by concavity.
```math
 \frac{\ln[12(2+\sqrt3)]}{12}\le I\le\frac{\ln3}{3}.
```
The left bound uses the nodes $0,\pi/12,\pi/6,\pi/4,\pi/3$. It exceeds $(\ln23)/10$ since $[12(2+\sqrt3)]^5>23^6$, already with $\sqrt3$ replaced by $17/10$. Therefore $\lceil(\ln23)/(2H_k)\rceil\le5$ eventually. The all-width extraction theorem gives the claimed $0.67a/5$ retained sites in the original field. On the other hand $I+0.410<0.777<0.893$. [All-width extraction, equation (1)](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## Uniformity over all signed trinomials

The discriminant hypothesis used in (2) holds with an absolute $C$ for **every** monic irreducible nontorsion factor $P$ of a signed trinomial. First consider a primitive trinomial $F$ as in (3). Ljunggren's theorem says the cyclotomic factor, if present, is $C_0=T^2\pm T+1$. Its complementary factor $P_0$ is irreducible. At each root $u$ of $C_0$ we have $P_0(u)=F'(u)/C_0'(u)$ of magnitude at most $2N/\sqrt3$. The discriminant product formula and (3) give
```math
 |\mathop{\mathrm{disc}}P_0|\ge
 \frac{N^N}{2\cdot3(4N^2/3)^2}\ge d_0^{d_0}e^{-O(d_0)},
 \qquad d_0=\deg P_0=N-2.
```
Without a cyclotomic factor, (3) suffices. For general exponents divide by their gcd $g$ to obtain the primitive trinomial. The original nontorsion factor is $P=P_0(T^g)$, since the substituted cyclotomic factor still has only torsion roots and Ljunggren gives a single nontorsion factor with multiplicity one. For $d=g d_0$, the derivative resultant and the unit constant term give $`|\mathop{\mathrm{disc}}P|=g^d|\mathop{\mathrm{disc}}P_0|^g\ge d^d e^{-O(d)}`$. Thus (2) holds uniformly over all these factors. At their eligible roots on the same prime schedule with the witnessing trinomial supported on the list, the two annulus estimates likewise give $-\ln F_a=aH+(d/2)\ln a+o(a)$ whenever $d=o(a)$. [Primitive factorization and substitution](../../research/lehmer-mahler-measure/why-signed-trinomials-attain-the-mahler-rate-for-binary-sums.md#the-transition-in-the-degree-count)

The same two estimates apply along any sequence of eligible marked roots with a signed return, bounded $H$, $d=o(a)$ and $`[d\ln d-\ln|\mathop{\mathrm{disc}}P|]_+=o(a)`$, where $P$ is the marked minimal polynomial of degree $d$ and $[u]_+=\max(u,0)$. In the ellipsoid estimate $|P(1)|\ge1$ and the cube bound costs at most half this discriminant deficit beyond $(d/2)\ln a+O(d)$. Hence
```math
 -\frac{\ln F_a(x)}a-\frac{d\ln a}{2a}=H+o(1).
```
If the left side has a positive lower limit, choose any $h>0$ strictly below it. The all-width extraction theorem then gives $r\ge0.67a/\lceil(\ln23)/(2h)\rceil$ original positions with distinct subset sums and $Y_a(x)\ge2^r$, even for signed returns with more than three terms. [All-width extraction](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

For a finite marked example take $x=2^{52}+12$ and $p=x^5-x^2-1$. This is a 261-bit prime with $a=8$, $k=2$, and $x$ has order at least 261. The following PARI/GP expression checks the claim. [The corresponding quintic field](https://www.lmfdb.org/NumberField/5.1.3233.1)

```gp
t = 2^52 + 12; p = t^5 - t^2 - 1; n = logint(p, 2) + 1;
a = logint(n, 2); k = ceil(41*a / (100*log(a)));
sums = vector(2^a, u, lift(sum(j=0, a-1, bittest(u-1,j)*Mod(t,p)^j)));
print([isprime(p), n, a, k, sum(j=1, n-1, Mod(t,p)^j == 1), #Set(sums)])
```

The output is $[1,261,8,2,0,168]$. The 256 subsets give 168 distinct sums in this prime field.
