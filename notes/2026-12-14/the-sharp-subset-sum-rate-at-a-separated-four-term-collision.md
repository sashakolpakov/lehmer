# The sharp subset-sum rate at a separated four-term collision

Suppose a nonzero algebraic number $\alpha$ of infinite multiplicative order satisfies a four-term relation on distinct powers with coefficients $\pm1$. Let $L$ and $l$ be the largest and second-largest of the three successive exponent gaps. Let $Y_a(\alpha)$ count ordinary subset sums of its first $a$ powers. Along every such sequence with $L/l\to\infty$,
```math
 \liminf \frac{\ln Y_a(\alpha)}{a}\ \ge
 \ I=\frac2\pi\int_0^{\pi/3}\ln(2\cos u)\,du
   =0.3230659472\ldots .                                                \tag{1}
```
The constant is sharp, including at the actual width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ for marks in $\mathbb F_p$ of order at least $\lceil\log_2p\rceil$ when the four-term witness is supported on that list. The only shapes approaching equality split across the long gap into binomials of widths $b$ and $2b$, with opposite signs on the wider binomial. In all other shapes the lower limit exceeds $0.327$ in natural logarithms. The bound applies to moving widths and degrees.

## Separating the polynomial at its longest gap

After translation and a sign change write the host as $F(T)=U(T)+T^N V(T)$, with the two nonempty groups on opposite sides of the longest gap. Each group has width at most $2l$. Write $m$ for logarithmic Mahler measure. Uniformly as $L/l\to\infty$,
```math
 m(F)=\int \max(\ln|U(e^{it})|,\ln|V(e^{it})|)\,\frac{dt}{2\pi}+o(1). \tag{2}
```
All circle integrals here cover a full turn. First truncate $\ln|z|$ below at $\ln\delta$. As a function of the three monomial phases this is continuous, and is uniformly approximable by a fixed trigonometric polynomial for each $\delta$ and accuracy. In every Fourier term the frequency has the form $hN+O_\delta(l)$, with the constant also depending on the accuracy. Terms with $h\ne0$ integrate to zero eventually. This replaces the factor $e^{iNt}$ by an independent uniform phase. The measurable-set Turán–Nazarov inequality on the entire circle gives $\Pr(|F|<v)\ll v^{1/3}$, uniformly in all four distinct exponents, since the circle supremum is at least one by Parseval. The same estimate holds with the independent phase by first fixing the two blocks and sending their separation to infinity, using weak convergence on open sublevel sets. Removing the truncation costs $O(\delta^{1/3})$ in both integrals. Jensen's formula in the independent phase now proves (2). [Turán–Nazarov inequality, Theorem 2.1](https://arxiv.org/pdf/1206.1657#page=3)

Every nontorsion factor has the full measure of $F$ in this regime. Indeed signed quadrinomials have just one noncyclotomic irreducible factor with multiplicity one except in four families of substitutions into fixed degree-eight hosts. Those four families have $L/l\le6$. All remaining factors are cyclotomic. [Mills's factorization and the exceptional shapes](../2026-12-11/counting-primitive-returns-at-all-roots-of-signed-trinomials-and-quadrinomials.md#factorization-and-the-four-exceptional-families)

## Two binomials

Divide their widths by their gcd, arrange them as $A\le B$, and write their signs as $`s,t\in\{-1,1\}`$. The integral in (2) is
```math
 J=\tfrac12\mathbb E|U_1-U_2|,\qquad
 U_1=\ln|1+s e^{iA\theta}|,\qquad U_2=\ln|1+t e^{iB\theta}|.
```
Both logarithms have mean zero. If $A=B$, identical signs make the original host a product of cyclotomic binomials. For opposite signs the test $s\cos A\theta$ against $U_1-U_2$ gives $J\ge1/2$ by the first Fourier coefficients. At $(A,B,t)=(1,2,-1)$ the wider binomial equals $(1-z)(1+z)$. Dividing out the narrower binomial shows that $J=\mathbb E\ln^+|1-sz|=I$. The host in this case is the product of a cyclotomic binomial and a signed trinomial. We prove $J>1/3$ uniformly in every other case.

For $b\ge1$ define $`q_b(y)=\int_0^y(1-v^2)^b\,dv/\int_0^1(1-v^2)^b\,dv`$. This odd polynomial has absolute value at most one on $[-1,1]$. With $d=(s\cos A\theta-t\cos B\theta)/2$, any test $q_b(d)$ gives the rational lower bound $\tfrac12\mathbb E[(U_1-U_2)q_b(d)]$ for $J$. For $b=3$ and independent phases its value is $`J_*=585971/1720320`$. The polynomial in two independent phases has Fourier frequencies $(m,n)$ with $|m|+|n|\le7$. The integrated coefficient of $U_1$ against frequency $h=mA+nB$ is zero unless $A\mid h$ and $h\ne0$, when it is $-(-s)^{|h/A|}/(2|h/A|)$. The formula for $U_2$ exchanges $A,s$ with $B,t$. These coefficients follow by radial limits of the logarithm power series.

Consequently $A,B>7$ gives exactly the independent answer, by coprimality. For $A\le7$ and $B\ge50$, an extra coefficient from $U_1$ requires $0\ne n$ divisible by $A$. Then $|h/A|\ge B-7$. There is no extra coefficient from $U_2$. The absolute Fourier coefficients of the test with $n\ne0$ sum to $20207/16384$, unaffected by the signs. The test therefore gives
```math
 J\ge J_*-\frac{20207}{65536(B-7)}>1/3 .
```
The rational certificate below handles $A\le7$, $B<50$, using $b=10$ only where the lower-degree test is insufficient. The bounds above and the finite list leave a uniform strict margin.

## A single term and a trinomial

Write $Q=1+s z^A+t z^B$ with $0<A<B$. Equation (2) gives $\mathbb E\ln^+|Q|$. Put $z_0=|Q|^2$, so $0\le z_0\le9$ and $\mathbb Ez_0=3$. For $0\le y\le9$ one has
```math
 \ln^+\sqrt y\ \ge\ (y-1)\left(\frac{\ln9}{16}
                   +(9-y)\frac{\ln9-8/9}{128}\right).
```
For $1\le y\le9$ apply $\ln y/(y-1)=\int_0^1(1+(y-1)v)^{-1}dv$. Subtract its value at nine, divide by $9-y$, and bound the resulting integrand below by $v/(1+8v)^2$. For $y<1$ the right side of the displayed inequality is negative. If $B\ne2A$ the three positive differences of exponents are distinct, so Parseval applied to $|Q|^2$ gives $\mathbb E z_0^2=15$. If $B=2A$ and $t=-1$, the coefficients at gap $A$ cancel and this moment is $11$. In both cases the integral is at least
```math
 \frac{\ln3}{4}+6\frac{\ln9-8/9}{128}>1/3 .
```
For $B=2A$ and $t=1$, replace $z^A$ by $w=s z^A$. Then $Q=1+w+w^2=(1-w^3)/(1-w)$, so its positive logarithm has mean $J$ at $(A,B,s,t)=(1,3,-1,-1)$, already bounded strictly above $1/3$ from below.

## Ordinary binary sums and sharpness

At a root of a signed trinomial, the binary support at every width is at least $e^{aH}$, where $H$ is the logarithmic measure of its minimal polynomial. This proves (1) in the exceptional two-binomial shape. In the other shapes $H\ge1/3-o(1)$. The finite Gaussian bound on two groups of powers then gives
```math
 \liminf\frac{\ln Y_a(\alpha)}a\ \ge
 \ \frac12\ln\frac{\Theta(1/2)}{\Theta(e^{4/3}/2)}
 =0.32786\ldots>I,\qquad \Theta(v)=\sum_{j\in\mathbb Z}e^{-vj^2}.
```
For an elementary numerical separation, four equal-panel midpoints bound $I<0.327$ by concavity of $\ln(2\cos u)$. The first five positive Gaussian terms give $\Theta(1/2)>2.506$, and summing through $j=2$ and bounding the remainder geometrically gives $\Theta(e^{4/3}/2)<1.302$. [Finite Gaussian estimate (3), with two groups and the collision test](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) · [Trinomial support at all widths](../../research/lehmer-mahler-measure/why-signed-trinomials-attain-the-mahler-rate-for-binary-sums.md)

For sharpness use $F=(1-T)(1+T+T^N)=1-T^2+T^N-T^{N+1}$ with $N\to\infty$ and $N=o(a)$. Its trinomial has logarithmic measure tending to $I$ by (2) and one nontorsion factor $P$. At degree $d\le N$, the finite trinomial endpoint bound gives $\ln Y_a(P)\le a\ln M(P)+O(d\ln(ea/d))$, attaining (1). The dyadic realization theorem provides this signed endpoint partition at high-order marks in each sufficiently large prime dyad. Conversely, at the stated prime width every four-site collision lifts together with the entire binary partition to a nontorsion unit. Thus all lower bounds hold directly at the original inputs. [Finite trinomial count](an-unequal-gap-trinomial-family-with-exponent-gcd-one.md#uniformity-over-all-signed-trinomials) · [Dyadic realization](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#one-prescribed-partition-at-the-actual-width) · [Every-prime lifting at the prescribed width](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

There is a stronger cutoff for the three positive exponents after translating the first to zero. If their shortest nonzero integral linear relation tends to infinity in supremum norm, the three phases converge jointly to independent Haar phases by character orthogonality. The uniform sublevel bound then gives $`H\to H_*=m(1+X+Y+Z)=7\zeta(3)/(2\pi^2)`$, since the signs can be absorbed into the independent phases. Each exceptional factorization shape already has a bounded exponent relation. The same two-group Gaussian inequality therefore gives
```math
 \liminf a^{-1}\ln Y_a\ge c_*=
 \tfrac12\ln\big[\Theta(1/2)/\Theta(e^{4H_*}/2)\big]=0.3993523561\ldots .
```
Consequently for each fixed $`c<c_*`$ a finite list of integer planes contains every exponent triple whose marked ordinary rate is less than $c$. Otherwise a sequence could avoid all relations of successively larger norm. For each $c<I$ the gap ratio $L/l$ on those triples is bounded as well, by (1). [Smyth's evaluation, p. 685](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.382.pdf#page=4)

## Exact certificate for the two-binomial integrals

The standard-library Python code expands the bounded sign tests and evaluates their Fourier coefficients using rational arithmetic.

```python
from collections import defaultdict
from fractions import Fraction as Q
from math import comb, gcd

def fourier_test(b):
    power = {(0, 0): 1}
    coeff = defaultdict(Q)
    norm = sum(Q((-1)**i * comb(b, i), 2*i+1) for i in range(b+1))
    for j in range(1, 2*b+2):
        nxt = defaultdict(int)
        for (m, n), val in power.items():
            for u, v, sign in [(1,0,1), (-1,0,1), (0,1,-1), (0,-1,-1)]:
                nxt[m+u, n+v] += sign * val
        power = nxt
        if j % 2:
            i = j // 2
            scale = Q((-1)**i * comb(b, i), j * 4**j) / norm
            for index, val in power.items():
                coeff[index] += scale * val
    return coeff

def log_coeff(h, a, sign):
    if h == 0 or h % a:
        return 0
    j = abs(h) // a
    return Q(-(-sign)**j, 2*j)

def lower(a, b, s, t, coeff):
    total = Q(0)
    for (m, n), val in coeff.items():
        h = m*a + n*b
        weight = val * s**(m % 2) * t**(n % 2)
        total += weight * (log_coeff(h, a, s) - log_coeff(h, b, t))
    return total / 2

q3, q10 = fourier_test(3), fourier_test(10)
assert lower(8, 9, 1, 1, q3) == Q(585971,1720320)
assert sum(abs(v) for (m,n),v in q3.items() if n) == Q(20207,16384)
assert Q(585971,1720320) - Q(20207,65536*43) > Q(1,3)
for a in range(1, 8):
    for b in range(a+1, 50):
        if gcd(a, b) != 1:
            continue
        for s in [-1, 1]:
            for t in [-1, 1]:
                if (a, b, t) == (1, 2, -1):
                    continue
                assert any(lower(a,b,s,t,q) > Q(1,3) for q in [q3,q10])
```
