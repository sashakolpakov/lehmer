# How much ordinary subset-sum growth survives block concatenation?

Let $P$ be the monic minimal polynomial of an algebraic unit $\alpha$ of degree $d$. Write $`\Delta=|\mathop{\mathrm{disc}}P|`$ for its polynomial discriminant and $H=\ln M(P)$. Let $A_m$ be the set of binary sums of $1,\alpha,\ldots,\alpha^{m-1}$, let $Y_m=|A_m|$, and put $h=\inf_{m\ge1}(\ln Y_m)/m$. Concatenation gives $Y_{u+v}\le Y_uY_v$, so the infimum is also the limit. For every $m\ge d$,

```math
 0\ \le\ \ln Y_m-mh\ \le
 \ d\ln\!\left(2\sqrt{6e}\,\frac md\right)
 +\frac12\ln\!\left(\frac{d^d}{\Delta}\right)+(d-1)H.                 \tag{1}
```

This holds for every root signature and every exponent gcd, including one. It compares the ordinary growth at a single width with the rate guaranteed at **every** width, since $\ln Y_n\ge nh$ for all $n$. An earlier carry estimate bounds the loss by $d\ln(6m)$ and gives a finer radial bound at a fixed source. The discriminant can make (1) smaller by order $d\ln d$. The estimate also applies when $h<H$. [Earlier degree-uniform carry bound, equation (2)](../../research/lehmer-mahler-measure/finite-block-tests-for-the-degree-average.md#an-explicit-error-for-each-degree)

## Counting decompositions of one endpoint

Let $L_m$ be the maximum, over $z$, of the number of pairs of **values** $a,b\in A_m$ with $a+\alpha^m b=z$. We prove

```math
 L_m\le
 \binom{2m+d}{d}^{1/2}
 \frac{(m+d)^{d/2} e^{(d-1)H}}{\sqrt\Delta}.                          \tag{2}
```

Use the Minkowski embedding of $\mathbb Z[\alpha]$, with one real coordinate for each real embedding and the coordinates $\sqrt2\Re,\sqrt2\Im$ for one embedding in each complex pair. The power-basis lattice has covolume $\sqrt\Delta$. Equivalently, the matrix with one complex row per conjugate is transformed to the indicated real coordinates by a unitary change of rows.

For fixed $z$, a pair is determined by $b$. At a conjugate $\rho$ with $|\rho|\le1$ read $b$ using its upper binary digits. At $|\rho|>1$ read the same $b$ from the lower digits using $\sigma_\rho(b)=\rho^{-m}(\sigma_\rho(z)-\sigma_\rho(a))$. Thus the possible images of $b$ belong to a translate of the sum of $2m$ segments. In the full complex row coordinates the first $m$ columns have entries $\rho^i$ for $|\rho|\le1$ and zero elsewhere, $0\le i<m$. The next $m$ have entries $-\rho^{i-m}$ for $|\rho|>1$ and zero elsewhere. The same binary coefficient is used across an entire column. The partition respects complex conjugation, so these columns belong to the real Minkowski space. Each segment is parameterized by an interval of length one.

Translate a half-open power-basis fundamental parallelepiped to each possible lattice point $b$. The translates have disjoint interiors, and all lie in one translate of the above sum of segments with the $d$ power-basis segments appended. Let $W$ be this matrix of $2m+d$ columns in the normalized real coordinates. The volume of its zonotope is the sum of the absolute values of its maximal minors. By Cauchy–Schwarz and Cauchy–Binet, this is at most $\binom{2m+d}{d}^{1/2}\sqrt{\det(WW^{\mathsf T})}$. [Zonotope volume formula](https://www.numdam.org/article/ALCO_2019__2_6_1159_0.pdf#page=4)

The Gram determinant is unchanged by switching back to complex rows, taking the Hermitian Gram there. Each row has $m$ nonzero digit entries of modulus at most one. Its remaining $d$ entries, from the power basis, have modulus at most $\max(1,|\rho|)^{d-1}$. The product of row norms is therefore at most $(m+d)^{d/2}e^{(d-1)H}$. Apply Hadamard and divide the volume bound by $\sqrt\Delta$ to get (2). The volume itself divided by $\sqrt\Delta$ also bounds $L_m$ and retains the individual embeddings.

For $m\ge d$ we have $\binom{2m+d}{d}\le(3em/d)^d$ and $m+d\le2m$. Since $Y_{2m}\ge Y_m^2/L_m$, iteration at widths $2^jm$ gives

```math
 \ln Y_m-mh\ \le\ \sum_{j\ge0}2^{-j-1}\ln L_{2^j m}.
```

The weights sum to one and their mean of $j$ equals one. Applying (2) with the two elementary estimates proves (1).

## What one observed width guarantees

Suppose $\Delta^{1/d}\ge d e^{-A}$ and $H\le B$. At $m=Kd$ for any positive integer $K$, (1) gives an error in the observed rate of at most

```math
 \frac{\ln Y_{Kd}}{Kd}-h\le
  \frac{\ln(2\sqrt{6e}\,K)+A/2+B}{K}.                                 \tag{3}
```

For example, if $\Delta^{1/d}\ge d/2$ and $M(P)\le2$, every ordinary growth rate at width $1024d$ propagates to every width with a loss of less than $0.01$ nats per position. Both arithmetic hypotheses hold, for example, for $P=X^{2k+1}-X^k-1$, $k\ge1$. [Irreducibility, measure bound and discriminant of this family](an-unequal-gap-trinomial-family-with-exponent-gcd-one.md#the-trinomial-and-its-discriminant)

At $m=d\lceil\ln d\rceil$, if $H$ stays bounded and $\ln(\Delta^{1/d})/\ln d\to1$, the loss per position tends to zero in every signature. Conversely, if the loss per position is at least a fixed $\delta>0$ along such widths with bounded $H$, then $\Delta^{1/d}\le d^{1-2\delta+o(1)}$. These conditions apply to the discriminant of the power basis. Establishing a positive ordinary growth exponent over all gcd-one units still requires an estimate uniform over the input polynomials.

If $P(x)=0\bmod p$ at a prime $p$ and $n\ge m$, the width-$`m`$ test and its conclusion at width $n$ both transfer to $x$ whenever $n^d e^{(n-1)H}<p$. A nonzero difference of native words through width $n$ has nonzero integer norm bounded by the left side, using $n\max(1,|\rho|)^{n-1}$ per root. Any extra equality at $x$ would make that integer divisible by $p$.

## An exact balanced cut

Take $P=X^2-X-1$, $m=12$. Multiplication in the basis $1,\alpha$ gives $Y_{12}=609$, $Y_{24}=196417$, and no endpoint at the middle cut has more than two distinct decompositions. The two conjugates have respective moduli $\varphi$ and $\varphi^{-1}$, where $\varphi=(1+\sqrt5)/2$. Set $w=1-\varphi^{-12}$. The $2m$ digit columns span two coordinate segments of lengths $\varphi w$ and $\varphi^2w$. Adding the power-basis segments $(1,1)$ and $(\varphi,-\varphi^{-1})$ gives, by the two-dimensional minor formula, a volume divided by $\sqrt5$ of

```math
       1+\big(\varphi^3 w^2+(\varphi^2+\varphi^4)w\big)/\sqrt5
          =7.10559\ldots .
```

All three counts also hold at $p=1000000009$, $x=308495997$, because $P(x)=0\bmod p$ and $24^2\varphi^{23}<37000000<p$. This Python calculation checks the two native support sizes and the maximum fiber, and then checks the full modular support directly.

~~~python
from collections import Counter


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def product(a, b):
    return (a[0] * b[0] + a[1] * b[1],
            a[0] * b[1] + a[1] * b[0] + a[1] * b[1])


power = (1, 0)
values = {(0, 0)}
for _ in range(12):
    values |= {add(v, power) for v in values}
    power = product(power, (0, 1))
shifted = [product(power, v) for v in values]
pairs = Counter(add(a, b) for a in values for b in shifted)
assert (len(values), len(pairs), max(pairs.values())) == (609, 196417, 2)
p, x = 1000000009, 308495997
assert (x*x - x - 1) % p == 0
assert len({(a + x*b) % p for a, b in pairs}) == len(pairs)
~~~
