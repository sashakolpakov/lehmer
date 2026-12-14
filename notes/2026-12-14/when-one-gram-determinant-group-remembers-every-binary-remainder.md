# When one Gram determinant group remembers every binary remainder

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$ of degree $d$, and let $n\ge d$. Form the $n$ by $d$ integer matrix $V$ whose row $j$ records the coefficients of $T^j\bmod P$ in the power basis, for $0\le j<n$. For a binary word $w$, its ordinary remainder has coefficient vector $V^{\mathsf T}w$. Put

```math
 B=V^{\mathsf T}V,\qquad G_k=\mathbb Z^d/(kB)\mathbb Z^d.
```

**At every width, two binary words agree in $G_2$ exactly when their ordinary remainders agree. At width $n=d^2$, even $G_1$ retains every equality for all sufficiently large degrees, uniformly in $P$.** At every degree there is an explicit counting bound for any coincidences introduced by $G_1$.

The order of $G_1$ is the integer $\Delta_{n-d}$ appearing in the determinant criterion. Indeed let $A$ have as its columns the padded coefficient vectors of $P,TP,\ldots,T^{n-d-1}P$. Then $V^{\mathsf T}A=0$. Their complementary maximal minors agree up to signs: the two exterior products describe orthogonal complementary spaces, and the first $d$ rows of $V$ and the last $n-d$ rows of $A$ both have determinant one. Cauchy–Binet gives $\det B=\det(A^{\mathsf T}A)=\Delta_{n-d}$, with $\Delta_0=1$. [Determinant and power-basis construction](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Exactly which words acquire another remainder in the quotient

Let $z=w-w'$ for two binary words. If $V^{\mathsf T}z=kBt$, put $y=Vt$. The coordinates of $y$ are integers, and

```math
 k\|y\|_2^2=\langle z,y\rangle\le\|y\|_1\le\|y\|_2^2.                \tag{1}
```

For $k\ge2$ this forces $y=0$ and hence $t=0$, since the initial $d$ rows of $V$ form the identity. In particular, if $Y_n$ is the ordinary number of distinct binary remainders and $Y_n^{(1)}$ is the number represented in $G_1$, then $Y_n^{(1)}\le Y_n\le2^dY_n^{(1)}$ by the map $G_2\to G_1$.

For $k=1$ and $t\ne0$, equality in (1) forces $`y\in\{-1,0,1\}^n`$ and $z_j=y_j$ wherever $y_j\ne0$. Conversely, if such a $y=Vt$ exists, every $w$ with a one on its positive sites and a zero on its negative sites has another ordinary remainder in the same class, realized by $w-y$. Thus $G_1$ preserves the entire equality partition precisely when no nonzero integral linear functional on the power basis takes signed values on all $n$ powers.

Write $`\mathcal T=\{t\in\mathbb Z^d\setminus\{0\}: Vt\in\{-1,0,1\}^n\}`$ and $`S_t=\mathop{\mathrm{supp}}(Vt)`$. For a uniform binary word $W$, the expected number of *other distinct ordinary remainders* in its $G_1$ class is exactly

```math
                       \sum_{t\in\mathcal T}2^{-|S_t|}.                 \tag{2}
```

Indeed each compatible $t$ gives the remainder $V^{\mathsf T}W-Bt$, and these remainders are distinct. Let $C(U)$ be the probability that two independent fair binary words on a set of sites $U$ give equal ordinary remainders, with $C(\varnothing)=1$. Write $`C_n=C(\{0,\ldots,n-1\})`$ and let $C_n^{(1)}$ be the full collision probability in $G_1$. Then

```math
 C_n^{(1)}-C_n=\sum_{t\in\mathcal T}4^{-|S_t|}\,C(S_t^{\,c}).         \tag{3}
```

For a prescribed $t$ both bits are forced, in opposite directions, on $S_t$. Their difference off $S_t$ must have ordinary remainder zero. These events are disjoint over $t$ because $B$ is invertible. Also $`C_n\ge2^{-|S_t|}C(S_t^{\,c})`$ by making the bits agree on $S_t$.

Set $b=\lfloor n/d\rfloor$. Drop the incomplete final block and use Hölder's inequality over the $b$ full blocks in (2), including $t=0$ temporarily. On each block the map from $t$ to its $d$ entries is injective, because $d$ consecutive powers are a rational basis. The sum over this block of $`2^{-b\,|\mathop{\mathrm{supp}}(Vt)_{\rm block}|}`$ is therefore bounded by the sum over all ternary words, $(1+2^{1-b})^d$. Removing $t=0$ gives

```math
 \sum_{t\in\mathcal T}2^{-|S_t|}\le(1+2^{1-b})^d-1,\qquad
           1\le C_n^{(1)}/C_n\le(1+2^{1-b})^d.                         \tag{4}
```

The first bound also controls the probability that the word admits any different remainder in its class. The conditional Shannon entropy of the ordinary remainder given its class is at most $d\ln(1+2^{1-b})$, by bounding entropy by the log of the number of lifts and applying Jensen to (2). At $n=d^2$ the relative excess collision probability and the ambiguity probability are each $O(d2^{-d})$ at all degrees.

## When the unscaled group is exact

Write $H=\ln M(P)>0$. If $\mathcal T$ is nonempty, then

```math
                       n\le2d-1+\frac{d\ln(2d)}{2H}.                 \tag{5}
```

It suffices to consider $n\ge2d-1$. Fix $t\in\mathcal T$, let $s_j$ be the value of the associated nonzero rational linear functional $\lambda$ at $\alpha^j$, and set $h=n-2d+1$. The integer Hankel matrices $L_0=(s_{i+j})$ and $L_h=(s_{h+i+j})$, $0\le i,j<d$, have Frobenius norm at most $d$. The first is nonsingular: for any nonzero field element $u$, multiplication by $u$ is invertible and $\lambda(uv)$ is nonzero for some $v$. Thus $|\det L_0|\ge1$. If $A_\alpha$ is multiplication by $\alpha$ on column coefficient vectors, then $L_h=L_0 A_\alpha^h$.

Let $k$ count the expanding conjugates of $\alpha$, so $1\le k<d$. The spectral radius of the $`k`$th exterior power of $A_\alpha^h$ is $e^{hH}$. For any matrix $L$ with Frobenius norm at most $d$, the product of its largest $j$ singular values is at most $(d/\sqrt j)^j$ by the arithmetic-geometric mean inequality. The product of the largest $k$ singular values of $L_0^{-1}$ equals the product of the largest $d-k$ of $L_0$ divided by $|\det L_0|$. Consequently

```math
 e^{hH}\le
 \left(\frac d{\sqrt{d-k}}\right)^{d-k}
 \left(\frac d{\sqrt k}\right)^k
 \le (2d)^{d/2}.
```

The last step uses the binary entropy bound at $k/d$. This proves (5). Voutier's lower bound for nontorsion units implies $H\gg(\ln(3d))^{-3}$, so a signed recurrence has length $O(d(\ln(3d))^4)$. In particular, beyond an absolute degree threshold $G_1$ has no extra binary collisions at any $n\ge d^2$. [Voutier, Theorem 1](https://arxiv.org/abs/1211.3110)

A degree-only alternative uses no height bound. Extend $s_j$ to all $j\ge0$ by its recurrence. The sequence $s_j^3-s_j$ is a sum of exponentials whose bases are the distinct triple products of the roots of $P$ and the roots themselves, since $P$ is separable. There are at most $\binom{d+2}{3}+d$ such bases. If that many initial values vanish, Vandermonde inversion makes the sequence identically zero. The signed $d$-coordinate states must then repeat. A repetition at delay $q>0$ would make $\lambda$ vanish on a basis times $\alpha^q-1$, which is again a basis. This contradicts $\lambda\ne0$. Thus $G_1$ is already exact at $n\ge\binom{d+2}{3}+d$, or at $n\ge\binom{d+2}{3}$ for reciprocal $P$, where every single root is itself a triple product.

## Finite check

For $P=T^2-T-1$, at width five the ordinary and unscaled counts are respectively $20$ and $18$, with $60$ and $64$ ordered pairs of words sharing a remainder in the corresponding reading. At width six the two equality partitions coincide. The following calculation uses the adjugate to test congruence modulo $kB$.

```python
from collections import Counter
from itertools import product

for n, expected in [(5, (20, 18, 60, 64)), (6, (33, 33, 148, 148))]:
    rows = [(1, 0), (0, 1)]
    while len(rows) < n:
        rows.append(tuple(x + y for x, y in zip(rows[-2], rows[-1])))
    a = sum(x*x for x, y in rows)
    b = sum(x*y for x, y in rows)
    c = sum(y*y for x, y in rows)
    det = a*c - b*b

    def residue(x, y, k):
        return ((c*x-b*y) % (k*det), (a*y-b*x) % (k*det))

    words = [(sum(bit*x for bit, (x, y) in zip(w, rows)),
              sum(bit*y for bit, (x, y) in zip(w, rows)))
             for w in product(range(2), repeat=n)]
    native = Counter(words)
    first = Counter(residue(x, y, 1) for x, y in words)
    second = Counter(residue(x, y, 2) for x, y in words)
    assert len(second) == len(native)
    assert (len(native), len(first), sum(v*v for v in native.values()),
            sum(v*v for v in first.values())) == expected
```

## The number of represented classes at quadratic width

There is a uniform positive exponent **relative to the order of this group**. Set $n=d^2$ and suppose $0<H=\ln M(P)\le c_0=\ln(6/5)$. For all sufficiently large $d$, let $Y$ be the number of represented classes of $G_1$, and $C$ the probability that two independent fair binary words have the same class. Then

```math
                  |G_1|^{0.4999}\le C^{-1}\le Y
                           \le |G_1|^{1/2+o(1)},                         \tag{6}
```

with uniform upper error as $d\to\infty$. If $H\to0$, the logs of $Y$, $1/C$, and the reciprocal of the largest class probability are all asymptotic to $\tfrac12\ln|G_1|$. Thus the missing absolute exponent per binary digit amounts to the order of $G_1$ growing at least as $e^{c d^2}$ for a single $c>0$ on this class.

To compare sizes, the consecutive-shift Gram estimate and the Vandermonde bound on $\det(V^{\mathsf T}V)$ give

```math
         (n-d)H\le\tfrac12\ln|G_1|\le(n-1)H+(d/2)\ln n .
```

At $n=d^2$, the lower bound for $H$ used in (5) implies $d\ln n=o(nH)$, uniformly. Hence $\tfrac12\ln|G_1|=(1+o(1))nH$. [Both determinant bounds](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

There is also a finite upper bound for the number of endpoints. Translate the half-open unit cube in the power basis to every ordinary endpoint. The interiors are disjoint and the union lies in a zonotope with generator matrix $[V^{\mathsf T}\ I_d]$. Its volume is the sum of the absolute maximal minors. By Cauchy–Schwarz and Cauchy–Binet this is at most $\binom{n+d}{d}^{1/2}\sqrt{\det(B+I_d)}$. The initial basis gives $B\succeq I_d$, so

```math
                Y\le 2^{d/2}\binom{n+d}{d}^{1/2}\sqrt{|G_1|}.
```

The extra factor costs $O(d\ln n)$ in the log. [Zonotope volume for the ordinary endpoints](how-much-ordinary-subset-sum-growth-survives-block-concatenation.md)

For the lower bound use exact recovery at square width and the established Gaussian estimate for ordinary binary collisions, with stride three. Write $\theta(v)=\sum_{j\in\mathbb Z}e^{-v j^2}$. Dropping its nonnegative degree term, the estimate and Poisson summation give

```math
       -\frac1n\ln C\ \ge\ H-\frac13
           \ln\frac{\theta(3\pi^2 e^{-6H})}{\theta(3\pi^2)} .
```

For $j\ne0$ the function $s\mapsto\exp(-3\pi^2j^2e^{-6s})$ is convex on $[0,c_0]$, since $3\pi^2 e^{-6c_0}>9.91>1$. The chord from $0$ to $c_0$ bounds each increase from above. Using $\ln(b/a)\le b-a$ for $b\ge a\ge1$ gives $-\ln C\ge(1-\eta)nH$, where

```math
        \eta=\frac{\theta(3\pi^2(5/6)^6)-1}{3\ln(6/5)}<0.00019 .
```

For the numerical bound use $\theta(v)-1\le 2e^{-v}/(1-e^{-3v})$, $v>9.91$, and $\ln(6/5)>0.182$. Thus $(1-\eta)/2>0.499905$, leaving a fixed margin for the uniform determinant error in (6). Cauchy–Schwarz gives $C^{-1}\le Y$. [Ordinary collision bound, formula (3)](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint)

Finally, the finite largest-atom bound at index $n$ yields $`-\ln p_{\max}\ge n\,\psi(\sqrt{1-e^{-2H}})`$, since every shift distance is at least $e^H$. Here $\psi(b)=((1+b)\ln(1+b)+(1-b)\ln(1-b))/2$. As $H\to0$ the right side is $n(H+O(H^2))$. Together with $p_{\max}^{-1}\le C^{-1}\le Y$ and the preceding upper estimate this proves the claimed asymptotics. [Finite determinant bound on each binary fiber](how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)
