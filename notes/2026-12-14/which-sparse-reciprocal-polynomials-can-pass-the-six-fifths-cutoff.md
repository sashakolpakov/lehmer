# Which sparse reciprocal polynomials can pass the six-fifths cutoff

Write $m(F)$ for logarithmic Mahler measure and $M(F)=e^{m(F)}$. Two restrictions on reciprocal polynomials can be made explicit.

* For a reciprocal signed minimal polynomial with six or seven nonzero terms and $M\le4/3$, its three positive frequencies measured from the middle satisfy an integer linear relation with coefficients of absolute value below $2^{400}$. This puts all its frequency triples on a fixed finite list of planes. Degrees on each plane can still be arbitrarily large.
* For $d\ge2$ and signs $A,B$, consider $P_{d,1}=X^{2d}+A(X^{d+1}+X^{d-1})+BX^d+1$. The only members with $1<M\le961/800$ occur at $d=6$, $B=-1$. They are Lehmer's degree-ten polynomial and its sign change, each times a cyclotomic factor. In particular the irreducible, power-stable family with $A=B=-1$ and $d$ prime, $d\ge29$, contributes zero to the residual count at $6/5$ in genuinely unbounded stable degree. The Gram bound $R_j\ge M^2$ also excludes every power substitution of each such polynomial. [Residual count and determinant threshold](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Irreducibility of the prime family](../../research/lehmer-mahler-measure/small-reciprocal-measures-with-unbounded-pure-crossing-denominator.md#the-trace-field-and-the-crossing-cost) · [Unique conjugate of largest modulus and power stability](../../research/lehmer-mahler-measure/long-power-trace-deficits-with-normalized-discriminant-above-one.md)

## A sharp torus bound for independent cosine pairs

Let $r=2h+1$ with $h\ge1$. Let $C$ be a Laurent polynomial in separate variables which is real on their unit torus. For independent torus coordinates $U_1,\ldots,U_r$ and signs $\epsilon_j$, put

```math
 F=C+\sum_{j=1}^r\epsilon_j(U_j+U_j^{-1}).
```

Then $m(F)\ge m(1+X_1+\cdots+X_{r-1})$, with equality at $C=0$. All torus integrals use Haar probability measure. Translating each signed coordinate removes the signs. For a fixed real input $t$, Jensen's formula gives the circle mean of $\log|t+U+U^{-1}|$ as $`J(t)=\mathop{\mathrm{arcosh}}(\max(1,|t|/2))`$. This function increases with $|t|$.

The sum of two independent cosine pairs has the law of $4\cos u\cos v$, since $(u,v)\mapsto(u+v,u-v)$ preserves Haar probability. Its density is symmetric and decreases away from zero. Indeed $|\cos u|$ has density $2/(\pi\sqrt{1-x^2})$ for $0<x<1$. The product of two such independent variables has density at $0<s<1$ proportional to

```math
 \int_s^1\frac{dx}{\sqrt{(1-x^2)(x^2-s^2)}}
 =\frac12\int_0^1\frac{dt}{\sqrt{t(1-t)}\sqrt{s^2+(1-s^2)t}},
```

which decreases with $s$. Convolutions of symmetric decreasing densities have this same property. This follows by writing each density as an integral of indicators of centered intervals, whose overlap decreases with the distance between centers. Thus the sum $S$ of the first $2h$ pairs has a symmetric decreasing density. For every real $c$ and $v\ge0$, $\Pr(|S+c|\le v)\le\Pr(|S|\le v)$. Applying this to $J$ gives $\mathbb E J(S+c)\ge\mathbb E J(S)$. Integration at $c=C$ proves the bound by its value at zero.

For that value use $U_r=Z$ and $U_j=ZX_j$ for $j<r$. This change preserves Haar probability. Put $D=1+\sum_{j<r}X_j$. On the torus the signed sum with the signs removed is $ZD+Z^{-1}\overline D$. Its circle mean in the logarithm is $\log|D|$ for $D\ne0$, again by Jensen. The exceptional zero set of $D$ has Haar measure zero. This gives the asserted sharp constant.

At $r=3$ the constant is

```math
 I=m(1+X+Y)=\frac2\pi\int_0^{\pi/3}\log(2\cos t)\,dt
 \ge\frac1{12}\log\big(12(2+\sqrt3)\big)>\frac{\log23}{10}.
```

The lower bound integrates the four consecutive chords of the concave integrand with equally spaced endpoints. For growing $h$ the constants are unbounded. Jensen in the final coordinate writes the constant as $\mathbb E\log^+ R$, where $R$ is the modulus of a sum of $2h$ independent uniform unit vectors. A common rotation shows this has the same law as the modulus of one fixed unit vector plus $2h-1$ independent ones. Expanding the moments gives $\mathbb E R^2=2h$ and $\mathbb E R^4=2(2h)^2-2h$. Cauchy–Schwarz applied on $R^2\ge h$ gives probability at least $1/8$, and hence a lower bound $(\log h)/16$. [Four-panel calculation for the three-term measure](an-unequal-gap-trinomial-family-with-exponent-gcd-one.md)

## A finite list of planes for three frequencies

A nontorsion reciprocal minimal polynomial has even degree. Center its exponents and write its six or seven signed terms as $c+\sum_{i=1}^3\epsilon_i(T^{v_i}+T^{-v_i})$ with $0<v_1<v_2<v_3$ and $`c\in\{0,1,-1\}`$. Let $\rho$ be the minimum sup norm of a nonzero integer vector perpendicular to $v=(v_1,v_2,v_3)$. For the corresponding Laurent polynomial in three independent variables, the exponent diameter is two, and its number of terms $k$ is six or seven. Theorem 4.1 of Brunault, Guilloux, Mehrabdollahei and Pengo bounds the absolute change in log measure under specialization by

```math
 8(36ek)^2(\log\rho)^3(2/\rho)^{1/(k-1)}
```

whenever $\rho\ge\max(28,e^{10(k-1)})$. For $\rho\ge2^{400}$ the bound is less than $1/100$. Indeed the estimate using $k=7$ decreases there, and at the endpoint it is at most $`8(36\cdot3\cdot7)^2\,400^3\,2^{-399/6}<1/100`$. Since $I-1/100>\log(4/3)$, the specialized measure exceeds $4/3$ in this range. The last comparison follows from $(4/3)^{10}(10/9)<23$ and $e^{1/10}<10/9$. Hence a measure at most $4/3$ gives a nonzero vector of norm strictly below $2^{400}$; dividing by its gcd gives a primitive normal for the required plane. This conclusion concerns the measure of the whole polynomial. It also applies to a single noncyclotomic factor when its entire cofactor has measure one. [Explicit specialization bound, Theorem 4.1 and (2.2)](https://numdam.org/articles/10.5802/aif.3611/)

## An elementary uniform bound for two frequencies

Let $0<k<d$ be coprime and set

```math
 P_{d,k}(X)=X^{2d}+A(X^{d+k}+X^{d-k})+BX^d+1,
 \qquad A,B\in\{-1,1\}.
```

If $d\ge100k$, then $M(P_{d,k})>961/800$. To count exterior roots, take the $d$ centers $\theta_j$ modulo $2\pi$ for which $e^{id\theta_j}=-B$. Write $z=e^{i\theta_j+w/d}$. At a root the equation is

```math
 \cosh w=\tfrac12+\cosh(it_j+(k/d)w),
```

where $t_j=k\theta_j$ if $A/B=1$ and $t_j=k\theta_j+\pi$ otherwise. By coprimality these $t_j$ lie on one equally spaced, translated grid. Represent them in $[-\pi,\pi)$. For $|t_j|\le3\pi/10$ put $`b=\mathop{\mathrm{arcosh}}(1/2+\cos t_j)`$. Then $2/5<b<1$. More precisely for $|t_j|\le\pi/6,\pi/4,3\pi/10$ the respective lower bounds for $b$ are $0.82,0.62,0.40$. These follow from the exact cosines at the three endpoints and $\cosh t\le1+t^2/(2(1-t^2/12))$ for $0\le t\le1$, by summing a geometric majorant of the Taylor series.

On $|w-b|=0.04$ one has

```math
 |\cosh w-\cosh b|=2|\sinh((w+b)/2)\sinh((w-b)/2)|>0.014.
```

The real part of $(w+b)/2$ exceeds $0.38$, and $|\sinh u|>0.019$ for $|u|=0.02$ by bounding the Taylor tail after $u$. The perturbation $|\cosh(it_j+(k/d)w)-\cos t_j|$ is at most $(1.04k/d)\cosh(1.04k/d)<0.011$, by integrating the derivative on the segment. Rouché's theorem gives one zero in each indicated disk, since $\cosh w-\cosh b$ has exactly one there. The corresponding $z$ have arguments within $0.04/d$ of distinct $\theta_j$ and are therefore distinct. Each contributes more than $(b-0.04)/d$ to $m(P_{d,k})$.

A translated grid of size $d$ has at least $d\ell-1$ points in any circular arc of relative length $\ell$. On the three nested arcs the lower bounds for $b-0.04$ are $0.78,0.58,0.36$. Counting the increments of these bounds gives

```math
 m(P_{d,k})>0.36\cdot0.30+0.22\cdot0.25+0.20/6-0.78/d>0.185.
```

Finally $1+0.185+0.185^2/2>961/800$. A common divisor of $d,k$ can be removed by a power substitution without changing the measure. [Limiting measure for arbitrary primitive pairs](../2026-12-12/when-a-reciprocal-pentanomial-factorization-is-equivalent-to-a-missing-residue.md#two-bounds-on-the-measure-of-the-entire-pentanomial)

## Exact classification at the adjacent middle positions

At $k=1$ the preceding bound covers $d\ge100$. For $2\le d<100$ six sign choices and degrees give the following factorizations. Here $L=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$.

| $A$ | $B$ | $d$ | $P_{d,1}$ |
| --- | --- | --- | --- |
| $1$ | $1$ | $2$ | $\Phi_5$ |
| $1$ | $1$ | $3$ | $\Phi_6\Phi_5$ |
| $1$ | $-1$ | $3$ | $\Phi_3\Phi_{10}$ |
| $-1$ | $1$ | $2$ | $\Phi_{10}$ |
| $1$ | $-1$ | $6$ | $\Phi_3 L(-X)$ |
| $-1$ | $-1$ | $6$ | $\Phi_6 L(X)$ |

For all other 386 choices, the following integer check proves $M>961/800$. At a power $b$, a coefficient at index $i$ of the monic polynomial on the $b$-th powers of the roots is bounded in modulus by $\binom{2d}{i}M(P_{d,1})^b$. The verifier squares all roots until it finds a coefficient strictly exceeding this bound with $M$ replaced by $961/800$. Run the block with Python from the repository root. The degree-ten certificate brackets $M(L)$ below $11763/10000<6/5$. Consequently exactly the same classification holds at $6/5$. [Root-power and Salem-root certificates](verify_stable_degree_binary_cutoff.py)

```python
from itertools import product
from runpy import run_path

power_witness = run_path('notes/2026-12-14/verify_stable_degree_binary_cutoff.py')['power_witness']

def multiply(p, q):
    coefficients = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            coefficients[i + j] += x * y
    return coefficients

phi3, phi5 = [1, 1, 1], [1] * 5
phi6, phi10 = [1, -1, 1], [1, -1, 1, -1, 1]
lehmer = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
negative = [c * (-1)**i for i, c in enumerate(lehmer)]
exceptions = {
    (1, 1, 2): phi5, (1, 1, 3): multiply(phi6, phi5),
    (1, -1, 3): multiply(phi3, phi10), (-1, 1, 2): phi10,
    (1, -1, 6): multiply(phi3, negative), (-1, -1, 6): multiply(phi6, lehmer),
}
powers = []
for A, B, d in product((-1, 1), (-1, 1), range(2, 100)):
    p = [0] * (2*d + 1)
    p[0] = p[-1] = 1
    p[d-1:d+2] = [A, B, A]
    if (A, B, d) in exceptions:
        assert p == exceptions[A, B, d]
    else:
        powers.append(power_witness(p))
assert (len(powers), max(powers)) == (386, 2048)
```
