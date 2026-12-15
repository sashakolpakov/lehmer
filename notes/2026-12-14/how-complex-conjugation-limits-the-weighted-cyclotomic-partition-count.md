# How complex conjugation limits the weighted cyclotomic partition count

Let $C_N$ count squarefree products of cyclotomic polynomials of total degree $N$, with $C_0=1$ and $C_j=0$ for $j<0$. For $1<T<2$, take squarefree monic integer polynomials $F$ of degree $N$ with unit constant term and coefficient-shift Gram ratio $R_{N^2}(F)<T^2$. Partition the nontorsion roots into classes by root-of-unity quotients and write $w(F)$ for their number of classes. The weighted partition count $W_T(N)$ sums $w(F)^2$ over those polynomials. Let $B(F)$ be the number of conjugates of complex conjugation in the Galois group of the splitting field of $F$. Write $W_T(N;B)$ for the same count restricted to $B(F)\le B$. [Definition of the Gram ratio and weighted count](cyclotomic-partitions-and-the-last-exceptional-degree.md#two-finite-counts)

For every integer $B\ge1$ one has, with a constant depending only on $T$,

```math
                  W_T(N;B)\ \le\ C_N\exp\!\big(O_T(B^2)\big)
                       \qquad(N\text{ sufficiently large}).               \tag{1}
```

Thus $B=o(\sqrt{\ln N})$ contributes $`o(\sqrt N\,C_N)`$, even though the number of allowed conjugates can tend to infinity. At threshold $6/5$ a sharp result holds for all sufficiently large $N$:

```math
                  W_{6/5}(N;6)=200(C_{N-10}+C_{N-20})\sim400C_N.        \tag{2}
```

The known four small-measure polynomials contribute on the larger scale $`\sqrt N\,C_N`$ when all conjugacy classes are allowed. Their exact distribution on that scale is given below. The unrestricted upper bound remains open.

## A height bound for every noncyclotomic root

Write $h$ for absolute logarithmic Weil height. Fix a nontorsion algebraic unit $\alpha$ in a finite Galois field $K\subset\mathbb C$. Suppose complex conjugation $c$ has a conjugacy class of size $b$ in its Galois group. After replacing $\alpha$ by a conjugate, take $|\alpha|>1$ and set $\eta=\alpha c(\alpha)$. This is a nontorsion unit of height $u=h(\eta)\le2h(\alpha)$. Among the embeddings of $K$, the fraction $f=1/b$ commuting with $c$ all take $\eta$ to a positive real number. The same estimate therefore applies to every nontorsion root in one splitting field.

For an integer $n\ge2$ put $A=n(n-1)/2$, $E=A(n+1)/3$, $V=\prod_{j=1}^{n-1}j!$, and $U_n(Z)=\prod_{j=1}^{n-1}(1-Z^j)^{n-j}$. The Vandermonde determinant on $1,Z,\ldots,Z^{n-1}$ and Hadamard's inequality give $|U_n(Z)|\le n^{n/2}$ on the unit circle. By the maximum principle inside the disk and inversion outside, the same bound holds for $|U_n(z)|/\max(1,|z|)^E$ everywhere. For positive real $z$ the ratio is also at most $V|\ln z|^A$, since $|1-z^j|/\max(1,z)^j\le j|\ln z|$. Take the nonzero integer norm of $U_n(\eta)$ and apply the second bound just to the selected embeddings. For a unit, the sum of the absolute log moduli at all embeddings is $2[K:\mathbb Q]u$. Taking the arithmetic mean of those log moduli in absolute value on the selected embeddings gives

```math
 f\ln\frac{f}{2u V^{1/A}}
       \ \le\ (1-f)\frac{\ln n}{n-1}+\frac{n+1}{3}u.                   \tag{3}
```

The geometric mean $V^{1/A}$ of the integers $j$ with weights $(n-j)/A$ is at most their arithmetic mean $(n+1)/3$. Take $L=\ln(4b)$ and $n=\lceil4bL\rceil$. Then $n-1\ge3bL$, $n+1\le6bL$ and $\ln n\le2L$. If $u\le1/(16b^2L)$, dividing (3) by $f$ bounds its left side below by $\ln4$ and its right side above by $2/3+1/8$. Hence

```math
                         h(\alpha)>\frac{1}{32b^2\ln(4b)}.                 \tag{4}
```

Garza, Ishak and Pinner related height to the centralizer index of complex conjugation. The auxiliary product above uses the Vandermonde estimate in Dubickas's bound for real roots. [Garza, Ishak and Pinner, Theorem 2](https://www.impan.pl/shop/en/publication/transaction/download/product/83338) · [Vandermonde estimate, equation (6.1)](https://arxiv.org/pdf/2103.07126#page=19)

## Counting the possible noncyclotomic factors

Write $F=G H$, where $H$ is its full cyclotomic part. The splitting field of $H$ is abelian. Adjoining an abelian Galois extension preserves the number of conjugates of $c$: restriction onto the original Galois group is surjective, and two conjugates of $c$ agreeing on the original field also agree on the abelian field and hence on the compositum. Thus $B(F)=B(G)$, taking $B(1)=1$.

If $F$ passes the determinant test, then $M(F)=M(G)<T$. For every irreducible factor $P$ of $G$, the logarithm of its Mahler measure is $\deg(P)h(\alpha)$ at any root. Summing (4) yields

```math
                         \deg G < D=32\ln(T)B^2\ln(4B)
```

when $G$ is nonconstant. The same degree bound holds if only the individual splitting fields of the irreducible factors of $G$ have conjugacy class size at most $B$, by applying (4) in each factor field before summing. Therefore (1) holds for this larger count as well. The number of possible monic squarefree $G$ through degree $D$ is at most $\exp(O_T(D/\ln(2D)))$ for $D\ge2$. Each contributes at most $D^2 C_{N-\deg G}$ to $W_T(N;B)$. The Boyd–Montgomery asymptotic $C_j\sim a j^{-3/4}e^{b_0\sqrt j}$ with $a,b_0>0$ gives $C_{N-h}=O(C_N)$ uniformly in $0\le h\le N$, by eventual monotonicity of the asymptotic comparison function. These facts prove (1), since $D/\ln(2D)=O_T(B^2)$. [Squarefree bounded-measure count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [Cyclotomic partition asymptotic](cyclotomic-partitions-and-the-last-exceptional-degree.md#two-finite-counts)

For fixed $B$ the finite sum $\sum_G w(G)^2C_{N-\deg G}$ is exact for all sufficiently large $N$. Here $G$ runs over monic squarefree products of noncyclotomic unit polynomials with $M(G)<T$ and $B(G)\le B$. Indeed the squarefree Gram error $\ln\sqrt{R_{N^2}(F)}-\ln M(F)$ is $O_T(\ln(2N)/N)$, uniformly in the padding $H$. Every $G$ on this finite list therefore passes after padding to sufficiently high degree. Dividing by $C_N$ and using $C_{N-h}/C_N\to1$ at fixed $h$ gives the limit $\sum_G w(G)^2$. [Uniform squarefree Gram error](cyclotomic-partitions-and-the-last-exceptional-degree.md#a-contribution-at-every-sufficiently-large-degree)

## Computing the count at six conjugates

At $b\le6$ take a fraction $f=1/6$ of the embeddings commuting with $c$, allowing equal repetitions of the full list of embeddings to realize the fraction exactly. In (3) use $n=9$ and $V=5056584744960000$. If $u\le\ln(6/5)/28< u_0=183/28000$, (3) would require

```math
       1\le (12u)^{72}V^2 9^{45}\exp(1440u)
          <(12u_0)^{72}V^2 9^{45} 3^{10}<1.
```

Consequently $h(\alpha)>\ln(6/5)/56$ for every noncyclotomic root of a counted $F$. This bounds the total noncyclotomic degree by 55. At measure below $6/5$, the census at this degree leaves only substitutions into the two Salem polynomials $L,S$ of degrees ten and eighteen and their reflections. Their measures exceed $7/6$, so at most one such factor occurs. All substitutions into these four polynomials are irreducible. [Exact census and substitution classification](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

For either positive Salem template $P$ of degree $2r$ and every $j\ge1$,

```math
                 B\big(P(X^j)\big)=B\big(P(-X^j)\big)
                        = r\,j/\gcd(2,j).                                 \tag{5}
```

The two fields have equal composita with $\mathbb Q(\mu_{2j})$, since a primitive $`2j`$th root rotates one full root set to the other. This proves the first equality. For the second, complex conjugation on the base roots fixes the real inverse pair and inverts all remaining pairs. Its $r$ conjugates correspond precisely to choosing the fixed pair. For a conjugate $\sigma c\sigma^{-1}$ above a given choice, on all fibers over the other base roots it acts by inversion, since $c$ does so on all the unit-circle fibers before transport. On the distinguished fiber it fixes the image $\sigma\beta$ of a positive real $`j`$th root $\beta$ of the exterior root. It inverts $\mu_j$, so this center determines its action on the entire fiber and by inversion also on the paired fiber. Two centers give the same action precisely when their quotient has square one. Irreducibility of $P(X^j)$ gives all $j$ choices in a prescribed fiber. This proves (5).

For $S$ the index is at least nine. For $L$ it is at most six precisely at $j=1,2$. The surviving noncyclotomic factors are $L(X),L(-X),L(X^2),L(-X^2)$. Each has ten classes of roots modulo torsion, which proves (2).

This gives a uniform Gram inequality on a class whose allowed conjugacy class size grows with degree. For every admissible polynomial $P$ of degree $d$, put $b=B(P)$. Then

```math
 b\le\max\!\left\{6,\sqrt{\frac{d}{3\ln d}}\right\}
 \quad\Longrightarrow\quad
 \frac{\Delta_{d^2}(P)}{\Delta_{d^2-1}(P)}\ge\frac{36}{25}.
```

Indeed if $b\le6$, the only admissible inputs of measure below $6/5$ are $L(X)$ and $L(-X)$. The substitutions with $j=2$ have a torsion quotient between roots. The exact degree-ten Gram test gives a ratio above $36/25$ for $L$, and reflection preserves the ratio by sign changes of rows and columns. Every other input here has $R_{d^2}(P)\ge M(P)^2\ge36/25$. If $6<b\le\sqrt{d/(3\ln d)}$, then $d\ge256$, by monotonicity of $d/\ln d$ for $d\ge8$. Thus $3\ln d\ge16$ and $4b\le\sqrt d$. Equation (4) gives $\ln M(P)>d/(32b^2\ln(4b))\ge3/16>\ln(6/5)$, as claimed. Hence any remaining exception must satisfy both $b>6$ and $3b^2\ln d>d$. [Admissibility and the exact degree-ten comparison](reading-the-degree-cutoff-from-a-determinant-count.md#an-exact-evaluation-on-an-infinite-family)

A different restriction captures a positive contribution on the original scale. Within each noncyclotomic irreducible factor, multiply the roots in each class of conjugates with root-of-unity quotient. These products have stable degree and preserve the factor's Mahler measure. Require conjugacy class size at most six only in the splitting field of each resulting polynomial. Its degree is then at most 55 by (3), so the same census leaves only substitutions of $L,S$ and their reflections. The class products at $P(X^j)$ are the base roots multiplied by the common sign $(-1)^{j-1}$. Hence the two $L$ templates satisfy this restriction at every $j$, and the two $S$ templates never do. The exact count for all sufficiently large $N$ is $200\sum_{j\ge1}C_{N-10j}$, with limit $20$ after normalization by $b_0/(2\sqrt N C_N)$. [Class-product reduction and template contributions](cyclotomic-partitions-and-the-last-exceptional-degree.md#calibrating-the-upper-bound-at-six-fifths)

Formula (5) also locates the known contribution as $B$ grows on the scale $\sqrt N$. In the normalization $b_0/(2\sqrt N C_N)$ the unrestricted four-template contribution tends to 56. At the cutoff $B(F)\le s\sqrt N$ for fixed $s\ge0$, the limit from these templates is

```math
                     56\left(1-\frac{e^{-b_0s}+e^{-2b_0s}}2\right).
```

Indeed for each template $d=2r$, the cutoff on $j/\sqrt N$ is $s/r$ for odd $j$ and $2s/r$ for even $j$. Each parity has density one half in the Riemann sum with weight $\exp(-b_0 d j/(2\sqrt N))$. [Unrestricted limit and Riemann sum](cyclotomic-partitions-and-the-last-exceptional-degree.md#a-contribution-at-every-sufficiently-large-degree)

```python
from fractions import Fraction
from math import factorial, prod

V = prod(factorial(j) for j in range(1, 9))
u0 = Fraction(183, 28000)
assert V == 5056584744960000 and 1440*u0 < 10
assert (12*u0)**72 * V**2 * 9**45 * 3**10 < 1
x = 28*u0
assert sum(x**j / factorial(j) for j in range(5)) > Fraction(6, 5)
```
