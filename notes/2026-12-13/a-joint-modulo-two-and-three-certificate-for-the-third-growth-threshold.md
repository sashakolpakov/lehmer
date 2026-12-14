# A joint modulo two and three certificate for the third growth threshold

Let $P$ be a monic irreducible reciprocal integer polynomial of degree $2n$
with a nontorsion root $\alpha$. Write $t=\alpha+\alpha^{-1}$,
$K=\mathbb Q(t)$, and $t_m=\alpha^m+\alpha^{-m}$.
If for some $1\le m\le n$ at least $3/8$ of the local degree of $K$ at
each of $2$ and $3$ has $t_m$ congruent to a rational integer modulo $p$,
then
```math
                          M(P)>1.1237 .
```
The modulus at a place $v$ is $p\mathcal O_{K_v}$. At an unramified place
the condition says exactly that the reduction of $t_m$ lies in
$\mathbb F_p$. The proportion weights $v$ by
$[K_v:\mathbb Q_p]/n$. The involution $\alpha\mapsto\alpha^{-1}$ of
$\mathbb Q(\alpha)$ and the equation $\alpha^2-t\alpha+1=0$ give
$[K:\mathbb Q]=n$.

## A test using just the polynomial

Let $F$ be the monic minimal polynomial of $t$, so that
$P(X)=X^n F(X+X^{-1})$. Set $C_0=2$, $C_1=Y$,
$C_{m+1}=YC_m-C_{m-1}$, hence $t_m=C_m(t)$. Define
```math
 g_p(m)=\frac1n\sum_{a\in\mathbb F_p}
    \deg\gcd\big(\overline F,\overline C_m-a\big).
```
This number belongs to $[0,1]$, including when $\overline F$ has repeated
factors. Write $r_p(m)$ for the larger of $g_p(m)$ and the local degree
proportion above. For every $m\ge1$,
```math
 67(\log 2)r_2(m)+43(\log 3)r_3(m)
 \le \log(3{,}500{,}000)+172\frac mn\log M(P).
 \tag{1}
```
In particular, the two gcd tests alone suffice for the $3/8$ criterion.
If $M(P)\le 1.12246213$ and $m\le n$, then
```math
 \frac{67(\log 2)r_2(m)+43(\log 3)r_3(m)}{67\log 2+43\log 3}
 \le \frac{\log(3{,}500{,}000)+172\log(1.12246213)}
          {67\log 2+43\log 3}<0.372952.
```
Thus more than $`62.7048\%`$ of the weighted degree must escape detection
at every one of these times. This uses the upper endpoint of the
[three-doubling transfer](the-exact-rate-threshold-for-three-consecutive-subset-sum-doublings.md).

## A positive fraction of the original powers

Let $q$ be the input prime, $N=\lceil\log_2 q\rceil$, $a=\lfloor\log_2 N\rfloor\ge6$, and let $x$ have order at least $N$ in $\mathbb F_q^\times$. If the $a$ positions have a binary collision, choose a signed difference witnessing it, remove its initial monomial, and take a monic irreducible factor $P$ vanishing at $x$ modulo $q$. Suppose $P$ is reciprocal and passes the two $3/8$ gcd tests above at one common time $m\le\deg(P)/2$. Then at least $2a/45$ of the **original positions** have all subset sums distinct. This also holds if the entire list is collision-free. In particular the retained positions satisfy the weighted cap at every residue simultaneously.

For a nontorsion unit of logarithmic measure $H$, let $D_L$ be the greatest number of dissociated positions at width $L$. For each positive integer $k$,

```math
 \frac{D_L}{L}\ge\frac1k
 \left(\frac12-\sqrt{\frac{\ln2}{2}}\,
              \exp\!\left[-\frac{e^{2kH}-1}{4}\right]\right).
 \tag{2}
```

To prove this, take the minimal polynomial of the unit and use fair signs in a suffix of any length. Let $w$ be the orthogonal projection of the first coordinate vector onto the space of real polynomial multiples of that polynomial in the suffix. Put $`t=\|w\|^2=w_0\le e^{-2H}`$. The inequality follows from $|A(0)|\le M(A)$ and $`M(PA)\le\|PA\|_2`$ for the coefficient vector of each multiple, since $|P(0)|=1$. The suffix sum determines $R=\langle e_0-w,\epsilon\rangle$. For $t>0$ the independent signs $\epsilon_0\epsilon_j$ for $j>0$ give

```math
 \mathbb E e^{-\epsilon_0 R/t}\le \exp[-(1-t)/(2t)].
```

Indeed the exponential moment is a product of hyperbolic cosines bounded by $\cosh u\le e^{u^2/2}$, with $\sum_{j>0} w_j^2=t-t^2$. Predict the first sign with logistic score $(2\ln 2)R/t$. The true conditional entropy is at most the expected logarithmic loss. The function $z\mapsto\ln\ln(1+e^z)$ is concave, since its derivative $u/((1+u)\ln(1+u))$, $u=e^z$, decreases by $\ln(1+u)<u$. Its tangent at zero gives

```math
 \ln(1+e^z)\le(\ln2)e^{z/(2\ln2)}.
```

Hence the conditional entropy costs at most $\eta=(\ln2)\exp[-(e^{2H}-1)/2]$ per sign. At $t=0$ the sign is read exactly. The entropy chain rule gives at least $L(\ln2-\eta)$ nats in the sum. Lexicographically first binary representatives and the Sauer–Shelah bound give at most $\sum_{j\le D_L}\binom Lj$ endpoints. If $D_L/L\le1/2$, the binary entropy bound on this sum and $\ln2-h(u)\ge2(1/2-u)^2$ give $D_L/L\ge 1/2-\sqrt{\eta/2}$. This proves (2) at $k=1$. Applying power amplification to this bound proves (2) at all $k$ even when powering lowers the field degree. [Projection, binary representatives and proof of power amplification](decoding-a-binary-power-cube-from-its-real-relation-space.md)

Use $k=9$. The exact inequalities

```math
 (11237/10000)^{18}>163/20,\qquad
 \sum_{j=0}^{9}(143/40)^j/j!>35,\qquad \ln2<7/10
```

give $(\ln2)\exp[-(M(P)^{18}-1)/2]<1/50$. Thus the parenthesis in (2) exceeds $2/5$. At the input width $a$, every signed collision at $x$ lifts to the chosen $P$, and the reverse implication follows by reduction. The nontorsion and exact lifting assertions here hold at every input with $a\ge6$ by the short resultant bound. This transfers the $2/45$ fraction. The universal question is whether an absolute positive fraction holds also for inputs whose collision factors miss these tests. [Exact transfer on the original prime list](totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md)

There is also a consequence at **every** admissible input, without testing a gcd. Write $D(p,x)$ for the largest dissociated size on the original $a$ sites, using $p$ for the input prime. Then

```math
 \liminf_{p\to\infty}\ \min_{\mathop{\rm ord}_p(x)\ge\lceil\log_2p\rceil}
 \frac{D(p,x)}{a}\left(\frac{\ln a}{\ln\ln a}\right)^3
 \ \ge\ \frac{9}{4\ln3}
       \left(\frac12-e^{-2}\sqrt{\frac{\ln2}{2}}\right)>0.86.
```

Indeed take $k=\lceil\ln3/H\rceil$ in (2). The parenthesis is at least $1/2-e^{-2}\sqrt{(\ln2)/2}$. Along any subsequence with bounded scaled fraction one must have a collision and $H\to0$. The factor degree $d<a$ tends to infinity, since integral unit polynomials of bounded degree and bounded measure form a finite set. Louboutin's asymptotic height bound gives $H\ge(9/4-o(1))(\ln\ln d/\ln d)^3$. The function $\ln\ln d/\ln d$ is eventually decreasing and $kH\to\ln3$. This proves the inequality uniformly. Its unscaled lower bound still tends to zero. [Louboutin's bound as stated in Smyth's survey, Section 4](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

## The auxiliary polynomial

Take $Q(Y)=A(Y^2)$, where $A(z)$ is the product of the following factors
raised to the indicated powers.

| Factor of $A(z)$ | Exponent |
| --- | ---: |
| $z-4$ | 18 |
| $z$ | 13 |
| $z-1$ | 24 |
| $z-2$ | 5 |
| $z^2-3z+1$ | 1 |
| $z-3$ | 17 |
| $z^3-6z^2+9z-1$ | 1 |
| $z^2-4z+1$ | 2 |

The degrees of $A$ and $Q$ are $86$ and $172$. The roots of the respective
factors are $2+2\cos(2\pi b/k)$ for $b$ coprime to $k$, with
$k=1,2,3,4,5,6,9,12$ in table order. Thus each root of $Q$ is the sum
of a root of unity and its inverse. In particular $Q(t_m)\ne0$.

After substituting $z=Y^2$, split $Y^2-4$, $Y^2$, $Y^2-1$ into their
linear factors, split $Y^4-3Y^2+1=(Y^2-1+Y)(Y^2-1-Y)$, and split
$(Y^3-3Y)^2-1$ into two cubic factors. Keep all other factors in the
form displayed. For a residue $a$ let $k_{p,a}$ count these integer
factors $q$, with multiplicity, for which $q(a)=0\pmod p$.
Direct evaluation gives the following complete list.

| $p$ | $a$ | Contributions | $k_{p,a}$ |
| ---: | ---: | --- | ---: |
| 2 | 0 | $2\cdot18+2\cdot13+5$ | 67 |
| 2 | 1 | $2\cdot24+17+2$ | 67 |
| 3 | 0 | $2\cdot13+17$ | 43 |
| 3 | $1,-1$ | $18+24+1$ | 43 |

At any place where $t_m\equiv a\bmod p\mathcal O_{K_v}$, each contributing
factor belongs to $p\mathcal O_{K_v}$. Its contribution to the
$p$-adic valuation of the absolute norm is at least $[K_v:\mathbb Q_p]$.
Summing the table gives the lower bound $k_{p,0}$ times the retained local
degree.

For the gcd test, multiplication by $q(C_m(Y))$ on $\mathbb Z[Y]/(F)$
has determinant $N_{K/\mathbb Q}(q(t_m))$. Its valuation at $p$ is at
least its nullity modulo $p$, by Smith normal form. The nullity is
$\deg\gcd(\overline F,\overline q(\overline C_m))$. For all distinct
$a$ counted by $q$, the polynomials $\overline C_m-a$ are pairwise
coprime and their product divides $\overline q(\overline C_m)$. The
nullity therefore bounds the sum of the corresponding gcd degrees.
Summing over the factors $q$ proves the lower bound $`k_{p,0}\,n g_p(m)`$
on the same valuation. One can take the stronger bound at each prime.

On the complex unit circle $X^{172}Q(X+X^{-1})$ has absolute value
below $3{,}500{,}000$ by the certificate below. Applying the maximum
modulus principle to the unit disk with $X=z^{-1}$ gives
$`|Q(z+z^{-1})|\le 3{,}500{,}000\,|z|^{172}`$ whenever $|z|\ge1$.
For each reciprocal pair of roots of $P$, take the member $w$ with
$|w|\ge1$ and put $z=w^m$. Multiplication over the $n$ pairs yields
```math
    |N_{K/\mathbb Q}Q(t_m)|\le 3{,}500{,}000^n M(P)^{172m}.
```
The norm is a nonzero integer. Combining this upper bound with both prime
divisibilities proves (1).

## Integer check of the constants

On the interval $[j/N,(j+1)/N]$, Horner evaluation encloses a degree-$`h`$
factor in an interval of denominator $N^h$. Every interval endpoint for
the variable is nonnegative. The following calculation uses integer
operations throughout. The largest interval upper bound, rounded up to an
integer, is $3{,}481{,}451$.

```python
from math import prod

factors = [
    ((1, -4), 18), ((1, 0), 13), ((1, -1), 24), ((1, -2), 5),
    ((1, -3, 1), 1), ((1, -3), 17), ((1, -6, 9, -1), 1),
    ((1, -4, 1), 2),
]

def upper(coefficients, j, N):
    low = high = coefficients[0]
    denominator = 1
    for coefficient in coefficients[1:]:
        low = min(j * low, (j + 1) * low)
        high = max(j * high, (j + 1) * high)
        denominator *= N
        low += coefficient * denominator
        high += coefficient * denominator
    return max(abs(low), abs(high))

N = 8192
bound = max(prod(upper(factor, j, N) ** exponent
                 for factor, exponent in factors) for j in range(4 * N))
assert (bound + N**86 - 1) // N**86 == 3481451
D = 2**67 * 3**43
assert D**3 * 10000**(172 * 8) > 3500000**8 * 11237**(172 * 8)
from fractions import Fraction

def log_series(z):
    terms = 16
    low = 2 * sum(z**(2*j + 1) / (2*j + 1) for j in range(terms))
    error = 2 * z**(2*terms + 1) / ((2*terms + 1) * (1 - z*z))
    return low, low + error

log2_low, log2_high = log_series(Fraction(1, 3))

def log_interval(a, b=1):
    h = 0
    while a >= 2*b:
        b *= 2
        h += 1
    low, high = log_series(Fraction(a-b, a+b))
    return low + h * log2_low, high + h * log2_high

upper_cost = log_interval(3500000)[1] + 172 * log_interval(112246213, 10**8)[1]
lower_weight = 67 * log2_low + 43 * log_interval(3)[0]
assert 125000 * upper_cost < 46619 * lower_weight
```

## How many congruence classes the test covers at the longest time

For every $b\ge1$, set $n=m=8b$ and $U=C_b$. In characteristic two,
$C_{8b}=U^8$. In characteristic three use the integral identity
```math
 C_{8b}-2=U^2(U^2-4)(U^2-2)^2.
```
Choose any monic trace polynomial $F$ of degree $8b$ with
$U^3\mid\overline F$ at $2$ and $U^2(U-1)\mid\overline F$ at $3$.
Each prescribed divisor has degree $3b$ and divides $C_{8b}-a$ for
one scalar $a$ at the indicated prime. Both gcd proportions are at
least $3/8$. The free monic cofactors of degree $5b$ give $6^{5b}$
distinct trace-polynomial classes modulo $6$.

In fact $\gg 6^{5b}/b^2$ classes attain $g_2=g_3=3/8$ exactly. For each
prime choose an irreducible cofactor of degree $5b$ coprime to
$\prod_{a\in\mathbb F_p}(C_{8b}-a)$. That product has degree $8bp$,
so at most $\lfloor8p/5\rfloor$ choices are forbidden. The number of
monic irreducibles of degree $5b$ is asymptotic to $p^{5b}/(5b)$. Indeed,
among the $p^{5b}$ elements of $\mathbb F_{p^{5b}}$, at most
$\sum_{j\le5b/2}p^j$ belong to proper subfields, and each element of
full degree belongs to a conjugacy class of size $5b$.

Every listed class has infinitely many irreducible nontorsion reciprocal
lifts of degree $2n$. Take $w$ of order $5^n+1$ in
$\mathbb F_{5^{2n}}^\times$. Each proper subfield has degree at most
$n$, so $w$ has degree $2n$. Its trace $w+w^{-1}$ belongs to
$\mathbb F_{5^n}$ and has degree $n$, since $w$ is quadratic over its
trace field. Prescribe $F$ modulo $5$ to be the minimal polynomial of
that trace. The Chinese remainder theorem gives monic integral lifts
of all three conditions. Each $X^n F(X+X^{-1})$ is irreducible modulo
$5$, hence over $\mathbb Q$. Subtracting arbitrary sufficiently large
positive multiples of $30$ from the constant term of $F$ makes
$F(3)<0$, hence supplies a real trace root greater than $3$.
The open question is whether units below the third-test ceiling can
escape the two local tests for all $m\le n$.
