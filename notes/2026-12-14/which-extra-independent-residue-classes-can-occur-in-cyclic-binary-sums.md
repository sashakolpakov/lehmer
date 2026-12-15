# Which extra independent residue classes can occur in cyclic binary sums?

At a prime $p$, let $x$ have order at least $n=\lceil\log_2 p\rceil$, and put $a=\lfloor\log_2 n\rfloor$. For a set of positions $I$ write $S_I$ for all sums of subsets of $`\{x^i:i\in I\}`$, with positions counted separately. Suppose two words on $[0,a)$ give the same sum. Call an integer $t\ge1$ an **independent split** if

```math
 |S_{[0,a)}|=\prod_{j=0}^{t-1}|S_{\{i\lt a:\ i\equiv j\pmod t\}}|.
```

This equality says the total determines all the class subtotals. The independent splits are exactly the divisors of one integer $g<a$. Let $P$ be the irreducible polynomial lifting all binary word equalities at $x$. Write $P(X)=P_0(X^h)$ with $h$ maximal, and put $D=\deg P_0$, $m=\lceil a/h\rceil$ and $L=\max(16,\ln(6D))$. The signed lifting argument below applies for $a\ge7$. Then $h\mid g$; the integer of interest is the **extra factor** $q=g/h$.

If $m\ge 10^6DL^4$ and **any prime at most 1000 divides $q$**, then $M(P)>6/5$. The original $a$ positions have more than $e^{0.182a}$ distinct sums and admit a selection of more than $a/25$ positions with all sums distinct. This also gives the nonempty weighted subset bound on that selection. At the same width, $q\ge3L^3/4$ suffices for the same conclusions. In particular, throughout these classes the degree series counting polynomials with square-width Gram ratio at most $36/25$ is zero, since that ratio is at least $M(P)^2$. These tests exclude no genuine substitution $X\mapsto X^h$.

More generally, for $q>1$ let $\ell$ be its smallest prime divisor. Under the same width hypothesis,

```math
 \ln M(P)\ \ge\ H_\ell:=
   \min\!\left(\ln(6/5),\frac{1.49}{\ln(7\ell)}\right),\qquad
 \ln|S_{[0,a)}|\ge\frac{1999}{2000}a H_\ell.                 \tag{1}
```

Each fixed finite menu of these primes therefore has a uniform positive rate. The case $q=1$ includes the original unbounded-degree difficulty. Earlier results reduce the problem to one observed gcd at the same prime, or construct particular squarefree twists with spacing gcd one. Here an observed split at a single sufficiently long width bounds the measure and restricts the entire extra factor, including its prime powers. [Same-prime gcd reduction](one-gcd-class-at-the-original-prime-with-a-bound-at-every-order-drop.md) · [Squarefree twist construction](../2026-12-13/how-many-squarefree-twists-survive-the-test-on-minimal-signed-returns.md) · [Gram and measure inequality](what-is-finite-in-the-determinant-gap.md)

## From the finite endpoint counts to a field index

A nonempty signed return is minimal if none of its proper nonempty signed subsums vanishes with those signs. Every return decomposes into disjoint minimal ones. An independent split is equivalent to every minimal return lying wholly in one class: a minimal return crossing classes gives two different tuples of subtotals with the same total. Thus $g$ is exactly the gcd of spacings within minimal returns. It can be determined from the product of cardinalities above for $1\le t<a$. To compute each class support, start with $`U=\{0\}`$ and update $U$ to $U\cup(U+x^i)$ for its successive positions. Every intermediate support is a subset of the full support, so testing all splits uses $O(a^2|S_{[0,a)}|)$ group additions and membership operations.

Choose an irreducible marked factor $P$ of one signed return, trimming off monomials and normalizing to be monic. It is a unit polynomial, $\deg P<a$ and $M(P)\le\sqrt a$ by Jensen and Parseval. For every other signed word $W$ of width $a$, a nonzero resultant has absolute value at most $a^{\deg P}M(P)^{a-1}<p$ for $a\ge7$. So $W(x)=0$ precisely when $P\mid W$. In particular every binary fiber and every restricted fiber agrees at any complex root $\alpha$ of $P$. A cyclotomic marked factor of degree below $a$ would have order at most $2(a-1)^2<n$. Two distinct marked factors are impossible. All their roots have modulus less than two by the leading term of a signed host. Their nonzero resultant would be divisible by $p$ and of absolute value less than $4^{(a-1)^2}<p$ for $a\ge7$. [Original short-width lifting and uniqueness](a-19-position-test-for-the-high-degree-mahler-count.md#what-one-prime-certifies)

Set $\beta=\alpha^h$ and $H=\ln M(P_0)=\ln M(P)>0$. The extension over $\mathbb Q(\beta)$ has degree $h$ by irreducibility. Thus the $h$ classes are independent, and each minimal return in the original word lies in one of them. After division of its spacings by $h$ it is a minimal return at $\beta$ of width at most $m$. Conversely every such return appears in the longest class, starting at zero. Hence $q$ is precisely the spacing gcd in the first $m$ powers of $\beta$. All remaining arguments also apply directly to any primitive-in-exponents algebraic unit $\beta$ at a colliding native width $m$.

Put $K=\mathbb Q(\beta)$, $E=\mathbb Q(\beta^q)$, $e=[K:E]$ and $G=\ln M(\beta^q)=qH/e$. Over $F=E(\mu_q)$, adjoining $\beta$ splits $X^q-\beta^q$. Its Galois group over $F$ acts on $\beta$ by the rotations in some subgroup $\mu_j\subseteq\mu_q$. If $j>1$, all $j$ rotations of $\beta$ are conjugate to $\beta$. Transporting by absolute Galois automorphisms shows that the full root set of $P_0$ is a union of full $\mu_j$-orbits. The polynomial would be a product of factors $X^j-c$ and hence a polynomial in $X^j$, contradicting the choice of $h$. Therefore $K\subseteq E(\mu_q)$ and $e\mid\varphi(q)$.

For a unit $z$ write $Y_s(z)$ for its ordinary binary support at length $s$, with $Y_0=1$. Use the following degree-uniform native estimate with $\Theta(t)=\sum_{k\in\mathbb Z}e^{-tk^2}$:

```math
 \frac{\ln Y_s(z)}s\ge B(\ln M(z)),\quad
 B(v)=\sup_{r\ge1,\ r\in\mathbb Z}
 \left(v-\frac{\ln\Theta(\pi^2r e^{-2rv})-\ln\Theta(\pi^2r)}r\right).
                                                                    \tag{2}
```

This is the finite Gaussian collision bound with its nonnegative rank contribution dropped, followed by Cauchy–Schwarz. The estimate applies at each $s\ge1$, also when powers of $z$ have lower degree. The function inside the supremum equals $r^{-1}\ln[\Theta(1/r)/\Theta(e^{2rv}/r)]$ by Poisson summation, so $B$ increases. [Finite bound (3) and the power-field choice](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

In the $m$-site word at $\beta$, the $q$ class supports form an exact Cartesian product. Their lengths sum to $m$ and each is read at $\beta^q$. Applying (2) in every class and the embedding box upper bound at $\beta$ gives

```math
 B\!\left(\frac{qH}{\varphi(q)}\right)\le B(G)
 \le \frac{\ln Y_m(\beta)}m
 \le H+\Delta,\qquad \Delta=\frac{D\ln(6m)}m \quad(m\ge D).          \tag{3}
```

The first two inequalities hold at every colliding width. In particular an observed rate strictly below $B(2H)$ forces $e>q/2$ without a width requirement. [Finite power-basis box count](two-binary-polynomial-divisibility-tests-at-each-original-width.md#what-one-width-proves-about-every-degree-up-to-a-cutoff)

## An explicit cutoff and the surviving cyclotomic field

Every nontorsion algebraic unit of degree at most $D$ has logarithmic measure greater than $1/(4L^3)$. Voutier gives the lower bound $\tfrac14(\ln\ln b/\ln b)^3$ at degree $b\ge3$. For $3\le b\le15$ the ratio is at least $\ln\ln3/\ln3>1/16$ by monotonicity there; for $b\ge16$ use $\ln\ln b>1$. A nontorsion quadratic unit has measure at least the golden ratio by its integral trace and norm. The function $\ln(6m)/m$ decreases in our range, and $L+4\ln L+\ln(10^6)\le3L$ for $L\ge16$. Thus $\Delta\le3\cdot10^{-6}/L^3$, in particular $\Delta\le12\cdot10^{-6}H$. [Voutier's explicit bound](https://arxiv.org/abs/1211.3110)

For $0\le v\le 19/100$ we have $B(v)\ge(1999/2000)v$. In (2) take $r=3$ and put $t=3\pi^2 e^{-6v}>9$. The loss numerator $f(v)=\ln\Theta(t)-\ln\Theta(3\pi^2)$ is convex on this interval. Indeed $`f'(v)=6t\,\mathbb E_t[k^2]`$ for the normalized Gaussian weights. The derivative of $t\mathbb E_t[k^2]$ in $t$ is $`\mathbb E_t[k^2]-t\mathop{\mathrm{Var}}_t(k^2)<0`$, since $\mathbb E_t[k^2]<1/2$ there and $`\mathop{\mathrm{Var}}_t(k^2)\ge \mathbb E_t[k^2](1-\mathbb E_t[k^2])`$. The mean bound follows directly from $2\sum_{k\ge1}k^2e^{-9k}<1/2$. Hence $f(v)/v$ increases, and at $v=19/100$ we have $f(v)\le 2/(e^9-1)<2/7999$. Dividing by $3v$ proves the claimed relative bound.

Suppose now $H\le\ln(6/5)$ and $q>1$. From (3), $B(G)\le(1+12\cdot10^{-6})H<B(19/100)$. Thus $G<19/100$ and $e/q=H/G>999/1000$. Since $e\mid\varphi(q)$, we have $e=\varphi(q)>q/2$, $q$ is odd and $K=E(\mu_q)$ with its full group $(\mathbb Z/q\mathbb Z)^\times$ over $E$. For any prime $\ell\mid q$, $\varphi(q)/q\le1-1/\ell$ now implies $\ell>1000$.

Let $\sigma$ act on $\mu_q$ by inversion, choose a primitive $\zeta\in\mu_q$ and write $\sigma\beta/\beta=\zeta^u$. Choose $2t\equiv u\pmod q$, possible since $q$ is odd. Then $\eta=\zeta^t\beta$ is fixed by $\sigma$. For every $\tau\in\mathrm{Gal}(K/E)$ the quotient $\tau\eta/\eta\in\mu_q$ is fixed by $\sigma$ by commutativity, hence equals one. Thus $\eta\in E$, $\mathbb Q(\eta)=E$ since $\eta^q=\beta^q$, and equality of absolute heights gives $\ln M(\eta)=H/\varphi(q)$. By the degree bound $\varphi(q)<4HL^3$. This proves $q<(1000/999)4HL^3<3L^3/4$. In particular under the cutoff the number of prime factors with multiplicity satisfies $\Omega(q)<3\ln L/\ln1000$.

For (1), notice $G-H=(q-\varphi(q))\ln M(\eta)\ge\ln M(\eta)$, so $\Delta\le12\cdot10^{-6}(G-H)$. In (2) take $r$ nearest $1/(2G)$. Then $s=2rG\in[0.81,1.19]$, $rG>0.4$ and $s e^{-s}>0.33$. Therefore $t=\pi^2 r e^{-2rG}>1.5/G$. Summing the theta tail gives $(G-B(G))/G\le 6 e^{-1.5/G}$. Move $\Delta$ to the left in (3) and use $H/G>999/1000$ to get $1/\ell\le(G-H)/G\le7e^{-1.49/H}$. This proves the measure bound. Equation (2) at $\alpha$, monotonicity and exact modular transfer give the second inequality of (1). If $H>\ln(6/5)$ this gives more than $0.182a$ nats since $(1999/2000)\ln(6/5)>0.182$.

There is a sharper restriction on the prime factors as $H$ tends to zero at these widths. Put $\kappa=\pi^2/(2\mathrm e)$. At the same nearest integer $r$ one has $r e^{-2rG}=1/(2\mathrm e G)+O(G)$ by Taylor expansion at the stationary point. Thus $(G-B(G))/G=O(e^{-\kappa/G})$. Absorbing $\Delta$ against $G-H$ as above gives $1-H/G=O(e^{-\kappa/G})$ and therefore $1/H-1/G=o(1)$. It follows that $\ln\ell\ge\kappa/H-O(1)$. Combining $q\ge\ell^{\Omega(q)}$ with $q<3L^3/4$ shows that every such sequence with $q>1$ and $H\to0$ satisfies $\liminf H\ln\ln D/\Omega(q)\ge\pi^2/(6\mathrm e)$. [Gaussian stationary-point estimate](../2026-12-13/how-many-squarefree-twists-survive-the-test-on-minimal-signed-returns.md)

Finally the shattering bound gives $Y_a(\alpha)\le\sum_{j\le b}\binom aj$ for $b$ the maximum size of a dissociated selection. The binary entropy in nats at $1/25$ is less than $0.182$, proving the stated fraction. For inputs whose powers all generate $\mathbb Q(\beta)$, one has $e=1$ for every $q$. Under $H\le\ln(6/5)$ the same proof forces $q=1$ at the specified width. The general bound (1) tends to zero if the smallest extra prime tends to infinity. [Binary support and the dissociated rank](which-short-signed-relations-suffice-for-the-cyclic-subset-sum-bound.md#an-absolute-comparison-on-the-original-prime-prefix)

The following rational checks verify the numerical margins. The exponential upper bound sums the Taylor series through the specified order and bounds the remaining terms by a geometric series.

```python
from fractions import Fraction as F
from math import factorial

def exp_lower(x, n):
    return sum(x**j / factorial(j) for j in range(n + 1))

def exp_upper(x, n):
    return exp_lower(x, n) + x**(n+1) / factorial(n+1) / (1 - x/(n+2))

assert 3 * F(314,100)**2 > 9 * exp_upper(F(114,100), 12)
assert exp_lower(F(9), 32) > 8000
assert F(2,7999) < 3 * F(19,100) / 2000
assert exp_lower(F(183,1000), 4) > F(6,5)
assert exp_upper(F(182,1000) * F(2000,1999), 12) < F(6,5)
assert F(25**25,24**24) < exp_lower(F(455,100), 12)
assert F(1999,2000)/(1 + F(12,10**6)) > F(999,1000)
assert F(1000,999) * 4 * F(183,1000) < F(3,4)
for s in (F(81,100), F(119,100)):
    assert s > F(33,100) * exp_upper(s, 12)
assert F(33,100) * F(314,100)**2 / 2 > F(3,2)
```
