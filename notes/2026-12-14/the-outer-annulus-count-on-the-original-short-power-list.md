# The outer annulus count on the original short power list

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $x$ have multiplicative order at least $n$ modulo $p$. For $t>0$, let $F_t(p,x)$ be the fraction of the $p$ eigenvalues of the walk with steps $1,x,\ldots,x^{a-1}$ in the closed outer annulus of width $e^{-2ta}$. Explicitly, with $e_p(y)=\exp(2\pi i y/p)$,

```math
 F_t(p,x)=\frac1p\#\left\{\xi\in\mathbb F_p:
       \left|\frac1a\sum_{j=0}^{a-1}e_p(\xi x^j)\right|\ge 1-e^{-2ta}\right\}.
```

Write $H(\alpha)=\ln M(\alpha)$ and $d(\alpha)=[\mathbb Q(\alpha):\mathbb Q]$ for an algebraic unit $\alpha$. The Mahler measure of a monic polynomial is the product of the larger of one and each root's absolute value, counting multiplicity. For every fixed $t>0$,

```math
 \lim_{n\to\infty}\ \min_{\substack{2^{n-1}\lt p<2^n
                            \\ {\rm ord}_p(x)\ge n}}
      \frac{-\ln F_t(p,x)}{a}
  = J(t)
  =\min\left(\ln 2+t,\ \inf_{\alpha}\big(H(\alpha)+td(\alpha)\big)\right),       \tag{1}
```

where $\alpha$ ranges over the algebraic units that are not roots of unity. The lower bound on the rate holds at **every** eligible prime and multiplier. A multiplier realizing the matching rate exists in **every sufficiently large prime dyad**. The equality of the dyadic rates persists if the order cutoff is raised to $p^\eta$ for any fixed $0<\eta<1/2$.

At each fixed $t$ the minimization is finite: a contender has degree at most $(\ln 2+t)/t$ and measure at most $2e^t$, which bound all the integer coefficients by the elementary symmetric functions. The rational multiplier $2$ supplies the first term. Its contribution can be decisive on this short list, where the number of characters is doubly exponential in the number of steps in the generating list. As $t\downarrow0$, $J(t)$ decreases to the infimum of logarithmic Mahler measures over nontorsion units. A positive lower bound uniform in $t$ remains open. The analogous longer-list binary-product observable reaches a ceiling from the single trivial character. [Longer-list count and degree penalty](../2026-12-13/the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md) · [An unpenalized moment on the original short list](weighted-packing-on-incomplete-power-progressions-of-subpower-length.md)

## From an annulus to an ordinary digit count

Put $w=a^{-1}\sum_{j<a}e_p(\xi x^j)$. The sum of the squared distances of the $a$ phases from $w$ is $a(1-|w|^2)$. On the annulus each phase lies within $`\sqrt{2a}\,e^{-ta}`$ of $w$. Consecutive differences on the unit circle therefore imply

```math
       \big\|\xi(x-1)x^j/p\big\|_{\mathbb R/\mathbb Z}
                      \le \epsilon=\sqrt{2a}\,e^{-ta},\qquad 0\le j\lt a-1 .
```

Multiplication by $x-1$ permutes the frequencies. Choose $B=\lfloor e^{ta}/a^2\rfloor$ and let $A$ be the distribution of the sum of independent uniform digits $0,\ldots,B-1$ on any subset of the first $a-1$ positions. At those permuted frequencies each one-digit Fourier factor has real part at least $1-O((B\epsilon)^2)$, from the cosine bound. Thus $|\widehat A|^2\ge 1-o(1)$ there, since $a(B\epsilon)^2=o(1)$. Parseval gives

```math
 F_t(p,x)\le (1+o(1))\sum_y A(y)^2\le(1+o(1))\max_y A(y).             \tag{2}
```

The same proof works for any alphabet size between two and $B$. Every error here is uniform in the multiplier.

Fix an integer $r$ with $rt>\ln2+t$. If the first $r$ powers distinguish all $B$-ary words, (2) gives a rate at least $rt-o(1)$. Otherwise a nonzero word difference of degree less than $r$ and height less than $B$ vanishes at $x$. Remove its initial power of $T$ and its content, both invertible at this mark. Choose a primitive integer irreducible factor $P$ of it that vanishes at $x$ modulo $p$. The degree $d$ is less than $r$, the constant term is nonzero, and $M(P)\le rB$ by multiplicativity and the elementary bound by the coefficient one-norm of the original difference. For primitive nonmonic polynomials the Mahler measure includes the absolute leading coefficient.

Every equality of $B$-ary words on the first $a-1$ sites now lifts to divisibility by $P$ over the integers. Indeed for their difference $V$, any nonzero integral resultant would be divisible by $p$ and have absolute value at most $(a B)^d M(P)^a=\exp(O_t(a^2))<p$, by the product over the roots of $P$. Gauss's lemma gives integral divisibility. The reverse implication holds by reduction.

If the leading coefficient of $P$ has magnitude $b\ge2$, count the words in a fiber from the highest place down. Conditional on the higher digits, two possible next digits differ by a multiple of $b$, from the leading coefficient of their difference. There are at most $\lceil B/b\rceil$ choices at each of the first $a-1-d$ steps. The last $d$ digits are then determined, since a nonzero polynomial of degree below $d$ cannot be a multiple of $P$. Counting from the low end gives the same bound when the constant term has magnitude at least two, by reversing every polynomial. Accordingly the largest atom is at most

```math
     B^{-d}(1/2+1/B)^{a-1-d}.
```

This gives a rate at least $\ln2+dt-o(1)$. All remaining $P$ are monic units after sign normalization. Cyclotomic factors of bounded degree have bounded order and are excluded for large $n$. Fix an integer $K>2e^t$. If any root of $P$ has modulus at least $K$, all $K$-ary sums have distinct values at this root: in a nonzero difference the highest power strictly dominates the sum of all preceding terms. By the lift the same holds at $x$. Using (2) with the alphabet of size $K$ gives a rate at least $\ln K-o(1)$. These steps hold for moving $P$ without constants depending on its coefficients.

What remains is a finite collection of fixed nontorsion monic units $P$ with degree less than $r$ and all roots of modulus below $K$. We compute the rate separately at each, with estimates uniform on that finite collection.

## Counting characters at a fixed polynomial

Fix one such irreducible $P$, a prime and a reducing root $x$. With $d=\deg P$ form the lattice

```math
 \Lambda=\mathbb Z^d+\frac{(1,x,\ldots,x^{d-1})}{p}\mathbb Z,\qquad
 \det\Lambda=1/p .
```

Use any integer lifts of the entries. Its $p$ classes modulo $\mathbb Z^d$ are exactly the first $d$ phase coordinates of the characters. Let $T$ be the integral companion map shifting one $d$-term recurrence state to the next. It maps $\Lambda$ into itself, since modulo $\mathbb Z^d$ it multiplies the displayed generator by $x$.

The covering radius of $\Lambda$ in the maximum norm is $O_P(p^{-1/d})$. Indeed partition the unit cube into fewer than $p$ equal boxes of side $O_d(p^{-1/d})$. Two of the $p$ distinct points lie in the same box. Their difference is a nonzero rational $v\in\Lambda$ of that norm. The vectors $v,Tv,\ldots,T^{d-1}v$ are independent over the rationals: otherwise a polynomial of degree less than $d$ annihilates $v$, whereas it is relatively prime to $P$ and $P(T)=0$. All these vectors have norm $O_P(p^{-1/d})$. The parallelepiped they generate covers space by translates and bounds the covering radius of the containing lattice.

Write a real recurrence sequence uniquely as $u_j=\sum_{P(\lambda)=0} c_\lambda\lambda^j$, pairing coefficients at conjugate roots and taking real coefficients for real roots. The Vandermonde change of coordinates between $(u_0,\ldots,u_{d-1})$ and $(c_\lambda)$ is fixed and invertible. In the upper bound, take the centered lifts of the $a-1$ difference phases. Since $`\|P\|_1\epsilon<1`$, each integral carry from the recurrence is zero. The first and last $d$ centered coordinates all have magnitude at most $\epsilon$. Inverting both Vandermonde systems gives

```math
       |c_\lambda|\ \ll_P\ \epsilon \min(1,|\lambda|^{-a}) .
```

The constants absorb the bounded offset in the final $d$ positions. This bounds the starts by the linear image of a product of intervals and disks of volume $O_P(\epsilon^d M(P)^{-a})$. Conversely take the **original** (undifferenced) starting coordinates from the image of the product with radii $c_d e^{-ta}\min(1,|\lambda|^{-a})$ for a sufficiently small $c_d>0$. All $a$ recurrence entries then have absolute value at most $d c_d e^{-ta}$. Their phases have real parts at least $1-e^{-2ta}$, so every such lattice start gives a counted character. The inner body's volume is $\gg_P e^{-tda}M(P)^{-a}$.

Both bodies lie in the interior of the centered fundamental cube for large $a$, and their inradii are at least $\exp(-O_{P,t}(a))$. The lattice covering radius is negligible compared with either inradius at the prescribed width. For clarity, choose Euclidean Voronoi cells of volume $1/p$ and radius $O_P(p^{-1/d})$. For a centered convex body of inradius $b$, thickening or shrinking by this cell radius changes the volume by a factor between $(1-O_P(p^{-1/d}/b))^d$ and $(1+O_P(p^{-1/d}/b))^d$. Bounding the lattice count by the cells gives $p$ times the volume up to a factor $1+o(1)$. The comparison therefore proves, at every reducing root of the fixed unit,

```math
     -\ln F_t(p,x)= a\big(H(P)+td\big)+O_{P,t}(\ln a).                 \tag{3}
```

This proof counts the actual characters at one prime. The lattice and the distinction between starting phases and their consecutive differences also appear in the longer-window bounds. [Counts for a fixed unit in several annuli](../2026-12-13/reading-conjugate-moduli-from-two-consecutive-spectral-annuli.md)

## Attainment in each dyad

For $x=2$, every centered $|\xi|/p\le c e^{-ta}2^{-a}$ gives phases with real parts at least $1-e^{-2ta}$ for small absolute $c>0$. There are $\gg p e^{-ta}2^{-a}$ such characters, and $2^j\equiv1\bmod p$ requires $2^j\ge p+1$, so the original order cutoff holds at every odd prime.

For a fixed minimizing unit, primes splitting completely in its normal closure have positive natural density and number $\gg_P X/\ln X$ in each large dyad $(X,2X)$. Each admits a scalar reduction. For any $0<\eta<1/2$ discard primes dividing at least one $N(\alpha^j-1)$ for $1\le j\le(2X)^\eta$. These are nonzero integers, and their product has log magnitude $O_P(X^{2\eta}+X^\eta)$ by the root-product bound. Thus the remaining primes still occur in every large dyad and their reductions have order at least $p^\eta$. The same deletion with $2^j-1$ works for the rational multiplier. Together with (2)–(3) and the finite list this proves (1). [Chebotarev prime-counting asymptotic](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=2)

## Annuli shrinking at a subexponential rate

More generally let $\delta_a\to0$ and $-\ln\delta_a/(2a)\to t\in[0,\infty)$. Count the fraction $F$ with modulus at least $1-\delta_a$. The dyadic rate in (1) converges to $J(t)$ with

```math
            J(0)=H_0=\inf_{\alpha}H(\alpha).
```

For positive $t$, sandwich the count between the two fixed radii with parameters $t\pm\varepsilon$, then use the continuity of the finite lower envelope on compact positive intervals. For $t=0$, the same comparison from above in rate gives an upper limit at most $J(v)$ for each $v>0$. Taking $v\downarrow0$ gives $H_0$, using $H_0<\ln2$ from the plastic number. These upper bounds also hold under the stronger order cutoff.

For the reverse inequality choose $b=\lfloor\min(a,\delta_a^{-1/2})\rfloor$ and $k=ab$. Then $b\to\infty$, $b\delta_a\to0$ and $k\le a^2$. If $M(k)$ is the mean of the $`2k`$th powers of the eigenvalue moduli, we have $F\le M(k)(1-\delta_a)^{-2k}$. At marks with a signed binary relation the same Poisson argument as in the quadratic-time estimate, now with mean $b$ at each site and $r=1$, gives

```math
 -\frac1a\ln M(k)\ \ge
 \ \ln\frac{\Theta(\pi^2/(16b))}
                              {\Theta(e^{2H}\pi^2/(16b))}
             -O(\ln(2k)/a),\qquad
 \Theta(s)=\sum_{j\in\mathbb Z}e^{-sj^2}.
```

Here all walk collisions lift since $k\le a^2$, and conditioning two independent Poisson totals to equal $k$ costs $O(k)$. The logarithmic ratio increases with the lifted measure $H\ge H_0$. At $H_0$ it tends to $H_0$ as $b\to\infty$ by the theta transformation. At marks with all binary sums distinct, each Poisson digit of mean $b$ contains an independent Poisson component of mean one. The fair-bit component of the latter gives an unconditioned peak at most $(1-1/e)^a$, and conditioning one total costs $O(\sqrt k)$. Its rate exceeds $H_0$. Since $2b\ln(1-\delta_a)=o(1)$, both cases prove the required lower bound for every eligible mark. In particular the single radius $1-1/a$ gives precisely $H_0$ on the original short lists. [Walk lifting and Gaussian integral, equation (8)](weighted-packing-on-incomplete-power-progressions-of-subpower-length.md#the-limiting-prime-cycle-moment-and-its-near-minimizers)

## The explicit part of the minimum

Let $\lambda=1.176280818\ldots$ be Lehmer's degree-ten number, $\theta>1$ the real root of $T^3-T-1$, and $\varphi=(1+\sqrt5)/2$. For $t\ge\ln(\lambda)/46$ one has

```math
 J(t)=\min\left(\ln\lambda+10t,\ \ln\theta+3t,\ \ln\varphi+2t,\ \ln2+t\right).
```

Here is how the degree cutoff enters. Degrees at least $56$ cost at least $56t\ge\ln\lambda+10t$. Through degree $55$ the minimum measure is $\lambda$, so degrees at least ten in this range cannot improve its line. Nonreciprocal units of degree at least three have measure at least $\theta$, and reciprocal irreducibles of degree greater than one have even degree. Nontrivial substitutions preserve measure and increase the degree. In primitive reciprocal degrees four, six and eight the respective lower bounds $4/3,1.26,1.28$ suffice: the corresponding lines are above the minimum of the degree-ten and degree-three lines on both sides of their crossing, as is checked by comparing at the crossing. Degree two gives $\varphi$ by the quadratic formula. [Mossinghoff, Rhin and Wu, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth, Mahler measures in low degrees](https://www.research.ed.ac.uk/files/1874954/Smyth240707.pdf#page=15)

The successive breakpoints are $\ln(\theta/\lambda)/7$, $\ln(\varphi/\theta)$ and $\ln(2/\varphi)$. For instance $t=0.205$ selects the quadratic unit, and $t=0.22$ selects the rational multiplier $2$. Positivity at any *fixed* $t$ includes the degree cost. Whether the rates stay bounded below by one positive constant as $t$ tends to zero is precisely the open step.

## The leading constant and angular sectors at a fixed unit

Fix a nontorsion monic irreducible unit polynomial $P$ of degree $d$, let $x$ be a root modulo $p$, and keep the same short width $a$. Let $F(p,x;\delta)$ be the fraction of all $p$ characters whose mean has modulus at least $1-\delta$. Let $u$ count the unit-circle roots of $P$, counting both members of a conjugate pair. If $a\delta\to0$ and $\ln(1/\delta)=o(\ln p)$, then uniformly over the reducing roots of this fixed $P$,

```math
 F(p,x;\delta)\sim
  \frac{|P(1)|\,\kappa_d}{(2\pi^2)^{d/2}\sqrt{J_P}}\,
        \delta^{d/2} a^{(d-u)/2}M(P)^{-a},                             \tag{4}
```

where $\kappa_d$ is the Euclidean unit ball volume. With $s_i$ the roots of modulus below one and $b_i$ the roots of modulus above one, the positive constant is

```math
 J_P=\frac{1}{|\mathop{\mathrm{disc}}P|}
       \det\!\left[\frac{1}{1-\overline{s_i}s_j}\right]_{i,j}
       \det\!\left[\frac{1}{\overline{b_i}b_j-1}\right]_{i,j}.        \tag{5}
```

In particular a Salem number $\lambda>1$ has $d-u=2$. At $\delta=e^{-2ta}$ with fixed $t>0$, its fraction is asymptotic to

```math
    \frac{|P(1)|\,\kappa_d\sqrt{|\mathop{\mathrm{disc}}P|}
                       (\lambda-\lambda^{-1})}{(2\pi^2)^{d/2}}
                \, a\,e^{-(dt+\ln\lambda)a}.
```

To identify the quadratic form, let $T$ be the companion map above, $\ell$ its first-coordinate row, $L_j=\ell T^j$, and $\overline L=a^{-1}\sum_{j<a}L_j$. Use the real symmetric matrix

```math
                  G_a=\frac1a\sum_{j\lt a}(L_j-\overline L)^{\mathsf T}
                                              (L_j-\overline L).
```

For a counted character let $\theta$ be the argument of its mean in turns. The sum of squared distances of its phases from $e^{2\pi i\theta}$ is at most $2a\delta$. Thus all have real lifts within $O(\sqrt{a\delta})$ of the **same** lift of $\theta$. For large $p$ their consecutive differences are the centered lifts, have magnitude $O(\sqrt{a\delta})$, and satisfy the exact recurrence since $`\|P\|_1O(\sqrt{a\delta})<1`$. Write $v\in\Lambda$ for the first $d$ such differences and put $w=(T-I)^{-1}v$. This inverse exists since $P(1)\ne0$. The sequence $L_jw$ has precisely these successive differences through the original width, because $L_{j+1}w-L_jw=L_jv$. It therefore differs from the common lifts by a single real constant. Its variance is $w^{\mathsf T}G_aw$, and its spread is $O(\sqrt{a\delta})$.

For real numbers $z_j$ of spread $R=o(1)$, expand $1-\cos(2\pi(z_i-z_j))$ and average over all ordered pairs. The identity for the squared modulus followed by division by one plus the modulus gives

```math
  1-\left|a^{-1}\sum_{j\lt a}e^{2\pi i z_j}\right|
              =2\pi^2\mathop{\mathrm{Var}}(z_j)(1+O(R^2)).
```

Conversely, $w^{\mathsf T}G_aw\le 2\delta/(2\pi^2)$ implies that each $L_jw$ differs from its average by $O(\sqrt{a\delta})$. If $v=(T-I)w\in\Lambda$, it represents the difference phases of one original character: multiplication of the frequency by $x-1$ permutes the prime cycle for every sufficiently large reducing prime. The two phase sequences then agree up to a common phase, which preserves the modulus. In these ellipsoids the initial $v$ lies in the interior of the centered cube, so distinct lattice starts give distinct characters. It follows that the counted starts are sandwiched between the two ellipsoids in $v$ with defining inequalities

```math
   w^{\mathsf T}G_aw\le \frac{\delta}{2\pi^2}(1\pm O_P(a\delta)),
               \qquad v=(T-I)w .
```

Here and below the two signs describe an inward and an outward bound with suitably large fixed constants. The matrix is positive definite for $a\ge d+1$. A constant sequence on these entries would give $L_j(T-I)w=0$ for its first $d$ differences; these are the $d$ coordinates of $(T-I)w$. As $T$ is diagonalizable, both ellipsoids contain a ball of radius $`\gg_P \sqrt\delta\,(\max_{P(z)=0}|z|)^{-a}`$. On the short schedule this is $p^{-o(1)}$. The covering radius $O_P(p^{-1/d})$ and Voronoi comparison established above count the lattice points with relative error $o(1)$. Dividing by $p$ gives the volume, namely

```math
  F(p,x;\delta)=(1+o(1))\frac{|P(1)|\kappa_d}{\sqrt{\det G_a}}
                         \left(\frac{\delta}{2\pi^2}\right)^{d/2}.
```

The determinant has a limit after removing its exponential and polynomial factors. With the roots denoted by $z_i$, the columns of the Vandermonde matrix $`V=(z_i^j)_{0\le j<d,\,1\le i\le d}`$ are companion eigenvectors. Thus $`a V^*G_a V`$ is the Hermitian Gram matrix of the columns $(z_i^j)_{0\le j<a}$ after subtracting each column's mean. Multiply the stable columns by one, the unit-circle columns by $a^{-1/2}$, and the exterior columns by $z_i^{-a}$. The centered scaled Gram matrices converge to a block diagonal matrix. For the stable block the forward geometric series give the first matrix in (5). For the exterior block reversing time gives the positive-index geometric series in the second matrix. For the neutral block the mean of $(\bar z_i z_j)^k$ tends to the identity matrix entry, by distinctness of the roots. Each neutral-scaled cross term tends to zero since the other column has bounded absolute sum. Stable and exterior cross terms tend to zero by splitting the range in half: the exterior column decays exponentially on the first half and the stable one on the second. All scaled column sums are bounded, using $z_i\ne1$ at the neutral places; subtracting the means changes each Gram entry by $O_P(1/a)$. The limiting stable and exterior matrices are positive definite because the corresponding forward or reverse geometric sequences are linearly independent, by Vandermonde determinants. Taking determinants and using $`|\det V|^2=|\mathop{\mathrm{disc}}P|`$ gives

```math
                  a^{d-u}M(P)^{-2a}\det G_a\longrightarrow J_P .
```

This proves (4) and (5). For a Salem number the two one-by-one geometric determinants have product $(\lambda-\lambda^{-1})^{-2}$. Related covariance-ellipsoid and companion-lattice counts for the laws of binary endpoints use a different step distribution. [Near-unit frequency annuli for binary endpoint laws](../2026-12-09/the-near-unit-frequency-annuli-of-the-ordinary-subset-sum-cayley-graph.md#counting-the-dual-lattice-after-whitening-by-the-covariance)

The counted means have arguments converging to the $|P(1)|$ roots of unity of order dividing $|P(1)|$. Every fixed disjoint neighborhood of one of these directions contains a fraction asymptotic to $F(p,x;\delta)/|P(1)|$ of all $p$ characters. Indeed the map $T-I$ on the real phase torus has kernel consisting precisely of the constant coordinate vectors $(\theta,\ldots,\theta)$ with $P(1)\theta=0\bmod 1$. The small ellipsoids in difference coordinates lift to one translated copy of their image under $(T-I)^{-1}$ at each kernel element. Their volumes are equal, and the same lattice covering bound holds on each translate. The spread of the phases is $O_P(\sqrt{a\delta})$; their first phase differs from the corresponding $\theta$ by this order because $(T-I)^{-1}v=O_P(\sqrt{a\delta})$. This identifies their limiting directions.

As a finite check take $p=65521$, $P=X^2-X-1$, and $x=6009$, giving $a=4$. At $\delta=1/500$ direct numerical enumeration gives 71 frequencies, exactly the ones in the centered Gramian ellipsoid with threshold $\delta/(2\pi^2)$. The boundaries of the two numerical tests are both more than $9\cdot10^{-6}$ away in radial-defect units. The following Python calculation uses centered integer representatives before forming the Gramian test.

```python
import cmath
from math import pi

p, x, a = 65521, 6009, 4
assert (x*x - x - 1) % p == 0
roots = [pow(x, j, p) for j in range(a)]
circle = [cmath.exp(2j*pi*t/p) for t in range(p)]
count, margin = 0, 1.0
for k in range(p):
    target = 1 - abs(sum(circle[k*r % p] for r in roots)) / a
    v = [(k*(x-1)*r + p//2) % p - p//2 for r in roots[:2]]
    w = [v[1], v[0] + v[1]]  # (T-I)^(-1) v, in units of 1/p
    for _ in range(a-2):
        w.append(w[-1] + w[-2])
    variance = (a*sum(z*z for z in w) - sum(w)**2) / (a*a*p*p)
    quadratic = 2*pi*pi*variance
    assert (target <= 1/500) == (quadratic <= 1/500)
    margin = min(margin, abs(target - 1/500), abs(quadratic - 1/500))
    count += target <= 1/500
assert count == 71 and margin > 9e-6
```
