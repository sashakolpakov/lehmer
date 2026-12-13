# Periodic binary recurrences that exclude a power of a slope

Write $S=A_m(y)$ for the ordinary binary subset sums of $1,y,\ldots,y^{m-1}$ modulo a prime $p$. Work at the high-order marks and primes where the single-equation lifting theorem applies, with $m=\lfloor(\log_2p)/2\rfloor$ and $\log|S|\le0.20m$. Suppose a ratio $w$ of two nonzero differences of elements of $S$ satisfies $w^J=y$, for $J=2^k$ in the tested range. There is then an algebraic unit $u$ reducing to $y$, with monic minimal polynomial $P$ of degree $d$, and a unit $v\in\mathbb Q(u)$ satisfying

```math
 v^J=u,\qquad \mathbb Q(v)=\mathbb Q(u),\qquad H(v)=H(u)/J<0.204/J,
 \qquad H(x)=\log M(x).
```

The polynomial $P$ comes from a signed difference of two ordinary words at the mark. The tests below apply to every such native power equation irrespective of the finite-field construction. [Single-equation lifting and the measure ceiling](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#the-single-equation-lifts-simultaneously-for-growing-exponents)

Let $C$ be multiplication by $X$ on $\mathbb F_2[X]/(\bar P)$, where a bar denotes reduction modulo two. Define

```math
 g(n)=\dim_{\mathbb F_2}\ker(C^n-I)=\deg\gcd(\bar P,X^n-1).
```

The dimension identity follows by dividing by the gcd in the polynomial ring. The dimension also counts independent period-$`n`$ linear observables on the binary recurrence, by applying the same nullity formula to the transpose. It includes repeated factors.

**A square is excluded** if for some $1\le n\le2d$ we have $g(n)\ge 3d/4$. More generally, if $n\le C_0d$ and $g(n)\ge\delta d$ for any fixed $C_0,\delta>0$, a witnessed power of two satisfies

```math
 J < \frac{0.204 C_0}{\delta\log 2}\,2^{\lceil1/\delta\rceil}.
```

Both criteria hold in arbitrarily large degree. In particular, as the exponent of a witnessed power of two tends to infinity, every period at most $C_0d$ must fix a vanishing fraction of the binary recurrence dimension. The argument requires no unramifiedness assumption at two.

## Resultants for the ancestor

Let $Q$ be the minimal polynomial of $v$. Its degree is $d$. Powering its roots by $2^k$ gives $P$, so $\bar Q=\bar P$ by Frobenius on the elementary symmetric functions. Fix $n\ge1$ and define

```math
 b_j=\deg\gcd\big(\bar P,(X^n-1)^{2^j}\big),\qquad
 A_a=b_0+\sum_{j=0}^{a-1}b_j,\qquad B_a=b_a \quad(a\ge0).
```

Each nonzero resultant of $Q$ with a monic integer polynomial $F$ is divisible by $2^{\deg\gcd(\bar Q,\bar F)}$. Indeed multiplication by $F$ on the integral power basis has that nullity modulo two, and its determinant is the resultant. Factor $X^{2^an}-1$ into $X^n-1$ and $X^{2^jn}+1$ for $0\le j<a$. Every factor has nonzero resultant because $v$ is nontorsion. The absolute norms of $v^{2^a n}-1$ and $v^{2^a n}+1$ are divisible by $2^{A_a}$ and $2^{B_a}$ respectively.

The two norm estimates give the explicit bound

```math
 H(v)\ \ge\ \frac{d}{2^a n}
 \left[\frac12\log\big(4^{A_a/d}+4^{B_a/d}\big)-\log 2\right].
```

For a proof, weight the logs of the minus and plus norms by $1-s,s$ with $0<s<1$. For $|z|\le1$, the maximum of $|z-1|^{1-s}|z+1|^s$ occurs on the circle and equals $2(1-s)^{(1-s)/2}s^{s/2}$. This follows by maximizing the powers of the sine and cosine of the half-angle. For $|z|>1$ use inversion and extract $|z|$. Apply the result at all embeddings of $z=v^{2^a n}$. Maximizing the lower bound over $s$ gives the displayed log sum. This is the same two-factor auxiliary-polynomial method used in congruence bounds for Mahler measure. [Borwein, Dobrowolski and Mossinghoff](https://annals.math.princeton.edu/2007/166-2/p02)

At $a=1$ we have $A_1=2g(n)$ and $B_1\ge g(n)$. For $g(n)\ge3d/4$ and $n\le2d$ the bound is at least $\tfrac14(\tfrac12\log(8+2\sqrt2)-\log2)>0.124$. This exceeds the square witness ceiling $0.102$. For the general estimate retain only the minus norm, using $A_a\ge(a+1)g(n)$ and $|z-1|\le2\max(1,|z|)$. With $a=\lceil1/\delta\rceil$ this gives $H(v)\ge \delta d\log 2/(2^a n)$ as required.

When $g(n)=d$, the choice $a=1$ gives $H(v)\ge d\log5/(4n)$. For example, reduce the polynomial $P_0=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ modulo two. It divides $X^{31}-1$, as can be checked by polynomial division. Any monic irreducible candidate of degree $10r$ with reduction $\bar P_0(X^r)$ therefore gives $H(v)\ge 10\log5/(124)>0.1297$ at $n=31r$. This rules out a square in the measured window for the whole class of lifts and every $r\ge1$.

## Pooling several periods

For any $N\ge2$ distinct integers $t_1<\cdots<t_N$, write

```math
 E=\sum_{i\lt j}g(t_j-t_i),\qquad D=\sum_{i\lt j}(t_j-t_i).
```

Then a witnessed power of two must satisfy

```math
 E\log(2J)\le\frac{Nd}{2}\log N+D H(u).
```

Apply the minus resultant bound above with $a=k$ at each time difference. The sum of the log norms of $1-u^{t_j-t_i}$ is at least $(k+1)E\log2$. On the unit circle the product of the absolute values of $1-z^{t_j-t_i}$ is the magnitude of the Vandermonde determinant at the $N$ points $z^{t_i}$, bounded by $N^{N/2}$ by Hadamard. Its expression as a product of polynomials extends this bound throughout the disk by the maximum-modulus principle. Outside the disk extract a factor of $|z|^D$. Multiplying over conjugates of $u$ proves the estimate.

For consecutive times this yields

```math
 \log(2J)\sum_{n=1}^{N-1}(1-n/N)g(n)
 \le \frac d2\log N+\frac{N^2-1}{6}H(u).
```

For instance if $N^2\le C d\log N$, any sequence of witnesses $J\to\infty$ has weighted total periodic dimension $o(d\log N)$. These are tests for the distribution of periods of the marked recurrence. A uniform positive supply of such periodic dimensions for all small-measure nontorsion sources remains unproved. In a general binary recurrence a single irreducible factor can already have multiplicative order exponential in its degree.
