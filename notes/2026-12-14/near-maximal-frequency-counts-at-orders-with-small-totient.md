# Near-maximal frequency counts at orders with small totient

For a prime $p$ let $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, and take $x\in\mathbb F_p^\times$ of order $r\ge n$. Write $N(p,x)$ for the number of $\xi\in\mathbb F_p$ satisfying

```math
             \left|\sum_{j=0}^{a-1}\exp(2\pi i\xi x^j/p)\right|\ge a-1.
```

Put $c_0=\ln(6/5)$ and let $\varphi$ be Euler's totient. The estimates in the supplied 14 December 2026 manuscript *Near-maximal exponential sums modulo a prime — consolidated work* imply, uniformly in $x$ for all sufficiently large $p$,

```math
       N(p,x)\le p\exp\!\left[-a\min\!\left(c_0,\frac{2n\ln2}{\varphi(r)}\right)\right].             \tag{1}
```

In particular $N(p,x)\le p(5/6)^a$ throughout $\varphi(r)\le (2\ln2/\ln(6/5))n$, a cutoff of $7.603568\ldots$ times $n$. For each fixed $K>0$, all inputs with $\varphi(r)\le Kn$ have the positive exponent $\min(c_0,2\ln2/K)$. The inequality uses the totient of the actual order, which can be much smaller than the order itself. For example, if every prime up to $z$ divides $r$, then $\varphi(r)/r\le\prod_{\ell\le z}(1-1/\ell)$, where the product runs over primes. Formula (1) allows $r/n$ to grow on inputs for which the totient condition holds.

## The finite resultant test

We use two specific inputs from the supplied manuscript. For $a\ge512$ and $0<c\le c_0$, any violation $N(p,x)>p e^{-ca}$ supplies a monic reciprocal irreducible $P\in\mathbb Z[T]$, with constant term one, such that

```math
 P(x)=0\pmod p,\qquad 8\le d=\deg P<\left\lceil\frac{ca+4}{\ln2}\right\rceil,
       \qquad 0\lt H=\ln M(P)\lt c.                                           \tag{2}
```

This is (B2) of that manuscript. For this same marked factor its Fourier estimate (8), with $m=a-1$ and $M(P)<6/5$, is

```math
             \frac{N(p,x)}p\le\frac{59}{2}
                       \left(\frac8{15}\right)^d e^{-(a-1-d)H}.          \tag{3}
```

Because $P$ is reciprocal, both $x$ and $x^{-1}$ are roots modulo $p$. They are distinct and have exact order $r$, so both are roots of $\Phi_r$ modulo $p$. Multiplication by $P$ on the integer module $\mathbb Z[T]/(\Phi_r)$ has kernel of dimension at least two after reduction modulo $p$: the roots of $\Phi_r$ are simple and split in $\mathbb F_p$ since $r\mid p-1$. Consequently its determinant is divisible by $p^2$ by the Smith normal form. This determinant is nonzero since $P$ is irreducible of positive logarithmic measure. At the complex roots of $P$, the coefficient length $`\|\Phi_r\|_1`$ bounds each value of $|\Phi_r(z)|$ by $`\|\Phi_r\|_1\max(1,|z|)^{\varphi(r)}`$. Hence

```math
                       2\ln p\le \varphi(r)H+d L_r,\qquad
                       L_r=\ln\|\Phi_r\|_1.                              \tag{4}
```

More generally for each $s\mid r$ set $D_s=(r/s)\varphi(s)$. The same two roots annul $\Phi_s(T^{r/s})$ modulo $p$, this polynomial divides $T^r-1$, and its coefficient length is $e^{L_s}$. Thus $2\ln p\le D_s H+d L_s$. Combining with (2) gives an explicit finite exponent for every $a\ge512$:

```math
 \frac{N(p,x)}p\le e^{-a c_{\rm fin}},\qquad
 c_{\rm fin}=\max_{s\mid r}\max\!\left(0,\min\!\left(c_0,
          \frac{2\ln p-4L_s/\ln2}{D_s+aL_s/\ln2}\right)\right).         \tag{5}
```

Indeed (2) implies $d<(ca+4)/\ln2$, so any positive violating $c$ must exceed the fraction in (5) for every $s$. The case $s=1$ gives the particularly simple fraction $(2\ln p-4)/(r+a)$. The same determinant argument with a root count at one exact order has been used for ordinary dissociation at this width. [Cyclotomic order and divisor bounds](../2026-12-13/totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md#a-resultant-at-the-actual-order)

## Removing the finite loss

Let

```math
    \tau=\ln(25/16)-\tfrac18\ln((59/2)(6/5))>0.
```

Positivity is the rational inequality $(59/2)(6/5)(16/25)^8<1$. If $c$ is the exponent in (1), then $`c\,\varphi(r)\le2n\ln2<2\ln p+2\ln2`$. At a violation (4) therefore gives $c-H\le(dL_r+2\ln2)/\varphi(r)$. By (3), $d\ge8$ and $c\le c_0$,

```math
  \ln(N(p,x)/p)+ac
   \le\ln(59/2)+c-d(\ln(15/8)-c)+(a-1-d)(c-H)
   \le -\tau d+\frac{ad}{\varphi(r)}(L_r+\tfrac14\ln2).                 \tag{6}
```

This already proves (1) at any finite input satisfying $a(L_r+(\ln2)/4)\le\tau\varphi(r)$ and $a\ge512$. The condition holds uniformly eventually. The Möbius product for $\Phi_r$ at zero, truncated at degree $\varphi(r)$, gives $L_r\le2^{\omega(r)}\ln(2r+2)$, where $\omega(r)$ is the number of distinct prime factors. Indeed each numerator $1-T^u$ has coefficient length two and each reciprocal denominator has truncated length at most $r+1$. Also $2^{\omega(r)}\le64r^{1/4}$ by separating the six primes below 16, and $\varphi(r)\ge\sqrt{r/2}$ by the prime-power formula. Since $a\le\log_2 r$, the last term in (6) divided by $d$ tends uniformly to zero. This contradicts a violation and proves (1).

## Spacing in the marked polynomial

If the occupied exponents of $P$ in (2) have greatest common divisor $g$, write $P(T)=Q(T^g)$. Then $Q$ is irreducible and reciprocal, $\deg Q=d/g$ and $M(Q)=M(P)$ by the full fibers of $`g`$th roots. The residue $x^g$ has order $t=r/\gcd(r,g)\ge n/a>2$. Applying the same determinant to $Q$ gives $2\ln p\le\varphi(t)H+(d/g)L_t$. Thus any exceptional marked factor for a fixed $0<c\le c_0$ must satisfy, uniformly for sufficiently large $p$,

```math
                         \varphi\!\left(\frac{r}{\gcd(r,g)}\right)
                                    > \frac{2n\ln2}{c}.                 \tag{7}
```

Indeed if the reverse weak inequality held, use $t$ in (6) with $d/g$ in the resultant error. The error is still $o(d)$ uniformly, since $t\ge n/a$ implies $a=O(\ln(2t))$. Here $g$ is read from the irreducible marked factor. A gap between exponents of an arbitrary multiple does not determine $g$. For orders with $\varphi(r)/n\to\infty$ and without a helpful spacing in the marked factor, (1) and (7) do not supply an absolute positive exponent.
