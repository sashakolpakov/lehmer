# The degree bound with a loss of binary rank

Take a nontorsion unit $\beta$ of degree $d$, with minimal polynomial $P$ and log measure $H$. Write $`m_*=m_*(P)`$ for the first width strictly above $d$ at which differences of binary words with the same sum span a rational space of codimension exactly $d$. Use

```math
        J=\ln d,\quad L=\ln J,\quad h=H(J/L)^3,\quad
        \Delta=\frac{\ln|\mathop{\mathrm{disc}}P|}{dJ}.
```

**Theorem.** As $d\to\infty$ with $h=O(1)$,

```math
   \boxed{\displaystyle
      \frac{3}{2\sqrt h}
       +\left(1+\frac{3}{4\sqrt h}\right)\Delta
       +\frac{(\ln m_*)^2}{8d(\ln d)^2}\le 1+o(1).}                   \tag{1}
```

This has no restriction on powers losing degree or on the signature. In particular $h\to9/4$ forces $`\ln m_*=o(\sqrt d\ln d)`$. For any fixed $`0<a<\sqrt8`$, if at width $\lceil\exp(a\sqrt d\ln d)\rceil$ the rational rank is still deficient, then

```math
          H\ \ge
          \ \left(\frac{9}{4(1-a^2/8)^2}-o(1)\right)
                             \left(\frac{\ln\ln d}{\ln d}\right)^3 .  \tag{2}
```

Indeed one need only check subsequences with $h$ bounded, where the full rank propagates to all greater widths. The estimate improves the degree coefficient under a measurable rank restriction. It does not bound $H$ away from zero.

## The arithmetic in one collection of prime powers

Use $K=dJ^{10}$ and $r=\exp(-1/K)$. For a monic polynomial $F$ of degree $`d_F`$ and log measure $`H_F`$ put

```math
      x_z=z/\max(1,|z|)^2,\qquad
      v(F)_n=\sqrt{\frac{r^n}{dn}}\sum_{F(z)=0}x_z^n
                            \quad(n\ge1).
```

Use the real part of the Hermitian pairing, and keep the original $d$ in every denominator. For coprime monic integral $F,G$,

```math
 \langle v(F),v(G)\rangle
   \le\frac{d_F H_G+d_G H_F-\ln|\mathop{\mathrm{Res}}(F,G)|}{d}
                                  +\frac{d_F d_G}{2dK}.              \tag{3}
```

For squarefree $F$,

```math
 \|v(F)\|^2\le
      \frac{d_F}{d}\ln\frac{1}{1-r}
       +\frac{2d_F H_F-\ln|\mathop{\mathrm{disc}}F|}{d}
                                  +\frac{d_F^2}{2dK}.                 \tag{4}
```

Expand $`-\ln|1-rx_z\bar x_w|`$ into its series. The two inequalities follow from $`|1-r u|\ge\sqrt r\,|1-u|`$ for $`|u|\le1`$ and

```math
    |1-x_z\bar x_w|\ge
               \frac{|z-w|}{\max(1,|z|)\max(1,|w|)}.
```

For (4) separate the diagonal first. This is the Abel-weighted version of the [folded determinant estimate](a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#a-quadratic-inequality-with-positive-weights).

Use the monic minimal polynomial $`P_p`$ of $\beta^p$ only for primes $p$ with $`\deg P_p=d`$. The number of excluded primes is $O(J)$. To see this write $e=[\mathbb Q(\beta):\mathbb Q(\beta^p)]$. If $e=p$ then $p\mid d$. If $`1<e<p`$, the relative norm $z$ of $\beta$ satisfies $z^p=(\beta^p)^e$. Bézout gives a $`p`$th root of $\beta^p$ in the smaller field. Its ratio to $\beta$ has exact order $p$, so the larger field contains the $`p`$th roots of unity. The product of all such distinct primes has totient at most $d$ by the cyclotomic degree formula applied to any finite sublist. This proves the claimed count.

Set $X=J^2/(L\sqrt h)$. Use the [prime weights](a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#a-lower-bound-for-arbitrary-signed-divisor-tests)

```math
         w_p=\frac{3L}{2J}\left(1-\frac p{2X}\right)_+,\qquad
         V=\sum_p w_p v(P_p),\qquad A=v(P)+V ,
```

with all sums here restricted to the retained primes. By the [ordinary degree bound](the-second-term-in-the-fourth-root-bound.md), $h$ is bounded away from zero. The omitted $O(J)$ primes are negligible against $X/\ln X$. The prime number theorem gives

```math
 \begin{aligned}
     W=\sum w_p&\sim\frac{3X}{4J},&
     U=\sum p w_p&\sim\frac{X^2}{2J},
     \\ \sum w_p^2&=\frac{3}{4\sqrt h}+o(1),&
     2\sum w_p\ln p&=\left(\frac{3}{\sqrt h}+o(1)\right)J .
 \end{aligned}
```

Indeed the integrals of $1-y/2$, $y(1-y/2)$ and $(1-y/2)^2$ on $[0,2]$ are $1$, $2/3$ and $2/3$, and $\ln X\sim 2L$. Distinct powers here have different positive heights, so all the polynomials are pairwise coprime. Each powered order is contained in the original order with full rank, giving $`|\mathop{\mathrm{disc}}P_p|\ge|\mathop{\mathrm{disc}}P|`$. Also $`P_p\equiv P\bmod p`$ by Frobenius, so $`\ln|\mathop{\mathrm{Res}}(P,P_p)|\ge d\ln p`$. Applying (3)–(4) to the weighted sum gives

```math
 \begin{aligned}
 \|A\|^2
   &\le \left(1+\sum w_p^2\right)\big(J(1-\Delta)+O(L)\big)
         +2H(1+W)(1+U)-2\sum w_p\ln p
                         +O(d(1+W)^2/K)
   \\ &\le J\left(1-\frac{3}{2\sqrt h}
          -\left(1+\frac{3}{4\sqrt h}\right)\Delta+o(1)\right).
 \end{aligned}                                                        \tag{5}
```

Here $2HWU\sim3J/(4\sqrt h)$, $HU=O(L)$ and $\Delta\le 1+2H/J$ by Hadamard.

## Restricting the rank obstruction

Put $`B_0=\lceil2K\rceil`$ and use the [products with a lower cutoff](the-rational-rank-of-binary-relations-from-values-near-roots-of-unity.md). For each $q$ with $\varphi(q)\le d$ set

```math
      F_q(X)=\Phi_q(X^2),\qquad f_q=2\varphi(q),\qquad
      M_q=\frac1{f_q}\sum_{F_q(\xi)=0}\ln R_{B_0}(P,\xi).
```

All $`F_q`$ are squarefree and pairwise coprime. For $`|\xi|=1`$,

```math
       \max(B_0^{-1},|\xi-z|)\le
             r^{-1/2}\max(1,|z|)|1-r x_z\bar\xi| ,
```

by the two inequalities above and $`1-r\ge B_0^{-1}`$. Consequently

```math
        \langle A,v(F_q)\rangle
                \le \frac{f_q}d(E-M_q),\qquad
        E=H(1+U)+d(1+W)/(2K)=O(L).                                  \tag{6}
```

Indeed only the pairing with $v(P)$ needs the new cutoff. The others use (3) and integrality of the nonzero resultants.

For any set $\mathcal Q$ with $`\sum_{\mathcal Q} f_q\le 2d`$, use the nonnegative weights $`a_q=(M_q-E)_+`$. By (3), (4) and Cauchy–Schwarz,

```math
      \left\|\sum_{\mathcal Q} a_q v(F_q)\right\|^2
          \le \frac{J+O(L)}{d}\sum_{\mathcal Q} f_q a_q^2 .
```

In this estimate the entire cutoff error is at most $`(\sum f_q a_q)^2/(2dK)`$. Pairing the sum with $-A$ now gives

```math
           \frac1{dJ^2}\sum_{\mathcal Q} f_q a_q^2
                         \le\frac{\|A\|^2}J+o(1).                     \tag{7}
```

One may replace $`a_q`$ by $`M_q`$ since $`M_q\ge0`$ by the integral resultant and $E=O(L)$. In particular, using a singleton attaining $`M=\max_q M_q`$,

```math
                            \frac{2M^2}{dJ^2}
                                  \le\frac{\|A\|^2}J+o(1).            \tag{8}
```

## Passing from the orbit means to the binary rank

First suppose $\beta^2$ has full degree and denote its minimal polynomial by $Q$. At $\xi^2=\zeta$,

```math
              R_{B_0}(Q,\zeta)
                  \le R_{B_0}(P,\xi)R_{B_0}(P,-\xi).
```

Thus the mean log product for $Q$ at primitive roots of order $q$ is at most $2M$ for every $\varphi(q)\le d$. Choose the integer $`B=\lceil\max(B_0,e^M)\rceil`$. The [short multiples argument](the-rational-rank-of-binary-relations-from-values-near-roots-of-unity.md#from-the-short-multiples-to-binary-relations) uses only the upper bound $B^2$ for these geometric means at cutoff $1/B$ and $\ln B=O(d)$. They hold by monotonicity, so

```math
                          \ln m_*(P)\le 4M+O(J).                     \tag{9}
```

For the general case, write $`P(X)=P_0(X^a)`$ with $a$ the largest possible power of two. Put $`d_0=d/a`$. Squaring a root of $`P_0`$ preserves its degree, and the log measure is still $H$. By the [parity descent](the-rational-rank-of-binary-relations-from-values-near-roots-of-unity.md#from-the-short-multiples-to-binary-relations), $`m_*(P)\le a m_*(P_0)`$ and

```math
                  R_{B_0}(P_0,\zeta)\le R_{B_0}(P,\xi)
                                  \qquad(\xi^a=\zeta).
```

For $`\varphi(q)\le d_0`$ the full preimage of the orbit used in $`M_q`$ under $`a`$th powering consists of roots of $`\Phi_q(X^{2a})`$. It is a disjoint union of whole root sets of the $`F_s`$, by factoring $`\Phi_q(Y^a)`$ into cyclotomic factors and substituting $Y=X^2$. Each $\varphi(s)\le a\varphi(q)\le d$. The mean for $`P_0`$ at that orbit is therefore at most $M$. The squared-root polynomial for $`P_0`$ again has mean log products bounded by $2M$. If the above $B$ exceeds $`2^{d_0+1}`$ we may instead use $`2^{d_0+1}`$ in the short multiples argument, since the trivial bound for each product at this new cutoff is $`2^{d_0}e^{2H}`$. This ensures the required $`\ln B=O(d_0)`$ there. Thus (9) holds also in this case. Combining (9), (8) and (5) proves (1).

## The bound for ordinary sums at a given prime

Let $n$ be the bit length of a prime $p$, and take $x$ of order at least $n$. Put

```math
             g=\frac1n\ln\left|\sum_{0\le i\lt n}\{0,x^i\}\right|.
```

For $g(\ln n/\ln\ln n)^3=O(1)$ the [inverse theorem at this prime](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a nontorsion unit of degree $d\le n/40$ reducing to $x$, with $H\le g$. No replacement by a product of conjugates is needed in (1). The degree tends to infinity and $h\le g(\ln n/\ln\ln n)^3$ eventually by monotonicity. Therefore (1) holds for this lift with the latter quantity in place of $h$. In particular if its relation rank is deficient at the width of (2) then

```math
              g\ge \left(\frac{9}{4(1-a^2/8)^2}-o(1)\right)
                              \left(\frac{\ln\ln n}{\ln n}\right)^3 .
```

The rank restriction refers to ordinary equalities at the lifted unit. Its width can exceed the bit length of the original prime. At a reduction at a prime of sufficiently large bit length for that width it can also be read from a single binary partition by the norm argument in the rank theorem. The restriction has not been shown for all small-growth inputs.
