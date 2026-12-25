# The distance from integer cycle counts below the degree

## A bound using only the first powers

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit of degree $d$. Assume no quotient of distinct conjugates is a root of unity. Fix $0<c\le1$ and suppose

~~~math
       J=\ln d,\qquad B=\ln J,\qquad 0\lt H=\ln M(P)\le J^{-c}.
~~~

For the conjugates $z$ put $x_z=z/\max(1,|z|)^2$ and write

~~~math
  s_k=\sum_z x_z^k,\qquad r_k=\sum_{|z|>1}(z^k-\bar z^{-k}),\qquad
  \|v\|_N^2=\sum_{k=1}^N |v_k|^2/k,\qquad S=\|s\|_N^2 .
~~~

**Theorem.** For $d$ sufficiently large in terms of $c$, let $C_c d/B\le N\le d$ with $C_c$ sufficiently large and put $y=NB/d$. Then

~~~math
  \boxed{\displaystyle
   \min_{\lambda\in\mathbb Z^N}
     \sum_{k\le N}\frac1k\left|r_k-\sum_{m\mid k}m\lambda_m\right|^2
       =(1+O_c(y^{-1/8}))S
       \gg_c d H^{-1/3}\ln(1/H).}                                   \tag{1}
~~~

In particular, at $N=d$ the best choice of the integers saves only a vanishing fraction of the cost of using the ordinary traces of $P$. A fixed fraction of the lower bound already holds at $N=\lceil C_c d/\ln\ln d\rceil$. For a Salem number $\beta$, the target is simply $r_k=\beta^k-\beta^{-k}$.

The [previous estimate](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#the-bound-with-no-restriction-on-the-correction) works at every decay rate for $H$ and uses more than $d$ powers. The restriction $H\le J^{-c}$ here permits discarding the multiples of a sparse set of very long cycles. The proof does not require that the degree be minimal for the measure.

For the ordinary subset sums take a prime $p$, $n=\lceil\log_2p\rceil$, and a multiplier $x$ of order at least $n$. If

~~~math
   g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|
                              \le(\ln n)^{-c},
~~~

the [lift and class product](../2026-12-21/a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#transfer-to-the-original-prime-and-to-fixed-powers) give a polynomial as above with $d\le n/40$ and $H\le g$ when $n$ is sufficiently large. The class product need not reduce to $x$. The degrees tend to infinity by finiteness at bounded measure and degree. Thus (1) forces an error per degree $\gg_c g^{-1/3}\ln(1/g)$ using only $O_c(d/\ln\ln d)$ terms. This includes the scale $(\ln\ln n/\ln n)^3$ in the [unconditional lower bound](a-weighted-circle-bound-for-the-full-binary-count.md#an-explicit-correction-at-every-multiplier). It does not rule out that scale or prove a positive absolute lower bound for $g$.

## Two estimates on the uncorrected powers

Write $u_k=\sum_{m\mid k}m\lambda_m$ and $`E=\|u\|_N^2`$. Since $s+r$ consists of ordinary traces and hence has this same integer form, it suffices to minimize $`\|s-u\|_N^2`$. We may assume $E\le4S$ by the triangle inequality and the choice $u=0$. We will prove

~~~math
                   |\langle s,u\rangle_N|\ll_c y^{-1/8} S .           \tag{2}
~~~

The [short angular sum bound (3)](../2026-12-22/which-multiples-must-carry-the-angular-energy.md#partial-sums-and-abel-weights) at $K=N$ and the [damped discriminant bound (2)](../2026-12-21/an-abel-sum-and-a-cutoff-below-the-degree.md#an-almost-constant-sum-of-positive-densities) at damping $1/d$ give

~~~math
         d H^{-1/3}\ln(1/H)\ll S\ll d J .                            \tag{3}
~~~

Indeed $\ln(NH^{-1/3}/d)\gg\ln(1/H)$ by $\ln B=o(cB)$.

For $K=\lceil d e^{4B}\rceil$ we claim

~~~math
 \begin{aligned}
    \sum_{k\le K}|s_k|^2/k&\ll_c S,\qquad
             \sum_{k\le N}(k/N)^2 |s_k|^2/k\ll_c S/B,
    \\ \sum_{k\le N,\ m\mid k}|s_k|^2/k&\ll_c S/m+dH\qquad(m\ge1).
 \end{aligned}                                                       \tag{4}
~~~

For the first two estimates, take $b_0=\lceil d e^{-cB/6}\rceil$ and $b_1=\lfloor d e^{-cB/12}\rfloor$. For $Y\ge b_1$ the [translated Fejér estimate used for (10)](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#returning-from-the-damped-sum) gives for every integer $b_0\le b\le b_1$

~~~math
   \sum_{Y\le k\le2Y}\frac{|s_k|^2}k
                \ll\frac{d^2+\sum_{k\le b}|s_k|^2}{b}.
~~~

Average with weights $1/b$. The denominator is $\gg_c B$ and the numerator sums to $O(d^2/b_0+S)=O(S)$. From $b_1$ to $K$ there are $O(B)$ doubled intervals, and with weights $(k/N)^2$ up to $N$ their contributions sum geometrically. Below $b_1$ use $(b_1/N)^2 S$. Finally apply the [rotated self-resultant estimate (5)](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#the-arithmetic-inequalities) at width $K$ and sum the Ramanujan sums over the divisors of $m$. The identity order costs $O_c(S)$, the others together $O(m d(H+d/K))$. The weights are at least $1/8$ up to $N$ and $d/K\ll H$ by the [degree bound](a-weighted-circle-bound-for-the-full-binary-count.md#an-explicit-correction-at-every-multiplier). This proves (4).

## A positive averaging kernel of finite support

We need multipliers $F_k$ with $F_0=1$, $0\le F_k\le1$, $F_k=0$ for $k\ge N$, $1-F_k\ll k/N$, and two more properties. They are the Fourier coefficients of a probability measure on the circle, and for $|z|\le1$,

~~~math
     \Re\sum_{k\ge1} F_k z^k/k\le -\ln|1-z|+O(1/N).                 \tag{5}
~~~

Here the Fourier coefficients at negative indices use even extension. We give the construction since truncating the power series directly could lose (5).

The [finite minorant (3)](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#a-finite-fourier-minorant-with-nonnegative-coefficients) gives (5) at each integer width $r$ with error $(\ln2)/r$ and coefficients $w(k/r)$, where $w=0$ from one on, $w(0)=1$ and for $0<x<1$

~~~math
  w(x)=x\int_0^\infty
       \frac{e^{-xv}-e^{-(2-x)v}}{(1+e^{-v})^2}\,dv .
~~~

At width one the inequality follows directly from $|1-z|\le2$. On $[0,1]$ the function $w$ is smooth with one-sided derivatives at the endpoints. Indeed subtract $x\int_0^\infty e^{-xv}dv=1$ to get a smooth, exponentially convergent integral times $x$. It satisfies $w'<0$ throughout. For $x>0$ set $t=xv$ and differentiate the integrand
$e^{-t}(1-e^{-2(1-x)t/x})/(1+e^{-t/x})^2$, and at zero use the subtracted formula. In particular $-w'$ has a positive minimum.

For a fixed $\beta>1$ sufficiently close to one take $G_j=\sum_{r=1}^N r^{\beta-1}w(j/r)$. For $1\le j\le N$ the centered second difference is

~~~math
 G_{j-1}-2G_j+G_{j+1}
   =j^{\beta-2}\left(-w'(1)+\int_{j/N}^1 x^{1-\beta}w''(x)\,dx
                                      +O(1/j)\right).                  \tag{6}
~~~

The term $r=j$ uses $w(1-1/j)=-w'(1)/j+O(j^{-2})$. For $r>j$ Taylor expansion gives $r^{\beta-3}w''(j/r)$ with total error $O(j^{\beta-3})$. Integration from $j$ to $N$ costs the same error by bounding the derivative by $O(r^{\beta-4})$. This proves (6). The bracket equals $-w'(j/N)+O(\beta-1+1/j)$, uniformly by integrating $x^{1-\beta}-1$. Thus the difference is nonnegative from a fixed $j_0$ on. For $j=j_0-1,\ldots,1$ add, if needed, a bounded positive multiple of the sequence $w(k/j)$ to restore nonnegativity there. This changes the difference at $j$ by a positive multiple of $w(1-1/j)$ and leaves later differences unchanged. The required multiples stay bounded since (6) bounds all initial differences uniformly.

Divide the adjusted sequence by its value at zero, which is $\asymp N^\beta$. The resulting convex sequence is a convex combination of triangular Fejér coefficients, with weights $j(F_{j-1}-2F_j+F_{j+1})$ at widths $j$. This proves positivity as Fourier coefficients of a probability. The weighted average of $1/r$ in the original construction is $O(1/N)$, giving (5) and $1-F_k\ll k/N$ by the derivative bound.

The coefficients $F_{ik}$ obey (5) with error $O(i/N)$, by averaging over the $`i`$th roots of $z$ and multiplying by $i$. Products $F_{ik}F_{jk}$ have error $O((i+j)/N)$ by integrating the first bound over the rotation law of the second and then using the second. All statements on the boundary follow by radial limits.

## Removing the last cycle lengths

Set $M=y^2$ and $\chi(m)=\prod_{p\mid m,\ p>M}(1-1/p)^4$. Put $u^\chi_k=\sum_{m\mid k}m\lambda_m\chi(m)$. We claim

~~~math
  \|u^\chi\|_N\ll\sqrt E,\qquad
  |\langle Fs,u-u^\chi\rangle_N|\ll_c S/y .                           \tag{7}
~~~

At a prime $p>M$ with $a=(1-1/p)^4$, multiplying the cycles of lengths divisible by $p$ by $a$ changes the local trace coordinate $u_j$ at valuation $j\ge1$ to $a u_j+(1-a)u_0$ and keeps valuation zero unchanged. After normalization by $1/\sqrt k$, the off-diagonal column has entries $(1-a)p^{-j/2}$ of norm $O(p^{-3/2})$. Thus the product differs from diagonal multiplication by $\chi(k)$ in operator norm by $O(M^{-1/2})$ by telescoping. All these maps only raise valuations, allowing restriction to $k\le N$. For the diagonal part use (4) to obtain

~~~math
    \sum_{k\le N}(1-\chi(k))^2\frac{|s_k|^2}k
        \ll_c \sum_{M\lt p\le N}\frac1p(S/p+dH)
        \ll_c S/M+dH B\ll_c S/y^2 .
~~~

This proves (7).

Take $U_0=cB/20$, $U_i=2^i U_0$. Choose a smooth function $\psi$ equal to one on a neighborhood of $[0,1]$, zero on $[2,\infty)$ and valued in $[0,1]$ with the Fourier decay in the [local cycle estimate](a-local-estimate-for-the-orders-in-an-integer-cycle-count.md#two-bounds-on-one-range-of-cycle-lengths), by the interval construction there. Put $f(t)=\psi(t)-\psi(2t)$ for $t\ge0$ and zero otherwise. This has support in $[1/2,2]$ with the same type of Fourier decay. Indeed one can multiply the full difference by a smooth interval cutoff equal to one on $[1/2,2]$ and zero on the negative half-line, then convolve the transforms. For $t\ge0$,

~~~math
            \sum_{i\ge0} f(t/U_i)=1-\psi(2t/U_0) .
~~~

Thus in $u^\chi$ we may use these smooth parts at $t=\ln(N/m)$ and a remainder supported at $m\ge Ne^{-U_0}$. Only $O_c(B)$ parts are needed since $U_i\le2\ln N$ suffices.

To bound the remainder $v$, let $\mathcal I$ denote the nonzero cycle counts in this final range and $A=|\mathcal I|$. We may assume $A>0$. The [sparse inversion bound (4)](a-local-estimate-for-the-orders-in-an-integer-cycle-count.md#the-inverse-on-the-selected-rows) gives $A\le e^{O_c(B)}$ since $E/N\ll J B$. Using this count in the same inequality gives

~~~math
       A N e^{-U_0}\le\sum_{m\in\mathcal I}m|\lambda_m|^2
                               \le e^{o_c(B)} E .
~~~

For the reverse map, the absolute Gram entries taking $\sqrt m\lambda_m$ to $v_k/\sqrt k$ are bounded by

~~~math
       (1+U_0)\frac{\gcd(m,l)}{\sqrt{ml}}
~~~

by summing over common multiples. The norm of this gcd matrix on $A$ indices is $e^{o_c(B)}$. Indeed it is entrywise bounded by the row Gram matrix of the nonnegative divisor map with entries $\mathbf1_{j\mid m}\sqrt{j/m}$, whose norm is bounded by the [tensor estimate in the proof of (6)](../2026-12-22/a-restricted-bound-for-a-smooth-divisor-sum.md#two-variants) with the extra factor $O(\sqrt{1+B})$ allowed. More precisely this gives the sufficient norm bound $O((1+B)\exp(C(\ln(2A))^{2/3}))$ for the gcd matrix. Hence $`\|v\|_N^2\le e^{o_c(B)} E`$. But (4) limits the $s$ energy on its support to

~~~math
       O_c\big(A(S e^{U_0}/N+dH)\big)
          \ll_c S\exp(-cB/2),
~~~

using $A\le (E/N)e^{U_0+o_c(B)}$, $E\le4S$ and (3). Thus the remainder contributes $O_c(S e^{-cB/5})$ to the pairing with $Fs$.

## The cost of each remaining part

Fix $U=U_i$ and let $C=\sum_q a_q C_q$ be the measure in the [local estimate (1)](a-local-estimate-for-the-orders-in-an-integer-cycle-count.md#two-bounds-on-one-range-of-cycle-lengths). Here $C_q$ is counting measure on the primitive roots of order $q$. The hypotheses hold because $U\ge cB/20$ and $E/N\ll JB$. We have

~~~math
       \sum_q \phi(q)(U+\ln(N/q))|a_q|^2\ll_c E,\qquad
               M_U:=\sum_q\phi(q)|a_q|\ll_c E\ln(2y)/U .               \tag{8}
~~~

The same bounds hold for either sign part separately. For positive coefficients the trace $C(k)=\sum_q a_q c_q(k)$ satisfies

~~~math
                        \|C(\cdot)\|_N^2\ll_c E .                     \tag{9}
~~~

To see this, use the [finite minorant (3)](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#a-finite-fourier-minorant-with-nonnegative-coefficients) at width $K$ as in (4). Sum it over pairs of roots. Between distinct orders the log kernel sum is nonpositive by the integral resultant. Within one order $q$ the coincident pairs cost at most $\phi(q)(\ln K+O(1))$ in the Fourier sum, and the remaining log kernel sum is minus the log absolute discriminant of the cyclotomic polynomial. This log absolute discriminant equals

~~~math
                \phi(q)\left(\ln q-\sum_{p\mid q}
                                        \frac{\ln p}{p-1}\right).
~~~

Indeed take the derivative at a primitive root in the Möbius product for the polynomial. The factor $X^q-1$ contributes $q$ in modulus. For squarefree $r>1$ dividing $q$, the product of the moduli of $1-\zeta^{q/r}$ over primitive $\zeta$ equals $\Phi_r(1)^{\phi(q)/\phi(r)}$. Only primes $r$ contribute, with $\Phi_r(1)=r$, by factoring $(X^r-1)/(X-1)$ at one and inducting on $r$. The prime sum is $O(B)$ by splitting at $J^2$ and using $\sum_{p\le X}(\ln p)/p\ll\ln X$. Since $K\ge2N$, the weights on the required terms are at least $1/8$. We obtain

~~~math
      \|C(\cdot)\|_N^2\ll
        \sum_q \phi(q)(B+\ln(N/q))a_q^2+M_U^2/K\ll_c E
~~~

by (8) and $E\ll dJ$. For $D_p=\sum_q a_{pq}C_q$ with $p\le e^B$, the same proof gives $`\|D_p(\cdot)\|_N^2\ll_c E/p`$, using $\phi(pq)\ge(p-1)\phi(q)$, $\ln p\le B$ and mass at most $M_U/(p-1)$.

## Averaging the powers before summing the parts

Take $\nu$ with coefficients $F_k s_k$ on the positive frequencies and mass $d$, the convolution of the folded root measure with the probability constructed in (5). Write $\nu_i$ for pushforward by the $`i`$th power and $\mathcal B$ for the pairing with $-\ln|1-z\bar w|$ on the circle. It is the real part of the inner product with weights $1/k$ on the positive Fourier coefficients. The [resultant estimates (7)](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#pairing-the-compressed-cycles-with-the-folded-roots) now read, with $h=H+d/N\ll B/y$,

~~~math
 \begin{aligned}
       \mathcal B(\nu_i,\nu_j)&\le\mathbf1_{i=j} S+O((i+j)dh),
       \\ \mathcal B(\nu,C_q)&\le O(\phi(q)h).
 \end{aligned}                                                       \tag{10}
~~~

Indeed (5) for the product $F_{ik}F_{jk}$ gives the different-power comparison at cost $O((i+j)d^2/N)$. On the diagonal sum over rotations of $\nu$ through all $`i`$th roots of unity. The identity costs at most $S$ and the remaining rotations use (5) for $F_k^2$ and the nonzero product of differences by the quotient assumption. In the second line use (5) once. No values of the trace being fitted past $N$ are used.

For either positive part in (8), average over primes $p\in[R,4R]$, where

~~~math
       R=\min\{y^{1/3}(U/U_0)^{1/4},e^{cB/12}\}.
~~~

For large $d$ these primes are below $e^B$, and their number $m$ is $\gg R/\ln(2R)$. The [pullback comparison preceding (8)](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#pairing-the-compressed-cycles-with-the-folded-roots) uses only (10) and the fact that the full pullback of $C+D_p$ by $p$ contains $C$. It gives

~~~math
  -O(M_U h)\le -\mathcal B(\nu,C)
    \le -\mathcal B(\nu_p,C)-\mathcal B(\nu_p,D_p)+O(R M_U h).
~~~

The average of the $\nu_p$ has energy at most $S/m+O(Rdh)$ and each one at most $S+O(Rdh)$. Their positive Fourier coefficients vanish beyond $N$. Using (9) and its version for $D_p$ in Cauchy–Schwarz proves for the original signed part

~~~math
   |\mathcal B(\nu,C)|\ll_c
      R M_U h+\sqrt{E(S/m+Rdh)}+\sqrt{E(S+Rdh)/R}.
~~~

Summing over $U=2^i U_0$, the first terms cost $O_c(E y^{-2/3}\ln(2y))$ by (8). The terms with $Rdh$ cost $O_c(B\sqrt{E e^{cB/12}dB})=o_c(S/B)$ by (3). For the others, the sum of $\sqrt{\ln(2R)/R}$ up to the cap is $O(y^{-1/6}\sqrt{\ln(2y)})$ by geometric summation, and the $O_c(B)$ capped terms together are $o_c(1/B)$. Thus the total cost is $O_c(S y^{-1/8})$.

The sum of these pairings is $\langle Fs,u^\chi-v\rangle_N$. Use (7) and the remainder estimate. Finally (4) and $1-F_k\ll k/N$ bound the cost of replacing $Fs$ by $s$ against the original $u$ by $O_c(S/\sqrt B)$. This proves (2) and (1).
