# Rotations and prime exponents at the leading rate

Suppose a reduced polynomial attains the leading $9/4$ rate along a sequence. We ask how its conjugates at an arbitrary power $a$ can interact with the conjugates at powers $bp$ for a fixed integer $b$ and a growing prime $p$. We allow all primitive rotations of **any** order, with no upper bound on that order.

When $aH=o(\ln Z)$, the mean log resultant per degree and rotation must be $o(\ln Z)$, apart from the forced Frobenius factor. At $aH\asymp\ln Z$ there is a two-sided estimate if we retain a correction for very close pairs. For any fixed tolerance, the exceptional choices of power and rotation order have bounded total totient. Above this scale the corrected estimate holds in mean square over primes without exceptions in the choice of power or order.

## The quantities

Let $P$ be a monic irreducible polynomial of a nontorsion algebraic unit, with roots $`z_1,\ldots,z_d`$. Suppose no quotient of two distinct roots is a root of unity. Write

~~~math
   H=\ln M(P),\qquad Z=(9/(4H))^{1/3},\qquad
   L=\ln Z,\qquad J=\ln d,\qquad Y=4Z^2L/3 .
~~~

Assume throughout that

~~~math
                    H\longrightarrow0,\qquad J\sim ZL .              \tag{1}
~~~

Equivalently $d\to\infty$ and $H\sim(9/4)(\ln\ln d/\ln d)^3$. This is the equality case at the leading order of the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md). It includes the reduced [lifts at the leading ordinary rate](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#actual-minima-at-nearby-binary-lengths). Existence of such a sequence is not assumed outside the implications proved here.

Fix a positive integer $b$. Take positive integers $a,m$ allowed to depend on the input, and put

~~~math
     A=aH,\qquad g=\varphi(m),\qquad
     \tau=d^{-1}e^{-\sqrt J},\qquad
     x(v,w)=\frac{|v-w|}{\max(|v|,|w|)} .
~~~

Write $`\ln_+ t=\max(0,\ln t)`$ for positive $t$. For odd primes $p\le Y$ use

~~~math
 \begin{aligned}
  R_p&=\frac1{dg}\ln\left|
             \prod_{\mathop{\mathrm{ord}}\zeta=m}\prod_{i,j}
                        (z_j^{bp}-\zeta z_i^a)\right|,
  \\ C_p&=\frac1{dg}\sum_{\mathop{\mathrm{ord}}\zeta=m}\sum_{i,j}
                    \ln_+\frac{\tau}{x(z_j^{bp},\zeta z_i^a)},
                   \qquad R_p^*=R_p+C_p .
 \end{aligned}                                                       \tag{2}
~~~

Omit the one prime $p=a/b$ if $m=1$ and this prime occurs. All remaining products are nonzero integers as verified below. Let $\mathcal P$ denote the remaining primes and put

~~~math
    u_p=\frac3{2Z}(1-p/Y),\qquad U=\sum_{p\in\mathcal P}u_p\sim Z/2,
     \qquad \langle f\rangle=U^{-1}\sum_{p\in\mathcal P}u_p f_p .
~~~

Angle brackets on a list always refer to this weighted mean. Put $`\iota=\mathbf1_{\{a=b,\ m=1\}}`$. On the diagonal $\iota=1$ we have $`R_p\ge\ln p`$ even for $`b>1`$.

## Uniform estimates

**Below the transition.** If $A=o(L)$, then uniformly in the rotation order,

~~~math
 \boxed{\displaystyle
    \frac1{|\mathcal P|}\sum_{p\in\mathcal P}
       \big(R_p-\iota\ln p+C_p\big)=o(L).}                            \tag{3}
~~~

All summands are nonnegative. In particular, apart from the explicit diagonal, the mean of the raw logarithms tends to zero after division by $L$. This holds throughout $a=o(Z^3L)$, including stretches containing arbitrary prime powers. For fixed $a,b,m$ with coprime $a,b$ off the diagonal, this removes a threshold of order $L$ from the [earlier estimate (6) for rational ratios](../2026-12-21/a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#the-cost-of-the-ordinary-prime-powers) on the full prime range here. That estimate also treats many ratios simultaneously with different weights.

**In the transition.** Uniformly for $A\le K L$, with $K$ fixed, we have

~~~math
                    \langle R^*-\iota\ln p\rangle\le A+o(L).
~~~

For every fixed $`\epsilon>0`$ the set of exceptions

~~~math
  \mathcal E=\{(a,m): A\le K L,\quad
             \langle R^*-\iota\ln p\rangle\lt A-\epsilon L\}
~~~

satisfies, for all sufficiently large inputs depending on $b,K,\epsilon$,

~~~math
          \boxed{\displaystyle
                     \sum_{(a,m)\in\mathcal E}\varphi(m)
                             \ll_b \epsilon^{-2}.}                   \tag{4}
~~~

Thus, outside this set, any shortfall of the weighted raw mean below $A+\iota\langle\ln p\rangle$ by more than $\epsilon L$ must appear in the close pairs of (2), to within $\epsilon L$.

**Mean square.** For all $a,m$ without a size restriction,

~~~math
   \boxed{\displaystyle
    \frac1{|\mathcal P|}\sum_{p\in\mathcal P}|R_p^*-A|^2
       \ll_b \frac{L^2}{g}+\frac{AL}{Z}+\frac{(A+L)^2}{J}.}         \tag{5}
~~~

Consequently the root mean square error is $o(A+L)$ whenever $g\to\infty$ or $A/L\to\infty$. In the latter case, for every fixed $`\epsilon>0`$, all but a vanishing fraction of primes satisfy either $`R_p\ge(1-\epsilon)A`$ or $`C_p\ge\epsilon A/2`$. The mean square estimate alone does not force a large raw resultant.

## A vector for an arbitrary rotation order

Use $`P_c`$ for the polynomial on the $`c`$th powers of the roots, including $`P_1=P`$. It is irreducible of degree $d$ by the hypothesis on quotients, and has log measure $cH$. Consider the same [family of rotation tests](../2026-12-21/a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#the-polynomials-are-disjoint), here in the form

~~~math
       F=F_{a,m}=\prod_{\mathop{\mathrm{ord}}\zeta=m}\prod_i
                                     (X^b-\zeta z_i^a).
~~~

It is monic integral by Galois invariance, has unit constant term, degree $bdg$ and log measure $gA$. It is squarefree since an equality $`\zeta z_i^a=\zeta' z_j^a`$ forces $i=j$ and $\zeta=\zeta'$. At fixed $b$ the polynomials for distinct pairs $(a,m)$ are coprime. Indeed a root has absolute logarithmic height $aH/(bd)$, determining $a$. Equality then forces equal rotations. For the same reason $F$ and $`P_c`$ have a common root exactly when $a=bc$ and $m=1$. Consequently the product defining $`R_p`$ is the resultant of $`P_p,F`$, up to sign, with the single omission already made. In the diagonal case it contains the resultant of $`P_p,P`$ as a factor in the integers, since $P\mid F$. This factor is divisible by $p^d$ by Frobenius and the norm at a root of $P$.

For $s=\tau$ or $`s=\tau'=d^{-1}e^{-\sqrt J/2}`$ use the [positive kernel (5)–(6)](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#a-positive-kernel-for-the-log-distances). Normalize the vector $`v_s(B)`$ of each root list by dividing the sum of its kernel vectors by $\sqrt d$, always using the original $d$. For two distinct nonzero roots $v,w$ let

~~~math
      y=e^{-|\ln|v|-\ln|w||+i(\arg v-\arg w)},\qquad
      c_s(v,w)=\ln\frac{e^{s/2}|1-e^{-s}y|}{|1-y|}.
~~~

Here $`|1-y|=x(v,w)`$ and $`c_s\ge0`$. For disjoint monic integral unit polynomials $B,D$ of degrees $`d_B,d_D`$ and log measures $`H_B,H_D`$ define

~~~math
     \mathcal R_s(B,D)=\ln|\mathop{\mathrm{Res}}(B,D)|
             +\sum_{B(v)=D(w)=0}c_s(v,w).
~~~

With the dot denoting the real inner product, the kernel identities are

~~~math
 \begin{aligned}
  d\,v_s(B)\cdot v_s(D)
      &=d_DH_B+d_BH_D+s d_Bd_D/2-\mathcal R_s(B,D),
  \\ d\,\|v_s(B)\|^2
      &\le d_B\ln\frac1{1-e^{-s}}+2d_BH_B+s d_B^2/2
                                      \quad(B\ \text{squarefree}).
 \end{aligned}                                                       \tag{6}
~~~

In the last line we discarded the nonpositive term $`-\ln|\mathop{\mathrm{disc}}B|`$. Write $`v_c=v_s(P_c)`$ and $`w=w_{a,m}=v_s(F)/g`$, suppressing $s$. The degree and measure formulas give

~~~math
 \begin{aligned}
  \|w\|^2&\ll_b J/g+A+sd,
  \\ w_{a,m}\cdot w_{a',m'}&\le b(A+A')+sdb^2/2
                                   \qquad((a,m)\ne(a',m')),
  \\ R_{p,s}:=\frac{\mathcal R_s(P_p,F)}{dg}
                       &=A+bpH+sdb/2-v_p\cdot w .
 \end{aligned}                                                       \tag{7}
~~~

In particular even the cost of the damping has no growth with $m$ after normalization.

## Two bounds on the prime vectors

First, at either damping,

~~~math
       T=v_1+\sum_{p\in\mathcal P}u_pv_p,\qquad
                        \|T\|^2=o(J).                               \tag{8}
~~~

This is the [prime cancellation (8)](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#the-cancellation-at-one-polynomial). To recall the calculation, $`\|v_c\|^2\le J+o(J)`$ uniformly for $c=1$ and the chosen primes. At distinct indices the dot product is at most $(c+c')H+sd/2$, less $\ln p$ when the two indices are $1,p$. By partial summation,

~~~math
        \sum u_p^2\sim 1/2,\qquad
        \sum p u_p\sim 2Z^3L/9,\qquad \sum u_p\ln p\sim ZL .
~~~

Omitting at most one prime leaves these asymptotics uniform. Expanding the square gives

~~~math
 \|T\|^2\le J(1+\sum u_p^2)+2H(1+U)(1+\sum p u_p)
                       -2\sum u_p\ln p+o(J)=o(J).
~~~

Second, for any real coefficients $`t_p`$,

~~~math
              \left\|\sum_p t_p v_p\right\|^2
                          \ll J\sum_p t_p^2 .                       \tag{9}
~~~

Indeed for nonnegative coefficients use (6), the diagonal bound and the off-diagonal upper bound $2YH+sd/2\ll L/Z$. There are $\asymp Z^2$ primes, so Cauchy–Schwarz gives (9). Split coefficients of either sign into positive and negative parts and use the triangle inequality. By duality this gives $`\sum_p|v_p\cdot w|^2\ll J\|w\|^2`$. Hence (7) implies

~~~math
    \frac1{|\mathcal P|}\sum_p |R_{p,s}-A|^2
       \ll_b (YH)^2+(sd)^2+\frac{J}{Z^2}(J/g+A+sd)
       \ll_b \frac{L^2}{g}+\frac{AL}{Z}+\frac{L^2}{Z^2}.            \tag{10}
~~~

## Isolating the possible deficit in the mean

Assume $A\le KL$. Sum (7) at $s=\tau$. Since $`\|w\|\ll_{b,K}\sqrt J`$, (8) gives

~~~math
          \langle R_{\cdot,\tau}\rangle
                   = A+\frac{v_1\cdot w}{U}+o(L),                    \tag{11}
~~~

uniformly, using $J/U\sim2L$ and $YH=o(1)$. If $\iota=0$, the lists $P,F$ are disjoint and (7) applies also at $p=1$. Therefore $`v_1\cdot w\le A+bH+\tau db/2=o(J)`$.

If $\iota=1$, then $`F=P_b(X^b)`$ contains $P$ once. Its remaining factor is coprime to $P$, has degree $(b-1)d$ and log measure $(b-1)H$. Thus $`v_1\cdot w\le J+o(J)`$ by (6). The mean is at most $A+2L+o(L)$, while $`R_{p,\tau}\ge\ln p`$ and $\langle\ln p\rangle\sim 2L$. Here $A=bH=o(L)$, giving

~~~math
          \langle R_{\cdot,\tau}-\iota\ln p\rangle
                             \le A+o(L)                              \tag{12}
~~~

in both cases.

For the lower estimate fix $`\epsilon>0`$. Consider any finite family of pairs with $A\le KL$ and $`v_1\cdot w\le-\epsilon J/4`$. Write $M$ for the sum of their $g$'s. At this common damping, (7) gives

~~~math
       \left\|\sum_{a,m} g\,w_{a,m}\right\|^2
                     \ll_b JM+(KL+\tau d)M^2.
~~~

In the diagonal terms we used $\sum g^2\le M^2$. Pairing with $`v_1`$ and squaring,

~~~math
       \epsilon^2 J^2 M^2\ll_b J\big(JM+(KL+\tau d)M^2\big).
~~~

Since $L=o(J)$ the second term is absorbed for large inputs. Hence $`M\ll_b\epsilon^{-2}`$. The estimate is independent of the finite family and thus holds also for the full set of pairs satisfying these conditions. By (11) and $J/U\sim2L$, it controls every off-diagonal loss greater than $\epsilon L$ in (11) even after an additional uniform $o(L)$ change to the mean. The diagonal needs no such bound since $`R_p\ge\ln p`$ and $A=o(L)$ there.

## Replacing the damping by the close pairs

We verify uniformly at each remaining prime that

~~~math
                0\le R_{p,\tau}-R_p^*
                        \ll_b J^{-1/2} R_{p,\tau'}.                  \tag{13}
~~~

First, for individual roots as in (6),

~~~math
    0\le c_\tau(v,w)-\ln_+\frac{\tau}{x(v,w)}
                              \ll J^{-1/2}c_{\tau'}(v,w).             \tag{14}
~~~

Indeed $`e^{s/2}|1-e^{-s}y|\ge2\sinh(s/2)\ge s`$, and the opposite estimate $`|1-e^{-s}y|\le |1-y|+s`$ bounds the difference in (14) by $\ln2+\tau/2$. When $`x\le\sqrt{\tau\tau'}`$, we have $`c_{\tau'}\ge\ln(\tau'/x)\ge\sqrt J/4`$. Otherwise $`\ln_+(\tau/x)=0`$. Write

~~~math
             c_s=\tfrac12\ln(1+h_s),\qquad
             h_s=\frac{(e^s-1)(1-e^{-s}|y|^2)}{x^2}.
~~~

Then $`h_\tau\ll(\tau/\tau')h_{\tau'}`$ and $`h_\tau\ll\tau(x+\tau)/x^2\ll\sqrt{\tau/\tau'}`$ by $`1-|y|^2\le2x`$. Use the first inequality when $`h_{\tau'}\le1`$ and the second otherwise. This proves (14).

For a given factor with $`v=z_j^p`$ and $`u=\zeta z_i^a`$, consider the $b$ roots $w$ of $w^b=u$. Then

~~~math
                   x(v^b,u)=\prod_{w^b=u}x(v,w).
~~~

If $b=1$ the corrections agree exactly. Otherwise at most one $w$ can have $`x(v,w)<\tau`$ for large inputs, since all lie on one circle with fixed mutual angular separations. If $`x(v^b,u)<\tau`$, the smallest factor is at most $`\tau^{1/b}`$. Whenever the smallest factor is at most $`\tau^{1/b}`$, the product of the other factors is $`b+o_b(1)`$, uniformly. Indeed after division by the closest root the ratio of $v$ to that root tends to one, and the remaining factors tend to $`|1-\omega|`$ over the nonidentity $`b`$th roots of unity. Their product tends to $b$ by the derivative of $X^b-1$ at one.

Consequently for large inputs

~~~math
  0\le\sum_{w^b=u}\ln_+\frac{\tau}{x(v,w)}
                       -\ln_+\frac{\tau}{x(v^b,u)}
       \le \ln(2b)\,\mathbf1_{\{\min_{w^b=u}x(v,w)<\tau\}}.
~~~

The right side is $`O_b(J^{-1/2})`$ times the sum of the corresponding $`c_{\tau'}`$ by the small-distance case of (14). Summing over $i,j,\zeta$ proves (13), since the raw log resultant is nonnegative.

By (10) the root mean square of $`R_{p,\tau'}`$ is $`O_b(A+L)`$. Now (13) and (10) prove (5), using $J\ll Z^2$. Also $`u_p/U\ll1/|\mathcal P|`$, so the change in the weighted mean is $o(L)$ for $A\le KL$. This proves (4) and the asserted upper bound by (11)–(12).

Finally suppose $A=o(L)$. The nonnegative list $`R_p^*-\iota\ln p`$ has weighted mean $o(L)$. For fixed $`0<\eta<1`$ and $p\le(1-\eta)Y$, the weights divided by $U$ are $`\gg\eta/|\mathcal P|`$. The contribution of these primes to the unweighted mean is therefore $`o_\eta(L)`$. The other primes have proportion $\eta+o(1)$ by the prime number theorem. Their contribution is $`O_b((\eta+o(1))^{1/2}L)`$ by (5) and Cauchy–Schwarz. Sending $\eta$ to zero proves (3).

These restrictions hold for the same polynomial over every stretch of exponents in the stated ranges. They leave open whether the simultaneous restrictions can be realized by conjugates of units with (1).
