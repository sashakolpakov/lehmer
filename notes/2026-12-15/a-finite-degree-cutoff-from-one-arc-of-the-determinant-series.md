# A finite degree cutoff from one arc of the determinant series

At each even degree $d\ge8$, take every monic irreducible reciprocal noncyclotomic integer polynomial $P$ of degree $d$ with coefficient magnitudes at most $2^{d+1}$ and no root-of-unity quotient between distinct roots. Let $\Delta_k(P)$ be the Gram determinant of the coefficient vectors of $P,XP,\ldots,X^{k-1}P$. Put

~~~math
 R(P)=\frac{\Delta_{d^2}(P)}{\Delta_{d^2-1}(P)},\qquad
 c_d=\sum_{\deg P=d} R(P)^{-d^2},\qquad
 F(z)=\sum_{d\ge8}c_d z^{d^2}.
~~~

Empty degrees have coefficient zero. Every coefficient is an exact rational number obtained from the whole degree list. **A bounded analytic extension at any one angle on the unit circle gives an explicit last degree to check.** The series already has derivatives of every order on that circle. A positive extension radius for the unrestricted list remains open.

There is a simpler certificate when a bound on the positive real axis is available. If $F(q)\le L$ for a real $q>1$, every polynomial with $R(P)\le s$, where $1<s<q$, contributes at least $(q/s)^{d^2}$. All such polynomials have

~~~math
 d^2\le\frac{\ln\max(1,L)}{\ln(q/s)}.                                      \tag{1}
~~~

This gives a finite search over the original polynomials from one upper bound. The local result below establishes a way to obtain such coefficient control from an arc where the summands can cancel. [Degree lists, rational determinants and reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## What the coefficients actually measure

Write $H(P)=\ln M(P)$ for log Mahler measure. The existing determinant comparison gives

~~~math
 2H(P)\le\ln R(P)\le2H(P)+\frac{2(d-1)H(P)+d\ln(d^2+d)}{d^2}.          \tag{2}
~~~

Let $h$ be the lower limit, as $d$ tends to infinity, of the least $H(P)$ at degree $d$, assigning $+\infty$ to an empty list. Then the radius of convergence $\rho_F$ satisfies

~~~math
 \ln\rho_F=\liminf_{d\to\infty}\min_{\deg P=d}\ln R(P)=2h .             \tag{3}
~~~

In particular, the positive gap is equivalent to $\rho_F>1$. Isolated low-degree minima have no effect on (3) and are included separately in the finite search.

Here the number of polynomials being summed matters. Reciprocity leaves only $d/2$ free integer coefficients, so the full list has at most $(2^{d+2}+1)^{d/2}\le e^{d^2}$ members. For each fixed $B>0$ the number $N_d(B)$ with $H(P)\le B$ is much smaller. Corollary 1 of Amoroso and Mignotte bounds the maximum of $|P|$ on the unit circle by $(27d^3e^B)^{2\sqrt d}$. Fourier inversion bounds each coefficient by the same number. Hence

~~~math
 \ln\max(1,N_d(B))\le \tfrac d2\ln3+d^{3/2}\big(3\ln(3d)+B\big).
~~~

The contribution of these polynomials to $c_d$ is at most $N_d(B)\exp(-2d^2\min H(P))$. Those above $B$ contribute at most $\exp((1-2B)d^2)$. Taking upper limits of $d^2$-th roots, then sending $B$ to infinity, proves $\limsup c_d^{1/d^2}\le e^{-2h}$. Along any sequence realizing a finite $h$, retaining its minimizing term and applying (2) gives the opposite inequality. The root test proves (3), including the case $h=+\infty$. [Amoroso and Mignotte, Corollary 1](https://iris.unito.it/retrieve/d319db0a-3c6d-4f6d-ab8e-9ab54916190b/inequa.pdf#page=2) · [Gram comparison](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

There is also an effective unconditional tail estimate. For $\ln d\ge32$,

~~~math
 c_d\le 2\exp\!\left(-\frac{2d^2}{(\ln(3d))^3}\right).                    \tag{4}
~~~

Use the preceding split at $B=1$. For $u=\ln d\ge32$ the logarithmic count of the first part is at most $4u d^{3/2}\le2d^2/(\ln(3d))^3$. The latter comparison follows from $4u(u+\ln3)^3\le2e^{u/2}$, which holds at 32 and persists by logarithmic differentiation. Each term in this part is at most $\exp(-4d^2/(\ln(3d))^3)$ by Voutier and (2). The second part is at most $e^{-d^2}$. Thus (4) bounds the remainder after any sufficiently large truncation on $|z|\le1$, including after any fixed number of angular derivatives. For example, for $\ln D\ge32$ it gives the elementary upper bound $2e^{-D}/(1-e^{-1})$ on the sum over degrees $d\ge D$ on the unit circle. At $q>1$ the factor $q^{d^2}$ eventually exceeds the decay supplied by (4). [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

### A numerical tail bound with an increasing weight

Put $u_d=(\ln\ln d/\ln d)^3$. For $\ln D\ge32$ and $0\le a<9/20$, put $t=9/20-a$. Then

~~~math
 \sum_{d\ge D} c_d\exp(a d^2u_d)
 \le \frac{2\exp(-tD^2u_D)}{1-\exp(-tD u_D)}.
~~~

To see this, split the sum defining $c_d$ at $H=1$ as above. Voutier gives $2H>u_d/2$. On the low-measure list the logarithm of the count is at most $2d^2/(\ln(3d))^3\le d^2u_d/20$, since $(\ln32)^3>40$. The high-measure list contributes at most $e^{-d^2}$. Thus $c_d\le2\exp(-9d^2u_d/20)$. Also $d u_d$ increases in this range, because its logarithmic derivative with respect to $\ln d$ is $`1-3/\ln d+3/(\ln d\,\ln\ln d)>0`$. Hence $d^2u_d\ge dD u_D$ for $d\ge D$ and the geometric sum gives the stated bound. [Voutier, main theorem](https://arxiv.org/pdf/1211.3110#page=3)

For example, at $D=2^{47}$ and $a=2/5$ the entire weighted tail is less than $4\exp(-10^{24})$. This is a finite numerical truncation even with weights corresponding to radii $q_d=\exp(2u_d/5)>1$. These radii decrease to one. For the finite search in (1), the same $q>s>1$ must apply at every later degree.

## An explicit cutoff from one complex disk

Fix any real angle $\theta_0$. Suppose $f(\theta)=F(e^{i\theta})$ on the real axis extends holomorphically to $|\theta-\theta_0|<b$, with absolute value bounded there by a known $K$. Choose $0<a<\pi$ and $0<t<\eta$ with $a+\eta<b$. Define

~~~math
 D=\max(8,\lceil\pi/a\rceil),\quad
 C=K+\sum_{d\lt D}c_d e^{b d^2},\quad
 L=\max\!\left(1,\frac{\sqrt2\,C}{1-t/\eta}\right).
~~~

For every $1<s<e^t$, **every polynomial with $R(P)\le s$ occurs by degree**

~~~math
 \max\!\left(D-1,\left\lfloor\sqrt{\frac{\ln L}{t-\ln s}}\right\rfloor\right).
                                                                            \tag{5}
~~~

All quantities on the right are finite calculations from the disk certificate. Rounding the cutoff upward is sufficient when using rational enclosures.

To prove (5), give the arc $|\theta-\theta_0|\le a$ the probability density $w=(1-|\theta-\theta_0|/a)/a$. Its Fourier coefficient at $v\ne0$ has magnitude at most $4/(a^2v^2)$ by integrating the triangle. For the exponentials $e^{id^2\theta}$ with $d\ge D$ the Gram matrix in this weight has diagonal one. The absolute sum of the off-diagonal entries in each row is at most

~~~math
 \frac{1}{a^2D^2}\sum_{j\in\mathbb Z\setminus\{0\}}\frac1{j^2}
      =\frac{\pi^2}{3a^2D^2}\le\frac13 ,
~~~

because $|d^2-e^2|\ge2D|d-e|$. Thus the squared norm of any finite linear combination is at least half the sum of its squared coefficients, by bounding each cross term with the sum of the two squares. Absolute convergence extends this to every boundary derivative of the tail by (4).

Subtract the terms with $d<D$ from $f$. The resulting function has modulus at most $C$ in the disk. On the chosen real arc its $k$-th derivative is bounded by $C k!\eta^{-k}$ by Cauchy's inequality. Applying the Gram estimate to that derivative shows, separately for every $d\ge D$ and $k\ge0$,

~~~math
      c_d d^{2k}\le \sqrt2 C k!\eta^{-k}.
~~~

Multiply by $t^k/k!$ and sum over $k$. This gives $c_d e^{t d^2}\le L$. Every degree-$`d`$ term with $R(P)\le s$ gives $c_d\ge s^{-d^2}$, proving (5). Since $t$ may approach $b$, existence of such a disk also implies $\rho_F\ge e^b$ by (3) or the root test. Conversely, if $\rho_F>1$, the defining series extends at every angle to each disk of angular radius less than $\ln\rho_F$.

## Derivatives at a single fifth root of unity

There is also a pointwise test requiring no estimate on an interval. Set $\theta_5=2\pi/5$, $\kappa=\cos(2\pi/5)>0$, and let $f^{(k)}$ denote the angular derivative. All these derivatives exist by (4). The only square residues modulo five are $0,1,4$. Thus at every $k\ge0$,

~~~math
 \kappa\sum_d c_d d^{2k}
 \le \mathop{\rm Re}\big(i^{-k} f^{(k)}(\theta_5)\big)
 \le \sum_d c_d d^{2k}.
~~~

For every $t\ge0$, multiply by $t^k/k!$ and sum. Positivity gives, including possible infinite values,

~~~math
 \kappa F(e^t)\le
 \sum_{k\ge0}\mathop{\rm Re}\big(i^{-k} f^{(k)}(\theta_5)\big)
                           \frac{t^k}{k!}
 \le F(e^t).
~~~

Consequently the Taylor series in $t$ in the middle has radius exactly $\ln\rho_F$. A proved bound $|f^{(k)}(\theta_5)|\le A k! b^{-k}$ for all $k$ supplies the explicit upper bound $F(e^t)\le A/[\kappa(1-t/b)]$ at every $0<t<b$. Substituting this in (1) gives the numerical stopping rule using only estimates at that one angle.

## The unconditional asymptotic for the derivatives

Write $\ell(v)=(\ln\ln v/\ln v)^3$ for $v\ge16$ and $U_k=\sum_d c_d d^{2k}$. Let $A$ be the lower limit over admissible inputs of $H(P)/\ell(d)$ as the degree tends to infinity. Then

~~~math
 \limsup_{k\to\infty}\ell(k)\left(\frac{U_k}{k!}\right)^{1/k}
       =\frac{1}{16A}\le\frac1{36},                                      \tag{6}
~~~

with zero on the right when $A=+\infty$. The same formula holds with $U_k$ replaced by $|f^{(k)}(\theta_5)|$, by the preceding bounds and the triangle inequality. The numerical upper bound uses Louboutin's $A\ge9/4$. A cutoff for the unrestricted list would follow if $(U_k/k!)^{1/k}$ were bounded as $k$ grows. Formula (6) quantifies the remaining loss. [Louboutin's bound as stated by Waldschmidt](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/dalag.pdf#page=109)

First, $\liminf[-\ln c_d/(d^2\ell(d))]=2A$, assigning $+\infty$ at empty degrees. Split at $H=1$ as above. The logarithmic count of the lower part is $O(d^{3/2}\ln d)=o(d^2\ell(d))$, while the higher part is at most $e^{-d^2}$. These give the lower bound for the limit inferior. If $A$ is finite, on a sequence attaining it use one minimizing term and (2). The error in $\ln R$ is $O(\ln d/d)=o(\ell(d))$ there.

Fix $0<v<2A$ and $b>1/2$. All sufficiently large degrees have $c_d\le\exp(-v d^2\ell(d))$. Up to degree $k^b$, beyond a fixed initial segment, $\ell(d)\ge\ell(k^b)=(b^{-3}+o(1))\ell(k)$ by eventual monotonicity. The largest possible $y^k e^{-v\ell(k^b)y}$ over $y\ge0$ is $(k/(ev\ell(k^b)))^k$. There are at most $k^b$ terms. Above $k^b$, $k\le d^{1/b}$ and $1/b<2$, so $2k\ln d+d\le v d^2\ell(d)$ at all sufficiently large $k$. This makes the remaining sum at most $\sum_{d>k^b}e^{-d}$. The fixed initial segment is negligible after dividing by $k!$. Taking roots and then $b\downarrow1/2$, $v\uparrow2A$ gives the upper bound in (6), also when $A=+\infty$.

For finite $A$ take $v>2A$. Along infinitely many degrees $c_d\ge\exp(-v d^2\ell(d))$. Set $k=\lfloor v d^2\ell(d)\rfloor$. That one term and Stirling's formula give $(U_k/k!)^{1/k}\ge(1-o(1))/(v\ell(d))$. Since $\ln k\sim2\ln d$, we have $\ell(k)/\ell(d)\to1/8$. Sending $v$ down to $2A$ proves (6).

Individual derivatives can already be evaluated with a rigorous absolute error. Given $k$, choose an integer $D$ with $\ln D\ge32$ and $D/(\ln(3D))^2\ge\sqrt{2k}$. This last ratio increases thereafter. For every $d\ge D$ one has $2k\ln d\le d^2/(\ln(3d))^3$ and $d\le d^2/(\ln(3d))^3$. By (4) the omitted part of $U_k$ is at most $2e^{-D}/(1-e^{-1})$. In particular, as $k$ increases, a degree cutoff of order $\sqrt k(\ln k)^2$ suffices to that accuracy at derivative order $k$.

## What a linear recurrence can decide

A direct linear Wilf–Zeilberger recurrence in $d$ for the complete coefficients $c_d$ is ruled out by (4). Indeed suppose $\sum_{j=0}^m p_j(d)c_{d+j}=0$ eventually, with polynomial coefficients and $p_0\ne0$. Beyond the last integer root of $p_0$, any nonzero $c_d$ forces some $c_{d+j}$ with $1\le j\le m$ to be at least $c_d/(C d^A)$ for fixed $C,A$, by the triangle inequality. Iteration gives infinitely many $n$ with $c_n\ge\exp(-O(n\ln n))$, contradicting (4). The order-zero case forces eventual zero directly. The full list has infinitely many nonempty degrees, witnessed by the irreducible reciprocal polynomials $X^d-2X^{d-1}-2X+1$ at $d=2^j\ge8$. Other quantities, including the sequence counting just the failures, can have different recurrences. [Infinite family and admissibility](../2026-12-14/when-the-first-pole-changes-in-the-degree-limit.md#an-exact-prefix-through-degree-minus-two)

## A family with an actual last degree

Take the noncyclotomic irreducible factors of $X^n(X^3-X-1)\pm(1-X^2-X^3)$ for all $n\ge3$. With $\lambda$ the real root of $X^3-X-1$ greater than one, the previously proved degree-count polynomial for $R(P)\le\lambda^2$ in this family is exactly $3z^{10}$. Thus **degree ten is the last exceptional degree**. This includes shifts for which the Mahler measures approach $\lambda$ from below. The finite-index Gram estimate using the unit-circle roots supplies the extra margin needed at the limiting value. The proof of (3) and (4) for the full degree series leaves its radius in question at one. [Proof at the critical threshold and the three factors](../2026-12-14/the-critical-determinant-degree-cutoff-for-pisot-shifts.md)
