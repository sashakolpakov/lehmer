# An all-width degree tail from the number of monotone arcs

Let $A(X)=\sum_{|j|<m}a_jX^j$ be an integral Laurent polynomial with $a_{-j}=a_j$, and suppose

```math
 P(X)=X^{2m}+X^m A(X)+1
```

is squarefree, with $m\ge2$. Let $s$ be the number of arcs needed to partition the circle so that $\theta\mapsto A(e^{i\theta})$ is monotone on each arc, taking $s=1$ for a constant. Write $H=\log M(P)$ and put

```math
 I(A)=\int_{\mathbb T^2}\log|A(e^{i\theta})+2\cos\phi|\,d\theta\,d\phi,
 \qquad b=\frac{\log(11/4)}{12}.
```

All circle measures are normalized to mass one. Assume $P$ is noncyclotomic. **If $s\log(2m)\le\sqrt m/250$, then $H>1/25$. If $s\le1{,}750{,}000$, then $2H>1/1000$ in every degree.** The exponents in $A$ can extend to $\pm(m-1)$, every coefficient there can be nonzero, and the coefficient magnitudes are unrestricted.

More generally, along any growing sequence of these squarefree noncyclotomic polynomials with $s\log(2m)=o(\sqrt m)$, one has $\liminf H\ge b$. The integral $I(A)$ is the mean logarithmic size of the larger reciprocal root of $Y^2+A(X)Y+1$ at $|X|=1$, by Jensen's formula. The uniform arithmetic bound $I(A)\ge b$ for noncyclotomic sections follows from the eleventh Chebyshev polynomial and the integral Frobenius congruence. Its exceptions give cyclotomic one-variable polynomials. The new estimate compares this integral to $H$ when the middle block extends to the neighbors of the endpoints. Earlier estimates use the width or the moments of the middle block and also apply to polynomials with repeated factors. [Uniform lower bound for the two-variable integral](../../research/lehmer-mahler-measure/a-uniform-gap-for-widening-reciprocal-blocks.md#the-integer-congruence-supplying-the-lower-bound) · [Earlier coefficient and width bounds](../2026-12-14/mahler-measure-with-two-isolated-endpoints-and-a-growing-middle-block.md) · [Root count for a separated middle block](a-uniform-degree-tail-for-a-reciprocal-polynomial-with-a-separated-middle-block.md)

## The small values of a squarefree integer polynomial

The following estimate applies to any monic squarefree integral polynomial $P$ of degree $d$ with nonzero constant term. Write its roots as $\alpha_j=r_je^{i\theta_j}$ and set $w_j=\min(r_j,r_j^{-1})e^{i\theta_j}$. For $0<q<1$ let

```math
 \ell=\log\frac1{1-q},\qquad E=2(d-1)H-\binom d2\log q+d\ell,
 \qquad S_k=\sum_{j=1}^d w_j^k.
```

Then

```math
                         \sum_{k\ge1}\frac{q^k}{k}|S_k|^2\le E.          \tag{1}
```

For two roots inside the disk, $|w_i-w_j|\le|1-w_i\overline w_j|$, since the difference of the squared right and left sides is $(1-|w_i|^2)(1-|w_j|^2)$. Invert both roots if both are exterior. If just one root is exterior, dividing the root difference by its modulus gives $|1-w_i\overline w_j|$ exactly. Also $|1-z|^2\le q^{-1}|1-qz|^2$ for $|z|\le1$. Therefore

```math
 |\alpha_i-\alpha_j|\le\max(1,r_i)\max(1,r_j)
                         q^{-1/2}|1-q w_i\overline w_j|.
```

The product of the squared differences over all unordered pairs is the absolute value of a nonzero integer discriminant. Its logarithm is nonnegative. Sum the last logarithmic inequality over the ordered pairs with $i\ne j$. The sum over all pairs of $\log|1-q w_i\overline w_j|$ is the negative of the left side of (1), by the absolutely convergent logarithmic series. Removing its diagonal terms adds at most $d\ell$. This proves (1).

On the circle put $f(\theta)=\log|P(e^{i\theta})|-H$. The identity $|e^{i\theta}-\alpha_j|=\max(1,r_j)|1-\overline w_j e^{i\theta}|$ gives a radial smoothing

```math
 f_q(\theta)=\sum_{j=1}^d\log|1-q\overline w_j e^{i\theta}|,
 \qquad |f_q(\theta)|\le\sqrt{E\ell}.
```

For the bound expand the logarithms and apply Cauchy–Schwarz to $\sum q^k|S_k|/k$ using (1). Both $f$ and $f_q$ have mean zero. The inequality for $|1-z|^2$ also gives $f-f_q\le-(d/2)\log q$ pointwise. Thus

```math
 \int(f_q-f)_+=\int(f-f_q)_+\le-\frac d2\log q.                      \tag{2}
```

In particular if $B\ge\sqrt{E\ell}$, then $\int(-\log|P(e^{i\theta})|-B)_+\le-(d/2)\log q$, since $H\ge0$ and $f_q\ge-B$. This bounds the total contribution of extremely small values, including neighborhoods of unit-circle roots.

## Comparing the two logarithmic integrals

Return to the reciprocal section, with $d=2m$. Given independent uniform angles $\theta,\phi$, set

```math
 V=|A(e^{i\theta})+2\cos(m\theta)|=|P(e^{i\theta})|,
 \qquad U=|A(e^{i\theta})+2\cos\phi|,
 \qquad \delta=\min(1,s/m).
```

For every $t\ge0$, the distributions satisfy $|\Pr(V\le t)-\Pr(U\le t)|\le\delta$. Indeed, conditional on $m\theta$ modulo $2\pi$, the permitted $\theta$ form a translated grid of $m$ equally spaced points. For fixed cosine value, the sublevel set is a union of at most $s$ intervals, one on each monotonicity arc. The normalized grid count and arc length differ by at most $1/m$ per interval. Half-open arcs may be used to partition the circle, and endpoints do not affect the averaged distributions. For constant $A$ the distributions agree exactly.

Use (1) and (2) with

```math
 q=e^{-2\delta/d},\qquad B=\max\!\left(\sqrt{E\ell},\ 2\log(4/\delta)\right).
```

The negative log tail of $V$ beyond $B$ contributes at most $\delta$ by (2). Conditional on $\theta$, factor the monic quadratic $Y^2+A(e^{i\theta})Y+1$. If its modulus at $e^{i\phi}$ is at most $t\le1$, at least one root lies within $\sqrt t$ of $e^{i\phi}$. Each such disk cuts off at most a fraction $\sqrt t$ of the circle. Hence $\Pr(U\le t)\le2\sqrt t$, and $\mathbb E(-\log U-B)_+\le4e^{-B/2}\le\delta$. Between zero and $B$ the two negative log expectations differ by at most $\delta B$, by integration of the distribution functions. The absolute difference of the entire negative log expectations is therefore at most $\delta(B+1)$.

For the positive logarithms integrate the same distribution comparison from level $1$ through $T=1/\delta$ against $dt/t$, at cost $\delta\log(1/\delta)$. In the coupling above, $|U-V|\le4$. Since $x\mapsto\log\max(T,x)$ is $1/T$-Lipschitz on the nonnegative real line, the positive contributions above $T$ differ in expectation by at most $4/T$. Combining both signs gives the explicit two-sided estimate

```math
                    |I(A)-H|\le\delta\big(B+5+\log(1/\delta)\big).      \tag{3}
```

If $H\le1$, then $E\le d(3+\ell)$ and $\ell\le\log(1+d/(2\delta))\le2\log(2m)$, since $\delta\ge1/m$. In particular $\sqrt{E\ell}\le\sqrt{2m}(\ell+3/2)\le5\sqrt m\log(2m)$ for $m\ge2$. The other term $2\log(4/\delta)$ obeys the same bound. Enlarging the constant in (3) yields

```math
                      |I(A)-H|\le10\frac{s\log(2m)}{\sqrt m}.            \tag{4}
```

Under the stated cutoff the right side is at most $1/25$. Since $b>2/25$, the bound $I(A)\ge b$ gives $H>1/25$. Larger values $H>1$ already satisfy the conclusion. The same proof gives the claimed lower limit. For any fixed bound $s\le S$, $S\ge1$, one explicit starting index for this tail is $m_0=\lceil(1000S\log(1000S))^2\rceil$. Indeed $\log(2m_0)\le4\log(1000S)$ and $\sqrt m/\log(2m)$ increases thereafter.

## Counting crossings at the levels used by the logarithm

For $C>0$ let $K_C$ be the maximum of one and the number of connected components of $A^{-1}([u,v])$ on the circle, maximized over $-C\le u\le v\le C$. This is a finite test for each input. The roots of the derivative of the trace polynomial of $A$ give its monotonicity intervals and its ordered critical values. Within each open interval between successive critical values the crossing counts are constant. Endpoint and critical levels can also be tested directly.

Write $\delta_- =\min(1,K_3/m)$, $\delta_+=\min(1,K_{T+2}/m)$ for $T\ge1$, and choose $q,B$ as in (3) with $\delta_-$ in place of $\delta$. Then

```math
 |I(A)-H|\le\delta_-(B+1)+\delta_+\log T+4/T.                      \tag{5}
```

Indeed at a level $0<t\le1$ the translated interval used to compare the grid count with its circle average lies in $[-3,3]$. Thus $K_3/m$ controls the whole negative logarithm up to the cutoff, and (2) controls the deeper tail. At $1\le t\le T$ the corresponding interval lies in $[-T-2,T+2]$. The coupling for the positive logarithm above $T$ still costs $4/T$.

In particular if $K_3\log(2m)\le\sqrt m/400$ and $K_{258}\le m/500$, then $H>1/25$. For $H\le1$, use $T=256$ and $B+1\le6\sqrt m\log(2m)$. The right side of (5) is at most $6/400+(\log256)/500+1/64<b-1/25$. For a growing sequence it suffices that $K_3\log(2m)=o(\sqrt m)$ and $K_C=o(m)$ for each fixed $C>3$ to conclude $\liminf H\ge b$. First take $m$ to infinity at fixed $T$ in (5), then take $T$ to infinity.

For an explicit family with linearly many monotonicity arcs, let $m=2^j\ge128$ and set $A(e^{i\theta})=8m\cos\theta+4\cos((m-1)\theta)$. If $|A|\le258$ then $|\cos\theta|\le262/(8m)<1/2$. On both arcs with $|\cos\theta|\le1/2$ the derivative of $8m\cos\theta$ has magnitude at least $`4\sqrt3\,m`$, which exceeds $4(m-1)$. Thus every preimage interval at these levels has at most two components. On the other hand, at consecutive points $\theta_j=(j+1/2)\pi/(m-1)$ lying in $(0,1/8)$, the derivative of $4\cos((m-1)\theta)$ alternates between $\pm4(m-1)$ while $|8m\sin\theta_j|<m$. This gives linearly many changes of monotonicity. The polynomial $P(X+1)$ is Eisenstein at two since $P(X)\equiv X^{2m}+1\pmod2$ and $P(1)=8m+6$. Also $P(-1)<0$, so $P$ has a root below $-1$. The local test covers all sufficiently large members of this irreducible noncyclotomic family.

## An obstruction on the determinant list

Even bounded-height coefficients, irreducibility and the exclusion of torsion quotients between different roots allow linearly many crossings of every central level. They also allow a positive discrepancy between the two distribution functions in every degree of an infinite family. Take $m=2^j\ge4$ and

```math
 F=X^3+2X^2+2,\qquad F^*=1+2X+2X^3,\qquad P_m=X^{2m-3}F+F^*.
```

Here $P_m(X+1)$ is again Eisenstein at two, with $P_m(1)=10$. The derivative $F'=X(3X+4)$ and the signs at the critical points show that $F$ has one real root, in $(-5/2,-2)$. Its complex conjugate pair has modulus less than one by the constant term. Consequently $`X^{2m-3}F/F^*`$ maps the unit circle to itself with winding number $2m-2$, and has at least $2m-2$ distinct preimages of $-1$ there. Since $P_m(-1)=-6$ and $P_m(-5/2)=(9/8)(5/2)^{2m-3}-141/4>0$, reciprocity accounts for the remaining two roots. Exactly one is exterior and $1<M(P_m)<5/2$. If two distinct roots had torsion quotient, a Galois automorphism sending the first to the exterior root would give a second exterior root. These polynomials therefore meet the [integer determinant list](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#the-integer-inequality-to-prove) in unbounded degrees.

The middle symbol is $A_m=4\cos((m-1)\theta)+4\cos((m-3)\theta)=8\cos\theta\cos((m-2)\theta)$. Its two frequencies have gcd one. On $[-\pi/3,\pi/3]$ the values at consecutive multiples of $\pi/(m-2)$ have alternating signs and magnitudes at least four. Hence each level in $[-3,3]$ has at least $2\lfloor(m-2)/3\rfloor$ preimages. In particular even the local count $K_3$ can grow linearly.

There is also a fixed obstruction independent of how grid discrepancy is estimated. The sixth moments of the absolute values $V,U$ are constant Fourier coefficients of sixth powers of real trigonometric polynomials. All their Fourier coefficients before taking powers are nonnegative. Every term contributing to $\mathbb E U^6$ also contributes to $\mathbb E V^6$ after specialization. The relation $2m+(m-3)=3(m-1)$ supplies additional terms, because the net frequency of the independent cosine would be two. The two orientations contribute $2\cdot6!/(2!3!)\cdot 2^4=1920$. As $0\le U,V\le10$, integration of the distribution functions against $`6t^5\,dt`$ gives

```math
 \sup_{t\ge0}|\Pr(V\le t)-\Pr(U\le t)|\ge1920/10^6.
```

This obstruction applies to the full determinant list. The example has measure bounded away from one, leaving open the behavior of level crossings along a hypothetical sequence with $H\to0$.

## Removing these degrees from the determinant generating function

Let $M_0=5\cdot10^{18}$ and $S=1{,}750{,}000$. For $m\le M_0$, a noncyclotomic irreducible factor of $P$ has degree at most $10^{19}$. The powered-discriminant bound gives $2H>1/1000$ throughout this range. [Integer certificate for the initial range](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md#one-integer-certificate-for-the-degree-range)

For $m\ge M_0$ and $s\le S$, suppose $H\le1/2000$. In (3) use the larger discrepancy bound $\delta=S/m$, and still set $q=\exp(-2\delta/d)$. Then $\ell\le\log(1+m^2/S)$, and $E\le d(\ell+2)$ since $2H+\delta<2$. Both terms in $B$ are at most $\sqrt{2m}(\log(m^2/S)+2)$. Consequently

~~~math
 |I(A)-H|\le S\sqrt{2/m}\,(\log(m^2/S)+2)
                  +\frac Sm(5+\log(m/S)).
~~~

Both terms decrease for $m\ge M_0$, by differentiation. At $M_0$ one has $\log(M_0^2/S)<72$, $\log(M_0/S)<30$, $74 S\sqrt{2/M_0}<82/1000$ and $35S/M_0<1/10^9$. Thus $I(A)<1/2000+82/1000+1/10^9<1/12$, whereas $I(A)\ge b>1/12$. This proves the all-degree assertion.

For the original determinant lists write $P_j=\prod_i(X-\alpha_i^j)$ for the roots $\alpha_i$ of $P$. No distinct roots have torsion quotient, so every $P_j$ is again squarefree, reciprocal, integral and of degree $d=2m$. Its log measure is $jH$. Write $s_j$ for the number of monotonicity arcs of its middle block. Define a class $\mathcal E$ by accepting $P$ if any of the following applies:

* $d\le10^{19}$ or $s_1\le S$.
* Some $1\le j\le80$ satisfies $250s_j\log(2m)\le\sqrt m$.
* For some $1\le j\le80$ the middle block of $P_j$ satisfies both local level-count conditions of (5) at $T=256$.

All are tests on the coefficients. For the local counts of a nonconstant block, the component counts can be obtained by real root isolation on the two halves of the circle, partitioning the range at the finitely many critical values and testing the endpoints as well. For a constant block the preimages are empty or the whole circle. Every member of $\mathcal E$ has $H>1/2000$. Indeed in the last two tests $jH>1/25$, and $j\le80$.

There is an explicit saving **past radius one** for this part of the actual degree series. Put $q_0=(2001/2000)^2>1001/1000$ and $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$. For every $d\ge10^{19}$,

~~~math
  \sum_{\substack{\deg P=d\\ P\in\mathcal E}}
           (q_0/R(P))^{d^2}\ \le\ 2\exp(-10^{-7}d^2).                  \tag{6}
~~~

In fact $\log R(P)\ge2H$ by Jensen and Parseval. The number of listed polynomials with $H\le1$ is at most $\exp(d\log(3)/2+d^{3/2}(3\log(3d)+1))$. Its logarithm divided by $d^2$ is less than $5\cdot10^{-8}$ at $10^{19}$ and decreases thereafter. Also $1/1000-\log q_0>2\cdot10^{-7}$ by the alternating logarithm series. This proves the bound for the low-measure part. The entire degree list has at most $\exp(d^2)$ entries. Those with $H>1$ together contribute at most $\exp(-(1-\log q_0)d^2)$. [Counting bound for the original polynomial lists](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#what-the-coefficients-actually-measure)

For the unrestricted finite cutoff, it therefore suffices to bound the single positive sum over $P\notin\mathcal E$ at $q_0$. If that sum is at most $B\ge1$, then every exception to $R(P)>1001/1000$ has

~~~math
       d\le\left\lfloor\sqrt{\frac{\log B}{\log(4004001/4004000)}}\right\rfloor .
~~~

Indeed an exception lies outside $\mathcal E$, and its one term is at least $(4004001/4004000)^{d^2}$. This last estimate on the complementary sum is open. It is sufficient for this particular numerical margin. A proof of some smaller positive margin could use a smaller radius and target.

## A direct estimate in every degree with up to ten arcs

For $s\le10$ the large-degree cutoff holds at $m=10^{10}$ and every larger $m$. Below this, a noncyclotomic irreducible factor has degree $d'\le2m<2\cdot10^{10}<e^{24}$. For $d'\ge8$, Voutier's bound gives

```math
 H\ge\log M(\alpha)>\frac14\left(\frac{\log\log d'}{\log d'}\right)^3
                  >\frac14(0.13)^3>\frac1{1900}.
```

Indeed $(\log t)/t$ has only a maximum between $\log8$ and $24$, and its values at both ends exceed $0.13$. For $2\le d'<8$ use the alternative bound $\log M(\alpha)>2/\log^3(3d')$. Degree-one unit roots are cyclotomic. This proves $2H>1/1000$ for all the stated sections. [Voutier, Theorem and Corollary 2](https://arxiv.org/pdf/1211.3110)

For an example with all middle coefficients present, take $A(X)=(2+X+X^{-1})^{m-1}+c$. It has two monotonicity arcs for every integer $c$. For each $m$ at least one $`c\in\{3,\ldots,m+4\}`$ makes $P$ squarefree. Indeed write $P(X)=X^m(B(X+X^{-1})+c)$ with $B(S)=T_m(S)+(2+S)^{m-1}$ and $T_m(X+X^{-1})=X^m+X^{-m}$. The at most $m-1$ critical values of $B$ and its two values at $\pm2$ exclude at most $m+1$ choices of $c$. Throughout this range $B(S)+c\ge c-2>0$ on $[-2,2]$, so the sections have no roots on the unit circle and are noncyclotomic. For a general squarefree section, $s$ is computably bounded by splitting $[-2,2]$ at the real zeros of the derivative of its polynomial in $S=X+X^{-1}$, and then using both halves of the circle.

For a monic irreducible noncyclotomic $Q$ whose cofactor in $P$ is cyclotomic, $M(Q)=M(P)$. Thus in the ten-arc class every Gram determinant ratio of $Q$ exceeds $1+1/1000$. At a prime root $x$ of $Q$, if the binary partition through width $n$ agrees with evaluation at a root of $Q$, the native atom estimate gives at least $\exp(n(1-e^{-2/1900})/2)$ distinct endpoints in that prime cycle. For example, the partition agrees whenever $n^{\deg Q}M(Q)^{n-1}<p$. The lower bound is for the entire section unless the actual selected factor has been isolated. The unrestricted problem still allows a growing number of monotonicity arcs in the middle block. [All-width atom and Gram estimates](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)
