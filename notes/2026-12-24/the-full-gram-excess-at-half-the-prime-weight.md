# The full Gram excess at half the prime weight

## The width where the leading term is already present

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit, with degree $d\to\infty$. Put

~~~math
        J=\ln d,\qquad \ell=\ln J,\qquad Z=J/\ell,\qquad X=dJ/2 .
~~~

Assume the leading rate $`H_P=\ln M(P)\sim9/(4Z^3)`$, where $M$ denotes Mahler measure. No restriction on quotients of conjugates is needed. For a monic polynomial $R$ write $`E_R(w)`$ for the log Euclidean volume of the first $w$ coefficient shifts of $R$ less $w\ln M(R)$. Equivalently the log volume is half the log of their Gram determinant.

**Theorem.** For each fixed $t>0$ and integer $w\sim t d Z/2$,

~~~math
        \boxed{\displaystyle
          1-(1-t)_+^2-o(1)\ \le\ E_P(w)/X\ \le\ 1+o(1).}              \tag{1}
~~~

In particular $`E_P(w)\sim X`$ whenever $\liminf 2w/(dZ)\ge1$ and $\ln w\sim J$. Indeed the excess is nondecreasing by Jensen on monic orthogonal residuals, and the [Vandermonde estimate (4)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) gives

~~~math
              2E_P(w)\le d\ln(w+d)+2(d-1)H_P .
~~~

The threshold in (1) is sufficient. We do not show it is the first such width. The result concerns the Gram volume. In particular, at $w\sim dZ/2$ there are only $2^w=\exp(o(X))$ binary inputs.

## A positive density with small energy

On the unit circle in turns use

~~~math
     V(x)=-\ln|2\sin\pi x|,\qquad \mathcal B(u,v)=\int (V*u)\,dv,
            \qquad \|u\|^2=\sum_{k\ge1}\frac{|\widehat u(k)|^2}{k}.
~~~

For real densities the squared seminorm equals $\mathcal B(u,u)$. Constants have zero seminorm. Let $`\mu_R`$ have one Poisson probability per root of $R$, with the root's angle and radius $`\exp(-|\ln|z||)`$ for root $z$, including point masses on the circle. The [circle formulas (5)](../2026-12-23/monotone-density-increments-at-all-cyclotomic-orders.md#monotonicity-at-a-fixed-cap) give, for $w$ sufficiently large compared with $`d_R=\deg R`$,

~~~math
 \begin{aligned}
     E_R(w)&\le \mathcal L_R(w)
      =\max_{0\le y\le w+d_R,\ \int y=d_R}
          \left(\mathcal B(\mu_R,y)-\tfrac12\|y\|^2\right)
               \le E_R(w)+d_R/2,
     \\ \mathcal L_R(w)&=w\delta+\tfrac12\|z\|^2,\qquad
                 V*(\mu_R-z)=h-\delta,\qquad h\ge0,\quad\int h=\delta ,
 \end{aligned}                                                       \tag{2}
~~~

where $z$ is the optimizer. The lower potential bound holds everywhere. Write $`T_q`$ for pushforward by multiplication by $q$ on the circle.

Take the optimizer $\nu$ for $P$ at width $\lceil dJ^6\rceil$. Its error is $`\delta_0=O(J^{-5})=o(H_P)`$. There is a positive density

~~~math
              A=\nu+\sum_{q\in\mathcal P}u_qT_q\nu,\qquad
             U=\sum_{q\in\mathcal P}u_q\sim Z/2
~~~

with

~~~math
                      \|A\|^2=o(X),\qquad \|\nu\|^2\sim2X .           \tag{3}
~~~

Here $\mathcal P$ consists of the odd primes $q\le Y=4Z^2\ln Z/3$ preserving the degree of a root on taking its $`q`$th power, and $`u_q=3(1-q/Y)/(2Z)`$. For clarity, the [prime tests allowing degree drops](the-full-leading-excess-at-the-cubic-threshold.md#prime-tests-allowing-degree-drops) remove at most $`\log_2 d`$ primes. The sum $U$ is unchanged to leading order. The [cancellation calculation (9)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#cancellation-at-the-optimal-density) with just these primes gives

~~~math
                  \|A\|^2+2X-\|\nu\|^2\le o(X).
~~~

Indeed the tested powers are irreducible of degree $d$, pairwise distinct by their heights, and their resultants with $P$ are multiples of $q^d$. These are the degree and coprimality requirements in that calculation. Equation (2) and Vandermonde give $`\|\nu\|^2\le 2X+o(X)`$, proving (3).

## Lowering the cap

The following observation uses positivity. Suppose $\nu$ is any bounded nonnegative density of mass $d$, and a bounded density $`A_0\ge\nu`$ has mass at most $b$, where $b>d$. There is a density $y$ of mass $d$ with

~~~math
                 0\le y\le b,\qquad \|\nu-y\|\le\|A_0\| .            \tag{4}
~~~

Choose $y$ to minimize $`\|\nu-y\|^2`$ under the displayed density constraints. Existence follows by weak compactness in $L^2$ and lower semicontinuity from the Fourier series. Put $`u=V*(\nu-y)`$. First variation makes $y$ maximize $\int u y$ at fixed mass and cap. Thus for a level $c$ one has $y=b$ on $u>c$ and $y=0$ on $`u<c`$ almost everywhere. Indeed take a level with $`b|\{u>c\}|\le d\le b|\{u\ge c\}|`$ and compare to filling the upper level set first.

In fact $u\ge c$ almost everywhere. To see this, write $`g=(c-u)_+`$ and use the Poisson semigroup $`P_a`$ with multiplier $`e^{-a|k|}`$. The multiplier of $V$ is $`1/(2|k|)`$ for $k\ne0$, so $`2(u-P_a u)/a\to\nu-y`$ in $L^2$ as $a\downarrow0$. The integral against $g$ tends to a nonnegative number since $y=0$ on $g>0$. On the other hand it is at most

~~~math
             -\frac2a\sum_k(1-e^{-a|k|})|\widehat g(k)|^2 .
~~~

This follows by writing $`u=c+(u-c)_+-g`$ and using positivity of $`P_a`$ on the positive part. Each nonconstant Fourier coefficient of $g$ must vanish. A positive constant $g$ would force $y=0$ almost everywhere, impossible. Consequently $h=u-c\ge0$ and $hy=bh$. Since the kernel has mean zero, $c=-\int h\le0$. We get

~~~math
 \begin{aligned}
     \|\nu-y\|^2
        &=\int h(\nu-b)\le\int h(A_0-b)
        \\ &=\mathcal B(\nu-y,A_0)
                        +\left(\int A_0-b\right)\int h
          \le\|\nu-y\|\,\|A_0\|.
 \end{aligned}
~~~

This proves (4).

Now take $b=w+d$, $`\theta=\min\{1,w/(dU)\}`$ and

~~~math
                A_0=(1-\theta)\nu+\theta A .
~~~

This majorizes $\nu$ and has mass $d(1+\theta U)\le b$. By (3) and (4) there is an admissible $y$ for (2) with $`\|\nu-y\|\le (1-\theta)\|\nu\|+o(\sqrt X)`$. Using $`V*(\mu_P-\nu)\ge-\delta_0`$ and completing a square gives

~~~math
 \begin{aligned}
       E_P(w)+d/2
           &\ge \mathcal B(\mu_P,y)-\tfrac12\|y\|^2
           \\ &\ge \tfrac12\|\nu\|^2-\tfrac12\|\nu-y\|^2-d\delta_0
             \ge (1-(1-\theta)^2)X-o(X).
 \end{aligned}
~~~

Since $`\theta\to\min\{1,t\}`$, this proves (1).

## What a slow binary reading would require

At width $n\asymp X$ suppose $G=P R$ is a monic integral unit polynomial with

~~~math
                 D=\deg G=o(X),\qquad H_G=o(1),\qquad E_G(n)=o(X).
                                                                         \tag{5}
~~~

These hypotheses are necessary if the log number of ordinary binary readings of a root of $P$ at width $n$ is $o(n)$. Use the [common gcd estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). They are also necessary at a prime $p>2^{n-1}$ and multiplier of order at least $n$ if its log binary count is $o(n)$ and $P$ is a marked factor of the [two-stride lift, (1) and (5)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree).

Let $\eta$ optimize for $P$ at width $w=\lceil dZ/2\rceil$. We claim

~~~math
       \mathcal B(\mu_R,\eta)=-(2+o(1))X,\qquad
       E_R(v)\ge (1-o(1))X\quad\text{if }v/(d+D)\to\infty .           \tag{6}
~~~

In particular the comparison holds at $v=n$. The [interval estimate (6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals) gives

~~~math
       w\delta_\eta\ll\|\eta\|^2/\ln(w/d)\ll X/\ell ,
                         \qquad\delta_\eta=O(1).
~~~

The estimate passes from smoothed roots to the optimizer by the [limiting formulas (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). Thus (1)–(2) give $`\|\eta\|^2\sim2X`$ and $`\mathcal B(\mu_P,\eta)\sim2X`$. For every nonnegative density $y$ of mass $O(d)$, cap $O(w)$ and squared seminorm $O(X)$,

~~~math
                         \mathcal B(\mu_G,y)=o(X).
~~~

Indeed the optimizer at $n$ for $G$ has squared seminorm $o(X)$ and error $o(1)$ by (2) and (5). Its pairing with $y$ is $o(X)$ by Cauchy–Schwarz, and the change on returning to $`\mu_G`$ is at most $`o(1)(\int y+\|y\|_\infty)`$ in absolute value by (2). Taking $y=\eta$ gives the first part of (6).

For the second part, use (2) for $R$ at $v$. If $`E_R(v)>X`$ we are done. Otherwise the optimizer has error $O(X/v)$ and squared seminorm at most $`2E_R(v)+o(X)`$. Hence

~~~math
       \mathcal B(\mu_R,\eta)
              \ge -\sqrt{(2E_R(v)+o(X))(2X+o(X))}-O(dX/v).
~~~

This proves (6). The same conclusion holds whenever the first pairing in (6) is bounded above by $-(2-o(1))X$.

## Removing the cyclotomic factors from this obstruction

Suppose some fixed odd prime $r$ satisfies the following two coprimality conditions. None of the roots of $G$ is a nontrivial $`r`$th-root-of-unity twist of a root of $P$, and none is the $`r`$th power of a root of $P$. Write $R=NC$ with $C$ the full cyclotomic part. Then

~~~math
          \mathcal B(\mu_N,\eta)\le -(2-o(1))X,\qquad
           E_N(v)\ge(1-o(1))X\quad\text{if }v/(d+D)\to\infty .        \tag{7}
~~~

Here a constant $N$ is impossible. The condition need only hold along the sequence in question.

Write $`C=C_0 C_1`$ according as the orders are prime to $r$ or divisible by $r$. For a density $y$ let $y^{(a)}$ denote rotation by $a$ turns. Both $`\sigma=\sum_{i=1}^{r-1}\eta^{(i/r)}`$ and $`T_r\eta`$ fit the preceding test against $`\mu_G`$, since rotations preserve the seminorm and $`\|T_r\eta\|^2\le r\|\eta\|^2`$ by Fourier expansion. Thus

~~~math
             \mathcal B(\mu_G,\sigma)=o(X),\qquad
             \mathcal B(\mu_G,T_r\eta)=o(X).
~~~

The rotated sum and the pushforward of $`\mu_P`$ correspond to monic integral polynomials, by Galois invariance. Their degrees are $O(d)$ and log measures $`O(H_P)`$. The potential bounds for their respective tests have errors at most $`(r-1)\delta_\eta`$ and $`r\delta_\eta`$ by rotation and the sine product. By the two coprimality assumptions and the [folded resultant inequality (7)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities), pairing either test with the root measure of any monic divisor of $G$ costs at most $`O(dH_G+D(H_P+\delta_\eta))=o(X)`$ as an upper bound. Consequently

~~~math
          \mathcal B(\mu_{C_1},\sigma)\ge-o(X),\qquad
          \mathcal B(\mu_{C_0},T_r\eta)\ge-o(X).
~~~

Move the rotations in the first pairing to the roots of $`C_1`$. Among the $r-1$ nontrivial rotations of all primitive roots of any order divisible by $r$, each original primitive root occurs at least $r-2$ times. Indeed adding $i/r$ to a reduced fraction of denominator $m$ changes its numerator by $i m/r$, preserving coprimality at all primes except possibly $r$, and at most one $i$ loses coprimality there. The remaining multiset is Galois invariant. In the second pairing the sine product moves the pushforward to the roots of $`C_0(T^r)`$, which includes $`C_0(T)`$ since powering permutes primitive roots of order coprime to $r$. Explicitly, for cyclotomic products $`B_0,B_1`$ of degree $O(D)$,

~~~math
 \begin{aligned}
       \mathcal B(\mu_{C_1},\sigma)
           &=(r-2)\mathcal B(\mu_{C_1},\eta)+\mathcal B(\mu_{B_1},\eta),
       \\ \mathcal B(\mu_{C_0},T_r\eta)
           &=\mathcal B(\mu_{C_0},\eta)+\mathcal B(\mu_{B_0},\eta).
 \end{aligned}
~~~

Each last term is at most $`O(D(H_P+\delta_\eta))=o(X)`$ by the same resultant comparison with $P$. Thus $`\mathcal B(\mu_C,\eta)\ge-o(X)`$. Subtracting from (6) and repeating its final estimate proves (7).

The Gram estimate leaves open whether a nontorsion cofactor can supply such a negative pairing, and the coprimality conditions are additional assumptions in (7). The argument does not give a uniform positive binary growth rate.
