# Simultaneous shifted differences through a growing interval

## Two pressures and a common set of positions

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. Put $s=1/4$, $R=\lceil n^{2/3}\rceil$ and $y_i=ux^i/p$ in turns, starting at $i=0$. Write $`\|y\|`$ for distance to the nearest integer and $`\phi(y)=1-4\|y\|`$. Define

~~~math
 \begin{aligned}
 \mathcal C&=\{u:\sum_{i\lt n}\phi(y_i)\ge sn\},
 \qquad \mathcal D=\{u:(1-x^h)u\in\mathcal C\ (1\le h\lt R)\},

 \\ \mathcal D_+&=\mathcal D\cap\mathcal C,
 \qquad V=\#\{u:2^R\|y_i\|\le1\ (0\le i\lt\lceil sn\rceil)\}.
 \end{aligned}
~~~

Work along any sequence with $n\to\infty$ and $\ln(p/V)=o(n)$. The [short prefix argument](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#why-the-prefix-gives-enough-precision) supplies a nontorsion unit $\theta$ reducing to $x$, of degree $d=O(n^{1/3})$ and log Mahler measure $H=o(1)$. There is no condition on a second prefix count.

Use the [cosine and mean distance pressures](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#the-observable-for-the-second-count) $P,P_\phi$ for this unit. Thus for $\psi(y)=\cos(2\pi y)$ or $\phi(y)$ the corresponding pressure is

~~~math
 P_\psi(t)=\lim_{m\to\infty}\frac1m\ln\mathbb E
             \exp\left(t\sum_{i\lt m}\psi(Y(\theta^i))\right)
~~~

with $Y$ a Haar character of $\mathbb Z[\theta]$ in turns. Use the positive roots

~~~math
 P(2\tau)=\tau,\qquad P_\phi(2\tau_\phi)=\tau_\phi,
 \qquad f(t)=t-P(t),\quad E=P(\tau),\quad
 \Delta=f(2\tau)-f(3\tau/2).
~~~

In particular $\tau$ depends on the full pressure of $\theta$. We have $\tau\le\tau_\phi\le H$, both roots are asymptotic to $H$, and $0\le2\Delta\le E=o(H)$. For either $D=|\mathcal D|$ or $|\mathcal D_+|$ we prove

~~~math
 \boxed{\quad
 sn\left(\tau-\frac{4\tau\Delta^2}{(\tau-2\Delta)^2}\right)
            -O(n^{2/3}\ln n)
 \ \le\ \ln(p/D)\ \le
 \ sn\tau_\phi+O(n^{2/3}\ln n).
 \quad}                                                            \tag{1}
~~~

If a real conjugate has absolute value $e^H$, then for every fixed $0<\epsilon<1/4$ this gives

~~~math
                    \ln(p/D)=snH+O_\epsilon(nH^{3-\epsilon}).        \tag{2}
~~~

There is a common set of positions for all the differences. Write

~~~math
              \delta=\frac{\tau_\phi-\tau+\Delta}{\tau}+n^{-1/4}.
~~~

For a uniform point in either set, except with probability at most $\exp(-c nH\delta)$ for some absolute $c>0$, there is $I\subseteq[0,n)$ with

~~~math
 \boxed{\begin{aligned}
 |I| &= sn+O(n\delta),\qquad |I\triangle(I+h)|\ll n\delta ,

 \\ \sum_{i\in I}\|y_{i+h}-y_i\|&\ll n\delta
                   \qquad (0\le h\lt R).
 \end{aligned}}                                                     \tag{3}
~~~

For points in $\mathcal D_+$ one also has on this event

~~~math
                 \sum_{i\in I}\|y_i\|\ll n(\delta+E/\tau).           \tag{4}
~~~

In the real conjugate case of (2), $\delta\ll_\epsilon H^{2-\epsilon}$ and $E/\tau\ll H$. These are simultaneous estimates for one starting point. The [single shift estimates](the-cost-of-each-shifted-difference-and-its-abel-average.md) concern a different question in which each shift can use its own set of starting points.

## Parameters

By [Dobrowolski's bound](https://arxiv.org/pdf/1211.3110#page=2) and finiteness in bounded degree, $H\gg(\ln n)^{-3}$. Put $L=d\ln(2n)$ and $G=\lceil20L/H\rceil$. The [coupling on a span of at most twice the bit length](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error) applies since $L=o(nH)$. It costs $O(1)$ total error in turns to round a Haar word to a prime word, and $O(G)$ per join to exchange a concatenation of independent Haar words for one Haar word. For multiple pieces this follows by joining successively and adding errors.

We have $\max(0,t-H)\le P_\phi(t)\le P(t)$ for $t\ge0$ and $P(H)=o(H)$. Both pressures are convex, nondecreasing and 1-Lipschitz. For either pressure the difference $u-P_\psi(2u)$ is concave, vanishes at zero, is positive at $H/2$ and is nonpositive at $H$. This proves uniqueness and the ordering of the positive roots. Since $f$ is nondecreasing, $\tau=f(2\tau)\ge f(H)=H-o(H)$. Concavity gives $2\Delta\le f(2\tau)-f(\tau)=E$. An additional [comparison with the critical pressure](the-critical-pressure-from-the-return-at-one-quarter-of-the-crossing.md#returning-to-the-critical-value) gives

~~~math
       0\le H-\tau\le P(H)\ll E(1+\ln\ln(eH/E)).
~~~

For (2) the [real conjugate pressure estimate](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-estimates) gives $f(t)\ge H-O_\epsilon(H^{3-\epsilon})$ at $t=3\tau/2,2\tau$, and $P(H)\ll H^2$. A negative conjugate is allowed by replacing $\theta$ by $-\theta$ in the cosine readings. These bounds prove the stated specializations once (1) is established.

## The lower bound from local Fourier means

Use $e(y)=\exp(2\pi\mathrm i y)$ and let

~~~math
  \mu_i(k)=R^{-1}\sum_{a\lt R}e(k y_{i+a}),\qquad
  a_i(k)=|\mu_i(k)|,\qquad c_k=8/(\pi^2 k^2)\quad(k\text{ positive odd}).
~~~

The odd cosine series for $\phi$ has weights $c_k$ with sum one. For $u\in\mathcal D$,

~~~math
 \sum_{i\lt n}\sum_{k\ {\rm odd}} c_k a_i(k)^2
   =\frac1{R^2}\sum_{a,b\lt R}\sum_{i\lt n}\phi(y_{i+a}-y_{i+b})
   \ge sn-O(R).                                                       \tag{5}
~~~

Indeed the diagonal contributes ones and a pair with $a<b$ reads shift $b-a$ over an interval translated by $a$, changing the sum by at most $2R$.

Put $`J(v)=\max_{0\le t\le2\tau}\{tv-P(t)\}`$ for $0\le v\le1$. For a uniform prime point and each $1\le k\le n$ we claim

~~~math
 \Pr\left(\sum_{i\lt n} J(a_i(k))\ge b\right)
                  \le \exp(-b+O(n^{2/3}\ln n)).                       \tag{6}
~~~

To see this, first observe that for fixed complex $w_j$ on an interval of length at most $2n$, $|w_j|\le2\tau$,

~~~math
 \ln\mathbb E\exp\left(\sum_j\Re(\overline{w_j}e(k y_j))\right)
                              \le\sum_j P(|w_j|)+O(1) .
~~~

The multiplier $k$ permutes the prime points. Round from Haar and remove all rotations by Fourier positivity, since the absolute values of the rotated coefficients equal the unrotated coefficients. To bound the resulting integral, raise the amplitudes together as $\min(v,|w_j|)$ from $v=0$. Each active cosine has tilted mean at most $P'(v)$ at differentiability points. Increasing the other tilts to $v$ only raises the mean by [nonnegative cosine covariances](a-joint-mean-distance-test-at-a-shifted-difference.md#the-loss-from-averaging-translates). For the resulting constant tilt use [the translated marginal bound (5)](how-long-a-frequency-stays-in-the-band.md#a-quadratic-comparison-below-a-small-pressure-value). Integration proves the inequality.

For arbitrary $t_i\in\mathbb C$ with $|t_i|\le2\tau$, apply this to the coefficients $w_j=R^{-1}\sum_{i\le j<i+R} t_i$, with $t_i=0$ outside $[0,n)$. Convexity and monotonicity give $\sum_jP(|w_j|)\le\sum_iP(|t_i|)$. Thus

~~~math
 \ln\mathbb E\exp\left(\sum_{i\lt n}
    \left(\Re(\overline{t_i}\mu_i(k))-P(|t_i|)\right)\right)\le O(1).
~~~

The maximum of each summand over the disk is $J(a_i(k))$. Use a net of mesh $n^{-1/3}$ in the disk, taking one value on each consecutive block of $\lceil n^{1/3}\rceil$ sites. This loses $O(n^{2/3})$ in total at the maximum, by choosing at the start of each block and using $|\mu_{i+1}(k)-\mu_i(k)|\le2/R$. The logarithm of the number of choices is $O(n^{2/3}\ln n)$. A union bound proves (6).

We will use two scalar estimates. First,

~~~math
 J(v)\ge\left(\tau-\frac{4\tau\Delta^2}{(\tau-2\Delta)^2}\right)v^2 .
                                                                         \tag{7}
~~~

For $0\le v\le1/2$ the choice $t=2\tau v$ gives $J(v)\ge(2\tau-O(E))v^2$ by [quadratic comparison (4)](how-long-a-frequency-stays-in-the-band.md#a-quadratic-comparison-below-a-small-pressure-value). From $1/2$ to $3/4$ use $t=\tau$, giving $\tau v-E\ge\tau v^2$ for small $H$. For $v\ge3/4$ put $u=1-v$. Taking $t=2\tau$ and $3\tau/2$ gives

~~~math
   J(v)\ge\max\{\tau-2\tau u,\ \tau-3\tau u/2-\Delta\}.
~~~

After division by $(1-u)^2$, the first expression decreases and the second increases on $[0,1/4]$ for small $H$. They meet at $u=2\Delta/\tau$, giving (7).

Discarding $k>n$ in (5) costs $O(1)$ in total. Hence some $k\le n$ has $\sum_i a_i(k)^2\ge sn-O(R)$. Apply (6), (7) and a union bound to get the lower bound in (1).

## An upper bound from a tilted initial segment

Let $M=R$. On one Haar block of length $M$ let $S$ be the sum of $\phi$ and $L_M(t)=\ln\mathbb E e^{tS}$. Set $a=L_M'(2\tau_\phi)/M$. The [log integral and central interval estimates for this observable](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#the-observable-for-the-second-count) give

~~~math
 \begin{aligned}
 |L_M(t)-MP_\phi(t)|&\ll tG,\qquad
 a\ \ge\ \frac{L_M(2\tau_\phi)-L_M(\tau_\phi)}{M\tau_\phi}
                              \ \ge\ 1-o(1),

 \\ \Pr(|S-aM|\le C_0G)
   &\ge \exp\big(-M\tau_\phi(2a-1)-O(L)\big).
 \end{aligned}                                                       \tag{8}
~~~

Here $P_\phi(\tau_\phi)\le P(H)=o(H)$, and in the second line the probability is for ordinary Haar. Indeed the central interval under the tilt costs $O(\tau_\phi G+\ln(2n))=O(L)$ in negative log probability, and removing the tilt contributes $2\tau_\phi aM-L_M(2\tau_\phi)+O(L)$.

We also need a uniform estimate on the free final piece. Take $g=\max_\sigma\ln|\sigma\theta|\ge H/d$ over embeddings and $j=\lceil(\ln4)/g\rceil$. For any $m\le n$, any real $t$ and any nonzero $b\in\mathbb Z[\theta]$,

~~~math
 \ln\mathbb E\exp\left(t\sum_{i\lt m}\phi(Y(b\theta^i))\right)
                                   \le 2n j t^2 .                    \tag{9}
~~~

Jensen over the odd harmonics reduces to cosines. Within each class modulo $j$ the powers times $kb$ admit no nonzero signed relation with coefficients in $`\{-1,0,1\}`$, since the largest chosen term dominates at the maximizing embedding. For $|v|\le1/2$ use $e^{v w}\le e^{2v^2}(1+v w)$ for $|w|\le1$. The expected product of the linear factors in the cosines is one by absence of signed relations. For $|v|>1/2$ use $e^{|v|}\le e^{2v^2}$. Applying Hölder across the classes with $v=jt$ gives (9).

Put $U=\sqrt{nj\ln(2n)}$ and take

~~~math
    q=\left\lceil\frac{sn+K(R+(n/M)G+U)}{M(2a-1)}\right\rceil
~~~

for a sufficiently large absolute $K$. Since $G=O(n^{1/3}\ln^4(2n))$ and $j\ll d/H$, we have $qM=(s+o(1))n$. Concatenate $q$ independent initial blocks satisfying (8) and an independent final piece up to position $n+R-1$. On the latter, require the ordinary sum over $[qM,n)$ and each difference sum with starts in that same interval to be at least $-10U$. These requirements hold together with probability at least $1/2$, by (9), exponential Markov and a union bound with $b=1$ or $1-\theta^h$.

Over the initial segment the sum of the nonnegative deficits $1-\phi$ is at most $qM(1-a)+O(qG)$. For each $h<R$, the triangle inequality on the circle bounds the sum of deficits of the differences over $[0,qM-h)$ by twice this value. Allowing for the remaining $h$ positions, every difference sum over $[0,qM)$ is at least $qM(2a-1)-O(qG+R)$. The ordinary sum has the same lower bound. Coupling the pieces back to a single prime word costs $O((q+1)G)$ in every reading simultaneously, since each position is used at most twice per reading. The surplus in the definition of $q$ covers all losses, giving points of $\mathcal D_+$.

By (8) the cost is at most

~~~math
   qM\tau_\phi(2a-1)+O(qL)
      \le sn\tau_\phi+O(H(R+(n/M)G+U)+qL)
      \le sn\tau_\phi+O(n^{2/3}\ln n).
~~~

This proves the upper bound in (1).

## A common set for the entire interval

For $0\le v\le1$ put $`b(v)=\mathbf1_{\{v\ge1/2\}}`$ and

~~~math
    W(v)=b(v)(1-v)+(1-b(v))v .
~~~

A second scalar estimate from the proof of (7), for an absolute $\kappa>0$, is

~~~math
                J(v)\ge\tau v^2+\kappa\tau W(v)-E-\Delta .
~~~

For a sharper estimate near zero, let $W_2(v)=b(v)(1-v)+(1-b(v))v^2$. Then

~~~math
                J(v)\ge\tau v^2+\kappa\tau W_2(v)-\Delta .               \tag{10}
~~~

Indeed for $v<1/2$ take respectively $t=\tau$ and $2\tau v$. For $1/2\le v\le3/4$ use $\tau v-E$ and absorb $E=o(\tau)$ into the surplus $\tau v(1-v)$. For larger $v$ the choice $t=3\tau/2$ leaves a surplus at least $\tau(1-v)/4-\Delta$.

Except on the exceptional fraction stated in (3), we have for all $1\le k\le n$

~~~math
             \sum_{i\lt n}J(a_i(k))\le sn\tau_\phi+n\tau\delta .
~~~

This follows by (6) and the upper bound of (1), since $n^{2/3}\ln n=o(n\tau\delta)$. Write $A_k=\sum_{i<n}a_i(k)^2$. By (10) we have $A_k\le sn+O(n\delta)$ for each such $k$. Since $c_1$ in the Fourier series is a fixed positive weight, (5) forces $A_1=sn+O(n\delta)$. Summing (10) and its version for $W$ with the Fourier weights and using (5) gives

~~~math
 \begin{aligned}
    \sum_{i\lt n}\sum_{k\ {\rm odd}} c_k W_2(a_i(k))&\ll n\delta,

    \\ \sum_{i\lt n}\sum_{k\ {\rm odd}} c_k W(a_i(k))&\ll n(\delta+E/\tau).
 \end{aligned}                                                       \tag{11}
~~~

The tail beyond $n$ contributes $O(1)$ to either sum.

Take $`I=\{0\le i<n:a_i(1)\ge1/2\}`$. The first line of (11) gives $|I|=A_1+O(n\delta)$. For $h\le R/20$ the two first-harmonic moduli at $i$ and $i+h$ differ by at most $1/10$. A crossing therefore requires $a_i(1)\in[2/5,3/5]$, which happens at $O(n\delta)$ indices, apart from $O(R)$ boundary indices. Split any larger $h<R$ into at most 22 such steps. The triangle inequality for symmetric difference proves the translation bound in (3).

To obtain distances in turns with the same error, we need the tail of the odd harmonics even on $I$. For any probability measure $\nu$ on the circle let $v_k=|\widehat\nu(k)|$. If $v_1\ge1/2$, then

~~~math
       \sum_{k\ {\rm odd}}c_k(1-v_k^2)
                  \ll \sum_{k\ {\rm odd}}c_k W_2(v_k).                \tag{12}
~~~

Indeed let $K$ be the first positive odd index with $v_K<1/2$. The bound up to but excluding $K$ is immediate, so suppose $K$ exists. Write $d_k=\sqrt{1-v_k^2}$. These numbers are subadditive in the index by the $L^2$ triangle inequality applied to $1-e(k(X-X'))$ for independent $X,X'$ of law $\nu$. For each positive odd $j<K$, $d_K\le d_j+d_{K-j-1}+d_1$. If $d_1\ge1/4$ its term alone pays for the tail. Otherwise $d_K>\sqrt{3}/2$ gives $\sum_{j<K,\ j\ {\rm odd}}d_j^2\gg K$ by squaring and summing. Thus the right side is at least a constant times $1/K$, which again pays for the entire tail.

Apply (12) at each $i\in I$ to the uniform measure on the $R$ phases beginning there, counted with multiplicity. By (11) and the Fourier series,

~~~math
 \sum_{i\in I}\frac1{R^2}\sum_{a,b\lt R}\|y_{i+a}-y_{i+b}\|
                     =\frac14\sum_{i\in I}\sum_{k\ {\rm odd}}
                               c_k(1-a_i(k)^2)\ll n\delta.             \tag{13}
~~~

For fixed $h<R$, the distance for the pair at offsets $0,h$ is at most the sum of its two distances to any third offset. To pass from (13) to this pair, first take $h\le R/2$ and average over pairs at offsets $a,a+h$ with $0\le a<R-h$, comparing both entries with each $b<R$. Both double sums are bounded by (13) up to absolute factors. Translating $I$ by $a$ changes the sum of distances by $O(n\delta)$, hence the desired pair has the same bound. For $R/2<h<R$ split into at most three shifts of size at most $R/2$ and use the translation bound again. This proves (3).

Finally $\sum_{i<n}\sum_k c_k a_i(k)\le sn+O(n(\delta+E/\tau))$ by (11) and $A_k\le sn+O(n\delta)$ up to $n$. For $u\in\mathcal D_+$ the corresponding sum with $\Re\mu_i(k)$ in place of $a_i(k)$ is at least $sn-O(R)$ by averaging translates of the original test. Each difference is nonnegative. Restrict these differences to $I$ and use (13) to get

~~~math
          \sum_{i\in I}\frac1R\sum_{a\lt R}\|y_{i+a}\|
                           \ll n(\delta+E/\tau).
~~~

The translation bound gives (4). The small parameter in (3) tends to zero. The estimates do not establish a fixed proportional gain over $\ln(p/|\mathcal C|)$.
