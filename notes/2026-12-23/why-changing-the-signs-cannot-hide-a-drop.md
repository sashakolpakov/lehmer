# Why changing the signs cannot hide a drop

Use the [coefficients counting starts for one affine word](reading-degree-minima-and-their-drops-from-three-abel-derivatives.md#a-test-using-only-rational-numbers). Write them as $`b_m`$, with $`d(m)=\lfloor\sqrt{\log_2m}\rfloor`$ for $m\ge16$, lower cutoff $q^m$ and $q=999999/10^6$. Consider any sequence of complex numbers $`|\omega_m|=1`$.

**Dichotomy.** If uniform exponential growth of ordinary binary subset sums holds, all the series

~~~math
                    F_\omega(z)=\sum_{m\ge0}\omega_m b_m z^m
~~~

have radius larger than one. If it fails, every such series is smooth up to the unit circle and has the whole circle as a natural boundary. In fact **at every point** $`|\zeta|=1`$,

~~~math
         \limsup_{l\to\infty}
           \left|\frac{F_\omega^{(l)}(\zeta)}{l!}\right|^{1/l}
                       =\infty .                                     \tag{1}
~~~

The derivatives are taken from inside the disk. Thus an exponential upper bound in the order at even one point, for even one choice of signs, would suffice. Obtaining such a bound remains open.

There is a finite version with alternating signs. For a second sequence of rational coefficients one order per degree suffices, with no search for a large derivative.

## The finite orders

Put $T=2^{(D+1)^2}$ for integer $D\ge4$. Choose

~~~math
      j=\left\lfloor T(1-1/(10D))(1-b_T^{1/T})\right\rfloor,\qquad
                             N=D^6 .                                  \tag{2}
~~~

The floor can be determined using integer powers of rationals. Then uniform growth is equivalent to the existence of a constant $C>1$ such that for every sufficiently large $D$ and each $j\le l\le j+N$,

~~~math
       \boxed{\displaystyle
          \left|\sum_{m=l}^{2T}(-1)^{m-l}\binom ml b_m\right|
                                \le C^l .}                           \tag{3}
~~~

Define $`\widetilde b_m`$ by the [maximum over additive test sets (2)](the-cost-of-expansion-against-every-additive-test-set.md#the-finite-maximum-and-minimum) with

~~~math
    n=m^2\lceil\log_2(2m)\rceil^4,\qquad
    \eta=-\ln q,\qquad \widetilde b_m=\exp(-m B_\lambda(m,n,d(m))).
~~~

Use retention threshold $2\eta$ and $`\widetilde b_m=q^m`$ for $`m<16`$. In particular these are rational too. With these coefficients we have the following simpler equivalent condition, using just $l=j$ from (2) after replacing $`b_T`$ by $`\widetilde b_T`$.

~~~math
         \boxed{\displaystyle
             \left|\sum_{m=j}^{2T}(-1)^{m-j}\binom mj\widetilde b_m\right|
                         \le C^j .}                                  \tag{4}
~~~

As in (3), one constant must work for all large $D$.

## An isolated large coefficient after weighting

Write $`H_D`$ for the minimum positive log measure through degree $D$ among algebraic units. Use

~~~math
       h=h_D=\min(-\ln q,H_D),\qquad h'=h_{D+1},
       \quad s=1-e^{-h},\quad s'=1-e^{-h'},\quad
                           \delta=1-h'/h .
~~~

For either sequence, denoted here by $`c_m`$, the [coefficient estimate (5)](reading-degree-minima-and-their-drops-from-three-abel-derivatives.md#the-coefficient-estimate-and-an-abelian-limit) and the [sharper estimate for the second sequence](the-cost-of-expansion-against-every-additive-test-set.md#the-finite-maximum-and-minimum) give

~~~math
       |\ln c_m+m h_{d(m)}|\le E=O(D^3(\ln D)^3)
         \qquad(2^{D^2}\le m< T'=2^{(D+2)^2}).
~~~

In this range for the second sequence the error is even $O(m e^{-m/(4d(m))})$. In general $`h_D\gg(\ln D)^{-3}`$, so eventually $`c_m\le e^{-c m/(\ln\ln m)^3}`$ for some $c>0$. This ensures uniform absolute convergence of all derivatives on the closed disk. Under uniform growth the [equivalence with positive infimum of the minima](many-starts-for-one-word-and-a-single-translate-intersection.md#consequence-for-the-uniform-bound) gives exponential decay of both sequences. This proves the easy directions, including (3)–(4) by summing a geometric series with binomial weights.

Suppose uniform growth fails. Then $`h_D\to0`$. Along infinitely many degrees we have $\delta\ge D^{-2}$, since otherwise $`\prod_D(1-\delta_D)`$ would be positive. Take these degrees and use (2) with $`c_T`$. Write

~~~math
        y=j/T=s'(1-1/(10D))+O((1+E)/T),\qquad
        L_m=\binom mj c_m,\qquad j\le m .
~~~

In particular $j\gg T/(\ln D)^3$ and $j>2^{D^2}$ eventually. The binomial estimate $\binom Tj\ge(T/j)^j$ gives

~~~math
             \frac{\ln L_T}{j}\ge\ln(1/y)-h'/y-O(E/j)\to\infty.       \tag{5}
~~~

The total weight **before** $T$ satisfies

~~~math
          \sum_{j\le m\lt T}L_m\le L_T\exp(-c_1 T s'\delta)               \tag{6}
~~~

for an absolute $`c_1>0`$. Indeed the full geometric sum with exponent $h$ is $e^{-jh}s^{-j-1}$. By the binomial estimate in the [proof of (9)](reading-degree-minima-and-their-drops-from-three-abel-derivatives.md#locating-the-half-mass-crossing) the log ratio of $`L_T`$ to this sum is $T(h-h'-\mathcal K(y,s))+O(E+\ln T)$, with $\mathcal K$ the binary relative entropy. Now

~~~math
    h-h'-\mathcal K(y,s)=y\left(h-h'+\ln(s/s')\right)
                                     -\mathcal K(y,s').
~~~

Here $\ln(s/s')\ge(s-s')/s\ge (1-s)\delta$, and $\mathcal K(y,s')\le(y-s')^2/(s'(1-s'))\le 0.02 s'/D^2$ eventually. This proves (6) even allowing the extra factor $e^E$ on the earlier coefficients.

After $T$, while $`T+u<T'`$, the geometric weights with exponent $h'$ have successive ratio at most $e^{-h'}/(1-y)\le e^{-a}$ with $a=s'/(20D)$. Consequently

~~~math
         L_{T+u}\le L_T e^{2E-au}\qquad(0\le u\lt T'-T).                 \tag{7}
~~~

For $m\ge T'$ even the sum of $`L_m(2m)^{3N}`$ is $o(1)$. Indeed $m/(\ln\ln m)^3$ dominates $j\ln(em/j)+3N\ln(2m)$ uniformly there since $T'/T=2^{2D+3}$. This follows at the lower endpoint and the ratio increases thereafter by logarithmic differentiation. Half the remaining decay suffices for summation.

## Why a single alternating sum works for the second sequence

Use $`c_m=\widetilde b_m`$. For $0\le u\le T$, $`L_{T+u}/L_T`$ differs from

~~~math
        \prod_{v=1}^u\frac{e^{-h'}}{1-j/(T+v)}
~~~

by a relative error $O(T e^{-T/(4(D+1))})$. Put $\rho=e^{-h'}/(1-y)\le e^{-a}$. The displayed product is at most $\rho^u$ and differs from $\rho^u$ by at most $O(\rho^u u^2/T)$, by bounding the sum of the log changes of the denominators. The errors sum to $o(1)$ since $Ta^3\to\infty$, and the geometric tail beyond $T$ is negligible. Thus by (6), uniformly for $`|\zeta|=1`$,

~~~math
     \frac{1}{\zeta^{T-j}L_T}
         \sum_{m=j}^{2T}\binom mj\widetilde b_m\zeta^{m-j}
                      =\frac1{1-\rho\zeta}+o(1).                     \tag{8}
~~~

Its modulus is at least $1/2-o(1)$. At $\zeta=-1$, (5) contradicts (4).

## A polynomial that selects the endpoint for arbitrary signs

For $`c_m=b_m`$ we allow arbitrary phases. The error $E$ in (7) prevents the direct approximation by a geometric progression. We instead construct a polynomial $P$ of degree at most $N$ with $P(0)=1-o(1)$ and

~~~math
               e^{2E}\sum_{u\ge1} e^{-au}|P(u)|=o(1).               \tag{9}
~~~

For completeness the discrete orthogonality needed here follows from two geometric series. Write $r=e^{-a}$ and take the Meixner polynomials

~~~math
      M_n(u)=\sum_{k=0}^n\binom nk\binom uk(1-1/r)^k,\qquad
                   P(u)=(1-r)\sum_{n=0}^N r^n M_n(u).
~~~

For integer $u\ge0$ the generating function of $`M_n(u)`$ is $(1-t/r)^u/(1-t)^{u+1}$ by the binomial theorem. Multiply two such series with variables $t,z$ and sum with weights $(1-r)r^u$. For small $t,z$ this gives $1/(1-tz/r)$, hence

~~~math
        (1-r)\sum_{u\ge0}r^u M_n(u)M_l(u)=r^{-n}\mathbf1_{n=l}.
~~~

Therefore $P(0)=1-r^{N+1}$ and $`\sum_{u\ge0} r^uP(u)^2=P(0)`$. Removing the zeroth term and applying Cauchy–Schwarz gives

~~~math
         \sum_{u\ge1}r^u|P(u)|
                    \le \frac{r^{(N+1)/2}}{\sqrt{1-r}}.
~~~

Since $aN\gg D^5/(\ln D)^3$ this proves (9).

For $`j\le m<T`$ the displayed binomial formula gives $`|P(m-T)|\le\exp(O(N\ln T))`$, using polynomial binomial coefficients also at negative integers. For $m\ge T'$ it gives $`|P(m-T)|\le(2m)^{3N}`$. Thus (6), (7) and (9) prove, uniformly in the phases,

~~~math
        \left|\sum_{m=j}^{B}\omega_m\zeta^{m-j}L_m P(m-T)\right|
                       =(1+o(1))L_T                                 \tag{10}
~~~

for either $B=2T$ or $B=\infty$, and every $`|\zeta|=1`$.

Finally expand $`P(m-T)=\sum_{k=0}^N c_k^*\binom{m-j}k`$. The coefficients are forward differences at $m=j$, bounded by $\exp(O(N\ln T))$ from the preceding bound on $P$. Use

~~~math
          \binom mj\binom{m-j}k=\binom{j+k}k\binom m{j+k}.
~~~

The triangle inequality in (10) implies that for some $j\le l\le j+N$,

~~~math
         \left|\sum_{m=l}^B\omega_m\zeta^{m-l}\binom ml b_m\right|
                     \ge L_T\exp(-O(N\ln T)).
~~~

Since $N\ln T=o(j)$, (5) proves (1) in the infinite case. For $B=2T$ use $`\omega_m=1`$ and $\zeta=-1$ to disprove (3) under failure. Analytic continuation across a point would bound the normalized derivatives there exponentially by Cauchy's estimate, proving the asserted natural boundary.
