# The rank from the roots of the signable set polynomial

## Counting each support once

Let $x$ be nonzero in an odd prime field and take any $n\ge1$. Let $d$ be the largest cardinality of a subset of the positions $0,\ldots,n-1$ on which all binary sums of the powers $x^i$ are distinct. Write $\delta=d/n$. For $I$ a set of positions, call it signable if it can be split into two parts of equal cardinality and equal sum of powers. Include the empty set.

Form the monic integer polynomial

~~~math
                Q_0(z)=\sum_{I\ {\rm signable}}z^{n-|I|}.
~~~

Even if a set admits many splittings, it contributes only once. Denote the roots, including any at zero, by $`\xi_i`$ with multiplicity.

**Theorem.** With absolute implied constants, at every input,

~~~math
 \boxed{\displaystyle
     \frac1n\sum_{i=1}^n|\Im\xi_i|
             =\frac2\pi\ln\frac nd+O(1).}                             \tag{1}
~~~

Thus $`n\exp(-\frac{\pi}{2n}\sum_i|\Im\xi_i|)`$ determines $d$ within absolute factors. There is also a count in annuli. For some absolute $C>1$,

~~~math
 \boxed{\displaystyle
   \#\{i:R/C\le|\xi_i|\le CR\}\asymp n/R
                 \quad\left(2\le R\le\frac{n}{Cd}\right).}            \tag{2}
~~~

Above that range $`\#\{i:|\xi_i|\ge R\}\ll n^2/(dR^2)`$ for $R\ge 4$.

For a random set $I$ retaining sites independently with probability $u$, put $P(u)=\Pr(I\text{ signable})$. On $`0<u\le1/2`$,

~~~math
 \begin{aligned}
     0\le \ln P(u)-n\ln(1-u)&\ll n u^2/\delta,
     \\ 0\le-\ln P(u)&\ll d\ln(2+u/\delta).
 \end{aligned}                                                       \tag{3}
~~~

In particular $-\ln P(u)/(nu)$ tends to one for $u/\delta\to0$, and to zero for $u/\delta\to\infty$. This locates the change in the normalized loss within constant factors without any monotonicity assumption. The two estimates in (3) also hold without the balance condition, since the upper estimate for the signable probability below allows every signing.

For the prime cycle problem take $`n=\lceil\log_2 p\rceil`$ and require the order of $x$ to be at least $n$. If $S$ is the log number of ordinary binary sums, then

~~~math
             d\ln2\le S\le d\ln(\mathrm e n/d)
~~~

by the [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum). Thus a uniform bound in (1) on the mean absolute imaginary part is equivalent to uniform exponential growth. That uniform bound remains open.

## Including the number of splittings

Write $`w_I`$ for the fraction of all $`2^{|I|}`$ signings that have both zero signed sum and zero sum of signs. For $h\ge0$ let

~~~math
      F_h(t)=\sum_I w_I^h t^{|I|},\qquad
      Q_h(z)=z^n F_h(1/z)=\prod_{i=1}^n(z-\xi_{h,i}).
~~~

At $h=0$ use $0^0=0$, so $`Q_0`$ is as above. For every fixed real $h\ge0$, (1) and (2) still hold for the roots of $`Q_h`$ with constants allowed to depend on $h$. For each positive integer $h$ there is a further bound

~~~math
      \frac1n\sum_i|\Re\xi_{h,i}|\le1 .                               \tag{4}
~~~

In particular let $`N_j`$ count **ordered** pairs of disjoint $j$-sets of equal sum, and let $`\zeta_i`$ be the roots of $`\sum_j N_j z^{n-2j}`$. Then $`\zeta_i=2\xi_{1,i}`$ in a suitable ordering, giving

~~~math
        \boxed{\displaystyle
         \frac1n\sum_i|\zeta_i|=\frac4\pi\ln\frac nd+O(1).}            \tag{5}
~~~

This gives a common parameter and an absolute additive error for the two sides of the [earlier first moment bound (3)](../2026-12-22/the-cauchy-law-for-roots-of-balanced-subset-collisions.md#what-a-small-support-forces). The calculation uses only the finite list.

## Two estimates on the positive ray

For $`0<t\le1`$ we claim

~~~math
 \begin{aligned}
      0\le\ln F_h(t)&\le\min\{n\ln(1+t),\,C n t^2/\delta\},
     \\ \ln F_h(t)&\ge n\ln(1+t)
          -C\max(1,h)d\ln(2+t/\delta).
 \end{aligned}                                                       \tag{6}
~~~

For the upper bound, dominate $`F_0(t)`$ coefficientwise by the generating function of all signed returns, including unbalanced ones, with one term per signing. This last function equals

~~~math
          \mathbb E_\chi\prod_{i\lt n}(1+2t\Re\chi(x^i))
~~~

for a uniform additive character. Here is the [translated rank argument (3)](../2026-12-09/how-closely-one-algebraic-source-matches-the-doubling-deficit-at-every-sampling-density.md#counting-two-kinds-of-support-loss). Intersect the $m=2n-1$ translates of a maximizing set by shifts from $1-n$ to $n-1$ with the original interval. Each resulting set $D$ still has distinct subset sums and every site occurs $d$ times. For $t\le\delta/8$ the product is at most $`\exp(2t\sum_{i<n}\Re\chi(x^i))`$. By Hölder its average is bounded by the geometric mean over these translates of

~~~math
       \mathbb E_\chi\exp\left(v\sum_{i\in D}\Re\chi(x^i)\right)
                    \le e^{v^2|D|},\qquad v=2tm/d\le1/2 .
~~~

Indeed $e^{vy}\le (1+vy)e^{v^2}$ for $`|y|\le1`$ and the product of the linear factors has mean one by distinctness of subset sums. Since $`\sum_D |D|=nd`$, this gives the required bound. For larger $t$ even the unrestricted signed count is at most $(1+2t)^n$, which suffices. The bound $(1+t)^n$ holds directly for every $`F_h`$.

For the reverse direction put $u=t/(1+t)$, and retain each position with probability $2u$ to get $J$. Two independent fair binary words on $J$ have difference supported on a random set $I$ of independent density $u$, with independent fair signs there. Hence

~~~math
    \frac{F_1(t)}{(1+t)^n}=\mathbb E w_I
       =\Pr(\text{the two words agree in both sum and size}).
~~~

Conditionally on $`|J|=m`$ and its positions, the number of possible pairs of sum and size is at most

~~~math
    (m+1)\sum_{j\le d}\binom mj
                  \le \big(C(1+m/d)\big)^{2d}.
~~~

Indeed the rank on $J$ is at most $d$, and $m+1\le(1+m/d)^d$. Use the reciprocal as a collision lower bound and apply Jensen to the convex function $(1+m/d)^{-2d}$ with $\mathbb E m=2un$. This proves the lower bound for $h=1$. For $h\le1$ use $`w_I^h\ge w_I`$, and for $h>1$ use $`\mathbb E w_I^h\ge(\mathbb E w_I)^h`$. This proves (6). Taking $h=0$ and using $`P(u)=(1-u)^nF_0(t)`$ proves (3).

## Integrating the real and imaginary axes

For $\lambda\in\mathbb C$ we use

~~~math
        \int_0^\infty\ln|1-\lambda^2 t^2|\,\frac{dt}{t^2}
                           =\pi|\Im\lambda| .                         \tag{7}
~~~

This is zero for $\lambda=0$. For nonreal $\lambda$, integration by parts gives the real part of the integral of $2/(t^2-1/\lambda^2)$ on the positive ray. Closing the contour for this even function in the upper half-plane gives (7). For nonzero real $\lambda$ the same integration by parts with symmetric exclusion of the pole gives the real principal value zero, directly from the logarithmic antiderivative. The two inner boundary terms cancel in the limit. The logarithmic singularity in the original integral is integrable.

The polynomials $`F_h`$ are even and have constant term one. Pairing opposite roots in $`Q_h`$ and using (7) yields

~~~math
          \frac{\pi}{2n}\sum_i|\Im\xi_{h,i}|
                =\frac1n\int_0^\infty\ln F_h(t)\,\frac{dt}{t^2}.
~~~

Below $\delta$ the integral after normalization is $O(1)$ by (6). Above one it is $O(1)$ by $`\ln F_h(t)\le n\ln(1+t)`$. On $[\delta,1]$ replacing the normalized logarithm by $\ln(1+t)$ costs at most

~~~math
        C\max(1,h)\int_1^\infty \ln(2+v)\,\frac{dv}{v^2}.
~~~

The remaining integral is $\ln(1/\delta)+O(1)$. This proves (1) for all the stated moments.

When $h$ is a positive integer take independent uniform additive characters $`\chi_j`$ and independent uniform angles $`\theta_j`$ in $[0,2\pi]$, all independent of each other. Orthogonality gives

~~~math
   F_h(t)=\mathbb E\prod_{i\lt n}
      \left(1+t\prod_{j=1}^h\Re(e^{\mathrm i\theta_j}\chi_j(x^i))\right).
~~~

Thus $`|F_h(\mathrm i t)|\le (1+t^2)^{n/2}`$ for real $t$. Applying (7) on this ray instead gives

~~~math
   \frac{\pi}{2n}\sum_i|\Re\xi_{h,i}|
         \le \frac12\int_0^\infty \ln(1+t^2)\,\frac{dt}{t^2}
         =\frac\pi2 .
~~~

This proves (4) and hence (5).

## Counting roots in one annulus

Write $`N(y)=\#\{i:|\xi_{h,i}|\ge y\}`$. Jensen's circle formula applied to $`F_h`$ on the circle of radius $2/y$ gives

~~~math
          N(y)\ln2\le\ln F_h(2/y)
            \ll \min\{n/y,n/(\delta y^2)\}                            \tag{8}
~~~

for $y\ge 4$ by (6). For the first bound alone all $y>0$ are allowed.

Let $R\ge2$ with $\delta R$ sufficiently small depending only on $h$. Then (6) gives

~~~math
    c n/R\le\ln F_h(1/R)
                  \le \tfrac12\sum_i\ln(1+|\xi_{h,i}|^2/R^2)
~~~

with absolute $c>0$. Indeed $v\ln(2+1/v)\to0$ as $v\to0$. For $B>1$ the part of the sum from $`|\xi_{h,i}|<R/B`$ is at most

~~~math
      R^{-2}\int_0^{R/B} 2yN(y)\,dy\ll n/(BR).
~~~

The part from $`|\xi_{h,i}|>BR`$ is at most

~~~math
      N(BR)\ln(1+B^2)+\int_{BR}^\infty 2N(y)\,\frac{dy}{y}
                   \ll n\ln(2B)/(BR).
~~~

Fix $B$ large enough that both can be discarded while retaining a positive constant times $n/R$. Each remaining term is at most $\ln(1+B^2)$, proving the lower count. Use (8) at $R/B$ for the upper count and enlarge the common constant in (2) if necessary.

For distinct powers and $\delta$ sufficiently small, this also gives

~~~math
    \frac1n\sum_i(\Re\xi_{h,i})^2
       =\frac1n\sum_i(\Im\xi_{h,i})^2\gg_h\frac nd .
~~~

Indeed the coefficient of $t^2$ in $`F_h`$ is zero since no distinct pair is signable with balance. Evenness gives $`\sum_i\xi_{h,i}^2=0`$. Taking $R=1/(C\delta)$ in (2) supplies the lower bound for the sum of the two real moments.
