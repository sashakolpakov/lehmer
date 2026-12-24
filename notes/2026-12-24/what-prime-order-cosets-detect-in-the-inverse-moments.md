# What prime-order cosets detect in the inverse moments

## The prime-order limit

In either [exception count](a-uniform-error-for-the-number-of-exceptions-in-one-coset.md#the-finite-bound), let $`N_n^{\rm pr}(\tau)`$ use only cosets whose order is a prime at most $\sqrt n$. As before $0\le\tau\le T=0.17$. Then uniformly,

~~~math
 \boxed{\displaystyle
    \lim_n \frac{N_n^{\rm pr}(\tau)}{\sqrt n}
        =P(\tau):=\sup_\alpha\frac{2(\tau-H_\alpha)_+}{d_\alpha}.}     \tag{1}
~~~

Here $\alpha$ runs through nontorsion algebraic units, $`d_\alpha`$ is the degree and $`H_\alpha`$ is the log Mahler measure. All positive scores come from reciprocal units by the [disc bound](inverse-moments-of-the-ordered-coset-exceptions.md#why-the-singular-weights-are-allowed). If the order is restricted instead to **twice a prime**, still at most $\sqrt n$, the limit is exactly $2P(\tau)$. Both results hold with the prime and order restrictions allowed in the [general limit](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#a-limit-in-prime-cycles).

For the lower bounds use the [construction with prime radical degree](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#producing-many-exceptions-at-the-same-prime) starting with $`\{\alpha\}`$ of common exponent one or $`\{\alpha,-\alpha\}`$ of common exponent two. The cap does not bind since $`2\tau/d_\alpha\le0.17`$.

For the upper bounds consider any subsequence where the count is at least $\epsilon\sqrt n$ for fixed $\epsilon>0$. After lifting the exceptions and removing common radicals, the [finite cutoff](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#an-explicit-finite-approximation) bounds the remaining common exponent by a constant depending only on $\epsilon$. Indeed by [finite domination (3)–(4)](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#all-the-exceptions-in-one-coset-lift-together) the lifted score is at least $\epsilon/2$, and compression cannot lower it. The new exponent divides the old one. Since the prime in the original order tends to infinity, the new exponent is one in the first case and at most two in the second. The resulting score is at most $P$ or $2P$ respectively. This proves the claims, with uniform convergence by monotonicity and continuity. In fact $P$ is convex and Lipschitz, as the supremum of convex functions of slopes bounded by one.

## The contribution beyond twice the prime count

Let $C$ be the unrestricted limit. Then $C\ge 2P$. Put $Z=(9/(4\tau))^{1/3}$. We have

~~~math
        0\le C(\tau)-2P(\tau)
                   \le \exp\big(-(2^{1/3}-o(1)) Z\ln Z\big),
                                             \qquad \tau\downarrow0, \tag{2}
~~~

~~~math
        C(\tau)\ll P(\tau)\left(1+\ln(1/P(\tau))\right)^6             \tag{3}
~~~

with the right side of (3) zero where $P=0$. The coefficient $2^{1/3}$ improves the first-order coefficient one in the [unrestricted decay bound](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#decay-near-zero).

Use a fully compressed family of $J$ units attaining a positive $C(\tau)$ with maximum degree $D$. By [the orbit bound (4)](a-uniform-error-for-the-number-of-exceptions-in-one-coset.md#counting-all-the-small-orbits) and (1),

~~~math
   J\ll(1+\ln D)^6,\qquad
       C(\tau)\le J P(\tau),\qquad
       2P(\tau)\le C(\tau)\le 2\tau J/D .
~~~

Thus $\ln D\ll 1+\ln(1/P(\tau))$, proving (3). If $C>2P$, then $J>2$. Put $K=\mathbb Q(z^m)$ for any member $z$ and the common exponent $m$, so that the family lies in $`K(\mu_m)`$. Let $`s=[K(\mu_m):\mathbb Q(\mu_m)]`$. Necessarily $D/s\ge2$. Otherwise $s=[K:\mathbb Q]=D$ and all members lie in $K$, whose intersection with $`\mathbb Q(\mu_m)`$ is rational. Their ratios could only be $1$ and $-1$, a contradiction. Thus a member $\alpha$ of degree $D$ generates a field containing an abelian subfield $E$ of degree $k\ge2$, using $`[\mathbb Q(\mu_m,\alpha):\mathbb Q(\mu_m)]=s`$.

For clarity, the [relative discriminant estimate (5)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#retaining-the-original-discriminant-over-abelian-fields) gives, with $`Y=k/H_\alpha`$,

~~~math
        \ln D\ \ge\ \left(\frac{(9/4)^{1/3}}3-o(1)\right)
                                          Y^{1/3}\ln Y .             \tag{4}
~~~

Indeed if $`\ln|\Delta_E|^{1/k}\le Y^{1/3}\ln Y`$, the relative defect is at most $\ln(D/k)$ by integrality and the integral in that bound is at most $2/3$. Otherwise the tower discriminant formula and the power basis Vandermonde bound give

~~~math
           Y^{1/3}\ln Y < \ln|\Delta_E|^{1/k}\le \ln D+2H_\alpha .
~~~

Thus (4) holds in both cases. As $Y\ge2/\tau$, (4) gives $\ln D\ge (2^{1/3}-o(1))Z\ln Z$. Together with $C\le 2\tau J/D$ this proves (2), even bounding the entire count at the points of strict excess.

## An exact comparison of moment growth

For positive integers $j$ let

~~~math
   a_j=\int_0^T C(\tau)\frac{d\tau}{\tau^{j+1}},\qquad
   p_j=\int_0^T P(\tau)\frac{d\tau}{\tau^{j+1}} .
~~~

These are limits of the [finite inverse moments](inverse-moments-of-the-ordered-coset-exceptions.md#a-series-determined-by-cyclic-groups) over all orders and over prime orders, by the same domination. They are positive by the degree-ten example. Then

~~~math
   \boxed{\begin{aligned}
       2p_j\le a_j &\ll (j\ln(2j))^6 p_j,
       \\ \limsup_{j\to\infty}\left(\frac{\ln j}{j}\right)^3
                          (a_j-2p_j)^{1/j} &\le 6e^{-3}.
   \end{aligned}}                                                     \tag{5}
~~~

To see the first estimate split the integral according as $P(\tau)$ is at least $e^{-20j\ln j}$ or smaller. On the first region use (3). On the second it gives $C(\tau)\ll e^{-5j\ln j}\sqrt{P(\tau)}$, since $(1+v)^6 e^{-v/4}$ is bounded. The contribution is at most a constant times

~~~math
            e^{-5j\ln j}\sqrt{T p_{2j+1}}=o(1)
~~~

by Cauchy–Schwarz and the [upper moment bound (1)](inverse-moments-of-the-ordered-coset-exceptions.md#a-series-determined-by-cyclic-groups). Meanwhile $`p_j`$ grows at least exponentially by positivity on a fixed interval below one. The second estimate follows by the [gamma integral calculation](inverse-moments-of-the-ordered-coset-exceptions.md#the-quantitative-upper-bound) with $2^{1/3}$ replacing one in the exponent. The resulting constant is divided by $(2^{1/3})^3=2$.

## The exact leading constant

There is a useful converse to that gamma integral bound. Define

~~~math
      \Lambda=\liminf_{\deg\alpha\to\infty}
         H_\alpha\left(\frac{\ln d_\alpha}{\ln\ln d_\alpha}\right)^3
~~~

over nontorsion algebraic units. Then

~~~math
   \boxed{\displaystyle
      \limsup_{j\to\infty}\left(\frac{\ln j}{j}\right)^3 a_j^{1/j}
       =\limsup_{j\to\infty}\left(\frac{\ln j}{j}\right)^3 p_j^{1/j}
       =\frac{27}{e^3\Lambda},}                                     \tag{6}
~~~

taking the last quantity as zero at $\Lambda=\infty$.

By (5) it suffices to use $`p_j`$. For each fixed $`0<B<\Lambda`$, any unit with $`H_\alpha<\tau`$ for small $\tau$ has $`\ln d_\alpha\ge(1-o(1))Z_B\ln Z_B`$ with $`Z_B=(B/\tau)^{1/3}`$. Indeed degrees tend uniformly to infinity by finiteness at bounded degree and measure, and $`\ln d_\alpha/\ln\ln d_\alpha\ge Z_B`$. Thus $`P(\tau)\le\exp(-(1-o(1))Z_B\ln Z_B)`$. The same gamma integral with $B$ in place of $9/4$ gives the upper constant $27/(e^3B)$. Increase $B$ to $\Lambda$.

For finite $\Lambda$ take units approaching this lower limit, set $`d=d_\alpha`$, $`H=H_\alpha`$ and $j=\lfloor(\ln d)/3\rfloor$. Then $H\to0$. Integrating the one contribution $2(\tau-H)/d$ on $H(1+1/j)\le\tau\le H(1+2/j)$ yields

~~~math
                        p_j\gg H^{1-j}/(d j^2).
~~~

We have $d^{1/j}\to e^3$, $H^{1/j}\to1$ and $H\sim\Lambda(\ln j/(3j))^3$. This proves the lower bound.

In particular any subsequence with scaled moment root strictly above $6e^{-3}$ by a fixed amount has $`a_j/(2p_j)\to1`$ at exponential speed along that subsequence. The comparison (5) works also far below that scale. It does not give an exponential bound on $`p_j`$, which remains the missing estimate.
