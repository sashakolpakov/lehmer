# An Abel sum at one multiplier and a Tauberian bound on missing orders

## A finite test in one prime cycle

For $N\ge3$ take any prime $p$ of bit length $N^2$ and a multiplier $x$ with $\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2$. For $1\le k\le N$ put

~~~math
    W_k=\Pr\big((T-x)^k\mid f-g\bmod p\big),\qquad
         u_k=-\ln W_k,\qquad U=W_1,\quad u=u_1,\quad t=u/N.
~~~

Here $f,g$ are independent fair binary polynomials of length $kN$, starting at degree zero. All $N$ probabilities use the same $p,x$. For $0<a\le1$ let

~~~math
  \begin{aligned}
       I_k(a)&=\mathbf1\{|u_k/u-k^2|\le 2^{-\lceil k^a\rceil}\},
       \\ B_a&=t\sum_{k=1}^N k e^{-k\sqrt t} I_k(a).
  \end{aligned}                                                       \tag{1}
~~~

Every indicator can be tested by raising rational probabilities to integer powers. In particular the test at $a=1$ compares $W_k^{2^k}$ to $U^{k^2 2^k+1}$ and $U^{k^2 2^k-1}$.

**Theorem.** Uniform exponential growth of ordinary binary subset sums is equivalent to an absolute bound

~~~math
                          \boxed{B_1\le1-\delta}
                               \quad\text{for some }\delta>0          \tag{2}
~~~

on the finite inputs above. Under failure the maximum of $B_1$ tends to one as $N\to\infty$. In fact for each fixed $R>0$ there are inputs at every sufficiently large $N$ with arbitrarily small prescribed upper bound on $t$ and

~~~math
                      I_k(1)=1\qquad (1\le k\le R/\sqrt t).          \tag{3}
~~~

The length threshold may depend on $R$ and the upper bound. Thus one may replace $B_1$ by any fixed $B_a$ in (2).

There is an additional pointwise implication, independent of the existence of a gap. Fix $0<a<b\le1$ and $R>0$. For all sufficiently large $k$ with $k\le\min(N,R/\sqrt t)$,

~~~math
 \boxed{\displaystyle
          I_k(b)=1\quad\Longrightarrow\quad
          I_s(a)=1\quad(1\le s\le c_{a,b} k).}                       \tag{4}
~~~

In particular along **any** sequence of inputs with $B_b\to1$, for every $R>0$ eventually all the orders through $R/\sqrt t$ pass the test at precision $a$. A direct comparison of nonnegative sums alone would allow isolated missing orders.

One consequence is that to prove (2) it would suffice to find fixed $0<a<1$ and $R>0$ such that at every sufficiently small $t$ in this experiment **at least one** order $s\le\min(N,R/\sqrt t)$ satisfies

~~~math
                    |u_s/u-s^2|>2^{-\lceil s^a\rceil}.
~~~

The existence of such an order is open. All the assertions concern finite probabilities with no averaging over different multipliers at different orders.

## Why the Abel sum can approach one

The normalization comes from the geometric series,

~~~math
     B_a\le t\sum_{k\ge1} k e^{-k\sqrt t}
          =\left(\frac{\sqrt t}{2\sinh(\sqrt t/2)}\right)^2<1.        \tag{5}
~~~

Under uniform growth $t$ is bounded below. Indeed by the [quadratic bound (1)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) a sequence with $t\to0$ would give nontorsion units of positive log measure $O(t)$, contrary to the [ordinary growth criterion](the-number-of-ordinary-collisions-needed-for-convergence.md#why-one-fewer-collision-would-suffice). This proves (2).

Suppose growth fails. Choose a monic irreducible nontorsion unit polynomial $P$ of arbitrarily small positive log measure $H$. Let $B_j(l;P)$ be the negative log collision probability modulo $P^j$ over the integers, and $b_j=\lim_{l\to\infty} B_j(l;P)/l$. Put $K=\lceil 2R/\sqrt H\rceil$. By the [uniform error at small total log measure (1)](a-uniform-collision-error-at-small-total-log-measure.md#statement) there is $D_H\to\infty$ as $H\to0$ for which

~~~math
       1-\exp(-D_H/\sqrt H)\le \frac{b_j}{jH}\le1
                                \qquad(1\le j\le K).
~~~

Indeed $jH\le (2R+1)\sqrt H$, and the improvement in the numerator of the error exponent is uniform for all such total measures. Therefore

~~~math
       \max_{j\le K}|j b_j/b_1-j^2|
                     \le 2K^2 e^{-D_H/\sqrt H}<2^{-K-2}
~~~

for small enough $H$ at fixed $R$.

Fix this $P,K$ before letting $N$ tend to infinity. At a positive proportion of $N^2$-bit primes there is a root $x$ of $P$ in the required order interval, by the [degree-one prime argument](recovering-the-collision-radius-at-the-full-prime-width.md) applied to a square root of a root of $P$, since $2H<1$. For all sufficiently large $N$ every such root gives the exact integer collisions at every $j\le K$. Indeed divisibility by $P^j$ implies the modular divisibility. Otherwise one of the first $j$ Taylor coefficients of a difference is nonzero at the algebraic root. Its norm is a nonzero integer of log absolute value $O_{P,K}(N+\ln N)$, by the coefficient sum bound $(KN+1)^K$ and the product of the external root moduli. A modular collision would make this norm divisible by $p$, which is too large. This holds simultaneously for all differences.

Consequently $t\to b_1>H/2$ and $u_j/u\to j b_j/b_1$ on these inputs. For large $N$ all the indicators through $K$ equal one and $R/\sqrt t\le K$. Taking $H$ as small as needed proves (3). The contribution through $R/\sqrt t$ tends, as $t$ decreases to zero, to

~~~math
                    \int_0^R y e^{-y}\,dy=1-(1+R)e^{-R}.
~~~

Take $R$ large, then $H$ small and finally $N$ large to prove the assertion on maxima. This uses a finite panel of orders at each $P$, so no uniform speed of convergence of the individual rates is required.

## An estimate with a movable exponent

Fix $0<\gamma<1$, initially with $a<\gamma<b$. Write $t_s=u_s/(sN)$ and $L_s=\ln(1/t_s)$. Assume $k$ is large, $t\le R^2/k^2$ and $1\le s\le k$. By the [preliminary power bound (6)](ordinary-constraints-from-all-the-intermediate-collision-orders.md#applying-the-signed-estimate-to-a-block-of-order-s),

~~~math
                       u_s\ll s^2u,\qquad t_s\ll st\ll R^2/k.
~~~

We use the same two polynomials as in that proof with different thresholds. For clarity, here are all the estimates needed. Constants may depend on $\gamma$. For each $s$ there are monic integer unit polynomials $B_s\mid A_s$, both divisible by $(T-x)^s$ modulo $p$, of degrees $d_s$ and $d_s+l_s$ respectively, satisfying

~~~math
 \begin{aligned}
   (d_s+l_s)L_s&\ll u_s,\qquad F_{A_s}(sN),F_{B_s}(sN)\ll u_s,
   \\ F_{A_s}(sN)-F_{B_s}(sN)&\le \tfrac\gamma2 L_s l_s
                                   +O((d_s+l_s)t_s),
   \\ F_{B_s}(sN)&\le u_s-(\kappa-0.001)d_s+
       O\big(l_s+(d_s+l_s)t_s+sN e^{-c/t_s^\gamma}\big),
       \qquad \kappa=\tfrac12\ln\pi .
 \end{aligned}                                                        \tag{6}
~~~

Here $F$ denotes the log covolume of the fitting coefficient shifts.

Use the [varying Gaussian proof](a-varying-gaussian-weight-for-the-error-at-the-square.md#the-lattice-at-each-width) with ordinary reading now the first $s$ Taylor coefficients in width $sN$. Set

~~~math
          \lambda=t_s^{1-\gamma},\quad \tau=t_s^\gamma,\quad
          J=\gamma L_s,\quad v=-J/2+C_0 .
~~~

The initial width $m$ is $O(u_s/\lambda)=O(sN\tau)$. The degree $d$ of the early polynomial satisfies $d L_s\ll u_s$ since $m/d\ge1/(2\lambda)$ and its shift volume in width $m$ has logarithm at most $48u_s$ and at least $(d/2)\ln\lfloor m/d\rfloor$. The restricted log determinants and sum of increments in (4)–(5) there are therefore $O(u_s)$, within the $O(sN\tau)$ budget. All saturation indices are powers of $p$ smaller than $p$, as in the preliminary power argument, since $sN\le N^2$ and $t_s=o(1)$. Thus the normalized integral estimate and slice bound (12) there cost $O(sN e^{-c/\tau})$ in the log.

Take the last simultaneous tie for $v,3$. The final volumes are $O(u_s)$, so the extension by at most $3(d_s+l_s)$ sites costs $O((d_s+l_s)t_s)$ by concavity. The difference inequality in (6) follows by testing the upper minimizer at $v$. For the last line of (6) one can use the [two-threshold comparison](a-varying-gaussian-weight-for-the-error-at-the-square.md#controlling-the-loss-between-the-two-thresholds) with the entire rank-$`l_s`$ difference charged at $O(l_s)$, using just the upper threshold $3$ for its dual Gaussian. This proves (6) without a factor depending on $L_s$ in that charge.

## Propagating a near equality

Choose a fixed integer $q_0\ge100$ large enough that for $q\ge q_0$,

~~~math
          \theta(q)=\frac{\lfloor q(1-\gamma)/2\rfloor}{q}
                    \in[(1-\gamma)/4,(1-\gamma)/2].
~~~

For any decomposition $k=\sum_s q_s s$ into one or two distinct sizes with $q_s\ge q_0$ on the used sizes, put $p_s=q_s s/k$ and $i_s=q_s\theta(q_s)$. We claim

~~~math
 \frac{u_k}{k^2}
    \le \sum_s p_s\frac{u_s-c_\gamma(d_s+L_s l_s)}{s^2}
                           +O_{R,\gamma}(u e^{-c_{R,\gamma} k^\gamma}).
                                                                        \tag{7}
~~~

Indeed take $\prod_s A_s^{i_s} B_s^{q_s-i_s}$ in the [mixed width calculation (9)](ordinary-constraints-from-all-the-intermediate-collision-orders.md#combining-different-short-lengths). It vanishes to the required order. Write $\theta_s=i_s/q_s$. The volume bounds in (6) permit that calculation at each $t_s$. After division by $k^2$ the contribution for size $s$, within the factor $p_s/s^2$, is at most

~~~math
 \begin{aligned}
    F_{B_s}(sN)&+\theta_s(F_{A_s}(sN)-F_{B_s}(sN))
       +\left(\tfrac12+\tfrac{s}{k}\ln2\right)(d_s+\theta_s l_s)
      \\ &-\tfrac12\theta_s(1-\theta_s)l_s(L_s-O_\gamma(1))
                                +O_\gamma(st(d_s+l_s)).
 \end{aligned}
~~~

The negative term is the separation of the two optimizing densities at cap $sN$. The last term allows the mass discrepancy, since the mean potential correction and log measure divided by $s$ are $O_\gamma(t_s/s)=O_\gamma(t)$. By (6) the coefficient of $L_s l_s$ is at most $-\theta_s(1-\theta_s-\gamma)/2$, bounded strictly below zero. The coefficient of $d_s$ is at most $-\kappa+0.001+1/2+(\ln2)/q_0+o(1)<-0.05$. All $O_\gamma(l_s)$ costs are absorbed for large $k$. The relative error after division by $s^2u$ is at most

~~~math
           C_\gamma(st)^{-1}\exp(-c_\gamma/(st)^\gamma)
                             \ll_{R,\gamma}e^{-c_{R,\gamma} k^\gamma},
~~~

using $st\le R^2/k$ and monotonicity near zero. This proves (7).

Assume $I_k(b)=1$ and let $\epsilon_k=\exp(-c_{R,\gamma} k^\gamma)$, decreasing the constant in the exponent as needed. Then $u_k/k^2\ge u(1-O(\epsilon_k))$. Use $q_1=k$ in (7). This gives

~~~math
                 d_1+L_1 l_1\ll u\epsilon_k .
~~~

Inserting in (6) and using the power trial $B_1^s$ as in the preliminary bound gives

~~~math
          u_s/s^2\le F_{B_1}(N)+d_1/2+d_1\ln2/s
                                  \le u(1+O(\epsilon_k)).
~~~

For $2\le s\le k/(2q_0)$ take $q_s=\lfloor k/(2s)\rfloor$ and $q_1=k-sq_s$. Both multiplicities qualify and $p_s\ge0.49$. Using (7) again yields

~~~math
 \boxed{\displaystyle
   |u_s/s^2-u|+\frac{d_s+L_s l_s}{s^2}
                    \ll_{R,\gamma}u\exp(-c_{R,\gamma} k^\gamma).}    \tag{8}
~~~

Since $\gamma>a$, even after multiplying by $s^2/u$ this error is less than $2^{-\lceil s^a\rceil}$ for large $k$. This proves (4). Also $d_1\ge1$, so such a hit forces $u\gg\exp(c_{R,\gamma} k^\gamma)$.

**No loss of precision for $b<1$.** For $0<b<1$ choose instead $b<\gamma<1$ in (6)–(7). The same deduction gives (8) with the exponential replaced by

~~~math
             k^{-2}2^{-\lceil k^b\rceil}+\exp(-c_{R,\gamma} k^\gamma)
~~~

because the first term now bounds the initial relative deficit. For $s\le k/(2q_0)$ the difference $k^b-s^b$ tends to infinity uniformly. Thus (4) holds even for $a=b<1$ with a constant depending only on $b$. Taking $\gamma$ strictly between $a$ and $b$ in the first proof and between $b$ and one here specifies all choices.

## From the Abel sum back to every order in an interval

Suppose $B_b\to1$. Then $t\to0$ by (5). Extend the indicators by zero beyond $N$. For every fixed $0<C<D$ the total weight in $[C/\sqrt t,D/\sqrt t]$ tends to $`\int_C^D y e^{-y}\,dy>0`$. The weight on failed tests in this interval tends to zero. In particular, some $k$ there passes, and $k\le N$. For a prescribed $R$ take $C>R/c_{a,b}$ and $D=2C$. Apply (4) with $D$ as its upper scale. This gives every order through $R/\sqrt t$ as asserted, even at the same precision when $b<1$.

Conversely $t\to0$ and eventual success through $R/\sqrt t$ at the same precision for each $R$ imply $B_b\to1$ by the truncated integral following (3). Thus for every $0<b<1$ the Abel limit one and the absence of even a single missing order on each fixed scaled interval are equivalent along the original sequence. At $b=1$ the reverse deduction from the Abel limit here uses any strictly smaller exponent.
