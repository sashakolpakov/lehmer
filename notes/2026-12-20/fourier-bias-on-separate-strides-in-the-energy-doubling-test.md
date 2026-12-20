# Fourier bias on separate strides in the energy doubling test

We give an upper bound for the doubling ratio in terms of the squared Fourier coefficients of **any** probability law on the frequency group. Different progressions of powers can use their own laws. The error is uniform even when the number of progressions grows.

## The estimates

Take any $n$ labels $y_i$ in an odd prime cycle of order $p$. Use the [energy polynomial](a-circle-of-zeros-from-two-values-of-the-energy-polynomial.md#two-tests-in-the-prime-cycle) $Z(r)=\sum_l E_l r^{2l}$, including $E_0=1$. Thus $E_l$ counts ordered quadruples of $l$-sets for which each set admits a balanced zero signing of its labels, and the first two indicators add to the same integer vector as the last two. Put

~~~math
      r=j/n,\qquad m=\frac{\ln Z(r)}j,\qquad
      R=\frac1j\log_2\frac{Z(2r)}{Z(r)},\qquad
      \epsilon_j=r+\frac{\ln(1+j)}j .
~~~

Take positive integers $j\to\infty$ with $r\to0$. Write $e_p(u)=\exp(2\pi\mathrm i u/p)$. For any probability law $\nu$ on the prime cycle let

~~~math
    b_i=\left|\mathbb E_{\xi\sim\nu}e_p(y_i\xi)\right|,
       \qquad L=\ln p-\mathsf H(\nu),
       \qquad Q=\frac1n\sum_i b_i^2 ,
~~~

where entropy uses natural logs. We allow arbitrary disjoint blocks of sites $I$ and a separate law $\nu_I$ on each block. In this case take $b_i$ from the law belonging to its block and $L=\sum_I(\ln p-\mathsf H(\nu_I))$. Omitted sites have $b_i=0$.

**Theorem.** Uniformly in the labels, blocks and laws,

~~~math
     \boxed{\displaystyle
            2Q\le L/j+\tfrac12 m+O(\epsilon_j).}                    \tag{1}
~~~

This is the second moment case of [the higher signing moment estimate (6)](from-the-number-of-splits-to-higher-signing-moments.md#separate-strides-at-the-original-prime). Below we give the weighted first moment used there and derive (1) directly from the underlying split count. Combining it with an upper bound for the same Fourier integral yields a [two-sided restriction on counts of frequencies](#a-necessary-range-of-frequencies).

For every $a\ge\ln2$, convexity of $\ln Z(re^s)$ between zero and $a$ and the elementary bound $\ln Z(re^a)\le4je^a$ give

~~~math
                        R\le\frac{4e^a-m}{a}.                        \tag{2}
~~~

In particular the following condition suffices for $Z(2r)\le1024^j Z(r)$ eventually in the indicated limit,

~~~math
                          2Q-L/j\ge 0.42 .                           \tag{3}
~~~

Indeed a failure would give $m<10(1-\ln(5/2))<0.838$ by (2) at $a=\ln(5/2)$, whereas (1) and (3) give $m\ge0.84-o(1)$.

At the [single integer radius](one-integer-radius-and-bounds-on-both-sides-of-the-doubling-test.md#one-radius-per-input), any sequence reaching $R\ge32/3-o(1)$ must satisfy

~~~math
                        2Q-L/j\le 0.103+o(1).                       \tag{4}
~~~

In fact (2) at $a=\ln(8/3)$ implies $m\le(32/3)(1-\ln(8/3))+o(1)<0.205$ eventually. The numerical bounds follow from the first ten terms of $\ln v=2\sum_{k\ge0}((v-1)/(v+1))^{2k+1}/(2k+1)$ for $v=5/2,8/3$.

If $R\to4e$ at any sequence of sparse radii, (2) at $a=1$ gives $m\to0$. Thus

~~~math
                           2Q\le L/j+o(1).                          \tag{5}
~~~

## Counting pairs of frequencies on progressions

For powers $y_i=x^i$ take disjoint progressions of exponents with initial sites $u_I$, strides $v_I$ and lengths $k_I$. In each progression choose a nonempty frequency set $\Omega_I$. We may use

~~~math
 \begin{aligned}
    L &= \sum_I\ln(p/|\Omega_I|),
       \\ Q &= \frac1n\sum_I\frac1{|\Omega_I|^2}
       \sum_{\xi,\xi'\in\Omega_I}
       \sum_{a=0}^{k_I-1}\cos\big(2\pi(\xi-\xi')x^{a v_I}/p\big).
 \end{aligned}                                                       \tag{6}
~~~

Indeed use the uniform law on $x^{-u_I}\Omega_I$ for block $I$ and expand its squared Fourier coefficients. The starting points disappear. In particular, if the progressions cover the interval and for every $I,a$ all phases $e_p(\xi x^{av_I})$ with $\xi\in\Omega_I$ lie in an arc of length $\pi/3$, then $Q\ge3/4$ by projection onto the arc bisector. The arcs may have different centers. The test in (3) now needs only $\sum_I\ln(p/|\Omega_I|)\le1.08j$.

## Weighted polynomials and a single balance constraint

For a nonnegative vector $u=(u_i)$ write $u^V=\prod_{i\in V}u_i$. Use

~~~math
         F(u)=\sum_V T(V)u^V,\qquad
         G(u)=\sum_{V:T(V)>0}u^V ,
~~~

where $T(V)$ counts balanced zero signings on $V$. Our first observation is a lower bound for all profiles $0\le t_i\le C$ with $C$ fixed,

~~~math
            \ln F(rt)\ge 2r\sum_i t_i b_i-L-O_C(j\epsilon_j).
                                                                         \tag{7}
~~~

For each block let $\xi_I$ be an independent uniform frequency, and let $\omega$ be one independent uniform angle in $[-\pi,\pi]$. Choose phases $\psi_i$ making $\mathbb E_{\nu_I}e_p(\xi_I y_i)e^{-\mathrm i\psi_i}=b_i$ at every position in its block. Include any omitted sites as one further block with uniform law, setting $t_i=0$ there. This restriction does not weaken the conclusion by monotonicity of $F$. Consider

~~~math
     \mathbb E\prod_{I}\prod_{i\in I}
         \left(1+2rt_i\Re\left(
            e_p(\xi_I y_i)e^{\mathrm i(\omega-\psi_i)}\right)\right).
~~~

In the expansion the frequency integrals require separate zero sums in the blocks, and the single angle requires overall balance. All surviving terms therefore give valid signed returns in the original list. Removing the phases can only increase the integral, so it is at most $F(rt)$.

The factors are positive for small $r$. Change the frequency laws to $\nu_I$ and restrict $\omega$ to $[-1/j,1/j]$ uniformly. Relative entropy against the original law is $L+\ln(\pi j)$. By Jensen the log integral is at least the new expectation of the log product minus this cost. The linear term in the log expansion has expectation $2r\sum t_i b_i+O_C(1/j)$ and the total quadratic error is $O_C(nr^2)$. This proves (7). Having a single angle is why even a partition into singleton blocks costs only one logarithmic error.

The same proof permits overlapping systems of linear restrictions. For example, take label vectors $w_i\in\mathbb F_p^b$ and a linear functional carrying $w_i$ to $y_i$ for each $i$. Use one law $\nu$ on $\mathbb F_p^b$, with $L=b\ln p-\mathsf H(\nu)$ and $b_i=|\mathbb E_\nu e_p(\xi\cdot w_i)|$. The new integral imposes the vector sum zero, which still implies zero for the original list. All bounds continue to hold.

## The second signing moment

Put $F_2(r)=\sum_V T(V)^2r^{|V|}$. The [unequal split estimate (3)](from-the-number-of-splits-to-higher-signing-moments.md#allowing-unequal-parts-in-a-split) and [agreement bound (4)](from-the-number-of-splits-to-higher-signing-moments.md#a-recursion-tending-to-order-three) give

~~~math
                  F_2(r)\le(1+(16j+1)^3) Z(r).                     \tag{8}
~~~

Indeed fix one signing of a successful set $V$. Its agreement set with a second signing determines that signing. Half the sum and half the difference give balanced signings on the agreement set and its complement in $V$, since doubling is injective. Thus $T(V)$ is bounded by the number of successful splits of $V$ allowing unequal sizes. The cited estimate controls the weighted sum of the squares of those counts and uses only orthogonality, Hölder and the elementary tail bound.

For $t_i=2b_i$ apply Cauchy–Schwarz to the defining series for $F$,

~~~math
                 F(rt)^2\le F_2(r)\prod_i(1+rt_i^2).
~~~

Taking logs and using (7) and (8) gives

~~~math
          8jQ-2L\le\ln Z(r)+4jQ+O(j\epsilon_j).                     \tag{9}
~~~

This proves (1). The proof of (8) is independent of the application of (7) to higher moments.

## A necessary range of frequencies

The converse use of the Fourier integral restricts **which** frequencies could support a large doubling ratio. For the full list put

~~~math
       U(\xi)=\frac1n\sum_i\cos(2\pi \xi y_i/p).
~~~

Partition $[-1,1]$ into $2j$ intervals of length $1/j$ with a fixed convention at shared endpoints. For any fixed $10\le q\le4e$, suppose $R\ge q-o(1)$. Then at least one interval of right endpoint $\alpha$ has a nonempty preimage $\Omega$ under $U$ satisfying

~~~math
 \boxed{\begin{aligned}
     \ell&=\frac1j\ln\frac p{|\Omega|},
     \\ 2\alpha^2-o(1)
         &\le\ell+\tfrac12 m\le q\alpha-\tfrac q2\ln(q/4)+o(1).
 \end{aligned}}                                                       \tag{10}
~~~

Indeed put $a=\ln(q/4)$ and $s=e^a r$. We have

~~~math
        Z(s)\le G(2s)^2\le F(2s)^2
                \le\left(\frac1p\sum_\xi \exp(4nsU(\xi))\right)^2,
~~~

where the scalar arguments denote constant profiles. The first inequality uses $E_l\le4^l g_l^2$. For the last one drop balance and bound the positive factors $1+4s\cos(2\pi\xi y_i/p)$ by exponentials. On the other hand convexity gives $\ln Z(s)\ge j(m+aR)$. Pick the largest contribution to the exponential sum among the intervals. Since $4ns=qj$ and the log number of intervals is $o(j)$, this gives the right side of (10). In particular $\alpha>0$ eventually. For the uniform law on $\Omega$, Cauchy–Schwarz yields $Q\ge(\alpha-1/j)^2$ eventually, since the average real part is at least $\alpha-1/j$. Now (1) proves (10).

In particular $R>10$ forces $\alpha>0.51$ eventually. For $R\ge32/3-o(1)$ it forces $\alpha>0.546$. These follow by substitution in (10), since $q\alpha-2\alpha^2$ increases on $[0,1]$. At $q=4e$, solving the quadratic gives $\alpha\ge e-\sqrt{e^2-e}-o(1)$.

Thus there is a sufficient test using only the cardinalities of the intervals above. For each nonempty interval ending at $\alpha>0.51$, it suffices to have **either**

~~~math
     \frac1j\ln\frac p{|\Omega|}>10\alpha-4.58
       \qquad\text{or}\qquad
     \frac1j\ln\frac p{|\Omega|}<2\alpha^2-0.42 .              \tag{11}
~~~

Indeed the second alternative contradicts (10) because $R>10$ would give $m<0.838$. The first contradicts (10) by $5\ln(5/2)>4.58$ and $m\ge0$. The choice in (11) can depend on the interval. The bounds (1)–(11) require no information about the log measure of any lift. At the selected radius the existence of a frequency law meeting (3), or exclusion of the interval in (10), remains open in general.
