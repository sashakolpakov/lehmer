# Hecke averages of the unrestricted score series

Weight-two Hecke averaging acts monotonically on the logarithms of the actual Graeffe minima. At every Fourier index its limit is the infimum of the log measures times the corresponding Eisenstein coefficient. The contribution from a fixed polynomial of degree $D$ and log measure $H$ admits an upper bound with the factor $2\sqrt p/(p+1)$ at each averaging step. A bound of order $o((\log k)^3/k^4)$ for the decrease at the first coefficient after $k$ steps would already give a positive infimum.

## The coefficients of the Hecke difference

Let $P$ run over monic minimal polynomials of nontorsion algebraic units. Let $P^{[j]}$ have the $j$th powers of the roots, counted with multiplicity, and let $L$ sum the absolute values of the coefficients. Set

~~~math
 g_j=\log\min_P 2^{\deg P}L(P^{[j]}),\qquad h=\inf_P \log M(P).
~~~

Here $M$ denotes Mahler measure. Given any competitor of degree $D$ and log measure $H$, the coefficient and measure inequalities give $jh+2\log2\le g_j\le jH+2D\log2$. In particular $g_j/j\to h$. If $d_j$ is the least degree achieving the minimum at $j$, the product of $P^{[j]}(\zeta X)$ over the $p$th roots of unity shows $p g_j-g_{pj}\ge(p-1)d_j\log2$. [Score bounds and the product identity](../2026-12-15/a-fricke-transformation-error-for-the-logarithms-of-the-graeffe-minima.md#the-modular-form-and-the-sign-of-the-error)

Fix a prime $\ell$. Form the two Lambert series, written without constant terms,

~~~math
 F(q)=\sum_{\ell\nmid j}g_j\frac{q^j}{1-q^j},\qquad
 E(q)=\sum_{\ell\nmid j}j\frac{q^j}{1-q^j}.
~~~

Adding $(\ell-1)/24$ to $E$ gives the weight-two Eisenstein series $(\ell E_2(\ell z)-E_2(z))/24$ with $q=e^{2\pi i z}$. Write $A_n=[q^n]F$ and $e_n=[q^n]E=\sigma_1(s)$, where $s=n/\ell^{v_\ell(n)}$ and $\sigma_1$ sums the divisors. At a prime $p\ne\ell$, use the weight-two Hecke action $[q^n]T_p F=A_{pn}+p A_{n/p}$, where a nonintegral index contributes zero. Write $s=p^k m$ with $p\nmid m$. Then

~~~math
 B_p(n):=[q^n]((p+1)F-T_p F)
   =\sum_{d\mid m}(p g_{p^k d}-g_{p^{k+1}d})
   \ \ge\ (p-1)\log2\sum_{d\mid m} d_{p^k d}.                    \tag{1}
~~~

Indeed $A_n=\sum_{d\mid m}\sum_{a=0}^k g_{p^a d}$. In the Hecke difference every inner term below $k$ cancels. In particular every positive-index coefficient of this difference is strictly positive. [Ribet and Stein, Hecke action in higher level](https://www.wstein.org/books/ribet-stein/main.pdf#page=77)

## Uniform contraction for every sequence of good primes

For good primes $p_1,\ldots,p_t$, with repetitions allowed, let $V_t=\prod_{i=1}^t T_{p_i}/(p_i+1)$. For every competitor as above,

~~~math
 h\ \le\ \frac{[q^n]V_t F}{e_n}
 \ \le\ H+\frac{2D\log2}{\sqrt{s}}
            \prod_{i=1}^t\frac{2\sqrt{p_i}}{p_i+1}.                  \tag{2}
~~~

To prove this, first divide $A_n=\sum_{d\mid s}g_d$ by $e_n$. Pairing each divisor of $s$ with its complementary divisor gives $e_n\ge\sqrt{s}\,\tau(s)$, where $\tau$ counts divisors. Thus (2) holds for $t=0$. Since $T_p E=(p+1)E$ on positive coefficients, dividing each coefficient by $e_n$ turns $T_p/(p+1)$ into a weighted average over $pn$ and $n/p$. The upward weight equals

~~~math
 u=\frac{e_{pn}}{(p+1)e_n}
   =\frac{\sigma_1(p^{k+1})}{(p+1)\sigma_1(p^k)}
   \ \ge\ \frac{p}{p+1}.
~~~

At $k=0$ this weight is one. The average therefore sends $s^{-1/2}$ to at most $s^{-1/2}(u/\sqrt p+(1-u)\sqrt p)\le s^{-1/2}2\sqrt p/(p+1)$. Positivity and iteration give (2). By (1), appending a prime on the right decreases the coefficients of $V_t F$. Each displayed factor is at most $2\sqrt2/3<1$. Taking an arbitrary fixed competitor and then the infimum of $H$ proves that the decreasing limit is $h e_n$ on every infinite word of good primes. If degree $D$ attains the infimum, (2) gives exponential convergence with that degree in the prefactor.

For a fixed good prime $p$, let $v_k=[q](T_p/(p+1))^k F$ and $\delta_k=v_k-v_{k+1}$. Then $\delta_k\ge0$, and $v_k-h=\sum_{j\ge k}\delta_j$. The coefficient $v_k$ averages $A_{p^a}/e_{p^a}$ over $0\le a\le k$. Each of these is itself a weighted average of $g_d/d$ at $d\le p^k$. The established degree estimate gives $g_d/d\ge(\log\log d/\log d)^3/4$ for $d\ge100000$. The finitely many earlier slopes are positive. Hence $v_k\gg_p(\log k/k)^3$ as $k\to\infty$. If $\delta_k=o((\log k)^3/k^4)$, summation gives $v_k-h=o((\log k/k)^3)$ and forces $h>0$. Establishing that decay for the unrestricted minima remains open. [Degree estimate for the slopes](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

## A boundary derivative and a fixed cap on the decrease

The series $J(z)=\sum_{k\ge0}\delta_k z^k$ satisfies $J(1)=g_1-h$. If a degree $D$ attains the infimum, (2) gives $\delta_k\le2D\log2\,(2\sqrt p/(p+1))^k$. Thus its radius is at least $(p+1)/(2\sqrt p)>1$. If $h=0$, then

~~~math
 \sum_{k\ge5}\frac{k^3\delta_k}{(\log k)^4}=+\infty,
 \qquad \lim_{z\uparrow1}J'''(z)=+\infty.                         \tag{3}
~~~

Indeed $w_k=k^3/(\log k)^4$ increases for $k\ge5$, with $w_k-w_{k-1}\sim3k^2/(\log k)^4$. Summing the nonnegative terms in either order gives $\sum_{k\ge5}w_k\delta_k=w_5(v_5-h)+\sum_{k\ge6}(w_k-w_{k-1})(v_k-h)$. For $h=0$ the latter sum dominates a constant multiple of $\sum_{k\ge6}1/(k\log k)$. Positivity then gives the derivative assertion. In particular finiteness of the log-weighted sum already forces a positive infimum.

There is also an explicit coefficient threshold. With $\mu=(p-1)/(p+1)$, one has

~~~math
 h=0\quad\Longrightarrow\quad
 \limsup_{k\to\infty}\frac{k^4\delta_k}{(\log k)^3}
 \ \ge\ \frac{3}{4(\mu\log p)^3}.                                  \tag{4}
~~~

For the proof, view the averages defining $v_k$ as a walk on the exponent $a$ of $p$, starting at zero. The expected increment at $a$ is $2u-1=\mu+2/((p+1)\sigma_1(p^a))$. By the one-step contraction above, the expected value of $p^{-a/2}$ after $j$ steps is at most $(2\sqrt p/(p+1))^j$. Consequently the expected sum of the nonnegative drift corrections over all times is finite. Subtracting the conditional means of the increments leaves a martingale with second moment $O(k)$ after $k$ steps, by orthogonality of the bounded differences. The exponent after $k$ steps divided by $k$ therefore converges in probability to $\mu$.

Given $\varepsilon>0$, all divisors contributing at that exponent are at most $p^{(\mu+\varepsilon)k}$ with probability tending to one. Applying the degree estimate to these divisors, using the eventual decrease of $(\log\log d)/\log d$ and then sending $\varepsilon$ to zero, gives $\liminf_{k\to\infty} k^3 v_k/(\log k)^3\ge 1/(4(\mu\log p)^3)$. If the limsup in (4) were smaller, summing its eventual upper bound against $\sum_{j\ge k}(\log j)^3/j^4\sim(\log k)^3/(3k^3)$ would contradict $v_k=\sum_{j\ge k}\delta_j$ when $h=0$. This proves (4).

## A numerical separation at the prime five

Now fix $\ell=31$ and $p=5$. Write $s=5^k m$ as above, and set $R(n)=B_5(n)/(4\tau(m)\log2)$. Let $\tau_0$ be the measure of $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$.

* If $h=\log\tau_0$, then $R(n)\le49/2$ for every $n$. Indeed $jh+2\log2\le g_j\le jh+20\log2$, so $5g_j-g_{5j}\le98\log2$.
* If $h<\log\tau_0$, then $R(n)\ge29$ for every sufficiently large $s$. To see this, the measure of every winner at $j$ is at most $\exp(g_j/j)$, which falls strictly below $\tau_0$ for all large $j$. The established census through degree 55 excludes such winners in those degrees. At least half the divisors $d\mid m$ satisfy $5^k d\ge5^k\sqrt{m}\ge\sqrt{s}$. Their terms in the lower bound (1) have degree at least 56. Each remaining degree is at least two. [Degree comparison and low-measure census](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

Consequently $R(n)\le25$ on any sequence with $n/31^{v_{31}(n)}\to\infty$ would certify optimality of the degree-ten benchmark. More generally, for any fixed distinct $p,\ell$, boundedness of $B_p(n)/\tau(m)$ on such a sequence forces attainment of $h$. If the infimum is unattained, $d_j\to\infty$ by finiteness of bounded-degree integer polynomials of bounded measure. The same pairing therefore makes $B_p(n)/\tau(m)$ diverge. Conversely an attaining competitor gives a uniform upper bound by $g_j\le jh+2D\log2$ and $g_{pj}\ge pjh$. No infinite sequence satisfying the numerical cap has been established.
