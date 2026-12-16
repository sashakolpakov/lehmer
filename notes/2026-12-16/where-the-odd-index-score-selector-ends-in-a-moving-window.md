# Where the odd-index score selector ends in a moving window

For the monic minimal polynomial $P$ of a nontorsion algebraic unit, set $d=\deg P$, $H_P=\ln M(P)$, and let $P^{[m]}$ raise all roots to the $m$th power, retaining multiplicities. Write $L(F)$ for the sum of the absolute coefficients. The unrestricted scores are $G_m=\min_P 2^d L(P^{[m]})$. Define
~~~math
 h=\inf_P H_P,\qquad
 T(\lambda)=\min_{H_P<\lambda}
                \frac{d\ln2}{\lambda-H_P}\quad (\lambda>h).
~~~
The minimum in $T$ is attained. Once one competitor is chosen, any improvement has bounded degree and measure, hence belongs to a finite coefficient box. Fix $\lambda\le\ln2$. Keep the odd indices $m$ for which $G_m\ge e^{\lambda m}$ and call their set $S_\lambda$. Let $M_\lambda$ be its first missing odd index. All odd $m\le T(\lambda)$ belong, by $L(P^{[m]})\ge e^{mH_P}$.

Suppose $\lambda\downarrow h$ and the infimum $h$ is unattained. In particular this applies if the positive-gap conjecture fails and $\lambda\downarrow0$. Then
~~~math
    M_\lambda\sim T(\lambda),\qquad
    |S_\lambda|\sim\tfrac12 T(\lambda),\qquad
    \#\{m\in S_\lambda:m>M_\lambda\}=o(T(\lambda)).                 \tag{1}
~~~
There is a uniform local conclusion. Fix $\epsilon>0$. In **every** interval of odd indices above $(1+\epsilon)T(\lambda)$ whose length tends to infinity, the proportion surviving tends to zero. The start may vary arbitrarily. Beyond $2T(\lambda)$ there are no survivors. The same statements hold along any family $\lambda>h$ with bounded $\lambda$, $T(\lambda)\to\infty$ and a choice of minimizer for $T$ whose degree tends to infinity. No odd index needs to be individually computed. [Earlier finite transition and level-two threshold](the-level-needed-for-global-weight-two-accuracy-after-a-first-drop.md#exact-error-on-the-original-prime-level-modular-curve)

## A uniform estimate for an individual polynomial

Let $f\in\mathbb Z[X]$ be fixed, nonconstant and strictly increasing with positive values on positive integers. For a sequence of minimal polynomials as above with $d\to\infty$ and $H_P/d\to0$, and **all** integer intervals $I\subset\{1,2,\ldots\}$ of length $W\to\infty$, one has
~~~math
  \frac1{W d}\sum_{j\in I}
      \left(\ln L(P^{[f(j)]})-f(j)H_P\right)\longrightarrow0.          \tag{2}
~~~
Every summand is nonnegative. There is no upper bound on the start of $I$ or on $f(j)H_P$. The degree of a powered root may drop. The polynomial and interval are free to vary together.

Write each reflected conjugate as $w_i=\rho_i e(\theta_i)$, where $e(t)=e^{2\pi it}$, choosing $w_i=\alpha_i$ for roots in the closed disk and $w_i=1/\bar\alpha_i$ for roots outside. Since the absolute logarithmic height is $H_P/d\to0$ and the degrees tend to infinity, Bilu's theorem gives weak convergence of the empirical angles to uniform measure. Indeed the conjugates converge to Haar measure on the circle and radial projection is continuous off zero. Thus the distribution of $\theta_i-\theta_l$ for all ordered pairs converges to Haar measure as well. [Bilu, *Limit distribution of small points on algebraic tori*, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

For each fixed $k\ge1$ put $b_k(m)=d^{-1}\sum_i w_i^{km}$. We claim the average of $|b_k(f(j))|^2$ over $I$ tends to zero. Expanding the square, an individual pair has phase $e(k(\theta_i-\theta_l)f(j))$ and decreasing amplitude $(\rho_i\rho_l)^{kf(j)}\le1$. By summation by parts it suffices to bound the maximum absolute partial sum of its unweighted phases divided by $W$.

Let $r=\deg f$ and $a$ be its leading coefficient. For integer $J>0$ let $V_J(t)$ denote the maximum of
~~~math
       J^{-1}\left|\sum_{v=1}^J e(tv^r+Q(v))\right|
~~~
over all real polynomials $Q$ of degree below $r$. Coefficients are taken modulo one, so $V_J$ is continuous and bounded by one. Chop any partial sum into length-$J$ blocks and a remainder. Translation leaves the leading coefficient unchanged, giving the uniform bound $V_J(ak(\theta_i-\theta_l))+J/W$. For irrational $t$, $V_J(t)\to0$. For $r=1$ this is the geometric-sum estimate. For higher $r$, the van der Corput difference at shift $s$ has leading coefficient $rst$, independent of $Q$. With the shift cutoff fixed the induction hypothesis makes every nonzero shifted mean tend uniformly to zero. Then let the cutoff increase in the van der Corput inequality. [Weyl differencing, Montgomery and Vaughan, §17.2](https://websites.umich.edu/~hlm/math775/ch17.pdf#page=9)

Take the limsup of the pair average first for each fixed $J$. The angle convergence bounds it by $\int_0^1 V_J(t)\,dt$, since multiplication by nonzero $ak$ preserves Haar measure. This integral tends to zero by dominated convergence. Cauchy–Schwarz gives the same convergence for the average of $|b_k|$.

For $0<u<1$, $|z|\le1$ implies $|1-z|\le 2|1-uz|/(1+u)$ by the maximum principle applied to the quotient. Apply this to the reflected roots in the formula for $|P^{[m]}|$ on the circle and expand the smoothed logarithm as a Fourier series. Parseval and Cauchy–Schwarz bound coefficient length by $\sqrt{d+1}$ times the circle supremum. Hence
~~~math
 0\le\frac{\ln L(P^{[m]})-mH_P}{d}
 \le \frac{\ln(d+1)}{2d}+\ln\frac2{1+u}
             +\sum_{k\ge1}\frac{u^k}{k}|b_k(m)|.
~~~
At fixed $u$ the tail is uniformly summable. Average, take the limit for each $k$, then let $u\uparrow1$. This proves (2). In particular, a fixed positive excess per degree on a positive proportion of one growing interval of polynomial times is impossible for any sequence with $H_P/d\to0$.

For ordinary indices $f(j)=j$ there is also a finite inequality. Let $\Delta$ be the maximum normalized discrepancy of the empirical angles over arcs. A geometric sum with decreasing amplitude bounds the absolute pair mean by $\min(1,C/(W\|k(\theta_i-\theta_l)\|))$, where $\|t\|$ is the distance to an integer. At fixed $l$ the fraction of $i$ with $\|k(\theta_i-\theta_l)\|\le v$ is at most $2v+O(k\Delta)$ for $0<v<1/2$, by splitting the inverse image into $k$ arcs. Integrating this bound over the level sets of the truncated reciprocal yields a mean square $O(\ln(2W)/W+k\Delta)$. Thus for $0<u<1$ the window mean in (2) is at most
~~~math
  \frac{\ln(d+1)}{2d}+\ln\frac2{1+u}+
    C\sqrt{\frac{\ln(2W)}{W}}\ln\frac1{1-u}
        + C\sqrt{\frac{\Delta}{1-u}},
~~~
with an absolute $C$. The last term uses $\sum_{k\ge1}u^k/\sqrt k\ll(1-u)^{-1/2}$.

## The transition for the unrestricted minimum

Choose a minimizing $P$ for $T=T(\lambda)$. If $h$ is unattained and $\lambda\downarrow h$, then $d\to\infty$ by finiteness in bounded degree and measure, and $T\to\infty$. For $m\ge(1+\epsilon)T$,
~~~math
  m(\lambda-H_P)-d\ln2\ge\epsilon d\ln2 .
~~~
If the index survives, the score of this particular $P$ must still exceed or equal $e^{\lambda m}$. Its coefficient excess is therefore at least $\epsilon d\ln2$. Equation (2) and Markov's inequality give the uniform local conclusion on odd indices, using $f(j)=2j-1$. For $m>2T$, the elementary upper bound $L(P^{[m]})\le2^d e^{mH_P}$ removes the index outright. These inequalities, the retained prefix, and an interval between $(1+\epsilon)T$ and $(1+2\epsilon)T$ prove (1) after letting $\epsilon\downarrow0$.

The proof also permits evaluating the same unrestricted threshold at polynomial times. In any fixed invertible residue classes modulo a fixed integer, retain $j$ when $G_{f(j)}\ge e^{\lambda f(j)}$. Write $J_*=(T/a)^{1/r}$. The first missing permitted $j$ is $(1+o(1))J_*$, the number of survivors is $(\nu+o(1))J_*$ where $\nu$ is the density of the permitted classes, and an $o(1)$ proportion survive in every growing interval above $(1+\epsilon)J_*$. This follows by applying (2) to the polynomial on each prescribed progression. In particular the estimate covers the sampled widths $64j^6$ with $31\nmid j$ for a fixed-threshold selector. The parity of the minimum at those widths is a separate observable.

## Profile of the level-two cusp

Write $q=e^{2\pi iz}$ and $L_\lambda(z)=1/24+\sum_{m\in S_\lambda}m q^m/(1-q^m)$. For $v>0$, uniformly on compact subintervals of $(0,\infty)$, (1) gives
~~~math
 \frac{L_\lambda(iv/T)}{T^2}
       \longrightarrow \frac12\int_0^1\frac{s}{e^{2\pi vs}-1}\,ds .   \tag{3}
~~~
Indeed each retained extra index costs at most $T/(2\pi v)$ at that height, and the full odd prefix gives its Riemann sum. The first-drop cusp therefore determines the variational quantity $T(\lambda)$ to relative error $o(1)$ through the number of survivors. A uniform positive lower bound on $H_P$ remains open.

## A finite gcd bound and relative accuracy near the square root of the degree

For every fixed $B$, uniformly over $d\to\infty$ and all the above $P$ with $0<H_P\le B$, put $N=\lceil\sqrt d\,(\ln d)^{25/6}\rceil$. Then
~~~math
    \min_{1\le m\le N}\frac{\ln L(P^{[m]})}{m}
                    =(1+o(1))H_P.                                      \tag{4}
~~~
For the elementary consecutive-window version, put $U=\lceil\sqrt d\,(\ln d)^{9/2}/(\ln\ln d)^2\rceil$. The mean of the same ratios on $[U,2U)$ is $(1+o(1))H_P$. In particular the upper bound with relative error $o(1)$ holds at a proportion $1-o(1)$ of these widths. These statements use the actual integer coefficients, including when several powered conjugates coincide.

Here is a finite estimate giving both bounds. For any nonnegative real weights $c_m$ supported on a nonempty subset of $1\le m\le V$, put $E_m=\ln L(P^{[m]})-mH_P$. Then
~~~math
 \sum_m c_m E_m\le
 \left(1+\tfrac12\ln(d+1)\right)\sum_m c_m+
 \sqrt{d\big(2H_P+1+\ln(2dV)\big)\ln(2d)
                   \sum_{m,n} c_m c_n\gcd(m,n)} .                    \tag{5}
~~~
Use $u=e^{-1/d}$ in the Fourier estimate above, with the unnormalized moments $s_k=\sum_i w_i^k$. Write $r=e^{-1/(dV)}$. The nonzero integral discriminant supplies the bound
~~~math
 \sum_{l\ge1}\frac{r^l}{l}|s_l|^2\le d(2H_P+1+\ln(2dV)).
~~~
In fact $|\alpha_i-\alpha_j|\le \max(1,|\alpha_i|)\max(1,|\alpha_j|)|1-\bar w_i w_j|$. For roots on one side of the circle this follows from $|w_i-w_j|\le|1-\bar w_i w_j|$ in the disk, and on opposite sides it is equality. Summing over ordered distinct pairs gives $\sum_{i\ne j}\ln|1-\bar w_i w_j|\ge-2(d-1)H_P$. On replacing the argument by $r\bar w_i w_j$ the loss is at most $d(d-1)\ln(2/(1+r))\le d/V$. The diagonal terms cost at most $d\ln(1/(1-r))\le d\ln(2dV)$. Expanding $-\ln|1-r\bar w_i w_j|$ and summing yields the bound.

In the double Fourier sum for the left side of (5), collect all terms with $l=mk$. Apply Cauchy–Schwarz with weights $r^l/l$. Since $u^k r^{-mk/2}\le v^k$ for $v=e^{-1/(2d)}$, the second squared factor is bounded by
~~~math
 \sum_{l\ge1}\frac1l
     \left(\sum_{m\mid l} m c_m v^{l/m}\right)^2
  =\sum_{m,n}c_m c_n\gcd(m,n)
         \sum_{j\ge1}\frac{v^{j([m,n]/m+[m,n]/n)}}j
  \le \ln(2d)\sum_{m,n}c_m c_n\gcd(m,n),
~~~
where $[m,n]$ is the least common multiple. The scalar term satisfies $d\ln(2/(1+u))\le1$. This proves (5).

For uniform probability weights on $[U,U+W)$ with $1\le W\le U$, the mean gcd is $O(U/W+\ln(2W))$. Indeed diagonal terms total $O(UW)$, and a common divisor of distinct indices is at most $W$. Writing the gcd as a sum of totients bounds the off-diagonal sum by $\sum_{k\le W}\varphi(k)(W/k+1)^2\ll W^2\ln(2W)$. Taking $W=U$ of the indicated size yields a mean $E_m/m\ll_B (\ln\ln d)^2/(\ln d)^3$. This is $o(H_P)$ by the Dobrowolski degree bound. Nonnegativity and Markov's inequality give the assertion on the fraction of widths. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

For the shorter cutoff we use the weights from the small Gál sum theorem of de la Bretèche, Munsch and Tenenbaum. For all large $N$ there are nonnegative $a_m$ on $1\le m\le N$ of total mass one satisfying
~~~math
 N\sum_{m,n} a_m a_n\frac{\gcd(m,n)}{\sqrt{mn}}
             \le (\ln N)^{\eta+o(1)},\qquad \eta=0.16656\ldots<1/6.
~~~
The diagonal alone bounds $N\sum a_m^2$ by the same power. For any fixed $\xi>0$, Cauchy–Schwarz then bounds the mass through $N/(\ln N)^{\eta+\xi}$ by $o(1)$. Consequently $A=\sum a_m\sqrt m\ge (1-o(1))\sqrt N/(\ln N)^{(\eta+\xi)/2}$. Apply (5) with $c_m=a_m/\sqrt m$ and divide by $A$. The left side becomes an average of $E_m/m$ with probability weights $a_m\sqrt m/A$. Also $\sum a_m/\sqrt m\le (\sum a_m^2\sum_{m\le N}1/m)^{1/2}$. Whenever $N=d^{O(1)}$ and $\ln N\asymp\ln d$, the resulting bound on this average is
~~~math
      O_B\!\left(\frac{\sqrt d}{N}
                      (\ln d)^{1+\eta+\xi/2+o(1)}\right).
~~~
Choose $\xi>0$ with $\eta+\xi/2<1/6$. At the $N$ of (4) the bound is $o((\ln d)^{-3})$, hence $o(H_P)$. This proves (4). [Small Gál sums, Theorem 1.1](https://tenenb.perso.math.cnrs.fr/PPP/sGs.pdf#page=2) · [Formulation with normalized positive weights and $\eta<1/6$, Theorem 1](https://arxiv.org/pdf/1812.03788#page=2)

## Exclusion at every width from a positive proportion of integer comparisons

There is a fixed-margin test for the original score minimization. Fix $\delta>0$ and let $U_0=\lceil\sqrt d\,(\ln d)^2\rceil$. If at least $\delta U_0$ integers $U_0\le m<2U_0$ satisfy
~~~math
                     50^m L(P^{[m]})\ \ge\ 59^m,
~~~
then at all sufficiently large degrees (depending on $\delta$) this $P$ has **strictly larger** Graeffe score than the degree-ten benchmark at every positive width. To see this, it suffices to consider $H_P\le\ln(1.1763)$, since the benchmark measure is smaller and its score at any width $j$ is bounded above by $4^{10}M(P_0)^j$, whereas the score of $P$ is at least $2^d M(P)^j$. Each counted $m$ would then have $E_m\ge m\ln(1.18/1.1763)$. The consecutive-window bound from (5) gives a mean $E_m/m=O(1/\sqrt{\ln d})$ throughout the interval, contradicting this positive proportion. The same argument with arbitrary fixed thresholds $1<t_0<t_1$ proves $M(P)>t_0$ if the tests with $t_1^m$ hold on that proportion. This test needs neither the Mahler measure nor angular data to specify the eligible class. [Benchmark measure and all-width score bounds](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)
