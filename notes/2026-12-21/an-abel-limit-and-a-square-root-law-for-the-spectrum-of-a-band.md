# An Abel limit and a square-root law for the spectrum of a band

## A finite test on the second Fourier transform

Let $p$ be an $n$-bit prime and $x$ a multiplier of order greater than $p^{1/3}$. Put

~~~math
   T(u)=\sum_{i=0}^{n-1}e^{2\pi\mathrm i ux^i/p},\qquad
   A=\{u\bmod p:sn\le |T(u)|\le\beta n\}
~~~

for $0<s<\beta<1$. At nonempty bands write

~~~math
    M=\frac p{|A|},\quad I_p=\frac{\ln M}{n},\quad
    w_v=\left|\frac1{|A|}\sum_{u\in A}e^{2\pi\mathrm i uv/p}\right|^2,
    \quad S_j=\sum_{v\bmod p} w_v^j\quad(j\ge1).
~~~

We have $0\le w_v\le1$, $w_0=1$, $S_1=M$ and $`S_2=p\,\mathcal E(A)/|A|^4`$ by orthogonality. The $w_v$ are also the eigenvalues of the walk adding a uniform element of $A$ and subtracting an independent one.

The following bound is equivalent to the existence of an absolute $c>0$ giving at least $e^{cn}$ distinct subset sums of the first $n$ powers at every sufficiently large prime and every multiplier of order at least $n$. Take $s=1/4$, $\beta=1/3$. There should exist absolute $a,\delta>0$ such that for every sufficiently large prime and every multiplier as above with $1<M\le e^{\delta n}$,

~~~math
          \boxed{\quad\#\{v:w_v\ge M^{-a}\}\le M^{1-a}.\quad}        \tag{1}
~~~

The fourth moment controls this count. Put $g_p=n^{-1}\ln(M/S_2)$. If $g_p\ge 3a I_p$, (1) follows since each counted term contributes at least $M^{-2a}$ to $S_2$. Conversely (1) implies

~~~math
        S_2\le M^{1-a}+M^{-a}S_1,\qquad
        g_p\ge a I_p-(\ln2)/n .                                      \tag{2}
~~~

If growth fails, take nontorsion units of positive log measure $H$ tending to zero and for each unit take arbitrarily large reducing primes and roots of order above $p^{1/3}$, as in the [growth equivalence](one-return-probability-determines-the-scale-of-every-band-energy.md#a-finite-statement). In those successive limits $I_p\to I(s)\sim sH$ and $g_p\to J_4(s)=o(H)$ by the [band estimates](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#the-finite-sets-and-their-limiting-rates), contradicting (2). Conversely uniform growth gives $I_p$ bounded below by a positive constant by the [dissociated positions estimate](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#a-test-using-two-fixed-bands). Then one can choose $\delta$ below this lower bound.

## The Abel sum and the limiting count at zero

Fix a nontorsion unit $\theta$ with $0<H=\ln M(\theta)<\ln2$ and let $p$ tend to infinity through its reducing primes, with any reducing root as $x$. Here the order restriction can be dropped. At every fixed $j$,

~~~math
      G_{p,j}=\frac1n\ln\frac M{S_j}
                  \longrightarrow J_{2j}(s),
                         \qquad J_2(s)=0 .
~~~

Indeed $S_j=pN_{2j}(A)/|A|^{2j}$ since $A=-A$, where $N_{2j}(A)$ counts ordered zero-sum tuples. The limits are the [summand exponents](near-maximal-mass-and-the-summand-threshold-at-every-unit.md#the-conclusion). Define a power series for $0\le r<1$,

~~~math
      B_p(r)=\frac1n\sum_{j\ge1}r^{j-1}\ln\frac{S_j}{S_{j+1}}
            =(1-r)\sum_{j\ge1}r^{j-1} G_{p,j+1}.
~~~

The coefficients are nonnegative and nonincreasing by log convexity of the moments. They sum to $I_p$ once $|A|\ge2$, since no nontrivial character is constant on $A$. This size condition holds for all large reducing primes since $I(s)\le H<\ln2$. For each positive integer $k$,

~~~math
    r^{k-1}G_{p,k+1}\le B_p(r)
       \le \left(1+\frac{r^k}{k(1-r)}\right)G_{p,k+1}.              \tag{3}
~~~

For the upper bound use that every coefficient after the first $k$ is at most their average. This is a two-sided Tauberian comparison at $k\asymp1/(1-r)$. In particular $g_p\le B_p(r)\le g_p/(1-r)$. Thus the finite test (1) can equally be replaced by $B_p(r)\ge a I_p$ at a single fixed $r<1$, allowing different absolute constants. Indeed this bound implies (1) with exponent $a(1-r)/3$, and under uniform growth the small-$`I_p`$ range is empty for sufficiently small $\delta$.

Define the log count at distance $y>0$ by

~~~math
                L_p(y)=\frac1n\ln\#\{v:w_v\ge e^{-ny}\}.
~~~

Then

~~~math
 \boxed{\begin{aligned}
   \lim_{y\downarrow0}\liminf_p L_p(y)
   &=\lim_{y\downarrow0}\limsup_p L_p(y)
   \\ &= I(s)-\lim_{r\uparrow1}\lim_p B_p(r)
    = I(s)-J_\infty(s).
 \end{aligned}}                                                       \tag{4}
~~~

Indeed bounded convergence at fixed $r$ and ordinary Abel summation give the last equality. For the upper bound on $L_p(y)$ use $e^{nL_p(y)}\le e^{njy}S_j$, first fixing $j$ and finally sending it to infinity. For the lower bound use

~~~math
         S_j\le e^{nL_p(y)}+M e^{-n(j-1)y}.
~~~

Take $j$ so large at fixed $y$ that the second term tends to zero, while $S_j\ge1$. This proves (4).

By the [threshold theorem including the endpoint](near-maximal-mass-and-the-summand-threshold-at-every-unit.md#the-conclusion), the value in (4) is zero precisely for $s\le s_c$. Above $s_c$ it is at least $H(s-s_c)/(1-s_c)$. Thus the order of the prime and Abel limits can change the answer exactly on that terminal interval. This concerns exponentially small thresholds, even though the variable $y$ tends to zero.

## A growing number of summands at Salem units

For the rest of the note suppose $\theta$ has a real conjugate of modulus $e^H$, as for Salem numbers. All small-$`H`$ estimates are conditional on there being such units with $H\to0$. The prime limit always comes first at each fixed unit. Set

~~~math
                         h=\frac{1-s}{8}H^2 .
~~~

Two estimates for the same moments will be used. For each fixed $j\ge2$ the [leading term of the energy](the-leading-term-of-band-energy-at-a-salem-unit.md#the-quadratic-term) gives

~~~math
                 J_{2j}(s)=(2-1/j)h+O_{j,s,\epsilon}(H^{3-\epsilon}).
                                                                         \tag{5}
~~~

The [bound uniform in the number of summands](many-summands-and-homoclinic-characters.md#an-independent-restriction-on-the-required-number) gives for **all** $j\ge2$ and fixed $0<\epsilon<1/4$

~~~math
                 J_{2j}(s)\le(2-1/j)h+O_{s,\epsilon}(j H^{3-\epsilon}).
                                                                         \tag{6}
~~~

Consequently $J_{2j}(s)\sim 2h$ whenever $j\to\infty$ and $j=o(H^{-1+\epsilon})$. For the lower bound use monotonicity in $j$ and (5) at an arbitrarily large fixed index. In particular, for $B(r)=\lim_p B_p(r)$,

~~~math
      \frac{B(r)}h=2+\frac{1-r}{r^2}\big(\ln(1-r)+r\big)+o(1)
                       \qquad\text{if }\frac{H^{1-\epsilon}}{1-r}\to0.
                                                                         \tag{7}
~~~

The right side uses the continuous value $3/2$ at $r=0$ before the error. To see this, average (6) with the geometric weights in (3). The error after division by $h$ is $O_{s,\epsilon}(H^{1-\epsilon}/(1-r))$. For a lower bound keep (5) through any fixed index $j_0$ and replace the rest by $J_{2j_0}$. In units of $h$ this loses at most $1/j_0+o(1)$ against the geometric average of $2-1/j$. Summing that average proves (7).

## Counting eigenvalues in individual intervals

Write $z_v=-n^{-1}\ln w_v$, with value $+\infty$ at zero eigenvalues. Fix an integer $j\ge3$. The following interval is centered at $h/j^2$,

~~~math
 \mathcal A_j=\left\{v:
       (1-2/j)h/j^2\le z_v\le(1+2/j)h/j^2\right\}.
~~~

For each fixed $j$ and sufficiently small $H$, this interval carries all but an exponentially small fraction of $S_j$ as $p\to\infty$. More precisely,

~~~math
 \boxed{\displaystyle
     \limsup_p\left|\frac1n\ln|\mathcal A_j|
                  -\left(I(s)-2h+\frac{2h}{j}\right)\right|
               \le\frac{2h}{j^2}+O_{j,s,\epsilon}(H^{3-\epsilon}).}   \tag{8}
~~~

Indeed, denoting the lower and upper endpoints by $l,u$, the contributions to $S_j$ below $l$ and above $u$ are bounded respectively by $e^{nl}S_{j+1}$ and $e^{-nu}S_{j-1}$. By (5),

~~~math
 \begin{aligned}
   J_{2j+2}-J_{2j}&=\frac h{j(j+1)}+O_{j,s,\epsilon}(H^{3-\epsilon}),
   \\ J_{2j}-J_{2j-2}&=\frac h{j(j-1)}+O_{j,s,\epsilon}(H^{3-\epsilon}).
 \end{aligned}
~~~

The leading terms are strictly above $l$ and strictly below $u$ respectively. Thus both discarded parts have strictly smaller exponents. On the retained part each term lies between $e^{-nju}$ and $e^{-njl}$. Inserting the exponent $I(s)-J_{2j}$ for $S_j$ gives (8).

## The square-root term in the cumulative count

For $0<u<1/16$, first fixing $u$ and then taking small $H$, we have

~~~math
  \boxed{\displaystyle
    \limsup_p\left|L_p(uh)-\left(I(s)-2h+2h\sqrt u\right)\right|
           \le C uh+O_{u,s,\epsilon}(H^{3-\epsilon}) .}              \tag{9}
~~~

For the upper bound take $j=\lceil1/\sqrt u\rceil$ in $e^{nL_p(uh)}\le e^{njuh}S_j$. Then $1/j+ju\le2\sqrt u+u$. For the lower bound take $j=\lceil1/\sqrt u\rceil+2$ in (8). The entire interval lies below $uh$, and $2/j-2/j^2\ge 2\sqrt u-Cu$. One may take $C=8$. This identifies the coefficient of $\sqrt u$ after taking the prime limit, then $H\to0$, then $u\downarrow0$, allowing upper and lower limits throughout.

There is also a range of simultaneous cutoffs with the same constant term. For $y=o(H^2)$ and $H^{3-\epsilon}=o(y)$,

~~~math
                  \limsup_p|L_p(y)-(I(s)-2h)|=o(h).                 \tag{10}
~~~

For the upper bound use $S_j$ at arbitrarily large fixed $j$ as above. For the lower bound take $j=\lceil 4h/y\rceil+1$. Then $j\to\infty$, $j=o(H^{-1+\epsilon})$, and $J_{2j}\sim2h$. In the lower bound proof of (4) the discarded contribution $M e^{-n(j-1)y}$ has exponent at most $I(s)-4h$, below that of $S_j$. This proves (10).

At $s=1/4$ the loss $2h$ in (10) is $3H^2/16$. The finite target (1) asks for a loss proportional to $I_p$, which tends to a quantity asymptotic to $H/4$ in these successive limits. The quadratic loss would be too small even at the much smaller values of $y$ considered here. The estimates leave open how to exclude such a sequence of units.

## When the quadratic loss persists to the endpoint

The [derivative bound](near-maximal-mass-and-the-summand-threshold-at-every-unit.md#passing-to-the-threshold-and-varying-the-unit) gives $s_c\ge H/2+O(H^3)$. Suppose along the sequence we have $s_c\sim H/2$. In this case (10) holds for **every** positive $y=o(H^2)$, however small as a function of the unit. It also holds for the iterated limit in (4).

In fact put $B_0(t)=\ln I_0(t)$ with $I_0$ the modified Bessel function. Since $P(t)\ge B_0(t)$,

~~~math
         I(s_c)\le\sup_{t\ge0}(s_ct-B_0(t))
                   =s_c^2+O(s_c^4)=(1/4+o(1))H^2 .
~~~

Here the maximum occurs at $B_0'(t)=s_c$, with $t=2s_c+O(s_c^3)$ by the expansion at zero and strict convexity. The chord bound in the threshold theorem gives $J_\infty(s)\le(1-s)I(s_c)/(1-s_c)\le(2+o(1))h$. Monotonicity and (5) give the reverse asymptotic. Now use (4) and monotonicity of the count in $y$ for the lower bound, and fixed $j$ as in (10) for the upper bound. The condition on $s_c$ has not been proved for such a sequence.
