# The overlap law for shifted band moments

## A formula depending only on the two extreme shifts

Let $\theta$ be a nontorsion algebraic unit with $0<H=\ln M(\theta)$. Take an $n$-bit prime $p$ at which $\theta$ reduces to $x$, fix $0<s<\beta<1$, and set

~~~math
   T(u)=\sum_{i=0}^{n-1}e^{2\pi\mathrm i ux^i/p},\qquad
   A=\{u\bmod p:sn\le |T(u)|\le\beta n\},\qquad
   b(v)=|A|^{-1}\sum_{u\in A}e^{2\pi\mathrm i uv/p}.
~~~

Use natural logarithms. Take a fixed number $m\ge2$ of integer shifts $a_i$ which may depend on the prime. Assume

~~~math
   \frac{\max_i a_i-\min_i a_i}{n}\to\lambda,\qquad
     (1+\lambda)H<\ln2,\qquad c=(1-\lambda)_+ .
~~~

Thus $c$ is the limiting fraction of a window common to **all** the shifted windows. Write

~~~math
          S_p(a_1,\ldots,a_m)=\sum_{v\bmod p}\prod_{i=1}^m b(x^{a_i}v).
~~~

The factors are real and can have either sign. The sum is nonnegative by orthogonality, and positive for sufficiently large reducing primes. Repeating every shift twice gives the mixed moments of the [eigenvalues](an-abel-limit-and-a-square-root-law-for-the-spectrum-of-a-band.md#the-abel-sum-and-the-limiting-count-at-zero) $w_v=b(v)^2$.

Use the [scalar and joint pressures](many-summands-and-homoclinic-characters.md#the-fourier-moment-for-the-cost) $P(t)$ and $Q_m(t)$ on the character torus, defined with coefficient $t$ on each real part, with the $m$ characters constrained to sum to zero for $Q_m$. Include $Q_2(t)=P(2t)$. Put

~~~math
     I(s)=\sup_{t\ge0}(st-P(t))=\lim_p\frac1n\ln\frac p{|A|},
     \qquad A_m(t)=Q_m(t)-mP(t).
~~~

Then

~~~math
 \boxed{\begin{aligned}
    \lim_p\frac1n\ln S_p(a_1,\ldots,a_m)&=K_m(c),
    \\ K_m(c)&=\min_{t\ge0}
          \big\{m(I(s)-st+P(t))+cA_m(t)\big\}.
 \end{aligned}}                                                       \tag{1}
~~~

This also holds for the real-part band and with the upper cutoff removed. In particular $K_m$ is increasing in the weak sense, concave and $H$-Lipschitz. It lies between $cK_m(1)$ and $\min(cH,K_m(1))$. Here $K_m(1)=I(s)-J_m(s)$ with $J_2=0$.

For every fixed $m$ as $H\to0$, uniformly in $0\le c\le1$,

~~~math
              \boxed{K_m(c)=H\min(c,s)+o(H).}                        \tag{2}
~~~

All asymptotics in $H$ use the prime limit at the fixed unit first. We give a more precise transition for Salem units below.

## Cutting a zero-sum constraint into intervals

Orthogonality gives $S_p$ as $p/|A|^m$ times the number of tuples in $A^m$ satisfying $\sum_i x^{a_i}u_i=0$. Take $y_i=x^{a_i}u_i$ and choose the $y_i$ uniformly subject to $\sum_i y_i=0$. The probability of the constraints on the readings is $S_p(|A|/p)^m$. Reading $i$ uses $y_i$ on the time interval $[-a_i,n-a_i)$. Translate the union by a common integer so that its earliest time is zero, using the common scaling symmetry of this law.

At the fixed unit use Haar characters of $\mathbb Z[\theta]$ with the same sum constraint. The [prime-grid coupling](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#uniform-coupling-to-the-prime-grid) applies on the entire span $N=n+\max a_i-\min a_i$. Indeed $NH<\ln p-\Omega(n)$ under the hypothesis, so the same diagonal scaling with $N$ in place of $n$ gives $O_{\theta,m}(1/N)$ errors in all phases. Round the first $m-1$ coordinates independently and form the last by the sum constraint.

Cut the span at every window endpoint. There are at most $2m$ pieces. On the torus, one can replace these pieces by independent segments with arbitrarily small errors in each complex reading divided by $n$. For any fixed precision use the [orbit joining coupling](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#joining-independent-orbit-segments) on the product of the $m-1$ free tori. Reserve a gap of the required fixed length at the end of each piece, discarding pieces no longer than this length. The resulting error is at most the precision plus $O(1/n)$ for the omitted times. A larger gap also works in that coupling, since the backward contraction estimate only improves. Both the joined orbit and the independent segments have the required marginal laws. Thus this comparison gives probability bounds in both directions with arbitrarily small margins. It also compares the normalized log integrals at each fixed tilt.

On the common part the pressure for the sum of all real readings is $Q_m(t)$. Everywhere else only a proper subset of the characters is read, and any proper subset consists of independent Haar characters. Each coordinate has total length $(1-c)n+o(n)$ outside the common part. Consequently the log integral per $n$ for the sum with constant tilt $t$ tends to

~~~math
                       c Q_m(t)+(1-c)m P(t).
~~~

For a modulus threshold take a fixed finite mesh of rotations in each coordinate. Dropping the rotations increases the integral weakly by positivity of the Fourier expansion. Exponential Markov and then vanishing mesh size give the upper bound on the log probability per site of $-C_m(c)$, where

~~~math
             C_m(c)=\sup_{t\ge0}
                    \{mst-cQ_m(t)-(1-c)mP(t)\}.                       \tag{3}
~~~

For the matching lower bound let $I_m(v)=\sup_{t\ge0}(mvt-Q_m(t))$ with continuous endpoint values from inside $[0,1]$. By the simultaneous band argument, imposing complex means arbitrarily near a real $v\in(0,1)$ in every coordinate on the common interval costs $I_m(v)$ per site as the tolerance tends to zero. On the other pieces impose mean near $u\in(0,1)$ in each active coordinate, with cost $I(u)$ each. Pieces of length $o(n)$ can be ignored, passing to subsequences with all length fractions convergent. These events are independent on the separate segments. By the coupling this suffices whenever $s<cv+(1-c)u<\beta$.

The minimum of $cI_m(v)+(1-c)mI(u)$ on $cv+(1-c)u=s$, $u,v\in[0,1]$, is exactly (3). Indeed the minimum defines a finite convex nondecreasing function of $s$ by compactness, convexity and monotonicity. Its transform at slope $mt$ is $cQ_m(t)+(1-c)mP(t)$ by separate maximization. Use a supporting slope at the interior point $s$. Perturbing a minimizer toward a pair of equal entries strictly between $s$ and $\beta$ supplies the strict margins above. This proves (3) for the band, and (1) follows from orthogonality. The minimum in (1) exists since $P(t)\ge t-H$.

The [Fourier moment identity](how-many-sums-can-have-nearly-maximal-mass-at-a-salem-unit.md#the-exact-threshold-for-many-summands) gives $0\le A_m(t)\le t-P(t)\le H$, also for $m=2$ by Parseval. This implies the asserted shape bounds on $K_m$. For (2) use $I(s)=sH-o(H)$ and $K_m(1)\le I(s)$. For $c\le s$, take $v=1$ and $u=(s-c)/(1-c)$ in the minimum for (3), using $I_m(1)\le(m-1)H$ and $I(u)\le uH$. For $c\ge s$, take $v=s/c$ and $u=0$, using $I_m(v)\le(m-1)vH$. In both cases

~~~math
      H\min(c,s)-m(sH-I(s))\le K_m(c)\le H\min(c,s).                 \tag{4}
~~~

## Detecting the terminal affine interval

If $f(t)=t-P(t)$ first reaches $H$ at some finite $t_c$, put $s_c=P'_-(t_c)$, and otherwise put $s_c=1$. For $0<c\le1$,

~~~math
         \boxed{\quad K_m(c)=cH
             \quad\Longleftrightarrow\quad s\ge c+(1-c)s_c.\quad}     \tag{5}
~~~

In particular when $2H\le\ln2$ the length of the initial interval where the slope is exactly $H$ can be recovered from counts with two shifts, at $m=2$. For larger $H$ the analytic identity still holds, and the grid comparison above applies where $(2-c)H<\ln2$.

To prove necessity, test (1) at a supporting parameter $t$ of $I(s)$. Equality forces $A_m(t)=H$, hence $f(t)=H$. Since $s<1$, only $t=t_c$ can support $I(s)$ with $f(t)=H$. Moreover this $t$ must be a minimizer in (1). Around $t_c$ the joint pressure is exactly linear. In fact, writing $\rho=(m-1)/m$,

~~~math
      mt-(m-1)H\le Q_m(t)\le (m-1)P(t/\rho)
                        =mt-(m-1)H\qquad (t\ge\rho t_c).
~~~

Use small boxes for the first inequality. For the second apply Hölder to the $m$ products, each omitting a different character and using tilt $t/\rho$ on the other $m-1$ independent characters, then take the log per site. Consequently the left derivative of the objective in (1) at $t_c$ equals $m(c+(1-c)s_c-s)$, which must be nonpositive. Conversely, the displayed condition on $s$ ensures $t_c$ supports $I(s)$ and minimizes the convex objective, since its right derivative is $m(1-s)>0$. This proves (5).

## The transition at a real conjugate

Suppose $\theta$ has a real conjugate of absolute value $e^H$, as for Salem numbers. Put

~~~math
    B(t)=\ln I_0(t),\qquad \tau_v-B(\tau_v)=vH,\qquad
                    \rho=1-1/m ,
~~~

where $I_0$ is the modified Bessel function and $\tau_v$ is the positive solution for $v>0$. In this section take $0<\epsilon<1/4$ fixed. Uniformly in $c$ for fixed $s,m$ and small $H$ we have for $m\ge3$

~~~math
 \begin{aligned}
     K_m(c)
       &=m(s\tau_1-B(\tau_1))-c(m-1)H
       \\ &\quad -m\max_{\tau_\rho\le t\le\tau_1}
                    \{(s-c)t-(1-c)B(t)\}
                         +O_{m,s,\epsilon}(H^{3-\epsilon}).
 \end{aligned}                                                        \tag{6}
~~~

Indeed in (3) one may replace $P(t)$ by $\max(B(t),t-H)$ and $Q_m(t)$ by $\max(mB(t),mt-(m-1)H)$ with this error for $m\ge3$, by the [joint pressure estimate (2)](the-leading-term-of-band-energy-at-a-salem-unit.md#the-joint-exponential-integral). The scalar formula gives $I(s)=s\tau_1-B(\tau_1)+O_{s,\epsilon}(H^{3-\epsilon})$. Below $\tau_\rho$ the approximating objective in (3) increases, since $B'(\tau_1)<s$. Above $\tau_1$ it decreases. Between these points the formula gives (6).

For $m=2$ there is a different lower breakpoint. In (6) replace $\tau_\rho$ by $\tau_1/2$. Indeed $Q_2(t)=P(2t)$, so this time the approximating objective below $\tau_1/2$ has derivative $2(s-cB'(2t)-(1-c)B'(t))>0$. The rest of the calculation is the same.

In particular if $c\ge s$, including equality, then

~~~math
 \begin{aligned}
     K_m(c)&=I(s)-(1-s)\frac{m-1}{4m}H^2
                          +O_{m,s,\epsilon}(H^{3-\epsilon})
                                               &&(m\ge3),
     \\ K_2(c)&=sH-\frac{3-2s-c}{8}H^2
                          +O_{s,\epsilon}(H^{3-\epsilon}).
 \end{aligned}                                                        \tag{7}
~~~

For the first line the maximum occurs at $\tau_\rho$, where $\tau_\rho-B(\tau_\rho)=\rho H$, so the $c$ dependence cancels. For the second line substitute $t=\tau_1/2$ directly. If $c<s$ is fixed, the maximum occurs at $\tau_1$ for all small $H$, giving
$K_m(c)=cH+O_{m,s,\epsilon}(H^{3-\epsilon})$ for every $m\ge2$.

For the intermediate scale take $c=s-a(1-s)H/2$ with bounded real $a$. Then for each $m\ge2$,

~~~math
 \boxed{\displaystyle
   K_m(c)=cH-\frac{m(1-s)H^2}{4}
      \begin{cases}
          (1-\rho)(1+\rho-2a)&a\le \rho,
          \\ (1-a)^2&\rho\le a\le1,
          \\ 0&a\ge1
      \end{cases}
          +O_{m,s,\epsilon}(H^{3-\epsilon}).}                         \tag{8}
~~~

Allow the error constant to depend on the bound for $|a|$. Indeed both choices of lower endpoint divided by $H$ equal $\rho+O(H)$. Write $t=vH$ in (6), use $B(t)=t^2/4+O(t^4)$ and $\tau_1=H+H^2/4+O(H^3)$. After subtracting $cH$, the main term divided by $m(1-s)H^2/4$ is the minimum of $v^2-1+2a(1-v)$ on $[\rho,1]$. This proves (8).

## Several shifted eigenvalues at once

Take any fixed $r\ge2$ shifts $d_i$ of limiting span $\lambda n+o(n)$ as above. For $y>0$ put

~~~math
   L_p(y;d)=\frac1n\ln\#\{v:w_{x^{d_i}v}\ge e^{-ny}
                                            \text{ for all }1\le i\le r\}.
~~~

At every unit, for each fixed integer $j\ge1$, the product of the $`j`$th powers of these eigenvalues has sum with log rate $K_{2rj}(c)$. Hence

~~~math
  L_p(y;d)\le K_{2rj}(c)+rjy+o(1),\qquad
  \sum_v\prod_i w_{x^{d_i}v}^j
       \le e^{nL_p(y;d)}+r e^{-ny}\sum_v\prod_i w_{x^{d_i}v}^{j-1}
                                                 \qquad(j\ge2).
~~~

For the second inequality split off tuples where one eigenvalue is too small and use that all the others are at most one.

At a unit with a real conjugate of modulus $e^H$, for fixed $c<s$ and $H^{3-\epsilon}=o(y)$, $y=o(H^2)$, the two inequalities with $j=2$ and (6) give

~~~math
              \limsup_p |L_p(y;d)-cH|=o(H^2).
~~~

Indeed the second term in the upper bound on the sum has smaller exponent than $K_{4r}(c)$. When $c\ge s$, put $h=(1-s)H^2/8$ as in the [single spectrum count](an-abel-limit-and-a-square-root-law-for-the-spectrum-of-a-band.md#the-square-root-term-in-the-cumulative-count). For $0<u<1/(16r^2)$ fixed,

~~~math
    \limsup_p |L_p(uh;d)-(I(s)-2h+2h\sqrt u)|
                     \le C_r uh+O_{r,u,s,\epsilon}(H^{3-\epsilon}).
                                                                         \tag{9}
~~~

For the upper bound it suffices to keep one shift. For the lower bound take $j=\lceil1/(r\sqrt u)\rceil+2$ and $J=rj$. The sum with power $j$ has log rate $I(s)-2h+h/J+O_{J,s,\epsilon}(H^{3-\epsilon})$ by (7). Under the probability proportional to that product, each variable $-n^{-1}\ln w_{x^{d_i}v}$ lies between $(1-2/J)h/J^2$ and $(1+2/J)h/J^2$ except on a set of exponentially small probability. Indeed increasing or decreasing **one** exponent by one changes the total order from $2J$ to $2J\pm2$ without changing the extreme shifts. The neighboring moment argument in the [individual intervals estimate](an-abel-limit-and-a-square-root-law-for-the-spectrum-of-a-band.md#counting-eigenvalues-in-individual-intervals) applies separately to each variable. The upper endpoint is below $uh$. Dividing the retained moment by the maximum product on these intervals gives a log count at least $I(s)-2h+(2/J-2/J^2)h+O_{J,s,\epsilon}(H^{3-\epsilon})$. Since $J=1/\sqrt u+O(r)$ this proves (9).

In particular the coefficient of $\sqrt u$ survives imposing any fixed number of shifts whose exponent windows have common fraction at least $s$.
