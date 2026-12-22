# The two maximizers at the critical width

Fix $L=\ln 2$, $h=L/2$, $\ell(t)=\ln\cosh t$, $g(t)=t-\ell(t)$ and $G(t)=e^{qg(t)}$. A profile consists of $0\le v\le h$ and a population law $\rho$ on $[-v,h-v]$. Define

~~~math
 \begin{aligned}
   A&=\int G\,d\rho,\qquad d\xi=G\,d\rho/A,
   \\ P_\alpha(q)&=\max_{v,\rho}
      \left\{\ln A+qv-q\alpha\int(t+v)\,d\rho(t)\right\},
   \\ x_\alpha(v,\rho)&=\int g\,d\xi+v-\alpha\int(t+v)\,d\rho(t).
 \end{aligned}                                                        \tag{1}
~~~

Here $\alpha\ge1$ and $q>0$. The maximum exists by compactness, using the law of $t+v$ on a fixed interval. We call $`(0,\delta_0)`$ the zero profile. Its objective and $`x_\alpha`$ both vanish.

Let $`q_*`$ be the positive root of $(2/3)^q=1-qh$. For each fixed $`q_*<q\le1`$ there is a finite $`\alpha_c>1`$ given by

~~~math
 \boxed{\displaystyle
    \alpha_c=\max_{0\le v\le h,\ 0\lt z\le1}
       \frac{\ln((1-z)G(-v)+zG(h-v))+qv}{qhz}.}                      \tag{2}
~~~

* For $`1\le\alpha<\alpha_c`$ the pressure $`P_\alpha(q)`$ is positive and has exactly one maximizing profile. It has two points $-v,h-v$ with $`0<v<h`$ and positive masses at both points.
* At $`\alpha=\alpha_c`$ the pressure is zero. The maximizers are the zero profile and exactly one such two-point profile.
* For $`\alpha>\alpha_c`$ only the zero profile maximizes and the pressure is zero.

The two critical profiles have distinct slopes in both parameters. We prove below that the [sample law](a-balanced-cut-in-the-graph-of-samples.md#the-graph-and-the-open-inequality) tilted by the inverse count gives exponentially small mass away from the two $q$-slopes. Every fixed neighborhood of either slope has at least subexponential mass at the critical width.

## The pressure at a moving width

Let $\beta$ run through nontorsion algebraic units of degree $d$ with $H=\ln M(\beta)\to0$. Take $k=2m\to\infty$ and $W$ with

~~~math
                WH/(mL)\longrightarrow\alpha\ge1,\qquad
                    d\ln(6W)=o(WH)
~~~

for a finite limit $\alpha$. Write $U$ for the uniform law of $k$-sets $T$ of $[0,W)$ and put

~~~math
 \begin{aligned}
  Y_A&=\#\left\{\sum_{i\in J}\beta^i:J\subseteq A\right\},
      &Z(T)&=\binom km^{-1}\sum_{A\subseteq T,\ |A|=m}Y_A,
  \\ X(T)&=\frac1k\ln\frac{2^m}{Z(T)},
      &d\nu_q&=\frac{e^{qkX}}{\mathbb E_U e^{qkX}}\,dU .
 \end{aligned}
~~~

Here $0\le X\le h$. Any reduction preserving the equality partition of the full binary word gives the same counts. For every fixed $q>0$,

~~~math
       \boxed{\displaystyle
           \lim\frac1k\ln\mathbb E_U e^{qkX}=P_\alpha(q).}             \tag{3}
~~~

We record the changes to the [half-sample list argument](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#a-list-that-works-simultaneously-on-the-inner-samples). There is a deterministic list $\mathcal F\subset[0,1]^W$ of size $\exp(o(k))$ such that on all halves $A$ of $T$ simultaneously,

~~~math
       \ln Y_A\ge mL+L\min_{F\in\mathcal F}
                \left(\alpha m\bar F-\sum_{i\in A}F_i\right)-o(k),
       \qquad \bar F=W^{-1}\sum_iF_i,                              \tag{4}
~~~

outside a $U$-event whose $`k`$th root probability tends to zero. Indeed $k=o(W)$ and the log probability of size $m$ under independent retention of odds $H$ is
$`\ln\binom Wm+m\ln H-W\ln(1+H)=O_\alpha(k)`$.
Thus on a collection of uniform $m$-set probability at least $e^{-Ck}$ the [deletion estimate](../2026-12-20/fractional-moments-of-balanced-signings-on-a-random-set.md#a-deletion-estimate-for-laws-on-sets) still costs $`O_{\alpha,C}(k/\ln b)`$ sites for an odds bound $bH$. The [short description inequality](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#what-needs-to-be-proved) applies with $WH\asymp k$. Its population term $`H\sum_i F_i`$ now equals $\alpha m L\bar F+o(k)$ uniformly. These are the only changes in the mean estimate. All costs remain $`O_\alpha(k)`$, so fixing the seed, covering a fixed fraction of the remaining collection at each step and then taking the union bound over the halves work as in the cited list argument.

In the [inner averaging argument](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#taking-the-average-inside-the-logarithm), the term $h\bar F$ becomes $\alpha h\bar F$. Convexification and approximation by a list still apply since $\alpha$ is fixed. With $`t_i=hF_i-v`$ this gives a deterministic list $\mathcal L$ of $\exp(o(k))$ pairs $(v,t)$ with entries in $[-v,h-v]$ and

~~~math
  X(T)\le o(1)+\max_{(v,t)\in\mathcal L}Y_{v,t}(T),\qquad
  Y_{v,t}(T)=\frac1k\sum_{i\in T} g(t_i)+v-\alpha(\bar t+v),          \tag{5}
~~~

outside an event of the same negligible size. For independent uniform draws, $k^{-1}$ times the log moment of $`e^{qkY_{v,t}}`$ equals the objective in (1) at the empirical population law $\rho$ of $t$. Restricting to distinct positions costs at most $o(k)$ in log probability since $k=o(W)$. Summing over the list proves the upper bound in (3).

For fixed $v$ an optimal law is supported on maximizers of $G(t)/A-q\alpha t$ on the interval, by perturbation toward point masses. Since

~~~math
      G''(t)=qG(t)(1-\tanh t)((q-1)-(q+1)\tanh t),
~~~

the function being maximized is strictly convex then strictly concave, with either part possibly absent. Thus there are at most two support points and the smaller in a pair must be $-v$. A point mass has objective $-q\ell(t)-q(\alpha-1)(t+v)\le0$. For $\alpha>1$ equality requires the zero profile.

Write a two-point law as $`(1-z)\delta_{-v}+z\delta_w`$, with $u=v+w$ and $`0<z<1`$. Put $r=zG(w)/A$, so $`z<r<1`$. With $D$ the binary relative entropy, the objective equals

~~~math
   q\big[(r-\alpha z)u-(1-r)\ell(v)-r\ell(w)\big]-D(r\Vert z).       \tag{6}
~~~

It is the maximum of (6) over $r$ by exponential tilting. At a global optimum, fixing $r,z,u$ minimizes $(1-r)\ell(v)+r\ell(u-v)$ over $0\le v\le h$. Strict convexity and the endpoint derivatives at $0,u$ give $`0<v<u`$, in particular $w>0$, and

~~~math
                   (1-r)\tanh v=r\tanh w.                            \tag{7}
~~~

For the lower bound in (3) the zero profile costs nothing since $X\ge0$. For a maximizing pair take the first $\lfloor zW\rfloor$ sites as a prefix $R$. Its count satisfies $`\ln Y_R\le\alpha m Lz+o(k)`$ by the [embedding bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). Hence for every half $A$,

~~~math
      \ln Y_A\le mL+\frac{u}{h}L(\alpha m z-|A\cap R|)+o(k)
~~~

by interpolation between $mL$ and $`\ln Y_R+(m-|A\cap R|)L`$. Summing the resulting exponential over all halves using the multiplier $`e^{2v(|A|-m)}`$ and then allowing every subset of $T$ gives, when $`|T\cap R|`$ is nearest to $rk$,

~~~math
  X(T)\ge (r-\alpha z)u-(1-r)\ell(v)-r\ell(w)-o(1)
          = x_\alpha(v,\rho)-o(1).                                 \tag{8}
~~~

Indeed the product in that bound is $`e^{-2vm}(1+e^{2v})^{k-|T\cap R|}(1+e^{-2w})^{|T\cap R|}`$ and $\ln\binom km=kL+o(k)$. The specified prefix count has probability $\exp(-kD(r\Vert z)+o(k))$ by the hypergeometric formula. This proves (3) by (6).

## A maximizing pair uses the full width

Assume $`q_*<q\le1`$. Suppose a maximizing pair had $`u<h`$. Keep $v$ fixed and vary $z,w$ in the original objective $\ln A+qv-q\alpha zu$. The two stationarity equations give

~~~math
     G(w)-G(-v)=q\alpha u A=uG'(w).                                \tag{9}
~~~

Necessarily $v>w$. Otherwise throughout $[-v,w]$ we have

~~~math
    G'(y)=q\,\mathop{\mathrm{sech}}^2 y\,(1+\tanh y)^{q-1}
          \ge G'(w)
~~~

with strict inequality inside, contradicting (9) by integration.

Set $s=\tanh w$, $t=\tanh v$, so $r=t/(s+t)$ by (7). Write

~~~math
   x=1-\frac{G(-v)}{G(w)}=qu(1-s),\qquad
   \frac{G(-v)}A=1-rx,\qquad rx=q\alpha zu.
~~~

For $`0<y<1`$ put $f(y)=-\ln(1-y)-y$. The objective at this pair is $f(rx)-q\ell(v)$. The power series of $f$ gives $`f(rx)<r^2 f(x)`$ and

~~~math
    f(x)=q\big(\ell(v)-\ell(w)+us\big).
~~~

We claim $`r^2 f(x)<q\ell(v)`$. In fact

~~~math
 \frac{(1/r^2-1)\ell(v)+\ell(w)-us}{s}
     =\left(\frac{2\ell(v)}t-v\right)
         +s\,\frac{\ell(v)}{t^2}+\frac{\ell(w)}s-w .
~~~

At fixed $w$ the two functions of $v$ in parentheses and in the next term, before multiplication by $s$, have derivatives $K$ and $K/t$ respectively, where $K=1-2\ell(v)/\sinh^2v>0$. The sign follows from $2\ell(v)=\ln(1+\sinh^2 v)$. At $v=w$ the right side is $4\ell(w)/s-2w>0$ since strict concavity of $\tanh$ gives $`\int_0^w\tanh y\,dy>ws/2`$. This proves the claim. The objective would be negative, whereas the zero profile is available. Hence $u=h$.

## The transition and uniqueness

At $\alpha=1$ the [capacity threshold](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#the-threshold) gives $`P_1(q)>0`$. This also follows by assigning masses $\delta,1-\delta$ at $-h,0$ and taking the first derivative at $\delta=0$, which is $(2/3)^q-1+qh>0$. Thus the supremum in (2) exceeds one.

At $z=1$ the ratio in (2) is at most one. As $z\downarrow0$ its limsup is at most $`(G(h)-1)/(qh)<1`$. Indeed the numerator equals

~~~math
     -q\ell(v)+\ln\!\left(1+z\left(\frac{G(h-v)}{G(-v)}-1\right)\right).
~~~

On any subsequence where $v$ stays bounded away from zero the ratio tends to minus infinity. For $v\to0$ drop the negative term and use $\ln(1+y)\le y$. The strict bound follows from strict concavity of $G$ on $(0,h]$ and $G'(0)=q$. The maximum in (2) is therefore attained with $`0<z<1`$. By the full-width result and the point-mass calculation, (2) gives all the claimed signs and the existence of a maximizing pair up to and including $`\alpha_c`$.

For uniqueness use the [one-variable curvature calculation](strict-convexity-and-the-unique-prefix-in-the-half-sample-rate.md#a-single-maximum). Here its penalty parameter is $p=q\alpha h$. For clarity put

~~~math
 \begin{aligned}
   C(r)&=\min_{0\le v\le h}\{(1-r)\ell(v)+r\ell(h-v)\},
   \\ F_p(r)&=\min_{0\le z\le1}\{D(r\Vert z)+pz\},
   \\ M(r)&=q(hr-C(r))-F_p(r).
 \end{aligned}
~~~

Each maximizing pair gives an interior global maximum of $M$ by (6). Conversely the choices in these minima are unique for $`0<r<1`$. In particular $z$ solves $r=z+pz(1-z)$ with $`0<z<r`$. Set $a=1+p-pz$, $b=1-pz$, $c=1+p-2pz$. They are positive since $r=za$, $1-r=(1-z)b$ and $c=b+p(1-z)$. The cited derivatives, with primes in $r$, give

~~~math
 \begin{aligned}
    F_p''&=p^2/(abc),&
    (\ln F_p'')'&=\frac pc\left(\frac1a+\frac1b+\frac2c\right)
         \ge \frac{p(p+4)}{(1+p)^2}\ge\frac{25}{49},
    \\ -C''&=\frac{(s+t)^2}{1-st},&
    (\ln(-C''))'&=\frac{(3-st)(s^2-t^2)}{(1-st)^2}
        \le\frac{27}{64}.
 \end{aligned}
~~~

Here $s,t$ are from (7) with $u=h$. These bounds use $0\le s,t\le1/3$ and $p>1/6$, since $`q_*>1/2`$ by $`\sqrt{2/3}+h/2<1`$. Thus $`M''/(-C'')=q-F_p''/(-C'')`$ decreases strictly. Consequently $M'$ can only increase and then decrease, allowing either phase to be empty. This permits at most one interior local maximum of $M$. It proves uniqueness of the pair even when the zero profile ties with it.

## The slopes and the tilted samples

At a maximizing pair let $`x=x_\alpha(v,\rho)`$. By (6),

~~~math
          x=\frac{P_\alpha(q)+D(r\Vert z)}q>0 .
~~~

The two partial derivatives of the objective, at a frozen profile, are $x$ in $q$ and $-qhz$ in $\alpha$ for this pair. They are both zero for the zero profile. The right derivative of the maximum in either parameter is the largest corresponding derivative among maximizing profiles, and the left derivative is the smallest. This follows by freezing an optimizer at each end of a difference quotient and using compactness and continuity of the objective and its partial derivatives. In particular at $`\alpha_c`$ the left and right $q$-derivatives are $0,x$ and the left and right $\alpha$-derivatives are $-qhz,0$. The derivative statement at $q=1$ uses (1) for parameters on both sides of one.

Let $E$ be the set of $q$-slopes of all maximizing profiles at the limiting $\alpha,q$. In the setting of (3), for every fixed $\epsilon>0$ there is $c>0$ such that eventually

~~~math
       \nu_q\{\mathop{\mathrm{dist}}(X,E)\ge\epsilon\}\le e^{-ck},
       \qquad
       \lim\frac1k\ln\nu_q\{|X-x|<\epsilon\}=0\quad(x\in E).         \tag{10}
~~~

To prove the upper bound, select a witness $`Y=Y_{v,t}`$ attaining the maximum in (5). The exceptional event in (5) stays negligible since $X$ is bounded. Where $Y\ge X+\epsilon/4$, replacing the weight $e^{qkX}$ by $e^{qkY}$ saves a factor $e^{-qk\epsilon/4}$ in the upper bound. Sum over the list and use (3). Elsewhere $`|X-Y|<\epsilon/3`$ eventually. Profiles whose $`x_\alpha(v,\rho)`$ is at distance at least $\epsilon/3$ from $E$ lose a fixed positive amount in (1) by compactness, so their contribution is exponentially small as well.

For any remaining profile, the event on the left of (10) requires $`|Y-x_\alpha(v,\rho)|\ge\epsilon/3`$. Use the weight $e^{qkY}$ at a cost $e^{o(k)}$ by (5), and pass to independent draws at another such cost. Under the corresponding normalized product tilt, the sampled values have law $\xi$ and the mean of $Y$ is exactly $`x_\alpha(v,\rho)`$. Hoeffding's inequality for bounded $g$ gives a uniform exponential saving. This survives the sum over the list and normalization by (3).

For the second conclusion at a positive slope, the prefix event in (8) already contributes $`\exp(kP_\alpha(q)-o(k))`$ to the moment. Its part with $X\ge x+\epsilon$ has $U$-probability at most $\exp(-kD(r\Vert z)-qk\epsilon+o(k))$ by (3). Removing that part therefore leaves the same lower bound from (8) on the exponential scale. If $0\in E$, then $`P_\alpha(q)=0`$ and $`U\{X\ge\epsilon\}\le\exp(-qk\epsilon+o(k))`$. The weight is at least one on the complement. This proves (10). At coexistence these estimates leave the relative masses of the two neighborhoods undetermined.
