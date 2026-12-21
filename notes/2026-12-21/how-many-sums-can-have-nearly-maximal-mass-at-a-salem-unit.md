# How many sums can have nearly maximal mass at a Salem unit?

## A bound uniform in the degree

Let $\theta$ be a real algebraic unit with $\ln\theta=H=\ln M(\theta)$ and $0<H<\ln2$. The other conjugates have modulus at most one. In particular the argument allows Salem units, for which the [method using a homoclinic character](many-summands-and-homoclinic-characters.md#why-the-restriction-to-hyperbolic-units-matters) is unavailable.

For fixed $t>0$ let $p_N(v)$ be the probability of the sum $v$ from a Poisson number of independent signed powers of $\theta$ with mean number $Nt$. Each exponent is uniform on $0,\ldots,N-1$ and each sign is fair. The largest atom is at zero by Fourier positivity. Put

~~~math
        b_N(v)=p_N(v)/p_N(0),\qquad
        f(t)=\lim_N-\frac1N\ln p_N(0)=t-P(t).
~~~

Here $P$ is the [scalar pressure](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#two-scalar-transforms), so $f(t)\le H$. We bound the number of atoms within a specified exponential factor of the maximum.

For $0<\eta,\delta<1/2$ put $\lambda=(\delta/C)^{C/\eta}$ with an absolute sufficiently large $C$. If $f(t)\le(1-\delta)H$, then

~~~math
 \boxed{\begin{aligned}
   \limsup_N \frac1N\ln\#\{v:b_N(v)\ge e^{-\lambda HN}\}
                                  &\le\eta H,
   \\ \limsup_N \frac1N\ln\sum_v b_N(v)^m
                                  &\le\eta H
                                      \qquad(m\ge1+1/\lambda).
 \end{aligned}}                                                       \tag{1}
~~~

The second line allows all real $m$ in the indicated range. In particular for each fixed $\theta,t$ there is a dichotomy,

~~~math
  \boxed{\displaystyle
       \lim_{m\to\infty}\limsup_N\frac1N\ln\sum_v b_N(v)^m
           =\begin{cases}0 & f(t)\lt H,\\ H& f(t)=H.\end{cases}}         \tag{2}
~~~

For the first case use (1) at arbitrary $\eta$. For the second the upper bound follows from $\sum_v b_N(v)=1/p_N(0)$. A fixed sufficiently large multiple of $N$ jumps suffices to capture at least half the mass. Their sums have absolute value at most $O_t(N)\theta^N$ and modulus at most $O_t(N)$ in each other embedding. Distinct readings are separated on the real line by at least $(C_t N)^{1-d}$ for $d=\deg\theta$, by the algebraic norm. Thus at most $e^{NH+o(N)}$ possibilities carry this mass. Hölder gives the matching lower bound for every fixed $m\ge1$.

## Why sums of translates are relevant

For a Haar character $\chi$ of $\mathbb Z[\theta]$ tilt its law by the density proportional to

~~~math
                 \exp\left(t\sum_{i\lt N}\Re\chi(\theta^i)\right).
~~~

Fourier inversion gives $b_N(v)$ as the tilted mean of $\Re\chi(v)$. Under nonnegative tilts any two character cosines have [nonnegative covariance](intervals-and-selected-powers-at-the-half-bit-bound.md#positive-correlations-and-the-interval-estimates). The sum-of-squares argument works on the torus since $(a,b)\mapsto(a+b,a-b)$ is onto and preserves Haar probability. Increasing any tilt therefore increases each coefficient weakly. In particular for $0\le j\le N'-N$,

~~~math
         b_{N'}(\theta^j v)\ge b_N(v),\qquad
          \frac{b_{N'}(v+w)+b_{N'}(v-w)}2\ge b_{N'}(v)b_{N'}(w).
                                                                         \tag{3}
~~~

For the first inequality start with the tilt on $[j,j+N)$ and use that multiplication by the unit preserves Haar probability on the dual. The second is the product formula for cosines.

Suppose along a sequence there are at least $e^{\eta HN}$ values in the first line of (1). Denote the set by $D$. They all have representatives with at most $C_t N$ jumps, taking $C_t$ sufficiently large by the Poisson tail, since $p_N(0)\ge e^{-tN}$. Thus the real line length and separation estimates above apply to $D$.

We will construct shifts $j_i\in[0,N'-N]$ and jointly random $Y_i\in D$, $1\le i\le M$, where $N'=\lceil 32/\delta\rceil N$ and $M\le(C_1/\delta)^{C_1/\eta}$ is bounded independently of $N$. For **every** fixed vector of signs,

~~~math
       \sup_y\Pr\left(\sum_{i=1}^M \sigma_i\theta^{j_i}Y_i=y\right)
                    \le\exp\big(-(1-\delta/2)HN'\big).                \tag{4}
~~~

Given this, average over independent fair signs, independently of the $Y_i$. Iterating (3) at fixed values of all $Y_i$ yields

~~~math
 \begin{aligned}
      e^{-M\lambda HN}
        &\le\mathbb E\, b_{N'}\left(\sum_i\sigma_i\theta^{j_i}Y_i\right)
        \\ &\le \exp\big(-(1-\delta/2)HN'\big)/p_{N'}(0).
 \end{aligned}
~~~

The right side is at most $\exp(-(\delta/2-o(1))HN')$. Choosing $C$ large enough gives a contradiction. This proves the first bound of (1). In the sum of powers the remaining terms contribute at most $e^{-(m-1)\lambda HN}/p_N(0)$, proving the second bound.

## A binary tree with prescribed digit gaps

Take a small parameter $u=c\delta$ with $c>0$ an absolute constant to be fixed, put $L=\lceil100/u\rceil$ and choose an integer base $B=\lceil L^{100/\eta}\rceil$. Read the elements $y\in D$ from left to right in the base-$`B`$ expansion of

~~~math
             \lfloor S(y-\min D)\rfloor,\qquad S=(C_t N)^{d-1},
~~~

increasing $C_t$ if necessary so the integers are distinct. Use leading zeros for a common length $l=HN/\ln B+o(N)$, which suffices by the diameter estimate. Fix the residue modulo $L$ of every digit, keeping a most populated class. This leaves at least $e^{\eta HN}L^{-l}\ge e^{\eta HN/2}$ words for large $N$.

In the tree of these words, a schedule prescribes a set of digit levels and one ordered pair of digits $a<b$ at each of them. It is realizable if at prescribed levels we can branch by the two stated digits, while at every skipped level choosing one digit as a function of the preceding path, so that all paths reach retained words. There are at least as many realizable schedules as leaves. Indeed at a node take the union of the sets of schedules of its children. Each schedule belonging to $r$ children can also be preceded by a branch at this node with any of the $\binom r2$ corresponding pairs. The inequality $1+\binom r2\ge r$ and induction prove the claim.

Some realizable schedule therefore has at least $\eta l/10$ branches along each path. Otherwise the total number would be at most $2^l B^{2\eta l/10}<e^{\eta HN/2}$ for large $N$. Fix such a tree. Each branch, at the digit multiplying $B^h$, has a nominal gap

~~~math
                      D_h=(b-a)B^h/S .
~~~

For any fixed preceding path, **all** continuations through the two children have real differences between $(1-1/L)D_h$ and $(1+1/L)D_h$, since $b-a\ge L$. This also holds for the difference of their conditional means under any two continuation laws. The gaps in descending order decrease by at least a factor $L$ at each step. They lie between $e^{-o(N)}$ and $e^{HN+o(N)}$.

## Covering scales with finitely many shifts

Consider the target sizes $B^r$ for integers $r$ in the range

~~~math
                   2 HN\le r\ln B\le H(N'-2N).
~~~

There are $(H(N'-4N)/\ln B)+O(1)$ of them. A shift $j$ covers such a size if for some branch

~~~math
                         B^r\le\theta^j D_h\le3B^r.
~~~

For a fixed size each branch supplies at least $c_1/H$ allowed integer shifts in $[0,N'-N]$. Indeed the log interval has length $\ln3>H$ and both endpoints fit for large $N$ by the margins. These shift sets are disjoint over branches since $L>3$. Thus a uniform shift covers a given size with probability at least $c_2\eta\delta/\ln B$ for absolute $c_2>0$. With

~~~math
          T=\left\lceil C_2(\ln B)\ln(16/\delta)/(\eta\delta)\right\rceil
~~~

independent shifts the expected missing fraction is at most $\delta/16$. Fix a choice missing at most this fraction and assign each covered size to one such shift and branch. For each individual shift the assignments use distinct branches in their natural order.

List the covered sizes in decreasing order $R_1,\ldots,R_J$. For large $N$,

~~~math
        J\ln B\ge (1-\delta/4)HN',\qquad R_i/R_{i+1}\ge B .           \tag{5}
~~~

Take $K=B^6$ copies of the tree for each of the $T$ shifts. The total $M=KT$ fits the claimed bound. For the assignment of $R_i$ put $A_i=\theta^j D_h/R_i\in[1,3]$. At that branch use fresh independent fair choices in the first $\lfloor K/A_i^2\rfloor$ copies of the assigned shift. At all unused branches follow the smaller digit. The retained skipped levels already have deterministic rules. At the end each copy gives a random element of $D$. The choice of the number of copies per level equalizes the conditional variances to high accuracy. All the rules are independent of the exterior signs $\sigma_i$ in (4).

## A conditional concentration inequality

Here is the one-step estimate used at every selected scale. Let $Z=\sum_h a_h\varepsilon_h$ with independent fair signs, $|a_h|\le4/\sqrt K$ and $V=\sum_h a_h^2\in[1-u,1+u]$. Set $v=1+5u$ and $F(x)=\exp(-x^2/(2v))$. Uniformly for real $x$ and $b\ge B$,

~~~math
         \mathbb E F(b(x-Z))\le \frac{1+C_3u}B F(x)                  \tag{6}
~~~

for an absolute $C_3$. The near-unit numerator matters when covering many scales.

It suffices to take $b=B$. Tilt the independent signs by $e^{aZ}$, with $a=x/(V+v/B^2)$. Completing the square and using $\mathbb E e^{aZ}\le e^{Va^2/2}$ gives

~~~math
   \mathbb E F(B(x-Z))
      \le e^{-x^2/(2(V+v/B^2))}
              \mathbb E_a F\big(B(x-av/B^2-Z)\big).                  \tag{7}
~~~

When $|x|>B$ the first factor is at most $F(x)/B$ since $v-V-v/B^2\ge3u$ and $u B^2\gg\ln B$ by the choice of base.

Otherwise $|a|\le2B$. The tilted characteristic function has modulus

~~~math
      |\mathbb E_a e^{\mathrm i w Z}|
           =\prod_h\left(1-\frac{\sin^2(w a_h)}{\cosh^2(a a_h)}\right)^{1/2}.
~~~

On $|w|\le B^2$ this is at most $\exp(-(1-O(u))w^2/2)$ since $|w a_h|\le4/B$, $|a a_h|\le8/B^2$ and $V\ge1-u$. By the Gaussian Fourier formula the second factor in (7) is bounded above by

~~~math
       \frac{\sqrt v}{B\sqrt{2\pi}}
                 \int_{\mathbb R} e^{-v w^2/(2B^2)}
                                |\mathbb E_a e^{\mathrm i w Z}|\,dw
                        \le \frac{1+O(u)}B .
~~~

Indeed beyond $B^2$ the Gaussian alone gives an exponentially small integral. This proves (6).

## Separating the sums

Fix the exterior signs and let $Y$ denote their signed sum of shifted tree outputs as in (4). Let $M_i$ be the conditional expectation of $Y$ after revealing all fair choices through level $i$, starting with $M_0=\mathbb E Y$. Put $s_i=R_i\sqrt K/2$. Conditional on the past,

~~~math
                      Z_i=(M_i-M_{i-1})/s_i
~~~

is a sum of independent fair signs with coefficient magnitudes in $[(1-1/L)A_i/\sqrt K,(1+1/L)A_i/\sqrt K]$ for the active copies. Indeed the conditional expectation in a copy changes by half the difference between the two child means, and choices in distinct copies are independent. By the prescribed number of active copies, these coefficients satisfy the hypotheses of (6), including the variance bound after rounding.

For a real target $y$ set $x_i=(y-M_{i-1})/s_i$, and set $s_{J+1}=s_J/B$. Then $x_{i+1}=(s_i/s_{i+1})(x_i-Z_i)$. Apply (6) successively. Since $M_J=Y$, we find

~~~math
         \Pr(Y=y)\le\mathbb E F(x_{J+1})
                  \le\left(\frac{1+C_3u}{B}\right)^J .
~~~

By (5) and a sufficiently small absolute choice of $c$ in $u=c\delta$, this proves (4). In particular, no restriction on the signs was introduced by the separation argument.

## The exact threshold for many summands

Fix $0<s<\beta<1$. At a reducing prime $p$ choose any image $x$ of $\theta$, put $n=\lceil\log_2p\rceil$, and form the set

~~~math
      A=\left\{u\bmod p:sn\le
       \left|\sum_{i=0}^{n-1}e^{2\pi\mathrm i u x^i/p}\right|
       \le\beta n\right\}.
~~~

Let $N_m(A)$ count ordered zero-sum $m$-tuples from $A$. Use the [two pressure formulas](many-summands-and-homoclinic-characters.md#the-fourier-moment-for-the-cost) for the limits at this fixed unit,

~~~math
 I(s)=\lim_{p\to\infty}\frac1n\ln\frac p{|A|},\qquad
 J_m(s)=\lim_{p\to\infty}\frac1n\ln\frac{|A|^{m-1}}{N_m(A)} .
~~~

In particular $I(s)=\sup_{t\ge0}(st-P(t))$. We now display the tilt in the notation $b_{N,t}$. For integers $m\ge3$ put

~~~math
 A_m(t)=\lim_N\frac1N\ln\sum_v b_{N,t}(v)^m .
~~~

The joint pressure is $Q_m(t)=mP(t)+A_m(t)$. Thus

~~~math
 I(s)-J_m(s)=\inf_{t\ge0}\big\{m(I(s)-st+P(t))+A_m(t)\big\}.         \tag{8}
~~~

Both terms are nonnegative and $A_m(t)\le f(t)\le H$. Write $J_\infty(s)$ for the limit of $J_m(s)$ along even $m$, which exists by the finite Fourier formula for even orders. The same limit holds over all integers. In fact the infimum for $m+1$ is at most $(1+1/m)$ times that for $m$, since $A_{m+1}\le A_m$. Apply this in both steps between consecutive even indices.

If $f(t)<H$ for all finite $t$, set $s_c=1$. Otherwise let $t_c$ be the first $t$ with $f(t)=H$ and set $s_c=P'_-(t_c)$. The function $f$ is continuous and nondecreasing, so $P(t)=t-H$ for $t\ge t_c$. We claim

~~~math
 \boxed{\begin{aligned}
     J_\infty(s)&=I(s) &&(0\lt s\le s_c,\ s<1),
     \\ J_m(s)&\le \frac{1-s}{1-s_c} I(s_c)
                =I(s)-H\frac{s-s_c}{1-s_c}
                        &&(s_c\lt s<1,\ m\ge3).
 \end{aligned}}                                                       \tag{9}
~~~

For $s<s_c$ every supporting parameter $t$ with $I(s)=st-P(t)$ has $f(t)<H$. Such a parameter exists since $st-P(t)\le H-(1-s)t$. Now use (2) and (8). More quantitatively if $f(t)\le(1-\delta)H$ at any supporting parameter, (1) gives

~~~math
        I(s)-J_m(s)\ll H\,\frac{\ln(C/\delta)}{\ln m}
                        \qquad(0<\delta<1/2).
~~~

This follows by solving the condition on $m$ for $\eta$, using the trivial bound $H$ if necessary. Whenever $J_\infty(s)=I(s)$ the normalized log ratio also converges to $I(s)$ for **any** even $m=m(p)\to\infty$ at the fixed unit, by the same finite Fourier comparison.

When $s_c<1$, duality gives $I(s)=H-(1-s)t_c$ on $[s_c,1]$, taking limits at the right endpoint. Here $J_m$ is convex, since $(m-1)I+J_m$ is convex and $I$ is affine. The joint cost is at most $(m-1)H$ by small boxes, and $J_m\ge0$ by counting the first $m-1$ entries. Consequently $J_m(1)=0$. The chord from $s_c$ to $1$ and $J_m(s_c)\le I(s_c)$ give the second line of (9).

## The endpoint by changing the tilt after addition

Suppose $s_c<1$. We have $s_c>0$ since $P(0)=0$ and $P(t_c)\ge\ln I_0(t_c)>0$ by retaining the constant terms of the individual exponential factors. Here $I_0$ is the modified Bessel function. Fix $0<\eta<1/2$ and choose $0<\delta<1/2$ so that

~~~math
              D_*=(1-\delta/2)H-I(s_c)>0 .
~~~

This choice is possible since $I(s_c)\le s_c H$. Keep $\delta$ fixed as $t$ increases to $t_c$. For $t_c/2\le t<t_c$ put $h=t_c-t$. For some $c_\eta>0$ depending on the unit we claim

~~~math
     \limsup_N\frac1N\ln
       \#\{v:b_{N,t}(v)\ge e^{-c_\eta hN}\}\le\eta H .               \tag{10}
~~~

Suppose the set reaches size $e^{\eta HN}$ along a subsequence. Take $c_\eta\le1$, so all its values have representatives with $O_{t_c}(N)$ jumps. Apply (4) with this set and our fixed $\delta$. Denote by $\pi$ the law of the shifted sum after averaging over the exterior signs, and by $\widehat\pi$ its Fourier transform on the character torus. Then $|\widehat\pi|\le1$ and

~~~math
          \int|\widehat\pi|^2=\sum_y\pi(y)^2
                \le e^{-(1-\delta/2)HN'} .
~~~

Let $Z_{N'}(t)=\int e^{tV_{N'}}$ with $V_{N'}=\sum_{i<N'}\Re\chi(\theta^i)$. Apply (3) first. Then apply Hölder with exponents $t_c/t$ and $t_c/h\ge2$ to the whole sum,

~~~math
   e^{-M c_\eta hN}
       \le\frac{\int e^{tV_{N'}}\widehat\pi}{Z_{N'}(t)}
       \le\frac{Z_{N'}(t_c)^{t/t_c}}{Z_{N'}(t)}
                     \left(\int|\widehat\pi|^2\right)^{h/t_c}.
~~~

The log of the last bound divided by $N'$ is at most

~~~math
    \frac{t}{t_c}P(t_c)-P(t)-\frac h{t_c}(1-\delta/2)H+o(1)
                   \le -\frac h{t_c}D_*+o(1),
~~~

using the supporting line at $t_c$ of slope $s_c$. The upper bound for $M$ depends only on $\eta,\delta$. Choosing $c_\eta$ so that $`M c_\eta<D_*/(2t_c)`$ gives a contradiction at each fixed $h>0$. This proves (10).

Splitting the sum of powers at the cutoff in (10) gives
$`A_m(t)\le\max\{\eta H,H-(m-1)c_\eta h\}`$. Take $h=a/m$ with $a>2H/c_\eta$ fixed. In (8) at $s=s_c$ the first term tends to zero since

~~~math
    m\big(P(t_c-a/m)-P(t_c)+s_c a/m\big)=o(1).
~~~

The second term is at most $\eta H$ for large $m$. Let $\eta$ decrease to zero to finish (9). The argument uses no bound on the rate of convergence to the left derivative.
