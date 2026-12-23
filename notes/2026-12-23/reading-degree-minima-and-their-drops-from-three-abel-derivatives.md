# Reading degree minima and their drops from three Abel derivatives

An Abelian estimate recovers a clipped degree minimum from the coefficients of one series of finite cyclic counts. In the other direction, the first derivative order at which the top term of a partial sum contributes half the mass detects a **relative drop** in that minimum. The change in the ratio of successive derivatives at this one place is enough. All derivatives below are divided by factorials.

## A test using only rational numbers

At width $m\ge16$ set

~~~math
 d(m)=\lfloor\sqrt{\log_2 m}\rfloor,\qquad
 n=m\lceil\log_2(2m)\rceil^4,\qquad q=\frac{999999}{1000000}.
~~~

Take all $n$-bit primes $p$, multipliers $x$ of order in $(\sqrt p,(p-1)/2]$, and sets $`0\in C=-C\subseteq\mathbb F_p`$ with

~~~math
         2^{m-1}\le |C|\le 2^m,\qquad
                 |C+C|\le (2^{d(m)}+1/2)|C|.
~~~

Let $`b_m`$ be the largest of $q^m$ and the fractions

~~~math
        \frac{1}{|C|}\left|\bigcap_{i=0}^m x^{-i}(C-a_i)\right|
          \qquad(a_0,\ldots,a_m\in\mathbb F_p).
~~~

Take $`b_m=q^m`$ for $`0\le m<16`$. For each integer $D\ge 4$ form the polynomial with these coefficients through $T=2^{(D+1)^2}$. Put

~~~math
  U_j=\sum_{m=j}^T\binom mj b_m,\qquad
         \pi_j=\frac{\binom Tj b_T}{U_j},\qquad
         R_j=\frac{U_{j+1}}{U_j}.
~~~

Find the first $i$ with $`\pi_i\ge1/2`$. If $1\le i\le\lfloor T/4\rfloor$, take $j=i-1$ and set

~~~math
             \boxed{\displaystyle
               J_D=\max\left(0,\ \frac{U_{j+2}U_j}{U_{j+1}^2}-1\right).}
                                                                        \tag{1}
~~~

Otherwise set $`J_D=0`$. Existence of $i$ follows from $`\pi_T=1`$, and monotonicity proved below permits binary search. The test uses only counts, rational arithmetic and integer comparisons.

**Theorem.** Let $`A_l(x)=\sum_{u=0}^{l-1}\{0,x^u\}`$ in a prime cycle. Then

~~~math
 \boxed{\begin{aligned}
   &\text{There is an absolute }c>0\text{ with }|A_l(x)|\ge e^{cl}
       \text{ for all sufficiently large primes }p,
   \\ &\quad l=\lceil\log_2 p\rceil,\quad\text{and every }x\text{ with }\mathop{\mathrm{ord}}_p(x)\ge l
       \qquad\Longleftrightarrow\qquad
                        \sum_{D\ge4} J_D<\infty .
 \end{aligned}}                                                        \tag{2}
~~~

In particular, a bound $`J_D=O(1/\ln T)`$ would suffice. The summability in (2) is open. The cutoff $d(m)$ is chosen so that a single degree controls the whole range of contributing terms before the last one. The test concerns this new series of counts of starts for a single word. The [earlier orbit series](controlling-the-abel-derivative-ratios-by-two-nearby-degrees.md) uses a different denominator and has different estimates.

## The size of a jump

Let $`H_D`$ be the least positive log Mahler measure of an algebraic unit of degree at most $D$, and set

~~~math
      h_D=\min(-\ln q,H_D),\quad s_D=1-e^{-h_D},\quad
                      \delta_D=1-h_{D+1}/h_D.
~~~

For all sufficiently large $D$ and some absolute $`c_0>0`$ we have

~~~math
 \begin{aligned}
       \delta_D\lt D^{-2}&\quad\Longrightarrow\quad J_D=O(D^{-2}),
       \\ \delta_D\ge D^{-2}&\quad\Longrightarrow\quad J_D\ge c_0\delta_D .
 \end{aligned}                                                         \tag{3}
~~~

More precisely, along any sequence with $`\delta_D\ge D^{-2}`$ and $`\delta_D\to0`$,

~~~math
          \boxed{\displaystyle
          J_D\sim \frac{h_D}{2s_D(1-s_D)}\,\delta_D .}                 \tag{4}
~~~

If $`H_D\to0`$ the multiplier on the right tends to $1/2$. The square root in the displacement of the derivative order below is important. Squaring that displacement to obtain a variance recovers a first power of the drop.

Indeed $`\inf_D h_D>0`$ is equivalent to $`\sum_D\delta_D<\infty`$, by the product of $`1-\delta_D`$. If the sum converges then the drops tend to zero and (3)–(4) imply summability of $`J_D`$. If it diverges the terms below $D^{-2}$ have finite sum and the second line of (3) forces divergence of $`\sum J_D`$. This proves (2) once we have (3)–(4), by the [two directions relating ordinary growth and the unit minima](many-starts-for-one-word-and-a-single-translate-intersection.md#consequence-for-the-uniform-bound).

## The coefficient estimate and an Abelian limit

The [matching estimate (7)](many-starts-for-one-word-and-a-single-translate-intersection.md#matching-the-bound-at-an-exact-integer-degree) applies in its classical range, since $d(m)\le(\ln n)/(8\ln\ln n)$ eventually. Clipping at the smaller value $-\ln q$ preserves its error. For $J=2^{D^2}$ and $`J\le m<T`$ it gives

~~~math
    |\ln b_m+mh_D|\le E_D,\qquad
    |\ln b_T+Th_{D+1}|\le E_D,\qquad E_D=C D^3(\ln D)^3               \tag{5}
~~~

for a sufficiently large absolute $C$. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and finiteness in bounded degree give $`h_D\gg(\ln D)^{-3}`$. Hence $`b_m\le\exp(-c m/(\ln\ln m)^3)`$ for all large $m$ and an absolute $c>0$.

For $`F(z)=\sum b_m z^m`$ define $`V_j=F^{(j)}(1^-)/j!=\sum_{m\ge j}\binom mj b_m`$. All these limits are finite by the decay just obtained. We have

~~~math
          \boxed{\displaystyle
              \frac{V_{J+1}}{V_J}=\frac1{e^{h_D}-1}
                                +O(D^2/\sqrt J).}                     \tag{6}
~~~

The same formula holds if both sums end at $M=J(D+1)^2$. Thus one can read a clipped degree minimum with vanishing **absolute** error in its transformed value, at every sufficiently large $D$.

For the proof write $`h=h_D`$, $`s=s_D`$. Compare the probability law with weights $`\binom mJ b_m`$ to the one with weights $\binom mJ e^{-mh}$, denoted by $`P_h`$. The latter has normalizing constant

~~~math
             Z_J(h)=e^{-Jh}s^{-J-1}.
~~~

In both sums the tail $m>M$, even multiplied by $1+m$, is $O(\exp(-c' M/(\ln D)^3))$. Indeed $m/(\ln\ln m)^3$ dominates $J\ln(em/J)$ there. Their ratio tends to infinity at $M$ and increases thereafter by logarithmic differentiation. Use half the remaining exponential decay at $M$ and sum the other half. Each normalizer is at least $e^{-J}$ by the term $m=J$. Thus it suffices to compare the actual law truncated at $M$ with the full $`P_h`$.

Call this truncated law $Q$ and let $u$ be its mean of $(m-J)/(J+1)$, the desired truncated ratio. Since $`M<T`$, (5) gives relative entropy $`D_{\rm KL}(Q\Vert P_h)\le 2E_D+o(1)`$ by comparing weights and normalizers. With $v=1/(e^h-1)$ the [geometric law comparison](controlling-the-abel-derivative-ratios-by-two-nearby-degrees.md) gives

~~~math
       \frac{2E_D+o(1)}{J+1}\ge
           u\ln(u/v)-(1+u)\ln((1+u)/(1+v))
          \ge\frac{(u-v)^2}{2(1+\max(u,v))^2}.
~~~

For the first inequality subtract the nonnegative relative entropy against the geometric tilt with mean $u$ in that coordinate, using the formula for $`Z_J`$. For the second use the second derivative $1/(u(1+u))$. Absorb the resulting multiple of $`|u-v|`$ on the right to obtain $`|u-v|\ll (1+v)\sqrt{E_D/J}`$. Since $v\ll(\ln D)^3$, this proves (6).

## Locating the half-mass crossing

For the rest of the proof use the polynomial through $T$, and abbreviate $`h=h_D`$, $`h'=h_{D+1}`$, $`s=s_D`$, $`\delta=\delta_D`$. At each order $j$ put probability proportional to $`\binom mj b_m`$ on the integers from $j$ to $T$. Denote expectation by $`\mathbb E_j`$. Passing to $j+1$ tilts by $Y=m-j$. In particular

~~~math
             R_j=\mathbb E_j Y/(j+1),\qquad
      \frac{\pi_{j+1}}{\pi_j}=\frac{T-j}{\mathbb E_j Y}\ge1.         \tag{7}
~~~

At $`j_0=\lceil T/D\rceil`$ we have $`\pi_{j_0}=o(1)`$. Indeed $`U_{j_0}\ge q^{j_0}`$, whereas the numerator has log at most $`j_0\ln(eT/j_0)-Th'+E_D`$, with $h'\gg(\ln D)^{-3}$. Thus any selected $j=i-1$ is at least $`j_0`$, and (5) controls every coefficient used since $`J<j_0`$ eventually.

For $`j_0\le j\le T/4`$ define

~~~math
     y=j/T,\quad
     A=\mathbb E_j[m\mid m\lt T],\quad
     N=\min(T-1,\lfloor j/s\rfloor),\quad
     w_m=\binom mj e^{-mh}.
~~~

The largest weight on the left of $T$ is $`w_N`$. In fact the log ratios
$`\ln(w_m/w_{m-1})=\ln(1-s)-\ln(1-j/m)`$ decrease with derivative $-j/(m(m-j))\le-j/T^2$. Summing from the mode gives

~~~math
       \ln(w_N/w_m)\ge \frac{j}{2T^2}|m-N|(|m-N|-1)
                    \qquad(j\le m\lt T).
~~~

By (5) the conditional probability of $`|m-N|>T^{2/3}`$ is at most $`T\exp(2E_D-c T^{1/3}/D)`$. In particular, uniformly in this range,

~~~math
          |A-N|\ll T^{2/3},\qquad
          \mathop{\mathrm{Var}}_j(m\mid m\lt T)\ll T^{4/3}.                \tag{8}
~~~

Write $\mathcal K(y,s)=y\ln(y/s)+(1-y)\ln((1-y)/(1-s))$ and set

~~~math
            B(y,s)=\begin{cases}
                     \mathcal K(y,s)&y\le s,
                     \\ 0&y>s.
                    \end{cases}
~~~

The odds satisfy

~~~math
    \ln\frac{\pi_j}{1-\pi_j}=
           T\big(h-h'-B(y,s)\big)+O(E_D+\ln T).                     \tag{9}
~~~

Indeed the log of the left sum is $`\ln w_N+O(E_D+\ln T)`$, while the endpoint has log $`\ln w_T+T(h-h')+O(E_D)`$. For $y\le s$, use

~~~math
             \ln w_m=-j\ln s-jh-m\mathcal K(j/m,s)+O(\ln T)
~~~

at $m=T,N$. This follows from the binomial probability at its mode for parameter $j/m$, between $1/(m+1)$ and one. At $N$ the entropy term times $N$ is $O(1)$ since $`|j-sN|\le s`$ and $\mathcal K(u,s)\le(u-s)^2/(s(1-s))$ by $\ln t\le t-1$. For $y>s$ use $`w_T/w_{T-1}=(1-s)/(1-y)`$ directly.

At $j=\lfloor T/4\rfloor$, (9) shows that if there is no selected index then $`h-h'\ll(E_D+\ln T)/T`$. Otherwise take $j=i-1$. The tilt multiplies the odds by $(T-j)/(A-j)$. By (8) we have $A-j\gg T/D$, since $s\le10^{-6}$ and $`j\ge j_0`$. Hence the log odds at this $j$ are between $-O(\ln D)$ and zero. We conclude

~~~math
          \boxed{\displaystyle
                h\delta=B(y,s)+O((E_D+\ln T)/T).}                   \tag{10}
~~~

In particular the crossing necessarily occurs in the specified range when $\delta\ge D^{-2}$.

## From the crossing to a single ratio jump

At a selected $j$, set $`\pi=\pi_j`$ and $a=1-A/T$. For $0\le y\le s$, the second derivative in $y$ of $\mathcal K$ is $1/(y(1-y))$ on the interior. Taylor's formula and the upper bound used in (9) give

~~~math
       \frac{(s-y)^2}{2s}\le\mathcal K(y,s)
                           \le\frac{(s-y)^2}{s(1-s)} .
~~~

Since $s\le h\le s/(1-s)$, (8) and (10) imply

~~~math
      a=(1-y/s)_+ +O(T^{-1/3}),\qquad
      a\ll D^{-1}\ \text{if }\delta\lt D^{-2},\qquad
      a\asymp\sqrt\delta\ \text{if }\delta\ge D^{-2}.                \tag{11}
~~~

The error in (10) divided by $h$ is smaller than every inverse power of $D$.

Two exact identities finish the argument. With $`\mu=\mathbb E_jY`$ we have

~~~math
 \begin{aligned}
    \frac{R_{j+1}}{R_j}
       &=\frac{j+1}{j+2}
             \left(1+\frac{\mathop{\mathrm{Var}}_j Y}{\mu^2}
                              -\frac1\mu\right),
    \\ \mathop{\mathrm{Var}}_jY
       &=(1-\pi)\mathop{\mathrm{Var}}_j(m\mid m\lt T)+\pi(1-\pi)a^2T^2 .
 \end{aligned}                                                        \tag{12}
~~~

The first uses the tilt by $Y$, and the second conditions on the last term. Here $\mu\gg T/D$. For $`\delta<D^{-2}`$ we have $\mu\gg T$ since $j\le T/4$ and $A/T=1-O(1/D)$. Equations (8), (11) and (12) give the first line of (3).

Suppose $\delta\ge D^{-2}$. For $\pi\ge1/4$, the second identity gives $`\mathop{\mathrm{Var}}_jY/\mu^2\gg\delta`$ since $`\pi<1/2`$ and $\mu\le T$. For $`\pi<1/4`$ the tilt gives

~~~math
    1/4\le\pi_{j+1}-\pi_j
         =\frac{\mathop{\mathrm{Cov}}_j(Y,\mathbf1_{m=T})}{\mu}
         \le\frac{\sqrt{\mathop{\mathrm{Var}}_jY}}{2\mu}.
~~~

Thus (12) proves the second line of (3) in both cases.

Finally let $\delta\ge D^{-2}$ tend to zero. Now $y/s\to1$ from below, so the second derivative throughout $[y,s]$ is $(1+o(1))/(s(1-s))$. Equations (8) and (10) yield

~~~math
           a^2\sim 2(1-s)h\delta/s .
~~~

The multiplier of the odds is $1+O(a)$, forcing $\pi=1/2+O(a)$ at the crossing. Also $\mu/T=1-y-(1-\pi)a\sim1-s$. Substitution in (12) proves (4).

## A bounded test using just two derivatives

Use the same crossing and put $`W_D=0`$ when no index is selected. Otherwise set

~~~math
       W_D=\left(1-\frac{\pi_j}{\pi_{j+1}}\right)^2
           =\left(1-\frac{(j+1)U_{j+1}}{(T-j)U_j}\right)^2 .
~~~

By (7) this is exactly $((1-\pi)a/(1-y))^2$. Thus $`0\le W_D\le1`$, and (11) gives $`W_D\asymp\delta_D`$ for $`\delta_D\ge D^{-2}`$ and $`W_D\ll D^{-2}`$ otherwise. It follows that

~~~math
    \boxed{\displaystyle
       \inf_D H_D>0\quad\Longleftrightarrow\quad
        \sum_{D\ge4}W_D<\infty,\qquad
        \sum_{4\le D\le L}W_D\ll 1+\ln\ln L.}                         \tag{13}
~~~

Indeed $`\sum_{4\le D\le L}\delta_D\le\ln(h_4/h_{L+1})`$ and $`h_{L+1}\gg(\ln L)^{-3}`$. In particular it would suffice to show that the fraction of mass in the top term changes by $O(1/\sqrt{\ln T})$ **relative to its new value**, at the one step where it first reaches half. The estimate on the right of (13) still allows an unbounded sum.
