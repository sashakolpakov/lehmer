# Two terms of the Abel minimum and a Tauberian bound for individual lengths

The match fraction $J(j)$ uses the first $j$ powers in order. We prove that the **sum of all its shortfalls** from an explicit normal curve is bounded by an absolute constant. If uniform exponential subset growth fails, examples exist for which the sum of the absolute errors is bounded as well. Both bounds are independent of the length of the list.

This gives two terms of a minimum involving the [Abel average of matches](the-abel-average-of-integer-matches-and-the-one-third-power.md#finite-summation-and-the-two-directions-of-comparison) under failure of growth. The price for individual translations here uses square roots of counts. The optimal coefficient for the earlier price $D$ remains open.

## The finite statistic

Take any odd prime $p$ and $y$ of order at least $n=\lceil\log_2 p\rceil$. Use the [integer counts](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) $F_s(x),Z,J(j)$ and $J(0)=1$. For a list of $N$ powers define the rate

~~~math
 \begin{aligned}
      e_i&=1-Z^{-1}\sum_{s,x}\sqrt{F_s(x)F_s(x+y^i)},
      \\ b_i&=8e_i-2\left(1-Z^{-1}\sum_{s,x}\sqrt{F_s(x)F_s(x+2y^i)}\right),
      \\ E&=\max_{0\le i\lt N}\max\left(e_i,\frac{\sqrt{b_i}}4\right).
 \end{aligned}
~~~

Equivalently, $e_i$ is half the squared first difference and $b_i$ the squared centered second difference of $\sqrt{F_s(x)/Z}$ in direction $y^i$, summed over both indices. Only single powers and their doubles enter $E$. The denominator four allows $b_i\le16E^2$, compared to the [coefficient twelve](a-second-difference-bound-at-the-minimum-match-count.md#computing-the-coefficient-for-ordinary-returns-under-failure-of-growth) in the construction below.

Let $G(u)=2\Phi(-\sqrt u)$, with $\Phi$ the standard normal distribution function.

**Theorem 1.** At every prime for every $N\ge1$,

~~~math
         \boxed{\displaystyle
             \sum_{j=0}^N (G(jE)-J(j))_+\ll 1 .}                    \tag{1}
~~~

If uniform exponential ordinary subset growth fails, then for every sufficiently small $h>0$ and every positive integer $N$ there are arbitrarily large primes with eligible multipliers such that

~~~math
         \boxed{\displaystyle
               E=h+O(h^{3/2}),\qquad
               \sum_{j=0}^N |G(jE)-J(j)|\ll 1 .}                    \tag{2}
~~~

The constants do not depend on $N$ or $h$. We can require $n>N$.

## The Abel minimum

For $0<t<1$ set $N=\lceil1/t\rceil$, using this $N$ to define $E$. Write

~~~math
 \begin{gathered}
      A(t)=t\sum_{j\ge0}(1-t)^j J(j),\qquad
      V(t)=2\sqrt{E/\pi}+A(t),
      \\ K_*(t)=\liminf_{p\to\infty}\min_{y} V(t),\qquad
                         \rho=(t/\pi)^{1/3}.
 \end{gathered}
~~~

The minimum uses the same order restriction. The Abel sum can be evaluated by the [finite geometric series on the prime cycle](the-abel-average-of-integer-matches-and-the-one-third-power.md#finite-summation-and-the-two-directions-of-comparison).

**Theorem 2.** At every prime as $t\downarrow0$,

~~~math
     \boxed{\displaystyle V(t)\ge 3\rho-\tfrac32\rho^2-O(t).}        \tag{3}
~~~

If uniform growth fails then

~~~math
     \boxed{\displaystyle K_*(t)=3\rho-\tfrac32\rho^2+O(t).}         \tag{4}
~~~

Thus a gain above $3\rho-\tfrac32\rho^2$ of arbitrarily many multiples of $t$, along any sequence tending to zero, suffices for uniform growth. This gain remains open. Conversely uniform growth bounds $D$ below by the [one-bit comparison](a-power-saving-test-using-only-matches-between-binary-subsets.md#why-growth-gives-a-fixed-margin), and $D^2\le 2e_0\le2E$ by Cauchy–Schwarz. Then $`K_*(t)`$ is bounded below by a positive constant.

## Summing the negative errors

For the first $j$ directions the two sums of the [normal tail inequality](a-normal-tail-lower-bound-for-matched-subsets-in-an-abelian-group.md#two-quantities-from-individual-directions) satisfy $S_j\le jE$ and $B_j\le16jE^2$. We can use $u=jE$ in the [exponential tangent (6)](a-normal-tail-lower-bound-for-matched-subsets-in-an-abelian-group.md#the-normal-tail-and-a-linear-error) even when $u<1$. Indeed the mean of $X$ there is at most $a=(1+v^2)u/2$. With $d\lambda(v)=dv/(\pi(1+v^2))$ this gives

~~~math
   J(j)\ge G(u)-CjE^2\int e^{-a}(1+a)(1+v^2)^2\,d\lambda(v).
~~~

For $u>0$ the integral is at most $C e^{-u/2}(u^{-3/2}+u^{1/2})$ by substituting $v=w/\sqrt u$ after cancelling one factor $1+v^2$. Thus

~~~math
      (G(u)-J(j))_+\le CE e^{-u/2}(u^{-1/2}+u^{3/2}).               \tag{5}
~~~

The right side sums to $O(1)$ at $u=jE$, $j\ge1$, by comparison with the integral of the decreasing majorant $CE e^{-u/4}(1+u^{-1/2})$ with mesh $E$. At $E=0$ the cut laws are invariant in every listed direction and $J(j)=1$ for $j\le N$. This proves (1) and works for arbitrary probability arrays in finite abelian groups.

## A summable upper estimate for a product

Take a probability mass of finite support on an abelian group, with square root $f$, and use a translation $T$ along one direction. Write $g=Tf$,

~~~math
       a=1-\langle f,g\rangle>0,\qquad
       Q=\sum_{f+g>0}\frac{(g-f)^4}{(g+f)^2}.
~~~

Here $a\le1$ and $a^2\le Q\le 2a$ by Cauchy–Schwarz and $|g-f|\le g+f$. For $j$ independent copies, translating each separately by a difference of two fair bits, let $P_j$ be the expected mass in common with the translate. We claim

~~~math
              \sum_{j\ge1}|P_j-G(ja)|\ll Q/a^2 .                     \tag{6}
~~~

Use the [Fourier factor (7)](the-pi-over-eight-bound-with-the-normal-tail-factor.md#the-random-match-to-additive-accuracy),

~~~math
 \begin{aligned}
    P_j&=\int P(v)^j\,d\lambda(v),
    \\ P(v)&=\tfrac12\left(1+\sum_{fg>0}fg\cos(v\ln(g/f))\right)
             =1-\tfrac a2(1+v^2)+O((v^2+v^4)Q).
 \end{aligned}
~~~

In particular $0\le P(v)\le1-a/2$. Set $R=c\sqrt{a/Q}$ with $c>0$ a sufficiently small absolute constant. If $R<1$, then $Q/a^2\gg1/a$ and the assertion follows by summing the trivial exponential bounds. Otherwise on $|v|\le R$,

~~~math
 \begin{aligned}
    P(v)&\le \exp(-c_1 a(1+v^2)),
    \\ |P(v)-e^{-a(1+v^2)/2}|&\ll Q(1+v^2)^2 .
 \end{aligned}
~~~

Summing the absolute differences of the powers with exponent $j\ge1$ costs at most $C Q/a^2$ pointwise, by the geometric series since $a(1+v^2)$ is bounded here. Integrate against $\lambda$.

For the tail use the following consequence of positivity. The function $P(v)^j$ is the Fourier transform of a positive measure, since $P$ is a nonnegative combination of a constant and cosines. The triangular function $`(1-|v|/R)_+`$ has nonnegative Fourier transform. Consequently its integral against $P(v)^j$ is greatest when centered at zero, by inserting the Fourier representation and taking absolute values. A translate dominates half the indicator of any prescribed interval of length $R$. Therefore

~~~math
      \int_I P(v)^j\,dv\le 2\int_{-R}^R P(v)^j\,dv
              \ll e^{-c_1 ja}/\sqrt{ja}\qquad(|I|=R).
~~~

Split each tail into successive intervals of length $R$. The sum of the upper bounds for the Cauchy densities on them is $O(R^{-2})$. Summing also over $j$ gives $O(1/(aR^2))=O(Q/a^2)$. The Gaussian integrand has the same interval bound. Its full integral against $\lambda$ is $G(ja)$ by the [normal identity (5)](a-normal-tail-lower-bound-for-matched-subsets-in-an-abelian-group.md#the-normal-tail-and-a-linear-error), proving (6).

## One prime for all lengths through N

Assume failure of growth. Choose the unit in the [independent class construction](a-square-root-test-for-matches-at-every-large-block-length.md#choosing-a-prescribed-scale-and-many-copies) with log measure $H=h+O(h^2)$ by taking powers of a unit with smaller log measure and no torsion quotients. Take the prime extension degree $k$ so large that $N/k\le H^3/(N+1)$, then take the admitting prime arbitrarily large, imposing the log return cost bound $H+H^3$ in both class lengths. We can take at least two powers in the construction even if $N=1$, increasing the lower bound for $k$ accordingly.

Outside cut weight $O(N/k)$ the law on the $N$ coordinates is

~~~math
                      \nu_s\otimes\mu_s^{\otimes(N-1)}
~~~

at a common phase $s$ of one of two class lengths. As in the [clock calculation](a-second-difference-bound-at-the-minimum-match-count.md#averaging-the-classes-with-the-actual-weights), discarded residues are removed with their entire list of phases. Write $\mathbb E$ for the remaining cut weights normalized to sum to one. For nonnegative upper estimates it suffices to use uniform phases at each length since the relative density is bounded. Let $a_s$ be the unit first difference energy $1-\langle f,Tf\rangle$ for $f=\sqrt{\mu_s}$, and $a_s^0$ that for $\sqrt{\nu_s}$. Let $Q_s$ be the quantity in (6) for $\mu_s$.

The estimates [at one phase (5)](the-pi-over-eight-bound-with-the-normal-tail-factor.md#a-more-accurate-unit-displacement) and the [clock expansions (4)–(5)](a-second-difference-bound-at-the-minimum-match-count.md#the-change-of-density-and-the-second-difference) give

~~~math
 \begin{aligned}
    \mathbb E(\sqrt{a_s}-\sqrt H)^2&\ll H^2,\qquad
    \mathbb E Q_s\ll H^2,\qquad
    \mathbb E|a_s-a_s^0|\ll H^2,
    \\ e_i&=\mathbb E a_s+O(H^2),\qquad b_i=(12+o(1))H^2
                                     \quad (0\le i\lt N).
 \end{aligned}                                                        \tag{7}
~~~

For the third estimate subtract the two quadratic forms with operator $(2I-T-T^{-1})/2$. Pair the difference of square roots with the operator applied to their sum. Both vectors have norm $O(H)$ in mean square over phases, by the density comparison and second difference estimates. For $b_i$ use the full square root for $i>0$ and the omitted square root for $i=0$. Both give twelve under the true phase weights by the cited calculation. The exceptional cuts cost $O(N/k)$ for each displacement. This proves $E=\mathbb E a_s+O(H^2)=H+O(H^{3/2})$.

### Phases with atypical energy

Call a phase bad if $a_s\notin[H/2,2H]$. Its probability is $O(H)$ by (7) and $\mathbb E[\mathbf1_{\rm bad}a_s]=O(H^2)$, since on this set $a_s+H\ll(\sqrt{a_s}-\sqrt H)^2$. We need also

~~~math
                     \mathbb E[\mathbf1_{\rm bad}/a_s]\ll1 .          \tag{8}
~~~

Use the linear observable $`Y(z)=d_0^*X(z)`$ from the [innovation estimate (6)](a-square-root-test-for-matches-at-every-large-block-length.md#a-unit-step-at-one-phase). Its increment under translation by one is $`r=\|d_0\|^2\asymp H`$ on the order. Put $M_s=\sum_z\mu_s(z)Y(z)^2$. Taking the difference of the two means under translation and factoring the difference of the two densities into a sum and difference of square roots gives

~~~math
                      r^2\le C a_s(M_s+r^2)
~~~

by Cauchy–Schwarz. The same innovation estimate approximates $Y$ up to sign with mean squared error $O(H^2)$ by a variable whose conditional second moment at fixed phase is $2H+O_{L^2(s)}(H^2)$. Thus $\mathbb E[\mathbf1_{\rm bad}M_s]\ll H^2$ by the probability bound and the triangle inequality in mean square. This proves (8).

### Averaging without accumulating the linear error

On the product cuts take the marginal on the last $j-1$ of the first $j$ coordinates. Taking a marginal can only increase the mass in common. Consequently $J(j)$ is bounded above by the average of $P_{j-1}$ for the full law, plus $O(N/k)$, with $P_0=1$. Bad phases contribute $O(1)$ to the sum of this upper bound by (8) and $P_i\le(1-a_s/2)^i$. On good phases (6) costs $O(1)$ in the sum by $\mathbb E Q_s\ll H^2$. Replacing $G((j-1)a_s)$ by $G(ja_s)$ costs at most one in the sum by telescoping.

Write $g_j(a)=G(ja)$. We have

~~~math
 \begin{gathered}
     |\mathbb E[\mathbf1_{\rm good}(a_s-E)]|\ll H^2,\qquad
     \mathbb E[\mathbf1_{\rm good}(a_s-E)^2]\ll H^3,
     \\ \sum_{j\ge1}\sup_{H/2\le a\le2H}|g_j^{(r)}(a)|
                          \ll H^{-1-r}\qquad (r=1,2).
 \end{gathered}
~~~

The first two estimates use (7) and the bad-phase bounds. For the last, differentiate using $G'(u)=-e^{-u/2}/\sqrt{2\pi u}$ and sum the resulting exponentially decreasing tails with mesh $H$. Taylor expansion about $E$ **before** taking absolute values of the averaged errors now costs only $O(1)$ summed over all lengths. Hence $`\sum_{j\le N}(J(j)-G(jE))_+\ll1`$, including the $O(N^2/k)$ exceptional contribution. This and (1) give (2).

## From the coefficients to the Abel sum

For the lower bound we may assume $V(t)\le4\rho$. This implies $E\ll t^{2/3}$. By (1) and the terms through $\min(N,\lfloor 1/E\rfloor)$ we have $A(t)+O(t)\gg \min(1,t/E)$ and thus $E\asymp t^{2/3}$. The zero case gives $A(t)\gg1$ and is excluded. Write $z=1-t$. For $E$ in this range,

~~~math
   t\sum_{j\ge0} z^j G(jE)=1-\sqrt{\frac{E}{E+2t}}+O(t).             \tag{9}
~~~

Indeed with $r=-\ln z$ the sum differs from $`t\int_0^\infty e^{-rx}G(Ex)\,dx`$ by at most $t$ by monotonicity. The integral with its multiplier is $(t/r)(1-\sqrt{E/(E+2r)})$ by integrating up to the random endpoint $Y^2/E$ for a standard normal $Y$. Replacing $r$ by $t$ costs $O(t)$ uniformly since $r/t=1+O(t)$. The part of the sum past $N$ is exponentially small in $t^{-1/3}$.

It follows from (1) that

~~~math
    V(t)\ge F_t(E)-O(t),\qquad
    F_t(E)=2\sqrt{E/\pi}+1-\sqrt{E/(E+2t)} .
~~~

By differentiating in $\sqrt E$ its exact minimum for small $t$ is

~~~math
     E_*=\pi^{1/3}t^{2/3}-2t,\qquad
     F_t(E_*)=1-(1-2\rho)^{3/2}=3\rho-\tfrac32\rho^2+O(t).
~~~

This proves (3). For the upper bound choose $`h=E_*`$ in (2). Then $`|E-E_*|\ll t`$, and $`F_t(E)=F_t(E_*)+O(t)`$ since the second derivative in $E$ is $O(1/t)$ in this range. The Abel contribution through $N$ differs from the corresponding normal sum by $O(t)$. Also $J(N)=O(t)$ by [monotonicity](the-abel-average-of-integer-matches-and-the-one-third-power.md#finite-summation-and-the-two-directions-of-comparison) and averaging (2) over the last half of the list, where the normal terms are exponentially small. Hence the remaining Abel contribution is $O(t)$ too. This proves (4).

## From the Abel sum back to individual lengths

Suppose $V(t)\le3\rho-\tfrac32\rho^2+C t$ for a fixed $C$. Then

~~~math
    |E-E_*|\ll_C t,\qquad
                 \sum_{j=0}^N |J(j)-G(jE)|\ll_C 1 .                 \tag{10}
~~~

For the first estimate, on $E\asymp t^{2/3}$ the second derivative of $F_t(x^2)$ in $x=\sqrt E$ is $6tx/(x^2+2t)^{5/2}\asymp t^{-1/3}$. The bound $`F_t(E)-F_t(E_*)\ll_C t`$ gives $`|\sqrt E-\sqrt{E_*}|\ll_C t^{2/3}`$ as required. For the second, subtract the normal sum using (9). The total negative error is $O(t)$ in Abel weight by (1), and the normal tail past $N$ is negligible. The positive error thus has Abel weight $O_C(t)$, and every weight through $N$ is at least a constant times $t$.

At individual lengths with $u=jE\ge1$ and $G(u)\ge E$, (10) gives

~~~math
                  |J(j)-G(u)|\ll_C \sqrt{E G(u)} .                   \tag{11}
~~~

Indeed take $w=\tfrac14\sqrt{E/G(u)}$ and average over the previous $\lfloor w/E\rfloor$ indices for an upper bound by monotonicity, or the next such indices for a lower bound. These intervals fit for small $t$ since $u=O(\ln(1/E))$ and $NE\gg t^{-1/3}$. The logarithmic derivative of $G$ is bounded on $[1/2,\infty)$ by the lower normal tail estimate, so the two costs are $O_C(E/w)$ and $O(wG(u))$. This proves (11). In particular the approximation is relative with error tending to zero uniformly on

~~~math
            1\le jE\le(2-\eta)\ln(1/E)
                         \qquad\text{for every fixed }0<\eta<2 .
~~~

The same proof on compact subintervals of $(0,\infty)$ gives an absolute error $O(\sqrt E)$ there. The argument uses the common one-sided estimate (1). Monotonicity by itself would allow cancellation between shortfalls and excesses.

One equivalent question is whether for every $C>0$ there is an arbitrarily large $N$ such that at every sufficiently large prime and every eligible multiplier,

~~~math
     \tfrac12\pi^{1/3}N^{-2/3}\le E\le 2\pi^{1/3}N^{-2/3}
       \quad\Longrightarrow\quad
           \sum_{j=0}^N (J(j)-G(jE))_+> C .
~~~

Growth implies this because $E$ would stay bounded below. Under failure, (2) with $h=\pi^{1/3}N^{-2/3}$ refutes it for some fixed $C$ at every sufficiently large $N$. Proving this divergence for the actual prime counts is open.

## Returning to the price at one

For the [original Abel minimum](the-abel-average-of-integer-matches-and-the-one-third-power.md) with the price $D$, failure of uniform growth implies the sharper upper bound

~~~math
         \liminf_{p\to\infty}\min_y(D+A(t))
                      \le 3\rho-\tfrac32\rho^2+O(t).                 \tag{12}
~~~

Indeed on the examples in (2), for each class length with the actual phase weights, the [translation estimate (8)](a-cubic-tolerance-at-two-shifts-and-the-whole-unit-translation-profile.md#total-variation-at-the-same-precision) gives $D=2\sqrt{H/\pi}+O(H^{3/2})$ and $e_0=H+O(H^2)$. It applies to the base unit and its class length since the return law on the order was used in that proof. No reduction of the base unit at a prime of the shorter length is needed. The zero digit selects one class at every cut, and the other factors cancel from these two quantities. Equation (7) then gives $E=H+O(H^2)$, so $|D-2\sqrt{E/\pi}|\ll H^{3/2}=O(t)$ at $`h=E_*`$. This proves (12).

There is a finite restriction on which we have both terms even with this original price. Use $N=\lceil1/t\rceil$ and require

~~~math
                     E\le\pi D^2/4+D^4\ln(1/t).                      \tag{13}
~~~

At every prime satisfying (13),

~~~math
                D+A(t)\ge 3\rho-\tfrac32\rho^2-O(t\ln(1/t)).
~~~

Indeed we may assume $D\le4\rho$. Taking square roots in (13) gives $2\sqrt{E/\pi}\le D+O(t\ln(1/t))$, so (3) applies. The examples in (12) satisfy (13) for all sufficiently small $t$. Thus improving this lower bound to $3\rho-\tfrac32\rho^2+t\ln(1/t)$ on (13) alone at arbitrarily small $t$ and all sufficiently large primes depending on $t$ would imply uniform growth. The unrestricted lower estimate (3) uses the price $2\sqrt{E/\pi}$.

For each fixed $C>0$ impose $E\le\pi D^2/4+C D^4$. The same proof gives a lower error $O_C(t)$, and for all sufficiently large absolute $C$ the examples in (12) qualify. Thus if growth fails, on this restricted family the limit inferior of the minimum over eligible multipliers, as the prime grows, is $3\rho-\tfrac32\rho^2+O_C(t)$. Use the value $+\infty$ for a minimum over an empty family. The logarithm in (13) permits using a specified threshold without knowing the absolute constant.
