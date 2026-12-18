# The level-two form from collisions of middle-layer sums

The level-two form in the first-drop test can be recovered from sums of subsets without first deciding which scores drop. The input at index $R$ is a collision rate for $R$ independent subsets, each of **exactly** the middle cardinality. The rate is defined by prime-field counts alone. Weighting the Fourier coefficients by these rates gives a scalar multiple of the form up to an error holomorphic on $|q|<70000$. Evaluating at the elliptic point gives one-sided bounds on the threshold. The scalar could still be zero.

For the original degree-ten first-drop question, the [level-31 comparison](#the-original-level-31-first-drop-and-a-natural-boundary) has a dichotomy. Its difference series either continues through the entire unit circle or cannot be continued through any point of it. The first alternative is equivalent to the degree-ten benchmark never losing.

## Prime-field data and the first-drop test

For each $n$ use all primes $2^{n-1}<p<2^n$ and the single order interval
~~~math
              \sqrt p<\mathop{\rm ord}_p(x)\le(p-1)/2 .
~~~
For each $x$ in this range take a uniform subset $I$ of size $\lfloor n/2\rfloor$ from $0,\ldots,n-1$ and form $W=\sum_{i\in I}x^i$ in the additive group of the field. For $R\ge1$ let $Q_{n,R}(x)$ be the probability
~~~math
                W_1+\cdots+W_R=W'_1+\cdots+W'_R
~~~
for $2R$ independent samples. At each prime minimize $-n^{-1}\ln Q_{n,R}(x)$ over the indicated $x$. Sort these minima in increasing order. Write $g_{n,R}$ for entry $\lceil N_n/\ln(2n)\rceil$, where $N_n$ counts the primes. We prove that $g_R=\lim_n g_{n,R}$ exists. Using entry $\lceil 2^{-n/2}N_n\rceil$ gives the same limit.

Put $h=\inf_\alpha\ln M(\alpha)$ over nontorsion algebraic units, with $M$ the Mahler measure of the minimal polynomial. All logarithms are natural. Define
~~~math
 a_m=\sum_{\substack{b\mid m\\b\ {\rm odd}}}b,\qquad
 \mathcal C(q)=24\sum_{m\ge1}a_m g_m q^m,\qquad
 U_2\left(\sum_{m\ge0}v_m q^m\right)=\sum_{m\ge0}v_{2m}q^m .
~~~
Thus $U_2$ keeps the even coefficients and halves their indices. Write $q=e^{2\pi i\tau}$ and $t=e^{-\pi}$. The results are
~~~math
    0\le h-g_R\le\frac{2}{3(70000^R-1)},                               \tag{1}
~~~

~~~math
    h+\mathcal C(q)=h\bigl(2E_2(2\tau)-E_2(\tau)\bigr)+D(q),
                       \qquad D\text{ holomorphic on }|q|<70000,         \tag{2}
~~~

~~~math
    B_j=-(U_2^j\mathcal C)(-t),\qquad
    0\le h-B_j<\frac{0.694}{70000^{2^j}-1}\qquad(j\ge0).                 \tag{3}
~~~
The difference $\sum_{R\ge1}g_R z^R-hz/(1-z)$ is holomorphic on the same disk by (1).

For the original problem let $P$ range over the minimal polynomials above. Raise its roots to the $`m`$th power, keeping multiplicities, to obtain $P^{[m]}$. An odd width $m$ is omitted at threshold $s$ if
~~~math
             \min_P 2^{\deg P}\|P^{[m]}\|_1\lt e^{sm},
~~~
where the norm sums the absolute coefficients. An omission exists exactly when $s>h$. Indeed the score of $P$ lies between $M(P)^m$ and $4^{\deg P}M(P)^m$. Consequently
~~~math
 \begin{aligned}
 B_j\ge s &\ \Longrightarrow\ \text{no omission},
 \\ B_j+\frac{0.694}{70000^{2^j}-1}\le s
           &\ \Longrightarrow\ \text{an omission exists}.
 \end{aligned}                                                         \tag{4}
~~~
For $s\ne h$ one of these tests eventually applies. The operator and the evaluation in (3) use neither a score nor a winning polynomial. They act on **limiting** collision rates. The error bound controls $j$, with no assertion of an effective uniform cutoff for taking $n\to\infty$. [The original score product and the modular form in its denominator](the-modular-form-of-the-positive-partition-counts-and-its-first-branch-point.md#inverting-the-series-and-identifying-the-modular-form)

## The characteristic-zero rates

First use ordinary independent fair bits on all $n$ positions with no cardinality restriction. Write $q_{n,R}(y)$ for their collision probability for $R$ words on either side, evaluated at $y$ in its own field. Define
~~~math
      \gamma_R=\inf_\alpha \lim_{n\to\infty}-\frac1n\ln q_{n,R}(\alpha).
~~~
The limit is the infimum over $n$, since agreement on two consecutive blocks implies agreement on their union. These rates increase weakly in $R$ by convolution with an independent word. The number of possible endpoints of $R$ words at fixed $\alpha$ of degree $D$ is at most
~~~math
                 (1+2Rn)^D M(\alpha)^{n-1}.
~~~
This follows from norm separation in the archimedean box, with digit magnitudes at most $R$. By Cauchy–Schwarz this proves $\gamma_R\le h$. [Packing argument](the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md#matching-upper-bound-at-every-sufficiently-large-width)

For the lower bound write $\Theta(v)=\sum_{k\in\mathbb Z}e^{-2\pi^2v k^2}$. The three-strip inequality gives, for $H=\ln M(\alpha)$,
~~~math
 -\frac1n\ln q_{n,R}(\alpha)\ge f_{3,R}(H)
    =H-\frac13\ln\frac{\Theta((3R/2)e^{-6H})}{\Theta(3R/2)}
    \ge f_{3,R}(h).
~~~
The last step uses monotonicity by Poisson summation. The degree-ten Salem number $1.17628\ldots$ gives $h<0.1625$, so $3\pi^2e^{-6h}>11.16$ and $e^{11.16}>70000$. For instance bound $e^{0.975}$ by its Taylor sum through degree ten plus $0.975^{11}/(11!(1-0.975/12))$ and bound $e^{11.16}$ below by its sum through degree 30. Hence the logarithm at $h$ is bounded above by $2\sum_{k\ge1}70000^{-Rk}$. This proves (1) with $\gamma_R$ in place of $g_R$. Moreover in defining $\gamma_R$ we can restrict to units with $H<1/5$. For $H\ge1/5$, already $f_{3,1}(1/5)>0.19$ since $3\pi^2e^{-6/5}>8$, and extra independent words only reduce collision probability. [Three-strip inequality (6)](the-ordinary-support-rate-on-large-families-of-subsets.md#collision-of-sums-of-several-independent-ordinary-words) · [Degree-ten upper bound](the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md#a-progression-retaining-part-of-the-mass)

## A uniform lower bound outside an explicit set of primes

For $1\le R\le n$, at most
~~~math
                    O\bigl(n e^{2n\gamma_R}\ln(2nR)\bigr)                \tag{5}
~~~
primes in the dyad admit any $x$ of order greater than $\sqrt p$ with $q_{n,R}(x)\ge 2e^{-n\gamma_R}$. Here we still use unrestricted masks. Fix one such witness per prime. Put $u=e^{-n\gamma_R}$. Let $F$ be the difference polynomial of two independent sums of $R$ words, with degree less than $n$ and coefficient magnitudes at most $R$. It is identically zero with probability at most $2^{-n}$ by freezing all but one word. Consequently each witness is detected by a nonzero $F$ with probability at least $u$ for sufficiently large $n$.

Fix such an $F$. Its content has magnitude at most $R<p$, so a primitive irreducible factor $P$ vanishes at the witness. The factor cannot be $T$ or cyclotomic. Indeed if $P=\Phi_v$ then $v\ge\mathop{\rm ord}_p(x)>\sqrt p$ whereas $\varphi(v)<n$ implies $v\le2n^2$ by $\varphi(v)^2\ge v/2$, seen on prime powers. For any complex root $\alpha$ of $P$, the native probability of a fresh difference $G$ vanishing at $\alpha$ is at most $u$. For a unit this is the definition of $\gamma_R$. Otherwise one ordinary binary word is injective at $\alpha$, since a collision after removing a monomial would give a polynomial with leading and constant coefficients of magnitude one. Freezing all other words then gives at most $2^{-n}$.

Thus for each witness marked by this $P$ there is probability at least $u$ that $G(x)=0$ and $G(\alpha)\ne0$. Every prime so detected divides the same nonzero integer $\mathrm{Res}(P,G)$ for that pair of polynomials, and
~~~math
 |\mathrm{Res}(P,G)|\le(nR)^{\deg P}M(P)^{n-1},
                 \qquad M(P)\le M(F)\le R\sqrt n .
~~~
These bounds follow by the product formula for the resultant, Jensen and Parseval. A given such $G$ detects at most $O(\ln(2nR))$ primes in the dyad. Averaging over $G$, summing over at most $n$ factors, then averaging over $F$ and dividing by its detection probability proves (5). [Earlier two-draw sieve for ordinary support](the-lower-quantile-of-ordinary-subset-sums-over-natural-width-primes.md#counting-primes-below-a-native-support-threshold)

Even the union of (5) over $1\le R\le n$ has size $o(2^{-n/2}N_n)$, since $2h<0.325<(\ln2)/2$ and $N_n\asymp2^n/n$. Off that union, for **every** family of masks of fair mass $\rho>0$, uniform sampling from the family gives a collision probability $Q_{n,R}$ satisfying
~~~math
       -\frac{\ln Q_{n,R}(x)}n
         \ge\gamma_k-\frac{\ln2+2k\ln(1/\rho)}n
                  \qquad(1\le k\le\min(n,R)).                           \tag{6}
~~~
Indeed discard $R-k$ independent summands by monotonicity of collision probability, then pay for conditioning the $2k$ remaining masks. The family can depend on the prime and multiplier. For the middle layer $\rho\ge1/(n+1)$, giving the required lower limit at each fixed $R$.

## Matching upper limits on the middle layer

Take $l=\lfloor n/2\rfloor$. At a fixed $\alpha$, among the collisions of two sums of $R$ unrestricted words at width $l$, choose the most frequent tuple of the $2R$ cardinalities. Its collision event has probability at least $q_{l,R}(\alpha)/(l+1)^{2R}$. Use this event independently in two consecutive blocks, complementing every bit in the second block. Complementation preserves the equality as there are $R$ words on each side. All $2R$ concatenated words have cardinality $l$. If there is a final unused position, set it to zero in every word. Thus
~~~math
        Q_{n,R}(\alpha)\ge 2^{-2R(n-2l)}
                 \left(\frac{q_{l,R}(\alpha)}{(l+1)^{2R}}\right)^2 .
~~~
This bound counts a subevent before conditioning on the desired cardinalities. It proves that a fixed unit retains its ordinary collision rate on the middle layer, by the reverse comparison from conditioning.

Fix such a unit with $H<1/5$ and native rate within $\epsilon$ of $\gamma_R$. A positive proportion of each sufficiently late dyad admits a reduction $x$ of $\alpha$ in the required interval. Indeed take the field $\mathbb Q(\sqrt\alpha)$ over $\mathbb Q(\alpha)$ of relative degree $e\le2$. Its degree-one prime ideals in $(X,2X)$ have total log weight $X+o(X)$ and give squares. Those for which the reduction of $\alpha$ has order at most $\sqrt p$ cost at most
~~~math
            e\sum_{j\le\sqrt{2X}}(D\ln 2+jH)+O_\alpha(1)
                 =eHX+o_\alpha(X),
~~~
by charging their primes to the norms of $\alpha^j-1$. Since $eH<1$ and the field is fixed, the remaining rational primes have positive lower relative density in these dyads. Every native agreement remains an agreement after reduction. Both quantile fractions tend to zero, so letting $\epsilon$ decrease gives the upper limits $\gamma_R$. Together with (6) this proves $g_R=\gamma_R$ and (1). [Degree-one count and its multiplicities](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval)

There is also a simultaneous limit. For **every** sequence $R_n\to\infty$ with $\ln R_n=o(n)$, either quantile tends to $h$, even for families chosen separately at each $p,x$ of fair mass at least $\exp(-o(n))$ uniformly. Use (6) first with any fixed $k$ and then let $k$ increase. The upper bound follows by the packing estimate at a fixed unit of measure as close to the infimum as desired. It bounds even the log support, so applies to all such families. For the peak probability use that the largest atom of a sum of $2k$ independent samples is at most the collision probability for $k$ by Cauchy–Schwarz. Consequently the same conclusion holds for every Rényi entropy, including Shannon entropy and both endpoints of the range $[0,\infty]$.

## Allowing more prescribed moments

For any $d=d(n)\ge0$ with $2^{d+1}\le n$, put $N=2^{d+1}\lfloor n/2^{d+1}\rfloor$. Allow a subset of all $n$ positions, prescribing its sums of $i^j$ for $0\le j\le d$ to be half the corresponding totals on $0\le i<N$, with $i^0=1$. At each fixed $R$ the same two quantiles of the collision cost **divided by $N$** still converge to $g_R$. In particular no change of normalization is needed when $2^{d+1}$ divides $n$.

Indeed the [block comparison for prescribed moments](middle-layer-collision-rates-with-all-feasible-half-moment-orders.md) bounds the constrained probability above by $e^{o(n)}q_{N,R}(x)$ and below by $e^{-o(n)}q_{l,R}(x)^{N/l}$ for a block size $l$ tending to infinity. For the lower cost repeat (5) with words of width $N$ at the same $n$-bit primes. There are at most $O(N e^{2N\gamma_R}\ln(2NR))$ exceptions, still below either quantile rank, and $N\ge n/2$. For the upper cost use the lower probability bound at the fixed unit just as above, then reduce modulo primes. The middle layer itself is the case $d=0$.

## The modular form and the sign at its zero

Set $E(\tau)=2E_2(2\tau)-E_2(\tau)$. The coefficient formula for $E_2$ gives $E=1+24\sum_{m\ge1}a_m q^m$, since $\sigma_1(m)-2\sigma_1(m/2)$ sums just the odd divisors. By (1) the defect
~~~math
          D(q)=-24\sum_{m\ge1}a_m\delta_m q^m,\qquad
          \delta_m=h-g_m ,
~~~
is holomorphic for $|q|<70000$ because $a_m\le m^2$. This proves (2). The constant $h$ is the unique scalar with this continuation property, since $\sum a_m q^m$ is unbounded as $q\uparrow1$.

The form $E$ has weight two on $\Gamma_0(2)$, as the logarithmic derivative of the modular unit $\Delta(2\tau)/\Delta(\tau)$ divided by $2\pi i$. The matrix with rows $(1,-1)$ and $(2,-1)$ fixes $`\tau_*=(1+i)/2`$ with $`(2\tau_*-1)^2=-1`$. Hence $`E(\tau_*)=0`$. Also $a_{2m}=a_m$, so $U_2 E=E$. Substituting $q=-t$ gives
~~~math
 h-B_j=24\sum_{b\ {\rm odd}} a_b
       \left(t^b\delta_{2^jb}
             -\sum_{v\ge1}t^{2^vb}\delta_{2^{j+v}b}\right).
~~~
Every parenthesis is nonnegative. The deficits decrease weakly, and the sum of the powers in the second term is at most $t^{2b}/(1-t^b)<t^b$. For the upper estimate put $A=70000^{2^j}$. Dropping the subtractions and using $A^b-1\ge (A-1)A^{b-1}$ gives
~~~math
 h-B_j\le \frac{16t}{A-1}\sum_{b\ge1} b^2(t/A)^{b-1}
        =\frac{16t}{A-1}\frac{1+t/A}{(1-t/A)^3}
        <\frac{0.694}{A-1},
~~~
using $t<0.04322$. This proves (3). It gives absolute errors below $10^{-5}$ and $1.5\cdot10^{-10}$ at $j=0,1$.

There is also a relative estimate. By the [one-word bound (1)](the-ordinary-support-rate-on-large-families-of-subsets.md) we have $\delta_m\le\delta_1\le0.00006h$. Thus $0\le h-B_j\le24\delta_1 t(1+t)/(1-t)^3\le0.000075h$. Already $B_0>0$ is equivalent to a positive gap. The modular identity determines how to extract this number and bound the error. It leaves open the essential lower bound for the prime-field collision rate.

## Exact modularity from a single evaluation

There is a test which uses no unknown constant term. Normalize by the first collision rate itself and put $F(\tau)=g_1+\mathcal C(e^{2\pi i\tau})$. Then
~~~math
  0.63(g_2-g_1)\le\frac{F(\tau_*)}{24t^2}\le 1.11(g_2-g_1).               \tag{7}
~~~
In particular the following statements are equivalent.

* $F$ is a holomorphic modular form of weight two on $\Gamma_0(2)$ with trivial character.
* $`F(\tau_*)=0`$.
* $g_2=g_1$.
* $g_1=h$ and $F=g_1 E$.

To see this, extend the sequence by $g_0=0$. It is concave on the nonnegative integers. For each fixed unit and width, Parseval writes $q_{n,R}$ as the integral of $|\widehat\mu|^{2R}$ on the character torus of the additive group generated by the powers, where $\mu$ is one ordinary word law. Cauchy–Schwarz gives log convexity in $R$, hence concavity of $-n^{-1}\ln q_{n,R}$. The infimum over widths and units preserves concavity because each midpoint dominates the average of the two infima. We used the characteristic-zero formula for $g_R$ here. Taking a quantile of concave sequences directly would require a separate argument.

Put $\Delta=g_2-g_1$. Monotonicity and concavity give $0\le g_m-g_1\le(m-1)\Delta$ for $m\ge2$. At the elliptic zero of $E$,
~~~math
       \frac{F(\tau_*)}{24t^2}=
       \Delta+\sum_{m\ge3}(-1)^m a_m t^{m-2}(g_m-g_1).
~~~
The $m=3$ contribution has magnitude at most $8t\Delta$ because $a_3=4$. From $m=4$ on, bound each absolute value by $m^2(m-1)t^{m-2}\Delta$. Consecutive majorants have ratio at most $(25/12)t<0.1$. For the upper bound, drop the negative third term and add at most $48t^2\Delta/0.9$. For the lower bound, drop the positive fourth term and subtract at most $(8t+100t^3/0.9)\Delta$. Since $t<0.044$, this proves (7). Modularity forces vanishing at $`\tau_*`$, and $\Delta=0$ forces every $g_m$ for $m\ge1$ to equal $g_1$, hence $h$ by (1). The converse follows from the modularity of $E$.

This separates two questions. Strict gain $g_2>g_1$ would prove a positive gap by (1) and would rule out exact modularity of $F$. Equality would identify the first rate with the threshold, leaving the possibility that both vanish. Neither strict gain nor a positive uniform lower bound for $g_1$ has been established.

## The original level-31 first drop and a natural boundary

For the degree-ten benchmark put $`H_*=\ln(1.17628\ldots)`$, using the exact log Mahler measure of
~~~math
        T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1 .
~~~
The [original first-drop criterion](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) identifies a loss by this polynomial at some dyadic width from 64 onward with $`h<H_*`$. Its full Euler product is $U_0(\tau)=\Delta(\tau)/\Delta(31\tau)$. Use the **known** numbers $`H_*`$ and $`a^{(31)}_m=\sum_{\substack{b\mid m\\31\nmid b}}b`$ to define
~~~math
   J(q)=\frac{24}{30}\sum_{m\ge1}a^{(31)}_m(g_m-H_*)q^m.
~~~
Then precisely one of the following occurs.

* If there is no first drop, $J$ extends holomorphically to $|q|<70000$.
* If there is a first drop, the unit circle is a natural boundary for $J$. In particular continuation through **any one arc** would exclude every drop.

Indeed the normalized logarithmic derivative
~~~math
    E^{(31)}(\tau)=-\frac1{30}\,q\frac{d}{dq}\ln U_0(\tau)
     =\frac{31E_2(31\tau)-E_2(\tau)}{30}
     =1+\frac{24}{30}\sum_{m\ge1}a^{(31)}_m q^m
~~~
has weight two on $\Gamma_0(31)$. With $`G=H_*-h\ge0`$,
~~~math
      J(q)=G(1-E^{(31)}(\tau))+D_{31}(q),\qquad
      D_{31}(q)=-\frac{24}{30}\sum_{m\ge1}a^{(31)}_m\delta_m q^m .
~~~
By (1), $D_{31}$ is holomorphic on $|q|<70000$. At each reduced rational $a/c$ with $31\mid c$ choose integers $b,d$ with $ad-bc=1$. For $\tau=(aiy+b)/(ciy+d)$ and $y\to\infty$, we have $E^{(31)}(\tau)=(ciy+d)^2 E^{(31)}(iy)$ and $E^{(31)}(iy)\to1$. When $G>0$ this forces unbounded values of $J$ approaching each of the corresponding roots of unity. They are dense, already for $c$ a power of 31. This proves the alternative.

The size of the drop in log measure can also be isolated at one point. Write $U_{31}$ for coefficient extraction at multiples of 31 followed by division of indices by 31, and set
~~~math
        \tau_{31}=\frac{11+i\sqrt3}{62},\qquad q_{31}=e^{2\pi i\tau_{31}}.
~~~
The matrix with rows $(6,-1)$ and $(31,-5)$ has determinant one and fixes $\tau_{31}$. Its weight-two factor is $((1+i\sqrt3)/2)^2\ne1$, so $E^{(31)}(\tau_{31})=0$. Since $a^{(31)}_{31m}=a^{(31)}_m$, for $j\ge0$ we obtain
~~~math
     \left|(U_{31}^jJ)(q_{31})-G\right|
             <\frac{0.449}{70000^{31^j}-1}.                              \tag{8}
~~~
For the error use $A=70000^{31^j}$ and $u=|q_{31}|=e^{-\pi\sqrt3/31}<0.840$. Exactly as in (3), the absolute majorant is
~~~math
             \frac{8u}{15(A-1)}\frac{1+u/A}{(1-u/A)^3}
                    <\frac{0.449}{A-1}.
~~~
In particular the bound at $j=1$ is below $3\cdot10^{-151}$. A first drop exists if and only if for some $j$ the real part of $(U_{31}^jJ)(q_{31})$ exceeds the right side of (8). If $G>0$ this happens eventually, while if $G=0$ it never happens. The small error does not certify the value of the input rates $g_m$ at any finite width. Proving continuation through even one point, or proving the strict inequality at some $j$, remains open.
