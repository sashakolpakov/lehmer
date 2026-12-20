# How a short prefix changes the first position of a signing

Let $T(W)$ count balanced zero signings on the positions of $W$, and let $q$ be the first factorial crossing. Use the [precise definitions and prime experiment](zeros-of-the-prefix-count-at-the-factorial-crossing.md#two-polynomials-in-the-prime-cycle), including $S$ for the log number of ordinary subset sums. Put $s=S/n$. Use the sequence of long reductions forced if uniform growth fails, so $2q\sim S\to\infty$ and $s\to0$.

## An exact response for every fixed positive increase

For $j=1,2$ take the original integer $k=2jq$ and put $a=k/n\sim js$. For $t\ge1$ and $0\le l\le n$ weight the $k$-sets by

~~~math
                  T(W)^j t^{|W\cap[0,l)|}.
~~~

Write $p_l(t)$ for the chance of using position zero, and $b_l(t)$ for the chance of using position $n-1$. Take $D$ from [the finite counts (1)](zeros-of-the-prefix-count-at-the-factorial-crossing.md#two-polynomials-in-the-prime-cycle). For any $L=o(n)$ with $aL/D\to\infty$, and every fixed $t>1$,

~~~math
 \boxed{\displaystyle
   \frac1L\sum_{l=1}^L
          \left|\frac{p_l(t)}a-(t-1)\right|\to0,\qquad
   \frac1L\sum_{l=1}^L\frac{b_{l-1}(t)}a\to0 .}                        \tag{1}
~~~

In particular one may use the explicit $L$ in that same formula (1) of the linked note. At $t=1$ both endpoint probabilities are $o(a)$ by the [single-signing](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#from-the-comparison-to-empty-ends) and [double-signing](two-signings-at-twice-the-first-factorial-crossing.md#the-positions-under-the-second-moment) results. At $j=2$ this gives a strictly positive answer to the normalized first-position test at $4q$ after an arbitrarily small **fixed** increase of the weights on a short initial block. The answer in (1) tends to zero with the size of that increase.

There is also a version with no weights on individual positions. Fix $0<\rho<1$ and let $I$ be a set of positions with

~~~math
  \sup_{\xi\in\mathbb F_p}
     \left|\sum_{i=0}^{n-1}({\bf1}_{i\in I}-\rho)
                     e^{2\pi\mathrm i\xi x^i/p}\right|=o(n).         \tag{2}
~~~

Sample just from $I$, weighting by $T^j$, still at size $k=2jq$ computed on the original interval. Write $p^I$ for the probability of using position zero. Then

~~~math
              \boxed{\displaystyle
                     \limsup p^I/a\le 1/\rho-1.}                     \tag{3}
~~~

This bound is attained in the limit by some sequence of sets satisfying (2), for each $j$ separately. In particular the conclusion $p^I=o(a)$ for deletion of $o(n)$ sites cannot extend to all such sets of fixed positive density below one. We prove both assertions below.

## Comparing the masked count to the full exponential weight

Let $m=|I|\sim\rho n$ by (2) at zero. Write $s'=S/m\sim s/\rho$. On the prime cycle with uniform frequency $\xi$ and independent uniform angle $\phi$ use $\theta_i=2\pi\xi x^i/p+\phi$. The [full exponential estimate (4)](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#comparing-an-exact-coefficient-with-an-exponential-weight) and (2) give, uniformly for $v$ in compact real intervals,

~~~math
  \ln\mathbb E\exp\left(vs'\sum_{i\in I}\cos\theta_i\right)
                             =(|v|-1)_+S+o(S).                       \tag{4}
~~~

Indeed replacing the exponent by $vs\sum_{i<n}\cos\theta_i$ costs $o(S)$ pointwise. The corresponding unbalanced log integral at $v=1$, with $\phi=0$, is also $o(S)$ by the [full unbalanced bound (3)](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#upper-bound-from-a-single-transform), since replacing $H$ there by $s$ costs at most $n|H-s|=o(S)$. These facts persist on removing any further $o(n)$ sites.

For uniform disjoint $h$-sets on $I$ let $D_h^I(y)$ be the chance of sum difference $y$ and $D_h^I=D_h^I(0)$. With $2h/S\to\lambda>0$ we use

~~~math
   \limsup S^{-1}\ln D_h^I\le
           \lambda\ln\min(\lambda,1)-\min(\lambda,1).
~~~

For $\lambda\ge1$ this is equality in the limit and $D_{h+1}^I/D_h^I\to1$. To verify the transfer, the [upper estimate and consecutive-size proof](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#upper-bound-from-a-single-transform) use the unbalanced integral just given with $m$ positions and parameter $s'$, with $m(s')^2=o(S)$. For the matching lower bound at $\lambda\ge1$ use the [fixed-distance bound (4)](zeros-of-the-prefix-count-at-the-factorial-crossing.md#lower-bounds-on-both-sides-of-one) on $I$. Its support has log size at most $S$. In the consecutive-size argument the absolute auxiliary sign mean $U$ has $\ln\mathbb E e^{SU}=o(S)$ by the same integral. The even kernel is exponentially concentrated in relative mass at $U=1$ because $\lambda\ln U-U$ has its unique maximum there. This gives the stated ratio without any prefix assumption on $I$.

For one signing of size $2h\sim S$ and fixed $\sigma>1$, the [coefficient comparison (5)](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#comparing-an-exact-coefficient-with-an-exponential-weight) gives, for each $y$,

~~~math
 \frac{D_{h-1}^I(y)}{D_{h-1}^I}
     \le \mathbb E_{I,\sigma s'}\cos(2\pi\xi y/p)+o(1)
     \le \mathbb E_{[0,n),\sigma s'}\cos(2\pi\xi y/p)+o(1),            \tag{5}
~~~

with uniform errors. Subscripts denote a normalized tilt by the exponential of the given coupling times the sum of cosines over the specified sites. In the first inequality the proof of the comparison applies with width $m$ and small parameter $s'$. It uses only the exponential estimates (4), the log equal-sum estimate at the required size, $ms'=S$ and $s'\to0$ in the kernel and arc bounds. The second inequality fills the missing sites by the [two-copy cosine inequality](the-two-endpoints-of-a-positive-cayley-return.md#endpoint-and-interior-under-the-exponential-weights).

Take $y=1-x^i$ with $i$ a positive fraction of $n$ from both ends. The last mean tends to $1-\rho/\sigma$ by the full endpoint estimate at coupling $(\sigma/\rho+o(1))s$. All other means are at most one. The [slot count leading to (14)](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#from-the-comparison-to-empty-ends) therefore gives

~~~math
    \Pr(0\text{ used in one signing on }I)
         \le \frac{2h}{m}(1-\rho/\sigma+o(1)).
~~~

Indeed the bound before averaging over $i$ is $2h$ times the sum of $D_{h-1}^I(1-x^i)/D_h^I$ over other retained positions, divided by $(m-2h+2)(m-2h+1)$. Use the consecutive-size ratio and let the fractional margin at both ends decrease to zero. If zero is missing the event is empty. Letting $\sigma\downarrow1$ proves (3) for $j=1$, also at any size asymptotic to $S$.

For $j=2$ use the [split into agreement and disagreement sets](two-signings-at-twice-the-first-factorial-crossing.md#splitting-a-pair-of-signings). At $k\sim2S$ both split sizes are asymptotic to $S$ in probability. Indeed the log upper estimates above give the same strictly maximized split exponent, and the lower estimates give its value at a central even split with both ratios tending to one. Deviations by a fixed positive fraction of $S$ cost $\exp(-\Omega(S))=o(s)$ since $\ln n=o(S)$. Use a shrinking central band retaining probability $1-o(s)$. Given one side, the other side is a single signing in a pool omitting just $O(S)=o(n)$ additional sites. Thus it obeys the bound just proved. Adding the two bounds proves (3).

## A random deletion representing the weights

Fix $t>1$, set $\rho=1/t$, retain the first $l$ positions with certainty and the other sites independently with probability $\rho$. Write $I$ for this random pool and

~~~math
                   Z(I)=\sum_{W\subseteq I,\ |W|=k} w(W)^j .
~~~

Reweight the pool law by $Z(I)/\mathbb E Z(I)$, then sample $W$ on the pool with weights $T^j$. The resulting set has exactly the desired law with prefix factor $t$. Indeed the chance of containing $W$ before reweighting is $\rho^k t^{N_l(W)}$. Moreover the change of pool law costs at most

~~~math
        \frac{\binom nk}{\rho^k\binom nk A_j}
                            =\exp(O_t(S))
~~~

in the density, since $\ln A_j=-k+o(k)$.

Here one needs (2) for all frequencies, even though there can be exponentially many of them. Denote the vector of phases at $\xi$ by $v_\xi=(e^{2\pi\mathrm i\xi x^i/p})_{i<n}$, with norm $`\|v\|^2=n^{-1}\sum_i|v_i|^2`$. By the collision of two uniform binary words,

~~~math
       e^{-S}\le\mathbb E_\xi\prod_{i\lt n}
               \frac{1+\Re v_{\xi,i}}2
           \le\mathbb E_\xi \exp\left(-\frac n4\|v_\xi-v_0\|^2\right).
~~~

Thus the ball of radius $\sqrt{8s}$ about zero in the frequency metric has uniform mass at least $e^{-S}-e^{-2S}$. Distances are invariant under common frequency translation. By disjoint packing there is a net of radius $2\sqrt{8s}$ with at most $2e^S$ elements for large $n$.

At each net point, before reweighting, the complex sum in (2) differs from its mean by more than $C_t n\sqrt s$ with probability at most $4\exp(-c C_t^2 S)$ by the bounded independent summands. Its mean has magnitude at most $l$. Passing from the net to all frequencies costs at most $2n\sqrt{8s}$ by Cauchy–Schwarz. Take $C_t$ sufficiently large for the union bound and the density cost above. Under the reweighted pool law, except with probability $o(s)$, the left side of (2) is $O_t(n\sqrt s+L)=o(n)$ uniformly for $l\le L$. Consequently (3) gives

~~~math
                         p_l(t)\le(t-1+o(1))a                        \tag{6}
~~~

uniformly on this range. The estimate on all good pools follows by taking arbitrary sequences satisfying the displayed bound on their discrepancies.

## The lower bound by moving the mark

Use the normalized polynomial $M_l(t)$ from the [prefix count](zeros-of-the-prefix-count-at-the-factorial-crossing.md#two-polynomials-in-the-prime-cycle). Translation one step to the right preserves $T$ and moves the prefix of length $l-1$ to $[1,l)$. It gives the exact identity

~~~math
             M_l(t)(1-p_l(t))=M_{l-1}(t)(1-b_{l-1}(t)).             \tag{7}
~~~

Now $M_l(t)\ge M_{l-1}(t)$, so $0\le b_{l-1}(t)\le p_l(t)$. The [upper and lower estimates (3) and (7)](zeros-of-the-prefix-count-at-the-factorial-crossing.md#the-upper-bound-on-a-marked-block) give

~~~math
                      \ln M_L(t)=(t-1+o(1))aL .
~~~

Summing the logs of (7), and using (6) to expand them with error $O_t(a^2)$ per site, gives

~~~math
     \frac1L\sum_{l=1}^L
          \left(\frac{p_l(t)}a-\frac{b_{l-1}(t)}a\right)=t-1+o(1).
~~~

The first term is bounded above by $t-1+o(1)$ uniformly and the subtracted term is nonnegative. This proves (1). Taking a length for which $p_l(t)/a\to t-1$, the exceptional pools in the representation of this probability contribute $o(a)$. Some good pools therefore attain the upper bound (3) asymptotically.

At these same typical lengths there is an estimate at the **other** end of the marked block. With $\mathbb P_{j,l,t}$ denoting the tilted law,

~~~math
       1-\frac{M_{l-1}(t)}{M_l(t)}
          =(1-1/t)\mathbb P_{j,l,t}(l-1\in W)
          =\frac{p_l(t)-b_{l-1}(t)}{1-b_{l-1}(t)} .
~~~

Thus the inclusion probability at the last marked site divided by $a$ tends to $t$ in mean absolute error over $1\le l\le L$.

## A lower bound without any extra weight

At $t=1$ the linear term in (1) vanishes. We can still recover a quadratic lower bound in the original experiment on selected widths. For $j=1,2$ separately there are long reductions with

~~~math
        \boxed{\displaystyle
           \mathbb P_j(0\in W)\ \ge\ (1/2-o(1))(2jq/n)^2,
                   \qquad |W|=2jq .}                                \tag{8}
~~~

Here is a simultaneous average version. Work first at a fixed unit with small log measure $H$ and degree $d$. Use $q_m$ on its first $m$ powers and let $r_m=2q_m/m$, setting $r_m=\infty$ at a missing crossing. At arbitrarily large $N$ choose

~~~math
     r_N\le\liminf_{m\to\infty}r_m+H^3,\qquad
     r_m\ge r_N-2H^3\quad (m_0\le m\le N),\qquad m_0=\lceil H^2 N\rceil .
~~~

We can arrange this along a sequence of units with $H\to0$ under failure of uniform growth. In fact at arbitrarily long widths with $d\ln(6m)=o(mH)$ we have $r_m\sim H$ by the [factorial crossing estimate](the-escape-of-disjoint-equal-sums-at-the-first-and-last-positions.md#locating-the-integer). This statement along arbitrary sequences implies the liminf is finite for all sufficiently late units, and is asymptotic to $H$. For each unit take $N$ far enough along its liminf sequence that the lower condition holds by the definition of liminf. Require also $d\ln(6N)=o(NH^4)$ and that scalar reductions preserving the counts exist at every width in this range, as in the [moving-width proof](recovering-the-end-gaps-at-a-moving-integer-crossing.md#varying-the-width). All the long-width estimates used below then hold uniformly for $m_0\le m\le N$ by taking arbitrary sequences of those widths.

Put $k_m=2j q_m$, $Y_m=\ln\mathbb E_{m,k_m} w^j$, and let $e_m$ be the endpoint probability in that experiment with weights $T^j$. We have

~~~math
                         Y_N\ge-k_N-o(NH^2).                         \tag{9}
~~~

For $j=1$ this follows from the crossing inequality and Stirling. For $j=2$ retain only the equal split in the [splitting identity (6)](two-signings-at-twice-the-first-factorial-crossing.md#splitting-a-pair-of-signings), losing $O(\ln N)$ in the binomial log. The disjoint average of $w(J)w(K)$ with $|J|=|K|=2q_N$ is the square of the unrestricted single average times

~~~math
       \frac{\Pr(J\cap K=\varnothing\mid
                     \text{two independent successful signings})}
            {\Pr(J\cap K=\varnothing\mid
                     \text{two independent uniform sets})}.
~~~

This ratio has logarithm $o(NH^2)$ by the [small-intersection estimate (3)](how-two-balanced-returns-intersect-at-the-rarest-size-and-its-double.md#the-smaller-intersection-scale) at zero intersection. The law of the first successful support obeys the required density bound by the factorial lower bound, and $2q_N\sim NH$. This proves (9).

The [crossing step estimate (6)](recovering-the-end-gaps-at-a-moving-integer-crossing.md#the-spacing-of-the-crossings) gives $`q_m-q_{m-1}\in\{0,1\}`$. On increasing an even size within $O(1)$ of $k_m$ by two at width $m-1$, the log normalized average increases by at most $O(e^{-c mH})$. Indeed use the auxiliary signs in the [uniform kernel estimates](one-abel-value-and-the-first-position-at-every-prime.md#uniform-kernel-estimates) for $j$ copies. On absolute sign means at least $\rho=e^{-12}$ the positive oriented kernels decrease with degree by their recurrence, starting with ratio at most one. On the complement the absolute errors are at most $(4\rho)^{k_m-O(1)}$. The average itself is $\exp(-k_m+o(k_m))$ by the [size estimates (5)](recovering-the-end-gaps-at-a-moving-integer-crossing.md#varying-the-width). Thus the exponentially small relative error suffices even when summed over the widths.

First change the size at the smaller width and then add one site. Avoidance of that site gives

~~~math
       Y_m-Y_{m-1}\le \ln(1-jr_m)-\ln(1-e_m)+O(e^{-cmH}).
~~~

Sum this inequality, using $Y_{m_0}\le0$ and (9). The result is

~~~math
 \begin{aligned}
     \sum_{m=m_0+1}^N -\ln(1-e_m)
        &\ge \sum_{m=m_0+1}^N (j r_m+j^2 r_m^2/2)-jNr_N-o(NH^2)
        \\ &\ge (j^2/2-o(1))NH^2 .
 \end{aligned}                                                       \tag{10}
~~~

Indeed $r_m\sim H$ uniformly, $m_0 r_N=O(NH^3)$ and each $r_m\ge r_N-2H^3$. Since $e_m=o(H)$ uniformly, the same lower bound holds for $\sum_m e_m$. This proves (8) on selecting a width for each $j$. The two averages use the same interval, without requiring their large values to occur at the same width.

The term $j^2r_m^2/2$ comes from selecting distinct positions. For the unweighted two-signing test the sufficient lower bound would have order $r_m$ on the [restricted inputs](recovering-the-end-gaps-at-a-moving-integer-crossing.md#a-test-with-four-integer-counts). Closing that difference remains open.
