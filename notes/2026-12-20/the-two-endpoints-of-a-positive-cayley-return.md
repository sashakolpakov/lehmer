# The two endpoints of a positive Cayley return

## A law at exact times in the prime cycle

Take the [positive Cayley walk](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#one-ordinary-graph) at an $n$-bit prime $p$ and multiplier $x$ of order at least $n$. A step adds $g_I-g_J$, with $g_i=x^i$ and $I,J$ independent uniform positions in $[0,n)$. Use independent choices at each step. Write $M_h(y)$ for the probability of ending at $y$ at time $h$, $M_h=M_h(0)$, and

~~~math
       S=\ln\left|\left\{\sum_{i\in I}g_i:I\subseteq[0,n)\right\}\right|,
          \qquad s=S/n,\qquad r=\min\{h\ge1:4^h M_h\ge1\}.
~~~

For all $2h$ sampled positions together, let $U$ be the smallest and $V$ be $n-1$ minus the largest. Thus $U,V$ count the unused sites at the two ends.

**Theorem.** If uniform exponential growth of the ordinary subset sums fails, there is a sequence with $S\to\infty$, $S=o(n)$ and $r\sim S/\ln4$ on which the following holds. In every fixed compact interval $[a,b]\subset(1,\infty)$, $a<b$, put $\lambda=2h/S$. Apart from $o(S)$ integer times $h$ with $\lambda\in[a,b]$, we have

~~~math
 \boxed{\displaystyle
      \Pr(U\ge L,\ V\ge R\mid\text{return at }h)
                  =\exp(-(\lambda-1)s(L+R))+o(1)}                    \tag{1}
~~~

uniformly over nonnegative integers $L,R$ with $s(L+R)$ bounded. The unconditional formula has rate $\lambda$. Along any retained sequence with $\lambda\to\lambda_0>1$ in this interval, $sU,sV$ given return converge jointly to independent exponentials of rate $\lambda_0-1$.

Write $\partial i=\min(i,n-1-i)$. At the same retained times, for any fixed $0<\delta<1/2$, uniformly when $s\partial i=o(1)$ and $\partial j\ge\delta n$,

~~~math
   \boxed{\displaystyle
         \frac{M_h(g_i-g_j)}{M_h}=1-\frac1\lambda+o(1),
                    \qquad \frac{M_{h+1}}{M_h}=1+o(1).}               \tag{2}
~~~

When both sites are at distance at least $\delta n$ from the ends the first ratio tends to one. In particular there are exact times $h\sim r$ with endpoint ratio $1-\ln2+o(1)$ while the average over **all** pairs tends to one. This establishes the existence of such times approaching the crossing. The [comparison at the specified integer](the-endpoint-law-at-the-first-cayley-return-crossing.md#a-test-at-the-specified-integer) removes the exceptions, including at $r$ itself, by ordering separated moments.

The endpoint law concerns the original interval. In a cyclically invariant list of positions the average estimate gives the same small phase error at every position by symmetry, as in the [periodic quotient](disjoint-equal-sums-on-the-full-periodic-group.md#concentration-and-uniformity-at-all-positions). Here that symmetry fails at the ends.

## A balanced exponential integral

Use the [sequence in the Fourier transition proof](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-lower-and-upper-sides-of-the-transition). On it $H\sim s$ is the logarithmic Mahler measure of a unit of degree $d\le\sqrt n$ reducing to $x$, with $d\ln(3n)=o(S)$ and

~~~math
           \ln\mathbb E_{\xi\bmod p}
               \exp\left(H\sum_{i<3n}\cos(2\pi\xi g_i/p)\right)=o(S).
~~~

Here we use the powers also beyond position $n-1$. We have $r\sim S/\ln4$ by the [disjoint crossing formula (4)](the-first-size-at-which-disjoint-equal-sums-beat-four-to-the-minus-size.md#locating-the-first-crossing) and the [comparison with ordinary returns (1)](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#one-ordinary-graph).

With $\phi$ independent uniform in radians, put $\theta_i=2\pi\xi g_i/p+\phi$, $c_i=\cos\theta_i$, and set

~~~math
       Z_m(t)=\mathbb E_{\xi,\phi}\exp\left(t\sum_{i\lt m} c_i\right).
~~~

Use $\mathbb E_{m,t}$ for expectation with the corresponding normalized weights. For $m/n$ bounded below away from zero, $m\le 2n$, and $t/s$ in any compact subinterval of $(1,\infty)$,

~~~math
                  \ln Z_m(t)=m(t-H)+o(S).                            \tag{3}
~~~

For the upper bound, the integral at $H$ increases weakly on setting $\phi=0$ and then including all remaining sites through $3n$. Indeed the Fourier expansion has nonnegative coefficients and integration just selects terms. Increasing the weight from $H$ to $t$ costs at most $m(t-H)$ in the logarithm.

For the lower bound take independent Poisson counts of positive and negative steps at each position with both means $t/2$. Then $e^{-mt}Z_m(t)$ is the probability that the two resulting sums agree and that their total counts agree. Restrict each of the two lists to total count at most $n$, of probability at least $1/2$ eventually. The sums in one such list have support size at most $e^{mH}(6n)^d$ by the [norm packing estimate](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) before reduction. Indeed at a conjugate $z$ the modulus is at most $n\max(1,|z|^m)$. Including the count multiplies this bound by at most $n+1$. Cauchy–Schwarz proves (3).

## Endpoint and interior under the exponential weights

The mean of any cosine of a character under these weights is nondecreasing as one increases any nonnegative coupling. The [two-copy covariance argument](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#diminishing-increments-on-the-prime-cycle) works on the product of the prime cycle and the circle. In detail, the covariance with the cosine whose coupling changes is half the expected product of the two differences on independent copies. Substitute $Y+W,Y-W$ for the two copies with $Y,W$ independent Haar points before tilting. Doubling is onto and the new pair of copies is again independent Haar. Each difference becomes a product of two sines times $-2$, and each pair of tilt factors combines into an exponential of a product of cosines with nonnegative coefficient. Expanding the exponentials leaves a sum of squares.

Thus the increments $\ln Z_m(t)-\ln Z_{m-1}(t)$ are nondecreasing in $m$. Indeed integrate the mean of the first site's cosine as its coupling is increased from zero to $t$, and use shift invariance of the unweighted law for the remaining word. Sandwiching an increment between secants of lengths comparable to $n$ in (3) gives

~~~math
       \ln Z_m(t)-\ln Z_{m-1}(t)=t-H+o(s)
                   \qquad(3n/4\le m\le5n/4).                        \tag{4}
~~~

Removing either endpoint from the word of length $n$ gives the same partition function. Since $-\ln\mathbb E_{n,t} e^{-t c_i}=t\mathbb E_{n,t}c_i+O(t^2)$, at both endpoints $\mathbb E_{n,t}c_i=1-H/t+o(1)$. This still holds for $s\partial i=o(1)$, since shifting the interval by $\partial i$ changes each unnormalized density by a factor between $e^{-2t\partial i}$ and $e^{2t\partial i}$.

For $m=\lfloor\delta n\rfloor$ the average cosine mean tends to one. This follows by differentiating the convex function in (3) via secants at $t$ plus or minus a small fixed multiple of $s$. Choose a position with mean at least this average. Translate the window to place that position at any site $j$ with $\partial j\ge\delta n$ and add back the other sites. By the same covariance inequality $\mathbb E_{n,t}(1-c_j)=o(1)$ uniformly there. Consequently

~~~math
    \mathbb E_{n,t}e^{\mathrm i(\theta_i-\theta_j)}
          =\mathbb E_{n,t} c_i+o(1)\qquad(\partial j\ge\delta n),     \tag{5}
~~~

by the squared distance identity for the unit circle and symmetry. Without the restriction on $j$, the average over all $i,j$ also tends to one by (3) and convexity at $m=n$.

## Recovering individual powers of the spectrum

Write $w(\xi)=|n^{-1}\sum_{i<n}e^{2\pi\mathrm i\xi g_i/p}|^2$. Then $M_h=\mathbb E_\xi w^h$. Define $\nu_h$ to have density $w^h/M_h$ against the uniform law. On every compact interval of $2h/S$ inside $(1,\infty)$ we have

~~~math
                         \ln M_h=-S+o(S).                             \tag{6}
~~~

One proof uses the [comparison (3) with disjoint sums](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#paying-for-disjointness-at-the-same-size) and the [Tauberian coefficient formula (1)](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#the-statement-in-the-prime-cycle). The error $O(h^2/n)$ is $o(S)$ and the additive error $O(e^{-5h})$ is exponentially smaller than the probability in the latter formula.

We show that for all but $o(S)$ indices in $[a,b]$ there exists $t/s=\lambda+o(1)$ for which the marginal on $\xi$ of the exponential weights at $n,t$ is within $o(1)$ in total variation of $\nu_h$. Indeed integrating the auxiliary angle gives a mixture of the $\nu_k$ with weights proportional to

~~~math
          b_k=\frac{(nt/2)^{2k}}{(k!)^2}M_k,\qquad
                           \sum_{k\ge0} b_k=Z_n(t).                   \tag{7}
~~~

Put $l_k=\ln M_k$ and $v_k=l_{k+1}-l_k$. By log convexity of the moments the $v_k$ are nondecreasing, and by (6) they are uniformly $o(1)$ in a slightly enlarged compact interval. In particular their total variation there tends to zero. Choose a fixed small $\rho>0$ so the interval stays enlarged enough to allow $|k-h|\le 3\rho S$ and so all these $k$ are comparable with $S$. Apart from $o(S)$ indices $h$ we have

~~~math
      0\le v_{h+j}-v_{h-j}\le\epsilon_n j/S
            \qquad(1\le j\le 2\rho S),\qquad \epsilon_n\to0 .          \tag{8}
~~~

Indeed choose $\epsilon_n$ tending to zero more slowly than the total variation. From intervals violating (8) greedily select disjoint intervals in order of decreasing length. Their triple enlargements cover every violation, and their lengths sum to $o(S)$ since their slope increases sum to at most the total variation.

For each remaining $h$ take $nt/2=h e^{-v_h/2}$. This gives $t/s=\lambda+o(1)$. For $|j|\le 2\rho S$ we have

~~~math
         0\le l_{h+j}-l_h-jv_h\le\epsilon_n j^2/S .
~~~

For $|j|\le\rho S$, (7) then gives absolute bounds depending only on the interval and $\rho$,

~~~math
       C^{-1}e^{-Cj^2/S}\le b_{h+j}/b_h\le C e^{-c j^2/S}.             \tag{9}
~~~

Indeed after cancellation of the linear term the log factorial contribution is $-2\sum_{i=1}^j\ln(1+i/h)$ for $j>0$, and $2\sum_{i=0}^{|j|-1}\ln(1-i/h)$ for $j<0$. Taking $\rho$ sufficiently small gives (9).

The terms with $|k-h|>\rho S$ have exponentially small **normalized** mass. In fact the log moment generating function of $k$ in the mixture at real $u$ near zero is

~~~math
       \ln Z_n(t e^{u/2})-\ln Z_n(t)=nt(e^{u/2}-1)+o(S).
~~~

Apply the exponential Markov inequality with a sufficiently small fixed $u$ of either sign, using $nt/2=h+o(S)$. By (9) the remaining mixture puts all but an arbitrarily small mass in $|k-h|\le A\sqrt S$ for sufficiently large fixed $A$. In this last range with $k=h+j$,

~~~math
    \mathbb E_{\nu_h}
       \left(\frac{d\nu_{h+j}}{d\nu_h}-1\right)^2
          =\frac{M_{h+2j}M_h}{M_{h+j}^2}-1
          \le e^{4\epsilon_n A^2}-1=o(1).
~~~

Thus the mixture and $\nu_h$ agree in total variation up to $o(1)$, as asserted. Fourier inversion gives $M_h(g_i-g_j)/M_h$ as the expectation of $e^{\mathrm i(\theta_i-\theta_j)}$ under $\nu_h$. Using (5) proves (2), including the claim about two interior sites. The identity $M_{h+1}/M_h=\mathbb E_{\nu_h}w$ gives the average claim. Finally $2r/S\to1/\ln2$ lies inside $(1,\infty)$, so by choosing retained times in successively smaller neighborhoods we obtain the assertion at $h\sim r$.

## Removing the two end intervals

Let $J$ be the first $L$ and last $R$ sites together, $m=L+R$, with $sm$ bounded. Set

~~~math
          A=\frac1n\sum_{i\lt n}e^{2\pi\mathrm i\xi g_i/p},
             \qquad B=\frac1n\sum_{i\in J}e^{2\pi\mathrm i\xi g_i/p}.
~~~

Fourier inversion gives the left side of (1) exactly as $\mathbb E_\xi|A-B|^{2h}/M_h$. On $|A|<1/8$ the contribution is at most $(1/8+m/n)^{2h}/M_h=o(1)$ by (6) and $2h/S>1$. Elsewhere the integrand as a density against $\nu_h$ is

~~~math
          |1-B/A|^{2h}
             =\exp\left(-2h\mathop{\mathrm{Re}}(B/A)
                                   +O(h(m/n)^2)\right).
~~~

It is uniformly bounded since $hm/n=O(1)$, and the error is $o(1)$. Replace $\nu_h$ by the marginal in (7) for the chosen $t$. Under the joint exponential weights $e^{\mathrm i\phi}A\to1$ in mean square by (3) and convexity. Thus on $|A|\ge1/8$ the exponent differs in mean absolute value by $o(1)$ from $-t\sum_{i\in J}c_i$, since $nt/(2h)\to1$. The complementary event has probability $o(1)$ and the replacement exponential is bounded there as well. The result is

~~~math
     \mathbb E_{n,t}\exp\left(-t\sum_{i\in J}c_i\right)+o(1)
      =\frac{Z_{n-m}(t)}{Z_n(t)}+o(1)
      =e^{-m(t-H)}+o(1).
~~~

The last equality sums (4) over $m=O(1/s)$ increments. This proves (1). Unconditionally the corresponding probability is $(1-m/n)^{2h}$, giving the stated comparison.

## All visits on a prescribed interior set

The same approximation gives the entire law of a sparse set of sites. Take any set $I$ with $\partial i\ge\delta n$ on $I$ and $s|I|$ bounded. For $i\in I$ write $N_i^+,N_i^-$ for the numbers of positive and negative visits to $i$. Let $\pi$ be the product law with independent Poisson variables of mean $h/n$ for each of these $2|I|$ counts. Uniformly for the retained times and gaps in (1),

~~~math
  \sum_v\left|
   \Pr\big((N_i^+,N_i^-)_{i\in I}=v,\ U\ge L,\ V\ge R
                         \mid\text{return at }h\big)
       -e^{-(\lambda-1)s(L+R)}\pi(v)\right|=o(1).                      \tag{10}
~~~

Here $I$ can be chosen after seeing the multiplier. In particular, taking $L=R=0$ gives total variation convergence for the complete list of occupancies.

For a power series in the variables $z_i^\pm$ take the sum of absolute values of all coefficients as norm. It is submultiplicative, so the exponential series and its usual norm bounds apply. Write $u_i=e^{2\pi\mathrm i\xi g_i/p}$. The generating function of the first measure in (10) is

~~~math
 \frac1{M_h}\mathbb E_\xi
  \left(A-B+\frac1n\sum_{i\in I}(z_i^+-1)u_i\right)^h
  \left(\bar A-\bar B+\frac1n\sum_{i\in I}(z_i^--1)\bar u_i\right)^h .
~~~

Indeed Fourier inversion imposes return, the end sites in $J$ are omitted, and $I$ is disjoint from $J$ eventually. On $|A|<1/8$ the norm of this contribution is at most $(1/8+(m+2|I|)/n)^{2h}/M_h=o(1)$. Elsewhere divide the first factor by $A$ and the second by $\bar A$, changing the measure to $\nu_h$. Each new base is within $O(1/S)$ of one in norm. Taking logarithms to first order, the product differs in norm by $O(1/S)$ from

~~~math
       \exp\left(-2h\mathop{\mathrm{Re}}(B/A)
             +\frac hn\sum_{i\in I}\left(
                (z_i^+-1)u_i/A+(z_i^--1)\bar u_i/\bar A\right)\right).
~~~

By (2) for two interior sites and the estimate of the average phase, $\max_{i\in I}\mathbb E_{\nu_h}|u_i-A|=o(1)$. This also follows directly by transferring $\mathbb E_{n,t}|e^{\mathrm i\theta_i}-e^{\mathrm i\phi}A|=o(1)$ using the marginal approximation. Thus replacing every $u_i/A$ and its conjugate by one costs $o(1)$ in expected norm, since the exponents are bounded in norm and $h|I|/n=O(1)$. The variable part of the exponential now generates $\pi$ and the scalar part averages to the value in (1). This proves (10).
