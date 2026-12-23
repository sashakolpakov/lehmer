# An Abel transform of paths in one prime cycle

Take an odd prime $p$, $`n=\lceil\log_2 p\rceil`$ and a multiplier $x$ of order at least $n$. Use

~~~math
   A_t=\sum_{j=0}^{t-1}\{0,x^j\},\qquad S_t=\ln|A_t|,\qquad s=S_n/n,
    \qquad D=(A_n-A_n)\cap x^{-n}(A_n-A_n).
~~~

On the $k$ elements of $D$ set $T(y,z)=\Pr(y-xz=\xi)$ where $\xi$ is the difference of two independent fair bits. Write

~~~math
    b=\ln k,\qquad B=1+b,\qquad P_l=\frac{\mathbf 1^{\mathsf T}T^l\mathbf 1}{k}.
~~~

Thus $`P_l`$ is the probability of remaining in $D$ for $l$ steps from a uniform initial vertex. We have $`P_0=1`$ and $`P_l`$ is nonincreasing. Take the Abel transform of its $B$-th roots, with an exponential parameter,

~~~math
            F(\lambda)=\frac1B\sum_{l=0}^n P_l^{1/B}e^{-\lambda l/B}.
~~~

Taking roots keeps probabilities of order $k^{-a}$ visible as terms of order $e^{-a}$. The sum only uses the one specified matrix.

## A two-sided bound with absolute constants

**Theorem.** For every eligible input and every $0\le\lambda\le1$,

~~~math
               \boxed{\displaystyle F(\lambda)\asymp\frac1{s+\lambda}.} \tag{1}
~~~

Consequently uniform exponential growth is equivalent to boundedness of these transforms over all inputs and $`0<\lambda\le1`$. The absolute upper bound independent of $s$ and $\lambda$ remains open.

To prove the upper estimate let $`R_l`$ be minus the log probability of equality of two independent ordinary fair binary readings of length $l$. Their difference has largest atom at zero by Cauchy–Schwarz. Endpoints prescribe that difference, so for $1\le l\le n$,

~~~math
           P_l\le k e^{-R_l},\qquad
           R_l\ge S_l/96\ge ls/192.                                  \tag{2}
~~~

Here we used the [binary atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and $`S_n\le\lceil n/l\rceil S_l`$. Thus $`P_l^{1/B}\le e\exp(-ls/(192B))`$. Sum the geometric series, using $B\ge1$.

For the lower estimate the [two-block path count (1)](binary-codes-separated-by-paths-in-the-two-block-overlap.md#an-inequality-for-every-distribution-of-words) gives

~~~math
                  \ln P_l\ge 2S_{n-l}-S_{2n-l}-b .                    \tag{3}
~~~

Along any sequence with $s\to0$, the [common orbit estimate and its proof](a-common-orbit-in-the-two-block-overlap-at-every-prime.md#a-gap-that-works-for-every-shift-at-once) give $b\to\infty$, $b\le(1+o(1))ns$ and $`\ln P_l\ge-2ls-o(b)`$ uniformly for $l\le n/2$ and $ls=O(b)$. Take all integers

~~~math
              0\le l\le \frac{B}{4(s+\lambda)} .
~~~

Eventually they satisfy those constraints. Each summand before division by $B$ is bounded below by an absolute positive constant. This proves the lower bound for sufficiently small $s$. At $s$ bounded away from zero, use the loop at zero to get $`P_l\ge e^{-b}2^{-l}`$. Summing up to $\min(n,\lfloor B\rfloor)$ gives $F(\lambda)\gg1$ since $B\le 1+\ln p\le1+n\ln2$. This completes (1).

## What a bound at the Abel endpoint would imply

Even without the lower estimate, if $F(0)\le M$, then monotonicity gives for every $0\le l\le n$

~~~math
                     P_l\le\left(\frac{MB}{l+1}\right)^B .
~~~

At any $l+1\ge e^2 M B$ in this range the sum of **all** entries of $T^l$ is at most $e^{-B}$. By multiplying blocks, this gives exponential decay beyond that length, since the sum of entries is submultiplicative on nonnegative matrices. Thus controlling the Abel sum would give a uniform estimate on the time needed to make the whole matrix small. Each polynomial has a finite value at zero. The issue is uniformity across the matrices.

## The limiting transform at the leading constant

Suppose that $s\sim(9/4)(\ln\ln n/\ln n)^3$ along some sequence. Then for every fixed $\lambda\ge0$,

~~~math
         \boxed{\displaystyle
            sF(\lambda s)\ \longrightarrow\ \frac1{1+\lambda}.}        \tag{4}
~~~

The corresponding pointwise assertion, uniform for bounded $t\ge0$, is

~~~math
          \boxed{\displaystyle
          P_{\lfloor tB/s\rfloor}^{1/B}\ \longrightarrow\ e^{-t}.}     \tag{5}
~~~

The existence of a sequence at the assumed scale is unknown. The proof gives the same leading log probability for fair word differences as for the minimizing distribution in the [code estimate (2)](binary-codes-separated-by-paths-in-the-two-block-overlap.md#the-code-size-at-the-leading-constant).

### The path profile

For $ls=O(b)$ we have $l=o(n)$ and the strengthened estimate in (3) gives $`\ln P_l\ge-ls-o(b)`$ by [recovery of the increment](a-common-orbit-in-the-two-block-overlap-at-every-prime.md#recovering-one-copy-of-the-increment). For $ls\le b$, a fixed label word determines $`y_0-x^l y_l`$. By the [intersection packing bound](the-first-injective-shift-of-ordinary-subset-sum-differences.md#the-same-set-before-and-after-reduction) there are at most $\exp(b-ls+o(b))$ such endpoint pairs. Dividing by $k$ gives the matching upper bound.

For $b\le ls=O(b)$ we show

~~~math
                         R_l\ge ls+b-o(b).                            \tag{6}
~~~

We give the details since an estimate for the size of the support alone would give the wrong direction here. Use the [lift and native count](the-first-injective-shift-of-ordinary-subset-sum-differences.md#the-native-count-fixes-the-logarithmic-size) to a unit $\alpha$ of degree $d$ and log measure $H\sim s$, with $b\sim d\ln d/2$. All the partitions through length $n$ agree at the prime and the unit. The power basis upper bound in that proof gives $`S_l=O(b)`$ since $l\le n$ and $\ln n\sim\ln d$.

Put $`c_*=12^{-1/3}/2`$ and $`L=\lceil(c_*/3)d H^{-4/3}\ln(1/H)\rceil`$. We have $LH\sim b/3$, so $L\le l$. The [fourth root estimate (1)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives

~~~math
                  R_L\ge LH+b-o(b).
~~~

Indeed writing $q=L/d$, the lower bound per degree is $24^{-1/4}q^{1/4}(\ln q+\ln\ln q-O(1))^{3/4}$. Here $\ln q\sim(4/3)\ln(1/H)$ and $`c_*dH^{-1/3}\ln(1/H)\sim b`$. Substitution gives $(4/3-o(1))b$ for the total.

Fit the polynomial at **length $l$** for the native unit as in [the collision estimate (5)](the-state-cost-of-surviving-every-binary-mask.md#sharpness-at-a-low-rate). Denote its degree by $f$, log measure by $h$ and log covolume of the first $j$ coefficient shifts minus $jh$ by $J(j)$. The estimate applies since $`S_l/l=O(s)`$. We have $h\ge H$, $lh=O(b)$, $J(l)=O(b)$, $f=o(b)$ and

~~~math
                        R_l\ge lh+J(l)-o(b).
~~~

At length $L$ use this **same polynomial** as a trial. In the integral power basis for the quotient by that polynomial, let $G$ be the sum of the outer products of the first $L$ power columns. It dominates the identity since $L\ge f$. The random remainder vector of fair bits has covariance $G/4$. Add independent uniform noise in a centered unit cube. The differential entropy equals the original discrete entropy by disjointness, and the covariance is at most $G$. By the Gaussian maximum entropy bound and the [Gram identity (2)](the-state-cost-of-surviving-every-binary-mask.md#the-intersection-of-two-ellipsoids),

~~~math
          R_L\le\tfrac12\ln\det G+O(f)
                 =(L-f)h+J(L-f)+O(f).
~~~

Indeed the vector determines the ordinary reading, and collision entropy is at most Shannon entropy. Since $J$ is nondecreasing, subtraction yields $`R_l\ge R_L+(l-L)H-o(b)`$. This proves (6) as $l(s-H)=o(b)$. Now (2) proves the upper bound $`\ln P_l\le-ls+o(b)`$ also in this range. This proves (5).

### Abelian and Tauberian directions

Equation (5) gives (4) by Riemann summation with mesh $s/B$. The endpoint $ns/B$ tends to infinity and the tails are bounded using $e\exp(-t/192)$ from (2) at the mesh points.

Conversely, assume (4) even just at the nonnegative integers, with $s/B\to0$ and $ns/B\to\infty$. Put mass $`(s/B)P_l^{1/B}`$ at $`u_l=\exp(-ls/B)`$ on $[0,1]$ for $0\le l\le n$. The integer moments, including the mass, tend to $1/(1+j)$ at order $j$. By polynomial approximation the measures converge weakly to the uniform measure on $[0,1]$. Consequently the sums over any fixed time interval $[a,c]$ converge to $`\int_a^c e^{-t}\,dt`$. The limiting measure has no atoms at the endpoints.

For $t>0$, averaging on $[t-\epsilon,t]$ and $[t,t+\epsilon]$ bounds the term at $\lfloor tB/s\rfloor$ from above and below by monotonicity, up to an endpoint error tending to zero. Let $\epsilon$ decrease to zero to obtain (5). At zero the value is one. Monotonicity and continuity of the limit give uniform convergence on compact intervals by partitioning into sufficiently short subintervals.
