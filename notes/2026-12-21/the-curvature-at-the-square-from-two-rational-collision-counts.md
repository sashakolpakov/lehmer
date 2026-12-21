# The curvature at the square from two rational collision counts

## A finite experiment at a single collision order

Let $k$ be a sufficiently large fixed integer and $N\ge1$. Average over $kN$-bit primes $p$ and sum over multipliers $x$ with

~~~math
                      \sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2 .
~~~

For two independent fair binary polynomials $f,g$ starting at degree zero let $U$ be the probability of equality at $x$ at length $N$ and $W$ the probability of agreement modulo $(T-x)^k$ at length $kN$. Include identical words.

Draw independent uniform labels from $M=k^2 N$ labels until the first repeat. Let $L$ count the distinct labels drawn before the repeat, capped at $kN$. Given $L$, on each trial stop if either a fresh $W$-collision occurs or $L$ independent extra fair bits are all zero. The mean number of trials, including the last, is

~~~math
                  R(W)=\mathbb E_L\frac1{W+(1-W)2^{-L}} .
~~~

This is a finite rational calculation from $W$. The extra stopping rule shortens the original waiting time $1/W$, while keeping its logarithm to relative accuracy $O(1/k)$ up to an additive constant.

Write $B=\ln2$ and define

~~~math
  \begin{aligned}
       a_N(d)&=\mathbb E_p\sum_x U^{k^2-d}R(W),
       \\ P_N(d)&=N^{-1}\ln(1+a_N(d)),\qquad
       P(d)=\lim_{N\to\infty}P_N(d) \qquad (-1\le d\le1).
  \end{aligned}
~~~

The coefficients $a_N(d)$ are rational at the integer choices of $d$.

**Theorem.** The limit exists. Unconditionally $P(d)=0$ for $-1\le d\le0$. At zero $a_N(0)$ and every fixed derivative in $d$ tend to zero faster than every inverse power of $N$. Under uniform exponential growth of ordinary binary subset sums, $P$ vanishes on $[-1,1]$ for every sufficiently large $k$.

If growth fails, uniformly for $0<d\le1$ and all sufficiently large $k$,

~~~math
 \boxed{\displaystyle
      P(d)=k^2(e^{-v}+v-1)+O(\exp(-c k/\sqrt d)),
                   \qquad v=\frac{d\ln2}{k^2}.}                       \tag{1}
~~~

In particular

~~~math
        \lim_{d\downarrow0}\frac{2P(d)}{d^2}
                       =\frac{(\ln2)^2}{k^2},
        \qquad
        \lim_{k\to\infty} k^2 P(1)=\frac{(\ln2)^2}{2}.                 \tag{2}
~~~

The first limit is taken at each fixed sufficiently large $k$. Every derivative of $P_N$ at zero tends to zero, but failure would give a nonzero right quadratic term after the length limit. Proving that the limit has a second derivative at zero for even one sufficiently large $k$ would suffice for growth. This regularity is open.

## Computing the correction from the stopping rule

Put $y=-N^{-1}\ln W\in[0,kB]$. Uniformly on this interval,

~~~math
  \begin{aligned}
      \ln R(W)&=N F(y)+O(1),
      \\ F(y)&=y-k^2\big((1-a)\ln(1-a)+a\big),\qquad
                           a=\frac{y}{k^2 B}.
  \end{aligned}                                                       \tag{3}
~~~

Indeed $q_j=\Pr(L\ge j)=\prod_{0\le i<j}(1-i/M)$ for $0\le j\le kN$. Let $h=\lfloor Ny/B\rfloor$. For each $L$ the conditional mean is within an absolute factor of $2^{\min(L,h)}$, since its reciprocal lies between the larger of $W,2^{-L}$ and twice that value. Hence

~~~math
              R(W)\asymp 2^h q_h .
~~~

For the upper bound sum $2^j q_j$ through $h$. Successive terms increase by a factor at least $2(1-1/k)\ge3/2$ when $k\ge4$. For the lower bound retain $L\ge h$. Replacing $\sum_{i<h}\ln(1-i/M)$ by $`M\int_0^a\ln(1-s)\,ds`$ costs $O(1)$ by monotonicity and rounding. This proves (3). In particular

~~~math
       0\lt F'(y)=1+B^{-1}\ln(1-a)\le1,\qquad
       \frac{y^2}{2 k^2 B^2}\le y-F(y)\ll \frac{y^2}{k^2}.            \tag{4}
~~~

For $W^b$ with any integer $b\ge1$, the same proof gives $\ln R(W^b)=NF(\min(by,kB))+O(1)$ by capping $h$ at $kN$.

## An exact formula with finitely many independent copies

There is a version of (1) with **zero error**, using the same two counts. Set

~~~math
 \begin{aligned}
  \widetilde a_N(d)&=\mathbb E_p\sum_x
     \sum_{b=1}^{N}2^{-\lceil N/b\rceil}
                          U^{b(k^2-d)}R(W^b),
  \\ \widetilde P(d)&=\lim_{N\to\infty}
                   \frac1N\ln(1+\widetilde a_N(d)).
 \end{aligned}
~~~

For $b$ independent copies require all $b$ collision events. The extra factor is the probability of an all-zero string of $\lceil N/b\rceil$ fair bits. At integer $d$ this still uses rational numbers only.

**Exact alternative.** For all sufficiently large $k$ the limit exists throughout $[-1,1]$. Under growth it vanishes identically. Under failure,

~~~math
   \boxed{\displaystyle
       \widetilde P(d)=
         \begin{cases}
                  0 & -1\le d\le 0,
                  \\ k^2(e^{-v}+v-1) & 0\lt d\le1 .
         \end{cases}}                                                 \tag{5}
~~~

In either case, for fixed $k$ and sufficiently large $N$,

~~~math
      \widetilde a_N(0)\le
         \exp\left(-c k^{2/3}N
                  \left(\frac{\ln\ln N}{\ln N}\right)^2\right).        \tag{6}
~~~

These assertions admit a proof at the primes directly.

### Upper bounds for every prime

Write $t=-N^{-1}\ln U$, $y=-N^{-1}\ln W$, $r=k^2-d$, $T=bt$ and $Y=\min(by,kB)$. At fixed $b$ the log summand divided by $N$ is

~~~math
                    F(Y)-rT-B/b+O(1/N).
~~~

If $T>2/k$, the total even over $2^{kN}$ multipliers is exponentially small since $F(Y)\le kB$ and $2kB-2r/k<-c k$. Under growth $t\gg1$ by the [ordinary support comparison](the-number-of-ordinary-collisions-needed-for-convergence.md#the-upper-estimate-for-the-sum), so this covers every term for large $k$.

Suppose $T\le2/k$. The [signed bound (1)](the-quadratic-collision-exponent-to-within-one-integer.md#a-signed-bound-for-all-short-lengths) gives

~~~math
          Y\le k^2 T+C b k^2\exp(-c_0/\sqrt t)
                 \le k^2 T+B/(8b).                                   \tag{7}
~~~

The last inequality is uniform by $t\le2/(kb)$. For all $d\in[-1,1]$ maximize $F(Y)-(r/k^2)Y$ over $[0,kB]$. By (4) the answer is zero for $d\le0$. For $d>0$ the maximizer and value are

~~~math
     y_*=k^2 B(1-e^{-v}),\qquad
     G(d)=k^2(e^{-v}+v-1),                                            \tag{8}
~~~

with $`y_*`$ in the interval. Write $G(d)=0$ for $d\le0$. Hence $F(Y)-rT\le G(d)+B/(4b)$.

At this same $b$, the full ordinary peak at length $kN$ is at least $U^k\ge\exp(-2N/b)$ by splitting into blocks. Thus the [number of eligible multipliers in this range](../2026-12-18/counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md) is at most

~~~math
        \exp\left(C kN (2/(kb))^{9/4}(\ln(kb))^{1/4}\right)
                     \le \exp(BN/(4b)).
~~~

The remaining factor $\exp(-BN/(2b))$ can be discarded for the rate bound. Summing $N$ choices proves $\limsup\widetilde P_N(d)\le G(d)$, where $\widetilde P_N$ denotes the finite expression defining the limit.

At $d=0$ we can retain a further loss of $c k^2 T^2$. In fact when $Y\ge k^2T/2$ use (4) in addition to (7). When $Y<k^2T/2$ use $F(Y)\le Y$ and $T\le1$. After counting, the loss per position is at least a constant times

~~~math
             1/b+k^2 b^2 t^2\gg (kt)^{2/3}
~~~

by the arithmetic-geometric mean inequality. The [short word lower bound](the-number-of-ordinary-collisions-needed-for-convergence.md#the-upper-estimate-for-the-sum) gives $t\gg(\ln\ln N/\ln N)^3$. This proves (6), absorbing the factor $N$ for the number of copies.

### Attaining the upper bound under failure

By the [ordinary growth criterion](the-number-of-ordinary-collisions-needed-for-convergence.md#why-one-fewer-collision-would-suffice) there exist nontorsion units of log measures $H\downarrow0$. Fix $d>0$, put $`H_*=y_*/k^2`$, and along this sequence take $`b=\lfloor H_*/H\rfloor`$. Hold the unit and $b$ fixed while $N\to\infty$. They eventually satisfy $b\le N$. For a positive proportion of primes at **each** sufficiently large bit length $kN$ there is a multiplier with

~~~math
                  t\le H+o(1),\qquad y\ge k\Phi_{\pi^2}(kH)
~~~

by the [two estimates (5)](convergence-at-the-exact-square-after-averaging-collision-orders.md#sharpness-at-the-square) for a sufficiently small fixed $H$. Here $\Phi_{\pi^2}(h)/h\to1$ as $h\downarrow0$. Monotonicity in (4) gives

~~~math
    \liminf_{N\to\infty}\widetilde P_N(d)
        \ge F\big(\min(b k\Phi_{\pi^2}(kH),kB)\big)-rbH-B/b .
~~~

As $H\downarrow0$ we have $`bH\to H_*`$ and $b\to\infty$. The right side tends to $`F(y_*)-rH_*=G(d)`$. This proves (5). The order of limits is essential since the proportion of primes can depend on the unit.

### A derivative test at the boundary

For $\widetilde F(z)=\sum_{N\ge1}\widetilde a_N(0)z^N$ put

~~~math
             D_m=\left(\widetilde F^{(m)}(1)/m!\right)^{1/m}.
~~~

By (6) and the [binomial series argument](convergence-at-the-exact-square-after-averaging-collision-orders.md#a-tauberian-test-using-any-subsequence-of-derivatives),

~~~math
                       D_m\ll_k (\ln m/\ln\ln m)^2 .                  \tag{9}
~~~

Under growth the sequence is bounded for large $k$. Under failure $D_m\to\infty$. Indeed for any fixed $b$ take a fixed unit with $H$ arbitrarily small, use $R(W^b)\ge1$ and $t\le H+o(1)$ at a positive fraction of primes as above. This gives $\liminf_N N^{-1}\ln\widetilde a_N(0)\ge-bk^2H-B/b$. Send $H$ to zero, then $b$ to infinity. Thus the $`N`$th roots tend to one and the same binomial argument applies. In this case $\widetilde F$ is smooth and singular at one.

## The rate for a single copy

For a monic irreducible integer unit polynomial $Q$ with nontorsion roots let $C_j(l;Q)$ be the probability of divisibility of a length-$`l`$ difference by $Q^j$. Set

~~~math
           t=-\frac1l\ln C_1(l;Q),\qquad
           y=-\frac1l\ln C_k(kl;Q).
~~~

Then for $r=k^2-d$,

~~~math
            P(d)=\sup_{Q,l\ge1}\big(F(y)-rt\big)_+ .                  \tag{10}
~~~

The supremum uses all such $Q$ and positive integer lengths. We detail why the [two-length formula (6)](recovering-the-collision-radius-at-the-full-prime-width.md#an-ordinary-average-over-all-the-primes-and-multipliers) persists after changing the waiting time.

For the upper bound the original proof separates identical differences and labels each nonzero short difference at $x$ by an irreducible factor vanishing there. The part from identical differences, the part without a label carrying half the nonidentical mass, and the part with a dominant label of sufficiently large log measure are bounded exactly as there since $R(W)\le1/W$. Their total has nonpositive upper exponential rate because $r\ge2k$. In the remaining part there are $\exp(o(N))$ multipliers per prime. The mass $U-2^{-N}$ is at most twice $C_1(N;Q)$ for the selected label, and $W\ge C_k(kN;Q)$. By (3) and monotonicity the contribution of $(U-2^{-N})^r R(W)$ at this multiplier is at most $2^r\exp(N(F(y)-rt)+O(1))$ evaluated at $l=N$. The convexity factor $2^{r-1}$ for splitting the ordinary probability costs zero in the limit at fixed $k$.

For the lower bound any strictly positive candidate in (10) also has $y-rt>0$, since $F(y)\le y$. The [repetition and reduction](recovering-the-collision-radius-at-the-full-prime-width.md#repeating-an-integer-table-before-reduction) for (6) then realize both normalized costs to within $o(1)$ at a positive proportion of primes at every sufficiently large bit length $kN$. Apply continuity and (3). This proves (10) and existence of the limit.

### Locating the possible maximizing rates

The following argument works both for the integer inputs to (10) and for the original prime inputs with $t=-N^{-1}\ln U$, $y=-N^{-1}\ln W$. For $t>2/k$ one has $F(y)\le kB<rt$. For $t\le2/k$, the signed comparison and (4) give

~~~math
                    F(y)-k^2t\le -c k^2t^2 .                         \tag{11}
~~~

Indeed if $y<k^2t/2$ this follows at once. Otherwise use $y\le k^2t+Ck^2 e^{-c_0/\sqrt t}$ and the loss $y-F(y)\gg k^2 t^2$ to absorb the error, uniformly for large $k$. This proves $P(d)=0$ on the negative side and at zero. At the primes, the [dyadic counting argument](convergence-at-the-exact-square-after-averaging-collision-orders.md#summing-over-the-multipliers) applies with the stronger loss $c k^2 Nt^2$, giving the claimed decay of $a_N(0)$. Each differentiation costs at most $NB$ per term. The derivatives of $P_N$ at zero therefore tend to zero as well. Under growth, the earlier bound for $T>2/k$ with $b=1$ applies without the extra weight and proves the vanishing of $P$.

For $d>0$, (11) restricts every positive candidate to $t\ll d/k^2$. Thus $y\le k^2t+Ck^2\exp(-c k/\sqrt d)$, and the optimization in (8) gives

~~~math
                    P(d)\le G(d)+C\exp(-c'k/\sqrt d).
~~~

Under failure, positive log measures of algebraic units are [dense on the positive half-line](an-abel-test-one-collision-below-the-square.md#under-failure-every-small-positive-rate-can-be-tested). Choose them approaching $`H_*=B(1-e^{-v})`$ and use the same lower bound as for (5) with one copy and no extra weight. This gives

~~~math
    P(d)\ge F(k\Phi_{\pi^2}(kH_*))-rH_*
                       \ge G(d)-C\exp(-c k/d).
~~~

For the last inequality use the [truncated Gaussian error](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs),

~~~math
       0\le h-\Phi_{\pi^2}(h)
              \le C\sqrt h\exp(-\pi^2/(8h))
~~~

at $`h=kH_*\asymp d/k`$, together with the Lipschitz bound (4). This proves (1) and (2).

Both $P_N$ and $P$ are convex, by Hölder and passage to the limit. Consequently under failure, for $0<d\le1/2$ the one-sided derivatives satisfy

~~~math
              P'_\pm(d)=B(1-e^{-v})+O(\exp(-c' k/\sqrt d)).
~~~

Indeed sandwich them between secants of length $\exp(-c'k/\sqrt d)$ on both sides and apply (1) with $c'$ sufficiently smaller than its error constant. The second derivative of $G$ is bounded, so the secant errors have the stated size. This requires no differentiability on a punctured interval.

## What a positive proof would have to control

For the finite sum defining $1+a_N(d)$ put probability on its terms proportional to their weights. Let $Z$ equal $-\ln U$ on a multiplier term and zero on the constant term. Direct differentiation gives

~~~math
              P_N''(d)=\frac{\mathop{\mathrm{Var}}_d Z}{N}.
~~~

For fixed $k$ and each $0<d\le1$,

~~~math
    \lim_{N\to\infty}\frac{2}{d^2}
       \int_0^d(d-s)\frac{\mathop{\mathrm{Var}}_s Z}{N}\,ds
                             =\frac{2P(d)}{d^2}.                     \tag{12}
~~~

This follows by integrating twice and using $P_N(0),P_N'(0)\to0$. Thus a bound with a fixed positive margin below $(\ln2)^2/k^2$ for the left side along any sequence $d\downarrow0$ would prove growth. The estimates on the derivatives at zero do not supply this control on the interval.

## How much curvature must concentrate near zero

There is a weaker sufficient upper bound if we use the independent copies in (5). Set $h_N=(\ln\ln N/\ln N)^3$. For fixed sufficiently large $k$, failure forces

~~~math
        \boxed{\displaystyle
          \lim_{N\to\infty}\frac{1}{N h_N}
                \max_{0\le d\le1}\widetilde P_N''(d)=+\infty .}       \tag{13}
~~~

Thus a bound $O_k(Nh_N)$ along any unbounded sequence of lengths for one such $k$ would suffice for growth. It would allow the curvature to grow almost linearly. Under growth it actually decays exponentially, by the estimate for $T>2/k$ and the bound $bNt\le BN^2$ on the variable being differentiated.

To prove (13), assume failure. By (5) and (6) the unique solution of $\widetilde a_N(d_N)=1$ belongs to $(0,1)$ eventually, and $d_N\to0$. Strict monotonicity follows since $U<1$ on every term. Use the probability defined by the weights in $1+\widetilde a_N(d_N)$. Exactly half the mass is at the constant term. On the remaining terms let $T=bt$ as before, and give the constant term $T=0$. Then $`\widetilde P_N''(d_N)=N\mathop{\mathrm{Var}}(T)`$.

For $T\le2/k$, retain the estimates at $d=0$ in the proof of (6). After counting multipliers, for each $b$ the sum over terms satisfying

~~~math
                            d_N T\le B/(4b)
~~~

is bounded by a constant times $\exp(-cN(1/b+k^2 b^2 h_N^2))$. In fact the positive tilt $d_NT$ uses at most half the remaining loss $B/(2b)$, and $t\gg h_N$. Thus even after summing $b$ these terms have mass $o(1)$. Terms with $T>2/k$ also have mass $o(1)$. On all but $o(1)$ of the nonconstant mass we therefore have

~~~math
              T^2>\frac{Bt}{4d_N}\gg\frac{h_N}{d_N}.
~~~

Taking two independent samples, one at zero and one in this set, proves $`\mathop{\mathrm{Var}}(T)\gg h_N/d_N`$. This proves (13). The same argument with the retained quadratic loss shows $d_N\gg_k h_N^{1/3}$, since terms with $d_NT\le c k^2 T^2$ for a sufficiently small absolute $c$ also have mass $o(1)$. The existence of such a concentration of curvature remains unresolved.
