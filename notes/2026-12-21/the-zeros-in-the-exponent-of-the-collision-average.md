# The zeros in the exponent of the collision average

## A complex perturbation of the square

Take $k\ge3$, $N\ge1$. Average over primes $p$ of bit length $kN$ and sum over multipliers $x$ with

~~~math
                   \sqrt p\lt\mathop{\mathrm{ord}}_p(x)\le(p-1)/2 .
~~~

For two independent uniform binary polynomials $f,g$ starting at degree zero, let $U$ be the probability of equality at $x$ at length $N$ and let $W$ be the probability of equality modulo $(T-x)^k$ over the prime field at length $kN$. Include identical pairs. Consider the entire function

~~~math
       A_{k,z}(N)=1+\mathbb E_p\sum_x\frac{U^{k^2-z}}{W},
       \qquad U^{k^2-z}=U^{k^2}\exp(-z\ln U).
~~~

Its zeros $\zeta$ in the exponent variable $z$ are counted with multiplicity. Write

~~~math
                s_{k,r}=\lim_{N\to\infty}\frac1N\ln A_{k,r}(N)
                              \qquad(0\le r\le1)
~~~

as in the [Abel test (3)](an-abel-test-one-collision-below-the-square.md#the-rate-at-a-real-exponent). The normalization uses the short length $N$.

**Theorem.** Under uniform exponential growth of ordinary binary subset sums, for each sufficiently large $k$ and all sufficiently large $N$ depending on $k$, there are no zeros in $\Re z\le1$.

Suppose instead that growth fails. Let

~~~math
       H_k=\left\lfloor\frac{\sqrt k}{\ln k}\right\rfloor,
             \qquad r_h=2^{-h}\quad (1\le h\le H_k).
~~~

There are sets $`I_k\subseteq\{1,\ldots,H_k\}`$ omitting at most $O((\ln k)^2)$ indices, independent of $N$, for which every continuous compactly supported function $\varphi$ on $\mathbb C$ satisfies

~~~math
  \boxed{\displaystyle
    \lim_{k\to\infty}\limsup_{N\to\infty}\max_{h\in I_k}
       \left|
         \frac{\sum_\zeta\varphi(\zeta/r_h)}{N s_{k,r_h}}
           -\frac1{2\pi}\int_{\mathbb R}\varphi(iy)\,dy
       \right|=0 .}                                                   \tag{1}
~~~

In particular, on these scales the number of zeros in $|z|\lt r_h$ is $(1/\pi+o(1))N s_{k,r_h}$, with the same order of limits. The fraction of these zeros outside any fixed open double sector about the imaginary axis tends to zero. The conclusion also holds on all but a vanishing fraction of the first $\lfloor k^{1/3}\rfloor$ scales.

There is a test requiring no choice of scales. Fix any $0\lt\delta\lt1$ and put

~~~math
    \mathcal A_k=\left\{z:
        e^{-\sqrt k/\ln k}\lt |z|\lt\frac1{\ln k},\qquad
                      |\Re z|\lt\delta|z|\right\}.
~~~

Under failure,

~~~math
   \boxed{\displaystyle
       \liminf_{k\to\infty}\frac{k}{\ln k}
       \liminf_{N\to\infty}\frac1N
                \sum_{\zeta\in\mathcal A_k}\frac1{|\zeta|}
                            =+\infty.}                   \tag{2}
~~~

Thus any finite upper bound along a subsequence of orders, with the inner lower limit as stated, would prove uniform growth. Bounding that sum remains open.

## Real estimates and regular radii

For real $x$, $A_{k,x}(N)$ is increasing in the weak sense, is at least one, and its logarithm is convex by Hölder. We have

~~~math
              |A_{k,z}(N)|\le A_{k,\Re z}(N),\qquad
          |A_{k,z}(N)-1|\le A_{k,\Re z}(N)-1 .
~~~

Under growth the [linear bound on the required exponent](the-number-of-ordinary-collisions-needed-for-convergence.md#the-upper-estimate-for-the-sum) gives $A_{k,1}(N)-1\to0$ at every sufficiently large fixed $k$. This proves the zero-free assertion.

Assume failure for the rest of the proof. By [the upper and lower rate bounds (4)–(6)](an-abel-test-one-collision-below-the-square.md#under-failure-every-small-positive-rate-can-be-tested),

~~~math
 \begin{aligned}
       0\le s_{k,0}&\le C e^{-c\sqrt k},
       \\ \left(\frac{\pi^2}{8}-o(1)\right)
               \frac{r}{k\ln(k^2/r)}
           &\le s_{k,r}
              \le \frac{k\ln2}{k^2-r}\,r+C e^{-c\sqrt k}
                        \qquad(0\lt r\le1) .
 \end{aligned}                                                        \tag{3}
~~~

The error is uniform in $r$ as $k\to\infty$. Convexity passes to the limit, so the secant

~~~math
                    q_k(r)=\frac{s_{k,r}-s_{k,0}}r
~~~

is nondecreasing. For $2^{-H_k}\le r\le1$,

~~~math
          c_1 k^{-3/2}\le q_k(r)\le C_1/k,
              \qquad s_{k,0}=o(r q_k(r))                              \tag{4}
~~~

uniformly. Indeed $e^{-c\sqrt k}/r$ is smaller than every negative power of $k$ on this interval. The total variation of $\ln q_k$ there is $O(\ln k)$.

Let $b=\lceil\sqrt{\ln k}\rceil$. Retain indices $b+1\le h\le H_k-b$ with

~~~math
              \ln q_k(r_{h-b})-\ln q_k(r_{h+b})\le 1/b.
~~~

These define $I_k$. The sum of the left sides is at most $2b$ times the total variation, by telescoping. Thus the number omitted including the ends is $O(b^2\ln k)=O((\ln k)^2)$. For every fixed $x>0$ we obtain

~~~math
            \frac{s_{k,r_h x}}{s_{k,r_h}}\longrightarrow x
                          \qquad(h\in I_k)                             \tag{5}
~~~

uniformly. In fact $2^{-b}\le x\le 2^b$ eventually, so the ratio of secants tends to one, and (4) absorbs the intercept.

## From the real axis to a disk

Write $x_+=\max(x,0)$, and for a retained index set

~~~math
          u(z)=\frac{\ln|A_{k,r_h z}(N)|}{N s_{k,r_h}} .
~~~

For every fixed $R>0$ the following errors tend to zero in the order $\lim_{k\to\infty}\limsup_{N\to\infty}\max_{h\in I_k}$,

~~~math
    \sup_{|x|\le R,\ x\in\mathbb R}|u(x)-x_+|,
       \qquad
    \sup_{|z|\le R}\big(u(z)-(\Re z)_+\big)_+ .                     \tag{6}
~~~

For each fixed positive real $x$, use the length limit and (5), since $r_h x\le1$ eventually. On the negative real axis use $0\le u(x)\le u(0)$ and (4). Real monotonicity and a finite mesh give uniformity on compact intervals, since the limiting function is continuous. At fixed $k$ there are only finitely many retained radii. The second bound follows from the first by the absolute value inequality.

We give the details proving local $L^1$ convergence to $`(\Re z)_+`$ in the same order. On any disk centered at a nonzero real point and contained in one open half-plane, the limit is harmonic. By the disk mean inequality for the log modulus and (6), the integral over the disk of $`(\Re z)_+-u(z)`$ is bounded above by its area times an error tending to zero. The negative part tends uniformly to zero. Any compact subset of either open half-plane fits in such a disk by taking the center sufficiently far along the real axis. This gives the desired convergence away from the imaginary axis.

To control the remaining strip, $u$ has uniformly bounded $L^2$ norm on $|z|\le R$ for every fixed $R\ge1$, once $k$ is sufficiently large and $N$ is sufficiently large in terms of $k$. Here is a direct argument. By Jensen's formula at radius $4R$, using $u(0)\ge0$ and (6), the number of zeros $w$ of $A_{k,r_h z}(N)$ in $|w|\le2R$ divided by $N s_{k,r_h}$ is $O_R(1)$. On $|z|\lt2R$ write

~~~math
       u(z)=g(z)+\frac1{N s_{k,r_h}}
                    \sum_{|w|\le2R}\ln\frac{|z-w|}{4R}
~~~

with $g$ harmonic, by removing those zeros with multiplicities. Every summand has uniformly bounded $L^2$ norm on the disk of radius $3R/2$, by integrating the squared log singularity. Thus the normalized sum has bounded $L^2$ norm there. Since $u$ is bounded above, $g_+$ has bounded integral. Also $g(0)\ge0$ since the sum is nonpositive at zero. The disk mean identity then bounds the integral of $|g|$, and the mean identity on smaller disks bounds $|g|$ on $|z|\le R$. This proves the $L^2$ bound. By Cauchy–Schwarz the integral of $|u|$ in a strip of width $\eta$ in this disk is $O_R(\sqrt\eta)$. Taking the two limits before letting $\eta$ decrease to zero proves local $L^1$ convergence.

For a smooth compactly supported test function, integrate $u$ against its Laplacian and divide by $2\pi$. Each zero contributes its normalized mass by the identity $\Delta\ln|z-w|=2\pi\delta_w$, obtained by integration around a shrinking circle. For $`(\Re z)_+`$ the Laplacian is length measure on the imaginary axis, by integration by parts on the right half-plane. This proves (1) for smooth tests. The local mass bound from Jensen gives the result for continuous tests by uniform approximation. Bounded disks and annuli, including their restrictions to the indicated double sectors, have boundary of zero limiting measure. Squeezing by continuous tests gives the claims for their counts, and also allows continuous bounded weights on closed annuli.

## The reciprocal sum

Use the indices in $I_k$ with

~~~math
            \lceil(\ln k)^4\rceil\le h\le
                       \left\lfloor\frac{\sqrt k}{(\ln k)^2}\right\rfloor .
~~~

For large $k$ the disjoint annuli $r_h/2\lt |z|\lt r_h$ restricted to the double sector are inside $\mathcal A_k$. By (1) applied to $1/|z|$ on the fixed annulus $1/2\lt|z|\lt1$ in that sector, the contribution of each such annulus to the sum in (2), divided by $N$, is

~~~math
                 \left(\frac{\ln2}{\pi}+o(1)\right)
                                    \frac{s_{k,r_h}}{r_h} .
~~~

The constant integrates the weight on both halves of the imaginary axis. The error is uniform in the retained indices in the stated order of limits, so the lower bound can be summed at fixed $k$ before passing to the lower limit in $k$. Use the [uniform collision error (14)](a-uniform-collision-error-at-small-total-log-measure.md#consequence-for-the-abel-test) to replace $\pi^2/8$ in (3) by any fixed $A>0$ for all sufficiently large $k$. The resulting lower bound is

~~~math
        \left(\frac{A\ln2}{\pi}-o(1)\right)
           \frac1k\sum_{h}\frac1{2\ln k+h\ln2},
~~~

where the sum is over these retained indices. Removing the $O((\ln k)^2)$ exceptional indices from this range costs $O((\ln k)^{-2})$ in the sum. By integral comparison the full sum is $(1/(2\ln2)+o(1))\ln k$. The lower limit in (2) is therefore at least $A/(2\pi)$ for every $A>0$. The test uses zeros of a finite exponential sum at each pair of indices. Whether their reciprocal sum can be made small enough is unresolved.
