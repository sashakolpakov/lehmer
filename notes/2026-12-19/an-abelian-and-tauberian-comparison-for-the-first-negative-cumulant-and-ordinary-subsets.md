# An Abelian and Tauberian comparison for the first negative cumulant and ordinary subsets

At width $n$ take an odd prime $p$ of bit length $n$ and a multiplier $x$ of order at least $n$. The word consists of the first $n$ powers of $x$. We can minimize four rates separately or require a single pair $(p,x)$ to work for all of them.

* $S=(\ln Y)/n$ where $Y$ counts all distinct subset sums modulo $p$.
* $K=(\ln Y_{n,\lfloor n/2\rfloor})/n$ where only subsets of the indicated cardinality are allowed.
* $D=n^{-1}\ln(p/C)$ where $C$ counts the $\xi\bmod p$ satisfying $|\sum_{i=0}^{n-1}\exp(2\pi i\xi x^i/p)|\ge n-1$.
* $J=(\ln2)J_-/n$ where $J_-$ is the first strictly negative cumulant index in the [binary collision series](the-first-negative-cumulant-and-the-zeros-of-the-binary-collision-series.md). If $\mu_a$ is the probability that two independent sums of $a$ independent uniform subsets' readings agree, $J_-$ is the first negative coefficient index of $\log(1+\sum_{a\ge1}\mu_a z^a/a!)$.

Take $n=2^j$ and $\delta=10^{-18}$. Define

~~~math
 \begin{aligned}
   r_j^-&=\min\{\delta,\ \min_{p,x}\min(S,K,D,J)\},
   \\ r_j^+&=\min\{\delta,\ \min_{p,x}\max(S,K,D,J)\}.
 \end{aligned}
~~~

The cutoff lets us use bounds with coefficient one in the range relevant to a vanishing gap. Write $H_d$ for the least log Mahler measure of a nontorsion algebraic unit of degree at most $d$, $`H_*=\inf_d H_d`$, and

~~~math
      h_j=\min\{\delta,H_{2^j-1}\},\qquad h_\infty=\min\{\delta,H_*\}.
~~~

## The comparison

**Theorem.** Choose any $r_j\in[r_j^-,r_j^+]$ at every sufficiently large $j$. This includes the capped minimum of any single rate. For each fixed $s>0$ form

~~~math
       F_s(z)=\sum_{j\ge j_0}(\delta/r_j)^s z^j,\qquad
       G_s(z)=\sum_{j\ge j_0}(\delta/h_j)^s z^j
~~~

starting at a fixed sufficiently large $j_0$. Uniformly in the choices, as $z\uparrow1$ on the real axis,

~~~math
    \boxed{\displaystyle \frac{F_s(z)}{G_s(z)}=
               1+O_s\left((1-z)\ln^2\frac1{1-z}\right).}               \tag{1}
~~~

This controls the ratio even if both normalized series diverge. In particular

~~~math
      \lim_{z\uparrow1}(1-z)F_s(z)=(\delta/h_\infty)^s                 \tag{2}
~~~

with infinity allowed. A converse recovers individual widths. For any positive measurable slowly varying $L$, $\rho\ge0$ and $A>0$,

~~~math
 \boxed{\displaystyle
      F_s(e^{-t})\sim A t^{-1-\rho} L(1/t)
        \quad\Longleftrightarrow\quad
      (\delta/r_j)^s\sim\frac{A}{\Gamma(1+\rho)}j^\rho L(j).}           \tag{3}
~~~

Here $L(cu)/L(u)\to1$ for each $c>0$. If (3) holds for one choice it holds for them all, with the same constant, and for $h_j$ as well.

## Bounds before averaging

For an absolute integer $C_0$, set $k_j=\lceil C_0\ln j\rceil$ and $\eta_j=(\ln j)/j$. We first prove

~~~math
      (1-O(\eta_j))h_j\le r_j^-\le r_j^+
                         \le (1+O(\eta_j))h_{j-k_j}.                  \tag{4}
~~~

The lower bounds for $S,K$ follow from the [all-prime binary bounds (1) and (7)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md). The additive error in $K$ is $O(j/2^j)$, negligible here since the [degree estimate for log measure](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) gives $h_j\gg(\ln j/j)^3$ eventually.

For $D,J$ take the integer relation lattice $\Lambda$ at this multiplier and put

~~~math
       B=\min_{M\subseteq\Lambda}
              \left((n-\mathop{\mathrm{rank}}M)\tfrac12\ln n+\ln\det M\right).
~~~

Use the [full cycle lower bound (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) on every nonzero sublattice. It gives $B\ge nh_j$. The [phase comparison (1)](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#the-finite-comparison) and [sign comparison (1)](the-first-negative-cumulant-and-the-zeros-of-the-binary-collision-series.md#one-binary-distribution) give $nD,nJ=B(1+O(\eta_j))$.

For the upper bound there is nothing to prove if $h_{j-k_j}=\delta$. Otherwise take a unit of log measure $H=h_{j-k_j}$ and degree $d<2^{j-k_j}$. Choose $C_0$ large enough that $d\le n/j^7$. The [uniform root estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) supplies some prime and multiplier in our range reducing the unit. Indeed $d\ln n=o(n)$, and the mean number of eligible roots is positive.

At this **same** pair take digits in $0,\ldots,q-1$ with $q=\lceil\sqrt n\rceil$. By the algebraic norm packing bound the log count is at most $nH+O(d\ln(2n))$. In detail, scale each conjugate coordinate at $\beta$ by $\max(1,|\beta|)^{-(n-1)}$. Native readings lie in a box of radius $nq$ and any two distinct ones differ in some scaled coordinate by at least $e^{-(n-1)H/d}$ by the nonzero integer norm. Pack using real intervals and complex disks. Reduction can only merge readings. This bounds $nS$ and $nK$ from above. By the same phase and sign comparisons, $nD$ and $nJ$ are bounded by $1+O(\eta_j)$ times the log digit count. Now $d\ln(2n)/n\ll j^{-6}=o(\eta_j h_{j-k_j})$. This proves (4).

In particular the four capped minima converge to $h_\infty$. We also have the comparison **without** regularity assumptions

~~~math
          \sum_{j_0\le j\le M}\ln(r_j^+/r_j^-)\ll(\ln M)^2 .           \tag{5}
~~~

Indeed the $\eta_j$ sum to this order. The remaining sum of log ratios of the $h$ terms charges each nonnegative decrement $\ln(h_i/h_{i+1})$ at most $O(\ln M)$ times. All decrements together cost $O(\ln M)$ by the degree estimate. Thus at most $O(\epsilon^{-1}\ln^2 M)$ indices up to $M$ have $r_j^+>e^\epsilon r_j^-$.

## The Abelian estimate

Put $a_j=(\delta/h_j)^s$. These coefficients are nondecreasing with $1\le a_j\ll_s j^{3s}$. By (4),

~~~math
           (1-O_s(\eta_j))a_{j-k_j}
                  \le(\delta/r_j)^s\le (1+O_s(\eta_j))a_j .           \tag{6}
~~~

Use $t=-\ln z$ and $M=\lceil t^{-2}\rceil$. The tail beyond $M$ is negligible to every power of $t$ by the polynomial bound. In the lower bound we can replace all shifts up to $M$ in the main term by $k_M$, extending $a_i$ by zero for $i<j_0$ in the shifted comparison. The resulting weighted sum is $e^{-tk_M}G_s(e^{-t})$ up to a negligible tail. This costs a relative $O(t\ln(1/t))$.

The error terms on both sides are at most a constant times $\sum_{j\ge j_0}e^{-tj}\eta_j a_j$. Since $\eta_j$ decreases and $a_j$ increases, their covariance under the probability weights proportional to $e^{-tj}$ is nonpositive. This follows by averaging the product of their differences on two independent samples. Thus

~~~math
   \frac{\sum_{j\ge j_0} e^{-tj}\eta_j a_j}{G_s(e^{-t})}
     \le \frac{\sum_{j\ge j_0}e^{-tj}\eta_j}
                {\sum_{j\ge j_0}e^{-tj}}
                      \ll t\ln^2(1/t).
~~~

For the numerator one can again cut off at $M$. This proves (1). The means of the nondecreasing $a_j$ under geometric probability weights tend to their limit, proving (2).

## Recovering individual widths

By (1) the assumed asymptotic for $F_s(e^{-t})$ passes to $G_s(e^{-t})$. The Tauberian step follows by testing positive measures on $[0,1]$. For positive integers $N$ place mass

~~~math
              \frac{a_j e^{-j/N}}{A N^{1+\rho}L(N)}
                             \quad\text{at }e^{-j/N}
~~~

for every $j\ge j_0$. For each integer $k\ge0$ the moment of order $k$ tends to $(k+1)^{-1-\rho}$ by evaluating at $t=(k+1)/N$. These are exactly the moments of the image under $x\mapsto e^{-x}$ of the probability density $x^\rho e^{-x}/\Gamma(1+\rho)$ on the positive half-line. Polynomial approximation proves weak convergence. Integrating the reciprocal of the coordinate over $[e^{-u},1]$, whose endpoints are continuity points of the limit measure, gives

~~~math
       \frac{\sum_{j_0\le j\le uN}a_j}{A N^{1+\rho} L(N)}
                     \longrightarrow\frac{u^{1+\rho}}{\Gamma(2+\rho)}
                                         \qquad(u>0).
~~~

Take the averages over the two intervals ending or starting at $N$ of relative length $\epsilon$. They bound $a_N$ from below and above by monotonicity. Letting $\epsilon$ tend to zero gives the right side of (3) with $h_j$ in place of $r_j$. Also $a_{j-k_j}/a_j\to1$ by squeezing between fixed fractional shifts and using the resulting partial sum asymptotic. Therefore (6) gives the same result for every $r_j$.

Conversely the coefficient asymptotic on the right of (3) gives the left side by the Abelian theorem for regularly varying coefficients. Explicitly, scale the exponent index by $t$ and use Riemann sums for $x^\rho e^{-x}$. The uniform convergence theorem for slowly varying functions applies on compact subintervals of $(0,\infty)$. Potter's bound gives an integrable majorant proportional to $e^{-x}x^\rho\max(x^{1/2},x^{-1/2})$ away from the finitely many initial indices, whose normalized contribution vanishes.

## What would finish the argument

It suffices to prove $(1-z)F_1(z)$ is bounded along even one real sequence tending to one. More concretely it is enough to bound this mean for the **simultaneous** score $r_j^+$, which gives the smallest coefficients in the interval. A bound of $A$ on the liminf would imply $`H_*\ge\delta/A`$ by (2). Neither the comparison nor the Tauberian inversion proves that bound.
