# Testing a large binary mask with few random positions

## A packing test at the original multiplier

Use the [original minimizing pair](two-equally-rare-binary-counts-at-different-strides.md#a-conditional-probability-in-one-prime-cycle). Thus $p$ is an $n$-bit prime, $x$ has order at least $n$, and $s$ is the minimum of the natural log of the full binary count divided by $n$. Put

~~~math
 b=\lfloor ns^{25/24}\rfloor,\quad L=\ln(ns/b),\quad
 d=b\ln2/L,\quad m=\lfloor3d/(4s)\rfloor.
~~~

For $A\subseteq[0,n)$ write $B(A)$ for the Shannon entropy in nats of the sum of the $x^i$ for a uniform subset of $A$. In particular an upper bound on the log of the binary count suffices for the same bound on $B(A)$.

Suppose uniform growth fails. On the retained widths of the linked note, uniformly in the minimizing pairs, take **any law** on $m$-sets $A$ satisfying $B(A)\le d$. For an independent copy $A'$ we have

~~~math
  \boxed{\displaystyle
       \Pr\{|A\cap A'|>m/4\}
             \ge\exp\big(-(1+\ln(4/3)+o(1))d\big).}                 \tag{1}
~~~

In particular, if any two distinct masks intersect on at most a quarter of their positions, the family size is at most $\exp((1+\ln(4/3)+o(1))d)$. Take the uniform law and use the fact that the event in (1) is then equality.

This gives a sufficient test at $x$ itself. As in the [earlier packing test](the-number-of-small-binary-sumsets-below-the-growth-scale.md#a-test-using-separated-sets-of-positions), seek a set of dyadic indices of divergent reciprocal sum such that for all sufficiently large indices $j$ in the set at $n=2^j$ either $s$ is bounded below by some absolute positive constant or one minimizing pair with $b,L>0$ and $1\le m\le n$ admits such a law with

~~~math
                    \Pr\{|A\cap A'|>m/4\}\le e^{-1.3d}.
~~~

Indeed $`1+\ln(4/3)<1.3`$, so (1) rules this out on all large retained widths under failure. The omitted indices have finite reciprocal sum and $s\to0$ under failure. Finding the law remains open. The exponent uses the scale $d$, a factor $L/\ln2$ smaller than $b$. No choice of a second multiplier is needed.

## A bound for general list sizes

Consider a list of $n$ powers of a nontorsion algebraic unit of log measure $H\to0$, or a reduction preserving binary equalities on this list. Use any $h\sim H$ and $d\to\infty$. Set $W=\ln(1/H)$ and $R=\ln(nh/d)\ge0$. Let $a,k$ be fixed integers with $`1\le a<k`$, and suppose that for some fixed $\epsilon>0$,

~~~math
                         R\le (a/2-\epsilon)W.
~~~

Take any fixed $`0<\rho\le1`$ and $m=\lfloor\rho d/h\rfloor$. For any law on $m$-sets $A$ with $B(A)\le d$ almost surely, any fixed $\lambda>0$, and $r=\lfloor\lambda k d\rfloor$, we have

~~~math
 \boxed{\displaystyle
   \frac1{kd}\ln\mathbb E\left(\frac{|A\cap A'|}m\right)^r
       \ge -\psi(\lambda,\theta)-o(1),\qquad
   \theta=\rho(1-a/k),\qquad
   \psi(\lambda,\theta)=1-\lambda+\lambda\ln(\lambda/\theta).}         \tag{2}
~~~

Here and below the list positions are distinct integers. Removal of the contribution from intersections of size at most $vm$ gives the same log lower bound for the tail probability whenever $`v<\exp(-\psi(\lambda,\theta)/\lambda)`$.

For (1), the [field and prefix estimates](two-equally-rare-binary-counts-at-different-strides.md#applying-the-estimate-at-two-strides) supply the binary lift at $x$, with $h=s\sim H$, $d\to\infty$ and $R=L+\ln L-\ln(\ln2)\sim W/24$. Use $a=1$, $k=2$, $\rho=3/4$ and $\lambda=1/2$. Then $`k\psi=1+\ln(4/3)<\ln4`$ and $r\sim d$, giving (1).

Two observations enable this sampling bound. A random subset of $A$ can be given a large digit alphabet at little entropy cost by first adding binary noise from other sites of $A$. With that alphabet the single-position collision probability is small enough to iterate an estimate for one character down to the required error in a fixed number of steps.

## Enlarging digits on a random subset

Here is the finite entropy fact on any finite list in an abelian group. Suppose $`|A|=m`$ and $B(A)\le d$. Choose a uniform $r$-subset $J$ of $A$ with $1\le r\le m/2$. Write $`X_K(J)`$ for the sum over $J$ with independent binomial digits of parameters $(K,1/2)$ for an integer $K\ge1$. Then

~~~math
          \mathbb E_J\,\mathsf H(X_K(J))
                     \le d\left(1+\frac{2Kr}{m}\right),                \tag{3}
~~~

where the entropy is calculated with the set of positions fixed.

Let $`B(U)=\mathsf H(X_1(U))`$. If $X$ is independent of the variables already present, the entropy increment on adding $X$ to their sum $Y$ is $I(X;Y+X)$. Adding further independent noise to $Y$ only decreases this by data processing. Thus the expected increments along a random permutation of $A$ are nonincreasing. Take a set $U$ of the first $\lfloor m/2\rfloor$ positions in this permutation, then the next $r$ positions for $J$. For any one of these later positions $i$,

~~~math
          \mathbb E\big[B(U\cup\{i\})-B(U)\big]\le 2d/m.
~~~

For each realization add $K$ new independent bits per site of $J$ to $`X_1(U)`$, using independent digits throughout. Each increment is at most that for adding its bit directly to $`X_1(U)`$. The resulting entropy dominates $`\mathsf H(X_K(J))`$ since removing independent noise decreases entropy. Summing proves (3).

In applying (3), we use the algebraic list. The input $B(A)$ needs only binary equalities, so it is available at the prime. No preservation of the larger digit sums under reduction is needed.

## Iterating the pressure for one character

For a uniform Haar character $\chi$ on the dual of the additive group generated by the algebraic powers, define

~~~math
        w_i(\chi)=\left|\frac{1+\chi(y_i)}2\right|^{2K},\qquad
        C_K(J)=\int\prod_{i\in J}w_i(\chi)\,d\chi.
~~~

Here $`y_i`$ is the algebraic power at position $i$. Orthogonality gives the collision probability of $`X_K(J)`$. Write $p(t)$ for the [normalized pressure](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) at activity $tH$, namely the limit of the log integral for consecutive positions divided by their number times $H$. Put

~~~math
      u=4^{-K}\binom{2K}K,\qquad
      P(t)=ut+(1-u)p(t).
~~~

For arbitrary weights $`0\le a_i\le1`$ we have

~~~math
    \ln\int\exp\left(tH\sum_i a_i w_i(\chi)\right)d\chi
                    \le H P(t)\sum_i a_i,\qquad t\ge0.                \tag{4}
~~~

Indeed $`w_i`$ has constant Fourier term $u$ and its remaining terms are cosines of positive harmonics with nonnegative coefficients of sum $1-u$. Apply convexity of the log integral to this mixture of harmonics and the constant function. All positive integer powers of a Haar character have the same law on this torus. Apply convexity also to mixtures of indicator masks with means $`a_i`$. For a mask the [arbitrary gaps inequality](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#arbitrary-gaps-between-the-selected-positions) gives the desired bound on the cosine integral for $0\le t\le1$. For $t>1$ it suffices throughout to use $p(t)=p(1)+t-1$ as an upper bound, by the pointwise bound of one on the cosine. We use this upper bound in the definition of $P$ above one.

For any positive integer $k$ and $z=tH$, independent Haar characters give

~~~math
 \begin{aligned}
  \sum_{J\subseteq[0,n)}z^{|J|}C_K(J)^k
    &=\mathbb E\prod_{i\lt n}\left(1+z\prod_{j=1}^k w_i(\chi_j)\right)
    \\ &\le\mathbb E\exp\left(z\sum_{i\lt n}\prod_{j=1}^k w_i(\chi_j)\right)
      \le \exp\left(nH P^{\circ k}(t)\right).
 \end{aligned} \tag{5}
~~~

Use (4) successively, with the product of the remaining columns as the weights. The superscript means iteration.

## Getting below the error required for sampling

Choose $K=\lfloor H^{-1+\sigma}\rfloor$ where $`0<\sigma<1`$ and $`\sigma a<\epsilon`$. Then $u=O(H^{(1-\sigma)/2})$ by Stirling. Fix $`0<\delta<1/2`$ and put $t=k-a-\delta$. We claim

~~~math
                  e^R P^{\circ k}(t)=o(1).                           \tag{6}
~~~

Indeed $0\le P(x)\le x$ and $P$ is increasing, the latter by nonnegative Fourier expansion of the cosine exponential. The decrement for $x\ge1$ is $1-P(1)=1-o(1)$ by the critical pressure estimate. After $k-a-1$ steps we are therefore below $1-\delta/2$. One more step gives an upper bound $`\exp(-c_\delta W/\ln W)`$ by the [uniform subcritical estimate (1)](a-uniform-rate-below-the-transition-by-additive-energy.md), using also the bound on $u$. For all smaller $x>0$, by the [inverse cube bound (1)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound),

~~~math
        P(x)\le ux+C e^{-c_0/x^3}+CHx^2
                      \le C' H^{(1-\sigma)/2}x .                    \tag{7}
~~~

The final $a$ iterations now give (6) by the choice of $\sigma$. Since $nH\sim de^R$, the log in (5) is at most $o(d)$ at $z=tH$.

## Counting the small samples

We have $r/m=o(1)$ and $Kr/m=o(1)$. For fixed $\eta>0$ call $J$ good if it has size $r$ and $`\mathsf H(X_K(J))\le(1+\eta)d`$. By (3) and Markov's inequality, in every $A$ a fraction at least $\eta/(2+2\eta)$ of the $r$-subsets are good. The collision probability on such a subset is at least $\exp(-(1+\eta)d)$ by Jensen's inequality. If $N$ is the total number of good sets, then (5)–(6) give

~~~math
                        N\le z^{-r}\exp((1+\eta)kd+o(d)).
~~~

Draw $A$ and output a uniform $r$-subset. The chance of two independent outputs coinciding is at least $(\eta/(2+2\eta))^2/N$ by Cauchy–Schwarz on the good sets. On the other hand conditionally on the two draws $A,A'$ this chance is $`\binom{|A\cap A'|}r/\binom mr^2`$. Consequently

~~~math
 \begin{aligned}
   \frac1{kd}\ln\mathbb E\left(\frac{|A\cap A'|}m\right)^r
      &\ge\frac1{kd}\left(\ln\binom mr+r\ln z\right)-(1+\eta)+o(1)
      \\ &=\lambda\left(1+\ln\frac{\rho t}{\lambda k}\right)-1-\eta+o(1).
 \end{aligned}
~~~

Use Stirling with $r=o(m)$ and $h\sim H$. Letting $\delta,\eta$ decrease to zero proves (2).

## Lists much longer than the masks

The same moment estimate holds even if $R/W\to\infty$ and $R\le H^{-1+\xi}$ for fixed $`0<\xi<1`$. Take

~~~math
     a=\lceil 8 R/(\xi W)\rceil,\qquad
     k=\lceil c a\rceil,\qquad c>1
~~~

for fixed $c$, with $r=\lfloor\lambda kd\rfloor$ and $\theta=\rho(1-1/c)$ in (2). Thus for fixed $\rho$ and any $`0<v<\rho`$, a family with pairwise intersection at most $vm$ has log cardinality $`O_{\rho,v,\xi}(d R/W)`$, taking $\lambda=1$ and $c>\rho/(\rho-v)$.

In fact take $K=\lfloor H^{-\xi/2}\rfloor$ and $t=k-a$. Again $Kr/m=o(1)$ since $`k=O_{\xi,c}(H^{-1+\xi}/W)`$. Each step above one lowers the argument by $1-o(1)$, so within $k-a+o(a)$ steps the argument is at most one. A further two steps take it below $`\exp(-c_1 W/\ln W)`$ for some $`c_1>0`$ using $P(1)=o(1)$ then the subcritical estimate at $1/2$. The bound (7) holds with $H^{\xi/4}$ in place of $H^{(1-\sigma)/2}$. Hence the final $a-o(a)$ iterations reduce the argument to at most $\exp(-(2-o(1))R)$. This proves (6) and all the sampling estimates still apply, since $t/k\to1-1/c$. In applying Stirling here, combine $\ln\binom mr+r\ln z$ as $r(1+\ln(mz/r))+o(r)$ before passing to the limit.
