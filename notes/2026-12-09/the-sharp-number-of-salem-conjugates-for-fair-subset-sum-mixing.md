# The sharp number of Salem conjugates for mixing of ordinary fair subset sums

Fix a Salem number $1<\beta<2$ of degree $d$. At a completely split prime $p$ put $n=\lfloor\log_2p\rfloor$, choose any $s\le d$ distinct conjugate reductions $y_i$, and let $\mu$ be the law on the additive prime cycle of
```math
             \sum_{i=1}^s\sum_{j=0}^{n-1} B_{i,j} y_i^j ,
                  \qquad \Pr(B_{i,j}=0)=\Pr(B_{i,j}=1)=1/2
```
with all bits independent. On a relative-density-one set of the completely split primes the following hold for every choice of the conjugates. Write $U_p$ for the uniform law. The constants can depend on the fixed source and $s$.

* If $s\ln\beta>\ln2$, then $`\|\mu-U_p\|_{\rm TV}\le e^{-c\sqrt n}`$ for some $c>0$ and sufficiently large $p$. In particular the fraction of missing residues tends to zero. If $s\ln\beta<\ln2$, the occupied fraction tends to zero. Thus the exact threshold for total-variation mixing and for coverage of a proportion tending to one is the first available integer strictly above $\log_\beta 2$. Equality is impossible because $\beta^s$ is a unit.
* Write $J=\lim_{N\to\infty}-N^{-1}\ln c_N(\beta)$, where $c_N$ is the collision probability of an ordinary $N$-bit word read at the real root. If $sJ>2\ln2$, one has the pointwise estimate $\max_z|p\mu(z)-1|\le e^{-c\sqrt n}$. Every residue is then reached. For Lehmer's degree-ten number, **any five** distinct conjugate multipliers mix in total variation, **any nine** mix pointwise, and **any four** have support of size $p^{0.936930\ldots+o(1)}$. The pointwise assertion is a sufficient threshold.

The earlier count of separated real readings gives the subcritical conclusion. The proof of mixing uses both a strict gain in collision entropy under convolution and a count of integer carries at every nonzero prime frequency. [Support count and the simultaneous carry bound](when-subset-sums-at-distinct-salem-conjugates-fill-a-prime-cycle-in-exponent.md)

## A strict collision gain beyond one stride

The probabilities $c_N$ are supermultiplicative by requiring two consecutive blocks to collide separately, so $J=\inf_{N\ge1}-N^{-1}\ln c_N$ and $c_N\le e^{-NJ}$. Put $k=\lceil\log_\beta 2\rceil$. Then $k\ge2$ and $\gamma=\beta^k>2$. We claim
```math
                          J>\frac{\ln2}{k}.                               \tag{1}
```
Consider the law $\nu$ of $\sum_{j\ge0}B_j\gamma^{-j}$ on the real line. It is Ahlfors regular of dimension $D_0=\ln2/\ln\gamma<1$. Indeed the $2^l$ cylinders of depth $l$ have mass $2^{-l}$, diameter $C_\gamma\gamma^{-l}$, and mutual gaps at least $c_\gamma\gamma^{-l}$. This gives the two ball-mass bounds on its support, and its lower $L^2$ dimension is $D_0$. The scaled copy $\beta^{-1}\nu$ is uniformly perfect. By the strict convolution theorem the lower $L^2$ dimension of $`\nu*(\beta^{-1}\nu)`$ is strictly greater than $D_0$. Here $\beta^{-1}\nu$ denotes dilation of the measure. [Rossi and Shmerkin, Theorem 1.1 and Lemma 4.1](https://arxiv.org/pdf/1812.05660#page=3)

These are two disjoint strides of the infinite fair expansion in base $\beta$. The remaining strides cannot decrease lower $L^2$ dimension under convolution: at any common mesh the sum of squared interval masses for a translate is at most a constant times that of the original measure, and Jensen's inequality gives the same for a mixture of translates. Thus the full law has lower $L^2$ dimension exceeding some $t>D_0$. At radius $C_\beta\beta^{-N}$, the probability that two independent samples are within that radius is $O_{\beta,t}(\beta^{-Nt})$, by bounding adjacent dyadic interval pairs by the sum of their squared masses. When their first $N$ digits have equal finite value the infinite samples are within this radius. Reversing the first $N$ digits and multiplying by a scalar identifies this equality probability with $c_N(\beta)$. It follows that $J\ge t\ln\beta>(\ln2)/k$. In particular $s\ln\beta>\ln2$ implies $s\ge k$ and hence $sJ>\ln2$.

## Fractional moments for the original fair law

At every $sJ>\ln2$ and rational $f\in(0,1)$ with $s f J>\ln2$, on a relative-density-one set of split primes one has
```math
                        \sum_{\xi\in\mathbb F_p}|\widehat\mu(\xi)|^{2f}
                              \ll_\beta n^2.                              \tag{2}
```
Write $f=k_0/D$, truncate the width by at most $D-1$ sites so the remaining $n'$ is a multiple of $D$, and split those sites into $D$ consecutive equal intervals. Use all $D$ cyclic rotations of $k_0$ consecutive intervals as masks, with the same mask on all lanes. Each is a single interval or two end pieces separated by a gap $(1-f)n'$. Every retained site occurs in $k_0$ masks.

For one mask in characteristic zero, the probability of a **joint native** collision is at most $n^{O_{\beta,s}(1)}e^{-s f n'J}$. To see this, write $W_i$ for the signed difference of two fair masked inputs on lane $i$. If the sum of the evaluations of all $W_i$ vanishes, the automorphism sending $\alpha_i$ to $\beta$ bounds $|W_i(\beta)|\le(s-1)n$. Other conjugate readings of this same algebraic integer are $O_\beta(1)$ or $O(n)$. A fixed embedding-lattice box therefore allows at most $O_{\beta,s}(n^d)$ values of $W_i(\alpha_i)$. Its largest point probability is at most the one-lane masked collision probability, since an autocorrelation has its maximum at zero. Different lanes are independent.

In one contiguous piece of length $l$ that collision probability is $c_l\le e^{-lJ}$. Two end pieces separated by the indicated gap also admit the product bound. Write a native equality as $W_L(\beta)+\beta^j W_H(\beta)=0$, where the lower piece ends $(1-f)n'$ sites before the high piece starts. A nonzero $W_H(\beta)$ has magnitude at least $c_\beta n^{-(d-2)}$ by its nonzero integer norm, bounding the contracting and neutral conjugate values. After multiplication by $\beta^j$ this exceeds the entire lower range for sufficiently large $n$. Thus both pieces must collide separately, giving a product at most $e^{-f n'J}$. This proves the joint native bound.

The norm of a nonzero joint native difference has logarithmic size $O_{\beta,s}(n)$, and hence costs $O_{\beta,s}(1)$ dyadic prime divisors. For each fixed mask, averaging over the fair differences bounds the dyadic sum of the excess modular collision probabilities over their native value by $O_{\beta,s}(1)$. The finitely many masks, choices of conjugates and places can all be considered together. Markov at $n^2/2^n$ discards $O_{\beta,s,D}(2^n/n^2)=o(2^n/n)$ primes. Since $s f J>\ln2$, the native term is exponentially smaller than $1/p$. By Parseval each mask satisfies $\sum_\xi|\widehat\mu_{\rm mask}(\xi)|^2\ll n^2$ on the remaining split primes. Hölder's inequality applied to the geometric mean over the $D$ masks gives (2), since each bit factor is covered a fraction $f$ of the time. Restoring the omitted bits can only decrease Fourier magnitudes.

## Mixing at every nonzero frequency

At $s\ln\beta>\ln2$ the simultaneous carry bound from the linked note gives $\sup_{\xi\ne0}|\widehat\mu(\xi)|\le e^{-c_0\sqrt n}$ on a relative-density-one set. We also have $J\le\ln\beta$ by the native support bound and Cauchy–Schwarz. For $sJ>\ln2$ choose $f<1$ as in (2). Then
```math
    \sum_{\xi\ne0}|\widehat\mu(\xi)|^2
             \le O(n^2)\exp[-(2-2f)c_0\sqrt n] .
```
Cauchy–Schwarz and Parseval bound total variation by half the square root of this sum. By (1) the required strict collision inequality holds throughout the supercritical range. For $sJ>2\ln2$ choose $f<1/2$ instead. Bounding the sum of the nontrivial Fourier magnitudes by $O(n^2)\exp[-(1-2f)c_0\sqrt n]$ and applying Fourier inversion gives uniform relative error at each residue.

For the numerical pointwise threshold, retaining the sites divisible by four only increases the collision probability: independent convolution contracts the squared $\ell^2$ norm. At Lehmer's real number $\tau$ the certified estimate $c_l(\tau^4)\le (328/625)^l$ thus yields $J\ge\frac14\ln(625/328)$. The strict inequality $9\ln(625/328)/4>2\ln2$ is equivalently $`625^9>2^8\,328^9`$. Every reduction in the statements can simultaneously be required to have order above $p^{1/3}$ by the norm sieve in the support note. [Fourth-power collision estimate and integer verifier](a-certified-collision-bound-at-the-fourth-power-of-lehmers-salem-number.md)

The prime set and rates depend on $\beta$. For the single-multiplier Lehmer question one still needs a positive lower bound uniform in the source and in all eligible prime multipliers.
