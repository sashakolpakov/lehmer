# Fourier decay from a dissociated set of shifts

## A bound on a single binary window

Use the [periodic masks and retained primes](covering-the-prime-cycle-on-a-periodic-set-of-positions.md#exact-coverage-after-the-entropy-transition) under failure of uniform exponential growth. Write $P=\ln p$, $H$ for the log Mahler measure of the selected unit of degree $d$, and

~~~math
   N=m\lceil\ln m\rceil,\quad
   A_l=\sum_{i=0}^{l-1}\{0,x^i\},\quad S_l=\ln |A_l|,\quad
   \eta=S_N/N\sim H\to0,\quad R=\min(S_l,h\eta),\quad T=P/R .
~~~

Take fixed $C\ge1$, $`0<\epsilon<1`$ and the absolute $\beta$ of the [Abel estimates](abel-means-and-one-step-gains-of-periodic-subset-sums.md#a-transition-at-the-size-of-the-prime-cycle). Use

~~~math
       \eta^{\beta/2}m\le l\le m,\quad l\le h\le Cm,\quad
       k=\lceil(1+\epsilon)T\rceil,\qquad
       I_k=\{ih+j:0\le i\lt k,\ 0\le j\lt l\}.
~~~

For a set of positions $I$ let $`Z_I`$ be the sum of $`x^i`$ times independent fair bits there, with characteristic function $`\phi_I(\xi)=\mathbb E\exp(2\pi\mathrm i\xi Z_I/p)`$ and collision count $`D_I=-\ln\Pr(Z_I=Z_I')`$ for an independent copy.

**Theorem.** With $`D_0=d\ln(2d)+\ln m`$, uniformly on these inputs,

~~~math
     \boxed{\displaystyle
          \max_{\xi\ne0}|\phi_{I_k}(\xi)|^2
              \ll_{\epsilon,C} \frac{D_0}{P}\ln(1/H)\le H }           \tag{1}
~~~

where the bound by $H$ holds eventually even after the implied constant. Put

~~~math
         s=3+\left\lceil\frac{2(P-D_{I_k})}{\ln(1/H)}\right\rceil
              \ll_{\epsilon,C} 1+\frac{D_0}{\ln(1/H)} .
~~~

Then $`Z_{I_{sk}}`$ has probability $(1+O(\sqrt H))/p$ at **every** residue. In particular ordinary binary sums on $`I_{sk}`$ cover the entire prime field. The same estimate holds for the sum of $s$ independent copies on $`I_k`$. This improves the window estimate from the [determinant bound](a-determinant-bound-for-two-binary-sums-at-every-frequency.md#a-consequence-for-binary-coverage). The number of windows here can still grow with the record.

## A finite estimate for translates of a mask

Let $J,K,I$ be finite sets of nonnegative positions with $J+K\subseteq I$. Write $`n=|K|`$ and $`S=\ln|\mathrm{supp}\,Z_K|>0`$. At any prime, for every nonzero multiplier,

~~~math
       \max_{\xi\ne0}|\phi_I(\xi)|^2
           \le \frac{8(P-D_J)}{S}\ln(e n/S).                         \tag{2}
~~~

Here is a proof of the combinatorial and Fourier inequalities used in this estimate. Select the lexicographically first bit pattern for each distinct reading on $K$. If every possible pattern on a subset $B\subseteq K$ occurs among the restrictions of these representatives, then the powers $`(x^j)_{j\in B}`$ are dissociated. This means that there is no nonzero relation with coefficients $0,1,-1$. Otherwise two different patterns on $B$ give the same sum. The larger one in the induced lexicographic order could never occur, since changing just those bits would give an earlier representative.

If $r$ is the maximum size of a dissociated sublist, the number of representatives is at most $`\sum_{i=0}^r\binom ni`$. Indeed, split a family of patterns by the last bit and delete that bit. The original size is the sum of the sizes of the union and intersection of the two resulting families. Every set of positions on which the union realizes all patterns has size at most $r$. For the intersection the bound is $r-1$, since one could adjoin the last bit. Induction on $n$ gives the claim by Pascal's rule, starting with a family on zero positions and taking the bound to be zero for a negative index. Thus

~~~math
               S\le r\ln(e n/r),\qquad
               r\ge \frac{S}{2\ln(e n/S)}.                           \tag{3}
~~~

The first estimate follows by weighting the binomial sum with $`(r/n)^i`$. For the second put $a=\ln(e n/S)\ge1$. Evaluating $u\ln(e n/u)$ at $u=S/(2a)$ gives at most $S$ since $\ln(2a)\le a$, and this function increases up to $n$.

We use an entropy form of Chang's inequality. For any probability law $\mu$ on the prime cycle with characteristic function $\phi$ and any dissociated list of frequencies $\Lambda$,

~~~math
                 \sum_{\lambda\in\Lambda}|\phi(\lambda)|^2
                           \le 4(P-\mathrm H(\mu)).                   \tag{4}
~~~

For each $\lambda$ let $`c_\lambda(y)=\Re(\omega_\lambda \exp(2\pi\mathrm i\lambda y/p))`$ with $`|\omega_\lambda|=1`$ chosen so that $`\mathbb E_\mu c_\lambda=|\phi(\lambda)|`$. Consider

~~~math
        f(y)=\prod_{\lambda\in\Lambda}
               \left(1+\tfrac12|\phi(\lambda)|c_\lambda(y)\right).
~~~

This is positive with uniform mean one, by expansion and dissociation. Relative entropy against the probability law $f/p$ gives $`P-\mathrm H(\mu)\ge\mathbb E_\mu\ln f`$. Use $`\ln(1+t)\ge t-t^2`$ for $`|t|\le1/2`$ in each factor to get (4).

For any $\xi\ne0$, a dissociated sublist of $r$ powers on $K$ gives $r$ dissociated frequencies $`\xi x^j`$. Each satisfies $`|\phi_J(\xi x^j)|\ge|\phi_I(\xi)|`$, since the product for $I$ includes all the factors on $j+J$. Apply (4) to $`Z_J`$ and use $`\mathrm H(Z_J)\ge D_J`$ and (3). This proves (2).

## The deficit at the shorter saturated mask

Use the [split into two sets of positions](covering-the-prime-cycle-on-a-periodic-set-of-positions.md#splitting-both-the-number-and-the-length-of-the-blocks) with $\delta=\epsilon/16$. Thus $`l_2=\lfloor\delta l\rfloor`$, $`l_1=l-l_2`$, $`k_1=\lceil(1+\epsilon/2)T\rceil`$ and $`k_2=k-k_1`$. Use the first $`k_1`$ blocks with length $`l_1`$ for $J$ and the first $`k_2`$ blocks with length $`l_2`$ for $K$, both at spacing $h$. We have $`J+K\subseteq I_k`$, $`S\gg_\epsilon P`$, and

~~~math
       k_1\min(S_{l_1},h\eta)\ge(1+c_\epsilon)P
~~~

for some $`c_\epsilon>0`$, by the single-block comparison in the split. Also $`|K|\le kl\ll P/H`$, since $`S_l\ge lH-O(d)\gg lH`$, $h\ge l$ and $\eta\sim H$.

In particular the collision count **before reduction** on $J$ is at least $P$ for all large records by [the ring estimate (8)](abel-means-and-one-step-gains-of-periodic-subset-sums.md#retaining-the-short-block-estimate-indefinitely-before-reduction). We need the size of the prime family $\mathcal P$ in [the reduction estimate (9)](abel-means-and-one-step-gains-of-periodic-subset-sums.md#one-set-of-primes-through-the-transition) to slightly higher precision than its leading term. The [degree-one prime estimate](the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide) gives

~~~math
                \ln|\mathcal P|\ge P-O(d\ln(2d)+\ln m).
~~~

Indeed the log discriminant is $O(d\ln(2d))$. The cited proof at bit width $N$ bounds the exceptional-zero loss in the log of the main term by $O(d\ln(2d))$, using $d\ln(2d)=o(N)$. The prime-count denominator and the at most $d$ prime ideals over one prime cost $O(\ln N+\ln d)=O(\ln m)$ in this log. We use the full family of primes admitting a root in the construction, before the relative $o(1)$ deletion. The reduction estimate applies since $`k_1\le k=o(m)`$, and gives

~~~math
                 P-D_{I_k}\le P-D_J\ll D_0.                           \tag{5}
~~~

The first inequality uses contraction of the probability two-norm by convolution. By [the degree bound (6)](the-overlap-and-every-other-block-in-one-prime-cycle.md#selecting-a-degree-and-a-length), $`d\ll H^{200b}mH`$ for an absolute $`b>0`$, and $`H^{-1}\ll(\ln m)^3`$. Thus $`D_0/P\ll H^{1+200b}`$, since $P\asymp m\ln m$. Equations (2) and (5) prove (1).

## From one window to binary coverage

The mask $`I_{sk}`$ uses $s$ disjoint translates of $`I_k`$ by multiples of $kh$. Each shift permutes the frequencies in its characteristic function. The sum of the squared moduli on one window is $`\exp(P-D_{I_k})`$ by orthogonality. Cauchy–Schwarz on the first two windows and (1) on the others bound the sum of the nonzero Fourier moduli of the full law by

~~~math
               \exp(P-D_{I_k})\,H^{(s-2)/2}\le\sqrt H.
~~~

Fourier inversion gives the asserted pointwise estimate. For the sum of $s$ independent copies on the original mask the same proof uses the identity permutation for each copy.
