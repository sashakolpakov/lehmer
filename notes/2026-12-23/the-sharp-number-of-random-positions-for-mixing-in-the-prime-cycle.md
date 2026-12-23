# The sharp number of random positions for mixing in the prime cycle

## Two ways of choosing the same number of bits

Let $p$ be a prime, $`N=\lceil\log_2p\rceil`$, $P=\ln p$, and let $x$ have order at least $N$ modulo $p$. For a set of positions $J$ write $`\mu_J`$ for the law of $`\sum_{i\in J} B_i x^i`$ with independent fair bits. Define

~~~math
 A_J=\mathrm{supp}\,\mu_J,\qquad
 R(J)=p\sum_y(\mu_J(y)-1/p)^2,\qquad
 V(J)=\max_y |p\mu_J(y)-1|.
~~~

Use $`[l]=\{0,\ldots,l-1\}`$ and put $`s=N^{-1}\ln|A_{[N]}|`$.

**Theorem.** If uniform exponential growth fails, there are $N\to\infty$ and $2^{(1-o(1))N}$ different $N$-bit primes at each such length with multipliers satisfying $s\to0$. Fix $`0<\epsilon<1/2`$. At these inputs sample the positions in

~~~math
                 [n],\qquad n=\lceil(1+\epsilon)P/s\rceil
~~~

in uniformly random order without replacement. Let $`J_k`$ be the first $k$ sampled positions. There are $c,\rho>0$ depending only on $\epsilon$ such that, except for probability at most $p^{-c}$, **simultaneously** for every $D\subset[n]$ with $`|D|\le\rho N`$,

~~~math
 \begin{aligned}
       R(J_{\lceil(1+\epsilon)N\rceil}\setminus D)&\le p^{-c},
       \\ V(J_{\lceil(2+\epsilon)N\rceil}\setminus D)&\le p^{-c}.
 \end{aligned}                                                       \tag{1}
~~~

The positions in $D$ may be chosen after inspecting the sample. Arbitrary values can be assigned to their bits, since this only translates the remaining distribution. The same bounds hold for all larger samples in this ordering by convolution.

The first line implies total variation at most $p^{-c/2}/2$ and at most $p^{1-c}$ missing residues. Its leading constant one is sharp. At $k\le(1-\epsilon)N$, any $k$ bits have at most $2^k$ sums, so total variation is at least $1-2^k/p$ and $R\ge p/2^k-1$. The second line gives every residue. The sharp constant for that conclusion is open here.

At the same inputs every consecutive interval of $O(N)$ positions has only $p^{o(1)}$ sums, by splitting into lengths at most $N$. Thus ruling out this coexistence, even for one fixed $\epsilon$, would prove uniform exponential growth. Failure would force a sharp transition under random sampling in the same prime cycles that nearly maximize the [Abel difference for consecutive bits](a-strict-abel-inequality-for-the-information-between-two-bits.md#three-equivalent-strict-inequalities).

## A calculation before reduction

Use the [units and prime counts in the overlap construction](the-overlap-and-every-other-block-in-one-prime-cycle.md#a-necessary-configuration-for-failure). At bit length $N$ we have a nontorsion unit $\alpha$ of degree $d$ and log Mahler measure $H\to0$. Write $Q=N\ln2$. The estimates there give

~~~math
       d\ln(N/H)=o(Q),\qquad
       \#\{p\text{ of }N\text{ bits admitting a root}\}
                          =\exp(Q-o(Q)).
~~~

Indeed $N=m\lceil\ln m\rceil$, $`d\ll H^{c_0}mH`$ for some absolute $`c_0>0`$ and $1/H$ is at most a fixed power of $\ln m$. At every such prime and every reducing root $x$ the order is at least $N$ and $s\sim H$ uniformly. For the latter, the full binary partition is preserved since $`NH+d\ln(2N)<P`$. Apply the entropy increment and embedding box estimates in the [Abel argument](a-strict-abel-inequality-for-the-information-between-two-bits.md#the-converse-and-the-location-of-the-mass), giving $H(1-H)\le s\le H+d\ln(6N)/N$.

First use a common length $w=\lceil(1+a)Q/H\rceil$ with fixed $`0<a<1/2`$. For a set $I\subset[w]$ let $`C_\alpha(I)`$ be the probability that two independent fair sums agree at $\alpha$. We need two consequences of the [random subset and fractional moment laws (1) and (2)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement). Their width hypothesis holds since $d\ln w=o(wH)$.

* If $I$ is a uniform $\lceil(1+b)N\rceil$-subset for fixed $`0<b<a`$, then for some $\gamma>0$,

~~~math
              \Pr_I(C_\alpha(I)>e^{-(1+b/2)Q})\le e^{-\gamma Q}.        \tag{2}
~~~

Indeed $`-\ln C_\alpha(I)=(1+b+o(1))Q`$ in probability and it is bounded between zero and $`|I|\ln 2`$, so its mean has the same asymptotic. Adding one bit increases the cost by between zero and $\ln 2$, by convolution and by requiring equal new bits. Hence a swap changes it by at most $\ln 2$. Exposing the ordered sample gives a martingale with increments bounded by $\ln 2$, by coupling completions by a transposition. Azuma's inequality gives (2).

* If each site is kept independently with probability $2H$, then

~~~math
                     \mathbb E C_\alpha(I)=e^{-wH+o(Q)}.             \tag{3}
~~~

This is the first moment for fair bits. The different sampling rules in (2) and (3) have separate uses.

## A gap for the average over individual positions

For all but $\exp((1-\gamma')Q)$ primes of this bit length, for some $\gamma'>0$, every root and every $\xi\ne0$ satisfy

~~~math
          \frac1w\sum_{i\lt w}\sin^2(\pi \xi x^i/p)\ge a/16.             \tag{4}
~~~

Here and below an index starting at zero is understood. We give the packing argument to keep the dependence on $d$ explicit. It uses (3) in place of the Gaussian integral in the [earlier phase estimate](../2026-12-09/how-many-binary-digits-may-be-prescribed-at-the-first-covering-time.md#arbitrarily-chosen-sites).

Let $O=\mathbb Z[\alpha]$ in $K=\mathbb Q(\alpha)$ and write $O^\vee$ for its trace dual. The absolute discriminant $`D_0`$ of $O$ satisfies $`\ln D_0\le d\ln d+2(d-1)H=o(Q)`$ by Hadamard on the Vandermonde matrix. Characters of $O$ are parametrized by $`v\in K_\mathbb R/O^\vee`$, using $`\exp(2\pi\mathrm i\,\mathrm{Tr}(vz))`$ at $z\in O$. For normalized Haar measure, orthogonality and (3) give

~~~math
  \int\prod_{i\lt w}\left(1-2H\sin^2(\pi\mathrm{Tr}(v\alpha^i))\right)\,dv
                       = e^{-wH+o(Q)} .                               \tag{5}
~~~

Indeed each retained fair bit contributes the squared cosine in the collision integral.

Each triple $(p,x,\xi)$ with $\xi\ne0$ gives a distinct character via $`z=f(\alpha)\mapsto\exp(2\pi\mathrm i\,\xi f(x)/p)`$, as seen at $1,\alpha$. Its representative $v$ lies in $K$ because $pv\in O^\vee$. If $`I_x`$ is the kernel ideal of reduction, of index $p$, then $`v I_x\subset O^\vee`$ by testing against every element of $O$. Consequently any nonzero difference $u$ between two representatives, allowing dual lattice translates, satisfies

~~~math
                  |N_{K/\mathbb Q}(u)|\ge 1/(D_0 pp').
~~~

Indeed $`u(I_x\cap I_{x'})\subset O^\vee`$, the intersection has index at most $pp'$, and the covolume ratio of $O^\vee$ to $O$ is $`1/D_0`$. This also covers translates of a single representative.

Choose $\lambda>0$ by $`\lambda^d=e^{wH-2Q}/D_0`$. Around every character take the box in real and complex embeddings with radii

~~~math
             \frac{\lambda}{4d}\max(1,|\sigma\alpha|)^{-w},
~~~

using disks for complex coordinates. Here $`\lambda<1`$. In a doubled box the product of embedding moduli is at most $`(2d)^{-d}e^{-2Q}/D_0`$. Hence the boxes inject into the torus and are disjoint. Each has normalized volume at least $e^{-2Q-o(Q)}$ by multiplying the radii with complex coordinates counted twice and using $d\ln(2d)=o(Q)$. In these coordinates the dual covolume is $`2^{-r_2}/\sqrt{D_0}`$ for $`r_2`$ complex pairs. The change of every phase in turns is at most $\lambda/4=o(1)$.

On a box centered at a violation of (4), the integrand of (5) is at least $\exp(-2Hw(a/16+o(1)))$ by the uniform Taylor estimate for $\ln(1-2H u)$ on $0\le u\le1$. Thus the number of violations is at most

~~~math
             \exp\big((1-a+(1+a)a/8+o(1))Q\big).
~~~

This proves (4).

## From the collision count to mixing

Take $a=3\epsilon/4$ and $b=\epsilon/40$. For the first $`k_0=\lceil(1+b)N\rceil`$ positions $I$ in a uniform ordering of $[w]$, let $`C_x(I)`$ be the collision probability modulo $p$. At every fixed $I$,

~~~math
          \sum_p\max_{x}\big(C_x(I)-C_\alpha(I)\big)\le1,            \tag{6}
~~~

summing over the $N$-bit primes with a reducing root and maximizing over all such roots. Indeed a pair unequal at $\alpha$ has difference of log absolute norm at most $`wH+d\ln(2w)<2(Q-\ln2)`$. It can collide at a root for at most one such prime. Taking a union over roots before averaging the pair proves (6).

Fix a sufficiently small constant $\tau>0$ in terms of $\epsilon$. Average (6) over $I$. Outside at most $\exp((1-\tau)Q)$ primes the expected maximum is at most $e^{-(1-\tau)Q}$. By Markov's inequality and (2), except for probability $e^{-\tau Q}+e^{-\gamma Q}$,

~~~math
               R(I)=pC_x(I)-1\le 2e^{2\tau Q}.
~~~

This loss can be removed using just $bN$ further positions. At any stage through $`k_1=\lceil(1+2b)N\rceil`$ the mean in (4) over the remaining positions is still at least $a/32$ for large $N$, since $N=o(w)$. With $`\phi_J`$ the characteristic function of $`\mu_J`$, Parseval gives

~~~math
 R(J)=\sum_{\xi\ne0}|\phi_J(\xi)|^2,\qquad
 |\phi_{J\cup\{i\}}(\xi)|^2=
         |\phi_J(\xi)|^2(1-\sin^2(\pi\xi x^i/p))\quad(i\notin J).
~~~

Thus at each additional draw the conditional expectation of $R$ is at most $1-a/32$ times its current value. Taking $`4\tau<ab/64`$ and using Markov's inequality again, for some $\sigma>0$ depending only on $\epsilon$ a uniform $`k_1`$-subset of $[w]$ has $R\le e^{-\sigma Q}$ except for probability $e^{-\sigma Q}$. The exceptional primes in (4) and (6) together number at most $e^{(1-\sigma)Q}$ after decreasing $\sigma$.

## Passing to the observed length and allowing deletions

For large $N$, $`w<n`$ and $w/n\sim(1+a)/(1+\epsilon)$. A uniform sample of $\lceil(1+\epsilon/3)N\rceil$ positions from $[n]$ has expected intersection with $[w]$ exceeding $`k_1`$ by at least a constant times $\epsilon N$, since

~~~math
      (1+\epsilon/3)(1+3\epsilon/4)
               -(1+\epsilon)(1+\epsilon/20)
               =\epsilon/30+\epsilon^2/5 .
~~~

The probability of fewer than $`k_1`$ is exponentially small in $N$ by the same bounded differences argument as in (2). Conditional on having enough, the first $`k_1`$ hits are uniform in $[w]$. Convolution with the remaining bits cannot increase $R$. We obtain the preceding conclusion for any uniform sample of size at least $\lceil(1+\epsilon/3)N\rceil$ in $[n]$, with a possibly smaller $\sigma$.

Split the first $\lceil(2+\epsilon)N\rceil$ draws into two halves, rounding in opposite directions. In each half and in the first $\lceil(1+\epsilon)N\rceil$ draws, deleting any fixed list of at most $\rho N$ **draw numbers** preserves uniform sampling at the smaller size. Choose $`\rho<\epsilon/10`$ so small that

~~~math
                3\sum_{i\le\rho N}\binom{3N}{i}\lt e^{\sigma Q/2}
~~~

eventually, using $\binom{3N}{i}\le(3eN/i)^i$ for $i>0$. The union bound now allows adaptive deletions. For remaining disjoint halves $J,J'$, Fourier inversion gives

~~~math
            V(J\cup J')\le \sum_{\xi\ne0}|\phi_J(\xi)\phi_{J'}(\xi)|
                              \le\sqrt{R(J)R(J')}.
~~~

This proves (1). The prime selection can serve every fixed $\epsilon$ by a diagonal choice. For instance first impose the argument through (6) and the bound at $`k_1`$ for the first $l$ rational parameters in $(0,1/2)$, then increase $l$ sufficiently slowly. For any real $\epsilon$ use a rational parameter just below it to choose $`a,b,w,k_1`$ and $\tau$. The strict slack in the displayed comparison of sample sizes persists, which is the only change required.

The remaining question is whether the sharp random transition can occur when consecutive sums have vanishing rate. Neither the Fourier estimate nor the collision comparison rules that out.
