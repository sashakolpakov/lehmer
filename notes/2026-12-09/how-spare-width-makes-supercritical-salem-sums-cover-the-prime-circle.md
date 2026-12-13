# How spare width makes supercritical Salem sums cover the prime circle

Fix a Salem number $1<\beta<2$ of degree $d$ with minimal polynomial $P$, and select $s$ distinct conjugates. Let $p$ split completely in the splitting field and reduce the conjugates at a common place to $y_1,\ldots,y_s$. Set $n=\lfloor\log_2p\rfloor$ and $A=S_n(y_1)+\cdots+S_n(y_s)$, using ordinary binary digits on the original $n$ sites. If $s\log_2\beta>1$, there is a constant $c>0$ depending on the fixed source and $s$ such that, on a relative-density-one set of split primes,
```math
                         |A|\ge p(1-e^{-c\sqrt n}).                       \tag{1}
```
If $s\log_2\beta>2$, then $A=\mathbb F_p$ at these primes. There is a probability measure $\mu$ on actual binary endpoint tuples whose sum has law satisfying $\max_z|p\mu(z)-1|\le e^{-c\sqrt n}$ in this range. These assertions hold simultaneously for all selections of the fixed size and all places. For Lehmer's degree-ten Salem number, five conjugate lists suffice for (1) and nine suffice for full coverage. Reciprocal pairs are allowed. [Expansion at separate real places](when-subset-sums-at-distinct-salem-conjugates-fill-a-prime-cycle-in-exponent.md)

## Every nonzero frequency has many sites outside a fixed interval

Let $`a=1/(2\|P\|_1)`$. At every nonzero frequency $\xi$ call a site $(i,j)$ bad if the centered representative of $\xi y_i^j/p$ has absolute value greater than $a$. Under $s\ln\beta>\ln2$, every nonzero frequency has at least $c\sqrt n$ bad sites on a relative-density-one set of split primes. Consequently the combined fair binary endpoint law has Fourier magnitude at most $\exp(-c'\sqrt n)$ at every such frequency, by the product formula for independent fair bits.

Here is the estimate behind the site count. On a block of $b\ge d$ consecutive sites without bad sites at a fixed mark, denote the centered phases by $u_0,\ldots,u_{b-1}$. Each error in the $P$ recurrence is an integer of absolute value at most $`a\|P\|_1<1`$, hence zero. Write its real solution as $u_j=\sum_{\alpha}c_\alpha\alpha^j$ over the roots of $P$. By inverting the fixed Vandermonde matrix on the first $d$ phases, all $c_\alpha$ are bounded by a source-dependent constant. Applying the same inversion to the last $d$ phases bounds $|c_\beta|\beta^{b-1}$ by a constant. Thus the phase difference between two block words is $O_\beta(\eta)$ whenever their conjugate values are within $\eta$ in each real coordinate, after dividing the expanding coordinate by $\beta^{b-1}$. This follows directly by substituting each word into $\sum_\alpha c_\alpha F(\alpha)$.

Fix $\kappa>0$ and $0<\varepsilon<1$ small enough that $s(1-\varepsilon)(\ln\beta-\kappa d)>\ln2$. Let $b=\lceil K\sqrt n\rceil$ and leave the first $r=\lceil\log_\beta((s+1)n)\rceil$ sites unused. Keep the next $t=\lfloor(n-r)/b\rfloor$ complete blocks. For one block form a dictionary of binary words whose readings at $\beta$ have gaps greater than $g=2+1/(\beta-1)$. Greedy selection gives size $\gg_\beta\beta^b$ because the full real support spans $[0,(\beta^b-1)/(\beta-1)]$ in gaps at most one. Bin the normalized conjugate values of these words into real coordinate cubes of side $\eta=e^{-\kappa b}$. Their normalized expanding coordinate and their contracting coordinate are bounded, and the unit-circle coordinates have size $O(b)$. At most $O_\beta(b^d\eta^{-d})$ cubes are needed. Keep a largest cell, giving a dictionary $G_b$ with $\ln|G_b|\ge(\ln\beta-\kappa d)b-O_\beta(\ln b)$.

For any mask $I$ of at least $(1-\varepsilon)t$ blocks, assign words from $G_b$ independently to each active block of each mark and zero digits elsewhere. Two distinct assembled words differ at $\beta$ by more than $s n$. Indeed the highest differing active block has a digit gap greater than $g$, and in its units the sum of all lower blocks can cancel at most $1/(\beta-1)$. The initial shift by $r$ supplies a further factor $\beta^r$. In a native equality of two sums of $s$ such words, an embedding taking the $`i`$th root to $\beta$ makes every other word difference have absolute value at most $n$. Hence every tuple is distinct as a native sum. The uniform tuple law has native collision probability $|G_b|^{-s|I|}\le p^{-1-\epsilon_0}$ for some fixed $\epsilon_0>0$ at all sufficiently large widths.

In each dyad $2^n\le p<2^{n+1}$, a nonzero difference of two native sums has log absolute norm $O_\beta(n)$, so it can become zero at some place above only $O_\beta(1)$ dyadic primes. Averaging over two samples gives a total excess prime collision probability $O_\beta(1)$ above the native value, summed over the primes. Summing over the at most $2^t$ masks costs $O_\beta(2^t)$. Markov's inequality therefore discards $O_\beta(2^n/n^2)$ primes before the prime collision probability of each indicated mask law is at most $p^{-1-\epsilon_0}+O_\beta(2^t n^2/p)$. There are only finitely many selections and places per prime, covered by the same norm test. Thus each such mask gives a prime support of size $\gg_\beta p/(2^t n^2)$ by Cauchy–Schwarz, simultaneously on the surviving primes.

If a nonzero $\xi$ had fewer than $\varepsilon t$ bad sites, delete the blocks containing any of them at any mark, leaving an admissible mask. On each of its active blocks all word phases at each mark vary by at most $O_\beta(\eta)$ by the cell construction. Therefore all phases of this prime support lie in a circle interval of length $O_\beta(st\eta)$. Since multiplication by $\xi$ is injective, the support has size at most $1+O_\beta(pst e^{-\kappa b})$. For a fixed $K$ with $\kappa K^2>\ln2$ this is less than the preceding lower bound for large $n$. This proves the claimed bad-site count.

### The Fourier coefficients of positive plastic representations

The bad-site conclusion still holds through $m=n-4$ sites for the phases of $\xi b(y_i)y_i^j/p$ with $b(T)=TQ(T)$ and $Q(T)=1-T^2-T^3$. To apply the proof use the auxiliary native sums $\sum_i b(\alpha_i) F_i(\alpha_i)$. At the expanding place the main word difference is multiplied by $b(\beta)\ne0$; each of the other terms has modulus at most $C_\beta n$. Increasing the initial unused segment by $O_\beta(1)$ preserves native separation. The same norm and phase-cell bounds then apply with these weights and width $m$. Finitely many characteristics where $Q$ meets $P$ may be discarded.

For each mark independently take a uniform width-$`n`$ ordinary word equal to one at the positive root of $Q$. Its Fourier magnitude is bounded above by $\exp(-c H_i)$, where $H_i$ is at least the sum of squared centered weighted phases on those $m$ sites. Thus the law of the sum of all $s$ positive-word readings has magnitude at most $\exp(-c_\beta\sqrt n)$ at every nonzero frequency on the same relative-density-one set of split primes. [Positive-word Fourier estimate, inequality (1)](the-prime-circle-laplacian-for-uniform-positive-plastic-expansions-of-one.md)

## One law with many endpoint values and uniformly decaying Fourier transform

Choose a new fixed block length $b_0$ and a $g$-separated dictionary $G$ with $|G|\gg_\beta\beta^{b_0}$ as above, using no binning in the conjugate coordinates. On each complete $b_0$-block at each mark take a uniformly random word from $G$ with probability $1-\lambda$, and independent fair bits with probability $\lambda=1/|G|$. All these choices are independent across blocks and marks. On the fewer than $b_0$ final sites use independent fair bits. The resulting law $\mu$ assigns positive probability to every ordinary word tuple and its support is $A$.

At a block with any bad site the Fourier magnitude of its fair branch is at most $\cos(\pi a)$, so the full block factor has magnitude at most $1-\lambda(1-\cos(\pi a))$. At most $s b_0$ bad sites lie after the last complete block and each remaining mark-block contains at most $b_0$ sites. Thus for all nonzero frequencies the preceding result gives
```math
                     |\widehat\mu(\xi)|\le e^{-c_0\sqrt n}                 \tag{3}
```
for a fixed $c_0>0$.

The same law has a separate estimate on masks of blocks large enough to exceed the support threshold. Fix a mask of $k$ active complete blocks, common to the marks. In each real $\beta$-reading the probability of any interval of length $2sn$ is at most $(2/|G|)^{k-O_\beta(\ln n)}$. To see this, expose active digits from the highest block downward. At start index $j$ the possible unexposed tail has diameter at most $\beta^j/(\beta-1)$. When $\beta^j>2sn$, an occupied target interval restricts the current block digit reading to an interval of length at most $1+1/(\beta-1)$ in block units, for every already exposed prefix. At most one dictionary digit can survive. Allowing the whole fair branch gives conditional probability at most $1/|G|+\lambda$. Iterating the bound loses only the $O_\beta(\ln n)$ lowest blocks.

Given one target native sum, applying the $s$ embeddings taking the selected roots to $\beta$ confines each of the $s$ individual real readings to a specified interval of length $2sn$, since all other contributions in that embedding have absolute value at most $n$. Independence across marks bounds the maximal native atom, and hence native collision probability, by $(2/|G|)^{s(k-O_\beta(\ln n))}$.

## From the masked second moments to coverage

Choose $b_0$ so large that $s\ln(|G|/2)/b_0>\ln2$, and choose a rational $f=k_0/l<1$ with $fs\ln(|G|/2)/b_0>\ln2$. If $s\log_2\beta>2$ we can instead choose both $b_0$ and $f$ so the latter inequality holds with $f<1/2$. Use the $l$ masks on all complete blocks specified by taking $k_0$ consecutive block-index residue classes modulo $l$ with each cyclic starting class. Each mask uses $f n/b_0+O(1)$ blocks. Every complete block belongs to exactly $k_0$ masks.

For each mask the native atom bound is at most $p^{-1-\epsilon_1}$ for some $\epsilon_1>0$. The same norm averaging, now over only $l$ masks and using the actual masked laws, gives collision probability $O_\beta(n^2/p)$ simultaneously, after deleting $O_\beta(2^n/n^2)$ further dyadic primes. With the unnormalized counting convention on frequencies, Parseval gives $\sum_\xi|\widehat\mu_I(\xi)|^2=O_\beta(n^2)$ for each mask $I$. The final incomplete block has Fourier magnitude at most one. Factorization on the complete blocks and Hölder's inequality give
```math
              \sum_{\xi}|\widehat\mu(\xi)|^{2f}
             \le\sum_{\xi}\prod_I |\widehat\mu_I(\xi)|^{2/l}
             \le\prod_I\left(\sum_\xi |\widehat\mu_I(\xi)|^2\right)^{1/l}
             \ll_\beta n^2 .                                               \tag{4}
```
By (3) and $f<1$, the sum over nonzero frequencies of $|\widehat\mu|^2$ is $O_\beta(n^2e^{-c_0(2-2f)\sqrt n})$. Parseval bounds the fraction of missing residues by this quantity, giving (1) after decreasing $c$. If $f<1/2$, the sum of the nonzero magnitudes themselves is $O_\beta(n^2 e^{-c_0(1-2f)\sqrt n})$. Fourier inversion gives the claimed pointwise estimate and full coverage.

## Mixing of the positive plastic word laws

Let $`c_*`$ be the absolute constant in the upper Fourier estimate for one positive plastic word. Choose a fixed $0<\epsilon<1/8$ so small that $`4\pi^2\epsilon\le c_*`$. For $|u|\le1/2$, the biased Bernoulli Fourier factor satisfies
```math
       -\ln|1-\epsilon+\epsilon e^{2\pi i u}|
         =-\tfrac12\ln(1-4\epsilon(1-\epsilon)\sin^2(\pi u))
         \le 4\pi^2\epsilon u^2 .
```
Consequently the magnitude of the joint constrained-word transform is bounded above at every frequency by the magnitude of the independent biased Bernoulli law on the $m=n-4$ weighted sites at each mark. Define
```math
   J_0=\frac{-\ln(\epsilon^2+(1-\epsilon)^2)}{\lceil\log_\beta 2\rceil}.
```
The joint constrained-word law tends to uniform in total variation with error at most $e^{-c_1\sqrt n}$ if $sJ_0>\ln2$. Its largest relative pointwise error is at most $e^{-c_2\sqrt n}$ if $sJ_0>2\ln2$. Each conclusion holds on a relative-density-one set of the split primes. Here $J_0\ge c_3\ln\beta$ for an absolute $c_3>0$, since $\lceil\log_\beta 2\rceil\le2\ln2/\ln\beta$.

To check the masked moments of the independent probe, put $k=\lceil\log_\beta 2\rceil$. In a mask of $a$ sites, some one residue class modulo $k$ contains at least $a/k$ of them. At the real place its ordinary binary readings are all distinct since $\beta^k\ge2$, by leading-term domination. Therefore its difference of two independently sampled words assigns mass $(\epsilon^2+(1-\epsilon)^2)^{a'}$ to zero, where $a'$ is the size of that class in the mask. This is the maximal atom by Cauchy–Schwarz applied to the original law and its translate. Conditioning on all other positions bounds the maximal atom of the masked signed word by $e^{-aJ_0}$.

In a native weighted joint collision, applying the $`i`$th expanding embedding gives $|W_i(\beta)|\ll_\beta n$ for the signed difference in each individual word. There are at most $O_\beta(n^d)$ possible native signed values with this extra bound by the same conjugate box count, since the contracting conjugate is bounded and all unit-circle conjugates have modulus $O(n)$. Thus the probability of a native collision in a common mask of $a$ sites is at most $O_\beta(n^{sd})e^{-s a J_0}$. Take the cyclic masks in (4) on the individual sites of the probe with a rational fraction $f$ satisfying $s f J_0>\ln2$. The weighted native norms satisfy the same prime-divisor bound. Hence (4) holds for the probe and, by pointwise domination, also bounds the $2f$ moment of the full joint constrained-word transform. The weighted bad-site test gives (3) for the latter, since $sJ_0>\ln2$ implies $s\ln\beta>\ln2$ (indeed $J_0\le\ln2/k\le\ln\beta$). Choose $f<1$ for total variation, using Parseval and Cauchy–Schwarz, and choose $f<1/2$ when available for the pointwise estimate.
