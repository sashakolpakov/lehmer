# How many fair bits a tiling of the original power word needs

Fix a nontorsion algebraic unit $y$, let $H=\ln M(y)$, and put $n=\lfloor\log_2p\rfloor$ at a prime with reducing root $x$. We study words whose endpoint is always $\sum_{i<n}a_ix^i$ with the positions in their original order. In a group of sites choose an unordered complementary pair of binary patterns $`\{v,\mathbf1-v\}`$, then use one fair bit to choose between them. For a specified partition and specified pattern pairs, write $\rho$ for the collision probability of endpoints from two independent choices of the remaining bits.

There is an asymptotically sharp threshold for the number of free bits, conditional on a fixed source of small positive $H$. Match the original sites in any prescribed pairs, including adjacent pairs. Pool $m$ matched pairs per block uniformly at random and choose independent uniform complementary pattern pairs on the blocks. If $N$ original positions are used, the mean collision exponent per position differs from $\min(H,(\ln2)/(2m))$ by a relative $O(H\ln^2(1/H))$ in the width limit. Thus a budget just above $NH/\ln2$ free bits already recovers essentially the full ordinary collision exponent, although each remaining bit controls many original sites. If only adjacent pairs are used and their patterns are chosen adversarially, a quadratic extension can lose a factor of two. The estimates below give the distinction quantitatively.

All logarithms other than $\log_2$ are natural. We take $H$ sufficiently small, $y$ and $m$ fixed first, and then $p\to\infty$ over reducing primes, allowing every choice of reducing root. We use $N=2m\lfloor n/(2m)\rfloor$ in the random pooling theorem, fixing unused bits at zero. All width estimates also hold over $\mathbb Z[y]$ as $N\to\infty$.

## The character integral on a prescribed tiling

Work first over $O=\mathbb Z[y]$. For a Haar character $\chi$ of its additive group let $e^{i\theta_j}=\chi(y^j)$. We use the native pressure estimate with absolute positive constants $c,C$,
```math
 \limsup_{N\to\infty}\frac1N\ln\int
 \exp\!\left[-t\sum_{j\lt N}(1-\cos\theta_j)\right]d\chi
 \le -H+CH e^{-ct/H}.                                                   \tag{1}
```
The same integral results on replacing every angle by twice that angle, since doubling preserves Haar probability on the torus. [Proof of the pressure estimate, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree)

Partition $N$ sites into any groups of size at most $l$, where $l\ge2$. For one group $G$ the Fourier collision factor of a prescribed complementary pattern pair is $\cos^2(\tfrac12\sum_{j\in G}\epsilon_j\theta_j)$ with $`\epsilon_j\in\{-1,1\}`$. The sign vector specifies the pair up to global reversal. Averaging uniformly over the pairs gives exactly
```math
 \frac{1+\prod_{j\in G}\cos\theta_j}{2}.
```
For $a=|G|\ge2$, the product of absolute cosines is bounded by $a^{-1}\sum_{j\in G}|\cos\theta_j|^a\le1-a^{-1}\sum_{j\in G}\sin^2\theta_j$. For $a=1$ use $1-\cos\theta\ge\sin^2\theta/2$. Thus the product of averaged factors is at most $\exp[-\sum_j\sin^2\theta_j/(2l)]$. Inserting $t=1/(4l)$ in (1) at the doubled angles gives, uniformly in the choice of partitions,
```math
 \liminf_{N\to\infty}-\frac1N\ln\mathbb E\rho
 \ge H-CH e^{-c/(lH)}.                                                  \tag{2}
```
Constants $c,C$ may change by absolute factors. In particular (2) applies to adjacent pairs: the two free generators at a pair starting at $2j$ are $y^{2j}(1+y)$ or $y^{2j}(1-y)$, with a possible additive translation. It also applies to any other prescribed matching. Markov's inequality bounds the probability of falling any fixed $\tau>0$ below the stated lower collision exponent by $\exp[-N\tau+o(N)]$.

For completeness the ordinary endpoint support has size at most $\exp[NH+O_y(\ln(N+2))]$. Indeed its conjugate coordinates lie in discs or intervals of radii at most $N\max(1,|\sigma y|^{N-1})$. Counting translates of a fixed fundamental cell for the archimedean lattice of $O$ in the enlarged box gives the bound. Every subcube has collision probability at least the reciprocal of this same bound. If $H<\ln2$, a signed difference $D$ of two original words has $|N_{\mathbb Q(y)/\mathbb Q}(D)|\le N^{[\mathbb Q(y):\mathbb Q]}e^{NH}<p$ for large $p$ and $N\le n$. Vanishing modulo a reducing prime therefore implies $D=0$. This transfers every word collision here exactly and simultaneously, including collisions after the pattern pairs have been specified.

For uniform original words the random pattern pair in each group is exactly the information obtained by revealing all parities with one anchored bit. Shannon entropy is at least collision entropy, so Jensen's inequality and (2) bound the mutual information of the endpoint with these revealed parities by $NCH e^{-c/(lH)}+o(N)$. The entropy upper bound used here is the ordinary support estimate. [Previous bounds under parity constraints](../../solved-conjectures/research/lehmer-mahler-measure/how-much-binary-endpoint-information-survives-parity-constraints.md)

## Uniform random pooling of the matched pairs

Start with any prescribed matching of $N=2mB$ sites into $D=mB$ pairs. Randomly permute these pairs and split them into $B$ blocks of $m$ consecutive pairs in the permutation. Choose a complementary pattern pair on each resulting block independently and uniformly. For $0<\delta<1/2$, putting $h_2(t)=-t\ln t-(1-t)\ln(1-t)$, we claim
```math
 \liminf_{N\to\infty}-\frac1N\ln\mathbb E\rho
 \ge \min\!\left(H(1-Ce^{-c\delta/H}),
                  \frac{\ln2-h_2(\delta)}{2m}\right).                  \tag{3}
```
The expectation in (3) includes both the pooling and the choice of complementary pattern pairs.

The two independent fair choices on a block disagree with probability $1/2$. Conditional on disagreement, averaging its pattern pair and the ordering of the two choices makes the difference uniformly distributed on the full sign cube of that block. Blocks disagree independently. If $J$ is the number of disagreeing blocks, then $`J\sim\mathop{\mathrm{Bin}}(B,1/2)`$. Given $J$, their union is a uniformly random collection of $mJ$ of the $D$ matched pairs, with independent fair signs on all its sites. Write $q=J/B$. The same collection results by independently selecting each pair with probability $q$ and conditioning on exactly $mJ$ selections. This conditioning multiplies any return probability by at most $D+1$, since $mJ=Dq$ is a mode of the binomial distribution.

At independently selected pairs the absolute Fourier factor at positions $i,j$ is at most
```math
 |1-q+q\cos\theta_i\cos\theta_j|
 \le 1-q+q|\cos\theta_i\cos\theta_j|
 \le \exp[-q(\sin^2\theta_i+\sin^2\theta_j)/2].
```
For every $q\ge\delta$, the last bound is dominated by the same expression with $q=\delta$. Fourier inversion and (1) at doubled angles therefore bound the conditional return probability by $(D+1)\exp[-NH(1-Ce^{-c\delta/H})+o_{y,\delta}(N)]$, uniformly in $J$ and in the matching. For $q<\delta$ use the binomial tail bound $\Pr(J<\delta B)\le\exp[-B(\ln2-h_2(\delta))]$. Summing the two terms proves (3).

The pooling argument also gives a finite statement for **every** nonzero mark at every odd prime. Use the finite graph energy $E_N(h)=\sum_{i<N}\sin^2(\pi h x^i/p)$ and put $Z_N(s)=p^{-1}\sum_h e^{-sE_N(h)}$. With $B$ blocks and $D=mB$ matched pairs,
```math
 \mathbb E\rho\le e^{-B(\ln2-h_2(\delta))}+(D+1)Z_N(\delta/2).            \tag{3a}
```
Indeed finite Fourier inversion gives exactly the preceding argument with $\theta_i=2\pi h x^i/p$. The sum of $\sin^2\theta_i$ becomes $E_N(2h)$ and doubling permutes the characters. Likewise any prescribed tiling of maximum size $l\ge2$ satisfies $\mathbb E\rho\le Z_N(1/(2l))$. These inequalities use no algebraic source and require no asymptotic restriction on $N$ or $m$. In particular a finite spectral count at a single positive cutoff $aN$ suffices in (3a) on replacing $Z_N(s)$ by $`p^{-1}|\{h:E_N(h)\le aN\}|+e^{-saN}`$.

Every realization has $\rho\ge2^{-B}$ from identical free bits and $\rho\ge\exp[-NH-O_y(\ln(N+2))]$ from ordinary support. Write $L=\min(H,(\ln2)/(2m))$. With $\delta=K H\ln(1/H)$ for a sufficiently large absolute $K$, the first exponential error in (3) is at most $H^2$ and $h_2(\delta)=O(H\ln^2(1/H))$. Consequently
```math
 [1-O(H\ln^2(1/H))]L
 \le \liminf -N^{-1}\ln\mathbb E\rho
 \le \limsup -N^{-1}\ln\mathbb E\rho \le L.                           \tag{4}
```
If $B\ln2/N\ge(1+\gamma)H$ with fixed $\gamma>0$, we can instead choose a fixed $\delta_\gamma>0$ with $(1+\gamma)(\ln2-h_2(\delta_\gamma))\ge\ln2$. Then the lower rate in (3) is at least $H(1-Ce^{-c_\gamma/H})$. Markov's inequality transfers these mean bounds to all but an exponentially small proportion of the random choices at any fixed positive additive loss per position. The factor $\ln2$ in the threshold counts the entropy of one fair choice in nats.

## What adversarial adjacent pair patterns can lose

Use $N$ even original sites and specify a complementary pattern pair in each adjacent pair. Put $z=y^2$ and partition $0\le j<N/2$ into $I_+$ for patterns $00,11$ and $I_-$ for patterns $10,01$. Write $S_I(z)=\sum_{j\in I}a_jz^j$ with independent fair bits. The endpoint distribution up to an additive translation is
```math
 (1+y) S_{I_+}(z)+(1-y)S_{I_-}(z).
```
Every deterministic pattern satisfies
```math
 -N^{-1}\ln\rho\ge\tfrac12H(1-Ce^{-c/H}).                              \tag{5}
```
Indeed let $e=[\mathbb Q(y):\mathbb Q(z)]$, so $`e\in\{1,2\}`$ and $H_z=\ln M(z)=2H/e$. For every finite set $I$, the signed difference of two fair $I$-endpoints at $z$ has largest atom at zero, by Cauchy–Schwarz. Its zero probability is at most $\exp[-|I|H_z(1-Ce^{-c/H_z})]$ by the native bound on arbitrary masks. [Arbitrary-mask estimate, equation (3) and its small-measure consequence](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

For $e=1$, condition on the signed difference for the smaller of $I_+,I_-$. The larger has at least $N/4$ sites and its coefficient $1\pm y$ is nonzero. Since $H_z=2H$, the resulting bound proves (5). For $e=2$, write $D_+,D_-$ for the two independent signed differences in $\mathbb Q(z)$. A collision requires $(D_++D_-)+y(D_+-D_-)=0$. Linear independence of $1,y$ over $\mathbb Q(z)$ implies $D_+=D_-=0$. The two exact collision probabilities multiply, $|I_+|+|I_-|=N/2$, and $H_z=H$. This proves (5) in the other case.

For an explicit obstruction take a nontorsion unit $u$ which is not a square in $\mathbb Q(u)$ and take $y^2=u$. Then $e=2$ and $H=\ln M(u)$. The all-equal pattern has endpoint $(1+y)S_{[0,N/2)}(u)$, so its collision exponent is at most $H/2+O_y(\ln(N+2)/N)$. Such obstructions occur at arbitrarily small $H$ if units of arbitrarily small positive log Mahler measure exist. Indeed one may repeatedly take square roots inside the initial field whenever possible. Each such root still generates that field, is a unit, and halves the log measure. This process terminates by finiteness of algebraic numbers of bounded degree and height. Thus the factor $1/2$ is sharp to first order on the very families one would need to rule out. The pooling theorem quantifies how much the choice of patterns can repair this loss. The ordinary support bound still caps every construction by the same source-dependent $H$.
