# How much the ordinary prime subset sum reveals about interior bits

Let $`Q`$ be the minimal polynomial of a nontorsion algebraic unit $`\alpha`$, put $`H=\ln M(Q)`$, and use independent fair bits $`B_j`$. For $`F\subset\mathbb Z`$ finite define
```math
  L_\alpha(F)=\lim_{N\to\infty}
      I\left((B_j)_{j\in F}\,;\,\sum_{j=-N}^N B_j\alpha^j\right).
```
Here $`I`$ is mutual information in nats. Once the interval contains $`F`$ the limit exists by data processing under independent addition. Multiplication by a power of the unit preserves all information. Translating $`F`$ leaves the limit unchanged by bounding the translated observation between two centered windows.

If $`t=|F|\ge1`$ and $`tH`$ is sufficiently small, then
```math
                  L_\alpha(F)\le C(tH)^3.                             \tag{1}
```
The constant is absolute. The degree, signature, positions and their spacings are unrestricted. If the number of contracting conjugates is bounded by $`b`$, then for $`tH`$ sufficiently small depending only on $`b`$ the stronger bound is
```math
                  L_\alpha(F)\le C_b\exp[-c_b/(tH)].                   \tag{2}
```
In particular this applies to Salem numbers with constants independent of their degree. Either conclusion holds at the usual prime width $`m=\lceil\log_2p\rceil`$ in the following sense. Fix the unit and $`t`$, allow the $`t`$ positions to vary with $`p`$ with their distance from both ends tending to infinity, and take the upper limit of the information about the selected bits in $`\sum_{j<m}B_jx^j\bmod p`$ over all scalar reductions $`\alpha\mapsto x`$. The same bounds apply. By Pinsker's inequality the expected total variation distance between the posterior on those bits and the uniform law is at most the square root of half the corresponding bound. The position choices can depend on the prime and multiplier and are fixed before the digits are sampled.

## Reserving independent residue classes

Write $`h(\alpha)=\lim_n n^{-1}\mathcal H(\sum_{j<n}B_j\alpha^j)`$, where $`\mathcal H`$ is Shannon entropy. This limit exists by subadditivity. The archimedean lattice bound $`|A_n(\alpha)|\le C_\alpha(1+n)^{\deg Q}\exp(nH)`$ gives $`h(\alpha)\le H`$. For an integer $`q\ge1`$ set
```math
        e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)],\qquad v=q/e.
```
For any finite $`F`$ with $`t<v`$ there is an exact estimate
```math
        L_\alpha(F)\le
            \frac{t}{1-t/v}\left(h(\alpha)-\frac{h(\alpha^q)}{v}\right).
                                                                         \tag{3}
```
For a word of length $`n`$ divisible by $`q`$, reserve the positions that are $`0,\ldots,e-1`$ modulo $`q`$ and let $`D`$ be all remaining positions. The reserved part is an independent sum of $`e`$ word values at $`\alpha^q`$ on the linearly independent coefficients $`1,\alpha,\ldots,\alpha^{e-1}`$ over $`\mathbb Q(\alpha^q)`$. Thus for the full endpoint $`Y`$,
```math
         I(B_D;Y)=\mathcal H(Y)-e\mathcal H\left(
                       \sum_{j\lt n/q} B_j(\alpha^q)^j\right).             \tag{4}
```
At most $`et`$ translation residues modulo $`q`$ can move any member of $`F`$ onto a reserved residue. At least $`(1-t/v)n-O_F(q+1+\max F-\min F)`$ translates fit entirely in $`D`$ at fixed $`F,q`$. Each position belongs to at most $`t`$ of them. For independent bits and any such collection of sets $`A\subset D`$, one has $`\sum_A I(B_A;Y)\le t I(B_D;Y)`$. Indeed order the positions. In the chain rule for a set $`A`$, conditioning on all preceding bits in $`D`$ can only increase the information term, by independence before observation. Sum over $`A`$. For each translate its information in $`Y`$ is at least $`L_\alpha(F)`$ by independent extension of the finite window. Divide (4) by $`n`$ and pass to the limit to get (3).

Choose $`q`$ among the successive powers of two. At each doubling, $`e`$ stays constant or doubles by the tower law. Thus $`v`$ stays constant or doubles, starts at one, and is unbounded since $`e\le\deg Q`$. Take its first value at least $`2t`$, so $`2t\le v<4t`$. This choice handles arbitrary power-induced drops in the degree. The height identity gives $`\ln M(\alpha^q)=vH`$. The fair collision bound for a monic unit polynomial of small log measure $`u`$ gives $`h\ge u-(113/2940)u^3-O(u^4)`$, since Shannon entropy is at least collision entropy. Substitution proves (1). For one interior bit we have $`v=2`$ and the explicit bound
```math
               L_\alpha(\{0\})\le (226/735)H^3+O(H^4).
```
[Fair collision estimate](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md)

For (2), a fixed bound $`b`$ on the contracting dimension persists at every positive power. At such a unit of small log measure $`u`$, the stable-coordinate estimate gives $`h\ge u-C_b e^{-c_b/u}`$. More explicitly, observe the first sign of a long word through its stationary contracting projection smoothed by a Gaussian with scalar standard deviation $`e^{-a/(bu)}`$. Self-similarity makes the sign information $`u`$ minus the differential entropy gain from enlarging the noise covariance by the inverse stable map. The Fisher bound gives an error $`O_b(e^{-c_b/u})`$. Data processing and the limit of the decreasing endpoint entropy increments give the claimed lower bound on $`h`$. Substitution into (3), using $`t/v\le1/2`$, proves (2). [Stable-coordinate Fisher estimate and prefix information](../2026-12-09/when-a-slow-multiplier-has-many-indistinguishable-binary-prefixes.md#recovering-the-finite-prefix-law)

## Uniformity in the locations and passage to the prime cycle

For each fixed $`\alpha,t`$, take a sequence of longer words with the selected positions receding from their ends. On any subsequence, pass to a further subsequence on which each gap between consecutive marked positions is either constant or tends to infinity. This divides the marks into clusters of fixed shapes $`F_i`$ and sizes $`t_i`$. Give each cluster a disjoint interval whose padding tends to infinity. The list of the separate window sums and the independent complement sum determines the original observation, and the disjoint windows use independent inputs. Hence the upper limit is bounded by $`\sum_i L_\alpha(F_i)`$. Now $`\sum_i t_i^3\le t^3`$. For (2), $`e^{-a/x}/x`$ is increasing when $`0<x<a`$, so $`\sum_i e^{-c_b/(t_iH)}\le e^{-c_b/(tH)}`$ in the indicated small range. This proves uniformity along the original sequence. Modular reduction is deterministic on native endpoints. The upper bounds therefore hold for every scalar reduction. At fixed $`H<\ln2`$ and large $`p`$ the entire native partition in fact survives: a nonzero native signed word of width $`m`$ has norm at most $`m^{\deg Q}\exp((m-1)H)<p`$. [Norm bound for native word differences](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#how-many-distinct-native-sums-can-merge-modulo-the-prime)

For comparison the first $`t`$ consecutive bits have limiting information exactly $`t h(\alpha)`$: their conditional noise is the length-$`n-t`$ endpoint and the successive entropy increments decrease to $`h(\alpha)`$ by independent convolution. For fixed $`t`$ the boundary therefore reveals $`tH-O(tH^3)`$ or more. The interior estimate controls every statistic of the observed endpoint, with no restriction to a linear or Fourier decoder.

## The shared bit of a row and a column

For a fixed unit with no conjugates on the unit circle the information in one interior bit is strictly positive. Denote the real partial trace over the expanding embeddings, including both members of each complex pair, by $`u(z)=\sum_{|\sigma\alpha|>1}\sigma(z)`$. Write $`u_j=u(\alpha^j)`$. As $`j\to-\infty`$, $`u_j`$ decays exponentially. As $`j\to+\infty`$ it approaches the integer full trace exponentially. Every $`u_j`$ is a real algebraic integer, so it is never a nonintegral rational. Some $`u_a`$ is irrational, since otherwise all $`u_j`$ would be integral, would vanish eventually as $`j\to-\infty`$, and then the Vandermonde equations would contradict the nonempty expanding set. The constant
```math
       c_\alpha=|\sin(\pi u_a)|\prod_{j\ne a}|\cos(\pi u_j)|>0
```
is well defined by the exponential tail bounds. At a site $`i`$ of a finite interval, the correlation of $`2B_i-1`$ with the character $`\exp(2\pi i u(\alpha^{a-i}Y))`$ has modulus at least $`c_\alpha`$ by independence. If $`f(Y)=\mathbb E(2B_i-1\mid Y)`$ then $`\mathbb E f(Y)^2\ge c_\alpha^2`$. Binary relative entropy against the fair law is at least $`f^2/2`$, giving $`L_\alpha(\{0\})\ge c_\alpha^2/2`$. [Two-sided partial-trace construction](../../solved-conjectures/research/lehmer-mahler-measure/when-one-frequency-predicts-the-first-bit-at-several-multipliers.md#the-graph-criterion)

On an $`N\times N`$ fair binary array let $`R_i,C_j`$ be the $`\alpha`$-weighted sums of row $`i`$ and column $`j`$. Given their shared bit, $`R_i,C_j`$ are independent. Relative to the product of their marginal laws their joint density equals $`1+f(R_i)g(C_j)`$, where $`f,g`$ are the corresponding posterior sign means. Both have symmetric laws by complementing each word. Pairing the signs of $`fg`$ and using binary relative entropy gives $`I(R_i;C_j)\ge \tfrac12\mathbb E f^2\mathbb E g^2\ge c_\alpha^4/2`$. Since the row variables are mutually independent and so are the column variables, two applications of the entropy chain rule give
```math
 I((R_i)_i;(C_j)_j)\ge\sum_{i,j} I(R_i;C_j)\ge N^2 c_\alpha^4/2.
```
This proves positive mutual information per site at every such fixed source. The two-stride limit transfers it to the ordinary pair of slow prime readings whenever the source support rate is below one half in bits. Constants can depend on the unit, and the individual uniform Lehmer exponent is still open. [Exact rectangular limit for the prime strides](the-rectangular-entropy-profile-of-two-slow-binary-readings.md)

## Simultaneous observation at the two prime strides

There is also a bound when both readings are given to the decoder. Write $`J(\alpha)`$ for the limiting joint Shannon entropy per site of the row sums and column sums at $`\alpha`$ on a large square of independent fair bits. For a finite pattern $`F\subset\mathbb Z^2`$ of $`t`$ sites, define $`L^{(2)}_\alpha(F)`$ by enlarging centered squares around it and observing all their row and column sums. Each larger observation is a function of the smaller observation together with independent new bits. The limit exists and is translation invariant. With the same $`q,e,v`$ as in (3),
```math
 L^{(2)}_\alpha(F)\le\frac{t}{1-t/v}
       \left(J(\alpha)-\frac{J(\alpha^q)}v\right)
                \le C(2tH)^3                                             \tag{5}
```
for the preceding dyadic choice when $`tH`$ is sufficiently small. In fact $`J(\alpha)\le2H`$, and the finite collision estimate for the product of the two minimal polynomials gives $`J(\alpha^q)\ge2vH-(113/2940)(2vH)^3-O((2vH)^4)`$. [Joint entropy bound and its transfer to the square](the-rectangular-entropy-profile-of-two-slow-binary-readings.md)

For the first inequality take square side $`N`$ divisible by $`q`$. Reserve the cells with $`i+j\bmod q`$ in $`0,\ldots,e-1`$. For each row its reserved column residues are a cyclic string of $`e`$ successive powers, independent over $`\mathbb Q(\alpha^q)`$: multiplication by a common power and moving a wrapped exponent by $`q`$ preserve this fact. The same holds in each column. Once the other bits are given, the observation is therefore equivalent to the separate row and column readings, at $`\alpha^q`$, on each of $`eq`$ disjoint squares of side $`N/q`$, indexed by the reserved residue pairs. Their total entropy divided by $`N^2`$ tends to $`J(\alpha^q)/v`$. At most the fraction $`t/v`$ of translation residues can put any marked cell into the reserved set. The same independent-bit covering inequality used in (3), now applied to translates of the planar pattern, completes (5).

To apply this in the prime cycle take the first two primes $`r,s>\sqrt m`$, a reduction $`y`$ of the fixed source, and any $`w`$ satisfying $`w^{rs}=y`$. Choose any $`t`$ sites $`j`$ in the width-$`m`$ word for which the minimum of $`\min(j,m-1-j)/(r+s)`$ tends to infinity. This includes sites anywhere in the middle half of the word. The upper limit of the information in the **pair** $`(U(w^r),U(w^s))`$ about those marked bits is at most $`C(2tH)^3`$. Here $`U`$ denotes the fair binary polynomial. This condition on the distance to the ends allows the neighborhoods in the following proof to fit.

Use moves $`+r,-r,+s,-s`$ in the integer index. Pass to a subsequence so that each pair of marks stays a bounded number of moves apart or tends to infinite distance in these moves. In each bounded cluster the offsets $`ra+sb`$ have fixed coordinate pairs $`(a,b)`$ after passing to a further subsequence. Around its representative take all sites $`j+ra+sb`$ with $`|a|,|b|\le R`$, where $`R\to\infty`$ slowly. The squares lie wholly within the word, do not overlap, and have distinct sites since $`2R<\min(r,s)`$. On each square first give the native row and column observations at $`\alpha`$. The powers at $`w^r`$ multiply by $`y`$ when the index advances by $`s`$, and those at $`w^s`$ multiply by $`y`$ when it advances by $`r`$. Reduction of the native observations thus supplies each square's contribution to the two prime readings. Supplying also the independent complement gives a more informative observation. Subadditivity over the independent squares and $`\sum_i t_i^3\le t^3`$ give the assertion. No lower bound on the order of $`w`$ is needed for this upper information estimate.

## Counts of prescribed patterns in a typical fiber

Choose an endpoint by sampling a fair word. Conditional on that endpoint, all words in its fiber have equal probability, so the posterior of a marked pattern is exactly its fraction of the fiber. If for any one of the $`2^t`$ patterns that fraction falls outside $`(1\pm\eta)2^{-t}`$, the relative entropy from the uniform distribution is at least $`c\eta^2 2^{-t}`$, for $`0<\eta\le1`$. Indeed log-sum on that pattern and its complement gives the binary relative entropy. Its second derivative in the event probability $`z`$ is $`1/[z(1-z)]`$, at least $`1/(2\cdot2^{-t})`$ along the segment from $`2^{-t}`$ to either threshold. Convexity handles larger deviations. A missing pattern gives the same conclusion at $`\eta=1`$ by evaluating at zero.

The probability of any such failure is consequently at most $`C\eta^{-2}2^t(tH)^3`$ in the upper limit, for either the single reading or the pair under their respective interior conditions. For the single observation at bounded contracting dimension the stronger bound is $`C_b\eta^{-2}2^t e^{-c_b/(tH)}`$. For example, if arbitrarily small Salem numbers in log measure exist, then for each such source and every sufficiently large reducing prime, all the $`2^t`$ patterns on any prescribed $`t\le c/\sqrt H`$ sites in the middle half occur with relative error at most $`1/2`$, except on endpoint mass $`O(e^{-c'/\sqrt H})`$. The constants are absolute after choosing $`c`$ small. Without a bound on contracting dimension, the cubic estimate gives vanishing exceptional mass when $`t\le(3-\epsilon)\log_2(1/H)`$ for fixed $`\epsilon>0`$ as $`H\to0`$. The source is fixed before the prime limit. The pattern positions may vary with the prime, and the simultaneous conclusion concerns all assignments on those positions.
