# How much binary growth survives a random mask at a positive real conjugate

Let $`b=e^h>1`$ and retain each of the ordinary sites $`0,\ldots,n-1`$ independently with probability $`q`$. For the resulting mask $`J`$ put $`S_J=\{\sum_{i\in U}b^i:U\subseteq J\}`$. Let $`P_J`$ be the largest number of points in $`S_J`$ at pairwise distances greater than one. Always $`\ln P_J\le nh+O_h(1)`$. As $`h\downarrow0`$, uniformly for $`0<q\le1-\epsilon`$ and $`q/h\to\infty`$, almost every mask for each fixed pair of parameters satisfies

```math
  \liminf_{n\to\infty}\frac{\ln P_J}{n}
  \ \ge\ h\left[1-\exp\left\{-(1-o(1))
          \frac{-\ln(1-q)}h\ln\frac qh\right\}\right].                 \tag{1}
```

In particular the mask may retain $`q=h f`$ of the sites with $`f\to\infty`$ arbitrarily slowly. In that regime with $`q\to0`$ the relative loss is at most $`\exp(-(1-o(1))f\ln f)`$. For fixed positive $`q<1`$ it is at most $`\exp(-( |\ln(1-q)|-o(1))\ln(1/h)/h)`$. The little-oh terms concern the parameters after the limit in width. A finite-width bound appears below. The construction selects sums in each of several successive intervals whose readings remain distinct after *every* choice on earlier intervals.

For a Salem number $`b<2`$, the full native support rate is $`h`$. The masked native support rate exists and satisfies the same upper and lower bounds as the real packing rate. At the original width $`n=\lceil\log_2p\rceil`$, all minor and full supports agree with their native versions at each sufficiently large prime reduction of this fixed source. In particular a proof that random deletion costs even $`h\exp(-C/h)`$ of the exponential growth rate at a fixed $`q\in(0,1)`$, uniformly at small-rate Salem reductions for some fixed $`C`$, would exclude Salem numbers tending to one. The remaining arithmetic question is whether such a uniform loss can hold. [Earlier deterministic half-mask readings](../2026-12-09/reading-the-logarithmic-measure-from-subset-sums-on-half-the-sites.md)

## A deterministic bound from the preceding retained positions

Fix a block size $`m\ge1`$ and a positive integer $`k`$. Set $`s=hm`$, $`A=\lceil e^{s(k+1)}\rceil`$ and partition the integer sites into blocks $`B_j=[jm,(j+1)m)`$. Work with the first $`B=\lfloor n/m\rfloor`$ whole nonnegative blocks. Extend the mask to negative indices in any way. Call block $`j`$ deficient when the preceding $`k`$ blocks together contain fewer than $`A`$ retained sites. Let $`D_j`$ indicate this event and set

```math
       V_j=\sum_{i<jm}1_J(i)b^{i-jm},\qquad
       L_j=\ln(1+e^{sk}+V_j).
```

The sum for $`V_j`$ includes the chosen negative extension and converges. If $`B\ge1`$, then

```math
       \ln P_J\ \ge\ sB-s\sum_{j=0}^{B-1}D_j-L_0
                         -\sum_{j=1}^{B-1}D_{j-1}L_j.                 \tag{2}
```

To prove this, take a maximal consecutive run of nondeficient blocks starting at $`u`$ and of length $`t`$. Normalize the powers in this run by $`b^{um}`$. In the first $`k`$ blocks each added weight is at most $`e^{sk}`$. If a finite set of real sums has span $`R`$ and all its consecutive gaps are at most $`g`$, adjoining a positive weight $`w`$ gives consecutive gaps at most $`\max(g,w-R)`$. The two translated hulls give this directly when disjoint. When they overlap a consecutive gap of their union lies in one of the hulls, since the hull endpoints themselves belong to the union. Thus the initial mesh is at most $`e^{sk}`$, including when the initial set is the singleton zero with mesh zero.

For every block $`j\ge u+k`$ of the run, retained sites in the preceding $`k`$ blocks have total unnormalized weight at least $`A b^{(j-k)m}\ge b^{(j+1)m}`$. They all belong to the same run. Adding sites in block $`j`$ therefore preserves the mesh bound. For $`t>k`$, the complete run has normalized span at least $`e^{st}`$, by applying the same count at its last block, even if that block itself is empty.

In the ordered sums of this run, select zero and then repeatedly select the first point more than $`1+V_u`$ above the preceding choice. The gap between choices is at most $`1+V_u+e^{sk}`$ and the unused terminal span at most $`1+V_u`$. This produces at least $`e^{st-L_u}`$ choices if $`t>k`$. If $`t\le k`$ the same lower bound follows from the single zero choice. Use these run alphabets independently and set bits in deficient blocks to zero. At the last differing run the difference exceeds $`b^{um}(1+V_u)`$ in absolute value. All earlier choices together have span at most $`b^{um}V_u`$. The resulting distinct full sums have distances greater than one. Summing the logarithms over runs and charging each new run to the preceding deficient block proves (2).

## Independent masks and the cutoff for local coverage

Extend the independent mask to all integers. Write $`\delta=\Pr\{\operatorname{Bin}(km,q)< A\}`$ and $`L=\ln(1+e^{sk}+q/(b-1))`$. A deficient block is a decreasing event in the mask and $`L_j`$ is increasing. Independence gives $`\mathbb E[D_{j-1}L_j]\le\delta\,\mathbb E L_j\le\delta L`$. The first inequality is the product-measure correlation inequality, first on finitely many coordinates and then by monotone convergence. The second follows by Jensen and $`\mathbb E V_j=q/(b-1)`$. In particular,

```math
       \mathbb E\ln P_J\ge nh-(s+L)\left(1+\frac nm\delta\right).       \tag{3}
```

The inequality is automatic for $`n<m`$. Changing one bit of the mask multiplies $`P_J`$ by at most two, since a separated family in a union of two translates can be split between those translates. Bounded differences give a lower-tail probability at most $`\exp(-2v^2/(n\ln^22))`$ for a deficit $`v`$ below the right side of (3). Borel–Cantelli gives an almost-sure lower rate of $`h-(s+L)\delta/m`$. The same limiting lower bound holds with probability tending to one for a uniform mask of exactly $`\lfloor qn\rfloor`$ sites at each fixed $`q`$, by conditioning this exponential tail on a binomial atom of order $`n^{-1/2}`$.

For (1) take $`m=\lceil1/h\rceil`$, $`f=qm`$ and $`k=\lceil\ln(f)/s\rceil`$. Then $`A=O(f)`$, $`L=O(1+\ln f)`$ and $`k\sim\ln f`$. The all-zero event bounds $`\delta`$ from below by $`(1-q)^{km}`$. For the upper bound, factor this term from the binomial tail. Its term of index $`1\le j<A`$ is at most $`(e kf/((1-q)j))^j`$. For large $`f`$ this bound increases on $`1\le j<A`$, so summing gives

```math
          \ln\delta=km\ln(1-q)+O_\epsilon(f\ln(2k)).                   \tag{4}
```

Because $`-km\ln(1-q)\ge kf`$, the error is lower order even when $`q\to0`$. We have $`km=(1+o(1))\ln(q/h)/h`$ and $`(s+L)/(mh)=O(1+\ln f)`$. Substituting into (3) gives (1). Equation (4) identifies the leading cost of a deficient block; it supplies an upper bound for the growth lost by deletion. A matching lower bound on the growth loss would require information on sums across deficient blocks.

## Returning to the ordinary prime support

For a fixed Salem number $`b\in(1,2)`$ and two distinct native sums, let $`D(b)`$ be their nonzero difference. The norm of this algebraic integer is a nonzero integer. The reading at $`b^{-1}`$ is bounded by $`(1-b^{-1})^{-1}`$, and at each of the other $`d-2`$ conjugates it is bounded by $`n`$. Thus distinct native endpoints in the real line have separation at least $`(1-b^{-1})n^{-(d-2)}`$. A maximal family separated by more than one covers all endpoints by unit-radius intervals, each containing $`O_b(1+n^{d-2})`$ endpoints. Hence $`\ln |S_J|-\ln P_J=O_b(\ln(2n))`$ for every mask. The limit of $`n^{-1}\ln|S_J|`$ exists almost surely by the subadditive ergodic theorem, since concatenating masked blocks multiplies their support sizes at most. The full word has consecutive real gaps at most one: before adding $`b^i`$ the span is $`(b^i-1)/(b-1)\ge b^i-1`$. Its real span and the separation estimate give the full rate $`h`$.

For a scalar reduction $`b\mapsto x\bmod p`$, a nonzero native ternary difference has absolute norm at most $`n^d b^{n-1}`$. This is less than $`p`$ at $`n=\lceil\log_2p\rceil`$ once $`p`$ is sufficiently large for the fixed $`b<2`$. Thus no two distinct native words with different native sums can gain an equality after reduction, for any mask. The construction and the probabilistic bounds apply to the number of distinct ordinary binary sums at the prime. [Full native and prime supports below the square-root threshold](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)

## A conjugate of arbitrary argument

Let $`z=e^{h+i\theta}`$. For every argument, the binary sums at the retained powers of $`z`$ contain a subset with mutual complex distances greater than one and almost-sure lower logarithmic rate

```math
       h\left[1-\exp\left\{-\left(\frac12-o(1)\right)
                \frac{-\ln(1-q)}h\ln\frac qh\right\}\right] .        \tag{5}
```

Use the same parameter regime and the same $`m,k,s`$. Project onto a line at angle $`\phi`$. Complementing the bit at each retained negative projection translates the projected set to the binary sums of the nonnegative numbers $`e^{hi}|\cos(i\theta-\phi)|`$. Write $`c_j=\max_{i\in B_j}|\cos(i\theta-\phi)|`$. For almost every $`\phi`$ these numbers are all positive. Pick $`t\in B_j`$ attaining the maximum. Write $`N=km`$, $`\eta=k^{-1/2}`$ and $`\omega=\operatorname{dist}(\theta,\pi\mathbb Z)`$. At least $`K=\lfloor N/2\rfloor`$ of the preceding sites have absolute cosine at least $`\eta c_j`$ once $`k`$ is large. To prove this when $`|\sin\theta|\ge2\eta c_j`$, pair adjacent sites. Two absolute cosines below $`\eta c_j`$ on a pair contradict $`|\sin\theta|\le |\cos v|+|\cos(v+\theta)|`$.

In the other case $`\omega\le\pi\eta c_j`$. If $`N\omega\le c_j/3`$, the absolute cosine on every preceding site differs from its value at $`t`$ by at most $`(N+m)\omega\le 2c_j/3`$. This includes $`\omega=0`$. If $`N\omega>c_j/3`$, the preceding phases can be counted along an interval of length at most $`N\omega`$ with step $`\omega`$, since the absolute cosine has period $`\pi`$. There are $`O(1+N\omega)`$ intervals meeting it on which the absolute cosine is smaller than $`\eta c_j`$, each of length $`O(\eta c_j)`$. The fraction of small sites is therefore at most

```math
      C(1+N\omega)(1+\eta c_j/\omega)/N=O(\eta+1/N).
```

This proves the count in both cases, uniformly in the angle. Declare block $`j`$ deficient if it has fewer than $`A_*=\lceil e^{s(k+1)}/\eta\rceil`$ retained sites meeting this threshold in those preceding blocks. Its probability is at most $`\delta_* = \Pr\{\operatorname{Bin}(K,q)<A_*\}`$.

A nondeficient block now guarantees preceding projected span at least $`e^{s(j+1)} c_j`$, dominating every projected weight in that block. In a run of length $`t`$ starting at $`u`$, the normalized mesh remains at most $`e^{sk}`$. The greedy construction yields logarithmic packing at least $`st-L_u+\ln c_{u+t-1}`$, including short runs by the zero choice. The same $`V_u`$ bounds the span of previous projected choices. A separated projection supplies complex points separated by at least that distance.

Average in the independent mask and a uniform $`\phi`$. The charge at a run start satisfies the same correlation bound as in (3), conditional on $`\phi`$, with $`\delta_*`$ in place of $`\delta`$. Each interior run end $`j`$ is followed by a deficient block. The conditional probability of this event is at most $`\delta_*`$ at every $`\phi`$, and $`\mathbb E_\phi[-\ln c_j]\le\ln2`$ by integrating the log absolute cosine at any one site in the block. Thus an end costs at most $`\delta_*\ln2`$ in expectation, with $`\ln2`$ for the final boundary. The complex packing logarithm consequently has expectation at least $`nh-(s+L+\ln2)(1+n\delta_*/m)`$. It has the same bounded differences as the real packing. Finally $`K=(1/2-o(1))km`$, and $`A_*=O(f\sqrt{k})=o(Kq)`$. Factoring out $`(1-q)^K`$ as in (4) costs $`O_\epsilon(f\sqrt{k}\ln(2k))=o(kf)`$ in its logarithm. This proves (5).

If $`z`$ is nonreal and $`z^e`$ is real for some integer $`e\ge2`$, choose separately the sites $`0\bmod e`$ and $`1\bmod e`$. After digit complementation, their readings lie on two independent real lines with expansion $`e^{eh}`$ per step. Different choices of the two readings give different complex endpoints, so the two real exponents add. At densities with $`q/(eh)\to\infty`$, (1) bounds their combined logarithmic rate per original site from below by $`2h[1-\exp(-(1-o(1))(-\ln(1-q))\ln(q/(eh))/(eh))]`$. Here the width limit is taken at each fixed $`e,h,q`$. At any fixed algebraic unit with log Mahler measure below $`\ln2`$, the same norm bound as above transfers these distinct readings to every sufficiently large reducing prime.

The probability that the actual total previous weight is less than the current weight has a uniform equivalent, including its prefactor. Using this weighted test sharpens the real support estimate to second order in $`-\ln(1-q)/h`$. [Regularized integral and the stationary span probability](the-probability-that-earlier-retained-powers-fail-to-span-the-next-weight.md)
