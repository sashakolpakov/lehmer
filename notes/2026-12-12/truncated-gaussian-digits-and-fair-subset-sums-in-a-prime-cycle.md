# Truncated Gaussian digits and fair subset sums in a prime cycle

Let $`p`$ be an odd prime, $`x\ne0`$ in $`\mathbb F_p`$, $`n=\lceil\log_2p\rceil`$ and $`Q=\ln p`$. Write $`X_t=\sum_{i<t} B_i x^i`$ for independent uniform bits indexed from zero, $`h_t=H(X_t)`$ for Shannon entropy in nats, and $`\Delta_t=H(X_t-X_t')-h_t`$ for an independent copy. Let $`L_t`$ be the kernel of evaluation of integer coefficient vectors of length $`t`$ at $`x`$ modulo $`p`$.

Suppose $`e^w L_t^*`$ is weakly stable, meaning all its positive-rank sublattices have covolume at least one in their spans. Suppose $`w\ge0`$, $`f\to\infty`$ and $`t=O(nf^K)`$ for a fixed $`K>0`$. There is a positive integer $`j`$ satisfying

```math
 j\le\frac{w+\ln\ln f+O_K(1)}{\ln2},\qquad
 Q-o(Q)\le \min\{j h_t,\ h_t+4(j-1)\Delta_t\}.
 \tag{1}
```

The error in the lower bound can be made $`O_K(n/f)`$ by adjusting the absolute constants for the given $`K`$. For example, a cutoff $`w=\frac12\ln\ln f+O(1)`$ in the congruence-lattice filtration gives $`h_t\ge(2\ln2/3-o(1))Q/\ln\ln f`$ whenever its low space is the whole lattice. The reduction in the number of planes matters at widths near $`nf`$, where previous bounds used order $`\ln f`$ planes. [Earlier digit-cube estimate](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#a-bound-on-every-individual-point-probability)

## A digit law with fair binary marginals

Use the Gaussian convention $`e^{-\pi y^2/s^2}`$. Fix a sufficiently large $`C_K`$, set $`s=e^w\sqrt{C_K\ln f}`$, and take $`B=2^j`$ to be the smallest power of two at least $`s\sqrt{C_K\ln f}`$. Put $`c=(B-1)/2`$. Make the $`t`$ integer digits independent, each with probabilities proportional to $`e^{-\pi(k-c)^2/s^2}`$.

By Poisson summation the one-coordinate normalizing constant is at least $`s(1-2e^{-\pi s^2})`$. Indeed $`c`$ is a half-integer, so the dual sum is an alternating theta series. In any coset of $`L_t`$, Poisson summation and the triangle inequality bound the unnormalized mass by $`s^t p^{-1}\sum_{v\in L_t^*}e^{-\pi s^2\|v\|^2}`$. Applying the Gaussian mass estimate to $`e^w L_t^*`$ bounds each end probability by

```math
 \frac1p(1-2e^{-\pi s^2})^{-t}
 \left(1-\exp\!\left[-\frac{s^2e^{-2w}}{2e}\right]\right)^{-t}.
```

The logarithm of the factor after $`p^{-1}`$ is $`O(t f^{-K-2})`$ for sufficiently large $`C_K`$. [Letwin, Reis and Rothvoss, Corollary 4.4 and equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

Now condition each digit to lie between $`0`$ and $`B-1`$, inclusive. The chance of escaping this interval in one coordinate is $`O(e^{-\pi B^2/(8s^2)})`$. To see this, bound the Gaussian tail beyond distance $`B/2`$ by $`e^{-\pi B^2/(8s^2)}`$ times the entire sum of the Gaussian of width $`\sqrt2 s`$, then divide by the preceding normalizing constant. By independence the cost of conditioning all coordinates is at most $`\exp[O(t f^{-K-2})]`$, on increasing $`C_K`$ if necessary. Thus the sum $`S`$ with the truncated digits still has entropy at least $`Q-O_K(n/f)`$.

Reflection $`k\mapsto B-1-k`$ preserves the truncated law and complements each of its $`j`$ binary digits. Therefore each fixed bit is exactly fair. In any one plane the bits at the different positions are independent, because coordinatewise conditioning preserves the product of the digit laws. Write $`S=\sum_{i=0}^{j-1}2^i U_i`$. Every $`U_i`$ has the law of $`X_t`$, so $`H(S)\le jh_t`$. Counting the possible powers of two in the choice of $`B`$ gives the bound on $`j`$ in (1).

## Entropy with dependent bit planes

The following inequality applies to any coupling of the $`U_i`$ with this common marginal. Take $`j\ge2`$ and introduce independent $`Y_1,\ldots,Y_{j-1}`$ with the same law, independent of all the $`U_i`$. Define

```math
 V_0=U_0+2Y_1,\qquad
 V_i=U_i-Y_i+2Y_{i+1}\quad (1\le i\le j-2),\qquad
 V_{j-1}=U_{j-1}-Y_{j-1}.
```

The $`Y_i`$ cancel in the weighted sum. Given all the $`U_i`$, the $`V_i`$ recover the $`Y_i`$ starting from the last coordinate. It follows that
$`H(S)+(j-1)h_t\le H(V_0,\ldots,V_{j-1})\le\sum_i H(V_i)`$.

For independent copies $`X,Y,Z`$ of $`X_t`$, the pair $`(X+Y+Z,Y-Z)`$ determines $`X+2Y`$ and retains at least $`h_t`$ conditional entropy given that sum, by conditioning further on $`X,Y`$. The word law is symmetric up to translation. Adding an independent summand has decreasing entropy gain under further independent convolution. These facts give $`H(X+Y+Z)\le h_t+2\Delta_t`$, hence $`H(X+2Y)\le h_t+3\Delta_t`$. In each interior $`V_i`$ the further subtraction of an independent copy adds at most $`\Delta_t`$. The two end entropies are at most $`h_t+3\Delta_t`$ and $`h_t+\Delta_t`$. Summing proves (1), with $`j=1`$ immediate. Finally the same independent-noise argument applied to $`(X+x^tZ,Y+x^tZ)`$ gives $`\Delta_t\le2(h_{2t}-h_t)`$. [Independent-word entropy comparisons](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#a-test-using-larger-digits)

## Consequences for ordinary words

At all sufficiently large primes, for every $`x`$ of order greater than $`2n^2`$, (1) supplies the whole-lattice alternative needed for independent alphabets on consecutive rows of lengths $`n,2n,\ldots,rn`$. The resulting width range and the rate in each row are given in the linked proof. [Independent alphabets at every prime](independent-ordinary-rows-at-every-prime-from-collisions-on-their-unions.md)

Summing the second bound in (1) over doublings also gives a lower bound for the entropy and the number of independent choices at the longer width of order $`nf`$. [Entropy at the longer width](how-much-fair-entropy-accumulates-in-the-doublings-before-the-mahler-width.md)

For comparison, one can obtain an upper bound on the worst time to approach full log support directly from the existing Fourier estimate. Set $`f=(\ln n/\ln\ln n)^3`$, or $`f=1/L(n)`$ if the minimum positive log Mahler measure $`L(n)`$ for units of degree at most $`n`$ tends to zero. At every such prime and multiplier there exists a width $`t=O(nf)`$ with $`e L_t^*`$ weakly stable. Indeed use cutoff $`w=1`$ in the filtration. If the low space is still proper at $`m=\lceil Cnf\rceil`$, an equal positive pair occurs at a width $`t'=m-O(Q)`$. The masked projection estimate for the full word there bounds its negative log collision probability below by $`t'I(H)-O(Q)`$ for a marked nontorsion unit of degree at most $`Q<n`$, or by $`t'\ln2-O(Q)`$ when no signed return projects to zero. In the former case $`I(H)\gg1/f`$ uniformly by the degree lower bound or the definition of $`L(n)`$. Both alternatives exceed $`Q`$ for $`C`$ sufficiently large, whereas the collision probability is at least $`1/p`$. [Filtration, projected collision bound and degree estimate](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#a-long-prefix-at-one-prime)

At that width the Fourier estimate for $`k`$ consecutive ordinary blocks yields $`p\|\mu_{kt}\|_\infty\le(1-e^{-c_0 k})^{-t}`$ for an absolute $`c_0>0`$, where $`\mu_m`$ is the fair word law. Consequently at some $`m=O(nf\ln f)`$ every individual point has mass at most $`p^{-1+o(1)}`$ and the ordinary support has size $`p^{1-o(1)}`$. For instance take $`k=\lceil 3\ln f/c_0\rceil`$. This uses the Fourier estimate at a less stringent precision than full pointwise mixing. The extra positions beyond $`n`$ still grow with $`p`$. [Fourier block estimate and its pointwise mixing consequence](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md)

This last estimate also yields a fixed power of $`p`$ from independent choices in prescribed rows, uniformly in the prime and multiplier. Fix $`0<\theta<1/4`$ and take $`r=\lceil\sqrt{C_\theta f\ln f}\rceil`$ with a sufficiently large constant. The rows of lengths $`n,2n,\ldots,rn`$ have alphabets with injective addition and product at least $`p^\theta`$. They can be chosen with $`\ln|B_j|\ge\theta Qjn/W`$ for all $`j`$, where $`W=nr(r+1)/2`$.

Indeed let $`m=O(nf\ln f)`$ be the width just obtained, so $`h_m\ge Q-o(Q)`$. For every union $`U`$ of the rows, the Shannon translate-cover inequality and the fair-bit entropy comparison give collision entropy at least $`|U|h_m/[2(m+W-1)]`$. Choose $`C_\theta`$ so that $`W/[4(m+W)]`$ exceeds $`\theta`$ by a fixed positive margin. Sampling independent fair words for $`\lceil\exp(\theta Qjn/W)\rceil`$ labels in each row then gives an injective tuple map with positive probability. For a nonempty set of changed rows the collision bound pays for every ordered pair of labels with an excess exponent at least a constant times $`Q|U|/W`$. The sum of the expected witness counts is bounded by $`\prod_{j\ge1}(1+4e^{-c Qjn/W})-1=o(1)`$, since $`Qn/W\to\infty`$. The same proof covers any prescribed partition of these sites with the indicated cardinalities. The number of sites for this fixed power of $`p`$ still exceeds the original width by a factor of order $`f\ln f`$. [Mask and Cartesian counting arguments](independent-ordinary-rows-at-every-prime-from-collisions-on-their-unions.md)
