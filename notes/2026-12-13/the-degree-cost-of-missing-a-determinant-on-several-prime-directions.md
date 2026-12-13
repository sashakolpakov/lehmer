# The degree cost of missing a determinant on several prime directions

Let $`Q=\ln p`$, $`k=n/Q`$, and let $`A_n(x)`$ consist of all binary sums of $`1,x,\ldots,x^{n-1}`$ in the prime field. Write $`G(v)=(\ln v)^{3/2}/\sqrt{\ln\ln v}`$ for $`v\ge e^2`$. On a density-one set of primes the following holds simultaneously for all $`k_0\le k\le Q`$, for an absolute $`k_0`$. Suppose $`x`$ has order greater than $`\sqrt p`$ and that no two nonzero $`a,b\in A_n(x)`$ satisfy $`aA_n(x)-bA_n(x)=\mathbb F_p`$. This includes every multiplier for which $`1/2`$ is missing from the four-word determinant. There exists a nontorsion algebraic unit reducing to $`x`$ with degree $`d\le2Q`$ and log Mahler measure $`H>0`$ such that, for absolute $`c,c'>0`$,

```math
   2nH+c d\,G\big(\min(n/d,1/H)\big)
                \le Q\big(1+O(e^{-c'k})\big)+O(1).                     \tag{1}
```

In particular $`d\ll Q\sqrt{\ln\ln k}/(\ln k)^{3/2}`$. If $`E_n(p)`$ counts all high-order multipliers missing the half determinant and $`k\le(\ln Q)^B`$ for fixed $`B>0`$, then

```math
   \ln(1+E_n(p))\ll_B \frac{Q}{k\ln Q}
                                 \sqrt{\frac{\ln\ln k}{\ln k}}.          \tag{2}
```

The same count bounds failures of the fixed-row conclusion above. At fixed $`k`$ the bound still permits more than $`O(\ln p)`$ exceptions. [Degree and measure estimate with the Gaussian rank term](the-degree-and-measure-budget-at-a-missing-binary-determinant.md) · [Half-determinant criterion](how-many-high-order-multipliers-must-miss-the-same-binary-determinant.md)

## Keeping early entropy and the limiting rate in each progression

Apply the degree and measure estimate to choose the label. In particular $`H\le1/k`$ on increasing $`k_0`$. As in that estimate choose a power of two $`e\le d`$ by successively squaring until a square preserves the field. Then $`\gamma=\alpha^{2e}`$ has degree $`D=d/e`$ and log measure $`2H`$. Mask the original sites by the parity of $`\lfloor i/e\rfloor`$. Each of the two masks splits into $`e`$ progressions in independent coefficient directions over $`\mathbb Q(\gamma)`$. Their lengths across the two masks equal $`\lfloor n/(2e)\rfloor`$ or $`\lceil n/(2e)\rceil`$. [Field tower and two masks](two-fixed-palindromic-binary-sums-cover-the-prime-field-by-one-determinant.md#retaining-the-exponent-on-each-side-of-a-partition)

For fair bits on $`1,\gamma,\ldots,\gamma^{j-1}`$ denote Shannon entropy in nats by $`s_j`$, with $`s_0=0`$. The increment $`s_j-s_{j-1}`$ equals the mutual information between the first bit and the whole sum, because knowing that bit leaves a scaled independent word of length $`j-1`$. Appending a new independent bit times $`\gamma^j`$ reduces this mutual information by data processing. Thus all increments are at least $`\lim_{j\to\infty}s_j/j`$. The finite Gaussian collision estimate with $`t=\lfloor k/2\rfloor`$ bounds this rate below by $`A_t(2H)`$, since Shannon entropy dominates collision entropy. With $`H\le1/k`$, the Poisson formula there gives a lower bound $`a=\max(0,2H-C e^{-c'k}/k)`$ for an absolute $`C`$. [Gaussian estimate and Poisson formula](the-degree-and-measure-budget-at-a-missing-binary-determinant.md#choosing-the-gaussian-scale) · [Entropy increments at a fixed unit](../2026-12-09/how-much-of-one-ordinary-endpoint-is-visible-at-successive-ideal-powers.md)

Set $`v=\min(n/d,1/H)`$ and $`m=\lfloor Dv/4\rfloor`$. Since $`d\le2Q`$ and $`H\le1/k`$, one has $`v\ge k/2`$. For $`k_0`$ sufficiently large $`m`$ fits inside every progression. The several-prime native entropy estimate at $`m`$ gives $`s_m\ge c_0 D G(v)`$, as $`m/D`$ lies between $`v/8`$ and $`v/4`$. For each progression of length $`l`$ this yields

```math
       s_l\ge (l-m)a+s_m\ge l a+c_1 D G(v).                            \tag{3}
```

Indeed $`ma\le2mH\le D/2`$ and $`G(v)`$ tends to infinity. The native estimate applies to every nontorsion unit, including those whose degree drops under some power. [Fair binary entropy on several prime directions](../2026-12-09/fair-binary-growth-from-several-prime-directions-at-common-precision.md) · [Alternative native bound via the largest atom](../2026-12-11/using-powers-of-a-congruence-ideal-to-bound-every-binary-atom.md)

## Uniform laws on distinct native sums

For each mask use the uniform law on its distinct native endpoints. Choose one representing binary word for each endpoint, once per polynomial and width. These laws give genuine complete words by adding independent samples on the two disjoint masks. The number of distinct endpoints of a progression is at least $`\exp(s_l)`$, and support sizes multiply across its independent coefficient directions. Thus for mask $`i`$ the negative log collision probability of the chosen law is at least

```math
            B_i=a\,|M_i|+c_1d G(v),
      \qquad B_0+B_1=na+2c_1dG(v).                                    \tag{4}
```

For these laws the dyadic reduction argument still applies. Explicitly, at dyadic scale $`X`$ sum over the catalogue of unit polynomials of degree at most $`2\ln(2X)`$ and log measure at most $`1/8`$, all $`n\le(\ln(2X))^2`$, and their two masks. Any sampled nonzero native difference has absolute norm at most $`(2n)^d e^{nH}`$. At any prime where it vanishes at a scalar root the prime divides that norm. It has at most $`d`$ scalar roots per prime, hence the total expected excess collision across scalar roots and dyadic primes for one catalogue entry is at most a power of $`\ln X`$. The catalogue has size $`\exp(O(\ln X/\ln\ln X))`$. Markov's inequality therefore excludes $`o(X/\ln X)`$ primes and bounds the excess at every retained entry by $`p^{-1+O(1/\ln Q)}`$. The chosen representatives depend only on the polynomial, width and mask, so the averaging is valid. Intersect this prime set with the one supplying the initial degree and measure estimate. [Collision transfer across the full catalogue](the-degree-and-measure-budget-at-a-missing-binary-determinant.md#transferring-all-the-mask-collision-probabilities-in-one-prime-selection)

If $`B_0+B_1\ge Q`$, both costs are at least $`Q/3`$ because the mask sizes differ by at most $`e\le 2Q`$ and $`n\ge k_0Q`$. The modular collision probabilities $`u_0,u_1`$ consequently satisfy

```math
       p u_0u_1\le p\exp(-B_0-B_1)+p^{-1/3+o(1)}.
```

The fixed-row slope estimate for arbitrary independent mask laws gives $`p u_0u_1\ge1/10`$ at a failed mark. Therefore $`B_0+B_1\le Q+O(1)`$, which also holds if the sum was smaller than $`Q`$. Substituting the lower bound for $`a`$ in (4) proves (1). [Fixed rows from arbitrary mask laws](two-fixed-palindromic-binary-sums-cover-the-prime-field-by-one-determinant.md#counting-four-fair-words-at-every-target)

For (2) use $`H\le1/k`$ and $`d\ll Q/G(k)`$ in the height-sensitive polynomial count. Its leading term in the logarithm is $`O((\ln k)d/(k\ln(2d)))`$. The degree cutoff $`C Q/G(k)`$ has logarithm comparable to $`\ln Q`$ when $`k\le(\ln Q)^B`$. The residual $`O(Q^{11/16}\sqrt{\ln(2Q)})`$ and the logarithm of the maximum number of scalar roots per label are both smaller than the right side of (2). This proves the estimate uniformly throughout the stated range. [Polynomial count with the height in the leading term](../2026-12-11/counting-polynomials-of-small-log-mahler-measure.md)

## Four fair words with a surplus of entropy

The same degree term gives a pointwise lower bound for the original fair-bit law. At any scalar reduction of a nontorsion unit in the above catalogue with $`d\le2Q`$ and $`H\le1/k`$, put $`B=B_0+B_1`$ as in (4). If $`B\ge Q+h`$ and $`h\ge C_0\sqrt Q`$ for a sufficiently large absolute $`C_0`$, then four independent fair words satisfy, at every $`y\in\mathbb F_p`$,

```math
      p\Pr(AD-BC=y)\ge 1-O\!\left(\exp[-c_2\min(h^2/Q,Q)]\right).       \tag{5}
```

This holds for all such widths, sources and surpluses on one density-one set of primes. A power-saving relative error follows for $`h\ge\epsilon Q`$ with fixed $`\epsilon>0`$. A surplus with $`h/\sqrt Q\to\infty`$ already makes the error tend to zero.

Let $`\mu_i`$ be the native fair law on mask $`i`$ and $`S_i`$ its Shannon entropy. The independent coefficient directions and (3) give $`S_i\ge B_i`$. For each $`\eta=2^{-j}`$ with $`1/\ln X\le\eta\le1/8`$ at dyadic scale $`X`$, restrict $`\mu_i`$ to endpoints with $`-\ln\mu_i(z)\ge(1-\eta)S_i`$ and normalize to a probability law $`\nu_i`$. Its retained mass $`r_i`$ satisfies $`1-r_i\le2e^{-c_3\eta^2 S_i}`$ by lower-tail concentration of the information content of a sum of independent fair bits. The event has positive probability since the mean information is $`S_i`$. Each retained atom under $`\nu_i`$ is at most $`r_i^{-1}e^{-(1-\eta)S_i}`$, an upper bound also for its collision probability. Realize these laws by choosing a representative binary word for each native endpoint. The same catalogue transfer proof applies after adjoining this finite list of cutoffs at each dyad. [Information concentration for arbitrary binary sums](../2026-12-09/concentration-and-decoding-for-two-geometrically-shifted-binary-words.md#concentration-on-a-binary-fiber)

Choose a listed $`\eta`$ between one half and one times $`\min(1/8,h/(8Q))`$. Both $`S_i\ge Q/3`$, so $`r_i\ge1-O(e^{-c_4\min(h^2/Q,Q)})\ge1/2`$ on increasing $`C_0`$. Let $`u_i'`$ denote the transferred collision probabilities of $`\nu_i`$. Since $`(1-\eta)B\ge Q+3h/4`$, multiplication of the bounds including their $`p^{-1+o(1)}`$ transfer errors gives

```math
         p u'_0 u'_1 \le 4e^{-3h/4}+p^{-1/4+o(1)}.
```

By the slope inequality the pointwise relative lower error for four independent words from the two restricted masks is at most $`5p u'_0u'_1`$. The original four-word law dominates this restriction times $`(r_0r_1)^4`$, also after reduction and applying the determinant map. This proves (5). [Slope estimate for general word laws](two-fixed-palindromic-binary-sums-cover-the-prime-field-by-one-determinant.md#counting-four-fair-words-at-every-target)
