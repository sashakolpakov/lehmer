# How the masks of actual collisions distribute modulo a binary polynomial

Let $`U,V`$ be independent fair binary words on $`1,x,\ldots,x^{n-1}`$ at $`x\ne0`$ in an odd prime field, and put $`J_0=\Pr(U(x)=V(x))=1/K_2(x)`$. Let $`I=U\mathbin{\oplus}V`$ be the polynomial over $`\mathbb F_2`$ recording their differing positions. Conditional on a collision, $`I`$ is a mask with an odd number of distinct subset sums. Indeed there is a zero reading with signs on its selected positions, so reflection about half its total has a fixed point in its subset-sum support. Conversely every mask with odd support size occurs in some collision. We measure masks with the conditional collision law, which counts each pair of input words with equal weight. [Parity and signed readings](which-unbalanced-binary-collisions-lift-at-the-square-root-threshold.md#reading-the-common-factor-from-the-parity-of-subset-sum-counts)

Suppose a signed polynomial $`F\in\{-1,0,1\}[T]`$ of width $`m\le n`$, with $`s\ge2`$ nonzero coefficients, satisfies $`F(x)=0`$. Remove any initial zero coefficients first. For any monic $`G\in\mathbb F_2[T]`$ with $`G(0)=1`$, put

```math
 R=\mathbb F_2[T]/(G),\qquad
 r=\deg\big(G/\gcd(G,\overline F)\big),\qquad N=n-m+1,\qquad
 \eta=\frac{-\ln(1-4^{1-s})}{s(s-1)+1}.
```

The bar denotes coefficient reduction modulo two. If $`r\ge1`$, every residue $`h\in R`$ satisfies the all-prime estimate

```math
 \Pr(I\equiv h\bmod G\mid U(x)=V(x))
       \le 2^{-r}\big(1+e^{-\eta\lfloor N/r\rfloor}\big)^r .             \tag{1}
```

With $`G\nmid\overline F`$, there is also a simpler lower bound on the fraction of collisions with masks outside the proposed code of multiples of $`G`$,

```math
 \Pr(G\nmid I\mid U(x)=V(x))\ge \tfrac12(1-e^{-\eta N/2}).              \tag{2}
```

Thus a single signed witness of bounded weight outside a proposed code forces a positive fraction of the actual collisions outside it when $`N`$ grows. Since the unconditioned $`I`$ is uniform on $`2^n`$ masks, (2) gives at least $`2^{n-1}(1-e^{-\eta N/2})/K_2(x)`$ distinct such odd-support masks. The proof applies equally to a fixed nonzero algebraic source with equality in characteristic zero.

## Deleting two words without changing the signed endpoint measure

For a binary linear functional $`\lambda`$ on $`R`$, set $`\lambda_i=\lambda(T^i\bmod G)`$. Give each binary word $`u`$ the sign $`(-1)^{\sum_i\lambda_i u_i}`$. If $`\mu_\lambda(y)`$ is the signed mass at endpoint $`y`$, independence gives

```math
 J_\lambda=\mathbb E[(-1)^{\lambda(I)}{\bf1}_{U(x)=V(x)}]
            =\sum_y |\mu_\lambda(y)|^2\ge0 .
```

The ratio $`J_\lambda/J_0`$ is the corresponding Fourier coefficient of the conditional mask law. For each $`0\le j<N`$ on which $`\lambda(T^j\overline F)=1`$, consider the two opposite bit assignments on the support of $`T^jF`$ whose difference is $`T^jF`$. They have equal endpoints and opposite signs. Removing both assignments from the local signed word measure leaves that measure unchanged. Among the shifts with nonzero syndrome one can select at least their number divided by $`s(s-1)+1`$ with disjoint supports. Indeed the possible offsets of intersecting shifts lie in the difference set of the $`s`$ occupied positions. Perform the deletion independently on this disjoint collection.

After all deletions the squared signed endpoint mass $`J_\lambda`$ is at most the squared unsigned endpoint mass of the surviving words, with the original unnormalized word weights. This follows by the triangle inequality *at each endpoint*. For each deletion, the squared unsigned endpoint mass falls by at least the proportion $`4^{1-s}`$. To check this, let $`L_0`$ be the collision mass of all remaining positions outside that block, including prior deletions. Their difference law is an autocorrelation, maximized at zero by Cauchy–Schwarz. The current collision mass is at most $`L_0`$ by averaging over the unrestricted block. The four ordered pairs in which both block assignments are among the two deleted ones all match on their block. Removing them costs at least $`4^{1-s}L_0`$, since the block still had its original uniform weights and was disjoint from all prior deletions. Iterating proves

```math
 \frac{J_\lambda}{J_0}\le
    \exp\big(-\eta\,|\{0\le j\lt N:\lambda(T^j\overline F)=1\}|\big).        \tag{3}
```

If $`G\nmid\overline F`$, every $`T^j\overline F`$ is nonzero in $`R`$, since $`T`$ is invertible. Averaging over $`\lambda`$ gives a functional with at least $`N/2`$ odd syndromes. For that functional the probability of an odd answer is $`(1-J_\lambda/J_0)/2`$, proving (2).

## Summing the bounds over all binary characters

The ideal $`H_F=(\overline F)`$ in $`R`$ has dimension $`r`$. Each consecutive list of $`r`$ shifts of $`\overline F`$ is a basis of that ideal. Indeed its annihilator polynomial is $`G/\gcd(G,\overline F)`$, and multiplication by $`T`$ is invertible. When $`\lambda`$ ranges uniformly over the dual, the evaluations on any one of these blocks have the law of $`r`$ independent fair bits. No independence between different blocks is needed.

Take $`b=\lfloor N/r\rfloor`$ blocks, dropping the remaining syndromes. For $`b\ge1`$, Hölder's inequality with all exponents equal to $`b`$ and (3) imply

```math
 \mathbb E_\lambda[J_\lambda/J_0]
    \le \prod_{j=1}^b \big(\mathbb E_\lambda e^{-\eta b W_j}\big)^{1/b}
    =2^{-r}(1+e^{-\eta b})^r,
```

where $`W_j`$ is the number of ones in block $`j`$. Fourier inversion and $`J_\lambda\ge0`$ give (1). If $`b=0`$, (1) is the bound by one.

If all occurring residues $`I\bmod G`$ belong to $`H_F`$, the conditional Fourier transform can instead be taken on $`H_F`$ itself. Its trivial coefficient is one and the others are nonnegative. Subtracting that coefficient before inversion gives the relative estimate

```math
 \max_{h\in H_F}
 \left|2^r\Pr(I\equiv h\bmod G\mid U(x)=V(x))-1\right|
       \le (1+e^{-\eta\lfloor N/r\rfloor})^r-1 .                        \tag{4}
```

For a fixed witness, the error tends to zero uniformly when $`r=o(n/\ln(2n))`$. The comparison counts the whole attainable set of residues when this condition holds and all masks are in $`H_F`$.

## A test using an integral relation of arbitrary coefficients

Suppose $`Q(x)=0`$ for an integer polynomial of degree $`m-1<n`$, and $`G\nmid\overline Q`$. Put $`B=\max_{|z|=1}|Q(z)|`$ and $`N=n-m+1`$. Even when $`Q`$ is not a difference of two binary words one has

```math
 \Pr(G\nmid I\mid U(x)=V(x))\ge
   \tfrac12\left(1-K_2(x)e^{-\pi^2N/(8B^2)}\right).                    \tag{5}
```

To prove it, choose $`\lambda`$ with $`\lambda(T^j\overline Q)=1`$ on at least $`N/2`$ of the shifts, as before. Orthogonality gives $`J_\lambda`$ as the uniform mean over $`a\in\mathbb F_p`$ of $`\prod_{i<n}\cos^2(\pi (a x^i/p+\lambda_i/2))`$, using any integer lifts of the residues in the phase. Write $`y_i\in[-1/2,1/2]`$ for the centered representatives of these phases modulo one. The sum $`\sum_k Q_k y_{i+k}`$ is a half integer of absolute value at least $`1/2`$ on each odd syndrome because $`x^iQ(x)=0`$. Extend the vector $`y`$ by zeros. The squared norm of its convolution with the reversed coefficient vector of $`Q`$ is at most $`B^2\sum_i y_i^2`$ by Parseval on the unit circle. Consequently $`\sum_i y_i^2\ge N/(8B^2)`$. The inequality $`\cos^2(\pi y)\le e^{-\pi^2 y^2}`$ on the centered interval now proves (5). For algebraic sources the identical argument averages over the characters of the additive group generated by their powers.

## The stable code at a fixed reciprocal source

Let $`P`$ be a monic irreducible unit polynomial with $`M(P)<2`$, let $`\alpha`$ be a root and consider native equality at $`\alpha`$. Every mask of a collision is a multiple of $`\overline P`$. Indeed the signed difference polynomial vanishes at $`\alpha`$ and its reduction is the mask. At all sufficiently large primes for which $`P(x)=0\bmod p`$, *all* binary collisions through $`n=\lfloor\log_2p\rfloor`$ have exactly that native interpretation. A nonzero signed evaluation would have nonzero integer norm of magnitude at most $`n^{\deg P}M(P)^n<p`$. This holds for all masks, including masks selected from the observed data. Thus slow growth alone cannot force escape from a source's own code, even with the entire collection of masks available.

There is a possibly smaller code that the masks span. Let $`D`$ be the monic gcd over $`\mathbb F_2`$ of the reductions of all nonzero native signed returns of all widths. The returns exist because the number of distinct native endpoints is at most $`(C_\alpha n)^{\deg P}M(P)^n<2^n`$ for large $`n`$, by the usual bounding boxes in the conjugate embeddings. Their gcd has constant one by removing initial monomials. For every sufficiently large $`n`$, the linear span of the actual masks of width $`n`$ consists of **all** multiples of $`D`$ of degree below $`n`$. To see this, choose a fixed finite family of returns $`F_i`$ whose reductions have gcd $`D`$. A Bézout combination of these reductions expresses $`D`$ by shifts that fit in a fixed width. All shifts $`T^jD`$ up to any fixed initial $`j`$ therefore belong to the span for sufficiently large $`n`$. For a chosen row let $`\overline F_i=D A`$, with $`A`$ monic of degree $`a`$. Once the shifts of $`D`$ through $`a-1`$ are present, $`T^{j-a}\overline F_i`$ expresses $`T^jD`$ modulo preceding shifts for each $`j\ge a`$ with $`j+\deg D<n`$. That shifted return fits in the window. This proves the assertion, including $`a=0`$. [Native support bound](../../solved-conjectures/research/lehmer-mahler-measure/the-scaled-punctured-spectrum-in-the-small-measure-limit.md)

The relative estimate (4) also extends to this general stable ideal with $`r=\deg(G/\gcd(G,D))`$. Choose finitely many signed rows $`F_i`$ generating the gcd, all of width at most $`m`$ and weight at most $`s`$. One can represent $`D`$ by a sum of their shifts fitting in width $`M=2m-1`$. For this, write $`\overline F_i=D A_i`$. The $`A_i`$ have gcd one. If one of them is one the assertion is immediate. Otherwise reduce all the multipliers of any Bézout representation of one, apart from the multiplier of $`A_1`$, modulo $`A_1`$. The remaining difference from one is divisible by $`A_1`$. The new nonfirst multipliers have degrees below $`\deg A_1`$, and all terms, after multiplying back by $`D`$, have degree at most $`2m-2`$. The compensating multiple of $`\overline F_1`$ lies in the same width.

If $`\lambda(T^jD)=1`$, the representation supplies some actual signed switch detected by $`\lambda`$ inside the interval of $`M`$ positions starting at $`j`$. Among $`w`$ detected indices in $`0\le j\le n-M`$, one can select at least $`w/M`$ disjoint intervals by taking the first and skipping all starts within its interval. Each deletion on the chosen switch costs at least the proportion $`4^{1-s}`$ in the unsigned collision mass. Thus (3) holds for evaluations on the shifted $`D`$, with $`N=n-M+1`$ and $`\eta=-\ln(1-4^{1-s})/M`$. The block argument gives (4) with these parameters because every occurring residue belongs to $`(D)`$. In particular the relative error tends to zero simultaneously for every $`G`$ satisfying $`r=o(n/\ln(2n))`$ at each fixed source. With $`G`$ fixed the convergence is exponential. The switch and upper bound (1) also apply to any finite collection of signed returns at any single modular mark, using their gcd in place of $`D`$, without assuming that their ideal contains every collision mask.

For Lehmer's number the minimal polynomial is

```math
 P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1 .
```

The row $`F=P`$ is itself a signed return, so $`D=\overline P`$ and (4) holds for every $`G`$ with $`r=\deg(G/\gcd(G,\overline P))\ge1`$, even with $`r=o(n/\ln(2n))`$. When $`r=0`$ every mask has zero residue. All these assertions transfer to its finite-field reductions. The possible prefix lengths with odd support cardinality are also determined exactly. Modulo two the polynomial factors as $`(1+T+T^2+T^3+T^5)(1+T^2+T^3+T^4+T^5)`$. Each factor has roots of order $`31`$. This follows either by binary division into $`T^{31}-1`$, which has no common root with $`T-1`$ on these factors, or from their irreducibility and the primality of $`31`$. Thus $`\overline P\mid 1+\cdots+T^{m-1}`$ forces $`31\mid m`$. Conversely the signed polynomial of length $`31`$ with plus positions $`0,1,2,3,15,27,28,29,30`$ and minus elsewhere is divisible by $`P`$ over the integers. Its quotient, with coefficients in ascending order, is

```math
 (1,0,1,1,-1,2,0,1,1,0,1,0,1,1,0,2,-1,1,1,0,1).
```

Concatenation gives a signed zero reading at every multiple of $`31`$. Hence at every sufficiently large prime with a reduction, the odd-support prefix lengths in the original window are exactly the positive multiples of $`31`$. A degree-thirty Littlewood multiple of $`P`$ was already recorded by Jankauskas. [Jankauskas, *Heights of Polynomials*, section 5.7.1](https://talpykla.elaba.lt/elaba-fedora/objects/elaba%3A1917005/datastreams/MAIN/content#page=75)

The distribution theorem detects incompatible codes and describes the law inside the compatible one. A uniform lower bound on the rate $`n^{-1}\ln K_2(x)`$ for the original high-order multipliers remains open.
