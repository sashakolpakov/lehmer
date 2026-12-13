# Counting small-measure polynomials with a few large conjugates

For fixed $`M\ge1`$ and $`r`$, the number of monic integer polynomials of degree at most $`d`$, Mahler measure at most $`M`$, and at most $`r`$ **distinct** roots outside the unit disk is at most $`\exp(C_{M,r}\sqrt{d\ln(2d)})`$. Arbitrary multiplicities are allowed. Taking $`r=1`$ bounds the number of Salem numbers in $`(1,M]`$ through degree $`d`$. The discriminant estimate below gives the count for squarefree polynomials, and factoring restores the multiplicities. [Discriminant estimate](#a-sharper-count-from-the-discriminant-for-squarefree-polynomials) · [Restoring multiplicities](#polynomials-with-repeated-roots)

Let $`P`$ be a monic integer polynomial of degree $`d`$ and Mahler measure at most a fixed $`M\ge1`$. Multiplicities are allowed. Partition its multiset of complex roots into at most $`r`$ exceptional roots and a remaining multiset $`S`$. Suppose
```math
                     \sum_{z\in S}\max(1,|z|^d)\le V .
```
Assume $`1\le V\le d^2`$ and $`0\le r\le C_0\ln(2d)`$. For reciprocal polynomials throughout one may replace $`d`$ in the radial exponent by $`\lceil d/2\rceil`$. If $`4^r V\le d^{3/2-\epsilon}`$, the number of possible polynomials is at most
```math
       \exp\left(O_{M,C_0,\epsilon}\left(
             d^{1-2\epsilon/3}(\ln(2d))^{4/3}\right)\right),             \tag{1}
```
for fixed $`0\lt\epsilon\le1/2`$ and sufficiently large $`d`$. In particular for each fixed $`r,M`$ the number with at most $`r`$ roots outside the closed unit disk is at most
```math
             \exp\left(O_{M,r}\left(d^{2/3}(\ln(2d))^{4/3}\right)\right).
                                                                            \tag{2}
```
This covers every Salem number of degree $`d`$ in a prescribed bounded interval. The degree can grow while the interval stays fixed. The asymptotic in the opposite range, fixed degree and growing upper endpoint, is given by Götze and Gusakova. [Götze and Gusakova, Theorem 1.1](https://arxiv.org/pdf/1904.03068#page=2) · [Power-sum separation in Dubickas, section 4](https://nyjm.albany.edu/j/2024/30-37p.pdf#page=10)

## Describing the ordinary roots

Set $`m=d`$, or $`m=\lceil d/2\rceil`$ in the reciprocal case. Write $`B_j=\sum_{z\in S}z^j`$ and $`W=\sum_{z\in S} w_z`$ with $`w_z=\max(1,|z|^m)`$. A description of length
```math
                 O\big((1+(V/E)^2\ln(2d))\ln(2d)\big)
```
bits suffices to determine all $`B_j`$, $`1\le j\le m`$, with absolute error at most $`E`$, for $`1\le E\le V`$. If $`E>V`$, take all estimates to be zero. For an empty multiset all sums vanish.

To prove this, sample roots independently with probabilities $`w_z/W`$. Each random variable $`z^j/w_z`$ lies in the complex unit disk and has mean $`B_j/W`$. Hoeffding's inequality applied to the real and imaginary parts and a union bound over $`j`$ give a sample of $`O(1+(V/E)^2\ln(2d))`$ roots for which multiplying the sample average by $`W`$ approximates every $`B_j`$ within $`E/2`$. Record the sampled roots on a square grid of mesh $`d^{-12}`$, their inverse weights on the same mesh, and $`W`$ to that accuracy. Each root has modulus at most $`V^{1/m}`$ when $`S`$ is nonempty, and $`V\le d^2`$. The errors in its first $`m`$ powers under rounding are $`O(d^3d^{-12})`$, by factoring the difference of powers. Multiplication by $`W\le d^2`$ still gives $`o(1)`$ error. All the grid labels cost $`O(\ln(2d))`$ bits each. [Sampling with weights and Newton congruences](what-controls-the-first-moment-of-the-largest-multiplicative-class.md#a-bounded-first-moment-from-the-conjugate-radii)

## Recovering the large roots' contribution without specifying them exactly

Put $`A=2^{2r}M^2`$, $`K=\lceil (A V)^{2/3}(\ln(2d))^{1/3}\rceil+4r+10`$ and take $`E=K/(8(1+A))`$. Under the stated bounds, $`K=o(d)`$ and $`E\ge1`$ for large $`d`$ for nonempty families. For the latter, $`V\ge d-r`$, while $`A\ll_M d^{1/2-\epsilon}`$ follows from the hypothesis. Use the preceding description for the ordinary roots.

For the initial $`K`$ integer power sums $`T_j=\sum_{P(z)=0} z^j`$, very large exceptional terms are possible. Round the real and imaginary parts of the at most $`r`$ exceptional roots to mesh $`d^{-10}(2M+2)^{-K}`$. For $`j\le K`$ this gives estimates of their total power sum with error less than one. Record the integer $`T_j`$ minus the nearest integer to the real part of this estimate. It has modulus at most $`V+2`$. The whole initial data cost $`O_M(r(K+\ln(2d))+K\ln(2d))`$ bits. No exact large power sum is stored in binary by itself.

Consider two polynomials with identical data. Their first $`K`$ power sums agree. Suppose they agree through $`j-1`$, $`K\lt j\le m`$. The difference $`U_i`$ of the two exceptional power sums satisfies the homogeneous recurrence whose characteristic polynomial is the product over both exceptional multisets of $`X-z`$. Its order is at most $`2r`$, and the sum of the absolute values of its coefficients is at most
```math
       \prod_{\text{both exceptional lists}}(1+|z|)\le 4^r M^2=A .
```
For the preceding $`2r`$ indices the ordinary sums differ by at most $`2E`$, and equality of the total sums gives $`|U_i|\le 2E`$ there. The recurrence implies $`|U_j|\le 2AE`$. Empty exceptional lists give $`U_j=0`$ directly. Adding the error in the ordinary part gives $`|T_j-T_j'|\le 2(A+1)E=K/4\lt j`$. By Newton's identities equality of the preceding power sums forces equality of the preceding coefficients, and the difference of the $`j`$th power sums is an integer multiple of $`j`$. Hence it vanishes. Induction recovers the first $`m`$ coefficients, which determine the entire monic polynomial in both cases. For reciprocal polynomials we use the convention $`X^dP(1/X)=P(X)`$; recording the sign as one extra bit also permits the negative convention.

The code length is $`O_{M,C_0}(\ln(2d)[K+1+(AV/K)^2\ln(2d)])`$, giving (1). At fixed $`r,M`$ with all other roots in the closed unit disk take $`V=d`$ and get (2) from the code length itself. There is no root-spacing condition. For instance one can allow $`\kappa\ln d`$ exceptional roots and keep all remaining roots in the closed unit disk whenever $`\kappa\lt1/(2\ln4)`$.

## Consequence for slow multipliers modulo primes

For $`n=\lfloor\log_2p\rfloor`$ let a slow multiplier have order above $`p^{1/3}`$ and at most $`e^{un}`$ binary subset sums of $`1,y,\ldots,y^{n-1}`$. Take any fixed rank bound and sufficiently small $`u>0`$. Restrict the source lines to those whose primitive stable generator has at most a fixed $`r`$ conjugates outside the unit disk and at most $`r`$ inside. On these lines the maximum admissible number of slow multipliers, divided by $`n`$, has **bounded ordinary first prime mean**. The contribution from stable degrees above $`D`$ tends to zero in that mean as $`D\to\infty`$. This includes all lines represented by Salem numbers. For a rate $`u(p)\to0`$ the whole restricted normalized maximum tends to zero in first mean.

Indeed each stable norm in the fixed height cap is a torsion multiple of a signed power of the primitive generator in the same degree. All nonzero powers of either generate the same stable field. Its conjugate moduli thus retain the bounds on both counts, with the two counts interchanged for negative powers. By (2) the logarithm of the number of these norms in a dyadic degree bin $`[d,2d)`$ is $`O_{M,r}(d^{2/3}\ln^{4/3}(2d))`$, including its conjugates. The allowed phases of the corresponding seed powers have only polylogarithmically many possibilities and do not change that bound. The composite subgroup-index bound for this catalogue makes the contribution to the first moment at most $`d^{-1/3}(\ln(2d))^{O(1)}`$ per dyadic bin, a summable series. At a shrinking rate, the native measure tends to zero and all bounded stable degrees are eventually absent by Northcott finiteness. [Composite-index first-moment criterion](what-controls-the-first-moment-of-the-largest-multiplicative-class.md)

This controls concentration on a bounded-rank collection even when the choice is made at the prime. It leaves open the number of different collections that can be present and the existence of a positive Mahler-measure gap.

## A longer recurrence for a growing number of exceptional roots

There is a polynomial bound for the amplification of earlier errors if one uses more preceding power sums. For fixed $`M\ge1`$ one can accommodate

```math
         r\le d^{1/2-\epsilon}
```

exceptional roots, for each fixed $`0<\epsilon<1/2`$, with all the other roots in the closed unit disk. In this case the number of monic integer polynomials of degree $`d`$ and measure at most $`M`$ is bounded above by

```math
         \exp\left(O_{M,\epsilon}
                \big(d^{1-2\epsilon/3}(\ln(2d))^{5/3}\big)\right).        \tag{3}
```

Here the roots may coincide, and there is no restriction on their arguments. The same result for the first prime mean and its large stable-degree tail now applies to source lines with at most $`D^{1/2-\epsilon}`$ conjugates on each side of the unit circle in stable degree $`D`$. The logarithm of their stable norm catalogue in degree range $`[D,2D)`$ gains a fixed power of $`D`$ in the summability criterion. [First-moment criterion (2)](what-controls-the-first-moment-of-the-largest-multiplicative-class.md)

We construct the recurrence explicitly. Use the combined exceptional multiset from two competing polynomials, omitting zero roots, which contribute zero to every positive power sum. Its size is at most $`2r`$. Put $`t=\max(2,2r)`$, $`\rho=1-1/t`$, and $`L=\lceil 3t\ln(2t)\rceil`$. For each root $`\lambda`$ put $`b_\lambda=\lambda`$ when $`|\lambda|\le1`$ and $`b_\lambda=1/\overline\lambda`$ otherwise. Form the polynomial

```math
  F(z)=\prod_{\lambda}
   \left[(1-\lambda z)\sum_{j=0}^{L-1}(\rho b_\lambda z)^j\right]
       =1+\sum_{a=1}^{\ell}c_a z^a .
```

It vanishes at each $`1/\lambda`$ and has degree $`\ell\le tL`$. For $`|z|=1`$, the identity $`|1-\lambda z|=\max(1,|\lambda|)\,|1-b_\lambda z|`$ holds in both cases. For $`|v|\le1`$ one has $`|(1-v)/(1-\rho v)|\le2/(1+\rho)`$, by the maximum modulus principle and evaluation on the boundary, where the maximum is at $`v=-1`$. Each factor in $`F`$ is therefore bounded on the unit circle by $`\max(1,|\lambda|)\,(2/(1+\rho))(1+\rho^L)`$. The product of the root size factors is at most $`M^2`$, while $`(2/(1+\rho))^t(1+\rho^L)^t=O(1)`$. Parseval's identity and Cauchy–Schwarz now give, with an absolute constant $`C`$,

```math
   1+\sum_{a=1}^{\ell}|c_a|\le\sqrt{1+\ell}\,\max_{|z|=1}|F(z)|
      \le A_r,\qquad A_r=C M^2t\sqrt{\ln(2t)}.                         \tag{4}
```

For the difference $`U_j`$ of the exceptional contributions, each root separately satisfies the recurrence from $`F(1/\lambda)=0`$. Thus $`U_j=-\sum_{a=1}^\ell c_a U_{j-a}`$ whenever $`j>\ell`$.

For the same radial budget $`V`$ on the other roots as above, take

```math
    K=tL+10+\left\lceil(A_rV)^{2/3}(\ln(2d))^{1/3}\right\rceil,
                       \qquad E=K/(8(1+A_r)).
```

Use these parameters when $`K<m`$ and $`E\ge1`$. Approximate all ordinary-root traces to accuracy $`E`$ by the sampling description. The initial $`K`$ integer traces can now be stored at cost $`O_M(K\ln(2d)+r\ln(2d))`$: for each exceptional root record the integer $`h_\lambda=\lceil K\log_2\max(1,|\lambda|)\rceil`$ and its real and imaginary parts on a grid of mesh $`d^{-10}2^{-h_\lambda}`$. Because $`\sum_\lambda h_\lambda\le K\log_2 M+r`$, all these grid labels together cost $`O_M(K+r\ln(2d))`$ bits, including the precision labels when $`K\le d`$. For $`j\le K`$, factoring the difference of powers bounds the rounding error for each root by $`O(Kd^{-10})`$: the highest power of the larger radius is at most $`2^{h_\lambda}(1+O(d^{-10}))^K`$. The total is below one. As before store each initial trace minus the rounded estimate of its exceptional part, costing $`O(\ln(2d))`$ bits when $`V\le d^2`$.

At the induction step equality of the earlier integer traces bounds each previous $`|U_{j-a}|`$ by $`2E`$. By (4) the next full trace difference has modulus at most $`2(1+A_r)E<j`$. Newton's congruence therefore recovers it exactly. Since $`(A_rV/K)^2\ln(2d)\le K`$, the total description uses $`O_M((K+r)\ln(2d))`$ bits. For $`V=d`$ and $`r\le d^{1/2-\epsilon}`$ we have $`tL=O(d^{1-2\epsilon}\ln(2d))`$ and $`(A_rV)^{2/3}(\ln(2d))^{1/3}=O_M(d^{1-2\epsilon/3}(\ln(2d))^{2/3})`$. These bounds give $`K=o(d)`$, and the formula for $`K`$ gives $`E\ge1`$ for large $`d`$, including bounded $`r`$. This proves (3).

## A sharper count from the discriminant for squarefree polynomials

For monic **squarefree** integer polynomials of degree $`d`$, Mahler measure at most $`M`$, and at most a fixed $`r`$ roots outside the unit disk, one has the stronger estimate
```math
                   \log\#\{P\}\ll_{M,r}\sqrt{d\ln(2d)} .                \tag{7}
```
In particular this bounds the number of Salem numbers of degree at most $`d`$ and value at most any fixed $`M`$. More generally, for $`1\le r\le d`$ the proof with the longer recurrence gives the uniform bound
```math
   \log\#\{P\}\ll_M
       r\sqrt{\ln(2r)\,d\ln(2d)}+r^2\ln(2r)+r\ln(2d).                   \tag{8}
```
We prove (7) here from the ordinary recurrence as well.

Fold each root $`z_i`$ outside the unit disk to $`c_i=1/\overline{z_i}`$ and put $`c_i=z_i`$ for each other root. For every pair one has
```math
       |1-c_i\overline{c_j}|\ge
        \frac{|z_i-z_j|}{\max(1,|z_i|)\max(1,|z_j|)}.
```
For roots on opposite sides this is an equality. On the same side the normalized separation is $`|c_i-c_j|`$, and the inequality follows by squaring. Squarefreeness gives $`|\mathrm{disc}(P)|\ge1`$. Therefore the product of the left sides over all unordered pairs is at least $`M^{-(d-1)}`$. Write $`B_k=\sum_i c_i^k`$, which is real by complex conjugation. With $`t=e^{-1/d}`$ and $`|a|\le1`$ one has $`|1-ta|^2\ge t|1-a|^2`$. The logarithmic power series gives
```math
 \begin{split}
       \sum_{k\ge1}\frac{t^k}{k}|B_k|^2
          &=-\sum_{i,j}\ln|1-tc_i\overline{c_j}|
       \\ &\le d\ln\frac1{1-t}+2(d-1)\ln M-\binom d2\ln t
          \ll_M d\ln(2d).
 \end{split}
```
This remains valid if two distinct roots acquire the same folded position inside the disk. Since $`t^k\ge e^{-1}`$ for $`1\le k\le d`$, these indices satisfy the same energy bound without the geometric weight.

Choose $`0\lt\eta\lt1`$ and record the nearest integers $`b_k`$ to $`B_k/(\eta k)`$ for $`1\le k\le d`$, with a fixed tie rule. When $`b_k\ne0`$ its square is at most $`4|B_k|^2/(\eta k)^2`$. Thus $`\sum k|b_k|\le\sum k b_k^2\ll_M\eta^{-2}d\ln(2d)`$. The number of signed integer sequences with $`\sum k|b_k|\le J`$ is at most $`\exp(C\sqrt{1+J})`$. Indeed its exponential generating bound at parameter $`v=(1+J)^{-1/2}`$ is $`e^{vJ}\prod_{k\ge1}(1-e^{-vk})^{-2}`$. The log product is at most $`2\sum_{j\ge1}1/(v j^2)`$ by expanding the logarithms. Consequently the entire folded-trace description costs $`O_M(\eta^{-1}\sqrt{d\ln(2d)})`$ bits.

For fixed $`r`$ also record the first $`\min(4r,d)`$ integer power sums of the original roots. Each has modulus at most $`d\max(1,M^{4r})`$, costing $`O_{M,r}(\ln(2d))`$ bits overall. The difference between the original and folded sums is a sum of at most $`2r`$ exponentials, namely $`z^k-c^k`$ for the exterior roots. Between two polynomials the difference of those corrections accordingly satisfies a recurrence of order at most $`4r`$ and coefficient sum at most $`16^r M^2`$. At the first index $`j`$ where their original traces could differ, every preceding folded-trace difference is at most $`\eta j`$, and so are the preceding correction differences. The next trace difference is at most $`(1+16^rM^2)\eta j`$. Choose $`\eta=1/[4(1+16^rM^2)]`$. This gives equality by Newton's congruence. Thus the description separates the polynomials and proves (7). Summing the upper bound over the degrees retains the same order in its logarithm.

For (8) apply the longer annihilating polynomial above to the correction difference, whose modes come from the exterior roots and their folds in both polynomials. The length is $`L=O(r^2\ln(2r))`$, the coefficient sum is at most $`A=C_M r\sqrt{\ln(2r)}`$, and the constant coefficient is one. The bound on its supremum uses only the product of exterior moduli of the two polynomials, at most $`M^2`$; folded modes have modulus at most one. Set $`\eta=1/[4(1+A)]`$. To initialize through $`\min(L,d)`$, describe only each exterior root, to absolute error at most $`d^{-10}/(2+|z|^{\min(L,d)})`$ times a sufficiently small constant depending on $`M`$. Rounded real and imaginary parts on a dyadic grid using scale $`\lceil\min(L,d)\log_2 |z|\rceil`$ cost $`O_M(\min(L,d)+r\ln(2d))`$ bits over all roots, since their positive logarithms sum to at most $`\ln M`$. The scales themselves can be encoded in $`O_M(\ln(2d))`$ bits per root. The errors of all initial powers are $`o(1)`$ even after summing over the exterior roots, by factoring the difference of powers; the same applies to $`1/\overline z`$ at these roots. Thus the initial original traces of two polynomials with the same description differ by at most $`\eta j+o(1)\lt j`$, and are successively equal by Newton. At all later indices the constant-one annihilator and the same congruence recover equality inductively. This proves (8), adjusting the constants for bounded degrees. For $`r=0`$ the folded description and Newton alone prove (7).

The squarefree hypothesis holds for minimal polynomials over $`\mathbb Q`$. In the stable-degree first-moment application, the logarithm of the Salem norm catalogue in the bin $`[d,2d)`$ is now $`O_M(\sqrt{d\ln(2d)})`$. It also follows that at **every** prime the number of possible reductions of degree-at-most-$`n`$, measure-at-most-$`M`$ nontorsion units on these Salem lines is at most $`\exp(O_M(\sqrt{n\ln(2n)}))`$. To count them use the stable relative norm of degree at most $`n`$. Its conjugate moduli have one expanding and one contracting member. The unit raised to its relative degree is the norm times a root of unity, with at most $`(\ln(2n))^{O_M(1)}`$ phases per norm by the cyclotomic height bound. For each exponent $`e\le n`$ there are at most $`e`$ roots of the resulting equation modulo the prime, even when the chosen power belongs to a residue field extension. Sum over the norms from (7), their conjugates, the phases and exponents. The polynomial overhead is absorbed by the displayed bound. [Relative norms and their possible phases](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#counting-the-possible-roots-in-the-subgroup)

In particular the composite-index moment estimate applies with catalogue exponent $`1/2`$ on Salem lines. At any fixed tested rank and sufficiently small fixed positive binary rate, the normalized maximum on these lines has **bounded second prime moment**. More generally this holds for every moment order $`a>0`$ with $`2^a\lt2a+1`$, up to the positive endpoint $`2.659861\ldots`$ excluded. In each of these moments the contribution from stable degrees above $`D`$ tends to zero as $`D\to\infty`$. The estimates control the actual uncapped number in the collection of maximum size at the prime. [Proof of the higher-moment estimate](what-controls-the-first-moment-of-the-largest-multiplicative-class.md#higher-prime-moments-for-a-sparse-catalogue)

## Polynomials with repeated roots

Write each monic polynomial as a power of $`X`$, a product of cyclotomic factors with multiplicity, and a product of powers of distinct remaining irreducibles. By Kronecker's theorem each of the remaining irreducibles has an exterior root. Different irreducibles have disjoint sets of roots. Consequently at most $`r`$ such irreducibles occur when only the number of **distinct** exterior roots is bounded by $`r`$. Their squarefree product has measure at most $`M`$ and degree at most $`d`$. Apply (7), or (8) summed through degree $`d`$, to this single product. Its irreducible factorization determines all the labels, so it costs at most $`(r+1)\ln(d+1)`$ more in the logarithm of the count to specify their exponents and the power of $`X`$.

For the cyclotomic part write $`A(x)=\#\{k:\varphi(k)\le x\}`$. One has $`\sum_{k\le y}(k/\varphi(k))^2\ll y`$ by expanding the multiplicative function over squarefree divisors. The constant is bounded by the convergent product over primes $`q`$ of $`1+((1-1/q)^{-2}-1)/q`$. In the interval $`[2^j x,2^{j+1}x)`$ an index counted by $`A(x)`$ has $`k/\varphi(k)\ge2^j`$. The mean square gives $`O(2^{-j}x)`$ such indices, so $`A(x)\ll x`$. Partial summation yields $`\sum_k e^{-v\varphi(k)}\ll 1/v`$ for $`v>0`$. At parameter $`t>0`$ the logarithm of the number of cyclotomic products of total degree at most $`d`$ is therefore at most
```math
       td+\sum_{m\ge1}\frac1m\sum_{k\ge1}e^{-tm\varphi(k)}
          \ll td+1/t .
```
Take $`t=d^{-1/2}`$. The additional cost $`O(\sqrt d+(r+1)\ln(d+1))`$ preserves (7) for fixed $`r`$ and (8) for growing $`r\ge1`$, with distinct exterior roots counted. Already at $`r=0`$ and $`M=1`$ the larger class of all polynomials has at least $`2^{\lfloor\sqrt d\rfloor}`$ members through degree $`d`$. Take products over arbitrary subsets of the first $`\lfloor\sqrt d\rfloor`$ distinct cyclotomic polynomials and use $`\varphi(k)\le k`$. This lower bound is specific to the count allowing cyclotomic factors.
