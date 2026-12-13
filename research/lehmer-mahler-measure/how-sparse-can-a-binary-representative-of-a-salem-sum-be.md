# How sparse can a binary representative of a Salem sum be?

Let $`1<\lambda<2`$ be a Salem number of degree $`d`$, let $`H=\log\lambda`$, and let $`S_n`$ consist of the sums of distinct powers $`1,\lambda,\ldots,\lambda^{n-1}`$. Write $`B_{n,\rho}`$ for the sums using at most $`\lfloor\rho n\rfloor`$ powers. If $`\lambda`$ is below the plastic number and
```math
 \rho>1/s_*,\qquad
 s_*=\left\lfloor1+\frac{\log(1/(\lambda-1))}{H}\right\rfloor ,
```
then $`B_{n,\rho}`$ contains a positive fraction of $`S_n`$, uniformly in $`n`$. The same holds in every finite quotient by an ideal of $`\mathbb Z[\lambda]`$. As $`H\to0`$, the sufficient density $`1/s_*`$ is asymptotic to $`H/\log(1/H)`$. Counting binary words shows this leading constant is necessary even to recover the exponential growth rate.

## The exact spacing threshold

Let $`D_{n,s}`$ consist of sums in which successive chosen exponents differ by at least the positive integer $`s`$. Define $`\theta_s>1`$ by $`\theta_s^{-1}+\theta_s^{-s}=1`$. The number of admissible words grows at rate $`\log\theta_s`$, by splitting according to the first digit and deleting the required zeros after an initial one. The number of distinct values satisfies
```math
              \lim_{n\to\infty}\frac{\log|D_{n,s}|}{n}
                       =\min(H,\log\theta_s).                         \tag{1}
```

For $`\lambda\ge\theta_s`$, every admissible word has a different value. At the highest differing site $`j`$, the opposing word can contribute at most the finite portion of the tail starting at $`j-1`$ and decreasing by $`s`$. Its sum is strictly below $`\lambda^{j-1}/(1-\lambda^{-s})\le\lambda^j`$. All lower terms of the leading word are nonnegative.

For $`\lambda\le\theta_s`$, greedily subtract the largest power below or equal to the current remainder, stopping when the remainder is below one. For any starting point in $`[0,\lambda^n)`$ all exponents are below $`n`$. On subtracting $`\lambda^j`$ the new remainder is strictly below $`(\lambda-1)\lambda^j\le\lambda^{j-s+1}`$, so every gap is at least $`s`$. Each integer in $`[0,\lambda^n)`$ thus gives a distinct value with error in $`[0,1)`$. The usual embedding box for a Salem number gives $`|S_n|\ll_\lambda\lambda^n(n+1)^{d-2}`$. The expanding coordinate is $`O_\lambda(\lambda^n)`$, the contracting coordinate is bounded, and each compact coordinate is $`O(n)`$. A fixed lattice in a real box with side lengths at least one contributes at most a constant times its volume, by packing a bounded fundamental cell. These estimates prove (1). The largest $`s`$ in the greedy range is exactly $`s_*`$. The real-variable algorithm is the classical greedy beta expansion. [Parry, *On the beta-expansions of real numbers*](https://doi.org/10.1007/BF02020954).

## Polynomial ambiguity for every input distribution

For each $`x\in S_n`$, subtract $`a\lambda^n`$ with $`a=\lfloor x/\lambda^n\rfloor\le1/(\lambda-1)`$ and apply the greedy algorithm to the remainder. The output $`y\in D_{n,s_*}`$ satisfies
```math
                     x=a\lambda^n+y+e,\qquad 0\le e<1 .
```
All errors $`e\in\mathbb Z[\lambda]`$ have bounded contracting coordinate and compact coordinates of size $`O_\lambda(n+1)`$. The lattice box bound gives $`O_\lambda((n+1)^{d-2})`$ possible pairs $`(a,e)`$. Consequently $`S_n`$ is covered by that many translates of $`D_{n,s_*}`$. The cover descends to every quotient. In Shannon entropy units of nats, any law of a native sum $`X`$ and its greedy output $`Y`$ satisfies
```math
                      \mathcal H(X\mid Y)\le(d-2)\log(n+1)+O_\lambda(1).
```
The same inequality holds for any law of residue-class sums if one fixes a native representative for each class and records the reduced greedy output. It includes arbitrary weights on the binary words and distributions supported on a single Hamming layer.

## Full cardinality in a Hamming ball

Now assume $`\lambda`$ is below the plastic number, the positive real root of $`T^3-T-1`$. The native covering theorem gives $`|S_m|\asymp_\lambda\lambda^m(m+1)^{d-2}`$. [Native Salem covering theorem](how-many-binary-subset-sums-does-a-small-salem-number-have.md).

Choose $`0<\eta<1`$ with $`\eta+(1-\eta)/s_*<\rho`$ and take $`m=\lfloor\eta n\rfloor`$. Use all words on the lowest $`m`$ sites. On the upper $`n-m`$ sites, use the greedy values of targets that are nonnegative multiples of a fixed integer $`L>1+1/(\lambda-1)`$ below $`\lambda^{n-m}`$. The resulting upper values differ by more than $`1/(\lambda-1)`$ before multiplication by $`\lambda^m`$. Each translated copy of $`S_m`$ therefore lies in a disjoint real interval. There are $`\gg_\lambda\lambda^{n-m}`$ copies, and every word has weight at most $`m+(n-m)/s_*+1\le\rho n`$ for all sufficiently large $`n`$. This proves the native estimate, with constants covering the remaining finitely many widths.

Write $`I`$ for any finite-index ideal of $`\mathbb Z[\lambda]`$ and $`q=[\mathbb Z[\lambda]:I]`$. Uniformly in $`I`$ and $`n\ge1`$,
```math
 \left|B_{n,\rho}\bmod I\right|
       \asymp_{\lambda,\rho}
       \min\{q,\lambda^n(n+1)^{d-2}\}.                               \tag{2}
```
Indeed, a nonzero difference $`u`$ of two unrestricted sums has $`|N(u)|\le C_\lambda\lambda^n(n+1)^{d-2}`$ by its conjugate bounds. If $`u\in I`$, then $`q`$ divides $`|N(u)|`$, since $`(u)\subseteq I`$ and the index of $`(u)`$ is that norm. The reduction is injective whenever the upper norm bound is below $`q`$. At a later width retain the last injective width certified by this bound, padding with zeros. The bounding sequence has successive ratios at most $`\lambda 2^{d-2}`$. This gives the lower bound in (2), and bounded $`q`$ is covered using the zero word. The upper bound follows from the native box and the quotient size.

## The density scale and complex embeddings

For $`0<\rho\le1/2`$, the Hamming ball has at most $`\exp(n h_2(\rho))`$ words, where $`h_2(v)=-v\log v-(1-v)\log(1-v)`$. Thus $`h_2(\rho)\ge H`$ is necessary for rate $`H`$. Since $`h_2(v)=v\log(1/v)+O(v)`$ and $`1/s_*\sim H/\log(1/H)`$, the leading density in (2) is sharp.

There is also an injective family for conjugates with arbitrary phase. At a complex place with $`|z|=e^h>1`$, set
```math
 s=\left\lceil \frac{\log(2/(1-e^{-h}))}{h}\right\rceil .
```
At the largest differing site $`j`$ of two $`s`$-spaced words, the other differing terms from the two words have total modulus strictly below
$`|z|^j(e^{-h}+e^{-s h})/(1-e^{-s h})\le|z|^j`$. Thus all words are distinct at this one embedding. For $`w\ge1`$ the number of such words of weight exactly $`w`$ is
```math
                   \binom{n-(s-1)(w-1)}{w},                          \tag{3}
```
with zero count if they cannot fit. Subtract $`(s-1)(i-1)`$ from the position of the $`i`$th chosen site to obtain the formula. The zero word is also available.

In particular, along any sequence of Salem sources with $`H\to0`$, take $`\rho=cH/\log(1/H)`$ for fixed $`c>0`$. Both the upper and lower limiting exponential rates in $`n`$ of $`|B_{n,\rho}|`$, divided by $`H`$, tend to $`\min(c,1)`$. For $`0<c<1`$, apply (3) with $`h=H`$ and $`w=\lfloor\rho n\rfloor`$. For each fixed source the logarithm divided by $`n`$ tends to
$`(1-(s-1)\rho) h_2(\rho/(1-(s-1)\rho))`$, which is $`(c+o(1))H`$ as $`H\to0`$. The upper bound is $`\min(H,h_2(\rho))`$ by the unrestricted box and the word count. For $`c\ge1`$ use monotonicity from below and let the smaller fixed constant tend to one. Outside the Salem case, (3) uses the log radius of one conjugate. Inferring the full log Mahler measure from it would require control of the other expanding places.
