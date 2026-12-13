# When the translated collision cost is linear in the ordinary support rate

Use the notation of the [translated collision estimate](when-one-pair-of-centered-subset-sums-uses-many-sites.md#the-whole-profile-under-translation-by-an-integer-multiple-of-the-drift), with $q=1$. Let $h=n^{-1}\ln |S_n(x)|$, $R_k=-n^{-1}\ln(N_1(k)/4^n)$ and $\lambda=k/n$. On its density-one set of primes with $\mathrm{ord}_p(x)>n^2$ and sufficiently small $h$, take the exact native unit label $y$ provided there. Put $d=[\mathbb Q(y):\mathbb Q]$ and $H=\ln M(y)$. Write its minimal polynomial as $P(T)=Q(T^e)$ with $e$ the greatest common divisor of its positive coefficient indices with nonzero coefficients. Put $d_0=d/e$, so $Q$ is irreducible of degree $d_0$.

Fix $A>0$. If $d_0\le(1+n/d)^A$, then uniformly for $1/4\le\lambda\le3/4$,

```math
 R_k\ge 2D(\lambda\Vert 1/2)+c_A h,
 \qquad D(\lambda\Vert 1/2)=\lambda\ln(2\lambda)+(1-\lambda)\ln(2(1-\lambda)).
                                                                    \tag{1}
```

The cutoff on $h$ and $c_A>0$ may depend on $A$. In particular (1) holds at labels of degree $d\le n^{1-\kappa}$ for each fixed $\kappa>0$. It also covers all full-degree radicals of seeds of bounded degree at arbitrary total degrees. In the unrestricted degree range the earlier lower gain is $\gg h/(1+\ln(1/h))$. An absolute linear gain throughout that range remains open.

## Two estimates at the native label

Let $v$ be minus $1/n$ times the logarithm of the ordinary fair collision probability. Exact agreement of binary partitions makes $v$ identical at $x$ and $y$. The finite native Gaussian bound on the full mask with one group gives $v\gg H$ for $0\le H\le\ln2$. Indeed its right side contains $\ln(D_s/D_{s\exp(-H)})$ with fixed $s=1/\sqrt2$ and $D_s=\sum_{j\in\mathbb Z}\exp(-j^2/(2s^2))$, an increasing function with strictly positive derivative on the compact range of parameters. [Finite estimate, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

There is a separate rank contribution. Put $m=\lfloor n/d\rfloor$. Each consecutive block of $d$ powers forms an integral basis of $\mathbb Z[y]$, since $y$ is a unit. The fair collision probability is the Haar integral over the character torus of the product of the corresponding squared cosines. Drop the final incomplete block and apply Hölder across the $m$ full blocks. At each block its $d$ coordinates are independent uniform phases. This gives
```math
   \exp(-nv)\le\left(4^{-m}\binom{2m}m\right)^d,
   \qquad nv\gg d\ln(1+n/d).
```
The last comparison follows from Stirling as $m$ grows and the strict inequality $4^{-m}\binom{2m}m<1$ at all $m\ge1$.

For ordinary support write $\beta=y^e$. The irreducible $Q$ is its minimal polynomial, $M(\beta)=M(y)$ and $1,y,\ldots,y^{e-1}$ are independent over $\mathbb Q(\beta)$. Thus $|S_n(y)|$ is exactly the product of the supports at $\beta$ for the residue classes of exponents modulo $e$. A single class of length $L$ has at most $M(y)^L(C(1+L))^{d_0}$ values with an absolute $C$. Indeed each embedding bounds its coordinate radius by $L\max(1,|\sigma\beta|)^L$. Cover each real interval and complex disk by intervals or squares of diameter less than one. The product of the resulting counts is at most the stated bound. Two distinct algebraic integer values in the same product box would have difference of nonzero absolute norm less than one. Multiplying over all classes gives
```math
                 h\le H+C(d/n)\ln(2+n/e).
```
Since $n/e=(n/d)d_0$, the degree hypothesis proves $v\gg_A h$. Without this hypothesis the same argument gives $v\gg h\ln(1+n/d)/\ln(2+n/e)$.

## Passing to translated matches

For the ordinary endpoint law with independent site bias $\lambda$, write $\rho_\lambda$ for the collision probability. Set $s=(2\lambda-1)^2$. Boolean noise hypercontractivity gives the finite estimate
```math
            -\ln\rho_\lambda\ge\frac{1-s}{1+s}nv.
```
Indeed the biased collision law has the same zero probability as the difference of two $s$-correlated fair words. Apply Bonami–Beckner to each fair endpoint fiber and interpolate the resulting sum of powers of its masses between orders one and two. [Noise comparison and proof](../../solved-conjectures/research/lehmer-mahler-measure/biased-packets-inside-the-support-of-one-original-binary-word.md#lower-collision-cost-at-every-chosen-mean)

Separating the weights of the two masks bounds their biased probability of (8) in the linked translated estimate by $(n+1)\rho_\lambda$. At every match the logarithm of the fair-to-biased likelihood ratio is
```math
            -2nD(\lambda\Vert1/2)
                 +( |A|+|B|-2k)\ln\bigl((1-\lambda)/\lambda\bigr).
```
By the weight estimate (10), its final term is $O(n\sqrt{\ln(2d)/d})$ uniformly on the stated bias interval when $d$ is sufficiently large. Consequently $R_k\ge 2D+(1-s)v/(1+s)-O(\sqrt{\ln(2d)/d}+\ln(n+1)/n)$. Dobrowolski's bound, the unit of degree $d<n$ and $H\ll h$ give an error $o(h)$ as $h\to0$. This proves (1).

## The optimal central exponent is exactly the optimal ordinary collision exponent

This comparison uses natural logarithms. At width $n$ put $k=\lfloor(n-1)/2\rfloor$, and let $R_n$ denote $R_k$ at this translation and $q=1$. Let $v_n(y)$ be the fair ordinary collision exponent at any algebraic unit $y$. Block concatenation makes $n v_n(y)$ subadditive, so its normalized limit $v_\infty(y)$ equals $\inf_m v_m(y)$.

There is an elementary estimate which recovers the central weight after concatenation. Fix a block length $m$ and write $n-1=2jm+s$ with $0\le s<2m$, $j\ge1$. Draw $2j$ independent pairs of width-$`m`$ fair words at the same multiplier, conditioning each pair on agreement of its ordinary endpoints. Write $T$ for the vector of the total two weights in the first $j$ pairs. Simultaneously complementing both masks in each block preserves endpoint equality and preserves the conditional law. Thus the second half of the blocks has the same two-weight distribution as $(jm,jm)-T$. It complements the first half to $(jm,jm)$ with probability at least $(jm+1)^{-2}$ by Cauchy–Schwarz on the possible two-weight vectors. Concatenate the blocks, append the same fixed $s$-bit mask of weight $\lfloor s/2\rfloor$ to both words, and shift the second word right by one site. The two resulting $n$-bit masks satisfy the central translated equation, with both weights exactly $k$. Different block pairs give different ordered masks. Thus at any multiplier,
```math
 R_n\le \frac{2jm}{n}v_m
         +\frac{(s+1)\ln4+2\ln(jm+1)}{n}.
```
In particular, at $m=\lfloor(n-1)/2\rfloor$ this upper bound is $2m v_m/n+O(\ln n/n)$. Applying it instead with $m$ fixed and combining it with $R_n\ge v_n-\ln(n+1)/n$ shows that at every fixed algebraic unit the limiting central exponent exists and equals $v_\infty(y)$.

Write $G_R,G_v,G_S$ respectively for the optimal uniform lower rates of $R_n,v_n$, and $n^{-1}\ln|S_n(x)|$, on sets of primes of relative density one with $\mathrm{ord}_p(x)>n^2$. A uniform rate is a supremum over all constants which hold eventually on such a set. Let $`H_*`$ be the infimum of $\ln M(y)$ over nontorsion algebraic units. Then
```math
   0.99989\,H_*\le G_R=G_v=\inf_y v_\infty(y)\le G_S\le H_* .         \tag{2}
```
The infimum in (2) has the same domain as $`H_*`$. The assertions allow every quantity to be zero.

For the upper comparisons, a fixed $y$ reduces at a positive-density set of primes to an element of the stipulated order. Completely split primes in the normal closure work after the usual density-zero order sieve. Every native collision is still a collision after reduction, so $G_v\le\inf_y v_\infty(y)$ and the same bound holds for $G_R$ by the centered block construction. The fixed-degree embedding box gives $`G_S\le H_*`$. Also $v_n(x)\le n^{-1}\ln |S_n(x)|$ by Cauchy–Schwarz, and $R_n\ge v_n-\ln(n+1)/n$.

Conversely discard a relative-density-zero set of primes by the averaged collision-factor bound at the fixed threshold $v_n(x)<1/4$. Its dyadic exceptional count is $X^{1/(2\ln2)+o(1)}$, below density one. At every low-collision-exponent mark it gives a unit $y$ with $v_n(x)\ge v_n(y)-\ln2/n$. Its degree is below $n$ and the order bound excludes all cyclotomic factors there. Hence $v_n(x)\ge\inf_y v_\infty(y)-o(1)$. At the other marks $v_n(x)\ge1/4$ already exceeds the infimum, since $`H_*\le\ln\tau<1/6`$ for Lehmer's degree-ten number $\tau$. This proves the equalities. [Averaged factor bound with the collision threshold](../../solved-conjectures/research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md#the-algebraic-factor-at-logarithmic-length) · [Prime selection for a fixed unit](one-fixed-power-removes-every-bounded-arity-test-on-a-small-measure-line.md#the-equivalent-finite-field-obstruction)

If $`H_*>0`$, put $`r=\lfloor1/(2H_*)\rfloor\ge3`$, so $`3/8\le rH_*\le1/2`$. The same finite Gaussian theorem used above gives $`v_m(y)\ge r^{-1}\ln(D_\sigma/D_{\sigma\exp(-rH_*)})`$ at every width, with $\sigma^2=r/2$, by monotonicity in $\ln M(y)$. Use Poisson summation in the form $`D_z=\sqrt{2\pi}\,z(1+2\sum_{j\ge1}e^{-2\pi^2 z^2j^2})`$. Keeping the leading term in the numerator, the shortfall from $`H_*`$ divided by $`H_*`$ is at most
```math
    \frac{2\exp(-3\pi^2/\exp(1))}
         {(3/8)(1-\exp(-3\pi^2/\exp(1)))}<0.00011 .
```
Indeed the Poisson exponent in the denominator is $`\pi^2r\exp(-2rH_*)\ge3\pi^2/\exp(1)`$, and $\ln(1+t)\le t$. This proves (2). For $`H_*=0`$ the inequalities follow directly from nonnegativity and the upper bound. Thus the two optimal finite-field exponents are within this fixed factor even in the unrestricted degree range. Their positivity remains equivalent to Lehmer's conjecture.
