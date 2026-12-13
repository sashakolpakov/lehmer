# Testing primitive partitions on one tape with nearly logarithmically many sign changes

Fix the single infinite sequence of signs, with natural logarithms and indices starting at zero,

```math
 \sigma_i=(-1)^{\lfloor \ln(i+3)\,\ln\ln(i+3)\rfloor}.
```

There are $`O(\ln n\,\ln\ln n)`$ changes among its first $`n`$ signs. If Lehmer's conjecture fails, there are stages of arbitrarily small positive binary support rate and a set of primes of positive relative natural density at each stage with the following property. At each sufficiently large prime in that set, a multiplier $`y`$ of order greater than $`p^{1/3}`$ and a subset of its first $`n=\lfloor\log_2p\rfloor`$ sites satisfy

```math
 m\ge(1-O(\sqrt h))n,
 \qquad Z(W)\ge(1/(30h))^n,\qquad
 h=n^{-1}\ln|S_n(y)|.
```

Here $`m`$ is the number of selected sites. The coefficient of $`y^i`$ on each of them is the prescribed $`\sigma_i`$. The number $`Z(W)`$ counts unordered partitions of those sites into signed zero subsums that have no proper nonempty zero subsum. The equation for each part is an equation among actual consecutive powers in the prime group, with the mask recorded in those original coordinates. The stages can have $`h\to0`$, with any prescribed finite lower exclusions on the sizes of all relations. All counted parts can simultaneously have span $`o(n)`$, in the precise sense of the cap below. Consequently it would suffice to establish a uniform upper bound excluding this count on a density-one prime set for this single fixed tape. The required upper estimate remains unproved.

## Sampling the fixed tape on arithmetic progressions

Put $`F(x)=\ln x\,\ln\ln x`$ and take $`T=\ln(2+\ln\ln n)`$. Choose one prime $`b=b(n)`$ between $`n/(2T)`$ and $`2n/T`$ at every sufficiently large $`n`$. For each fixed $`N`$, as $`i`$ ranges from zero to $`n-1-(N-1)b`$, the sign patterns

```math
                    (\sigma_i,\sigma_{i+b},\ldots,\sigma_{i+(N-1)b})
```

have limiting frequency $`2^{-N}`$ each. We prove the stronger statement that the corresponding $`F`$-values are jointly equidistributed modulo two.

For any nonzero integer vector $`(a_0,\ldots,a_{N-1})`$, let $`k`$ be the least index with $`M_k=\sum_t a_t t^k\ne0`$. Then $`k<N`$ by the Vandermonde determinant. Fix $`0<\delta<1`$ and take $`x`$ between $`\delta n`$ and $`n`$. For each fixed $`r\ge1`$, differentiation gives

```math
 F^{(r)}(x)=(-1)^{r-1}(r-1)!x^{-r}(\ln\ln x+O_r(1)).
```

For example this follows by writing $`x^r(d/dx)^r`$ as the falling factorial of $`x\,d/dx`$. For $`P(x)=\sum_t a_tF(x+3+tb)`$, Taylor expansion of its first and second derivatives gives for $`s=1,2`$

```math
 P^{(s)}(x)=\frac{M_k b^k}{k!}F^{(s+k)}(x+3)
                 (1+O_{a,\delta}(b/n)).
```

Indeed the first $`k`$ Taylor coefficients cancel and the remainder is $`O_{a,\delta}(b^{k+1}n^{-s-k-1}\ln\ln n)`$. Thus $`P'`$ is monotone, has one sign, and has size comparable to $`(\ln\ln n)/(nT^k)`$ on this interval.

The exponential sum of $`e^{\pi i P(j)}`$ over its integers is $`O_{a,\delta}(nT^k/(\ln\ln n))=o(n)`$. One elementary first-derivative estimate used here is that if a monotone derivative has constant sign and absolute value between $`\lambda`$ and $`1/2`$, the sum is $`O(1/\lambda)`$. The consecutive increments $`d_j=P(j+1)-P(j)`$ are monotone in the same range. Summation by parts using $`(e^{\pi i d_j}-1)^{-1}`$ gives the estimate, since this factor has endpoint sizes and total variation $`O(1/\lambda)`$ by integration of its derivative. In the application $`T^k=o(\ln\ln n)`$ for every fixed $`k`$. Omitting the last $`(N-1)b=o(n)`$ sites and then sending $`\delta`$ to zero proves the equidistribution by Weyl's criterion. The sign intervals $`[0,1)`$ and $`[1,2)`$ have boundary of measure zero.

## Returning from the sampled positions to consecutive powers

At a fixed algebraic source $`\alpha`$ in the [prescribed-sign partition theorem](primitive-partitions-with-the-signs-fixed-by-one-normal-binary-sequence.md), choose its finite width $`N`$ large enough at that stage. The theorem gives a set of good $`N`$-bit sign patterns of fair proportion at least $`1-2e^{-\sqrt L-10}`$, where $`L=\ln|S_N(\alpha)|`$. Each good pattern contains a mask with $`N-O(\sqrt{NL})`$ occupied sites. The lower bound for $`h_N Z^{1/N}`$ on every such mask has limiting constant at least $`0.03365109\ldots>1/30`$, with $`h_N=L/N`$. The width may be fixed to make the bad proportion $`O(\sqrt{h_N})`$ and its product with $`\ln(1/h_N)`$ arbitrarily small.

Use a radical $`\theta^b=\alpha`$. All sufficiently large primes $`b`$ have full relative degree at this fixed source. Thus the residue classes of exponents modulo $`b`$ give independent copies of the native powers of $`\alpha`$, up to scaling. The equidistribution just proved shows that the number of good length-$`N`$ windows with stride $`b`$ is at least $`(1-2e^{-\sqrt L-10}-o(1))n`$, with the limit in $`n`$ at this fixed stage. In every residue class modulo $`b`$, group the good starting positions by their offset modulo $`N`$ in that class. Keep the offset with most good starts. Its windows are disjoint in that class, and different classes have disjoint sites. This covers at least as many original positions as there were good starts. Use the masks supplied inside these windows. The partition counts multiply even when their intervals interleave across different residue classes, since their site sets are disjoint. Each counted part has span at most $`Nb`$, eventually less than $`n/\sqrt T`$ at the fixed stage.

The [varying-radical prime transfer](primitive-partitions-with-the-signs-fixed-by-one-normal-binary-sequence.md#arbitrarily-few-changes-of-sign-at-logarithmic-prime-width) applies because $`b\to\infty`$, $`b=o(n)`$, and the native support rate is small. Outside a relative-density-zero exceptional set at each stage, a completely split high-order root of the fixed source has a $`b`$-th root of the same order in the prime field. All binary equality relations agree with the radical's native relations at this width. The measured rate $`h`$ tends to the fixed native rate, which can be approximated to arbitrary relative precision by $`h_N`$. Taking the widths large in this order gives the asserted strict threshold and occupancy.

## Approaching logarithmically many changes

More generally, for **any** prescribed $`\omega(n)\to\infty`$ one can fix a single infinite tape changing signs at most $`O(\ln n\,\omega(n))`$ times through site $`n`$, with the same conclusion. To construct it, take a smooth, nondecreasing, unbounded function $`A(t)`$ with all derivatives of positive order bounded and $`A(\ln(n+3))\le \omega(n)`$ eventually. For instance, add smooth unit steps, each making its whole transition in an interval of length one. Put the start times at least two apart and start the $`j`$-th step only after the target permanently exceeds $`j+2`$, with enough margin to account for the shift by three. Then define

```math
 F(x)=\int_{\ln 3}^{\ln x} A(t)\,dt,\qquad
 \sigma_i=(-1)^{\lfloor F(i+3)\rfloor},\qquad
 T=\ln(2+A(\ln n)).
```

Monotonicity bounds the number of changes by $`F(n+3)-F(3)+1`$. The differentiation identity above now gives $`x^r F^{(r)}(x)=(-1)^{r-1}(r-1)! A(\ln x)+O_r(1)`$. On $`[\delta n,2n]`$ the leading factor differs from $`A(\ln n)`$ by $`O_\delta(1)`$. Since $`T^k=o(A(\ln n))`$ at each fixed $`k`$, the same sampling proof and prime transfer apply.

There is a lower limit on this particular all-width sampling method. If a single tape realizes the fair two-sign pattern frequencies at a stride $`b(n)=o(n)`$ for every sufficiently large $`n`$, about $`n/2`$ starting sites have signs differing from those $`b(n)`$ positions later. At least $`(1/4-o(1))n`$ of them start after $`n/4`$. Each change in $`[n/4,n]`$ can account for at most $`b(n)`$ of these pairs. The number of changes in this annulus therefore tends to infinity. Summing over the disjoint annuli between successive powers of four shows that the number of changes through $`n`$, divided by $`\ln n`$, tends to infinity.

For power lists admitting a faithful lift with a positive real conjugate, the same lower limit is necessary for almost full coverage on all sufficiently large widths by zero parts of span $`f(n)=o(n)`$. Every such part must meet both signs. In the interior of $`[n/4,n]`$, at distance more than $`f(n)`$ from either endpoint, the sites it covers are within distance $`f(n)`$ of a sign change in that interval. Covering even half of this interval at every large width therefore requires its number of sign changes to tend to infinity. This assertion uses the positive real conjugate. The reduction of the general problem above does not impose that hypothesis on the sources.

## Any divergent sign-change budget on a set of positive upper prime density

For testing an upper bound asserted on a density-one prime set, positive *upper* relative prime density for the opposing examples already suffices. With this quantifier we can restore the stronger constant $`1/22`$, keep $`1-O(h)`$ of the sites, and fix a single infinite sign tape with at most $`r(n)`$ changes through width $`n`$, for **any** $`r(n)\to\infty`$. Here every part has a fixed stage-dependent bound on its number of sites. Its span can be proportional to $`n`$.

Make an infinite schedule of finite sign patterns in which every finite pattern occurs infinitely often. This schedule is independent of all sources and primes. At epoch $`j`$ let $`w`$ be its pattern of length $`T`$. Choose the terminal width $`n_j`$ so large that $`T n_{j-1}/n_j\le1/j`$ and that $`r(u)`$ permanently exceeds the number of previous changes plus $`T+1`$ for every $`u\ge\lfloor n_j/(2T)\rfloor`$. Beyond the old prefix, put the signs of $`w`$ in successive intervals $`[\ell n_j/T,(\ell+1)n_j/T)`$, $`0\le\ell<T`$. If needed flip all signs of $`w`$ to match the former tape's last sign in the first interval. Thus there are no new changes before $`n_j/(2T)`$ and at most $`T-1`$ by $`n_j`$. Making $`n_1`$ large absorbs any initial finite restriction. The resulting single tape respects the budget at intermediate widths as well. A global sign flip of a template preserves every zero subsum.

At a fixed hypothetical small source take a finite width-$`T`$ template from the [freely signed constant-factor bound](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md). Fill its unused signs arbitrarily to define $`w`$. At infinitely many terminal widths its pattern occurs, up to the harmless flip. In each dyad $`2^{n_j}\le p<2^{n_j+1}`$ use the prime stride $`b\sim n_j/T`$ and radical from the [macroscopic-interval transfer](primitive-partitions-with-the-signs-fixed-by-one-normal-binary-sequence.md#arbitrarily-few-changes-of-sign-at-logarithmic-prime-width). A proportion $`1-o(1)`$ of the residue classes have all $`T`$ sites in the correct sign intervals. One may further discard classes whose first site was in the former prefix, at a cost at most $`n_{j-1}/b=o(1)`$. In all retained classes use the same native template independently. The full support rate approaches the width-$`T`$ rate. Hence, after taking the widths and stages in the stated order, $`Z(W)\ge(1/(22h))^n`$, with $`m\ge (1-O(h))n`$. Since $`T`$ is fixed at the stage, any prescribed divergent cap on the *number* of sites of a part eventually exceeds $`T`$.

In each late dyad of this subsequence the fraction of eligible primes tends to the fixed positive splitting density: complete splitting has that asymptotic by Chebotarev, and the three exceptions in the radical transfer cost relative density zero in each dyad. The union over the indicated dyads thus has positive upper relative density among all primes. In particular, any given density-one prime set contains such examples at arbitrarily large widths of the stage. This statement allows the dyads to depend on the source and template. Establishing the uniform upper bound even with this sparse fixed sign prescription would resolve the original finite-group problem.
