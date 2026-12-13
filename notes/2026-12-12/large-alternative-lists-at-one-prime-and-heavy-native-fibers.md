# Large alternative lists at one prime and heavy native fibers

Fix two distinct binary words $`A,B`$ of width $`m`$, and draw $`p`$ uniformly among the primes in $`[2^{m-1},2^m)`$. Use eligible multipliers of order greater than $`m^{4/3}`$. Let $`B_m`$ be the largest number of other words sharing their endpoint at any eligible root of $`W=A-B`$, or zero if no such root exists. Normalize $`W`$ to be monic and remove its initial monomial. For a noncyclotomic irreducible unit factor $`Q`$ of $`W`$, put
```math
           L_Q(A)=\#\{U:U=A\bmod Q,\ U\ne A,B\}.
```
Call $`Q`$ visible at $`p`$ if it has an eligible scalar root there, and define $`Z_p`$ to be the maximum $`L_Q(A)`$ over visible factors, with the same zero default. Uniformly in the original pair,
```math
         0\le Z_p\le B_m,\qquad E_p(B_m-Z_p)\ll m\log(2m).
```
In particular, if a pair has no native list of size greater than half a proposed threshold $`L`$, then its chance to attain a modular list of size $`L`$ is $`O(m\log(2m)/L)`$. This compares numbers of other words with additive error before averaging over the original pair. [The one-prime experiment](three-ordinary-subset-sums-at-one-random-prime.md#counting-alternative-subsets-after-matching-two)

When the pair itself is sampled uniformly without replacement, there is an interval on which the rare-event exponent is exactly the optimal **two-word** collision exponent. For a nontorsion unit $`\alpha`$ let $`\mu_{m,\alpha}`$ be its fair binary endpoint law, and write
```math
    \lambda_\alpha(q)=\lim_{m\to\infty}
               -m^{-1}\log\sum_z\mu_{m,\alpha}(z)^q,\quad
    \lambda_{2,*}=\inf_\alpha\lambda_\alpha(2).
```
For every $`\lambda_{2,*}<t<\log 2-\lambda_{2,*}`$,
```math
   \lim_{m\to\infty}-m^{-1}\log
        \Pr(B_m\ge 2^m e^{-tm})=\lambda_{2,*}.
```
The fixed degree-ten Salem number gives $`\lambda_{2,*}\le\log(1.18)`$ by the endpoint-count bound, so this includes the whole explicit interval $`(\log(1.18),\log2-\log(1.18))`$. The positive uniform value of $`\lambda_{2,*}`$ remains open. [Native endpoint-count and measure estimates](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

## Accidental alternatives and the modular fibers they can affect

Let $`P=2^{m-1}`$. The discriminant of the monic squarefree part of $`W`$ has logarithm $`O(m\log m)`$. Indeed its degree $`d`$ is at most $`m`$ and the Vandermonde bound gives $`|\mathop{\mathrm{disc}}|\le d^d M(W)^{2(d-1)}`$, with $`M(W)\le\sqrt m`$ by Parseval and Jensen. Constants and degree one cause no bad primes. At all but $`O(m\log(m)/P)`$ of the prime probability, this discriminant is prime to $`p`$, since each exceptional prime in the dyad costs at least $`\log P`$ and there are $`\asymp P/\log P`$ primes. At these good primes each eligible root of $`W`$ belongs to exactly one irreducible factor $`Q`$. That factor is noncyclotomic because every cyclotomic divisor has degree less than $`m`$ and its reduction has order at most $`m^{4/3}`$ for large $`m`$.

For any signed word $`V`$, a scalar root of the reductions of $`W,V`$ outside their rational gcd costs $`\log p`$ in a total budget $`O(m\log m)`$ over all primes and all such roots. This follows from Hadamard's inequality for a full rational rank minor of the Sylvester matrix and Smith normal form. For $`V=0`$ there are no accidental roots. Thus, at a good prime and any eligible root $`x`$ of $`Q`$, every $`U`$ with $`U(x)=A(x)`$ but $`Q\nmid U-A`$ costs a mark in this budget for $`V=U-A`$. Sum over the $`2^m`$ choices of $`U`$ and divide the total log charge by $`\log P`$ and the prime count. The expected sum of these excess list sizes over the good prime's eligible roots is $`O(2^m m\log(m)/P)`$. On bad primes use $`B_m-Z_p\le2^m`$. This proves the first assertion. [Sylvester budget for accidental common roots](how-much-common-agreement-three-words-can-collect-over-all-small-primes.md#a-deterministic-bound-on-accidental-common-roots-at-all-primes)

There is also a statement uniform over all endpoint residues of all matched multipliers for this fixed initial pair. At a good prime and an eligible root $`x`$ of $`Q`$, let $`M_v`$ be the mass of a width-$`m`$ fiber at residue $`v`$. Its native component masses $`\mu_z`$ are those of the native $`Q`$ endpoints reducing to $`v`$, so $`M_v=\sum_{z\mapsto v}\mu_z`$. Applying the same charge bound to a fresh difference $`U-U'`$, averaged over independent fair words, gives
```math
 E_p\!\left[{\boldsymbol1}_{\mathrm{good}}
       \sum_{x}\sum_v\left(M_v^2-\sum_{z\mapsto v}\mu_z^2\right)\right]
                         \ll m\log(m)/P .
```
The summand bounds $`M_v(M_v-\max_{z\mapsto v}\mu_z)`$ from below. For fixed $`0<2t<b<\log2`$, except on primes of probability at most $`\exp[-(\log2-b)m+O(\log m)]`$, every such $`v`$ of mass at least $`e^{-tm}`$ has a unique native component carrying at least $`1-e^{-(b-2t)m}`$ of its mass. The exceptional set includes the bad primes.

As an explicit exclusion, suppose the normalized $`\gcd(W,T^{\deg W}W(T^{-1}))`$ has only cyclotomic factors. Then every native factor that can be visible is nonreciprocal. Smyth's theorem bounds its logarithmic measure below by $`\log\theta`$, with $`\theta`$ the positive root of $`T^3-T-1`$. Its maximum endpoint mass is at most $`e^{-mI(\log\theta)}`$. Consequently for any fixed $`t<I(\log\theta)`$ such a prescribed pair has prime probability at most $`\exp[-(\log2-t)m+O(\log m)]`$ of a list of size $`2^m e^{-tm}`$. This applies to every signed host with at most three nonzero coefficients. For a trinomial $`T^u+cT^v+s`$ with $`c,s=\pm1`$, subtract $`s`$ times its reversal. The difference is $`c(T^v-sT^{u-v})`$. This has only roots of unity away from zero unless it vanishes identically, in which case the trinomial is $`T^{2v}\pm T^v+1`$ and is cyclotomic. The binomial and monomial cases follow directly. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Maximum-atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Why the two-word rate appears

For every real $`q\ge2`$ the moment $`\sum\mu_{m,\alpha}^q`$ is supermultiplicative in $`m`$. Indeed, concatenated endpoint probabilities are sums of products and $`(\sum_i b_i)^q\ge\sum_i b_i^q`$ for nonnegative $`b_i`$. Fekete's lemma gives the limit and the finite upper bound $`e^{-m\lambda_\alpha(q)}`$ for each moment.

If a native list reaches half of $`2^m e^{-tm}`$, its maximum-atom bound forces $`\log M(Q)`$ to be bounded in terms of $`t`$ for $`t<\log2`$. Indeed $`I`$ increases to $`\log2`$. There are $`\exp(o_t(m))`$ possible irreducible factors of bounded measure through degree $`m`$. Each contributes at most $`e^{-m\lambda_{2,*}}`$ to the unconditional probability of native pair agreement. Restricting to distinct strings costs only a factor $`1/(1-2^{-m})`$. The additive comparison and Markov at half the threshold show
```math
 \liminf_m -m^{-1}\log\Pr(B_m\ge2^m e^{-tm})
                    \ge \min(\lambda_{2,*},\log2-t).
```
For the reverse inequality choose fixed $`\alpha`$ with $`\lambda_\alpha(2)<t`$. Its fair pairs agreeing in fibers of mass below $`e^{-t' m}`$ contribute at most $`e^{-t'm}`$, for any $`\lambda_\alpha(2)<t'<t`$. The remaining pair probability therefore has exponent $`\lambda_\alpha(2)`$. Removing identical strings costs $`2^{-m}`$. A fixed positive fraction of sampled primes has an eligible reduction of this fixed unit. On such a prime the native fiber supplies at least $`2^m e^{-t' m}-2`$ other masks. Taking the infimum over the fixed sources proves the stated plateau. [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [Eligible reductions at fixed sources](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

## Several additional witnesses and fractional moments

For real $`s>0`$ write $`\lambda_{2+s,*}=\inf_\alpha\lambda_\alpha(2+s)`$. Whenever $`\lambda_{2+s,*}<\min(1,s)\log2`$, the normalized largest list satisfies
```math
          \lim_m -m^{-1}\log E[(2^{-m}B_m)^s]=\lambda_{2+s,*}.
```
In particular this gives the second and third raw moment exponents, since $`\lambda_{2+s,*}\le(1+s)\log(1.18)`$ using the fixed degree-ten unit. For integer $`s`$, the power counts ordered lists of $`s`$ additional witnesses, with repetitions allowed, all at the same multiplier selected by the original pair.

Indeed replacing $`B_m`$ by its visible native counterpart after normalization costs $`O_s(m\log(m)2^{-m})`$ in the moment for $`s\ge1`$, by Lipschitz continuity on $`[0,1]`$. For $`0<s<1`$ the cost is at most $`O(m\log(m)2^{-m})^s`$ by Hölder continuity and Jensen. Above a fixed Mahler cutoff $`H_0`$, every native list has normalized size at most $`e^{-m I(H_0)}`$. Choose $`H_0`$ so large that $`sI(H_0)>\lambda_{2+s,*}`$. Below this cutoff, sum over the subexponential catalogue: the contribution from pair agreement at $`Q`$, weighted by the $`s`$th power of its native endpoint mass, is exactly $`\sum_z\mu_{m,Q}(z)^{2+s}`$ before conditioning on distinct strings. Use the finite-width moment upper bound to obtain the required upper estimate.

In the other direction, for a fixed $`\alpha`$ near the infimum, retain its positive-density eligible reduction primes. Removing identical base words costs at most $`2^{-m}`$, and subtracting the two sampled words from the native list costs $`O_s(2^{-\min(1,s)m})`$ after normalization in the $`s`$th power. The strict exponent condition makes both errors negligible. Letting the fixed source approach the infimum proves the formula.

## A disjoint-window formula at smaller thresholds

For a fixed $`\alpha`$ let
```math
 h_{\infty,\alpha}=\lim_m-m^{-1}\log\|\mu_{m,\alpha}\|_\infty,\qquad
 J_\alpha(t)=\sup_{s\ge0}\{\lambda_\alpha(2+s)-st\}.
```
The first limit exists by supermultiplicativity of the largest mass. For all $`t>h_{\infty,\alpha}`$ the exact exponent for a fair pair to agree in a native fiber of mass at least $`e^{-tm}`$ is $`J_\alpha(t)`$. Write this pair probability as $`A_m(t)`$. The upper bound on $`A_m(t)`$ is immediate from $`A_m(t)\le e^{stm}\sum_z\mu_m(z)^{2+s}`$.

For the lower bound use many disjoint blocks of fixed width $`\ell`$. Give their common endpoints a prescribed empirical distribution $`\nu`$ on the finite block support. The log reciprocal cost per digit of sampling such pairs is, up to a vanishing error as the number of blocks grows,
```math
   C_\ell(\nu)=\ell^{-1}\sum_z\nu_z\log(\nu_z/\mu_\ell(z)^2).
```
This is the multinomial count times the product of the probabilities $`\mu_\ell(z)^2`$ of the required per-block coincidences. The combined word endpoint has mass at least the product of the block masses. Thus its log reciprocal mass per digit is bounded by $`T_\ell(\nu)=-\ell^{-1}\sum_z\nu_z\log\mu_\ell(z)`$. Any leftover block of length below $`\ell`$ may be set to zero in both words at bounded cost for fixed $`\ell`$.

For $`u`$ strictly above the smallest block value of $`T_\ell`$, minimizing $`C_\ell`$ over $`T_\ell\le u`$ gives
```math
        \sup_{s\ge0}\left\{-\ell^{-1}\log\sum_z\mu_\ell(z)^{2+s}-s u\right\}.
```
This follows by the finite entropy variational identity, with an interior feasible point for the inequality constraint. The finite-block log moment functions converge locally uniformly in $`s`$ by Fekete and their common Lipschitz constant $`\log2`$, since every positive block mass is at least $`2^{-\ell}`$. At any $`u>h_{\infty,\alpha}`$ the maximizing parameters are bounded uniformly for all large $`\ell`$. In fact evaluating the sum at a largest atom bounds the expression above by $`(2+s)(-\ell^{-1}\log\|\mu_\ell\|_\infty)-s u`$, whose slope stays strictly negative. The finite infima thus converge to $`J_\alpha(u)`$. Choose $`h_{\infty,\alpha}<u<t`$ to absorb rounding the empirical distribution to a type and the bounded tail. First let the number of blocks and then $`\ell`$ tend to infinity. Finally increase $`u`$ to $`t`$, using continuity of the finite convex function $`J_\alpha`$ above $`h_{\infty,\alpha}`$. This proves the rate, including endpoint laws with nondifferentiable moment exponents.

Put $`J_*(t)=\inf_\alpha J_\alpha(t)`$ and $`h_{\infty,*}=\inf_\alpha h_{\infty,\alpha}`$. For $`h_{\infty,*}<t<(\log2)/3`$ the modular list event has exponent $`J_*(t)`$ at every continuity point of this nonincreasing function. More explicitly its limiting lower negative log rate is at least $`J_*(t+)`$, and its limiting upper negative log rate is at most $`J_*(t-)`$. For the upper probability bound repeat the catalogue argument using $`A_m(t+\epsilon)\le e^{-mJ_\alpha(t+\epsilon)}`$, absorbing the factor two at the threshold. The accidental contribution has rate $`\log2-t`$. For any $`u>h_{\infty,*}`$, a fixed source with $`h_{\infty,\alpha}<u`$ gives $`J_*(u)\le2h_{\infty,\alpha}\le 2u`$, by sampling its heaviest endpoint. Thus $`J_*(t\pm)\le2t<\log2-t`$. For the lower probability bound choose $`u<t`$ and fixed $`\alpha`$ with $`J_\alpha(u)`$ near $`J_*(u)`$. A finite value of $`J_\alpha(u)`$ implies $`h_{\infty,\alpha}\le u`$, since $`\lambda_\alpha(2+s)\ge(1+s)h_{\infty,\alpha}`$. Apply the fixed-source result at an intermediate threshold $`u'<t`$ strictly above $`u`$. Its probability exponent is at most $`J_\alpha(u)`$, and the negligible identical-pair probability and visibility argument work as before. Let $`u\uparrow t`$. These bounds do not assume any uniform rate of convergence across number fields.

If $`t<h_{\infty,*}`$, there are no native fibers of the indicated mass for large $`m`$, even after halving the threshold. Indeed $`\|\mu_{m,\alpha}\|_\infty\le e^{-m h_{\infty,\alpha}}`$. The modular upper bound then has rate at least $`\log2-t`$ from the conditional accidental-list estimate alone.
