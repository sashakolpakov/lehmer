# What controls the first moment of the largest multiplicative class

Use the original-width count $`W_{p,s}(u)`$ of the largest bounded-rank collection of slow binary multipliers divided by $`n=\lfloor\log_2p\rfloor`$. Fix $`s`$ and a sufficiently small positive rate $`u`$ as in the fractional-moment theorem. Write $`N=\lfloor\log_2(2X)\rfloor`$ on the dyad $`X<p\le2X`$. For dyadic $`d=1,2,4,\ldots`$, let $`L_d\ge1`$ bound the number of possible algebraic seed values in the stable-degree range $`[d,2d)`$, including conjugates, over all primes. The earlier height bounds give $`\ln L_d=O_u(d)`$. The following estimate keeps its actual size:

```math
  \mathbb E_X W_{p,s}(u)\ll_{s,u}
     1+\sum_{d\le(\ln N)^2}
      \frac{(\ln(2d))^{C_s}}{d}\,
            \min\big(\ln(2N),\ln(2d L_d)\big).                         \tag{1}
```

Here and below the sums over $`d`$ are dyadic. In particular the first prime mean is $`O_{s,u}((\ln\ln(3N))^{C_s+1})`$. A sufficient condition for a bounded first mean and for convergence in first mean after truncating the stable degrees is

```math
           \sum_d \frac{(\ln(2d))^{C_s}}{d}\ln(2dL_d)<\infty .         \tag{2}
```

For example $`\ln L_d=O(d^{1-\epsilon})`$ for a fixed $`\epsilon>0`$ suffices. One may use the number of possible stable norm polynomials in place of $`L_d`$ inside (2): each has at most $`2d`$ conjugates and each permits polynomially many in $`\ln(2d)`$ torsion phases. The condition need only count stable norms that occur at the chosen rate. Their current unconditional arithmetic catalogue bound leaves (2) open. [Definition of the finite statistic, rank detection and the two catalogue bounds](how-many-slow-multipliers-can-lie-in-a-subgroup-of-bounded-rank.md)

## Relative degrees for a composite power

Let $`\gamma`$ be one of the nontorsion seed units in this bin, $`K=\mathbb Q(\gamma)`$, $`D=[K:\mathbb Q]\ll d(\ln(2d))^4`$ and $`H=\ln M(\gamma)\ll(\ln(2d))^4`$. Set $`A=K\mathbb Q^{\mathrm{ab}}`$. For every positive integer $`m`$ and every $`\alpha^m=\gamma`$, put $`b=[A(\alpha):A]`$. As all roots of unity lie in $`A`$, the extension is cyclic, acting on $`\alpha`$ by a subgroup of order $`b`$ in the $`m`$th roots of unity. Hence $`b\mid m`$ and $`\alpha^b\in A`$. Over $`\mathbb Q^{\mathrm{ab}}`$ the degree of $`\alpha^b`$ is at most $`D`$. The relative height bound over abelian extensions of the rationals, applied at a finite abelian level attaining that relative degree, gives

```math
          \frac bm\frac HD=h(\alpha^b)
                   \gg\frac1{D(\ln(2D))^4},\qquad
          m/b\le B_d\ll_u (1+\ln(2d))^8 .                              \tag{3}
```

The implied constant is independent of both the seed and the exponent. [Amoroso and Delsinne, Theorem 1.3](https://www.esi.ac.at/preprints/esi1848.pdf#page=4)

For any $`j`$ divisible by $`m`$, the degree of $`\alpha`$ over $`K(\zeta_j)`$ is at least $`b\ge m/B_d`$, and its degree over $`K`$ is at most $`m`$. Thus for $`E=K(\alpha)=\mathbb Q(\alpha)`$,

```math
             [E(\zeta_j):E]\ge
              \frac{[K(\zeta_j):K]}{B_d}
                       \ge\frac{\varphi(j)}{D B_d}.
```

Every irreducible factor of $`P_\gamma(T^m)`$, with $`P_\gamma`$ the minimal polynomial, has degree at least $`Dm/B_d`$: conjugate a root so its $`m`$th power equals $`\gamma`$ and use base change to $`A`$. There are at most $`B_d`$ factors in all.

Put $`Y=N/(\ln N)^{10}`$ and suppose $`d\le(\ln N)^2`$. For $`j\le N`$ let $`S_p(j;\gamma)`$ count the scalar roots $`x`$ of $`P_\gamma`$ with $`j\mid(p-1)/\mathrm{ord}_p(x)`$. For every divisor $`m\mid j`$ with $`m\le Y`$,

```math
           \mathbb E_X S_p(j;\gamma)
               \ll\frac{D B_d^2}{m\varphi(j)} .                         \tag{4}
```

Each such $`x`$ supplies $`m`$ distinct roots of $`P_\gamma(T^m)`$. The prime $`p`$ exceeds $`m`$ and the absolute discriminant of $`P_\gamma`$ for all sufficiently large dyads, since the latter has logarithm $`O(D(\ln(2D)+H))=o(\ln X)`$. Thus the reductions are squarefree. The roots supply distinct degree-one primes in the factor fields, splitting in the indicated relative cyclotomic extensions. The log discriminants of these fields are $`O(mD(\ln(2mD)+H))`$ by the coefficient-free discriminant inequality, since each factor has log measure at most $`H`$. The logs of the cyclotomic conductor norms are at most $`mD\ln j`$. Both bounds, and the field degrees times their log degrees, are $`o(\ln X)`$ in the stated range. Apply the abelian identity-class Brun–Titchmarsh theorem to each field with its relative degree bound; then divide the prime-ideal count by $`m`$. This gives (4). [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1606.09238#page=3) · [The two-parameter cyclotomic prime-ideal count](../../solved-conjectures/research/lehmer-mahler-measure/how-many-exceptional-multipliers-come-from-power-preimages.md#the-prime-mean-through-every-fixed-power-of-the-logarithm)

## Bounding the whole subgroup-index divisor

At a retained prime, within any admissible set the number of seed values in the bin is $`O_{s,u}((\ln(2d))^{C_s})`$. The normalized number of marks from each one is at most the count of divisors of its subgroup index through $`N`$, divided by $`d`$. All conjugates of every possible seed already occur in the global catalogue. It is enough to bound the mean of the maximum of this divisor count over catalogue roots. The elementary estimate $`\sum_{j\le z}1/\varphi(j)\ll\ln(2z)`$ follows by expanding $`j/\varphi(j)=\sum_{h\mid j}\mu(h)^2/\varphi(h)`$ and using convergence of $`\sum_h 1/(h\varphi(h))`$. Rational Brun–Titchmarsh gives the same log upper bound for the mean of the number of $`j\le z`$ dividing $`p-1`$, uniformly for $`z\le N`$.

Every divisor $`j\le N`$ having a prime factor $`q>Y`$ can be removed at total mean cost $`o(1)`$ in the maximum. Indeed discard the divisors themselves, and use

```math
     \sum_{Y\lt q\le N}\sum_{v\le N/q}\frac1{\varphi(qv)}
       \ll\sum_{Y\lt q\le N}\frac{\ln(2N/q)}{q}
       \ll\frac{(1+\ln\ln N)^2}{\ln N}.
```

Here $`q`$ runs over primes, $`\varphi(qv)\ge\varphi(q)\varphi(v)`$, and the reciprocal prime sum on this interval follows by partial summation from the prime counting upper bound.

Let $`G_d=C_u d(1+\ln(2d))^{20}L_d`$ dominate the sum of the numerators of (4) over the catalogue. Increase the fixed constant so $`G_d\ge2`$ and write $`M=G_d^3`$. When $`G_d>Y^{1/10}`$, $`\ln N\ll\ln(2dL_d)`$, so simply use the bound for all divisors of $`p-1`$. Otherwise count all $`j\le M`$ the same way at cost $`O(\ln(2d L_d))`$. For $`M<j\le Y`$ take $`m=j`$ in (4), and sum over the entire catalogue. The mean cost is at most $`O(G_d\ln(2M)/M)=O(1)`$ by partial summation of the reciprocal totients. For $`Y<j\le N`$ with no prime above $`Y`$, there is a divisor $`\sqrt Y\le m\le Y`$. A prime factor in that interval suffices. If all are smaller, multiply successive factors with their multiplicities until the product first reaches $`\sqrt Y`$. Use this divisor in (4) for a remaining cost $`O(G_d\ln(2N)/\sqrt Y)=o(1)`$ uniformly.

This proves a first mean $`O(\min(\ln(2N),\ln(2d L_d)))`$ for the maximum index-divisor count through $`N`$ when $`d\le(\ln N)^2`$. Larger degrees contribute $`o(1)`$ to the mean of the normalized rank statistic: bound every index-divisor count by the divisor count of $`p-1`$ through $`N`$, and use $`\ln(2N)\sum_{d>(\ln N)^2}(\ln(2d))^{C_s}/d=o(1)`$. The finite rank-test exceptional primes contribute $`o(1)`$ to the first mean by the polynomial bound for each such maximum. This proves (1) and the truncation assertion in (2). Under the unconditional exponential catalogue bound, split the dyadic sum in (1) at $`d=\ln N`$ to obtain the stated unconditional estimate.

## Why truncating divisors of the ambient group reaches a real endpoint

Even with one allowed seed per bin and no logarithmic packing loss, replacing its index by the entire ambient order can give a divergent first mean. Fix $`c>0`$. At primes use the majorant

```math
       \max_{d=1,2,4,\ldots,2^J}
            \frac1d\#\{j\le e^{cd}:j\mid p-1\}.
```

Its limiting prime mean at fixed $`J`$ tends to infinity as $`J\to\infty`$. This concerns the majorant itself; the actual seed at the prime must still realize the divisors in its own index.

Let $`a`$ be a Haar-random element of $`\widehat{\mathbb Z}^{\times}`$ and put $`D(M)=\#\{j\le M:a\equiv1\pmod j\}`$. Every fixed finite maximum has the same mean in this model as its limiting dyadic prime mean, by the prime number theorem in the finitely many progressions modulo the joint least common multiple. Moreover $`\mathbb E D(M)=\sum_{j\le M}1/\varphi(j)\ge\sum_{j\le M}1/j\ge\ln M`$. For $`0<r<1`$, bound $`D(M)`$ by the divisor count of the part of $`a-1`$ supported on primes through $`M`$. The independent prime valuations have $`\Pr(v_q(a-1)\ge t)=1/\varphi(q^t)`$ for $`t\ge1`$. Their Euler product for the $`r`$th moment is $`O_r((\ln(2M))^{2^r-1})`$ by expansion at each prime. Thus along $`d=2^j`$ the variables $`D(e^{cd})/d`$ tend to zero almost surely by Markov's inequality and Borel–Cantelli, since $`2^r-1-r<0`$. If their supremum had finite first mean, dominated convergence would force their means to tend to zero, contradicting the lower bound $`c`$. Monotone convergence of the finite maxima proves the assertion.

## A bounded first moment from the conjugate radii

For a stable norm $`\eta`$ of even degree $`D`$ put

```math
     V(\eta)=\sum_{z\text{ conjugate to }\eta}
                        \max\{1,|z|^{D/2}\}.
```

At the fixed small measure cap its polynomial is reciprocal by Smyth's theorem. For any fixed $`0<\epsilon<1/2`$, the restriction $`V(\eta)\le D^{3/2-\epsilon}`$ gives (2). Hence the largest bounded-rank subset of these marks has bounded uncapped first prime mean, and removing all bounded stable degrees leaves a contribution tending to zero in first mean. This includes the simpler sufficient bound $`\ln\max_z|z|\le(1-2\epsilon)(\ln D)/D`$. In the radius restriction the maximum is over the conjugates of the stable norm. [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

Here is the counting estimate. For $`D\le V_*\le D^{3/2-\epsilon}`$, the number of monic reciprocal integer polynomials of degree $`D`$ whose roots, counted with multiplicity, satisfy $`\sum_i\max(1,|z_i|^{D/2})\le V_*`$ has logarithm at most

```math
                    O\big(V_*^{2/3}(\ln(2D))^{4/3}\big).                \tag{5}
```

It is enough to encode the first $`D/2`$ power sums $`S_j=\sum_i z_i^j`$ to errors less than $`j/3`$. Indeed for monic integer polynomials whose preceding coefficients agree, Newton's identities give that the difference of the next power sums is a multiple of $`j`$. If both estimates arise from one encoding, it has absolute value below $`2j/3`$ and hence vanishes. Induction gives equality of all first-half coefficients, after which reciprocity determines the rest. Dubickas uses this power-sum separation for polynomials with integral Mahler measure. The estimate here uses sampling with weights that allow roots on both sides of the circle. [Dubickas, separation of power sums in Section 4](https://nyjm.albany.edu/j/2024/30-37p.pdf#page=10)

Let $`K=\lceil V_*^{2/3}(\ln(2D))^{1/3}\rceil`$. For every sufficiently large $`D`$, $`K<D/2`$. Store the exact integer power sums through $`K`$ using $`O(K\ln(2D))`$ bits because $`|S_j|\le V_*`$. For each of $`h=\lceil C(V_*/K)^2\ln(2D)\rceil`$ independent draws, take root $`z_i`$ with probability $`w_i/V_*`$ where $`w_i=\max(1,|z_i|^{D/2})`$, and a dummy with the unused probability. The dummy contributes zero. At each $`j\le D/2`$ the real part of $`z_i^j/w_i`$ lies in $`[-1,1]`$ and its expectation, including the dummy, is $`S_j/V_*`$. Hoeffding's inequality and a union bound give a sample for which multiplying the empirical means by $`V_*`$ approximates all the traces within $`K/8`$, for an absolute sufficiently large $`C`$.

Store each sampled root's real and imaginary parts and the weight $`1/w_i`$ on a grid of mesh $`D^{-10}`$, or store a dummy flag. This costs $`O(\ln(2D))`$ bits per draw. The rounding adds less than one to any trace approximation for large $`D`$: $`\max_i|z_i|\le V_*^{2/D}`$, so every power through $`D/2`$ at the original and rounded roots has magnitude at most $`2V_*`$, and telescoping bounds its perturbation by $`O(DV_*D^{-10})`$. Multiplying the averaged error by $`V_*`$ still gives $`o(1)`$. The stored approximation now has error less than $`j/3`$ for $`j>K`$. Finally $`h=O(K)`$, proving (5). Finite small degrees only change its implicit constant.

Taking $`V_*=D^{3/2-\epsilon}`$ in (5), summing over degrees in a bin and counting the torsion phases gives $`\ln(2dL_d)\ll_\epsilon d^{1-2\epsilon/3}(\ln(2d))^{4/3}`$ for the restricted catalogue. This is summable with the weights in (2).

## Higher prime moments for a sparse catalogue

Fix any real $`a>0`$ and set $`\lambda_a=2^a-1`$. Suppose the catalogue in each dyadic stable-degree range satisfies $`\ln(2dL_d)\le d^{\alpha+o(1)}`$, where $`\alpha\ge0`$ is fixed. If

```math
                                \alpha(2^a-1)\lt a,                       \tag{6}
```

the normalized maximum supported on this catalogue has bounded ordinary $`a`$th prime mean. After deleting the marks of stable degree below $`D_0`$, its $`a`$th prime mean tends to zero as $`D_0\to\infty`$ after the dyadic upper limit. In particular any catalogue with exponent strictly below $`2/3`$ gives bounded second moment and hence bounded variance. For Salem lines the stable norm catalogue has logarithm $`O_M(\sqrt{d\ln(2d)})`$, giving $`\alpha=1/2`$. Thus its normalized maximum has bounded second moment, and indeed bounded moments for every $`a>0`$ satisfying $`2^a<2a+1`$. The same statement holds with a fixed bound on both the numbers of expanding and contracting conjugates of the primitive stable generator. [Squarefree polynomial count (7)](counting-bounded-mahler-polynomials-after-setting-aside-the-largest-conjugates.md#a-sharper-count-from-the-discriminant-for-squarefree-polynomials)

More precisely put $`w_d=(\ln(2d))^{C_s}/d`$. It suffices that

```math
 \sum_d w_d\,[\ln(2d L_d)]^{\lambda_a/a}<\infty
                  \quad(a\ge1),\qquad
 \sum_d w_d^a[\ln(2d L_d)]^{\lambda_a}<\infty
                  \quad(0\lt a\lt1).                                     \tag{7}
```

This includes logarithmic savings that make (7) summable at equality in (6). The statement applies to the actual uncapped count; its finite rank-test exceptions have vanishing contribution as before. For catalogue restrictions defined on the retained primes one can use any convention on the exceptions bounded by the unrestricted finite rank maximum.

To prove it, write $`U_Z=\prod_{q\le Z}(1+v_q(p-1))`$ over primes. For every fixed real $`b>0`$ the divisor Euler expansion gives

```math
                              \mathbb E_X U_Z^b\ll_b(\ln(2Z))^{2^b-1}
                                       \qquad (2\le Z\le N).              \tag{8}
```

Indeed the local weights $`g_b(q^h)=(h+1)^b-h^b`$ are nonnegative and polynomially bounded in $`h`$ at fixed $`b`$. The ordinary Euler factors with reciprocal totient weights have linear term $`(2^b-1)/(q-1)`$ and total higher terms $`O_b(q^{-2})`$. The integer-count tail above $`X^{1/3}`$ still decays exponentially in $`\ln X/\ln N`$ after inserting the factor $`(h/X^{1/3})^{1/\ln N}`$ in the divisor sum: the tilted Euler factors have logs $`O_b(1/q)`$ away from bounded primes, since $`q^{1/\ln N}\le e`$. This gives (8) by the same two ranges as in the proof for fractional powers. [Short-divisor expansion and its tail](how-many-slow-multipliers-can-lie-in-a-subgroup-of-bounded-rank.md#fractional-moments-of-the-smooth-part-of-the-divisor-count)

Choose an integer $`k\ge\max(1,a)`$, a constant $`b_0>\lambda_a/a`$, and $`Y=N/(\ln N)^C`$ with fixed $`C>b_0+5`$. For all bins $`d\le(\ln N)^{b_0}`$, (4) remains valid for $`j\le N^k`$ and $`m\mid j`$, $`m\le Y`$. Indeed the log of the conductor norm is at most $`kmD\ln N`$ and $`D\ll d(\ln(2d))^4`$; the other discriminant and degree bounds are the same. Thus all parameters are $`o(\ln X)`$ for these choices of $`C,b_0,k`$.

Let $`B_{\mathrm{large}}`$ count the divisors $`j\le N`$ of $`p-1`$ with a prime factor in $`(Y,N]`$. Each such prime $`q`$ leaves a cofactor at most $`N/Y`$, giving $`B_{\mathrm{large}}\le\omega\,U_{N/Y}`$ with $`\omega=\#\{q:Y<q\le N,\ q\mid p-1\}`$. Every fixed positive integer moment of $`\omega`$ is $`O_k((1+\ln\ln N)/\ln N)`$ when the implied constant is taken for that moment order. To see this, expand into factorial moments; for any fixed number $`j`$ of distinct primes the modulus is at most $`N^j<X^{1/2}`$, so rational Brun–Titchmarsh bounds the factorial moment by $`O_j((\sum_{Y<q\le N}1/(q-1))^j)`$. By Cauchy–Schwarz and (8) at $`Z=N/Y`$, $`\mathbb E_X B_{\mathrm{large}}^k=o_k(1)`$, since any power of $`\ln\ln N`$ grows more slowly than $`\sqrt{\ln N}`$.

Consider the maximum divisor count of the actual scalar seed indices in one bin. Keep $`G_d`$ and $`M=G_d^3`$ from the composite-power estimate above. If $`G_d>Y^{1/10}`$, the $`L^a`$ quantity $`(\mathbb E_X U_N^a)^{1/a}`$ already has the required bound because $`\ln N\ll\ln(2dL_d)`$. Otherwise the divisors $`j\le\min(M,N)`$ are bounded in count by $`U_{\min(M,N)}`$. For the remaining terms with $`M<j\le N`$ and all prime factors at most $`Y`$, bound the $`k`$th power of the maximum of their counts by the sum of the $`k`$th powers over all catalogue roots at this prime. In the expansion for each individual index, a tuple of $`k`$ divisors has least common multiple $`h>M`$, with $`h\le N^k`$ and all its prime factors at most $`Y`$. The number of ordered tuples at each $`h`$ is at most $`g_k(h)=(\tau^k*\mu)(h)`$, which counts all unrestricted divisor tuples of least common multiple $`h`$. For $`M<h\le Y`$ insert $`m=h`$ in (4). Summing over the catalogue costs at most

```math
          O_k\left(G_d\sum_{h>M}\frac{g_k(h)}{h\varphi(h)}\right)
                        =O_k(1).
```

Here $`g_k(h)\le\tau(h)^k\ll_k h^{1/4}`$ and $`h/\varphi(h)\ll h^{1/4}`$ suffice since $`M=G_d^3`$. For $`Y<h\le N^k`$ use a divisor $`\sqrt Y\le m\le Y`$ as above. The cost is at most $`O_k(G_dY^{-1/2}(\ln(2N))^{2^k-1})=o(1)`$, since summing $`g_k(h)/\varphi(h)`$ through $`N^k`$ is bounded by its Euler product over primes through $`N^k`$. This controls the $`k`$th moment of the entire middle part, uniformly in every applicable bin.

Combining the three divisor ranges gives, for the maximum count in each such bin, an $`L^a`$ bound $`O_a([\min(\ln(2N),\ln(2dL_d))]^{\lambda_a/a})`$. The ambient estimate (8) always supplies the $`\ln(2N)`$ choice. Multiply by $`w_d`$ and apply Minkowski's inequality for $`a\ge1`$, or use subadditivity of the $`a`$th power for $`a<1`$. All bins above $`(\ln N)^{b_0}`$ together have the pointwise bound $`O_{s,u}(U_N\sum_{d>(\ln N)^{b_0}}w_d)`$, which tends to zero in $`L^a`$ by (8) and the choice of $`b_0`$. This proves (7), including its assertion on the tail of the stable degrees. Geometric summation gives (6).

The strict inequality in (6) has an exact interpretation for the ambient-order majorant. In the preceding Haar model, for every fixed real $`a>0`$ one has

```math
                         \mathbb E D(M)^a\asymp_a(\ln(2M))^{2^a-1}.
```

The upper bound follows from the prime Euler product. For the lower bound, tilt the Haar law by $`U_Z^a/\mathbb E U_Z^a`$ for $`Z=M^{c_a}`$. Its normalization is $`\asymp_a(\ln(2Z))^{2^a-1}`$, since the exact Euler factors have the same linear terms as in (8). Under the tilted law the mean of $`v_q(x-1)`$ is $`O_a(1/q)`$: expand the numerator with the tail probabilities $`1/\varphi(q^j)`$ and polynomial weights in $`j`$, and use that the local normalization is at least one. Hence the mean log of the full $`Z`$-smooth part of $`x-1`$ is $`O_a(\ln(2Z))`$. Choose $`c_a>0`$ sufficiently small so Markov's inequality gives tilted probability at least one half that this smooth part is at most $`M`$. On that event all its divisors count, so $`D(M)\ge U_Z`$. Undo the tilt to obtain the lower bound.

Consequently for $`\alpha>0`$ and $`M=\exp(d^\alpha)`$, the supremum over dyadic $`d`$ of $`D(M)/d`$ has infinite $`a`$th mean whenever $`\alpha(2^a-1)\ge a`$. In the strict direction the individual means already grow without bound. At equality, take $`0<c<a`$. Strict increase of $`(2^t-1)/t`$ gives $`\alpha(2^c-1)<c`$. Markov's inequality and the geometric sum over dyadic $`d`$ then force $`D(M)/d\to0`$ almost surely. Integrability of the $`a`$th power of the supremum would contradict the lower bound on the individual $`a`$th means. The finite maxima again have exactly the limiting prime means of the corresponding finite congruence tests. This sharpness concerns replacing all subgroup indices by the full order $`p-1`$.
