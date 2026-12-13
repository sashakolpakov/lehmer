# The worst primitive relation count at high-order prime multipliers

Count signed relations once up to translation and overall sign: the least exponent is zero and its sign is positive. A relation is primitive when no nonempty proper subsum with the assigned signs vanishes. Let $B_t(\alpha)$ be the number of normalized primitive patterns of weight $t$ at a nontorsion algebraic unit $\alpha$, with no restriction on the exponents. Put

```math
 C_{\rm alg}=\sup_{\alpha,\,t\ge2} B_t(\alpha)^{1/(t-1)}.
```

At a prime $p$, use $n=\lceil\log_2 p\rceil$. Count the patterns on $[0,n)$ at $x\in\mathbb F_p^\times$, giving each pattern weight $1-s/n$, where $s$ is its largest exponent minus its smallest. Denote this count by $\overline B_{t,n}(x)$. For each prime take the maximum of $\overline B_{t,n}(x)^{1/(t-1)}$ over $t\ge2$ and marks of order greater than $\sqrt p/(\ln p)^2$. Let $C_{\rm prime}$ be the infimum of the constants $K$ for which the primes with maximum greater than $K$ have relative density zero; use infinity if no such $K$ exists. Then

```math
                        C_{\rm prime}=C_{\rm alg}>27/5 .
```

The same equality holds for unweighted counts. At full width one may replace the order cutoff by $n$, or by $n^{1-e_n}$ for any $e_n\ge0$ tending to zero, after removing a set of primes of relative density zero. At a fixed cutoff $n^a$ with $0<a<1$, two-term relations alone make the count base infinite. The equality above allows both sides to be infinite and applies regardless of the size of the binary support. [Proof of the order threshold](the-order-cutoff-for-full-width-primitive-relation-counts.md).

## A prime-divisor estimate weighted by the number of witnesses

For $X=2^{n-1}$ work on $X<p<2X$. Write $B$ for the **unweighted** number of primitive modular patterns at a chosen weight $t$. Fix $K>L>0$. Apart from at most

```math
        O_{K,L}\!\left(n^{O(1)}(1+2/K)^{2n}\right)                 \tag{1}
```

primes, the following holds at every mark of order greater than $2n^2$ and every $2\le t\le n$ with $B>K^{t-1}$. There is a single monic irreducible nontorsion unit polynomial $P$ with $P(x)=0$ modulo $p$ such that **more than** $L^{t-1}$ of these particular primitive patterns are divisible by $P$ over $\mathbb Z$. They remain primitive at every complex root of $P$, since a vanishing proper subsum there would reduce to zero at $x$. The exceptional exponent in powers of $X$ is $2\log_2(1+2/K)+o(1)$, strictly less than one for $K>2(1+\sqrt2)$.

To prove (1), choose one failing mark and weight per exceptional prime. From every witnessed polynomial $F$ choose one irreducible factor $P_F$ reducing to zero at the mark. Both end coefficients of $F$ are units, so its factors can be taken monic integral with unit constant. A cyclotomic factor of degree $d\le n$ has order at most $2d^2$, since $\varphi(q)\ge\sqrt{q/2}$ by the prime-power product formula. The order of its reduction divides its cyclotomic order. Thus every selected factor is nontorsion. More generally it suffices that $`\varphi(\mathop{\mathrm{ord}}_p x)>n-1`$, since divisibility of positive integers implies divisibility of their totients.

If the conclusion fails, each $P_F$ divides at most $L^{t-1}$ witnessed polynomials $G$. There are at least $B(B-L^{t-1})\ge(1-L/K)K^{2(t-1)}$ ordered pairs $(F,G)$ for which $`\mathop{\mathrm{Res}}(P_F,G)`$ is nonzero and divisible by $p$. A given pair of patterns costs at most polynomially many dyadic primes, even permitting all factors of $F$ as choices for $P_F$. Indeed $\deg P_F<n$, $M(P_F)\le M(F)\le t$, and

```math
             \ln|\mathop{\mathrm{Res}}(P_F,G)|
              \le(\deg P_F)\ln t+(\deg G)\ln M(P_F)\le 2n\ln t
```

whenever the resultant is nonzero. There are at most $n$ choices of factor per $F$. The total number of candidate normalized patterns is $2^{t-1}\binom{n-1}{t-1}$. Summing the squared candidate count divided by $K^{2(t-1)}$ over the possible weights costs at most $(1+2/K)^{2(n-1)}$, by the binomial theorem and positivity. This proves (1) for all marks simultaneously. Common factors of $F$ and $G$ away from the chosen mark cause no difficulty.

## Why the sieve threshold disappears from the final equality

For any finite $K>C_{\rm alg}$ with $K>2(1+\sqrt2)$ take $C_{\rm alg}<L<K$ in (1). The exceptional count is a power saving on every dyad. The resulting relative-density-zero assertion also holds for the smaller weighted counts. In the other direction, take $K<C_{\rm alg}$ and choose a unit and a finite collection of $B>K^{t-1}$ primitive patterns witnessing it. At every completely split prime of the unit's splitting field, these patterns reduce at any marked root. After removing the finitely many prime divisors of the norms of their nonzero proper subsums they are still primitive. Their translation weights tend to one. The splitting primes have positive density. The primes at which a reduction has order at most $\sqrt p/(\ln p)^2$ have density zero: on the dyad, take $U=2\sqrt X/(\ln X)^2$ and sum the log norms of $\alpha^j-1$ for $1\le j\le U$. This sum is $O_\alpha(U^2)$, and division by $\ln X$ bounds the number of dyadic prime divisors. Thus a set of positive lower relative density crosses $K$ even at the larger order cutoff. [Splitting-prime argument and norm bound, proof of Theorem 4](https://arxiv.org/pdf/1810.13363#page=4).

It remains to put $C_{\rm alg}$ above the numerical threshold in (1). At Lehmer's Salem number $\lambda$ there are no primitive patterns of weights at most four and exactly six at weight five. For the latter, the finite list follows from the gap norm and an exhaustive integer enumeration. Suppose all counts were at most $c^{t-1}$ for $c=27/5$. The signed-return collision inequality with parameter $z=51/500$ would give the following lower bound on normalized log binary support at every width.

```math
       \ln(1+2z)-12z^5-\frac{2z(cz)^5}{1-cz}.
```

Indeed the positioned weight-$`t`$ count is at most $n B_t(\lambda)$ and $\ln(1+2z^t)\le2z^t$. The embedding box bound gives asymptotic log support per site at most $\ln\lambda$. Put $v=11763/10000$ and $a=1-v/(1+2z)=277/12040$. Lehmer's polynomial is positive at $v$ and has its unique root greater than one at $\lambda$, so $\lambda<v$. Since $-\ln(1-a)\ge a+a^2/2$, the displayed lower bound exceeds $\ln v$ by at least

```math
         a+a^2/2-12z^5-2z(cz)^5/(1-cz)>1/10000 .
```

The last comparison is rational. This contradiction proves $C_{\rm alg}>27/5>2(1+\sqrt2)$ and finishes the equality, including the infinite case. [Primitive collision inequality](../2026-12-09/the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md) · [Six minimal patterns and the enumeration proof](the-sharp-random-block-threshold-for-an-ordinary-binary-collision.md#the-two-numerical-intensities-at-lehmers-number).

## A power saving at the order cutoff for binary subset sums

Let $q$ be the order of $x$. Use the precise cutoff $q\ge (\log_2 p)\log_2\log_2\log_2 p$ from the finite-field formulation and put $m=\lfloor n/2\rfloor$. For every sufficiently large prime this gives $\varphi(q)>m$. Indeed $q/\ln\ln q$ is eventually increasing. The bound $\varphi(q)\ge(e^{-\gamma}-o(1))q/\ln\ln q$ therefore gives $\varphi(q)\ge(e^{-\gamma}/\ln2-o(1))n$, whose leading coefficient exceeds $1/2$. Thus no cyclotomic polynomial of degree less than $m$ vanishes at $x$ modulo $p$. [Finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3) · [Rosser and Schoenfeld, Theorem 15](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf).

Suppose $C_{\rm alg}$ is finite. Fix $K>C_{\rm alg}$ and choose $L$ strictly between them. At width $m$ the proof of (1) has the same polynomial prefactor and uses $(1+2/K)^{2m}$ in place of $(1+2/K)^{2n}$. A rich nontorsion source is impossible by the definition of $C_{\rm alg}$. Thus outside at most $X^{\log_2(1+2/K)+o(1)}$ dyadic primes, simultaneously for every eligible $x$, each normalized count on the first $m$ sites is at most $K^{t-1}$. At $z=2/(3K)$ the weighted sum in the masked Shannon inequality is at most $\sum_{j\ge1}(Kz/2)^j=1/2$. This gives, for the full binary support $Y_n(x)$,

```math
       \ln Y_n(x)\ge\ln Y_m(x)\ge\frac{m\ln2}{3K},
       \qquad Y_n(x)\ge p^{1/(6K)-o(1)} .
```

Increasing $K$ makes the exceptional-prime exponent arbitrarily small. In particular a finite count base suffices for the precise quantifier on exceptional primes in the published conjecture, with an explicit tradeoff between the two exponents. The conditional estimate does not assume that Lehmer's conjecture itself implies a finite count base. [Masked Shannon inequality, (1)](how-many-primitive-signed-relations-small-binary-support-forces.md).

## What the captured patterns imply about their source

Let $L$ in (1) tend to infinity. The selected root $\alpha$ and its inverse both have house at most $\exp(O(1/L))$. In fact, for a conjugate of modulus $R>1$, the comparable-pair tree estimate bounds the normalized weight-$`t`$ count by $[32(1+2\ln2/\ln R)]^{t-1}$. Reversal preserves the counts at the inverse unit. Moreover if $P(T)=P_0(T^j)$, every primitive support at $\alpha$ belongs to a single residue class modulo $j$ by power-basis independence over $\mathbb Q(\alpha^j)$. Its normalized count at $\alpha^j$ is the same, so the conclusion applies to that power as well. In particular all conjugates must lie in the annulus even if the modular support exponent was already positive. A small annulus still permits contributions from a growing number of expanding conjugates to the Mahler measure. [Comparable-pair encoding and radical invariance](../2026-12-11/counting-primitive-signed-power-relations-by-arity-at-an-expanding-conjugate.md#a-binary-tree-encodes-a-primitive-zero-sum).

There is a precise remaining test for potential false positives of a uniform pattern bound. Suppose some units $\alpha_j$ satisfy $\ln M(\alpha_j)\ge\eta>0$ and have primitive count bases tending to infinity. Then, for every prescribed count threshold, a set of primes of positive lower relative density has a high-order mark exceeding that threshold **and** satisfying $\ln Y_n(x)\ge c_\eta n$, with $c_\eta$ independent of the unit. For a fixed witnessing unit, its first $n$ native sites contain a dissociated set of at least $\delta_\eta n$ sites by the native dissociation estimate. Thin it to $\lfloor\delta n\rfloor$ sites for fixed $0<\delta<\min(\delta_\eta,\ln2/\ln3)$. Each nonzero signed sum on this mask has positive integral absolute norm with log at most $d\ln n+n\ln M(\alpha_j)$. All its possible dyadic prime divisors, over fewer than $3^{\delta n}$ sums, cost $o(X/\ln X)$ primes for this fixed unit. The surviving reductions have $Y_n(x)\ge2^{\lfloor\delta n\rfloor}$, and the finite prescribed patterns and order bound persist by the preceding argument. [Native dissociated sets at every width](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md).

The combinatorial estimate for nondegenerate representations adds a restriction on these examples. At any native unit with $\ln M(\alpha)\ge\eta$ the fraction of dissociated sites is bounded below uniformly in the width. Apply the representation bound at the fixed nonzero target $-1$ to the terms after the first in a normalized primitive pattern, then send the width to infinity. This gives $B_t(\alpha)^{1/(t-1)}\le C_\eta\ln^2(2t)$ uniformly in the field. Thus any count base above $L$ at such units requires $t\ge\tfrac12\exp(c_\eta\sqrt L)$. Pairwise disjoint representations of any fixed nonzero target already satisfy a bound with base $C_\eta$ alone. [Every-target spread estimate and disjoint bound](how-positive-binary-growth-limits-primitive-representations-of-every-target.md).

Thus an absolute bound in characteristic zero would transfer to the exceptional-prime formulation, with (1) giving an arbitrarily small exceptional exponent by increasing the count cutoff. Its existence remains the unresolved step. For Salem numbers the comparable-pair bound controls the count base by the inverse logarithmic measure. The general case includes units whose conjugates approach the circle while their total measure stays bounded away from one.
