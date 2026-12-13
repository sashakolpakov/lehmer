# When one mixed return at a small denominator persists through every refinement

Let $\Sigma_b(y)$ denote the set of binary subset sums on $1,y,\ldots,y^{b-1}$. Fix integers $k_1,\ldots,k_l\ge2$, put $D_0=1$, $D_i=k_1\cdots k_i$ and $K=D_l$. At a prime $p$ take $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor\ge K$ and a multiplier $x$ of order at least $\lceil\log_2 p\rceil$. At level $i$ put
```math
 y_i=x^{D_{i-1}},\qquad m_i=\lfloor a/D_i\rfloor,\qquad
 B_i=\Sigma_{m_i}(y_i^{k_i}),\qquad S_i=\Sigma_{k_i m_i}(y_i).
```
Every position in every set is an original power below $a$. There is no order requirement on $y_i$.

Fix a threshold $`0<\eta\le\eta_*`$, where $`\eta_*=0.52487154\ldots`$ is defined below. At each level declare success if $|B_i|\ge e^{\eta m_i}$ or if the designated one of the following comparisons holds:
```math
 |B_i+y_i B_i|=|B_i|^2,\qquad
 |B_i+y_i B_i|^4>|B_i|^5,\qquad
 |S_i|^4>|B_i|^5 .                                                    \tag{1}
```
The equality in the first comparison says that the sum determines both class subtotals. The chain passes if at least one level succeeds. A denominator meeting its threshold already supplies a linear number of original sites with distinct subset sums. Indeed, shattering binary representatives and bounding the binomial sum give at least $m_i h^{-1}(\eta)$ such sites, where $h(t)=-t\ln t-(1-t)\ln(1-t)$ and the inverse takes values in $[0,1/2]$. [Shattering and the count of dissociated subsets](how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum)

Define the native binary growth rate $G(z)=\lim_b b^{-1}\ln|\Sigma_b(z)|$. For **any choices** in (1), the following are equivalent.

1. The chain passes at every eligible prime and multiplier with $a\ge K$.
2. On a set of primes of relative density one, the chain passes at every sufficiently large prime for every multiplier of odd squarefree order greater than $\sqrt p$.
3. Every nontorsion algebraic unit $\alpha$ with $\mathbb Q(\alpha)=\mathbb Q(\alpha^K)$ satisfies $G(\alpha^K)\ge\eta$.
4. The single level of stride $K$ passes at every eligible prime and multiplier with $a\ge K$, for any one of the three comparisons in (1).

In particular a single prime at which all levels fail produces a single nontorsion unit whose reductions fail **all three comparisons and the denominator threshold, at every level**, on a positive proportion of primes in every sufficiently large dyadic prime interval. Its native inequalities are strict at every sufficiently large width. The exact range of passing thresholds in $`(0,\eta_*]`$ is the intersection of this interval with $(0,\inf_\alpha G(\alpha^K)]$, where the infimum uses the units in item 3. A positive lower bound for that infimum in varying degree remains open. The product $K$ can be any fixed integer, with any fixed ordered factorization.

## From one missed mixed return test to one field

The cardinalities in (1) are ordered in strength at a single input. An injective pair has size $|B_i|^2>|B_i|^{5/4}$ because $m_i\ge1$ and $|B_i|\ge2$. The pair sumset lies inside $S_i$. Thus failure of any chosen comparison gives a genuine collision of ordered pairs of distinct subtotals. At the first level this yields a collision on the original prefix. The short-prefix transfer gives a nontorsion algebraic unit $\alpha$ with exactly the same binary equalities on all subsets of the first $a$ sites. For a failure at every level, write $z=\alpha^{D_{i-1}}$. The pair collision gives $b+zc=b'+zc'$ with $b,b',c,c'\in\mathbb Q(z^{k_i})$ and $c\ne c'$. Hence $z\in\mathbb Q(z^{k_i})$. Each inclusion in the field tower is equality, in particular $\mathbb Q(\alpha)=\mathbb Q(\alpha^K)$. [Every-prime transfer for signed words](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

The support counts are submultiplicative in the width, by cutting the word into two intervals. Consequently $G(z)=\inf_b b^{-1}\ln|\Sigma_b(z)|$ exists. Failure of the terminal denominator threshold gives the strict inequality
```math
                 G(\alpha^K)\le m_l^{-1}\ln|B_l|<\eta .                   \tag{2}
```
This proves that item 3 implies item 1. It also explains the inclusion of the upper endpoint when the rate infimum is attained.

## The threshold in the theta estimate

Set $\Theta(u)=\sum_{j\in\mathbb Z}e^{-uj^2}$ and $A(s)=\ln\Theta(1)-\ln\Theta(e^{2s})$. The finite binary collision estimate gives $G(z)\ge A(\ln M(z))$ for each nontorsion algebraic unit $z$, where $M$ is its Mahler measure. The integer embedding count gives the complementary bound $G(z)\le\ln M(z)$, since $|\Sigma_b(z)|\le C_z b^{\deg z}M(z)^b$. The polynomial factor disappears on taking the limit for the fixed unit. [Finite theta bound](measure-and-degree-cutoffs-for-the-six-class-sumset-test.md#upper-bound-at-one-finite-width) · [Embedding count for a fixed unit](a-measure-bound-at-a-failure-of-the-two-class-test-at-six.md#accepting-a-completely-dissociated-residue-class)

The function $A$ is increasing and strictly concave on $s\ge0$. To see strict concavity put $u=e^v$, $F(v)=\ln\Theta(e^v)$ and draw $J\in\mathbb Z$ with probability proportional to $e^{-uJ^2}$. Write $b=\mathbb E J^2$. Then
```math
           F''(v)=u^2\mathop{\mathrm{Var}}(J^2)-u b
                       \ge u b\big(u(1-b)-1\big).
```
For $u\ge\pi$ we have $e^{-u}<1/20$ and $b\le2\sum_{j\ge1}j^2/20^j<1/7$, so $F''(v)>0$. For $u<\pi$ the same assertion follows from the Poisson identity $F(v)=(\ln\pi-v)/2+F(\ln(\pi^2)-v)$. Now $A(s)=F(0)-F(2s)$ proves the claim.

Since $A(0)=0$ and $A$ is bounded, $A(s)/s$ decreases strictly to zero. The earlier rational certificate gives $A(s_0)>4s_0/5$ for $s_0=\ln(48/25)$. Thus there is a unique $`s_*>0`$ such that
```math
            A(s_*)=4s_*/5=:\eta_* .
```
Numerically $`s_*=0.65608942\ldots`$ and $`e^{\eta_*}=1.69024171\ldots`$. The exact definition suffices for the endpoint. If $s>0$ and $`A(s)\le g<\eta\le\eta_*`$, strict monotonicity gives $`s<s_*`$. Strict concavity then gives $4s/5<A(s)\le g$. This is the full range obtained by comparing $A(s)$ with $4s/5$. [Rational comparison at $s_0$](measure-and-degree-cutoffs-for-the-six-class-sumset-test.md#a-lower-bound-forced-by-one-working-choice-of-k)

## One terminal rate forces every strict failure

Suppose item 3 fails. Take its fixed unit $\alpha$, and write $s=\ln M(\alpha^K)$ and $g=G(\alpha^K)<\eta$. Equality of the endpoint fields forces equality throughout the divisor tower. Thus for $d\mid K$ one has $\ln M(\alpha^d)=ds/K$, by counting conjugates in this common field. The preceding estimate gives $`s<s_*`$ and $4s/5<g$. For every proper divisor $d$ of $K$,
```math
               G(\alpha^d)\le ds/K\le s/2<5\eta/8<\eta .
```
The terminal rate is below $\eta$ by hypothesis. Thus every denominator misses its threshold at all sufficiently large widths.

At each edge, with $d=D_i$ and $d'=D_{i-1}$, apply strict concavity below $`s_*`$ to $ds/K$. It gives
```math
 4k_i G(\alpha^{d'})\le 4ds/K
            <5 A(ds/K)\le5G(\alpha^d).                               \tag{3}
```
Therefore $|\Sigma_{k_i m}(\alpha^{d'})|^4<|\Sigma_m(\alpha^d)|^5$ at every sufficiently large native length $m$. This is strict failure of the largest numerator in (1), so both other comparisons fail too. The finitely many edge thresholds work simultaneously as $m_i=\lfloor a/D_i\rfloor$ tends to infinity. More generally the earlier denominator thresholds may differ: the proof still works if the terminal threshold is $\eta$ and every proper $D_i$ uses a threshold at least $5D_i\eta/(4K)$.

For the prime conclusion, the fixed unit $\alpha$ has scalar reductions of odd squarefree order greater than $\sqrt p$ on a positive proportion of primes in every sufficiently large dyadic interval. Through width $a$, a signed word with nonzero native value has absolute norm at most $a^{\deg\alpha}M(\alpha)^a<p$ for all sufficiently large $p$. It cannot give a new zero at a scalar reduction. Native zeros always reduce to zero. Thus every count just used transfers to the same scalar reduction. The proportion can depend on $\alpha$. A set of relative density one excludes only a proportion tending to zero in these dyadic intervals. This proves that item 2 implies item 3. Item 1 implies item 2 directly, and the one-edge case proves the equivalence with item 4. [Positive-proportion prime family for a fixed unit](which-exact-order-contains-the-most-inverse-power-centers-from-one-line.md)

A chain with any fixed number of factors can therefore be replaced by its product stride for this threshold question. The argument also identifies the outstanding rate exactly. A hypothetical sequence of units with arbitrarily small positive log measure can be normalized, preserving measure, so their powers generate the same field. Then $G(\alpha^K)\le K\ln M(\alpha)$ tends to zero along the sequence for every fixed $K$. Conversely a positive uniform measure bound gives a positive terminal rate bound by $A$ and the field equality. [Normalization preserving measure](a-five-fourths-sumset-test-on-a-squaring-cycle.md#proof-of-the-sumset-criterion)

For the injective-pair comparison alone there is also elementary propagation for every $0<\eta\le\ln2$. One finite failure at all levels lifts, at each level, both a mixed return and a denominator with $\ln|B_i|/m_i<\eta$. The mixed returns persist at all greater native lengths, and submultiplicativity makes every denominator rate strictly below $\eta$. Thus the same source fails the injective-pair test throughout the chain at all sufficiently large widths on the same prime family. The equivalence with the terminal-rate condition and the five-fourths comparisons above uses the stated smaller range.
