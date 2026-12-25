# The joint phases at arbitrary displacements in a signed return

## An empirical law in the prime cycle

Use any minimizing prime $p$ and multiplier $x$ on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) under failure of uniform exponential growth. Thus $p$ has bit length $n$, $x$ has order at least $n$ and, writing $`I=[0,n)\cap\mathbb Z`$,

~~~math
      g_i=x^i\bmod p,\qquad S=\ln\left|\sum_{i\in I}\{0,g_i\}\right|,
                 \qquad s=S/n\to0 .
~~~

Take $2r/S\to t\in(0,1)$. Write $`\chi_b(v)=\exp(2\pi\mathrm i b v/p)`$, $`X(b)=n^{-1}\sum_{i\in I}\chi_b(g_i)`$ and $`\omega=X/|X|`$, using one at zeros. Draw $b$ with [the return weight](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#repeated-positions-in-the-prime-cycle) $`\nu_r(b)=|X(b)|^{2r}/\sum_c |X(c)|^{2r}`$. Put

~~~math
      z_i=\overline\omega\,\chi_b(g_i),\qquad
                L_b=\{i\in I:|z_i-1|\le\eta_n\}
~~~

with $`\eta_n\to0`$ sufficiently slowly as in the [coupling of the phase mask and the predicted positions](patterns-of-predicted-positions-in-the-phases-of-a-return.md#coupling-the-whole-masks-by-a-short-prefix).

For fixed $b$ take a fresh **uniform** frequency $\xi\bmod p$. Define

~~~math
        Y_j=\begin{cases}
                   1& j\in L_b,
                   \\ \chi_\xi(g_j)&j\notin L_b .
              \end{cases}
~~~

The same $\xi$ is used for all coordinates, so any exact relations between the powers outside the mask are retained.

**Theorem.** Fix $k\ge1$ and a continuous complex function $F$ of $k$ circle variables. Prescribe any family of $\exp(o(S))$ subsets $D$ of $I$. For distinct integer displacements $`d_1,\ldots,d_k`$ in $`[0,n)`$ use $`D_d=\{i\in D:i+d_j\in I\text{ for all }j\}`$. Then

~~~math
 \boxed{\displaystyle
    \max_{d,D}\frac1n\left|
        \sum_{i\in D_d}
        \Big(F((z_{i+d_j})_{j=1}^k)
              -\mathbb E_\xi F((Y_{i+d_j})_{j=1}^k)\Big)
                                  \right|\longrightarrow0 }          \tag{1}
~~~

in $`\nu_r`$-probability and in mean. We may further restrict the starts by any membership pattern of these $k$ sites in $`L_b`$. The displacements can vary with $n$ without any spacing condition. For cyclic indexing cut the starts into at most $k+1$ intervals at the wraps, shifting the origin on each interval.

In particular, along patterns for which the smallest $`\sum_j|c_j|`$ in a nonzero integer relation $`\sum_j c_j x^{d_j}=0\bmod p`$ tends to infinity, one can use **independent uniform circle variables** off the mask in (1). Indeed the two prescriptions agree eventually on every fixed Fourier monomial by character orthogonality, and trigonometric polynomials approximate $F$ uniformly. For cyclic indexing apply this condition separately to the reindexed displacements on each piece, since the multiplier need not satisfy $x^n=1$.

We will also prove [a restriction on every predicting set](#primitive-relations-force-near-periods). Every gap in a primitive bounded relation is a translation changing only $o(n)$ positions. Here and throughout the proof, the translation of a set is on the integer line unless a cut at the wrap is specified.

## The cost of adding directions

Let $\mathcal A$ be the [predicting family](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#from-low-entropy-to-local-equidistribution) used in the coupling. It has cardinality $\exp(o(S))$ and $`|A|=(t+o(1))n`$ uniformly. The coupling gives

~~~math
                    \min_{A\in\mathcal A}|L_b\triangle A|=o(n)
                           \quad\text{in probability}.               \tag{2}
~~~

For a list $V$ in the prime cycle define

~~~math
      G(V)=-\ln\mathbb E_\xi\exp\left(
                 -s\sum_{v\in V}(1-\Re\chi_\xi(v))\right)
~~~

with the uniform frequency. We identify a set of positions $U$ with the list $`(g_i)_{i\in U}`$ when used inside $G$. Use $V+W$ for concatenation in this notation, and $2V$ for two copies. A scalar multiple of the entries is written $\lambda\cdot V$.

Giving list entries arbitrary nonnegative real weights, $G$ is nondecreasing and has diminishing increments. The mixed second derivatives are $-s^2$ times the covariances of the corresponding cosines under the weighted law. These are nonpositive derivatives by the [two-copy expansion](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#a-submodular-lower-bound-for-negative-log-peak), valid in the prime cycle since $(u,v)\mapsto(u+v,u-v)$ preserves the uniform law for odd $p$. In particular, the weighted expectation of $`1-\Re\chi_\xi(v)`$ at any fixed $v$ can only decrease as the weights increase.

For every subset $W\subseteq I$ one has

~~~math
                         G(W)\ge s|W|-o(S).                          \tag{3}
~~~

In fact the [scalar digit bound (3)](entropy-for-site-dependent-digits-at-every-position.md#a-bound-without-sampling-or-deletions) at the prime bounds the probability of zero with independent digits taking $0,1,-1$ with probabilities $1-s,s/2,s/2$ by $`\exp(-s|W|+o(S))`$. Its character integral has factors $`1-s(1-\Re\chi_\xi(g_i))`$. Replacing these by exponentials costs $O(ns^2)=o(S)$ in the logarithm, which proves (3).

For $U$ a union of a bounded number of translates of members of $\mathcal A$, each clipped to $I$, we claim

~~~math
                  G(U)=s|U|+o(S),\qquad G(2U)=s|U|+o(S).             \tag{4}
~~~

Use the fitted unit $\alpha$ with $H=\ln M(\alpha)\sim s$, degree $`d_\alpha`$ and $`d_\alpha\ln(6n)=o(S)`$. On each site of $U$ take independent Poisson counts of mean $4s$ and at each occurrence an independent binomial digit with parameters $(K,1/2)$ for the slowly increasing $K\le n$ from prediction. The Shannon entropy of the sum at $\alpha$ given the counts, averaged over the counts, is

~~~math
                              s|U|+o(S).
~~~

Indeed the [amplification estimate (3)](shift-invariance-of-the-sets-predicting-a-return.md#one-family-of-shifts-for-every-predicted-set) proves this for each original set. Its [lower bound (4)](shift-invariance-of-the-sets-predicting-a-return.md#increasing-the-number-of-draws) at mean $s$ gives a lower bound $`s|W|-o(S)`$ on every subset $W$, by monotonicity, using nonnegativity if $`|W|=o(n)`$. Intervals have the matching upper bound by [boxing the conjugates](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#local-equidistribution-at-minimizing-inputs) when the Poisson total is at most $n$, and the tail costs $o(S)$ since each occurrence costs at most $\ln(K+1)$. Translation invariance, submodularity and the lower bound give the assertion for clipped translates by intersection with intervals before translation, and then for their unions.

Reduction to the prime can only decrease this conditional entropy. By Jensen and the collision probability bound for Shannon entropy, the negative log of the averaged collision probability at the prime is at most $`s|U|+o(S)`$. The collision probability, averaged over the counts, is

~~~math
    \mathbb E_\xi\exp\left(-4s\sum_{j\in U}
                 \left(1-\left|\frac{1+\chi_\xi(g_j)}2\right|^{2K}\right)\right).
~~~

The summand in parentheses is at least $`(1-\Re\chi_\xi(g_j))/2`$. Hence $`G(2U)\le s|U|+o(S)`$, proving (4) with (3).

Write $`\mathbb E_{2U}`$ for the law with the weight defining $G(2U)$, normalized to mass one. Taking the derivative at two in the direction of the list $U$, we obtain by concavity and (4)

~~~math
       s\sum_{j\in U}\mathbb E_{2U}(1-\Re\chi_\xi(g_j))
                         \le G(2U)-G(U)=o(S).                        \tag{5}
~~~

This bound holds under any additional nonnegative weights. Thus when charging extra entries in the presence of $2U$, we may change the entries by bounded integer combinations of boundedly many $`g_j`$ from $U$ at total cost $o(S)$, provided each site is used only boundedly often and the lists have length $O(n)$. Indeed for two such versions $Y,Y'$ of the extra list, interpolate between $G(2U+Y)$ and $G(2U+Y')$ by linear interpolation of the weights. The absolute derivative is bounded by $s$ times the sum of expected distances between the corresponding phases. Each such distance is at most the sum of $`|1-\chi_\xi(g_j)|`$ over the sites used for the change, counted with coefficient multiplicities. By (5), $`|1-z|^2=2(1-\Re z)`$ on the circle and Cauchy–Schwarz, this gives $o(S)$ uniformly in the interpolation parameter. Changing a further $o(n)$ entries arbitrarily costs at most $2s$ per entry.

## Separating the displacements by translates

Fix a nonzero integer coefficient list $`c_1,\ldots,c_k`$, omitting zero entries. For now suppose no nonempty subsum of $`\sum_j c_j x^{d_j}`$ vanishes in the prime cycle. Take $A\in\mathcal A$ and a set $D'$ of valid starts with one specified label $`i+d_l`$ outside $A$ at each start. Set

~~~math
                    y_i=\sum_{j=1}^k c_j g_{i+d_j}.
~~~

We describe a selection on a further subsequence of every sequence of these data. Take limits of the finitely many ratios

~~~math
        n^{-1}|A\triangle(A+d_j-d_l)|.
~~~

Let $R$ consist of the indices where the limit is zero, including $l$. For $j\in R$ write $`h_j=d_j-d_l`$. Then $`|h_j|=o(n)`$. Indeed if $`|h_j|\ge c n`$ with fixed $`c>0`$, a fixed number of successive shifts gives a translate disjoint from $A$, contrary to the triangle inequality since $`|A|\sim tn`$.

For each $j\notin R$ independently choose a uniform integer shift $`v_j`$ in $`[-2n,2n]`$. Form

~~~math
                U=A\ \cup\ \bigcup_{j\notin R} ((A+v_j)\cap I).
~~~

Retain a start $i\in D'$ if for every $j\notin R$ the corresponding translate contains $`i+d_j`$ and misses $`i+d_l`$. Call the set of retained starts $D''$. For each start the chance of retention is the same number

~~~math
          \theta=\prod_{j\notin R}
             \frac{|A\triangle(A+d_j-d_l)|}{2(4n+1)} .               \tag{6}
~~~

All shifts putting $`i+d_j`$ into a translate are among the allowed choices, giving the numerator by subtracting the overlap. This probability is bounded below by a positive constant along the subsequence. An empty product is one.

We claim for **every** outcome that

~~~math
         G\big(A+(y_i)_{i\in D''}\big)\ge s(|A|+|D''|)-o(S).          \tag{7}
~~~

In this assertion the only nonvanishing needed is

~~~math
                    \lambda=\sum_{j\in R} c_j x^{h_j}\ne0.
~~~

This is automatic under our present assumption. Define $`V=\{i+d_l:i\in D''\}`$, disjoint from $U$. The contributions to $`y_i`$ from outside $R$ are all on $U$. Thus (5) and the ensuing interpolation replace the extra list $`(y_i)_{i\in D''}`$ by $\lambda\cdot V$ in the presence of $2U$, up to $o(S)$ in cost. Each fixed displacement uses a position at most once.

Moreover, $`|U\triangle(U+h_j)|=o(n)`$ for each $j\in R$, since translations preserve the estimate at $A$ and clipping changes the comparison by at most $`2|h_j|`$ per translate. Therefore for all but $o(n)$ sites $u\in U$, every $`u+h_j`$ for $j\in R$ also belongs to $U$. Applying (5) again to compare with zero entries gives

~~~math
                      G(2U+\lambda\cdot U)=G(2U)+o(S).
~~~

Consequently, with $`Y=(y_i)_{i\in D''}`$,

~~~math
 \begin{aligned}
    G(A+Y)-G(A)
       &\ge G(2U+Y)-G(2U)
       \\ &=G(2U+\lambda\cdot V)-G(2U)+o(S)
       \\ &\ge G\big(\lambda\cdot(U+V)\big)-G(2U+\lambda\cdot U)+o(S)
       \\ &\ge s|V|-o(S).
 \end{aligned}
~~~

The first line uses diminishing increments. The third follows by first increasing the base to $2U+\lambda\cdot U$ and then dropping $2U$ from the positive term by monotonicity. In the last line use (3) on the disjoint union $U\cup V$, since multiplication by $\lambda$ permutes frequencies, and (4). This proves (7). All errors are uniform in the shifts because the bounds on $U$ and its symmetric differences are uniform.

## Primitive relations force near periods

Fix $K$. Consider every relation $`\sum_j c_j x^{d_j}=0\bmod p`$ on distinct exponents in $I$ with $`\sum_j |c_j|\le K`$ and no proper nonempty vanishing subsum. For all these relations and $A\in\mathcal A$ we have

~~~math
            \max_{j,l}|A\triangle(A+d_j-d_l)|=o(n).                 \tag{8}
~~~

Otherwise pass to a violating subsequence, fixing the list of coefficients. First, each such relation has span $o(n)$. Indeed, by the [norm transfer](entropy-for-site-dependent-digits-at-every-position.md#reduction-and-upper-bounds) it lifts to a primitive relation at $\alpha$. For a gap of size $g$ between successive exponents, divide the sum on the left of the gap by its last power. This gives a nonzero algebraic integer, since $\alpha$ is a unit. Its absolute value at an embedding with image $z$ of $\alpha$ is at most $K$ if $`|z|\ge1`$, and at most $`K|z|^g`$ if $`|z|<1`$ by using the other side of the gap. Taking norms gives $`gH\le d_\alpha\ln K`$. There are at most $K$ gaps and $`d_\alpha=o(nH)`$.

Subtract the least exponent before applying the selection above. Choose $l$ in a violating pair and pass to the subsequence defining $R$. Thus $R$ is nonempty and proper, so $\lambda$ is nonzero by primitivity even though the full sum vanishes. Use all valid starts with $`i+d_l`$ outside $A$. Their number is $(1-t+o(1))n$ since the shifted exponents have span $o(n)$. By (6) there is an outcome with $`|D''|\gg n`$. But every $`y_i`$ is zero, contradicting (7) by (4). This proves (8).

In particular the same translation estimates hold in $`\nu_r`$-probability for $`L_b`$ by (2), uniformly over all the relations. For each of them there are $(t+o(1))n$ integer translates of its support lying in $`L_b`$, in probability, by (8) and the span estimate. On each such translate the character product is identically one. Since the phases at the occupied sites are within $`\eta_n`$ of $\omega$, we obtain simultaneously

~~~math
                 |\omega^{\sum_j c_j}-1|=o(1)                       \tag{9}
~~~

in probability for every such primitive relation. This uses the unrotated character product and holds for coefficients of either sign.

## Excluding bias on the remaining starts

Fix the nonzero coefficients and return to patterns with no nonempty vanishing subsum. The following conclusion is uniform over those displacements. For the starts $`i\in D_d`$ having **at least one** tested site outside $`L_b`$, the sum of $`\chi_b(y_i)`$ is $o(n)$ in probability. The same holds with the membership restrictions in (1), even if those restrictions involve additional displacements with coefficient zero.

Suppose instead that along a subsequence with probability bounded below some such sum has absolute value at least $\epsilon n$, for fixed $`\epsilon>0`$. Split into the finitely many exact membership patterns and choose one giving such a bound, decreasing $\epsilon$ if needed. On a set of probability tending to one, we may use a center $A$ from (2) with $`|A\triangle L_b|=o(n)`$ and replace the membership restrictions by ones on $A$. This changes only $o(n)$ starts, since every displacement appears at most once at a given site as the start varies. Also

~~~math
                      \Re\left(\overline\omega
                           \sum_{a\in A}\chi_b(g_a)\right)
                                   \ge(t-o(1))n .                     \tag{10}
~~~

On another set of probability tending to one, the density of $`\nu_r`$ relative to uniform is at most $\exp((t+o(1))S)$. Indeed $`|X|=t+o(1)`$ in probability and $`\ln p_r=-t(1-\ln t)S+o(S)`$ for $`p_r=p^{-1}\sum_b|X(b)|^{2r}`$ by the [return estimates](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#the-return-probability-and-the-common-endpoint). We can take deterministic tolerances tending to zero sufficiently slowly in all these assertions.

There are $\exp(o(S))$ choices of the center, set of starts, pattern and displacements, since $\ln n=o(S)$. Thus we may fix these data, including an index $l$ outside the mask in the selected pattern, so that on a set of **uniform** frequency measure at least $\exp(-tS-o(S))$ we have (10) and

~~~math
                \Re\left(\theta_1\sum_{i\in D'}\chi_b(y_i)\right)
                            \ge\epsilon' n,
~~~

where $D'$ is the selected set of starts defined using $A$ and $`\theta_1\in\{1,-1,\mathrm i,-\mathrm i\}`$, with a fixed $`\epsilon'>0`$. The finite choice of direction costs only a constant factor in measure.

Apply (6) on a further subsequence. For every frequency in this set the expected real part after restricting to $D''$ is at least $\theta\epsilon'n$. The real part is at most $n$, so with probability bounded below it is at least $\theta\epsilon'n/2$. Averaging first over the frequencies therefore gives one fixed choice of the translates retaining this last inequality on uniform measure at least $\exp(-tS-o(S))$. Along our subsequence $\theta\epsilon'/2$ is bounded below by a constant $`\kappa>0`$. By (10) and a sufficiently fine fixed net of unit complex numbers we can fix a second direction $`\theta_0`$ so that

~~~math
          \Re\left(\theta_0\sum_{a\in A}\chi_b(g_a)
                      +\theta_1\sum_{i\in D''}\chi_b(y_i)\right)
                              \ge(t+\kappa/2)n                       \tag{11}
~~~

still on uniform measure at least $\exp(-tS-o(S))$.

For the expression on the left of (11), the log exponential moment at parameter $s$ under uniform $b$ is at most

~~~math
                 s(|A|+|D''|)-G\big(A+(y_i)_{i\in D''}\big)=o(S)
~~~

by (7) and (4). Indeed expanding each exponential in the character and its conjugate, only the terms satisfying a relation survive averaging. Taking absolute values removes the two directions and gives the displayed upper bound. This bounds the measure of (11) by $\exp(-(t+\kappa/2)S+o(S))$, a contradiction. This argument uses (7) after fixing the displacements and taking a subsequence, so no uniform lower bound on the nonzero limits of the relative symmetric differences is required.

## All vanishing subsums and the joint law

It suffices by uniform approximation to prove (1) for a Fourier monomial $`\prod_j z_j^{c_j}`$ with fixed integer coefficients. Omit zero coefficients from the support. Starting with this support, while some nonempty subsum of $`\sum_j c_j x^{d_j}`$ is zero, delete a minimal such subsum and continue. The deleted groups are disjoint primitive relations with coefficient cost bounded by $`\sum_j |c_j|`$. The residual support $R'$ has no nonempty vanishing subsum and may be empty.

On the actual phases each deleted group contributes exactly $`\overline\omega^{\sum c_j}`$ with the sum over that group. This is $1+o(1)$ in probability by (9) uniformly in all choices of groups. On the model side, by (8) transferred to $`L_b`$, outside $o(n)$ starts each deleted group is either entirely on the mask or entirely off. In both cases its product is exactly one for every $\xi$. The number of exceptional starts is uniform over the displacement choices since the number of terms is fixed and (8) is simultaneous.

For the remaining support, on starts with every site in $`L_b`$ the actual monomial is $1+o(1)$ and the model monomial is one. If at least one site is outside, the model expectation is zero, since the coefficients on the off-mask sites form a nonempty subsum and

~~~math
       \sum_{j\in R':\,i+d_j\notin L_b} c_j g_{i+d_j}
                  = x^i\sum_{j\in R':\,i+d_j\notin L_b}c_j x^{d_j}
                  \ne 0\bmod p .
~~~

The sum of the actual terms over these starts is $o(n)$ in probability by the bias estimate, since rotation contributes a common scalar of modulus one. If the residual support is empty there are no such starts. The finitely many possible residual supports and the uniform bounds already obtained cover every choice of deletions. This proves (1) in probability. The normalized errors are bounded by $`2\|F\|_\infty`$, giving convergence in mean.

These constraints describe typical frequencies of the return law. Establishing positive uniform exponential growth of the full binary count remains open.
