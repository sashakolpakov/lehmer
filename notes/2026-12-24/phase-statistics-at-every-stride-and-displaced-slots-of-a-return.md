# Phase statistics at every stride and displaced slots of a return

## A law for the actual Fourier frequencies

Suppose uniform exponential growth fails. Use the [retained minimizing inputs and signed return](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#repeated-positions-in-the-prime-cycle) with prime $p$ of bit length $n$, multiplier $x$ of order at least $n$, $`g_i=x^i\bmod p`$ for $`0\le i<n`$, and

~~~math
     S=\ln\left|\sum_{i=0}^{n-1}\{0,g_i\}\right|,\qquad
                         2r/S\to t\in(0,1).
~~~

The return conditions two independent ordered lists of $r$ uniform positions, drawn with replacement, on equal sums of the indicated powers. Write $`\chi_b(y)=\exp(2\pi\mathrm i by/p)`$ and choose a frequency $b$ with law

~~~math
   X(b)=n^{-1}\sum_i\chi_b(g_i),\qquad p_r=p^{-1}\sum_b |X(b)|^{2r},
                    \qquad \nu_r(b)=|X(b)|^{2r}/(p\,p_r).
~~~

Write $`\omega=X/|X|`$ on this support and $`z_i=\overline\omega\chi_b(g_i)`$. Couple the frequency and the signed return by the [whole-mask coupling (8)](patterns-of-predicted-positions-in-the-phases-of-a-return.md#coupling-the-whole-masks-by-a-short-prefix), and let $A$ be the random predicting center $`J_*`$ there. Conditional on $A$, use auxiliary independent circle variables $`Z_i`$, fixed at one on $A$ and Haar uniform elsewhere.

**Theorem.** Fix $d\ge1$ and a continuous complex function $F$ on $d+1$ circles. At each $n$ prescribe a deterministic family $\mathcal B$ of $\exp(o(S))$ sets of starting positions. Then, in probability,

~~~math
 \boxed{\displaystyle
   \max_{1\le q\le n}\ \max_{B\in\mathcal B}
   \frac1n\left|\sum_{\substack{i\in B\\0\le i,\ i+dq\lt n}}
         \left[F((z_{i+jq})_{j=0}^d)
                    -\mathbb E(F((Z_{i+jq})_{j=0}^d)\mid A)\right]\right|
                                   \ \longrightarrow 0.}             \tag{1}
~~~

The theorem concerns empirical averages for a single sampled frequency. The maximum allows all intervals and all prescribed membership patterns in the actual center, by including those patterns for every possible center in the family. By the coupling it also allows replacement of the center by the endpoint mask or the slowly shrinking phase arc mask, with the product expectation computed for the replacement set. Changing one label affects at most $d+1$ starts per stride. This extends the [existence test (17)](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#joint-phase-statistics-in-the-prime-cycle) to the law $`\nu_r`$ and fills the range of growing sublinear strides.

## Rank of rare inputs on rows of any growing length

Use the fitted unit $\alpha$ with $H=\ln M(\alpha)$, $nH\sim S$, degree $D$ satisfying $D\ln(6n)=o(S)$, and the [exponent and minimality hypotheses](a-residue-test-for-slow-binary-growth-throughout-dyadic-bands.md#selecting-the-bands). First,

~~~math
                  \min_{q\ge1}\deg(\alpha^q)\longrightarrow\infty.     \tag{2}
~~~

Indeed $D\to\infty$ by bounded measure and $H\to0$. For $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$ the [tiling proof](comparing-shift-laws-for-a-unit-and-its-powers.md#tiling-the-roots-over-each-conjugate) gives a Galois extension with $`\mu_e\subseteq\mathbb Q(\alpha)`$ fixed pointwise by its group. Thus $\deg(\alpha^q)\ge\varphi(e)$ as well as $\deg(\alpha^q)=D/e$, proving (2).

For $q=o(n)$ replace the fixed list of polynomials $P(T)$ in the [local polynomial probe estimate (1)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#the-rank-bound) by $P(T^q)$, retaining the outer shifts $T^i$ and considering only terms supported inside the word. Its conclusion holds with the same quantifiers, namely the conditional entropy of independent accepted probes, given their offer counts, is at least $H$ times the rational rank of the formal directions minus $\epsilon nH$ for every fixed $\epsilon>0$, with the probe scales selected there. Here are the details for this extension.

1. Partition the sites into the $q$ rows modulo $q$. Within a row use consecutive blocks of $w$ positions in row order, for each fixed $w$. The last short blocks together cost at most $qw=o(n)$ sites. A direction at $i$ uses a fixed local polynomial in the row variable. As in the [choice of scales](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#choosing-the-scales-in-a-possible-counterexample), the initial scalar probe bound is on arbitrary subsets of the **original** word. Every row coordinate still corresponds to the original monomial $T^i$. Thus no scalar estimate at log measure $\ln M(\alpha^q)$ is required.
2. In the [subspace argument](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#entropy-of-a-block-subspace) use sums of rational block spaces on these rows. Rank adds because the coefficient positions are distinct. Changes of basis, submodularity and grouping a fixed number of blocks only use the fixed finite lists of coefficients in each block. The entropy is for the combined scalar reading, exactly as there. Cut directions crossing block boundaries at a loss in rank of $O(n/w)+O(qw)$ for the original fixed polynomial list, then take $w$ large. For the limits of normalized ranks and entropies one can pass to the same diagonal subsequences since the finite rational block types are countable.
3. In the [maximization of rank minus entropy](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#a-space-of-nearly-largest-shortfall), move a fixed $a$ steps in each row by multiplying by $T^{aq}$. Grouping into larger blocks of fixed length $b$ in each row costs at most $(w+a)n/b+O(qb)$ sites for the trimming in (7) there. The pivot comparison uses positions on the separate rows, ordered first by row then by increasing exponent. The same dimension comparison gives (7) with shifts $aq$. For the polynomial comparison (8) replace each fixed multiplier $P$ in the row variable by $P(T^q)$. It preserves formal dimension and evaluated entropy, since $P(\alpha^q)\ne0$ eventually by (2).
4. The [finite spanning lemma (9)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#a-finite-polynomial-spanning-lemma) is in the row variable. Use its same list of at most 72 multipliers on every row. Counting pairs within each $b$-block uses only shifts $aq$ for $`1\le a<b`$, so the [closing bounds (10)–(11)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#closing-the-rank-bound) hold unchanged. In particular for a near maximizer with rank fraction $`r_0`$, shortfall at least $`D_0-\lambda`$ and rank tolerance $\gamma$, the enlarged space has rank fraction at most $`r_0+144\gamma`$ and shortfall at least $`D_0-145\lambda`$. It contains at least $`(r_0-600\gamma-\lambda-o(1))n`$ original axes multiplied by the **same** scalar $\alpha^{qb}Q(\alpha^q)$, nonzero by (2). Comparing with the scalar probes bounds $`D_0`$ by their error plus $744\gamma+146\lambda$, the same contradiction.

Consequently the [rare trial estimate (6)](entropy-for-site-dependent-digits-at-every-position.md#rare-inputs-on-a-long-interval) holds on the long word with these row directions too. In its proof the only direction-dependent input to the [block estimate (9)](entropy-for-site-dependent-digits-at-every-position.md#one-word-with-a-variable-output) is precisely the probe estimate just verified. The exchangeable letters remain indexed by the original position and one of finitely many marks. The argument for relative errors on shorter lists is unnecessary here.

## Excluding a biased progression test

For a fixed nonzero polynomial $`P(T)=\sum_{j=0}^d c_j T^j`$ with integer coefficients and any center $A$ in the predicting family, take a list $E$ of starts with $`i+dq<n`$ such that the supports of $T^i P(T^q)$ are disjoint and each meets the complement of $A$. For arbitrary unit complex numbers $\lambda,\lambda'$ we have, uniformly,

~~~math
 \ln\mathbb E_{b\ {\rm uniform}}\exp\left(
     H\sum_{i\in A}\Re(\lambda\chi_b(g_i))+
     H\sum_{i\in E}\Re(\lambda'\chi_b(g_iP(x^q)))\right)\le o(S).
                                                                        \tag{3}
~~~

Indeed for each cosine $f$ use the factor $1+H(f-1)$ as in the [exponential moment (18)](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#exponential-moments-with-complex-phases). After expansion and orthogonality taking absolute values removes the phases $\lambda,\lambda'$. This bounds the integral of the product by the return probability with independent retention probability $H$ and fair signs. The formal directions are independent by the outside coordinates of the polynomial tests. At $q=o(n)$ the preceding rank argument gives negative log peak at least $`H(|A|+|E|)-o(S)`$. In the rare trial minimum take order infinity. The two signs give one dimension per retained direction and omitting both costs $H$, so this is exactly its main term. The [norm estimate](entropy-for-site-dependent-digits-at-every-position.md#reduction-and-upper-bounds) transfers the test since the coefficients are bounded.

If $q\ge c n$ with fixed $c>0$, split into at most $\lceil1/c\rceil$ blocks of length $q$ with a possible shorter last block. Use their separate readings and the vector version with constant marks, then recombine with loss $o(S)$ by the [block count following (19)](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#exponential-moments-with-complex-phases). These two cases suffice by taking subsequences. Restoring the constant terms and the error $O(nH^2)=o(S)$ proves (3).

Under $`\nu_r`$ the density relative to uniform frequencies is $\exp(tS+o(S))$ on a set of probability tending to one. Indeed $`|X|\to t`$ in probability and $`\ln p_r=-t(1-\ln t)S+o(S)`$ by the [return estimates](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#the-return-probability-and-the-common-endpoint). The [coupling](patterns-of-predicted-positions-in-the-phases-of-a-return.md#coupling-the-whole-masks-by-a-short-prefix) gives $`|A|/n\to t`$ and $`\sum_{i\in A}|1-z_i|=o(n)`$ in probability. For every fixed $\epsilon>0$, with probability tending to one some $\lambda$ from a fixed finite net makes the first sum of cosines at least $(t-\epsilon)n$.

For each prescribed set split its starts whose polynomial support meets the complement of $A$ into $d+1$ classes by $\lfloor i/q\rfloor\bmod(d+1)$. In each class the supports are disjoint. If on any such class the modulus of the test sum of characters is at least $4\epsilon n$, some $`\lambda'\in\{1,-1,\mathrm i,-\mathrm i\}`$ makes its real part at least $2\epsilon n$. For fixed choices the two lower bounds together have uniform frequency probability at most $\exp(-(t+\epsilon)S+o(S))$ by (3). There are only $\exp(o(S))$ choices even summing over centers, strides and tests, since $\ln n=o(S)$. The density estimate therefore rules out this event in the coupled law.

This proves (1) for the Fourier monomial with exponents $`c_j`$. Where all its nonzero exponents land in $A$, use $`\sum_{i\in A}|1-z_i|=o(n)`$ and bounded multiplicity. Elsewhere the conditional model has zero mean and the extra common rotation has modulus one. Constants need no estimate. Trigonometric polynomial approximation proves (1).

## Prescribed displacements under the return

Here is an equivalent way to read the Fourier monomial calculation for draws. Mark a fixed number $k\ge1$ of distinct slots of the two lists. Assign each slot an integer offset in $[0,d]$ and write $`c_j`$ for the sum of the signs of the slots assigned offset $j$. Consider the event that for some $i\in B$ with $0\le i$ and $`i+dq<n`$ each marked slot draws position $i+jq$ for its assigned $j$. Then, uniformly in $B\subseteq[0,n)$ and $1\le q\le n$,

~~~math
 \boxed{\displaystyle
   n^{k-1}\Pr_{\rm ret}(\text{event})
       = t^{-k}\,\mathbb E_{\rm ret}\frac1n
        \sum_{\substack{i\in B\\ i+dq\lt n}}
            \prod_{j:c_j\ne0}1_A(i+jq)+o(1).}                        \tag{4}
~~~

Use the empty product one. The error is additive at the displayed scale. In particular two distinct slots at a specified nonzero displacement have the same probability up to $o(1/n)$ whether their signs agree or differ. At zero displacement the two constants differ by a factor $1/t$.

For the proof, the alternatives for $i$ are disjoint. Orthogonality as in the [marked block calculation](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#counting-the-marked-blocks) expresses the left side as the expectation under $`\nu_r`$ of

~~~math
           |X|^{-k} n^{-1}\sum_{\substack{i\in B\\ i+dq\lt n}}
                                      \prod_j z_{i+jq}^{c_j}.
~~~

Replace $`|X|^{-k}`$ by $t^{-k}$ in mean using convergence in probability and the bounded second moment $`p_{r-k}/p_r`$. Now apply (1) in mean by boundedness. Uniformity over deterministic $B$ in (4) follows by choosing a single maximizing set for each $n$ before taking the expectation. For the identical-position comparison take the full set of starts, with the final $dq$ restriction dropped when all offsets vanish, as in the marked block calculation.

## When the offsets do not lie on a short progression

The [joint law at arbitrary displacements](the-joint-phases-at-arbitrary-displacements-in-a-signed-return.md#an-empirical-law-in-the-prime-cycle) gives a version of (4) including exact cancellations. Assign the $k\ge1$ slots any offsets in $[0,n)$ and let $`c_h`$ be the sum of signs at each distinct offset $h$. Let $D$ consist of those $i\in B$ for which all assigned positions are in the word. Let $`p_i`$ be the probability under the return that **every** marked slot takes its assigned position starting at $i$. Then uniformly over the offsets,

~~~math
  \boxed{\displaystyle
   \sum_{i\in D}\left| n^{k-1}p_i
    -\frac{1}{nt^k}\Pr_{\rm ret}\left(
        \sum_{h:\,i+h\notin A} c_h x^h=0\bmod p\right)\right|=o(1).} \tag{5}
~~~

Indeed use the same orthogonality calculation, replacing the model expectation of the monomial by the average over one fresh uniform frequency at all positions outside the phase mask. Its product averages to the zero test in (5) since $x^i$ is invertible. The coupling allows changing the phase mask to $A$ at a cost $o(1)$ after averaging over starts. This proves (5) with the absolute value outside the sum for every sequence of prescribed sets $B$. Apply that estimate separately on the deterministic positive and negative parts of the summand to place the absolute value inside.

For example take $k$ distinct offsets and unit signs forming a primitive signed collision. The probability in (5) is then one up to $o(1)$ on average over all starts by the [near periods of primitive relations](the-joint-phases-at-arbitrary-displacements-in-a-signed-return.md#primitive-relations-force-near-periods). If the signs are changed so that no nonempty subsum vanishes, the same probability becomes the chance all positions are predicted. Its average over all starts is $t+o(1)$, since the gaps change each predicting set in only $o(n)$ sites and the span is $o(n)$ after translating the minimum offset to zero. Here take that minimum to be zero. Hence these two assignments of slots would give asymptotic probabilities $t^{-k}n^{1-k}$ and $t^{1-k}n^{1-k}$ for the offset event, respectively.

## An inequality using only counts of lists

One can eliminate $A$ altogether from a test for slow growth. Take $r=\lfloor S/4\rfloor$, so $t=1/2$. Fix a positive integer $m$ and use any $m$ distinct offsets $`H_0\subseteq[0,n)`$ with minimum zero. For every nonempty $`J\subseteq H_0`$ choose integers

~~~math
   1\le b_h\le 2^m\quad(h\in J),\qquad
       \sum_{h\in U} b_h x^h\ne0\bmod p
                       \quad(\varnothing\ne U\subseteq J).
~~~

These choices always exist. For independent uniform coefficients in this range and $p>2^m$, each subsum rules out at most a fraction $2^{-m}$ by fixing all but one of its coefficients. There are fewer than $2^m$ subsums.

For every $`0\le i<n-\max H_0`$ put $`B_J=\sum_{h\in J} b_h`$. Among all ordered pairs of length-$`r`$ lists with equal sums, let $`R_J(i)`$ be the fraction with the first $`B_J`$ slots of the first list prescribed to draw $i+h$ exactly $`b_h`$ times, in **one fixed order**. All $`B_J`$ are bounded at fixed $m$, hence at most $r$ eventually. Set

~~~math
            T_J(i)=(n/2)^{B_J}R_J(i),\qquad T_\varnothing(i)=1.
~~~

For disjoint $P,N$ with union $`H_0`$ define

~~~math
                  D_i=\sum_{U\subseteq N}(-1)^{|U|}T_{P\cup U}(i).
~~~

Then, uniformly even when the coefficients for different subsets are unrelated,

~~~math
           \boxed{\displaystyle
            \frac1n\sum_{i=0}^{n-1-\max H_0}
                       \mathop{\rm dist}(D_i,[0,1])=o(1).}           \tag{6}
~~~

Indeed (5) approximates $`T_J(i)`$ in normalized sum of absolute errors by the probability that $i+J\subseteq A$, since the only vanishing subsum is the empty one. The alternating sum of the latter probabilities is the probability that $i+P\subseteq A$ and $(i+N)\cap A=\varnothing$. This proves (6). In particular, for fixed $m$ a violation by a fixed amount at minimizing inputs at some width in each of a positive upper logarithmic density of bands would prove uniform exponential growth, by the [selection of retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). All counts in this test are in the original cyclic group.

These joint laws constrain any putative sequence of slow inputs. The construction of a contradiction to slow growth remains open.
