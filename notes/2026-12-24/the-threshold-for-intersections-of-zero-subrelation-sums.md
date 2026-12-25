# The threshold for intersections of zero subrelations

## A transition at the log base two of the ordinary count

Let $p$ be an $n$-bit prime and $x$ a multiplier of order at least $n$. Put

~~~math
       Y=\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
       S=\ln Y,\qquad s=S/n .
~~~

Take an even number $m$ of slots, half with sign $+1$ and half with sign $-1$. Draw positions $`i_j`$ independently uniformly from $[0,n)$ with replacement, conditional on a return, meaning $`Z_{[m]}=0`$ with

~~~math
                   Z_G=\sum_{j\in G}\sigma_j x^{i_j}\bmod p.
~~~

For sets of residues $T,D$ let $`P_m(T,D)`$ be the conditional probability that some two subsets $G,B$ of the slots satisfy $`Z_G,Z_B\in T`$ and $`Z_{G\cap B}\notin D`$. This probability uses only counts in the prime cycle.

**Theorem.** Suppose uniform exponential growth fails. Take any minimizing pair on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#statement-at-the-original-bit-length), with $m/S\to t\in(0,\infty)$. Fix $`0<\epsilon<1`$. There is a sharp change at $`t_*=1/\ln2`$.

* **Below.** If $`t<t_*`$, for every $T$ of size $\exp(o(S))$ there exists a set $D$ of size at most $\exp(\epsilon S)$ with $`P_m(T,D)\le\exp(-cS)`$ for some $c>0$.
* **Above.** If $`t>t_*`$, for every $D$ of size at most $\exp((1-\epsilon)S)$ we have $`P_m(\{0\},D)\ge1-\exp(-cS)`$, uniformly.
* **At equality.** If $`t=t_*`$, for every such $D$ we have $`P_m(\{0\},D)\ge\exp(-o(S))`$, uniformly.

Equivalently the least possible exponential rate for a list of residues covering all intersections of zero subrelations with exponentially small failure probability changes from zero to one. The upper bound of one everywhere follows by counting signed words with coefficients in $[-m,m]$ at the [minimizing lift](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). The point of the upper regime is the size of a list **fixed before sampling**. There need not be that many different intersections on any individual return.

In particular the threshold in slots is $`\log_2Y`$. The proof of the upper regime uses two further signings of exactly the **same** positions as the first one. This also gives an entropy calculation for any fixed number of signings.

## Information in one signed list

All entropies are in nats. Use the lifted unit $\alpha$ of degree $d$ with $H=\ln M(\alpha)\sim s\to0$, $S\to\infty$ and $d\ln(6n)=o(S)$. Integer coefficients of size polynomial in $n$ give the same equality tests at the prime and the unit. A nonzero difference has absolute norm at most $`\exp(nH+O(d\ln(6n)))<p`$. Each such scalar sum has at most $\exp(S+o(S))$ possible values by [boxing the embeddings (9)](what-a-partial-word-reveals-about-a-return.md#costs-on-a-single-interval).

For $t\le1$ the lower regime follows from the [finite overlap bound (3)](the-sums-on-overlaps-of-two-selected-parts-of-a-return.md#a-finite-inequality) when $m\le S$. We treat $t=1$ from either side below. For the rest of the proof assume $t\ge1$.

Interleave the two lists uniformly, preserving the order within each sign. The signed word $X$ now has the law of $m$ independent uniform signed positions conditioned on balance and return. That event costs $S+o(S)$ in negative log probability by the [return exponent](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers) and the central binomial coefficient. We may change the return law by relative entropy $o(S)$ and randomly permute slots together with any labels. The resulting exchangeable word still has

~~~math
                         \mathsf H(X)\ge m\ln(2n)-S-o(S).             \tag{1}
~~~

In fact any exchangeable signed word with zero sum and (1) suffices in the next arguments. Every prescribed fraction $`0<\gamma<1`$ of its slots, say the first $l=\lfloor\gamma m\rfloor$, has

~~~math
                     \mathsf H(X_{[l]})=l\ln(2n)-o(S).              \tag{2}
~~~

For a length $j$ subword write $`D_j`$ for its deficit from $j\ln(2n)$, using the complementary subword when $j=m-l$. The two sums determine each other. With $h$ their common entropy we have $`D_l+D_{m-l}+h\le S+o(S)`$. For $v\in(0,1)$ the [partial word inequality (4)](the-sums-on-overlaps-of-two-selected-parts-of-a-return.md#the-cost-of-a-partial-word) and [independent sum estimate](the-sums-on-overlaps-of-two-selected-parts-of-a-return.md#returning-to-the-prime-cycle) give

~~~math
           D_j+vh\ \ge\ \inf_{0\lt w\le1}
                     \{vSw+j\ln(1/w)\}-o(S).
~~~

The proof of that estimate applies to any $j=O(S)$, by [the list bound (10)](what-a-partial-word-reveals-about-a-return.md#costs-on-a-single-interval) for each sign pattern and the triangle inequality. For $j=l,m-l$ take $v=\gamma,1-\gamma$ respectively. Both infima equal $vS+o(S)$, so both inequalities are equalities within $o(S)$. Varying the first $v$ by a small fixed amount of either sign gives $h=S+o(S)$ since the limiting infimum divided by $S$ is differentiable there with derivative one. This proves (2).

## What a short block costs

Take $k$ signs at each slot for fixed $k$, the first sign from $X$. Additional signs can be arbitrary functions of the whole word with extra randomness. Shuffle everything together so the word $W$ of positions and sign tuples is exchangeable. Let $f$ be any fixed integer vector function of the tuple. Write $`Z_f`$ for the sum of $f$ times the powers on all slots.

Reveal a prefix $A$ of $b=o(S)$ letters of $W$. The conditional next-letter law is $`P_A`$. Its marginal on signed positions using the first sign has expected relative entropy $o(1)$ from uniform. Indeed by (2) a further fixed fraction of the signed positions has conditional entropy at least its maximum minus $o(S)$, since conditioning on the extra prefix signs costs at most $b(k-1)\ln2$. Now use exchangeability and subadditivity. This also holds jointly when conditioning on several disjoint prefixes of combined length $o(S)$.

We describe a choice of prefix lengths and positive thresholds $\eta\to0$ sufficiently slowly. At site $i$ let $`L_i`$ be the set of tuples $\omega$ with $`P_A(i,\omega)\ge\eta/n`$. Set

~~~math
                r_i(f)=\dim_{\mathbb Q}
                          \mathop{\mathrm{span}}\{f(\omega):\omega\in L_i\}.
~~~

For a fixed finite collection of functions $f$ the same prefixes and thresholds give

~~~math
  \boxed{\displaystyle
       \mathsf H(W)\le m\,\mathbb E\mathsf H(P_A)
                  -s\,\mathbb E\sum_i r_i(f)+\mathsf H(Z_f)+o(S).}   \tag{3}
~~~

Here and below the active sets depend on the prefix. The bound uses the rank **at each site**, allowing different directions at different sites.

To prove (3), first fix small $\eta,\delta,\kappa>0$. Through the first $\delta S$ letters the one-letter conditional entropies decrease by exchangeability and stay between $`\ln n-O_k(1)`$ and $\ln n+k\ln2$ for $\delta$ sufficiently small. The lower bound follows from (1) by bounding the entropy of the prefix trivially and that of the remaining word by subadditivity. Split this range into sufficiently many equal blocks that one has entropy drop at most $\kappa$. Take $A$ up to its start, and write $V$ for the chosen block of length $`l\asymp_{\delta,\kappa,k} S`$. Then

~~~math
       \mathbb E D(\mathcal L(V\mid A)\Vert P_A^{\otimes l})
                        \le l\kappa .
~~~

Let $`R_f`$ be the block sum. Given the prefix and the suffix following the block it is determined by $`Z_f`$. Thus the conditional mutual information between block and suffix given $A$ is at least $`\mathsf H(R_f\mid A)-\mathsf H(Z_f)`$. Subtract this from the sum of the two separate entropy bounds by subadditivity. Including the prefix costs at most $`O_k(b)`$ beyond $`m\mathbb E\mathsf H(P_A)`$.

For fixed prefix use independent Poisson counts of means $`lP_A(i,\omega)`$ as reference. Conditioning on total $l$ gives exactly the histogram of independent letters of law $`P_A`$. Hence the divergence of the actual block sum from the Poisson sum law is at most the block divergence plus $O(\ln(2+l))$. Thin the reference to mean $\eta l/n$ on every active pair and zero elsewhere. The removed counts form an independent summand, so the original reference has at least the Rényi entropy of the thinned sum.

Use the [rare trial bound (6)](entropy-for-site-dependent-digits-at-every-position.md#rare-inputs-on-a-long-interval) at the unit with a fixed $c>1$ such that $c\eta l/n\ge 2S/n$ and $cl\ll S/\eta$. One can choose this on a subsequence with $l/S$ converging to a positive constant. Approximate each retained Poisson count by arbitrarily many independent Bernoulli trials of the same total mean. The total activity at each site is $O(H)$. Omitting an active vector in the rank minimum costs $c\eta l/n$, more than adjoining it at cost at most $H$. Directions at different positions add formally. Thus at order $\tau=c/(c-1)$ the reference entropy is at least $`s\sum_i r_i(f)-o(S)`$. The rare trial estimate is uniform in the number of trials. Passing to Poisson counts preserves the bound by convergence in total variation at each input. The actual sums with fixed length have exactly the same entropy at the unit and the prime.

By the [variational identity (4)](shannon-entropy-on-critical-samples.md#variational-identities), subtract at most $c$ times the divergence to lower bound actual Shannon entropy. We obtain

~~~math
       \mathsf H(R_f\mid A)\ge s\,\mathbb E\sum_i r_i(f)
                               -O(\kappa S/\eta)-o(S).
~~~

This proves (3) by taking the errors to zero with $\kappa/\eta\to0$ and $\delta\to0$ sufficiently slowly. All block lengths for fixed parameters have positive limiting lower fraction. All estimates are uniform over the prefixes by the uniform digit bound. Equivalently one may pass to further subsequences whenever testing a violation.

## Below the threshold

Assume $`1\le t<t_*`$. Work under any change of the original law of relative entropy $o(S)$. Take two selections $G,B$ with

~~~math
                     \mathsf H(Z_G)+\mathsf H(Z_B)=o(S).
~~~

Use the same permutation on positions, signs and selections. Write the three signs at a slot as $`\sigma,\sigma(-1)^{1_G},\sigma(-1)^{1_B}`$. First project to the pair using just $G$ and apply (3) with $f$ the two signs themselves. Its total has entropy $o(S)$.

Let $u$ be the fraction of sites where both possible values of $`1_G`$ occur among active tuples of this pair. The two directions there have rank two. The fraction of sites with no active tuple tends to zero in mean, since the total inactive mass is at most $4\eta$ and the conditional position law is close to uniform in expected total variation. Also

~~~math
                   \mathbb E\mathsf H(P_A)
                         \le\ln(2n)+(\ln2)\mathbb E u+o(1).
~~~

Indeed condition on the position and first sign. Outside the exceptional sites the active letters determine the label, and the entropy cost of the inactive mass is $o(1)$. Now (1) and (3) give $(1-t\ln2)\mathbb E u\le o(1)$. Thus $\mathbb E u=o(1)$.

This proves that a prefix of $o(S)$ letters, with labels, determines a set of positions predicting the $G$ labels on all remaining slots with $o(S)$ **expected** errors. Use the unique active label where possible, and arbitrary choices elsewhere. Conditional exchangeability gives the expected count. Apply this separately for $B$ and take the longer of the two prefixes, retaining both labels. Denote it by $A$, and the predicted set for $G$ by $J$. Taking any disjoint block of the same length as prefix works as well by exchangeability.

### Separating the two sides

We prove $`\mathsf H(Z_{G\cap B}\mid A)=o(S)`$. On the remaining slots the law of the signed positions given $A$ has expected divergence at most $S+o(S)$ from independent uniform signed positions, by (1) and the cost of the extra prefix bits. Record also the following data $F$.

* Record the pattern of errors of the prediction of $G$ on the remaining slots. It costs $o(S)$ by concavity of binary entropy.
* Record the two remaining signed totals on $G$ and its complement. Given $A$ these cost $o(S)$ by hypothesis.

After recording $F$ the average divergence is still at most $S+o(S)$. For each fixed pattern, group the remaining slots by actual side using the prediction and the recorded error bits. Use exactly this deterministic transformation under the independent reference at that fixed pattern. Condition further on the interleaving of the two groups. The expected within-group divergence from the resulting product law, **jointly** for the two words, remains at most $S+o(S)$ by the chain rule, dropping the interleaving divergence. Under the reference, correct slots on the first side are independent uniform signed positions on $J$ and correct slots on the other side use $J^c$. Error slots use the opposite sets and are independent as well.

The number of correct slots on either side, with respective sets $U=J,J^c$, is $`ts|U|+o(S)`$ in mean absolute error. Indeed conditional on $A$, any fixed fraction strictly less than one of the remaining signed positions has divergence $o(S)$ in mean from independent uniform ones by (2) and the cost of the extra labels. Binomial tails therefore give the assertion for that fraction, and one may let it increase to one. Remove the $o(S)$ expected errors.

For $k$ independent uniform signed positions from any $U$ of positive limiting density, $k=O(S)$, the negative log of the largest sum mass is at least

~~~math
                             \min(k,s|U|)-o(S).                       \tag{4}
~~~

Use independent Poisson counts at each position for each sign with means $`k/(2|U|)`$. The [rare trial bound (6)](entropy-for-site-dependent-digits-at-every-position.md#rare-inputs-on-a-long-interval) at $c=1$ gives this min-entropy since the formal scalar rank is one per used position. The Poisson approximation is as in (3). Conditioning on total $k$ costs $O(\ln(2+k))$. For $`|U|=o(n)`$ the estimate is trivial to this precision. This proves the bound uniformly by subsequences.

For each side the prescribed total forces its marginal word divergence to be at least the negative log of the reference mass of that total. By (4), ignoring the independent error slots by convolution, this costs at least $`s|U|-o(S)`$ in mean since $t\ge1$. Together the two sides exhaust the joint divergence budget. Thus their mutual information given the prefix, $F$ and interleaving is $o(S)$.

On either side, its positions and the prediction of $B$ from $A$ determine its $B$ labels up to $o(S)$ nats by the expected error bound. So the sum on $G\cap B$ outside the prefix is determined to within $o(S)$ nats by the first word, and also by the second if one additionally gives $`Z_B`$, of entropy $o(S)$. Its conditional entropy is at most the conditional mutual information of the words plus those two error entropies. This follows by the chain rule. To remove the interleaving without paying for its length, one can record just the side counts among correct and incorrect slots. Given these counts, $A,F$, the remaining permutations within correct slots and within incorrect slots preserve the law. They act transitively on the allowed interleavings and preserve the intersection sum. Hence the interleaving gives no further information about that sum. Removing the counts and $F$ costs $o(S)$, proving the claim.

For disjoint prefixes $A,A'$ the mutual information is $o(S)$ by (2) and the label cost. Applying the same two-observation inequality gives

~~~math
      \mathsf H(Z_{G\cap B})\le I(A;A')+
            \mathsf H(Z_{G\cap B}\mid A)+\mathsf H(Z_{G\cap B}\mid A')
                                =o(S).                               \tag{5}
~~~

This holds under all the allowed changes of law. The [capped probability assignment](the-sums-on-overlaps-of-two-selected-parts-of-a-return.md#one-dictionary-before-sampling) now gives the lower-regime conclusion. In detail assign return mass greedily to attainable intersections with $`Z_G,Z_B\in T`$, up to $\exp(-\epsilon S)$ per output. Collect the saturated outputs in $D$. If the total assigned mass were $\exp(-o(S))$ along a subsequence, normalizing it would give an allowed law with intersection entropy at least $\epsilon S-o(S)$, contradicting (5). Every return admitting an output outside $D$ has all its mass assigned.

## Above the threshold

Let $`t>t_*`$. Uniformly permute the signed return. Given just the ordered positions $I$, take $k$ conditionally independent copies of the returning balanced signing. The original signing may be taken first. Denote the full word by $W$. The chain rule gives

~~~math
   \mathsf H(W)= k\mathsf H(X)-(k-1)\mathsf H(I)
                         \ge m\ln(2^k n)-kS-o(S).                   \tag{6}
~~~

No lower bound on the number of signings on an individual set was assumed. In fact (6) continues to hold after conditioning the joint experiment on **any event of probability $\exp(-o(S))$**, then uniformly permuting the slots together. To see this write $N(I)$ for the number of returning balanced signings and $`M_0`$ for the number of returning balanced signed words. By (1) and uniformity, $`\ln M_0=m\ln(2n)-S+o(S)`$. The law of $I$ has masses $`N(I)/M_0`$, so

~~~math
          \Pr\{\ln N(I)\lt m\ln2-S-\delta S\}
              \le n^m\exp(m\ln2-S-\delta S)/M_0
              =\exp(-\delta S+o(S))
~~~

for each fixed $\delta>0$. A joint word has mass $`1/(M_0 N(I)^{k-1})`$. The expected negative log of this mass after the conditioning is therefore at least $m\ln(2^k n)-kS-o(S)$. Conditioning costs only $o(S)$, and permutation cannot decrease entropy. The first signed word still satisfies (1) by data processing.

In (3) first take $f$ to be the vector of $k$ signs. Let $`r_i=r_i(f)`$ and $`\bar r=n^{-1}\mathbb E\sum_i r_i`$. A dimension $`r_i`$ subspace contains at most $`2^{r_i}`$ sign vectors since some $`r_i`$ coordinates determine the others. The inactive mass is at most $2^k\eta$. Since the position marginal is close to uniform in expected total variation,

~~~math
                 \mathbb E\mathsf H(P_A)
                          \le\ln n+\bar r\ln2+o(1).
~~~

All $k$ sums vanish. Comparing (3) with (6) gives $(t\ln2-1)(k-\bar r)\le o(1)$. Therefore $\bar r=k-o(1)$ and the same comparison gives $`\mathbb E\mathsf H(P_A)=\ln(2^k n)-o(1)`$. The expected total variation from the uniform letter law tends to zero by Pinsker. In particular at all but $o(n)$ sites in expectation **every** sign tuple is active.

For a subset $C$ of the $k$ sign indices let

~~~math
                 V_C=\sum_{l=1}^m x^{i_l}\prod_{j\in C}\sigma_{jl}.
~~~

For any $r$ distinct subsets other than singletons,

~~~math
           \boxed{\displaystyle
             \mathsf H((V_C)_{C\text{ chosen}})=rS+o(S).}           \tag{7}
~~~

Indeed include these $r$ functions along with the individual signs in a second use of (3), with the same prefix. Their rank on the full cube is $k+r$ by orthogonality of distinct Walsh characters. Using (6) gives the lower bound, and the box count gives the upper bound.

Take $k=3$. Let $G$ and $B$ consist of the slots on which respectively the second and third signs differ from the first. Then $`Z_G=Z_B=0`$ and

~~~math
             4 Z_{G\cap B}=\sum_l x^{i_l}
                        \sigma_{1l}\sigma_{2l}\sigma_{3l}.            \tag{8}
~~~

Expand $`\sigma_1(1-\sigma_1\sigma_2)(1-\sigma_1\sigma_3)`$ and use the three zero totals. The intersection entropy is $S+o(S)$ by (7). If a set of size at most $\exp((1-\epsilon)S)$ catches mass $a$, the entropy is at most $\ln2+a(1-\epsilon)S+(1-a)(S+o(S))$. Thus $a=o(1)$ uniformly. In fact $a\le\exp(-cS)$ for some $c>0$, since otherwise we could condition on membership along a subsequence of probability $\exp(-o(S))$. This preserves (6), hence (7), while membership is invariant under permutation and caps the entropy at $(1-\epsilon)S$. In particular three independent signings given the positions have a product signing with sum zero with probability at most $\exp(-cS)$. This proves the upper-regime conclusion since one can undo the permutation to select slots in the two original lists.

## The endpoint

Suppose $`m/S\to t_*`$. Fix $`0<\delta<\epsilon`$ and restrict all draws to the first $n'=\lfloor(1-\delta)n\rfloor$ positions. Write $S'=n'H$. The proof above the threshold applies there with scale $S'$ since $`m/S'\to t_* /(1-\delta)>t_*`$, $d\ln(6n')=o(S')$ and all required probability and entropy estimates hold directly at the unit. The given set $D$ has size at most $\exp((1-\epsilon')S')$ for some fixed $\epsilon'>0$. Consequently under this restriction an intersection outside $D$ exists with probability $1-o(1)$ given return.

The conditional probability of the restriction itself is

~~~math
       (n'/n)^m\frac{\exp(-S'+o(S))}{\exp(-S+o(S))}
                   =\exp((t_*\ln(1-\delta)+\delta+o(1))S).
~~~

Letting $\delta$ decrease to zero proves the endpoint statement.

## What a positive bound would require

If $S=o(n)$ at a retained minimum, the transition proved above occurs on lists with $m=o(n)$. Thus a universal inequality preventing the upper regime on sparse lists would give uniform growth. For example, it suffices to prove that for every sequence of eligible inputs and even $m\to\infty$ with $m=o(n)$, some set of $\exp(o(m))$ residues covers all intersections of zero subrelations with probability bounded below by a positive constant. One could then use $m=2\lfloor S\rfloor$. No such universal covering bound is proved here.
