# The positions used by all three subsets at the crossing

In the [three-subset test](a-pointwise-ratio-for-random-subsets-of-available-positions.md#a-test-with-integer-counts), first condition on the three sums agreeing. Delete every position used by all three subsets. From the remaining common sum alone one can select half the positions and capture almost every site shared by a pair. But this same half must miss half the deleted sites. The distinction comes from rare large conditional probabilities of using a position.

## Pair and triple intersections

Take the first $n$ powers of a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$, or their reductions preserving the partition of ordinary binary words by their sums. Assume

~~~math
       H\to0,\qquad M=nH,\qquad d\ln(6n)=o(M),\qquad
                  nH^3\to\infty,\qquad j/M\to1 .
~~~

If uniform growth fails, the [long reductions at every sufficiently large bit length](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#the-reductions-and-what-is-measured-on-them) satisfy these conditions at the [first failure of the triple inequality](a-pointwise-ratio-for-random-subsets-of-available-positions.md#why-one-prescribed-length-suffices).

Independently three times choose a uniform $j$-subset $V_b$ of $[0,n)$, then a uniform subset $U_b$ of $V_b$. Condition on the sums of the powers at $U_b$ being equal and call the common sum $Y$. Write $g_i$ for the power at site $i$. Define

~~~math
       Z=U_1\cap U_2\cap U_3,\qquad
       Y^-=Y-\sum_{i\in Z}g_i,\qquad
       p_i(Y)=\Pr(i\in U_1\mid Y).
~~~

Given $Y$, the three pairs remain independent with identical conditional laws. For the half $A$ take the $\lfloor n/2\rfloor$ sites with highest values of $\Pr(i\in U_1\setminus Z\mid Y^-)$, breaking ties by index.

**Theorem.** For each pair $b\ne c$, the following limits hold in mean absolute error and in probability,

~~~math
 \boxed{\begin{aligned}
       \frac{|U_b\cap U_c|}{nH^2}&\longrightarrow \frac29,
       &\frac{|(U_b\cap U_c)\setminus A|}{nH^2}&\longrightarrow0,
       \\ \frac{|Z|}{nH^3}&\longrightarrow\frac8{27},
       &\frac{|Z\setminus A|}{nH^3}&\longrightarrow\frac4{27}.
 \end{aligned}}                                                       \tag{1}
~~~

In fact, for every fixed $K>2/3$ put $`B_K(Y)=\{i:p_i(Y)>KH\}`$. Then

~~~math
 \boxed{\displaystyle
   \frac{\mathbb E|(Z\setminus A)\mathbin{\triangle}(Z\cap B_K(Y))|}
                      {nH^3}\longrightarrow0,\qquad
   \frac{\mathbb E|B_K(Y)|}{n}\longrightarrow0 .}                     \tag{2}
~~~

Thus half the triple intersection is concentrated at sites whose individual conditional probabilities exceed every fixed multiple of the sampling scale, in the sense of (2). Their contribution to each pair intersection is negligible at its own scale.

## An exact deletion rule

Write $T_j$ for the probability of equality before conditioning and $D_j=(2^j\binom nj)^3T_j$ for the number of successful triples of pairs. Write $(a)_h=a(a-1)\cdots(a-h+1)$. Under the conditional law at size $j$, for any $1\le h\le j$,

~~~math
       \mathbb E_j(|Z|)_h
          =\frac{D_{j-h}}{D_j}\,
             \mathbb E_{j-h}(n-|V_1\cup V_2\cup V_3|)_h .             \tag{3}
~~~

Indeed distinguish $h$ ordered sites of $Z$ and delete them from all six sets. Equality of the sums is preserved. Conversely every ordered choice outside the union of the three remaining available sets restores a valid marked triple. This is a bijection.

By [pointwise recovery (4)](a-pointwise-ratio-for-random-subsets-of-available-positions.md#pointwise-recovery-at-all-real-orders) we have $T_j/T_{j-1}\to27/64$, also after any fixed displacement of $j$. Thus for each fixed $h$,

~~~math
     \frac{D_{j-h}}{D_j}
       =\left(\frac{(j)_h}{2^h(n-j+h)_h}\right)^3
                                    \frac{T_{j-h}}{T_j}
       \sim (8H^3/27)^h,\qquad
     \mathbb E_j(|Z|)_h\sim(8nH^3/27)^h .                              \tag{4}
~~~

The last step uses $j=o(n)$. Taking $h=1,2$ gives the asserted size of $Z$ even in mean square.

There is a second exact statement. Given all six residual sets $U_b\setminus Z,V_b\setminus Z$, the size of $Z$ is known and **$`Z`$ is a uniform subset of that size outside the three residual available sets**. Every such choice produces a triple with precisely that common intersection, and the original conditional law is uniform. In particular any half determined by the residual sets, including $A$, misses an expected fraction $1/2+O(j/n)$ of these sites when $Z$ is nonempty. The conditional variance of the missed count is at most $|Z|$ by sampling without replacement. Together with (4) this proves the entire second line of (1).

## Recovering a half at variable length

We give the entropy argument in detail because the lengths vary both before and after deletion. All entropies are in nats. Let $W$ be a list of distinct sites in uniform random order, of length $L\le j$ with $L/M\to1/3$ in probability. Write $S$ for its sum. Suppose

~~~math
       \mathsf H(S)\le M/2+o(M),\qquad
       \mathsf H(W\mid L)\ge\mathbb E[L]\ln(n/2)-o(M).                 \tag{5}
~~~

For fixed $h\ge1$ and ordered tuples $I$ of $h$ distinct sites, put $p_I(S)=\Pr(I\subseteq W\mid S)$ with containment meaning that all those sites occur. Let $F_S$ consist of the $\lfloor n/2\rfloor$ sites of highest conditional inclusion probability. We claim

~~~math
   \mathbb E\frac1{n^h}\sum_I
           \left|\frac{p_I(S)}{H^h}
                          -(2/3)^h\mathbf1_{\{I\subseteq F_S\}}\right|
                        \longrightarrow0.                            \tag{6}
~~~

We also need the stability assertion

~~~math
        \mathbb E|W\setminus A'|=o(M)
        \quad\Longrightarrow\quad
                   \mathbb E|A'\triangle F_S|=o(n)                   \tag{7}
~~~

for any random $\lfloor n/2\rfloor$-set $A'$ with $\mathsf H(A'\mid S,L)=o(M)$, possibly dependent on the list. Here set operations on a list use its underlying set.

### Saturation for typical lengths

Draw two copies of $W$ independently given $S$ and let $C$ be the pair of lengths. Conditioning on $C$ in place of the first length costs at most $\ln(j+1)=o(M)$ in the first list entropy, and similarly for the second. For a value $c$ of $C$ write $l$ for the length under consideration and

~~~math
      t_c=\frac{\mathsf H(S\mid C=c)}M,\qquad
      u_c=\frac{\mathsf H(W\mid C=c)-l\ln(n/2)}M .
~~~

All sums have support of size at most $\exp(M+o(M))$ by the [embedding count](the-largest-mass-of-a-set-of-targets-for-a-sum-of-powers.md#sharpness-on-an-interval). Thus $0\le t_c\le1+o(1)$ uniformly, and $u_c$ is bounded above. Along any sequence of values with $l/M\to1/3$ and $t_c\to t$, the [target entropy bound (2)](the-largest-mass-of-a-set-of-targets-for-a-sum-of-powers.md#the-bound-at-every-prime) gives

~~~math
     \limsup u_c\le F(1/3,t)+(\ln2)/3\le(2/3)(t-1/2),
~~~

with equality in the second inequality only for $t=1/2$. Indeed $F(1/3,t)$ equals $(\ln t)/3$ above $1/3$ and continues by its tangent line below $1/3$. Hence the positive part of $u_C-(2/3)(t_C-1/2)$ tends to zero in mean, by boundedness above and subsequence selection. Its signed mean is at least $-o(1)$ by (5). This gives convergence to zero in mean absolute error. The unique point of tangency then forces $t_C\to1/2$ and $u_C\to0$ in probability. The same conclusions apply simultaneously to both lists.

### Agreement of the two conditional predictions

For any sequence of typical length pairs just obtained, the hypotheses of the [inverse theorem for one sum](from-real-moments-to-the-positions-in-a-list.md#an-inverse-theorem-for-one-sum) hold for each list under conditioning on $C=c$, with $\lambda=1/3$ and $s=1/2$. Their common sum is $S$, and conditional independence given $S$ persists since the lengths were fixed separately. The two half-sets estimated from the respective laws given $S,c$ agree up to $o(n)$ sites in expectation.

Here is why the [two-list argument](from-real-moments-to-the-positions-in-a-list.md#two-independent-lists-given-their-sum) applies also to different lengths. Use the smaller length as the reference length for both prefixes and both block ranges in that proof. Both actual lengths are asymptotic to the reference length. Thus (6) and (7) there hold on each side, with all block fractions still in compact subintervals of the required ranges. The information between the full lists is still $\mathsf H(S\mid C=c)$, and between extended prefixes it is $o(M)$ by conditional independence. The difference of the two block sums is determined by the remaining slots since the totals agree. These are exactly the inputs to (8) there. Averaging each block length over the same range as in that proof gives (9), so the [union of the predicted sets](from-real-moments-to-the-positions-in-a-list.md#why-the-predicted-sets-agree) has size $n/2+o(n)$ in mean. These are first predictions from the prefixes. Each is within $o(n)$ in mean of its own prediction from the sum, by the last step of the same proof. This establishes agreement. All bounded normalized errors tend to zero also on averaging $C$, since otherwise one could choose a violating sequence of typical pairs.

The prediction given $S,c$ on either side uses only that side's length and $S$, again by conditional independence. Given $S$ the two resulting sets are therefore independent with identical distribution. A deterministic half depending only on $S$ which minimizes mean symmetric difference from one of them works at least as well as the other random estimate. Denote this deterministic half by $`F^*_S`$.

Given $S,L$, the first $h$ slots have law within $o(1)$ in mean total variation of $h$ independent uniform draws from $`F^*_S`$ by the same inverse theorem and agreement. We can ignore $L<h$ since its probability tends to zero. For distinct $I$ multiply the ordered slot probability by $(L)_h$ to get the conditional inclusion probability. As $L/M\to1/3$ with $L/M$ bounded, averaging over $L$ gives (6) with $`F^*_S`$. Choosing the largest conditional inclusion probabilities minimizes the single-site absolute error against a constant on a half and zero elsewhere. Hence $F_S$ differs from $`F^*_S`$ in mean by $o(n)$ sites by the case $h=1$, proving (6) as stated.

### Stability under an additional observation

Take $r=\lfloor M/8\rfloor$. On typical length pairs we have $L\ge r$ and the [conditional entropy of this prefix](from-real-moments-to-the-positions-in-a-list.md#conditional-entropy-up-to-a-fixed-fraction-of-the-list) is $r\ln(n/2)+o(M)$ given $S,C=c$. By exchangeability and the one-slot estimate the sum of the $r$ individual entropies given $S,C=c$ is also $r\ln(n/2)+o(M)$. Consequently

~~~math
 \sum_{a=1}^r I(W_a;A'\mid S,C=c)
       \le o(M)+\mathsf H(A'\mid S,C=c)
~~~

on these length pairs, by subadditivity after revealing $A'$. We can take a set of typical pairs of probability tending to one on which the normalized errors tend to zero uniformly, by choosing tolerances slowly. On averaging the right side over these pairs the entropy cost is $o(M)$ by hypothesis. Thus for a uniform slot of this prefix the conditional law given $S,C,A'$ is close in mean total variation to uniform on $F_S$, by Pinsker and the single-slot approximation. If $\mathbb E|W\setminus A'|=o(M)$ this slot belongs to $A'$ with probability tending to one. This proves (7).

## Entropy before and after deletion

Let $W$ be $U_1$ in uniform random order. For one unconditioned experiment let $P_j$ be its sum law, $Q_l$ the sum law of a uniform $l$-subset and $b_{j,l}=2^{-j}\binom jl$. In the triple experiment $Y$ has law $P_j^3/T_j$. By [pointwise recovery and the maximizer calculation](a-pointwise-ratio-for-random-subsets-of-available-positions.md#pointwise-recovery-at-all-real-orders), $L=|U_1|$ satisfies $L/M\to1/3$ in probability. For real $r$ near three put $\alpha=(r-1)/r$. Substitution of the maximizing retained fraction $1/r$ at $j/M\to1$ gives

~~~math
      \frac1M\ln\sum_y P_j(y)^r\longrightarrow
                 f(r)=-r\ln(2\alpha)-1 .
~~~

By convexity and the secant bounds at three the derivatives converge there. Thus

~~~math
 \begin{aligned}
        \mathbb E\ln P_j(Y)/M&\longrightarrow
                         f'(3)=-\ln(4/3)-1/2,
        \\ \mathsf H(Y)/M&\longrightarrow f(3)-3f'(3)=1/2 .
 \end{aligned}
~~~

Given $Y$ the size probabilities are $b_{j,l}Q_l(Y)/P_j(Y)$. Thus

~~~math
 \mathbb E\ln Q_L(Y)
    =\mathbb E\ln P_j(Y)-\mathbb E\ln b_{j,L}-\mathsf H(L\mid Y).
~~~

Stirling's formula and concentration give $-\mathbb E\ln b_{j,L}/M\to\ln(4/3)-(\ln2)/3$, while $\mathsf H(L)\le\ln(j+1)=o(M)$. Given $Y,L$ all ordered representations are equiprobable, so

~~~math
 \begin{aligned}
   \mathsf H(W\mid L)
        &=\mathsf H(Y\mid L)+\mathbb E\ln(n)_L+\mathbb E\ln Q_L(Y)
        \\ &=\mathbb E[L]\ln(n/2)+o(M).
 \end{aligned}
~~~

Here $\ln(n)_L=L\ln n+O(j^2/n)$ and $j^2/n=o(M)$. This proves (5) for the original list.

Delete $Z$ to get the residual list $W^-$ of length $L^-=L-|Z|$. It is still uniformly ordered. By (4), $\mathbb E|Z|=O(nH^3)=o(M)$. Encoding the indicators of $Z$ by subadditivity and concavity of binary entropy gives

~~~math
              \mathsf H(Z)=O(nH^3\ln(1/H))=o(M).
~~~

In particular $\mathsf H(Y^-)\le\mathsf H(Y)+o(M)$. Given $W^-,Z$ there are at most $j^{|Z|}$ ways to insert the deleted sites in order to obtain $W$. Hence

~~~math
 \begin{aligned}
   \mathsf H(W^-\mid L^-)
      &\ge \mathsf H(W\mid L)-\mathsf H(Z)
                           -\mathbb E|Z|\ln j-\ln(j+1)
      \\ &\ge\mathbb E[L^-]\ln(n/2)-o(M),
 \end{aligned}
~~~

since $j<n/2$ eventually. Thus (5) holds for the residual list also.

By (6) for this list, $A=F_{Y^-}$ misses only $o(M)$ sites of $W^-$ in expectation, hence only $o(M)$ sites of $W$. Since $A$ is known given $Y,Z$, the entropy $\mathsf H(A\mid Y,L)$ is $o(M)$. Apply (7) to the original list to conclude

~~~math
                       \mathbb E|A\triangle F_Y|=o(n).                \tag{8}
~~~

## Pair intersections and rare sites

For a tuple $I$ of $h$ distinct sites use $p_I(Y)$ for its conditional inclusion probability in $U_1$. For $h=1,2$ the third moment of $p_I(Y)/H^h$ under a uniform such tuple and the common sum law is bounded. Indeed conditional independence gives

~~~math
      \mathbb E\sum_I p_I(Y)^3=\mathbb E(|Z|)_h\sim(8nH^3/27)^h .
~~~

Thus (6) gives convergence also in mean square by interpolation. Squaring and averaging yields

~~~math
      \mathbb E(|U_1\cap U_2|)_h=\mathbb E\sum_I p_I(Y)^2
                                         \sim (2nH^2/9)^h.
~~~

This gives the pair size limit in mean square. The mean square approximation for $h=1$ also shows that $o(nH^2)$ pair sites in expectation lie off $F_Y$, and that the same bound holds for pair sites in $B_K(Y)$ for any fixed $K>2/3$. In particular $\mathbb E|B_K(Y)|=o(n)$.

To transfer the pair conclusion to $A$ we must account for its dependence on the actual subsets. For any $1\le h\le j$, (3) implies

~~~math
                  \mathbb E(|Z|)_h\le (C nH^3)^h                       \tag{9}
~~~

with an absolute constant. Indeed $T_{j-h}/T_j\le8^h$ since one can order the available positions and leave the last $h$ unused in each experiment. For any set $D(Y)$ of at most $\epsilon n$ sites, apply Hölder over tuples and $Y$ to obtain

~~~math
 \begin{aligned}
     \mathbb E(|U_1\cap U_2\cap D(Y)|)_h
        &=\mathbb E\sum_{I\subseteq D(Y)}p_I(Y)^2
        \\ &\le (\epsilon n)^{h/3}(\mathbb E(|Z|)_h)^{2/3}
         \le (C'\epsilon^{1/3}nH^2)^h .
 \end{aligned}
~~~

For any fixed $\eta>0$, take $h=\lfloor\eta nH^2/2\rfloor$ and $\epsilon>0$ sufficiently small depending on $\eta$. The probability of at least $\eta nH^2$ such sites is then at most $2^{-h}$. This works simultaneously with probability tending to one for any family of $\exp(o(nH^2))$ such functions of $Y$.

Apply this to $F_Y$ minus the half predicted at $Y-\sum_{i\in R}g_i$ by the rule for $A$, setting the difference to empty when it has size above $\epsilon n$. Define the rule arbitrarily off its support. Allow all $R$ of size at most $nH^3$. There are $\exp(O(nH^3\ln(1/H)))=\exp(o(nH^2))$ choices. With probability tending to one the choice $R=Z$ is allowed by (4), and the difference has size at most $\epsilon n$ by (8). This proves the pair miss bound in probability and then in mean by the second moment estimate. Symmetry deals with all pairs, proving (1).

## Which sites account for the missed triples

For $h=1$ in (6), truncation at $K>2/3$ gives

~~~math
      \mathbb E|Z\setminus B_K(Y)|
          =\mathbb E\sum_{i:p_i(Y)\le KH}p_i(Y)^3
                             \sim \frac4{27}nH^3 .                   \tag{10}
~~~

To prove (2) it suffices by (1) and (10) to show that $A$ misses only $o(nH^3)$ of these low probability sites in expectation. We first build a predictor based only on part of $U_1$, which allows independence from the other two lists given $Y$.

### One prefix rule for two neighboring sizes

Set $b=\lfloor j/8\rfloor$. There is a single rule $B$ taking as input the first $b$ sites of $W$ in their random order and returning a half, such that at **both** sizes $j$ and $j-1$,

~~~math
                 \mathbb E|B\triangle F_Y|=o(n),                      \tag{11}
~~~

using the corresponding sum prediction $F_Y$ at each size. Use an arbitrary half if fewer than $b$ slots are available.

For the proof mix the two laws equally after restricting each to $L\ge j/4$. By [retained length concentration](a-pointwise-ratio-for-random-subsets-of-available-positions.md#pointwise-recovery-at-all-real-orders) this discards probability exponentially small in $M$, so all estimates in (5) persist at each size. In particular the discarded entropy is negligible since the log number of lists is $O(j\ln n)$ and $\ln n=o(M)$. Write $D$ for the size choice together with $L$. For the mixed law the next-slot entropies conditioned on the preceding slots decrease by exchangeability up to length $\lfloor j/4\rfloor$. For $a$ in the interval $[j/12,j/5]$, writing $W_{1:a}$ for the prefix of length $a$, we have

~~~math
        \mathsf H(W_{1:a}\mid D,Y)=a\ln(n/2)+o(M),\qquad
        \mathsf H(W_{1:a})=a\ln(n/2)+o(M).
~~~

Indeed the first equality follows from the conditional prefix entropy used in (7), and the second from the [prefix estimate (7)](from-real-moments-to-the-positions-in-a-list.md#prediction-from-a-prefix) giving information $o(M)$ about the sum and from $\mathsf H(D)=O(\ln j)$. In applying these conclusions first condition on typical length values as in the proof of (6). For completeness, the mean entropy deficit from $a\ln n$ on exceptional length values contributes $o(M)$ as well. At each length it is bounded by the full deficit from $L\ln n$ by subadditivity. That full deficit given $D,Y$ in the sense of averaging over $Y$ at each $D$ has normalized limit $(\ln2)/3+1/2$ on typical lengths by saturation and the sum entropy, and the same limit in mean by (5) and saturation. Hence the nonnegative deficits are uniformly integrable. The same reasoning works when conditioning first on a pair of lengths as in (6) and then dropping the extra length at cost $O(\ln j)$.

Taking secants about $b$ gives $\mathsf H(W_{b+1}\mid W_{1:b})=\ln(n/2)+o(1)$ and the same estimate with $D,Y$ also given. Furthermore $\mathsf H(W_{b+1}\mid D,Y)\le\ln(n/2)+o(1)$ by encoding membership in the predicted half, since the expected fraction missed is $o(1)$ by (6). Thus both the prefix prediction and the prediction from $D,Y$ are close in mean total variation to the law given all these variables. This follows by subtracting entropies and applying Pinsker's inequality. The prediction from $D,Y$ is close to uniform on $F_Y$ by length concentration and the agreement of the length-specific predictions in the proof of (6). Choose $B$ as the largest $\lfloor n/2\rfloor$ entries of the mixed prefix prediction. This gives (11). The next slot falls in $B$ with probability tending to one, and the remaining slots are exchangeable given their length and the prefix. Consequently

~~~math
              \mathbb E|\{a:b\lt a\le L,\ W_a\notin B\}|=o(M).           \tag{12}
~~~

Only the unobserved slots will be used. The conclusions hold under each original law since the two restricted laws occur with equal weights in the mixture and the discarded length probabilities tend to zero.

### Deleting a marked site outside the prefix

For $i\in U_1$ let $J_i$ be its slot in $W$. The rule $B$ is a function of $W$ alone. Therefore conditional independence of the three lists given $Y$ and (12) imply

~~~math
 \mathbb E\sum_{i\in Z\setminus B_K(Y)}
                    \mathbf1_{\{J_i>b,\ i\notin B\}}
     \le K^2 H^2\,\mathbb E|\{a:b\lt a\le L,\ W_a\notin B\}|=o(nH^3).
                                                                    \tag{13}
~~~

Now mark a single site of $Z$ and delete it from all six sets as in (3). Under the uniform law on marked triples, the unmarked initial triple has its original law biased by $|Z|/\mathbb E|Z|$. This density tends to one in mean square by (4). The shorter triple obtained by deletion has the size $j-1$ law biased by the number of sites outside the union of its available sets, normalized to have mean one. This density is uniformly $1+O(j/n)$. Conditional on the shorter triple the inserted site is uniform outside that union. Order its shorter first list uniformly and insert the marked site at a uniform slot.

The original $A$ is unchanged when that common site is removed, provided we keep the original prediction rule from size $j$ applied to the shorter residual sum. Indeed deleting all triple sites now gives exactly the same six residual sets. Under the shorter law this rule still misses $o(M)$ sites of the first subset in expectation, by the two changes of density, the original miss bound and $|U_1|\le j=O(M)$. Its entropy given the shorter sum is at most the entropy of the shorter triple intersection, which is $o(M)$ by (4). Thus (7) at size $j-1$ gives $\mathbb E|A\triangle F_Y|=o(n)$ with $Y$ and $F_Y$ now taken at the shorter size. By (11), $A$ differs from the shorter prefix half on $o(n)$ sites in expectation.

When the marked site is inserted beyond slot $b$, the prefix half stays unchanged. The site is uniform among at least $n-3j$ sites given the shorter triple and its ordering. Thus the probability that it is inserted beyond the prefix and lies in the symmetric difference of the two predictions is $o(1)$. Multiplying by $\mathbb E|Z|$ gives

~~~math
       \mathbb E\sum_{i\in Z}\mathbf1_{\{J_i>b,\ i\in A\triangle B\}}
                                                =o(nH^3).
~~~

Together with (13) this bounds the expected number of sites in $(Z\setminus B_K(Y))\setminus A$ beyond the prefix by $o(nH^3)$. The set itself is independent of the ordering given the three pairs. On $L\ge j/4$ each such site lies beyond the prefix with probability at least $1/2$, and the remaining length event contributes at most $j\exp(-\Omega(M))=o(nH^3)$. This proves (2).

Thus uniform exponential growth would follow if there were a fixed positive separation from the limits implied by (1) for the fractions of pair and triple intersections missed by $A$, at every sparse first triple crossing. More explicitly it suffices to exclude simultaneous convergence of those fractions to zero and one half, respectively, in probability along inputs with $j/n\to0$ and $j^3/n^2\to\infty$. This exclusion remains open.

## The size of the large probabilities at a dominant conjugate

Suppose some conjugate has modulus $e^{\pm h}$ with $h/H\to1$, as in the Salem case. For every fixed $0<\epsilon<1$, (2) holds also with the smaller set

~~~math
                      B^\epsilon(Y)=
                  \{i:p_i(Y)\ge H^{(2+\epsilon)/3}\}.                 \tag{14}
~~~

In particular $\mathbb E|B^\epsilon(Y)|=O(nH^{1-\epsilon})$ by (4) and the third moment identity. We adapt the [entropy estimate for a single window](adjacent-real-moments-and-the-rare-large-conditional-probabilities.md#entropy-gained-from-a-single-window) to the constraint of distinct available positions.

Write $\pi_a=P_a^3/T_a$. First draw $R$ with law $\pi_{j-1}$ and independently choose a uniform site $I$. This experiment will be denoted by $\mathbb U$. Set

~~~math
       q_i(R)=\frac{P_{j-1}(R)}{P_j(R+g_i)},\qquad
       v_i(R)=\Pr_{j-1}(i\in V_1\mid Y=R).
~~~

Use $+\infty$ for the ratio at a zero denominator. If we condition on three equal sums at size $j-1$ and choose the additional uniform site $I$, the event that $I$ is outside the union of the available sets has conditional probability $(1-v_I(R))^3$ given $R,I$. Its unconditional probability is $1-O(H)$ by the union bound. Conditioning on this event produces exactly the uniform marked-triple law at size $j$ by inserting the site. Thus the joint law of the shorter sum and inserted site in that marked experiment differs from $\mathbb U$ by $O(H)$ in total variation. Also $v_I(R)=o(1)$ in probability under both laws since $\mathbb E_{\mathbb U}v_I(R)=(j-1)/n$.

For the inserted site, deletion from a **single** representation gives the exact formula

~~~math
           p_I(R+g_I)=\frac{j}{2(n-j+1)}
                                   (1-v_I(R))q_I(R).                 \tag{15}
~~~

Here the denominator defining $q_I$ is positive under the marked law. The factor $1-v_I$ accounts for the requirement that the site was unavailable in the shorter experiment.

Put $a=\ln(1/H)$ and $\ln_+ t=\max(0,\ln t)$ for $t>0$. We claim

~~~math
          \liminf \mathbb E_{\mathbb U}
                    \min(1,3\ln_+ q_I(R)/a)\ge1/2 .                  \tag{16}
~~~

To prove this let $b=\lfloor1/h\rfloor$ and $D=\lceil(\ln(1/h)+10)/h\rceil$. For one window $J$ of $b$ sites, with $I_J$ uniform in it independently of $R$, put $X=R+g_{I_J}$ and write $`P_J^*`$ for its law. The entropy increment is

~~~math
       \mathsf H(X)-\mathsf H(R)
                 =\mathbb E\ln\frac{\pi_{j-1}(R)}{P_J^*(X)} .
~~~

The logarithm is bounded above by $\ln b$ since one choice in the window produced $X$. When $P_j(X)>0$ it equals

~~~math
          3\ln q_{I_J}(R)+\ln(T_j/T_{j-1})
                                    +\ln\frac{\pi_j(X)}{P_J^*(X)} .
~~~

The middle term is eventually negative and the positive part of the last term has expectation at most one, using $\ln_+ t\le t$ on the positive support. Thus the increment is at most

~~~math
           \mathbb E\min(\ln b,3\ln_+ q_{I_J}(R))+1 .
~~~

This bound includes the case $P_j(X)=0$, by the infinite-ratio convention.

Take all full windows whose starts have a prescribed residue modulo $D$, and add one power independently from each. By the [dominant conjugate separation estimate](../2026-12-19/sparse-digits-at-the-logarithmic-scale-for-a-dominant-conjugate.md#a-finite-construction), reversing the order if necessary, the sum of the added powers determines all the choices. This uses only binary equalities, so also holds after reduction. There are $(1+o(1))M/a$ windows in each residue class since $D=o(n)$, and $\ln b=a+o(1)$. Thus the added sum has entropy $M+o(M)$. As $\mathsf H(R)=M/2+o(M)$ by the preceding entropy calculation at size $j-1$, the gain is at least $M/2-o(M)$. It is bounded above by the sum of the individual gains by data processing with independent noise.

Sum over all $D$ residue classes. Each site occurs in at most $b$ windows, with weight $1/b$ each time. Consequently

~~~math
         D(M/2-o(M))\le
              n\mathbb E_{\mathbb U}\min(\ln b,3\ln_+q_I(R))+n .
~~~

Since $DM\sim na$ this proves (16).

The expectation in (16) differs by $o(1)$ under the marked law. By (10) and (4), a marked site has $p_I(Y)\le KH$ with probability tending to $1/2$, for any fixed $K>2/3$. By (15), on this event $q_I(R)$ is bounded outside a set of probability $o(1)$. Its contribution to the bounded expectation is therefore $o(1)$. The integrand must tend to one in probability on the complementary event, since the mass remaining tends to $1/2$. In particular there $q_I(R)\ge H^{-(1-\epsilon/2)/3}$ except with probability $o(1)$. By (15) this implies $p_I(Y)\ge H^{(2+\epsilon)/3}$ eventually outside another event of vanishing probability. Hence

~~~math
       \mathbb E|Z\cap(B_K(Y)\setminus B^\epsilon(Y))|=o(nH^3).
~~~

This proves (14) by (2). The argument gives a lower scale for the large probabilities and leaves their precise size undetermined.
