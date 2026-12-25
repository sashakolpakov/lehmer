# How much a periodic reading reveals about a zero subrelation

## Even positions in every large zero subrelation

For a prime $p$ of bit length $n$ and a multiplier $x$ of order at least $n$, put

~~~math
       S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|.
~~~

Suppose uniform exponential growth fails and take any minimizing pair on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#statement-at-the-original-bit-length). Take $m$ even with $m/S\to t\in(0,1]$. Fix $m/2$ plus signs and $m/2$ minus signs. Draw $m$ independent uniform positions $`i_l\in[0,n)`$ with replacement, conditional on the total signed sum being zero. Write

~~~math
      Z_G=\sum_{l\in G}\sigma_l x^{i_l},\qquad
      E_G=\sum_{l\in G:\ 2\mid i_l}\sigma_l x^{i_l}
                      \qquad\text{in }\mathbb F_p.
~~~

The set $G$ selects slots of the two lists. The parity test is on the **positions drawn** in those slots.

**Theorem.** Fix $`0<\epsilon<\delta`$ and any target set $T$ of size $\exp(o(S))$. For arbitrary sets $`D_k\subseteq\mathbb F_p`$ chosen before drawing the lists, with $`|D_k|\le\exp(k-\epsilon S)`$,

~~~math
 \boxed{\displaystyle
      \Pr\{\exists G:\ k=|G|\ge\delta S,\ Z_G\in T,\ E_G\in D_k\}
                     \le \exp(-c S)}                                 \tag{1}
~~~

for some $c>0$ and sufficiently large inputs. The [two-selection bound (15)](#uniformity-over-all-selected-subrelations) gives the same estimate for differences of two readings, using the number of slots on which the selections disagree. The one-selection bound includes all zero subrelations by taking $`T=\{0\}`$. For example, except with exponentially small probability, no such large subrelation also vanishes at $-x$, since its value there is $`2E_G-Z_G`$. The coefficient of $k$ is sharp for the entire return, as shown below.

This is a statement about the distribution across returns. A single return can have very few zero subrelations. The proof will allow an arbitrary rule for picking one, as well as changes to the probability law.

## The rank for an arbitrary fixed period

Fix an integer $q\ge2$ and a fixed integer matrix $C$ with $q$ columns, numbered from zero. Set

~~~math
      Z_{G,j}=\sum_{l\in G:\ i_l\equiv j\bmod q}\sigma_l x^{i_l},
                \qquad Y_G=C(Z_{G,j})_{0\le j\lt q}.
~~~

Use the [minimizing lift](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) $\alpha$ of $x$. With $K=\mathbb Q(\alpha)$, $F=\mathbb Q(\alpha^q)$, $e=[K:F]$ and $`a_j=\alpha^j`$, let $h$ be the rank over $F$ of

~~~math
    (z_j)_j\longmapsto C(a_jz_j)_j
       \quad\text{on}\quad
    \left\{z\in F^q:\ \sum_j a_jz_j=0\right\}.                         \tag{2}
~~~

The output is in a product of copies of $K$ viewed over $F$. Both $h$ and $e$ can be read afresh at each input.

Allow **any** law on the lists of relative entropy $o(S)$ from the conditional return law. Choose $G$ by any rule, including randomization, with Shannon entropy $`\mathsf H(Z_G)=o(S)`$ in nats. Then

~~~math
          \boxed{\displaystyle
                 \mathsf H(Y_G)=\frac he\,\mathbb E|G|+o(S).}         \tag{3}
~~~

For the entire return one can take any $t\in(0,\infty)$, with $\min(m,S)$ replacing $`\mathbb E|G|`$. In this case, writing $P$ for the mass function of $`Y_{[m]}`$ under the original return law, for each fixed $\epsilon>0$,

~~~math
   \Pr\left\{\left|-\ln P(Y_{[m]})-\frac he\min(m,S)\right|
                  \ge\epsilon S\right\}\le \exp(-c_\epsilon S).        \tag{4}
~~~

Two rank computations give concrete exponents.

* If $q$ is prime then $e=1$. Indeed $e\mid q$ by the [ratio description](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#the-rank-of-a-set-of-rows) and $`e<q`$ by strict rank there, using [exponent gcd one](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#local-equidistribution-at-minimizing-inputs). Thus $h$ is the row rank of $C$ modulo the all-ones vector over $\mathbb Q$. Reading all classes gives $h=q-1$. Reading any one gives $h=1$.
* If $C$ indicates a nonempty proper subset $J$ of the classes, the image in (2) is the intersection of the spans of the $`a_j`$ on $J$ and outside $J$. Thus for $r(J)$ the dimension of the first span and $`b=|J|/q`$, the [row rank bound (2)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#the-rank-of-a-set-of-rows) gives

~~~math
                 h=r(J)+r(J^c)-e\ \ge\ e b(1-b)>0.
~~~

## Conditioning on the counts

Write $H=\ln M(\alpha)$, $d=\deg\alpha$. The lift has $nH\sim S$, $S=o(n)$, $d\ln(6n)=o(S)$. We work at $\alpha$ throughout. Equality of all readings used in (3), including the conditioning sum, transfers exactly. A nonzero difference has absolute norm at most $`\exp(nH+O(d\ln(6n)))<p`$ and cannot reduce to zero.

Partition the slots into two parts $G,G^c$ indexed by $a$, or just one part for the whole return. As an aid for integer coefficients, independently give each slot one of $L$ equiprobable labels after making the selection. Here $L\ge1$ is arbitrary and fixed. Within each part form $R=qL$ rows indexed by $u=(j,\ell)$, where $j$ is the residue of the drawn position and $\ell$ is the label. Each row has column $`b_u=a_j`$ and contains an ordered word $`X_{au}`$ of the indices $`(i_l-j)/q`$ of its slots, in their original order within each sign, positive signs first. Write

~~~math
       T_{au}=\sum_{\text{row }au}\sigma_l(\alpha^q)^{(i_l-j)/q},
           \qquad \sum_u b_u T_{au}=Z_a
~~~

with $`Z_a`$ read at the lift. Let $W$ record the row counts by sign and part and the part sums $`Z_a`$. We have $\mathsf H(W)=o(S)$ since both part sums are determined by $`Z_G`$ and the counts cost $`O_{q,L}(\ln(2+m))`$. At fixed $W$ write $`k_{au}`$ for the row lengths and $`m_a=\sum_u k_{au}`$.

Let $D$ be the relative entropy of the full array of ordered words at this value of $W$ from the product of uniform words on their respective alphabets of sizes $`N_j=n/q+O(1)`$. Put $\phi(v)=\min(1,v)+v\ln(1/\min(1,v))$ for $v>0$. Then

~~~math
      \mathbb E\left[D+\sum_{a,u}k_{au}\ln(Rk_{au}/m)\right]
                       \le S\phi(m/S)+o(S).                          \tag{5}
~~~

Indeed the original list of positions with its independent labels has entropy $m\ln(nL)-S\phi(m/S)+o(S)$ by the [return probability](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers), uniformity on returns and the relative entropy assumption. It can be reconstructed from $W$, the words and their interleaving. The interleaving has at most $`m!/\prod k_{au}!`$ choices, of log at most $`\sum k_{au}\ln(m/k_{au})`$. The conditional word entropy is $`\sum k_{au}\ln N_j-D`$. This proves (5), with zero terms omitted. It charges even selections depending on the entire list.

## Equality in the cost of a return

At fixed $W$ let $`D_{au}`$ be the marginal word divergences and $`h_{au}=\mathsf H(T_{au}\mid W=w)`$. For any set $I$ of row indices let $\mathrm{TC}(I)$ denote the sum of the marginal entropies of the row sums in $I$ minus their joint entropy, all at this same $w$. It is nonnegative, being the divergence from the product of the marginals. Write $\mathrm{TC}$ for its value on all rows. By first comparing with the product of the word marginals, then applying data processing,

~~~math
          D\ge\sum_{a,u}D_{au}+\mathrm{TC},\qquad
          \mathrm{TC}=\sum_a\sum_{u\in B_a}h_{au}
                           +\mathrm{TC}(\mathcal N).                 \tag{6}
~~~

Here $`B_a`$ is any basis of the row columns in part $a$ and $\mathcal N$ consists of all remaining indices. Indeed the other sums and $W$ determine all basis sums by the displayed constraints on $`Z_a`$.

The uniform vector of entries $\theta=e/R$ is in the relative interior of the convex hull of basis indicators, with all directions of coordinate sum zero allowed. To see this, a nonempty proper subset of the $R$ columns has rank strictly larger than $\theta$ times its size. Project to the distinct residues present and use the strict [rank bound](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#the-rank-of-a-set-of-rows), or use rank $e$ if all residues occur. For any weights, sorting in decreasing order and greedily choosing independent columns gives a basis attaining the rank on every initial segment. Summing by parts gives

~~~math
       \max_B\sum_{u\in B}h_{au}-\theta\sum_u h_{au}
                  \ge R^{-1}(\max_u h_{au}-\min_u h_{au}).           \tag{7}
~~~

In fact every proper nonempty segment has rank excess at least $1/R$. This quantitative inequality suffices below.

With $M=S/e$ define

~~~math
     \Phi_M(k,v)=\inf_{0\lt w\le1}\{vMw+k\ln(1/w)\}.
~~~

Uniformly in the counts and conditional laws for each fixed $`0<v<1`$,

~~~math
             D_{au}+v h_{au}\ \ge\ \Phi_M(k_{au},v)-o(S).           \tag{8}
~~~

Indeed the unit $\alpha^q$ has degree $d/e$, log measure $qH/e\to0$ and $`N_j qH/e=M+o(S)`$. The [independent list estimate (10)](what-a-partial-word-reveals-about-a-return.md#costs-on-a-single-interval) with $c=1/v$ applies to the prescribed signs in the row. Multiplying its Rényi entropy bound by $v$ gives (8) by the [relative entropy inequality (4)](the-sums-on-overlaps-of-two-selected-parts-of-a-return.md#the-cost-of-a-partial-word). There are only finitely many possible $e$, so one can use any fixed finite collection of tests for each.

Set $B=S/R=\theta M$ and $`f_B(k)=0`$ for $0\le k\le B$, $`f_B(k)=B-k+k\ln(k/B)`$ for $k>B$. At $v=\theta$ the count terms in (5) cancel exactly against the logarithms in (8),

~~~math
 \sum_{a,u}\left(\Phi_M(k_{au},\theta)+k_{au}\ln(R k_{au}/m)\right)
            =m(1+\ln(S/m))+\sum_{a,u} f_B(k_{au}).                   \tag{9}
~~~

For $t\le1$ the first term is $S\phi(m/S)+o(S)$. For $t>1$ there is just one part and convexity gives $`\sum_u f_B(k_u)\ge R f_B(m/R)`$, making the right side at least $S\phi(m/S)$ eventually.

Consequently all the excesses in (5)–(9) have expectation $o(S)$, with the errors of (8) included to make its excesses nonnegative. In particular (6) and (7) allow choosing maximizing bases at each $w$ and give

~~~math
 \begin{aligned}
    \mathbb E\sum_a(\max_u h_{au}-\min_u h_{au})&=o(S),
    \\ \mathbb E\,\mathrm{TC}(\mathcal N)&=o(S)
                  \qquad\text{for every choice of bases}.
 \end{aligned}                                                       \tag{10}
~~~

For the second line use that any basis sum differs from $`\theta\sum_u h_{au}`$ by at most $e$ times the range.

The derivative of $`\Phi_M(k,v)`$ in $v$ is $\min(M,k/v)$, including at the joining point. It is $`O_R(S)`$-Lipschitz near $\theta$ uniformly in $k\le m$ for bounded $m/S$. Apply (8) at $\theta\pm\eta$ and compare with the equality in mean at $\theta$. Taking both signs bounds the mean absolute difference of $`h_{au}`$ from $`\min(M,k_{au}/\theta)`$ by $`O_R(\eta S)+o(S)/\eta`$. Let $\eta$ decrease to zero after taking limits.

For $t\le1$, (9) gives $`\mathbb E(k_{au}-B)_+=o(S)`$ since the normalized penalty is strictly positive for a fixed normalized excess. For $t>1$, equality to $o(S)$ in the convexity bound gives $`k_u=m/R+o(S)`$ in mean absolute error, since the supporting line at $m/R$ touches only there after scaling by $S$ and passing to the limit. Combining with (10), in both cases we have in mean absolute error

~~~math
             k_{au}=m_a/R+o(S),\qquad
             h_{au}=\min(m_a,S)/e+o(S).                              \tag{11}
~~~

For the first case use $`\sum_u k_{au}=m_a`$ and the fact that all $`k_{au}/\theta`$ now agree up to $o(S)$ in this sense.

## Recovering the rank in entropy

Use the selected part, omitting its index $a$. Write $`J=\min(m_a,S)/e`$, and $`T_j`$ for the sum in residue $j$ before splitting into labels. First use $L=1$. For a basis $`B_0`$ of the columns $`a_j`$, all possible row vectors with a fixed total form a subset of a translate of the kernel in (2). The nonbasis rows give free coordinates on this affine space. For the lower bound choose $h$ independent columns of the output map in these coordinates. Given $W$, the output and the other free coordinates, the $h$ corresponding row sums are determined. Thus the conditional entropy of the output is at least the sum of their marginal entropies less the total correlation of the free coordinates. By (10)–(11) this gives $`\mathsf H(Y_G)\ge h\mathbb E J-o(S)`$.

For the upper bound use $`B_0`$ to write each output in coordinates over $F$. Choose $h$ scalar coordinates determining the output given its part total, by selecting independent rows of the linear map on the kernel. We show each scalar costs at most $\mathbb E J+o(S)$.

For a row $`(c_j)_j`$ of $C$ and a basis index $b$, write $`w_{bj}`$ for the $b$-coordinate of $`a_j`$. Subtracting $`c_b`$ times the $b$-coordinate of the known total leaves

~~~math
             V=\sum_{j\notin B_0}(c_j-c_b)w_{bj}T_j .                \tag{12}
~~~

Write $`V=\sum_{i=1}^L(-1)^{i-1}D_i`$ where each $`D_i`$ is either zero or a single $`w_{bj}T_j`$, with repetitions allowed. Inserting zeros gives one common bounded $L$ for all choices of basis and coordinate. Use this $L$ for the independent labels in (5)–(11). Choose as pivots the last label of each basis row. Put $`A_i=T_{(b,i)}`$ for $`1\le i<L`$ and $`A_0=A_L=0`$. Consider

~~~math
                      V_i=D_i+A_{i-1}+A_i .
~~~

At fixed $W$ each $`V_i`$ is a partial sum of the nonpivot terms in the $b$-coordinate equation for the total. In particular $`T_j`$ in $`D_i`$ uses all labels of the nonbasis row $j$. Conditional on the omitted nonpivot sums, $`V_i`$ is a known translation of the negative of the pivot sum. Removing the conditioning increases entropy by at most the total correlation of the nonpivots, by data processing on the two disjoint sets of terms. Therefore $`\mathsf H(V_i\mid W)\le\mathbb E J+o(S)`$.

The alternating sum of the $`V_i`$ equals $V$. Given all nonpivot sums except $`A_1,\ldots,A_{L-1}`$, this $V$ is already known and the tuple $`(V_i)_i`$ recovers all those omitted $`A_i`$ successively. Their joint entropy given the other nonpivots and $W$ is at least $(L-1)\mathbb E J-o(S)$ by (10)–(11). The chain rule gives

~~~math
       \mathsf H(V\mid W)
          \le\sum_i\mathsf H(V_i\mid W)-(L-1)\mathbb E J+o(S)
          \le\mathbb E J+o(S).
~~~

Since $\mathsf H(W)=o(S)$ this proves the upper bound. For $t\le1$ the truncation in $J$ costs $o(S)$, proving (3).

## Two selections and the cost of the signs

In fact (3) holds for differences with the **full** size of the symmetric difference. For two arbitrary selections $G,B$ with $`\mathsf H(Z_G)+\mathsf H(Z_B)=o(S)`$, still under any allowed change of law and $`0<t\le1`$,

~~~math
          \boxed{\displaystyle
         \mathsf H(Y_G-Y_B)=\frac he\,\mathbb E|G\triangle B|+o(S).}  \tag{13}
~~~

First let $N$ be the number of subsets of slots of the original return with signed sum zero. Under every allowed law,

~~~math
                              \mathbb E\ln N=o(S).                   \tag{14}
~~~

Indeed pick a uniformly random zero subrelation given the lists and apply (5)–(9) with it as the selected part. The encoding in (5) also recovers the selection since the interleaving records the part of every slot. Its conditional entropy $\mathbb E\ln N$ can therefore be **added to the left side** of (5). The lower bounds (6)–(9) leave only $o(S)$ for this term.

Uniformly interleave the positive and negative lists, preserving order within each. The resulting signed word has entropy $m\ln(2n)-S\phi(m/S)+o(S)$ because one recovers both lists and the interleaving, of entropy $\ln\binom m{m/2}$. Given the unsigned positions, the number of possible signings with sum zero, even without balance, is exactly $N$. Indeed they are obtained from any one returning signing by flipping the signs on a zero subrelation. This count is unchanged by the interleaving. Thus by (14) the **unsigned positions alone** retain this entropy up to $o(S)$.

Flip every sign on $B$, retaining the interleaved order. The new word still has entropy at least $m\ln(2n)-S\phi(m/S)-o(S)$, since its unsigned positions did not change. Its total is $`-2Z_B`$ and its sum on $G\triangle B$ is $`Z_G-Z_B`$. Both have entropy $o(S)$.

The proof of (3) applies unchanged to such a word with random signs and a total of entropy $o(S)$. Indeed include both part sums in $W$ as before. In (5) transmit the sign pattern at a cost at most $m\ln2$, canceled by the extra $m\ln2$ in the word entropy bound. All subsequent steps use only (5), the part equations and prescribed signs within each row at fixed $W$. Reading $G\triangle B$ in this word gives exactly $`Y_G-Y_B`$ and proves (13).

## Uniformity over all selected subrelations

In (1) one may replace $`E_G`$ by $`Y_G`$ and use $`|D_k|\le\exp(hk/e-\epsilon S)`$, with the sets in the appropriate product of prime cycles. Otherwise along a subsequence the event has probability $\exp(-o(S))$. Condition on it and pick any witnessing $G$. This changes relative entropy by $o(S)$ and $`\mathsf H(Z_G)\le\ln|T|`$. Yet encoding $k$ and the index in $`D_k`$ gives

~~~math
        \mathsf H(Y_G)\le \ln(m+1)+(h/e)\mathbb E|G|-\epsilon S,
~~~

contradicting (3). The even-position case is $q=2$.

The same argument using (13) gives the simultaneous estimate

~~~math
 \Pr\{\exists G,B:\ Z_G,Z_B\in T,\ k=|G\triangle B|\ge\delta S,
                   \ Y_G-Y_B\in D_k\}\le\exp(-c S).                   \tag{15}
~~~

For example with $q=2$, except with exponentially small probability, any two zero subrelations giving the same sum on even positions differ on fewer than $\delta S$ slots. No union bound over choices of subrelations was needed.

For (4) put $A=(h/e)\min(m,S)$. There are at most $\exp(A-\epsilon S)$ atoms of probability at least $\exp(-A+\epsilon S)$. Conditioning on that tail if it has probability $\exp(-o(S))$ contradicts the lower entropy bound. On the opposite tail, the conditional mass of each atom would be at most $\exp(-A-\epsilon S+o(S))$, contradicting the upper bound. This proves both exponential estimates.

The estimates give a possible obstruction to slow binary growth. For example, at $m=2\lfloor S/4\rfloor$, finding even one minimizing pair on which a positive fraction of returns have a large zero subrelation with even sum in a prescribed small set as in (1) would exclude that width from the retained bands once the inputs are sufficiently large. To contradict failure of uniform growth it suffices to do so with fixed positive margins in bands whose indices have divergent reciprocal sum, by the [exceptional band bound](linear-masks-throughout-almost-every-dyadic-band.md#statement-at-the-original-bit-length). Finding such concentration is open.
