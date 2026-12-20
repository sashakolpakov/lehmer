# Locating both lists of an equal sum from a short sample

Take two uniform ordered lists of $j$ positions, sampled with replacement, and condition on their sums of powers being equal. If growth fails there are inputs at which **a vanishing fraction of one list predicts a common set containing almost all entries of both lists**. Knowing only the residue of the common sum also suffices. The [fixed test at the end](#a-fixed-test-with-a-single-residue) uses just one residue and the lower half of a list of representation counts.

## A finite prediction question

Take an $m$-bit prime $p$ and $x$ of multiplicative order at least $m$. Let $L,R$ be independent ordered lists in $[0,m)^j$ with all indices sampled independently and uniformly. Write

~~~math
       S(L)=\sum_{s=1}^j x^{L_s}\pmod p,\qquad
       M_j=\Pr(S(L)=S(R)),\qquad
       q=\min\{j\ge1:(2j)^{2j}M_j\ge(2j)!\}.
~~~

Denote the conditional law given equality by $\mathbb P_j$. For $0<\theta<1/4$, set $j=\lfloor\theta q\rfloor$ and $k=\lfloor j/10\rfloor$. A predictor sees $L_1,\ldots,L_k$ and names a set of at most $\lfloor2\theta m\rfloor$ indices. Its score is its probability of containing $R_1$ under $\mathbb P_j$. The input $p,x$ is known. We allow arbitrary functions of the sample. At sufficiently large inputs $j\to\infty$ by $M_q\le M_1=1/m$.

**Criterion.** Uniform exponential growth of the ordinary binary subset sums is equivalent to the following statement.

> For one fixed rational $0<\theta<1/4$, at every sufficiently large eligible input, every predictor has score at most $3/4$.

Under failure the best score tends to **one** on a common sequence for every fixed $\theta$. Moreover a predictor can name a set of size $(\theta+o(1))m$ from just $o(j)$ slots and score $1-o(1)$. At every sufficiently large input the optimal score $P$ satisfies

~~~math
        P\le \frac{\ln(2em/j)+2\ln2}{2(1-k/j)\ln(1/(2\theta))}.         \tag{1}
~~~

Apply the same predictor to the prefix of each list. Use each prediction to test all $j-k$ remaining slots of the other list. Every test has success probability $P$ by symmetry. Relative entropy of $\mathbb P_j$ against independent sampling is $-\ln M_j$. In the chain rule reveal both prefixes first. Conditional on them the reference law on the remaining slots is still independent uniform. By subadditivity of entropy and projection to each success indicator the cost is at least

~~~math
               2(j-k)\big(P\ln(1/(2\theta))-\ln2\big).
~~~

Here the binary entropy is at most $\ln2$ and the conditional reference probability of a hit is at most $2\theta$. On the other hand $M_j\ge(j/(2em))^j$ by counting permutations of lists with distinct indices. Indeed $q\le m/2$ for large $m$ by $M_{\lfloor m/2\rfloor}\ge1/p$ and Stirling. This proves (1).

Under uniform growth $q\gg m$ by the [dissociation comparison](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#weighted-estimates-and-the-size-of-a-dissociated-subset) and shattering the lexicographically first representatives of the ordinary sums. Thus as $\theta\downarrow0$ the upper bound in (1), after taking an upper limit in $m$, has upper limit at most $5/9$. This proves necessity. The converse will follow from the next theorem.

## Localization and the common sum

Allow arbitrary widths $m$. Suppose $x$ is a root modulo $p$ of the minimal polynomial of a nontorsion unit $\beta$ of degree $d$ and log Mahler measure $H$, with

~~~math
       H\to0,\qquad M=mH\to\infty,\qquad d\ln(3m)=o(M),\qquad
                         (M-\ln p)_+=o(M).
~~~

Take $j/q\to\theta$ for fixed $0<\theta<1$. We have $2q\sim M$ by the [return rate (10)](the-phases-at-a-fraction-of-the-factorial-crossing.md#the-return-probabilities-and-the-crossing). Use nats throughout.

**Theorem.** There is a deterministic family $\mathcal A$ of $\exp(o(j))$ subsets of $[0,m)$, all of size $(\theta+o(1))m$, with the following properties under $\mathbb P_j$.

* One can select a member $A$ such that the two lists together have only $o(j)$ slots outside $A$ in probability. Moreover, for any deterministic family $\mathcal B$ of $\exp(o(j))$ tests $B\subseteq[0,m)$ specified in advance, the construction gives

~~~math
         \max_{B\in\mathcal B}
          \left|\frac1j\#\{s:L_s\in B\}
                           -\frac{|A\cap B|}{\theta m}\right|
                       \longrightarrow0                              \tag{2}
~~~

in probability, and likewise on the right. The tests can include $\mathcal A$ itself.

* Up to changing $o(m)$ positions in probability, one can find $A$ from the first $k_0=o(j)$ slots of either list, or from the common sum $Y=S(L)=S(R)$ alone. The expected fraction of slots missed tends to zero for each of these choices.
* For any prescribed half $U$ of the $2j$ slots, keep the sign given by its side and let $Y_U$ be its signed sum. Then

~~~math
      \boxed{\displaystyle
      \mathsf H(U)=j\ln(\theta m)+o(j),\qquad
      \mathsf H(Y_U)=2j+o(j).}                                        \tag{3}
~~~

In particular this holds for $U=L$ and $Y_U=Y$. A short sample also determines the distribution of the next slot, as detailed below. Under failure of uniform growth, the [selection theorem (1)–(2)](../2026-12-19/selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime) supplies the hypotheses of this theorem along a sequence at the full bit length for every minimizing pair. There is no assumed shape for $A$.

## Adding independent noise to the returning pair

The key is to turn a return at exactly $j$ into a binary collision on a random set. For each position $i$ start with three independent Poisson variables $N_i^+,N_i^-,W_i$ of means $H/2,H/2,H$, independently between positions. Condition on

~~~math
          \sum_i N_i^+=\sum_i N_i^-=j,\qquad
                     \sum_i(N_i^+-N_i^-)x^i=0\bmod p.
~~~

After ordering the two signed lists uniformly we have exactly $\mathbb P_j$, and $W$ is still independent. The conditioning probability is

~~~math
      e^{-M}\frac{(M/2)^{2j}}{(j!)^2} M_j=\exp(-M+o(M)),             \tag{4}
~~~

by $\ln M_j=2j(\ln\theta-1)+o(M)$ and Stirling.

Put $K_i=N_i^++N_i^-+W_i$ and $`J=\{i:K_i>0\}`$. Before conditioning, given $K$, each of the $K_i$ labels independently takes $+1,-1,0$ with probabilities $1/4,1/4,1/2$. Thus the signed sum is a difference of two independent fair binary readings on a multiset. Dropping the two total constraints bounds the probability of the conditioning event given $K$ by the binary collision probability on the **set** $J$ modulo $p$. Indeed deleting copies only increases the squared norm of the law, by convolution.

Write $C(J)$ for the binary collision probability on $J$ at $\beta$ before reduction. As in the [comparison (5)](the-phases-at-a-fraction-of-the-factorial-crossing.md#sampling-a-subset-from-a-large-frequency), the modular probability is at most $\exp(o(M))C(J)$ uniformly. The difference distribution is maximal at zero, and the ideal norm bound permits only $\exp(o(M))$ native differences in the zero residue class. Let $\mu$ be the law of $J$ after conditioning and $\pi$ the independent retention law with odds $e^{2H}-1$. We have

~~~math
        \mu(J)\le \pi(J) C(J)e^{M+o(M)},\qquad
             D(\mu\Vert\pi)+\mathbb E[-\ln C(J)]\le M+o(M).          \tag{5}
~~~

We also have $\mathbb E|J|=O(M)$ and $\sum_i\max(K_i-1,0)=o_{\Pr}(M)$. For the latter, before conditioning, for any fixed $b>0$ the log moment at $b$ of that sum is $O_b(mH^2)=o(M)$ by the Poisson series. For any fixed positive deviation on scale $M$, take $b$ large enough to overcome (4). Consequently $|J|/M\to1+\theta$ in probability.

## Separating the noise from the positions of the lists

The law $\mu$ need not have bounded insertion odds. We explain why the [short description inequality (3)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#what-needs-to-be-proved) still gives a random profile $F\in[0,1]^m$ selected from a deterministic list of size $\exp(o(M))$, with

~~~math
       \mathbb E[-\ln C(J)]\ge
             (\ln2)\mathbb E\sum_{i\in J}(1-F_i)
                         +H\mathbb E\sum_i F_i-o(M).                  \tag{6}
~~~

As usual it is enough to get the assertions with arbitrarily small fixed tolerances on a further subsequence of every subsequence, then diagonalize. The relative entropy of $\mu$ against independent retention with odds $H$ is $O(M)$ by (5) and $\mathbb E|J|=O(M)$. Apply the [deletion estimate (4)](fractional-moments-of-balanced-signings-on-a-random-set.md#a-deletion-estimate-for-laws-on-sets) at a large fixed $b$. It provides $I\subseteq J$ with insertion odds at most $bH$ and expected deletions $O(M/\ln b)$. Apply the short description inequality to $I$. Since $C(J)\le C(I)$ and each deleted term costs at most $\ln2$ in (6), choosing $b$ sufficiently large gives the assertion to any fixed tolerance.

The list initially depends on an independent seed and has expected size $\exp(o(M))$. We can discard the seeds with size above $(1+M)$ times the expectation. This loses $o(M)$ in the averaged right side since the sum there is nonnegative and bounded by $(\ln2)|J|+M$ and the seed is independent of $J$. More explicitly choose the best member for each $J$ by minimizing the right side, and fix one of the remaining seeds with mean cost no larger than the remaining average. This gives a deterministic list. If the desired uniform errors or failure probabilities failed to tend to zero at some fixed tolerance along a subsequence, this construction at tolerances tending to zero on a further subsequence would contradict that failure.

Combining (5) and (6), use $\ln\pi(J)=-2M+|J|\ln(2H)+O(H|J|)$ and independent retention $\pi_f$ with odds $H2^{f_i}$ at site $i$. Writing $\mu_f$ for the law of $J$ given the selected profile $f$, we get

~~~math
     \mathbb E D(\mu_F\Vert\pi_F)
                 +H\mathbb E\sum_i(1+F_i-2^{F_i})\le o(M).            \tag{7}
~~~

Indeed the difference between $\mathsf H(J)$ and $\mathsf H(J\mid F)$ is bounded by the log list size, and $\sum_i\ln(1+H2^{f_i})\le H\sum_i2^{f_i}$. Both terms in (7) are nonnegative. The second forces $\sum_i\min(F_i,1-F_i)=o_{\Pr}(m)$ by concavity on each half of the interval.

Write $`A=\{i:F_i\ge1/2\}`$. Include every such rounding of a list member among the tests $\mathcal B$. Conditional on $F=f$, under the reference $\pi_f$ the count in each test $B$ has mean $H\sum_{i\in B}2^{f_i}+O(mH^2)$ and the probability of a deviation of $\epsilon M$ is at most $2e^{-c_\epsilon M}$ by the exponential moment of independent indicators. Take a union bound over the tests. By binary relative entropy an event with reference probability at most $e^{-cM}$ has probability at most $(D+\ln2)/(cM)$, so (7) transfers simultaneous concentration to the actual law. Rounding the means therefore gives, uniformly over the tests,

~~~math
                 |J\cap B|=H(|B|+|A\cap B|)+o_{\Pr}(M).
~~~

The full interval as a test gives $|A|/m\to\theta$ in probability. Keep only the rounded sets of size $(\theta+o(1))m$, with a tolerance decreasing sufficiently slowly, replacing the selection on the exceptional event arbitrarily. These sets form $\mathcal A$.

The independent Poisson noise has $\sum_{i\in B}W_i=H|B|+o_{\Pr}(M)$ simultaneously by the same concentration and union bound. This works for the selected set too, by including the entire deterministic list. Subtract the noise and use the bound on repeated labels after (5) to get

~~~math
              \sum_{i\in B}(N_i^++N_i^-)=H|A\cap B|+o_{\Pr}(M).
                                                                         \tag{8}
~~~

In particular the two lists together have $o_{\Pr}(M)$ entries outside $A$.

For completeness the signs split evenly on every test. Before conditioning, multiply the indicator of the return equation alone by $\exp(t\sum_{i\in B}(N_i^+-N_i^-))$, for $|t|\le1$. Fourier inversion bounds its expectation in modulus by

~~~math
          e^{-M+H|B|(\cosh t-1)}\,
          \mathbb E_\xi\exp\left(H\sum_i\cos(2\pi\xi x^i/p)\right)
                        \le \exp(-M+O(Mt^2)+o(M)).
~~~

Indeed the Poisson formula replaces the real part of the phase by its product with $\cosh t$ on $B$. The last bound is [the critical exponential estimate (4)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-bound-for-the-exponential-moment-and-a-matching-count). Restoring the size restrictions can only decrease the expectation of the original positive weight. Divide by (4) and apply exponential Markov with small fixed $t$ of either sign. A union bound gives $\sum_{i\in B}(N_i^+-N_i^-)=o_{\Pr}(M)$ uniformly. This proves (2) by (8).

The proof up to now selects $A$ with auxiliary randomness. We may simply choose the set in the list containing the most entries of $L$, breaking ties deterministically. By (2) with tests including the list, every such maximizer differs from the original choice on $o_{\Pr}(m)$ positions. Thus (2) continues to hold with this choice.

## Two ways to recover the set

Pick $k_0\to\infty$ with $\ln|\mathcal A|=o(k_0)$ and $k_0=o(j)$. In each list take a member of $\mathcal A$ containing as many of the first $k_0$ entries as possible. Given the two unordered multisets, each prefix is a uniform sample without replacement from its slots. By the bounded sampling inequality, for each test its sample proportion differs from the list proportion by more than $\epsilon$ with probability at most $2e^{-2k_0\epsilon^2}$. This also follows by bounding the exponential moment by its with-replacement version, using the elementary symmetric mean inequality for the exponential weights. Apply a union bound over the list. By (2) the two estimates $A_L,A_R$ each differ from $A$ in symmetric difference by $o_{\Pr}(m)$. The expected normalized differences tend to zero since they are bounded.

Given the residue $Y$, the lists are independent uniform representations of the same sum. Choose $A_Y\in\mathcal A$ minimizing $\mathbb E[|A_L\triangle A_Y|\mid Y]$. Since $A_R$ is an independent copy of $A_L$ given $Y$, this minimum is no larger than $\mathbb E[|A_L\triangle A_R|\mid Y]$. Thus $|A_Y\triangle A|=o_{\Pr}(m)$ by the triangle inequality. Apply (2) with all the members of $\mathcal A$ as tests to get a vanishing expected fraction of misses for all three estimates. In particular the prediction based on $L$ has success probability $1-o(1)$ for $R_1$ by exchangeability of the latter list. The predictor from the first tenth can ignore all but $k_0$ observations. This proves the converse of the finite criterion.

## Entropy for every division into halves

Let $U,W$ be the two prescribed halves, using their original slot order and signs. Each has entropy at most $j\ln(\theta m)+o(j)$. Indeed specify the chosen set with $o(j)$ nats, then the exceptional slots with $o(j)$ nats by subadditivity and concavity of binary entropy. For the entries use an alphabet of size $(\theta+o(1))m$ on ordinary slots and $m$ on the exceptions. The extra cost per exception is bounded since $\theta$ is fixed.

The full pair is uniform on $m^{2j}M_j$ possibilities. Since $Y_U=-Y_W$ is the only constraint, the halves are independent given $Y_U$. It follows that

~~~math
   \mathsf H(Y_U)=\mathsf H(U)+\mathsf H(W)-2j\ln(\theta m)+2j+o(j)
                                     \le 2j+o(j).                     \tag{9}
~~~

For the reverse inequality let $f$ be the law of $Y_U$ before conditioning. Then $-Y_W$ has the same unconditioned law, since the total numbers of positive and negative slots are equal. Hence $Y_U$ has conditional masses $\pi_U(y)=f(y)^2/M_j$. Write $V(\xi)=m^{-1}\sum_{i<m}\exp(2\pi\mathrm i\xi x^i/p)$. The Fourier transform of $f$ has modulus $|V|^j$. For fixed $r>1$ let $b=2r/(2r-1)$. The [Hausdorff–Young argument](../2026-12-18/the-entropy-of-half-of-a-critical-return.md#proof-of-the-reading-estimate) gives

~~~math
       \sum_y\pi_U(y)^r
           \le M_j^{-r}\big(\mathbb E_\xi |V|^{jb}\big)^{2r-1}
           \le \exp\big(-2jr\ln(2-1/r)+o(j)\big).                   \tag{10}
~~~

Indeed the [return rate (10)](the-phases-at-a-fraction-of-the-factorial-crossing.md#the-return-probabilities-and-the-crossing) applies with $jb/M\to\theta b/2<1$, rounding the exponent to either adjacent even integer by monotonicity. The Shannon entropy is at least the order-$`r`$ entropy, and $r\ln(2-1/r)/(r-1)\to1$ as $r\downarrow1$. Thus (9) is sharp and both half entropies attain their upper bounds up to $o(j)$. This proves (3).

There is a corresponding statement about individual residues. Under the returning law,

~~~math
     -\ln\pi_U(Y_U)=2j+o_{\Pr}(j),\qquad
     \ln f(Y_U)=j(\ln\theta-2)+o_{\Pr}(j).                            \tag{11}
~~~

For any fixed $\epsilon>0$ the probability of the first quantity falling below $(2-\epsilon)j$ is exponentially small by (10) with $r$ close enough to one. Its expectation is $2j+o(j)$ and it is nonnegative. This gives the other side in probability, and the formula for $f$ follows. In fact (10) is sharp on the exponential scale. Restrict all the slots of $U$ to a prefix of relative length $v=\theta r/(2r-1)$. There the reading has at most $\exp(vM+o(M))$ possibilities by subdivision of embedding boxes, as in the [count of native readings](../2026-12-19/characters-small-on-prescribed-intervals-and-uniform-on-the-rest.md#counting-native-readings-compatible-with-a-given-total). Their joint mass under $f$ is at least $\exp(j\ln v+o(j))$. The power mean inequality for $\sum_y f(y)^{2r}$ on these residues, followed by division by $M_j^r$, gives the reverse bound.

## The best prediction at each set size

For any $k_0\le k\le (1-\delta)j$ with fixed $\delta>0$, let $P_k$ be the conditional probability vector of $R_1$ given the first $k$ entries of $L$ under $\mathbb P_j$. Write $u_B$ for the uniform law on $B$. Then

~~~math
             \mathbb E\,\|P_k-u_{A_L}\|_{\mathrm{TV}}\to0             \tag{12}
~~~

uniformly in this range, using the set estimated from just the first $k_0$ observations. Thus the optimal score for a prediction of size at most $\lfloor v m\rfloor$ is $\min(1,v/\theta)+o(1)$ for every $0\le v\le1$.

Indeed choose $U$ to be the first $k$ slots on the left and the first $j-k$ on the right. In the reference law sample the first $k_0$ left slots independently and uniformly. Given those slots, sample all remaining slots of $U$ on both sides independently from $Q=(1-\eta)u_{A_L}+\eta u_{[0,m)}$. Here $\eta\to0$ slowly enough that $\ln(1/\eta)$ times the expected fraction of misses on both lists tends to zero. Its cross entropy against the actual law of $U$ is at most $j\ln(\theta m)+o(j)$, since only the first $k_0=o(j)$ entries use the full uniform law and each miss costs $O_\theta(1)+\ln(1/\eta)$ extra. Its relative entropy cost is $o(j)$ by (3). The conditional cost on the right alone is at least $(j-k)\mathbb E D(P_k\Vert Q)$ by subadditivity of conditional entropy and exchangeability on the right. Pinsker's inequality and $\eta\to0$ give (12).

For instance, the best test of a **single future slot** at budget $\lfloor\theta m/2\rfloor$ has success tending to one half, even when observing almost all of the first list up to any fixed fractional shortfall. The common sum alone recovers the set, but (12) does not assert uniformity of the individual slot probabilities given that sum. The [posterior second moment](first-position-prediction-and-translated-characters-in-the-positive-cayley-walk.md#the-exact-first-position-posterior) in fact has a contribution from coincidences between the two sides.

## A fixed test with a single residue

Return to the full bit length $m$ and the order assumption in the finite question. There is a test with **no free choice of fraction**, even in the size of the prediction. Set

~~~math
               l=\lfloor q/4\rfloor,\qquad j=2l.
~~~

For $y\bmod p$ let $F(y)$ count ordered representations of $y$ as a sum of $l$ powers minus a sum of $l$ powers from the $m$ positions, allowing repetitions. Define $G$ the same way with $l-1$ positive slots and $l$ negative ones. For each $y$ sort the following $m$ numbers in increasing order, with multiplicities,

~~~math
            G(y-x^i),\quad 0\le i\lt m.
~~~

Their sum is $F(y)$. Write $B(y)$ for the sum of the smallest $\lceil m/2\rceil$.

**Theorem.** At all sufficiently large eligible inputs,

~~~math
 \boxed{\displaystyle
       \frac{\sum_y F(y)B(y)}{\sum_y F(y)^2}
            \ge\frac lm\left(\frac12-\frac{l-1}{m}\right)
                         \frac{M_{2l-1}}{M_{2l}}\gg\frac qm .}       \tag{13}
~~~

A uniform positive lower bound for the left side is equivalent to uniform exponential growth. In particular it also suffices to prove $\sum_y B(y)^2\ge c\sum_y F(y)^2$ for an absolute $c>0$. This latter condition is equivalent by Cauchy–Schwarz and $B\le F$.

To see the probabilistic meaning, take a returning pair of lists of length $2l$. From the first $l$ slots of each list form the residue of the left sum minus the right sum. Call this $Y'$. The remaining slots, with the sides reversed, have the same reading. These are two ordered representations of the kind counted by $F$, and

~~~math
         \mathbb P_j(Y'=y)=\frac{F(y)^2}{\sum_z F(z)^2},
      \qquad
         \mathbb P_j(R_{l+1}=i\mid Y'=y)=\frac{G(y-x^i)}{F(y)}
                                 \quad(F(y)>0).
~~~

Thus the ratio in (13) is the optimal probability of a miss when seeing $Y'$ and naming at most $\lfloor m/2\rfloor$ indices for $R_{l+1}$. Seeing the two entire prefixes cannot improve this, because the conditional law of the remaining slots depends on them only through $Y'$.

Fix any prediction rule, even using both prefixes. For one specified slot on the remaining left list, require a match with $R_{l+1}$. Under the return law this has probability $M_{2l-1}/(m M_{2l})$. After deleting the pair, the residual lists are uniform returning lists of length $2l-1$ and the deleted index is independent uniform on $[0,m)$. Hence with conditional probability at least $1/2-(l-1)/m$ the deleted index is outside the prediction and different from all other remaining left indices. These events are disjoint for the $l$ possible matched slots. Summing proves (13), since $M_{2l-1}\ge M_{2l}$, $q\to\infty$ and $q\le m/2$ eventually.

Under uniform growth $q\gg m$, so this proves one direction. Under failure apply the localization theorem with $j/q\to1/2$ on the selected sequence. One can predict $R_{l+1}$ from just the first $k_0=o(j)$ slots of $L$ with success $1-o(1)$ and budget $\lfloor m/2\rfloor$, by (12) and exchangeability. The optimum based on $Y'$ has at least this score, so the ratio in (13) tends to zero. This establishes the converse.

The desired improvement in (13) asks that the smaller half of these representation counts always carry an absolute fraction of the total after weighting by $F(y)$. The cancellation argument gives a fraction proportional to $q/m$. The uniform bound remains open.
