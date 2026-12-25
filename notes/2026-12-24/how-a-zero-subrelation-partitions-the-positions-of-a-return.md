# How a zero subrelation partitions the positions of a return

## One dictionary for all choices of labels

Use a [signed return](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers) at a minimizing pair on the retained bands under failure of uniform exponential growth. The prime has bit length $n$, the multiplier is $x$, the binary log count in nats is $S=ns$ and $s\to0$. Condition $m=2r$ independent uniform positions $`i_j\in[0,n)`$ on $`\sum_j\sigma_j x^{i_j}=0`$, with $r$ signs of each kind and $m/S\to t\in(0,1)$. Keep all repetitions. For slots $`G\subseteq[1,m]`$ write

~~~math
             U_G=\sum_{j\in G}\{-x^{i_j},0,x^{i_j}\}.
~~~

Call $G$ a zero subrelation if the signed sum on those slots vanishes. Let $A$ be the [predicting center](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#a-family-of-sets-in-the-original-prime-cycle) of size $(t+o(1))n$, from a family of $\exp(o(S))$ possibilities and containing all but $o(S)$ slots in probability.

**Theorem.** For each fixed positive integer $q$, with probability tending to one simultaneously for every zero subrelation $G$,

~~~math
       \ln|qU_G|=|G|+o(S),\qquad \sum_{j\in G}\sigma_j=o(S).            \tag{1}
~~~

Here $qU$ is an iterated sumset. Moreover there is a deterministic dictionary of $\exp(o(S))$ partitions of possible centers such that every such $G$ has a partition $`A=B_1\sqcup B_2`$ in the dictionary with

~~~math
          \#\{j:\mathbf1_G(j)\ne\mathbf1_{B_1}(i_j)\}=o(S),
               \qquad |G|=s|B_1|+o(S).                                \tag{2}
~~~

Both parts have minimal entropy in the sense of (5) below. The dictionary is chosen before the draws. In particular the labels of any adaptively chosen $G$ on **any ordered sublist** have conditional entropy $o(S)$ given just the corresponding ordered positions. The choice of slots and their order can depend on the realization, with each slot used at most once. Indeed describe the dictionary index and the $o(S)$ exceptional slot indices in that ordering. On failure use at most $m$ bits and reveal failure by one bit.

The partition conclusion works more generally for any fixed number $d$ of colors. Use any positive integers $`D_n\to\infty`$, $`\epsilon_n\to0`$ with $`\epsilon_n\ge0`$. Allow all partitions of the slots into $`G_c`$, $1\le c\le d$, satisfying

~~~math
            \sum_c\ln|D_n U_{G_c}|\le m+\epsilon_n S .                \tag{3}
~~~

With high probability each admits a dictionary partition $`A=\bigsqcup B_c`$ predicting all but $o(S)$ colors by membership and satisfying $`s|B_c|=|G_c|+o(S)`$. By (1) and complementation, choosing $`D_n`$ increasing and $`\epsilon_n`$ decreasing sufficiently slowly includes all zero subrelations for $d=2$.

## Counting subrelations

Write $\phi(a)=a(1-\ln a)$ for $`0<a<1`$, with $\phi(0)=0$. For any signs on $l$ slots with $l/S\to a\le t$, their unconditioned return probability is at most $\exp(-\phi(a)S+o(S))$. Indeed the Fourier expression is bounded by the absolute moment of order $l$, using the [balanced return estimate](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers) at the preceding even order. At $a=0$ use one.

Suppose a candidate subrelation uses $i$ plus and $j$ minus slots. Along a subsequence put $i/r\to u$, $j/r\to v$, $a=t(u+v)/2$. Multiply the two return bounds for it and its complement by $\binom ri\binom rj$ and divide by the probability of the original return. The expected number of such subrelations is at most

~~~math
           \exp\left(r\left[h(u)+h(v)-2h((u+v)/2)\right]+o(S)\right),
~~~

where $h$ is binary entropy in nats. This proves the sign assertion by strict concavity and a union bound over $O(S^2)$ choices. It also gives $\exp(o(S))$ as an upper bound on the expected total number of subrelations.

For a lower bound on support, give all slots independent ternary digits in $`\{-1,0,1\}`$ of Shannon entropy exactly one nat. The [returned-list entropy formula (3)](ordinary-support-on-a-predicted-set-and-entropy-on-the-returned-positions.md#the-vector-version) gives sum entropy $m+o(S)$ at fixed positions with high probability. Since the complementary digits cost at most $`m-|G|`$ nats, $`\ln|U_G|\ge|G|-o(S)`$ simultaneously for **every** subset.

For the upper bound fix $q$ and a positive tolerance $\epsilon S$. If a violation has probability bounded below, select counts $i,j$ with expected number of violating subrelations at least $\exp(-o(S))$. Pass to a convergent subsequence as above. Then $`a>0`$ by the alphabet bound and both return estimates must be sharp to $o(S)$ in the logarithm. Given a return on the $l=i+j$ slots alone, the probability of violation is at least $\exp(-o(S))$ by the same counting argument and independence from the complement before conditioning.

For this smaller return the [integer combination estimate (2)](what-a-partial-word-reveals-about-a-return.md#integer-combinations-of-partial-sums) holds with parameter $a$, including its exponential tails. To verify the use with possibly unequal sign counts, the [mixed moment upper bound (7)](what-a-partial-word-reveals-about-a-return.md#mixed-powers-of-the-two-mass-functions) is independent of the sign counts. At powers $(1,1)$ the matching exponent for target zero is exactly the sharpness just proved. The two-sided exponential Markov bounds about that point therefore give the same partial-sum estimates (1) there, using only the lengths of the groups. The integer combination argument then uses those estimates on fixed refinements, without a balance condition.

Give the smaller list independent uniform digits from $0$ through a large fixed $K$, retaining the signs. Its output lies in a fixed set of at most $\exp((a+\epsilon/4)S)$ values except with exponentially small probability. Indeed the digit groups have proportions bounded below except with exponentially small probability. Apply the integer combination estimate with coefficients $0,\ldots,K$, taking the union of typical output sets over the polynomially many counts by sign and digit. Within each such type the output law is the same by exchangeability. Uniformity follows by taking subsequences.

At fixed positions this output has entropy at least

~~~math
                 \ln|qU_G|-l\ln(1+2q/(K+1)).
~~~

Take one coefficient representative per element of $`qU_G`$, uniformly, and add these independent digits to the representative with signs absorbed into its coordinates. The sum of the readings has entropy at least $`\ln|qU_G|`$. Its mutual information with the representative is at most the displayed loss by data processing to the coordinatewise sum, using the ratio of alphabet sizes. This proves the bound. Choose $K$ so the loss is below $\epsilon S/4$. At violating positions the output must have probability bounded below outside the typical set, since its total log support is at most $l\ln(K+1)$. This contradicts the exponential tail and proves (1).

## Recovering colors from positions

Select a coloring satisfying (3) by any rule, allowing extra randomness. If none exists use one color for all slots. In either case for each fixed $D$ the sum of $`\ln|D U_{G_c}|`$ is at most $m+o(S)$ in expectation, by (3), boundedness at fixed alphabet and the [full-list estimate (1)](ordinary-support-on-a-predicted-set-and-entropy-on-the-returned-positions.md#a-fraction-of-the-slots-of-a-signed-return). Now apply a uniform random permutation to the colored list, writing $`Y_j=(I_j,C_j)`$ for position and color. This list is exchangeable even conditional on $A$.

For any fixed proper positive limiting fraction of slots, the entropy of the first $l$ positions given $A$ is at least $l\ln(t n)-o(S)$. Indeed the [partial-word likelihood (1)](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers) gives the bound before conditioning on $A$ for every prescribed selection, since the log likelihood is bounded above by minus the log probability of return. Average over the permutation and use $\mathsf H(A)=o(S)$.

For $b\le\delta S$ with $`\delta<t/8`$, condition on $A$ and the first $b$ colored slots. Write $Q$ for the conditional law of $`Y_{b+1}`$ and $`Q_I`$ for its position marginal. The expected entropy of $`Q_I`$ is at least $\ln(tn)-O(\delta)-o(1)$. Indeed take $l=\lfloor m/2\rfloor$ and upper bound the preceding position entropy by $`b\ln(dn)+(l-b)\mathbb E\mathsf H(Q_I)`$. Since the expected mass outside $A$ is $o(1)$, the entropy bound gives

~~~math
               \mathbb E\|Q_I-\mathrm{Unif}(A)\|_{\rm TV}
                               \le O(\sqrt\delta)+o(1).               \tag{4}
~~~

For example compare by relative entropy to uniform on $A$ mixed with a sufficiently slowly vanishing fraction of uniform on all positions, then use Pinsker's inequality.

The successive conditional entropies of the colored slots decrease by exchangeability and lie between the preceding lower bound and $\ln(dn)$ up to $\delta S$. Fix small $`\eta,\kappa>0`$. Divide this range of indices into sufficiently many equal consecutive blocks, a fixed number depending on $\kappa,t,d$. Choose one with entropy drop at most $\kappa$, preceded by $b$ slots and of length $l\sim\theta S$ with fixed $`\theta>0`$. The next block can be coupled to $l$ independent draws from $Q$ with expected Hamming distance at most $l\sqrt{\kappa/2}$. Indeed its conditional divergence from the product is at most $l\kappa$ in expectation by the chain rule. Couple successively by maximal couplings and apply Pinsker and Cauchy–Schwarz.

Set $`J_c=\{i:Q(i,c)\ge\eta/n\}`$. Take a fixed integer $D$ with $2/(\theta\eta)\le\ln(D+1)\le3/(\theta\eta)$. On the independent block, the expected sum over colors of log sizes of the $D$-fold signed sumsets is at least

~~~math
                           s\,\mathbb E\sum_c|J_c|-o(S).
~~~

Indeed accept each draw $(i,c)$ with $`i\in J_c`$ independently with probability $\eta/(nQ(i,c))$ and discard the rest. Given their counts, accepted positions of each color are independent uniform on $`J_c`$. Along any sequence where $`|J_c|/n\to z>0`$, their count divided by $S$ tends in probability to $\theta\eta z$. The [deterministic-set sampling bound (6)](ordinary-support-on-a-predicted-set-and-entropy-on-the-returned-positions.md#lower-bounds-inside-any-deterministic-set) at order zero with digits $0,\ldots,D$ gives at least $zS-o(S)$ in expectation. Indeed $\min(\theta\eta z\ln(D+1),z)=z$. At $z=1$ the same argument uses the full interval sampling bound, or first retains a subset of density $1-\epsilon$ and then lets $\epsilon\to0$. At $z=0$ use zero. This proves uniformity by subsequences and hence the claim after averaging over $Q$.

Changing one colored slot costs at most $2\ln(2D+1)$ in the log count. The actual block is bounded by the full colored list, hence

~~~math
                      \mathbb E\sum_c |J_c|/n
                          \le t+O(\sqrt\kappa/\eta)+o(1).
~~~

Assign each site of $A$ one of its heavy colors, or a default color if none exists. This gives a partition $`A=\bigsqcup B_c`$ determined by the conditioning. The total mass of light pairs is at most $d\eta$. By (4) the expected fraction of sites of $A$ without a heavy color is $O(\eta+\sqrt\delta)+o(1)$. Thus the expected number of sites there with several heavy colors divided by $n$ is $O(\eta+\sqrt\delta+\sqrt\kappa/\eta)+o(1)$. Applying (4) again bounds the expected next-slot error by the same order, including misses outside $A$. By conditional exchangeability this controls all remaining slots. Take the fixed parameters to zero sufficiently slowly with $\sqrt\kappa/\eta\to0$. We obtain $b=o(S)$ and expected total color error $o(S)$.

## A deterministic dictionary of site partitions

The remaining positions can be coupled at expected Hamming distance $o(S)$ to independent uniform draws on $A$ given the prefix and $A$. To see this first use the next $l=\lfloor(1-\epsilon)m\rfloor$ positions for fixed $`\epsilon>0`$. The entropy bound for $b+l$ positions, subtracting $b\ln(dn)$, gives conditional entropy at least $l\ln(tn)-o(S)$. As in (4) the expected conditional divergence from the product of the softened uniform law is $o(S)$. Apply the same successive coupling, remove the softening at cost $o(S)$ and then let $\epsilon$ decrease slowly. This comparison gives $`\mathbb E\big||G_c|-s|B_c|\big|=o(S)`$ by the binomial variance bound, since $`m/|A|\sim s`$. Further, any replacement partition chosen from the same conditioning with at most $\rho n$ changes of site colors has expected additional error at most $\rho S+o(S)$.

For fixed $K$ let $`h_K(B)`$ be the [expected conditional entropy at the fitted unit](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#an-entropy-cost-of-the-predicted-set) with independent Poisson counts of mean $s$ at each site of $B$ and independent binomial digits of parameters $(K,1/2)$ at each occurrence. Then

~~~math
             \mathbb E\sum_c h_K(B_c)\le m+o_K(S).
~~~

Indeed use the coupled independent positions colored by the partition and vary their total to a Poisson count of mean $`s|A|`$ at expected cost $o(S)$ additions or deletions. This gives exactly the independent site counts. An edit changes the sum of conditional entropies at fixed lists by at most $2\ln(K+1)$ by independent convolution. On the actual lists use the log support bound for $`K U_{G_c}`$. Equalities for these bounded digits agree at the prime and unit by the [norm comparison (9)](what-a-partial-word-reveals-about-a-return.md#costs-on-a-single-interval).

The [uniform lower bound (12)](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#a-single-residue-class-costs-more-per-site) gives $`h_K(B)\ge(1-o_{K\to\infty}(1))s|B|-o_K(S)`$. As $`h_K`$ increases with $K$ by convolution and $`\sum_c s|B_c|=m+o(S)`$, applying both bounds at arbitrarily large fixed $K$ gives, for every fixed $L$,

~~~math
               \mathbb E\sum_c(h_L(B_c)-s|B_c|)_+=o(S).
~~~

Fix $L$, $`\epsilon>0`$ and $`\rho>0`$. For every possible $A$ take a deterministic maximal family of partitions with $`h_L(B_c)\le s|B_c|+\epsilon S`$ for every part and with mutual site-color Hamming distances at least $\rho n$. With high probability every coloring in (3) admits a family member with at most $3\rho S$ slot errors and size errors $`\big||G_c|-s|B_c|\big|\le3\rho S`$. Otherwise choose a violating coloring whenever possible and apply the proof above. With high probability the constructed partition is eligible. Replace it by a nearest family member, changing at most $\rho n$ sites. The coupled independent draws hit the changed sites at most $\rho S+o(S)$ times with high probability by conditional binomial variance, since the replacement is chosen given the prefix and $A$. This contradicts the choice of the coloring.

Finally increase $L$ and decrease $\epsilon$ sufficiently slowly for this conclusion at each fixed $\rho=1/j$ with positive integer $j$. For fixed $\rho$ these families together have size $\exp(o(S))$ by the [packing bound after (15)](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#one-character-for-many-tests-of-membership). Indeed take maximal $\rho n/(4d)$-separated families of eligible individual parts at each size. The bound applies by passing to subsequences of sizes divided by $n$, with zero limiting density trivial. There are only $n+1=\exp(o(S))$ sizes. Approximating each part by such a representative distinguishes all separated partitions of a given center. There are $\exp(o(S))$ possible centers. Let $\rho$ decrease sufficiently slowly. This proves the dictionary assertion, with all parts satisfying

~~~math
                         h_L(B_c)=s|B_c|+o(S),\qquad L\to\infty,       \tag{5}
~~~

by the lower bound and monotonicity. This controls where a subrelation can lie. It does not force a second macroscopic subrelation in a typical return.
