# The threshold for revealing only part of a merger

At the [critical equal partitions](the-information-about-a-signing-in-every-merger-of-labels.md#the-information-law), suppose the observer knows a group of $t$ possible labels for each position. They also learn the actual label at a random fraction of the positions. We determine the entropy of the signing given this observation. Even when the remaining uncertainty at a hidden position is just one bit, there is an interval on which revealing more labels does not change the leading entropy.

## A threshold at every fixed group size

Use the same notation and asymptotic hypotheses as in the [information law](the-information-about-a-signing-in-every-merger-of-labels.md#the-information-law). The fine labels $C$ have $q$ equal classes of $k=n/q$ sites. Their entropy is $n\ln q-o(n)$, and $S$ is any signing that returns on each class. Put $M=nH\sim k\ln2$.

Group the labels into batches of $t$ labels for any fixed integer $t\ge2$, leaving fewer than $t$ extra labels unmerged. In every label of every full batch hide a uniform $h$-subset of the $k$ sites, sampled independently conditional on $C,S$, where $h/k\to\theta\in[0,1]$. The observation $D$ gives all batch names, the exact set of hidden sites and all remaining fine labels. Then

~~~math
       \boxed{\displaystyle
          \frac1n\mathsf H(S\mid D)
                \longrightarrow \min\{\theta\ln t,(1-1/t)\ln2\}.}   \tag{1}
~~~

For pairs, hiding a fraction $\theta$ leaves $\min(\theta,1/2)$ bits per position. For triples the transition occurs at $2\ln2/(3\ln3)$. If the point probabilities of $C$ are at most $q^{-n}e^{o(n)}$, as for uniform equal partitions restricted to a family of probability $e^{-o(n)}$, the result persists after conditioning on any event of probability $e^{-o(n)}$ in this experiment. Under this additional hypothesis the probability that a list given $D$ and smaller than the predicted size by a factor $e^{\epsilon n}$ contains $S$ is exponentially small, for any fixed $\epsilon>0$.

One upper bound follows from $D$ including all batch names and the [merger formula (2)](the-information-about-a-signing-in-every-merger-of-labels.md#the-information-law). The other follows from $\mathsf H(S\mid C)=o(n)$ and at most $t$ choices per hidden site. We prove the matching lower bound by counting how many ways labels can remain ambiguous even **given the signing**.

## A bound for refinements with the same signed outputs

We use the following assertion about a single random list. Fix $t\ge2$. Let $A$ be a random $m$-set of sites, where $m/M\to\lambda\in(0,\infty)$, and $V$ a labelling of its sites by $[t]$. Suppose

~~~math
              \mathsf H(A,V)\ge\ln\binom nm +m\ln t-o(m).           \tag{2}
~~~

Let $Z$ be information that determines $A$, a sign $`\epsilon_i`$ on every $i\in A$ and all $t$ sums $`\sum_{i\in A:V_i=j}\epsilon_i\alpha^i`$. The signs need not be independent of $V$. Then

~~~math
       \boxed{\displaystyle
          \mathsf H(V\mid Z)
                  \le (m\ln t-(t-1)M)_++o(m).}                      \tag{3}
~~~

All equalities of sums needed here hold at the algebraic unit. At the long prime reductions, equalities with fixed signs lift by the ternary norm bound.

To prove (3) take a fixed integer $l\ge2$. Given $Z$, take $l$ independent copies of $V$ from its conditional law. Order the sites uniformly and independently. A letter consists of the site $i$, the common sign $\epsilon$ there and its $l$ labels $`b_1,\ldots,b_l`$. Denote the resulting word by $Y$. With $`e_1,\ldots,e_t`$ the standard basis, use the direction

~~~math
               \epsilon(e_{b_2}-e_{b_1},\ldots,e_{b_l}-e_{b_1}).
~~~

The sum of these vectors weighted by the corresponding powers vanishes. The word is exchangeable and

~~~math
       \mathsf H(Y)\ge m\ln n + l\mathsf H(V\mid Z)-o(m).            \tag{4}
~~~

Indeed the ordered sites have entropy $m\ln n-o(m)$ by (2) and $m=o(n)$. Given those sites, further conditioning on $Z$ leaves the entropy of $l$ independent copies.

Use the [exchangeable block and rank estimates (6) and (7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) at fixed $t,l$ with this finite direction list. They apply since the direction sum vanishes, the site entropy has the stated lower bound and the number of letters per site is bounded. Write $P$ for the chosen prefix, of length $b\le\kappa m$, and $`\pi_P`$ for the conditional next-letter law. Mark letters with probability at least $\delta/n$ in this law and let $`d_i`$ be the rank of their directions at site $i$. For arbitrarily small fixed $\eta>0$ those estimates give

~~~math
         \mathsf H(Y)\le m\,\mathbb E\mathsf H(\pi_P)
                             -H\,\mathbb E\sum_i d_i+\eta m+o(m).   \tag{5}
~~~

Here one may take $\delta$ arbitrarily small and then $\kappa$ sufficiently small. All limiting estimates can be taken on further subsequences of any violating subsequence, as in the probe estimate used there.

A useful consequence of (2) is that every single-copy marginal of $`\pi_P`$, keeping the site and one label, has expected divergence $`O_{t,l}(\kappa)+o(1)`$ from uniform on $[0,n)\times[t]$. To see this, the entropy of the entire ordered single copy is $m\ln(nt)-o(m)$. The prefix of that copy costs at most $b\ln(nt)$ and giving the rest of $P$ costs at most $b\ln(2t^{l-1})$ more since all positions in the prefix are already given. Conditional subadditivity on the suffix and exchangeability give the claim. By the relative entropy bound for total variation, the expected sum of absolute errors in each such marginal is $`O_{t,l}(\sqrt\kappa)+o(1)`$.

## How much entropy a rank can carry

At one site let $E$ be the rational span of the marked directions, and consider the subspace

~~~math
     L=\{(z_1,\ldots,z_l):\ \textstyle\sum_a z_{j,a}=0
              \ \text{for all }j,\ (z_2-z_1,\ldots,z_l-z_1)\in E\}
~~~

of tuples of $t$-vectors. Its dimension is $`d_i+t-1`$ by the diagonal kernel. For copy $j$ let $`L_j`$ be the projection to that coordinate of the subspace of $L$ where the earlier coordinates vanish. Write $`r_j=\dim L_j`$, so $`\sum_j r_j=d_i+t-1`$. Every marked label tuple, replacing each label $a$ by $`e_a-t^{-1}\mathbf1`$, lies in $L$, regardless of the common sign.

Partition the $t$ labels by $a\sim a'$ if $`e_a-e_{a'}\in L_j`$. Given the earlier labels of a marked tuple, all possible labels for copy $j$ lie in one part. If the part sizes are $`s_1,s_2,\ldots`$, then $`\sum_v(s_v-1)\le r_j`$ by independence of the differences with respect to one base point per part. Under a uniform label the mean log size of its part is at most

~~~math
          \frac1t\sum_v s_v\ln s_v
           \le \frac{r_j}{t-1}\ln t,                                 \tag{6}
~~~

by the chord of $s\ln s$ between $1$ and $t$. Using the mean here avoids losing a factor from the largest possible part.

Bound the next-letter entropy first by giving the site and sign, then the mark status and each label in order. The unmarked mass is at most $2t^l\delta$, so the cost of the mark and unmarked labels is $`O_{t,l}(\delta\ln(1/\delta))`$. On marked letters each conditional entropy is at most the log size of the part just described. The mean of this nonnegative log size only increases if all letters are counted, and replacing the actual one-copy marginal by uniform costs $`O_{t,l}(\sqrt\kappa)+o(1)`$ in expectation. Thus by (6),

~~~math
       \mathbb E\mathsf H(\pi_P)
         \le\ln n+\ln2+\ln t+
              \frac{\ln t}{(t-1)n}\mathbb E\sum_i d_i
              +O_{t,l}(\delta\ln(1/\delta)+\sqrt\kappa)+o(1).
~~~

Insert this in (5) and compare with (4). With $`z=\mathbb E\sum_i d_i/(l\cdot n\cdot(t-1))`$ we have $0\le z\le1$. We obtain

~~~math
       l\mathsf H(V\mid Z)\le m\ln(2t)
                  + lz\big(m\ln t-(t-1)M\big)+o(m)
~~~

after sending the tolerances to zero at fixed $t,l$. Maximize over $z$, divide by $l$, then let $l$ increase. This proves (3).

## Applying the bound simultaneously to the batches

We may assume $\theta>0$ by the upper bound when $\theta=0$. Let $R$ record the hidden positions and $`b_0=\lfloor q/t\rfloor`$ the number of full batches. As a reference law use independent uniform fine labels and hide each occurrence of a label in a full batch independently with probability $h/k$, leaving the other labels visible. The true law of $(C,R)$ has divergence $o(n)$ from this reference. For the labels this follows from their entropy, and conditional on the labels we pay only $q\ln(k+1)$ to enforce the modal binomial counts. Under the additional point probability hypothesis the likelihood ratio is bounded by $e^{o(n)}$, so the same divergence bound holds on any further conditioning of probability $e^{-o(n)}$. In particular both upper bounds in (1) still apply by the merger formula under that conditioning.

Given $D$ the reference law on all hidden labels is uniform independent within the respective batches. Thus data processing and the chain rule give

~~~math
                  \mathsf H(C\mid D)=b_0m\ln t-o(n),
                               \qquad m=th.
~~~

For a full batch $j$, write $`A_j`$ for its hidden sites and $`V_j`$ for their labels within that batch. We claim

~~~math
          \sum_{j=1}^{b_0}
              \left(\ln\binom nm+m\ln t-\mathsf H(A_j,V_j)\right)
                    =o(n).                                         \tag{7}
~~~

Indeed, first record the batch of the hidden label at each site, or a single common symbol for visible sites. The sum of divergences of the individual hidden batch masks from their Bernoulli references is $o(n)$ by the [disjoint group divergence comparison](the-information-about-a-signing-in-every-merger-of-labels.md#revealing-one-fine-class-at-a-time), here at probability $th/n$. Conditioning each reference on the known size can only reduce its divergence. For the hidden label entropies we have $`\sum_j\mathsf H(V_j\mid A_j)\ge\mathsf H(C\mid D)`$ by subadditivity and further conditioning. This proves (7).

All but $`o(b_0)`$ batches therefore have deficit $o(m)$, by choosing a relative tolerance tending to zero sufficiently slowly. For each such batch use (3) with $Z=(D,S)$. The signed sums for the hidden sites in each label are determined by negating the corresponding visible sums. The bound is uniform over these batches by applying (3) to any sequence of worst ones. Charge the remaining batches at most $m\ln t$ each. Subadditivity yields

~~~math
            \mathsf H(C\mid D,S)
                    \le b_0(m\ln t-(t-1)M)_++o(n).
~~~

Subtract from $\mathsf H(C\mid D)$ and use $\mathsf H(S\mid D)\ge\mathsf I(C;S\mid D)$. Since $`b_0 m/n\to\theta`$ and $`b_0M/n\to(\ln2)/t`$, the result is precisely the lower bound in (1). Conditioning on a successful list prediction of probability $e^{-o(n)}$ would contradict this result, proving the prediction claim.

## Exact probability of repairing the labels

Here is an experiment with **no conditioning on a successful partition**. Let $t\mid q$. Draw independent fair signs and independent uniform fine labels. Independently choose exactly $qh$ uniform positions where changes are allowed. On those positions one may substitute any label of the same batch of $t$, keeping all signs fixed. Success means the resulting partition has equal classes and returns separately on every label.

In the critical regime of (1), with $h/k\to\theta$,

~~~math
        \boxed{\displaystyle
         -\frac1n\ln\Pr(\text{success})
                     \longrightarrow
               \max\{\ln2-\theta\ln t,(\ln2)/t\}.}                 \tag{8}
~~~

Indeed there are $t^{qh}$ possible modifications, counting cyclic shifts within each batch including zero. For each fixed choice of shifts the resulting labels are still independent uniform. By the [full coverage first moment](the-exact-cost-of-splitting-a-complementary-signing-into-colours.md#a-change-of-rate-at-one) the chance of a return even without requiring equal sizes is $\exp(-n\ln2+o(n))$. Alternatively the initial signs must already return at the batch level. That probability is $\exp(-n(\ln2)/t+o(n))$ by the same theorem with $q/t$ labels. These give both upper bounds.

For the lower bound, take uniform successful equal partitions, choose one signing on each and hide exactly $h$ positions per fine label as before. The existence probability under uniform equal partitions is $e^{-o(n)}$ by the [existence theorem](the-probability-of-bisecting-every-class-of-an-equal-partition.md#the-threshold-for-existence), so (1) applies. Its observation $D$ has divergence $o(n)$ from the observation of the independent experiment, by the product comparison used for (7). Replacing independent erasures there by a fixed total number of erasures can only reduce the divergence. Append the chosen signing $S$. The additional divergence from independent fair signs is $n\ln2-\mathsf H(S\mid D)$. The event is determined by $D,S$ and holds surely in this new law. Its negative log probability in the independent experiment is at most that total divergence, as required.

For pairs of labels and half the sites hidden this gives $2^{-n/2+o(n)}$. At the threshold $\theta=(t-1)\ln2/(t\ln t)$ both upper bounds agree. In particular, conditional on the initial batch sums and signed counts vanishing, the remaining demand of splitting every batch imposes only a subexponential factor in probability at or above the threshold. This last statement concerns the average conditional law, with no claim for each individual batch configuration.

## A finite criterion with two labels per batch

It suffices for uniform exponential growth to show that for some $\epsilon>0$, integer $Q$ and infinitely many $j$ the following holds at every $n$-bit prime $p$ of width $n=j!$ and every $x$ of order above $p^{1/3}$. Pair the $q$ labels consecutively, for any even $q\ge Q$ dividing $n/2$. Use the experiment above, drawing exactly half the positions for possible changes. Then the desired inequality is

~~~math
                    \Pr(\text{success})\le 2^{-n/2}e^{-\epsilon n}. \tag{9}
~~~

Indeed if growth fails, take the [factorial reductions](the-probability-of-bisecting-every-class-of-an-equal-partition.md#a-finite-test-with-exactly-one-completion) with $q$ rounded down to an even integer, still with $qH\to\ln2$ and $2q\mid n$. Formula (8) contradicts (9). Conversely under growth there is a dissociated subset of at least $cn$ sites, so with fixed signs the chance of a return under random labels is at most $q^{-cn}$ by fixing labels off this subset. The union over $2^{n/2}$ modifications proves (9) for large enough $Q$. The extra exponential saving remains open.
