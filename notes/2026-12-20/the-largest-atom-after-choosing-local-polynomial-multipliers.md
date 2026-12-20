# The largest atom after choosing local polynomial multipliers

Sample powers with a spacing constraint. **After** seeing the sample one may choose a multiplier such as $1+\beta$ or $1-\beta$ independently at each site, then specify any product law on a fixed digit alphabet. The maximum mass at any sum obeys a simultaneous bound. It charges each site its own min-entropy up to a common cap. In particular this gives a count for every pair of prescribed sign words on neighbouring powers, including sign words chosen adversarially after seeing the sites.

## The bound

Let $\beta$ run through nontorsion algebraic units of degree $d$ with $H=\ln M(\beta)\to0$, $M=nH$, $n\to\infty$ and $d\ln(6n)=o(M)$. Write $\rho=M/k$ and assume it tends to a positive finite limit. Fix $\delta>0$ and a nonnegative integer gap parameter $g$ with $gk/n\le1-\delta$. Take $K$ uniformly among $k$-subsets of $[0,n)$ with successive gaps greater than $g$, on the line or including the wraparound gap.

Fix a finite set $\mathcal F$ of nonzero integer polynomials and a finite nonempty set $\mathcal D$ of integer digits. First suppose all members of $\mathcal F$ have nonzero constant term. For each $i\in K$ choose $F_i\in\mathcal F$ and a probability law $\mu_i$ on $\mathcal D$, allowing point masses. Given these choices let $B_i$ be independent with laws $\mu_i$, and put

~~~math
    S=\sum_{i\in K} B_i F_i(\beta)\beta^i,\qquad
    h_i=-\ln\max_{b\in\mathcal D}\mu_i(b).
~~~

**Theorem.** For each fixed $\epsilon>0$, except on a fraction at most $e^{-c k}$ of the samples, simultaneously for every such choice,

~~~math
       \boxed{\displaystyle
           -\ln\max_u \Pr\{S=u\}
                 \ge \sum_{i\in K}\min(h_i,\rho)-\epsilon k .}       \tag{1}
~~~

The probability here is over the digits. One may add arbitrary site translations, which only change the target. The same bound holds with the maximum atom replaced by the collision probability of two independent readings.

For example with each digit uniform on any $a$-element subalphabet, the maximum atom is $\exp(-\min(k\ln a,M)+o(k))$ in probability, simultaneously for all choices. The reverse inequality follows from the trivial alphabet count and the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). Indeed each sum has width $n+O(1)$ and sum of absolute coefficients $O(k)$. The collision probability has the same rate by Cauchy–Schwarz. Taking point masses on deleted positions shows that (1) also controls every subset of the observed sample.

Everything holds on reductions at $n$-bit primes with a root $x$ of the minimal polynomial, replacing $\beta$ by $x$. The absolute norm of a nonzero difference is at most $(C n)^d e^{(n+C)H}$ for a fixed $C$, hence less than the prime. These include the [long reductions under failure of growth](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes).

## Which multipliers are allowed

For a general finite list $\mathcal F$ take numbers $0\le\lambda_F\le1$ such that for every finite set of nonnegative integers $I$ and all assignments $G_i\in\mathcal F$,

~~~math
      \dim_{\mathbb Q}\mathop{\mathrm{span}}
                \{T^iG_i(T):i\in I\}\ \ge\ \sum_{i\in I}\lambda_{G_i}.
                                                                        \tag{2}
~~~

Then (1) holds with $\min(h_i,\lambda_{F_i}\rho)$ in place of $\min(h_i,\rho)$. One may use the same good samples simultaneously for all such vectors $\lambda$. Full weights work for a common lowest power, or for a common degree, by taking the distinct extremal monomials. For a list with $b$ distinct lowest powers, weights $1/b$ always work by selecting the largest class with a common lowest power.

The proof combines the [local polynomial rank bound](the-entropy-of-arbitrary-local-polynomial-directions.md#the-rank-bound), the [change of directions for independent probes](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes) and the [weighted count for spaced positions](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions).

## Changing the whole alphabet

In fact take a fixed finite family $\mathcal C$ of finite nonempty sets of distinct integer polynomials. Choose any alphabet $A_i\in\mathcal C$ at each selected site and any probability law $\mu_i$ on $A_i$. Let $B_i$ be independently drawn **polynomials** with these laws. For every $A$ let $\mathcal F_A$ consist of the nonzero pairwise differences of its elements. Give $A$ a weight $0\le\lambda_A\le1$ and require (2) for every assignment $G_i\in\mathcal F_{A_i}$ with right side $\sum_{i\in I}\lambda_{A_i}$. Singleton alphabets may be given weight zero.

The stronger assertion is (1) for $S=\sum_{i\in K} B_i(\beta)\beta^i$ with cap $\lambda_{A_i}\rho$. It implies the multiplier version by taking $`A=\{bF:b\in\mathcal D\}`$, since multiplying each polynomial by a nonzero integer does not affect formal rank. Alphabet labels may distinguish identical sets with different weights. Full weight is allowed whenever all members of each individual alphabet have distinct constant coefficients. For example one can choose freely among $0,1+T,2-T^2$ at one site and $1-T,3+T^2$ at another.

## Vector probes from triangular differences

At each position of the full interval take any sublist from a fixed finite list of polynomial vectors of length $l$. Consider the independent probe experiment on these vectors evaluated at $\beta$ and multiplied by $\beta^i$. Draw independent Poisson offer counts of mean $t=\gamma H/p$ per listed vector, reveal the counts $N$, and accept each offer independently with probability $p=e^{-L/\gamma}$. Write $X$ for the sum.

Suppose at site $i$ we can obtain $d_i$ vectors by subtracting pairs from the site's list. Their first nonzero coordinates, called pivots, must have distinct indices at that site. Suppose each pivot polynomial belongs to $\mathcal F_{A_i}$ for some chosen $A_i\in\mathcal C$. A site with no pivots can take any label. For any $\xi>0$, on a further subsequence of every subsequence there is an $L>0$ such that for all sufficiently small fixed $\gamma>0$ and all sufficiently late units, uniformly in the choices,

~~~math
              \mathsf H(X\mid N)\ge
               H\sum_i \lambda_{A_i} d_i-\xi M .                    \tag{3}
~~~

First use probes of mean $t'=c_0 t$ on the differences with the same acceptance probability. Read the output coordinates in increasing order. For a lower bound on each conditional entropy reveal the bits with earlier pivots. They determine the earlier coordinates and leave just the scalar probe sum from the current pivot sites. The [polynomial rank bound (1)](the-entropy-of-arbitrary-local-polynomial-directions.md#the-rank-bound) and (2) for those pivots yield the desired main term of (3) on summing, up to an arbitrarily small multiple of $M$. Here use its constant $L_0$ and put $L=L_0/c_0$.

For clarity, if $f(u)$ is the conditional entropy using the original list and also its negatives at mean $u$ per entry, the [splitting comparison (4)](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes) bounds the difference experiment entropy by $(1+C^2 t'/u)f(u)$. The comparison uses just the bounded integer combinations and the bounded number of uses of each entry. The inequality $2g(2u)\ge f(u)+g(u)$ there holds for the original entropy $g$ without the added negatives. Apply it at $u=t/2,\ldots,t/2^b$. Choosing $b$ large and then $c_0$ small makes the factor $(1-2^{-b})/(1+C^2 2^b c_0)$ as close to one as desired. This proves (3), since the main term is at most $lM$.

## Normalizing the digit weights

Fix $\lambda$ satisfying (2) for now. Use the following maximum over polynomial alphabets, targets, and nonnegative weights at all selected sites,

~~~math
  W(K)=\max_{A_i,w_i,u}
       \ \sum_{\substack{b\in\prod_{i\in K}A_i
             \\ \sum_i b_i(\beta)\beta^i=u}}\prod_i w_i(b_i),
    \qquad 0\le w_i(b)\le1,\quad
             \sum_{b\in A_i} w_i(b)\le e^{\rho\lambda_{A_i}} .                \tag{4}
~~~

We have $1\le W(K)\le(\max_A |A|)^k$. A maximizing choice can be made at vertices of the weight polytopes by optimizing one linear functional at a time. Each vertex has all but at most one entry zero or one, and the remaining fractional entry, if present, is determined by the sum constraint. Thus the number of possibilities for each alphabet is bounded independently of the input. For (1) choose $w_i(b)=\mu_i(b)\exp(\min(h_i,\rho\lambda_{A_i}))$. It suffices to prove $\ln W(K)\le\epsilon k$ outside an exponentially small fraction of the samples.

## A fractional moment of the maximum

Fix $0<s<1$ and an integer $q\ge2$. Put $\tau=s/q$ and $U=\sum_K W(K)^s$. Draw $K$ proportionally to $W(K)^s$, using a deterministic maximizing choice in (4). Given $K$ draw $q$ independent words in its chosen fiber with probabilities proportional to the product weights. Give the positions a uniform random order. Let $W_0$ record just the ordered positions and $W_1$ the full letters $(i,A,b_1,\ldots,b_q)$. Each full letter has vector value

~~~math
             \beta^i v(\beta),\qquad
                  v=(b_2-b_1,\ldots,b_q-b_1).
~~~

Their sum is zero even though the target depends on $K$. With $\ell$ the sum of all $kq$ log digit weights in the drawn words, the entropy identity is

~~~math
       \ln(k!U)=(1-\tau)\mathsf H(W_0)+
                       \tau\big(\mathsf H(W_1)+\mathbb E\ell\big).
                                                                        \tag{5}
~~~

Indeed $\mathsf H(W_1\mid W_0)=q\mathbb E\ln W(K)-\mathbb E\ell$. Only positive weights are sampled, and all their logarithms are nonpositive.

Write $L_j$ for the number of allowed spaced $j$-sets with the same gap constraint. The [spacing counts](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#the-two-generating-functions) give $\ln(k!L_k)=k\ln n-O_\delta(k)$, so $\mathsf H(W_0)\ge k\ln n-O(k)$. Take a short prefix $P$ of full letters, a following short block and a suffix of length $j$. For a fixed small $\alpha>0$ mark each letter of next-letter probability at least $\alpha/n$ given $P$. For each $i,A$ call an index $2\le a\le q$ a branch if two marked tuples there agree in coordinates $1,\ldots,a-1$ and differ at coordinate $a$. Let $d_{i,A}$ be the number of such indices and set

~~~math
                     r_i=\max_{A\in\mathcal C}\lambda_A d_{i,A}.
~~~

For each branch, subtract the two vectors $v$ of its witnessing tuples. The first nonzero coordinate of the result is $a-1$, and its polynomial belongs to $\mathcal F_A$. At each site take one maximizing alphabet. These subtractions provide exactly the triangular differences required in (3).

The block sum $Y$ satisfies

~~~math
                 \mathsf H(Y\mid P)\ge H\,\mathbb E\sum_i r_i-\xi k    \tag{6}
~~~

with arbitrarily small fixed error $\xi>0$ and $(k-j)/k$ arbitrarily small, passing to further subsequences as needed.

Here are the details of applying the [exchangeable block argument](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#tilting-and-the-block). There are boundedly many full letters per site at fixed $q$. The entropy bound for $W_0$ permits a block with arbitrarily small drop in next-letter entropy, with the prefix much shorter than the block and the block a small positive fraction of $k$. The block and suffix both determine $Y$ given $P$, so its conditional entropy is $O_q(k)$ by the same bound on the full word. Given $P$ retain the marked vectors for the maximizing alphabet at each site, using one marked representative per distinct vector. The [comparison with independent probes](transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) uses just the full-letter entropy drop, the block sum bound and the mass cutoff on these representatives. Thus (3) gives (6), with the error choices of [the independent probe comparison leading to (7)](the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber). In particular fix $L$ first for the desired probe accuracy, then the entropy drop small at fixed $\alpha,L$, and only then $\gamma$ sufficiently small. Each scalar probe argument uses only one pivot polynomial per site.

## Charging the marked letters

For fixed $i,A$ a marked tuple is determined by its first digit and its digits at the $d_{i,A}$ branches. Indeed at every other index there is at most one continuation of the known prefix among the marked tuples. For any one allowed weight vector $w$ at $A$, the total of $\prod_{a=1}^q w(b_a)$ over these tuples is therefore at most

~~~math
                \left(\max\left(1,\sum_b w(b)\right)\right)^{d_{i,A}+1}
                   \le e^{\rho\lambda_A(d_{i,A}+1)} .
~~~

The unprojected weights are at most one. To dominate the actual weight even when the full $K$ is unknown, sum the product weights over all possible vertices for $A$. Summing also over $A$, the total dominating weight of all marked letters at $i$ is bounded by

~~~math
                              C_0 e^{\rho(1+r_i)},                     \tag{7}
~~~

where $C_0$ is independent of $q,s,n$.

In (5) first give the full prefix. Separate the block and suffix, subtracting their conditional mutual information for the full word with coefficient $\tau$. This saves at least $\tau\mathsf H(Y\mid P)$. The prefix and block cost at most $(k-j)(\ln n+O_q(1))$, dropping their nonpositive log weights. In the suffix the position entropy has total coefficient one. Conditional on $P$ and the suffix positions, charge the digit and alphabet entropy plus expected log weights by the log of (7) per site, with coefficient $\tau$. This is the entropy inequality against the dominating weights. By exchangeability the expected fraction of unmarked letters is $O_q(\alpha)$. Revealing their flags and using the full alphabet bound and log weight at most zero there costs $O_q(k\alpha\ln(1/\alpha))$. This works even for arbitrarily small positive fractional entries of the polytopes.

For fixed $P$ the remaining position entropy plus the charge $\tau\rho r_i$ per suffix site is bounded by the log weighted count of ordered suffixes, dropping all restrictions from the earlier sites. Apply the [spaced weight inequality (4)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions) at parameter $s$ with weights $\rho r_i/q$. These are bounded independently of $q$ since $r_i\le q-1$. The bound is

~~~math
                 \ln(j! L_j)+\tau\rho\frac jn\sum_i r_i
                              +O_{\delta,\rho}(s^2 k+\ln k).
~~~

The linear term cancels against (6) after expectation because $\rho j/n\le H$. Also $\ln(j!L_j)+(k-j)\ln n\le\ln(k!L_k)+O_\delta(k-j+1)$ by the [suffix count comparison](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#charging-the-suffix). Subtract $\ln(k!L_k)$ in (5), take the block and marking errors arbitrarily small at fixed $s,q$, then let $q$ grow. Since one may start on any subsequence, this gives

~~~math
     \limsup\frac1k\ln\mathbb E_{K\ {\rm uniform}} W(K)^s
        \le \lim_{q\to\infty}\frac{s}{q}
                          (\ln C_0+\limsup\rho)+O_{\delta,\rho}(s^2)
        = O_{\delta,\rho}(s^2).
~~~

Markov with sufficiently small fixed $s$ proves the desired upper tail. To use all vectors $\lambda$ simultaneously, round their coordinates down to a sufficiently fine fixed grid. This preserves (2), loses at most a prescribed small multiple of $k$ in (1), and needs only a finite union of exceptional events.

## Every prescription on neighbouring powers

Suppose $\rho\to\ln2$. For any two sign lists $\sigma_i,\tau_i$ consider picking one offer from $\sigma_i\beta^i,\tau_i\beta^{i+1}$ at each $i\in K$. Subtracting the total of all second offers turns the sum into a binary reading with adaptive multipliers

~~~math
                             F_i(T)=\sigma_i-\tau_i T .
~~~

All four have nonzero constant term. Consequently, for each $\epsilon>0$ and outside an exponentially small fraction of samples, **for every sign prescription and every target**, the number of single-choice selections giving that target is at most $e^{\epsilon k}$. If up to $\eta k$ sites can take both offers or neither, for fixed $0<\eta<1/2$ the bound becomes

~~~math
        \exp\big(k(\mathcal H(\eta)+\eta\ln2+\epsilon)\big),\qquad
                \mathcal H(t)=-t\ln t-(1-t)\ln(1-t).
~~~

Indeed choose the exceptional sites and their two possibilities, then use (1) with point masses there, reducing the tolerance in (1) if needed. This extends the upper count in the [two prescribed signs experiment](choosing-between-two-prescribed-signs-at-the-binary-threshold.md#the-experiment) from typical signs to all signs. That experiment gives existence for typical signs with a small positive allowance of exceptional sites. The count here does not settle when existence fails.

## A sharp loss from shifting onto even sites

The half weight for the list $1,T$ cannot in general be replaced by a larger common weight if small units exist. Indeed, starting with units of log measure tending to zero, take square roots in the generated field for as long as possible. The field stays the same at each step, since it contains the root and is generated by its square. At fixed degree the log measure halves each time. The process stops since bounded degree and bounded Mahler measure give finitely many minimal polynomials by the coefficient bounds.

Denote a resulting unit by $\gamma$. Now $\beta=\sqrt\gamma$ has degree twice that of $\gamma$ and $H=\ln M(\beta)=\ln M(\gamma)$. Take sufficiently large widths with $\rho\to\ln2$. Choose $F_i=1$ at even sites and $F_i=T$ at odd sites. All terms then lie among the first $\lceil n/2\rceil+1$ powers of $\gamma$. By the embedding count the binary readings have support at most $e^{M/2+o(M)}$ for every sample. Thus their maximum mass is at least $e^{-M/2-o(M)}$, matching the half-weight bound. This example uses degree loss at the square. It does not decide the best estimate for mixed shifts when all powers preserve degree.
