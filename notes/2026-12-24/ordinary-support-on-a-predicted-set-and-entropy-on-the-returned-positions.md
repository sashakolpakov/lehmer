# Ordinary support on a predicted set and entropy on the returned positions

## A fraction of the slots of a signed return

Assume failure of uniform exponential growth. Use any minimizing pair $(p,x)$ on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) with $p$ of bit length $n$, $x$ of order at least $n$ and

~~~math
      S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad s=S/n\to0 .
~~~

Take $2l$ independent uniform draws of positions in $[0,n)$, with $2l/S\to t$ for fixed $`0<t<1`$. Condition on the signed sum of their powers of $x$ returning to zero, with $l$ signs of each kind. Write $`i_j`$ for the position at slot $j$. Keep all repetitions.

Take a prescribed group $B$ of slots with $`|B|/(2l)\to a\in(0,1]`$, of either sign in any proportions. After seeing the positions, put new independent uniform digits from $`\{0,\ldots,D-1\}`$ on those slots for a fixed integer $D\ge2$. Use natural logarithms. For a finite random variable $Y$ write $`H_\tau(Y)`$ for Rényi entropy of order $\tau$, using log support size at zero, Shannon entropy at one and negative log largest atom at infinity.

**Theorem.** With probability tending to one under the return, for every order $0\le\tau\le\infty$,

~~~math
  \boxed{\displaystyle
    H_\tau\left(\sum_{j\in B} x^{i_j} Z_j\right)
            =tS\min(a\ln D,1)+o(S).}                                 \tag{1}
~~~

Here $`Z_j`$ are the new digits and the entropy is calculated **with the positions fixed**. Signs can be applied freely since reflection just translates a uniform interval of digits. The estimate holds simultaneously on any prescribed family of $\exp(o(S))$ groups with the size limit uniform. On the whole list this gives binary log support $(2l)\ln2+o(S)$ even though a collision is required. The ternary log support is $2l+o(S)$.

There is also a deterministic consequence for [sets predicting the positions](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#a-family-of-sets-in-the-original-prime-cycle). We may delete $o(n)$ positions from each predicting set $A$ to get $`G_A`$ such that, uniformly over these sets, for any fixed $c>0$ and $m/S\to c$,

~~~math
  \boxed{\displaystyle
    \max_{\substack{J\subseteq G_A\\ |J|=m}}
             \ln\left|\sum_{i\in J}\{0,x^i\}\right|
                         =S\min(c\ln2,t)+o(S).}                        \tag{2}
~~~

In fact a uniform $m$-subset attains this up to $o(S)$ with probability tending to one. The upper bound $tS+o(S)$ applies to every subset of $`G_A`$ of size at most $`C_n S`$ for some $`C_n\to\infty`$, with any fixed bounded integer alphabet. There is no restriction to one stride or one interval. The trimmed sets still predict all but $o(S)$ of the returned draws.

## The vector version

Fix a finite alphabet $\mathcal Z\subset\mathbb Z^r$ and a law $\mu$ on it. For $\rho>0$ use the [critical sample costs](shannon-entropy-on-critical-samples.md#the-exact-rate-at-every-order)

~~~math
 \begin{aligned}
 C_{\tau,\rho}(\mu)&=\min_W
       \{\rho\dim W+H_\tau(\mu\bmod W)\} &&(1\le\tau\le\infty),
 \\ C_{\tau,\rho}(\mu)&=\max_{\nu\ll\mu}
       \left\{ C_{1,\rho}(\nu)-\frac{\tau}{1-\tau}D(\nu\Vert\mu)\right\}
                                                  &&(0\le\tau<1).
 \end{aligned}
~~~

Here $W$ ranges over rational subspaces of $\mathbb Q^r$, the quotient law records the coset, and $D(\nu\Vert\mu)$ denotes relative entropy. We need only finitely many subspaces, since we can replace each by the span of the differences of letters in common cosets. These costs are bounded by $`\ln|\mathcal Z|`$ and are $r$-Lipschitz in $\rho$. For a uniform scalar alphabet of size $D$ they are $\min(\rho,\ln D)$.

For each fixed order, with independent letters of common law $\mu$, the general forms of (1) and (2) are

~~~math
 \begin{aligned}
    H_\tau\left(\sum_{j\in B}x^{i_j}Z_j\right)
        &=|B|\,C_{\tau,1/a}(\mu)+o(S),
    \\ \max_{\substack{J\subseteq G_A\\ |J|=m}}
      H_\tau\left(\sum_{i\in J}x^i Z_i\right)
        &=m\,C_{\tau,t/c}(\mu)+o(S).
 \end{aligned}                                                        \tag{3}
~~~

The same simultaneous convention for groups and the assertion for a uniform subset apply. For uniform scalar digits the two endpoint orders then imply all the intervening ones by monotonicity.

## One entropy bound controlling every small subset

Write $\alpha$ for the lifted minimizing unit, with $H=\ln M(\alpha)\sim s$. For $A\subseteq[0,n)$ put independent Poisson counts of mean $\lambda s$ on its positions. Each occurrence at $i$ contributes an independent binomial digit $(K,1/2)$ times $\alpha^i$. Write $`h_K(A,\lambda)`$ for the expected Shannon entropy of the sum given the counts. Use the [family of centers](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#from-low-entropy-to-local-equidistribution) with $`|A|=(t+o(1))n`$ and

~~~math
                      h_K(A,1)\le tS+o(S)
~~~

for some integers $K\to\infty$ uniformly over the family. Its cardinality is $\exp(o(S))$. The next argument applies to any family with this size of the sets and entropy bound, regardless of its cardinality.

At mean $s$ let $`d_i`$ be the expected gain in conditional entropy on adjoining one extra independent binomial digit at $i\in A$. These are nonnegative and

~~~math
               s\sum_{i\in A}d_i=\partial_\lambda h_K(A,1)=o(S).     \tag{4}
~~~

Indeed differentiation of each Poisson law gives the first equality, justified at fixed data since the entropy is bounded by the total count times $\ln(K+1)$. For the last estimate use [concavity and the lower bound at a smaller intensity](shift-invariance-of-the-sets-predicting-a-return.md#increasing-the-number-of-draws). Using the intensity $1-\delta$, the derivative divided by $`s|A|`$ is bounded above for fixed $`0<\delta<1`$ by
$(1-(1-\delta)(1-\ln(1-\delta)))/\delta+o(1)$, which tends to zero as $\delta$ decreases after the sequence limit. Choose $\xi\to0$ sufficiently slowly that the positions with $`d_i>\xi`$ number $o(n)$ uniformly. Remove them to form $`G_A`$.

For any $`J\subseteq G_A`$ and any integer $M\ge1$ we claim

~~~math
     \ln\left|\sum_{i\in J}\{-M,\ldots,M\}x^i\right|
                 \le h_K(A,1)+|J|(\xi+O(M/\sqrt K)).                \tag{5}
~~~

We prove this at $\alpha$. Reduction to the prime can only decrease the support size. Choose a random vector $X$ in the specified cube by taking one representative per sum with equal probabilities. Let $Y$ be the Poisson sum at mean $s$ with count vector $N$. Take a separate vector $W$ of independent binomial digits $(K,1/2)$ on $J$, with $X,W,(Y,N)$ independent. Write $`L(z)=\sum_{i\in J}\alpha^i z_i`$. Adding independent noise cannot decrease entropy, so

~~~math
 \begin{aligned}
    \mathsf H(L(X))
       &\le\mathsf H(Y+L(X+W)\mid N)
       \\ &\le\mathsf H(Y+L(W)\mid N)+I(X;X+W)
       \\ &\le h_K(A,1)+\sum_{i\in J}d_i+\sum_{i\in J}I(X_i;X_i+W_i).
 \end{aligned}
~~~

The middle line uses the chain rule and data processing at fixed counts. In the last line the gain from adding any one noise digit is its mutual information with the new sum and can only decrease in the presence of previous independent noise. The channel bound follows by subadditivity of output entropy and independence of the noise coordinates.

For any law of $`X_i`$ in the interval, put $`b_z=\Pr(W_i=z)`$. The mutual information in this channel is at most
$`\ln\sum_z\max_{|v|\le M} b_{z-v}`$. Indeed normalize this envelope to a probability law, and bound each conditional output's divergence from it by the displayed log. The average divergence dominates mutual information by the chain rule. By unimodality the sum is $`1+2M\max_z b_z=1+O(M/\sqrt K)`$, proving (5). Thus we can take $`C_n\to\infty`$ slowly enough that $`C_n(\xi+K^{-1/2})\to0`$.

## Lower bounds inside any deterministic set

Suppose $G\subseteq[0,n)$ has $`|G|=(t+o(1))n`$. Take $m/S\to c>0$ positions uniformly from $G$, either independently with replacement or as a uniform subset. With the positions $`j_1,\ldots,j_m`$ fixed, for independent letters of law $\mu$ we claim

~~~math
     H_\tau\left(\sum_{i=1}^m x^{j_i}Z_i\right)
                \ge m\,C_{\tau,t/c}(\mu)-o(S) .                      \tag{6}
~~~

For every fixed tolerance $\epsilon S$ the failure probability is at most $`\exp(-\Omega_\epsilon(S))`$ for independent draws. The estimates are uniform over the sets $G$ of the indicated sizes.

First sample a uniform $`M_0`$-subset of $[0,n)$, with $`M_0=\lfloor c S/t\rfloor`$. Its intersection with $G$ has size $m+o(S)$ in probability by the hypergeometric variance bound. Use the [critical sample estimate (2)](shannon-entropy-on-critical-samples.md#the-exact-rate-at-every-order) at stride $n$ with one period and $\rho\to t/c$. It applies to the intersection after deleting $o(S)$ labels, so gives (6) there by independent convolution on restoring those labels. Given the size, the intersection is a uniform subset of $G$. Couple it with a uniform $m$-subset by initial segments of a common permutation. Adding or removing one independent letter changes the entropy by at most $`\ln|\mathcal Z|`$ at every order, by independence, monotonicity under convolution and the upper bound by the entropy of the pair. This proves the result for subsets in probability.

For independent draws the number of repeats beyond first occurrences has expectation $`O(m^2/|G|)=o(S)`$. The distinct sample is uniform conditional on size, so the same coupling proves (6) in probability. Changing a single drawn position changes the entropy by at most $`\ln|\mathcal Z|`$, by comparison with the list missing that slot. The lower bound in probability and boundedness by $`m\ln|\mathcal Z|`$ give the same lower bound in expectation. Bounded differences now gives the claimed exponential tail, with the constant alphabet case immediate. All limits are uniform by applying the argument to arbitrary sequences of allowed sets and sizes.

## Transfer to the returned positions

Take a deterministic family of $\exp(o(S))$ groups $B$ with $`|B|/(2l)\to a`$ uniformly, first with $`0<a<1`$. The [prediction theorem](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#a-family-of-sets-in-the-original-prime-cycle) gives a random center $`A_*`$ containing all but $o(S)$ of the full list under the return, with probability tending to one. The allowed number of exceptions can be fixed deterministically as $`u_n=o(S)`$.

Here is the transfer used twice below. Suppose a bad event for a group and center $A$ depends only on that group's positions. Whenever at most $`u_n`$ slots fall outside $A$, suppose its probability for the original independent draws conditional on **which** slots fall in $A$ is at most $\exp(-\kappa S)$ with fixed $\kappa>0$, uniformly in those patterns. Under the return, with probability tending to one no such bad event occurs for any group and its covering center $`A_*`$.

Indeed the unconditional cost in probability of at most $`u_n`$ exceptions for a specified $A$ and $B$ is at most $`\exp(|B|\ln t+o(S))`$ by the binomial bound. By the [likelihood estimate (1)](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers), under the return the likelihood ratio on the positions of each group is at most $`\exp(|B|\ln(1/t)+\kappa S/2)`$ simultaneously with probability tending to one. On that restriction the unconditional bound for the joint event of coverage and failure can be multiplied by this ratio. A union bound over groups and centers suffices. This avoids conditioning on how a center was selected.

Apply this to failure of (6) at any fixed tolerance on the slots falling in $A$, which are independent uniform there given the pattern under the original law. Their number divided by $S$ tends to $at$, so the cost uses $\rho=1/a$. Restore the other slots by convolution. This proves the first lower bound of (3) simultaneously. If $a=1$, first keep only a prescribed proportion $1-\epsilon$ of each group and let $\epsilon$ decrease, using monotonicity and continuity of the cost.

Next apply the transfer to each of two prescribed halves of the list. Given any covering pattern, the probability of at least $\epsilon S$ slots in $`A\setminus G_A`$ is exponentially small by the binomial bound since this set has relative size $o(1)$. The same holds for at least $\epsilon S$ repeats among the slots in $A$. Indeed at each step the probability of a repeat given earlier slots is at most $`2l/|A|=o(1)`$. Thus the two halves together have $o(S)$ exceptions outside $`G_{A_*}`$ in probability. To count repeats **across** the halves as well, apply the same argument to each union of two of four prescribed nearly equal quarters. Every pair of coincident slots lies in such a union and each repeated slot can be charged to a union containing an earlier occurrence. Hence after dropping $o(S)$ slots the full list consists of distinct positions of $`G_{A_*}`$.

## Matching upper bounds

Consider either the list of a group $B$ or the list of any $m$ distinct positions in $`G_A`$. Write $b$ for the number of slots and put $`\rho_*=tS/b`$. In the first case use the high probability event just proved. For any fixed bounded scalar integer alphabet, all possible scalar readings on these positions have log support size at most $tS+o(S)$ by (5). Each exceptional slot costs at most the log alphabet size.

For the vector law and a fixed rational subspace $W$ of dimension $w$, record the cosets of all the letters modulo $W$. Given that record, the log support size of the vector sum is at most $wtS+o(S)$. Indeed subtract a fixed letter representing each coset, and express the remaining differences in a fixed rational basis of $W$. Clear bounded denominators, which are invertible at all sufficiently large primes, and apply the scalar bound to each of the $w$ coordinates. The error is uniform over the finite set of needed subspaces.

For $1\le\tau\le\infty$, the joint entropy of the record and the output is at most the record entropy plus the log of the maximum conditional support size. This follows by the power sum inequality on each fiber, or by the chain rule at order one. The output alone has no larger entropy. Thus its entropy is at most
$`bH_\tau(\mu\bmod W)+wtS+o(S)`$.
Minimizing over $W$ proves the upper bound $`b C_{\tau,\rho_*}(\mu)+o(S)`$.

For $`0\le\tau<1`$ use the [variational identity (4)](shannon-entropy-on-critical-samples.md#variational-identities). For any trial law $\pi\ll\mu^{\otimes b}$ on the letters, write $\nu$ for the average of its one-slot marginals. By subadditivity and concavity the record's Shannon entropy under $\pi$ is at most $`b H_1(\nu\bmod W)`$. Hence the output's Shannon entropy under $\pi$ is at most $`b C_{1,\rho_*}(\nu)+o(S)`$. Also $D(\pi\Vert\mu^{\otimes b})\ge bD(\nu\Vert\mu)$ by the same entropy inequalities. Taking the variational maximum proves the required upper bound. Since $`\rho_*`$ tends to $1/a$ or $t/c$ respectively, this completes (3), and hence (1) and (2).

The small-subset upper bound still has a size cost. In (5) the available estimate gives $\xi=o(1)$ with no bound by $o(s)$, and $K$ can grow arbitrarily slowly. Thus this argument does not control the support on all of $`G_A`$ to error $o(S)$ or exclude a vanishing rate $s$.
