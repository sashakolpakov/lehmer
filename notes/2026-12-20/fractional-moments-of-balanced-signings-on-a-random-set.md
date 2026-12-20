# Fractional moments of balanced signings on a random set

How many different signings of the **same set of positions** give equal sums with the same number of terms on both sides? We determine the exponential rates of every real moment of order at least three. Equivalently, after sampling a successful signing, we determine every real moment of order at least two of the number of valid recolourings. This gives a continuous interval of exact tail exponents.

The proof combines three copies of the signed relation with a fractional power controlled by ordinary binary collisions. A deletion argument extends a short description of the collision cost to laws on sets of one prescribed size.

## The signing law

Let $\alpha$ run through nontorsion algebraic units of degree $d$ and log Mahler measure $H\to0$. Use widths $n$ with

~~~math
                  M=nH\to\infty,\qquad d\ln(3n)=o(M).
~~~

The results also hold in the prime cycles of the [random subset theorem](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement). At those inputs every collision between two ordinary binary words agrees with the corresponding collision at the lifting unit and the log number of binary sums is asymptotic to $M$. In particular the counts on each fixed set used below are unchanged by reduction.

For $V\subseteq[0,n)$ set

~~~math
      T(V)=\#\left\{\sigma\in\{-1,1\}^V:
           \sum_{i\in V}\sigma_i=0,\quad \sum_{i\in V}\sigma_i\alpha^i=0\right\},
                     \qquad p(V)=2^{-|V|}T(V).
~~~

Thus $T(V)$ counts ordered pairs of disjoint equal sums with union exactly $V$. Both functions take value one at the empty set. Write $\mathbb E_k$ for a uniform $k$-element set, always taking $k$ even with $k/M\to\lambda\in(0,\infty)$. Put

~~~math
       g(v)=
        \begin{cases}
           \ln v-1 &0\lt v\le1,
           \\ -1/v &v\ge1 .
        \end{cases}
~~~

**Theorem.** For every fixed real $r\ge3$, and also for $r=1,2$,

~~~math
      \boxed{\displaystyle
             \frac1k\ln\mathbb E_k p(V)^r\longrightarrow g(\lambda/r).} \tag{1}
~~~

In particular, sample uniformly among all valid signed relations of size $k$, and let $\mathbb E_{\rm ret}$ refer to this law. It weights the uniform set by $T(V)$. For a sampled signing the number of subsets of its slots on which the positive and negative sides have equal cardinality and equal sums is exactly $T(V)$, by flipping those signs. At each fixed real $s\ge2$,

~~~math
    \frac1k\ln\mathbb E_{\rm ret} T(V)^s
              \longrightarrow s\ln2+g(\lambda/(s+1))-g(\lambda).       \tag{2}
~~~

At $\lambda=1$ this limit is $s\ln2-\ln(s+1)$. For every real $0<c\le1/3$ we obtain

~~~math
   \boxed{\displaystyle
      \lim\frac1k\ln\Pr_{\rm ret}
               \left(T(V)\ge(2e^{-c})^k\right)=1-c+\ln c .}           \tag{3}
~~~

The [integer moments for ordered lists](moments-of-the-number-of-colourings-of-an-equal-sum.md#exact-rates-on-the-sequence-forced-by-failure) give the same expression at discrete thresholds for an experiment allowing repeated positions. Here all positions are distinct.

## A deletion estimate for laws on sets

Let $\pi$ be independent retention on $[0,n)$ with odds $H$, so the retention probability is $H/(1+H)$. Suppose a law $\mu$ on subsets has relative entropy $D(\mu\Vert\pi)<\infty$. For any $b>1$ we can couple $J\sim\mu$ to $I\subseteq J$ whose law $\rho$ satisfies

~~~math
       \rho(B\cup\{i\})\le bH\rho(B)\quad(i\notin B),\qquad
          \mathbb E|J\setminus I|\le \frac{D(\mu\Vert\pi)}{\ln b}.      \tag{4}
~~~

Indeed minimize over these couplings, with the first marginal fixed and the second free,

~~~math
                D(\rho\Vert\pi)+(\ln b)\mathbb E|J\setminus I|.
~~~

A minimizer exists by compactness. Comparison with $I=J$ proves the deletion bound. If the odds inequality fails, transfer a small amount of mass in the second coordinate from $`B\cup\{i\}`$ to $B$, preserving the corresponding first coordinates. This is an allowed deletion. The right derivative of the objective per unit transferred is

~~~math
                  \ln\frac{bH\rho(B)}{\rho(B\cup\{i\})}<0 ,
~~~

including a derivative of minus infinity if $\rho(B)=0$. This contradicts minimality.

## Describing the cost of a full signing

Let $\mu$ now be any law on $k$-sets with $D(\mu\Vert\pi)=O(M)$, supported on $p(V)>0$. Put $c_0=(\ln2)/2$. For any fixed $\tau>0$ we have a random profile $F\in[0,1]^n$ such that

~~~math
     \boxed{\displaystyle
       \mathbb E_\mu[-\ln p(V)]\ge
         \mathbb E\left[c_0\sum_{i\in V}(1-F_i)+H\sum_{i\lt n} F_i\right]
                    -\tau M.}                                        \tag{5}
~~~

The profile is selected from a list of expected size $\exp(o(M))$ depending only on a seed independent of $V$. As in the [short description estimate (3)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#what-needs-to-be-proved), this assertion suffices on a further subsequence of each subsequence.

Split $V$ randomly into $J_1,J_2$ by independent fair colours. For any set $J$ write $C(J)$ for the probability of collision of two independent fair binary words on $J$, with only the equality of sums required. For every split,

~~~math
                     p(V)\le\sqrt{C(J_1)C(J_2)} .                     \tag{6}
~~~

Indeed drop the balance equation and use Cauchy–Schwarz on the two distributions of the signed partial sums. Each distribution has squared norm $C(J_j)$ since a signed sum is twice a binary sum minus a fixed sum and multiplication by two is injective here.

Each $J_j$ has relative entropy $O(M)$ against $\pi$. For example applying the fair thinning channel to both $\mu$ and $\pi$ gives this bound against product retention with probability $H/(2(1+H))$, by data processing. Changing the reference back to $\pi$ costs at most $O(nH)$ by the pointwise ratio. Apply (4) to each $J_j$, obtaining $I_j$ with $\mathbb E|J_j\setminus I_j|=O(M/\ln b)$. Since adding independent summands can only decrease the squared norm of a probability mass function, $C(J_j)\le C(I_j)$.

Apply the short description estimate to the law of $I_j$ with fixed $b$, using its fair-bit value $L=\ln2$. Take the two seeds independent of one another and of all sets and colours, and use the conditional selection of a member of each list given its input and seed. For any fixed $\omega>0$ this gives $F^{(j)}$ with

~~~math
 \begin{aligned}
      \mathbb E[-\ln C(J_j)]\ \ge\ &
           \mathbb E\left[(\ln2)\sum_{i\in J_j}(1-F^{(j)}_i)
                           +H\sum_{i\lt n} F_i^{(j)}\right]
             -\omega M-O(M/\ln b).
 \end{aligned}
~~~

The deletion cost paid here is at most $\ln2$ per deleted site. For every fixed list member $f$, conditional on $V$ and the seeds, the sum of $1-f_i$ over $J_j$ differs from half its sum over $V$ by more than $\delta k$ with probability at most $2e^{-2\delta^2 k}$. A union bound averaged over the lists shows that the selected members have expected absolute discrepancy $o(M)$. This works for every fixed $\delta>0$, since $k\asymp M$ and the discrepancy is at most $k$. Use (6) and set $F=(F^{(1)}+F^{(2)})/2$. The list of pairwise averages has expected size $\exp(o(M))$. Choosing $b$ large enough and then $\omega$ small enough proves (5).

## Three copies at variable site weights

For $j=1,2,3$ and arbitrary nonnegative $u_i=O(H)$, uniformly in the weights,

~~~math
      \ln\sum_{V\subseteq[0,n)}p(V)^j\prod_{i\in V}u_i
               \le o(M)+\sum_{i\lt n}(u_i-jH)_+ .                       \tag{7}
~~~

Take $j$ independent Haar characters on $\mathbb Z[\alpha]\times\mathbb Z$ evaluated at $(\alpha^i,1)$ to include balance. Denote their angles by $\theta_{i,l}$ for $1\le l\le j$. The sum in (7) is the integral of

~~~math
       \prod_{i\lt n}\left(1+u_i\prod_{l=1}^j\cos\theta_{i,l}\right)
             \le \exp\left(\sum_{i\lt n}u_i\prod_{l=1}^j\cos\theta_{i,l}\right),
~~~

using $u_i<1$ eventually. The product of cosines is the mean cosine over the $2^{j-1}$ sign vectors in $`\{1\}\times\{-1,1\}^{j-1}`$. For $j=3$ choose a uniform triple of these four vectors, and for $j=1,2$ choose all the vectors. The average over the chosen $j$ vectors is unbiased at every site, using the very same choice at all sites. Jensen bounds the integral by the mean of the corresponding integrals with just those $j$ directions. Every chosen family has full rank. In dimension three the determinant has absolute value four. Thus the resulting characters are independent Haar, since the integer matrix induces a surjective map of the product torus.

The resulting integral is the $`j`$th power of the one-character exponential integral with weights $u_i/j$. Truncating each weight at $H$ costs at most $`\sum_i(u_i/j-H)_+`$ in the log. Increasing the truncated weights to $H$ and dropping balance can only increase the integral, by the nonnegative Fourier expansions. By the [full pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) its log is then at most $n\mathcal P_\alpha(H)=o(M)$. This proves (7).

## Lower bound at a single size

For any fixed $0<v\le1$ restrict $V$ to the first $l=\lfloor vn\rfloor$ sites. The log probability of this restriction is $k\ln v+o(M)$ by $k=o(n)$. The binary support on the prefix has size $Y\le\exp(vM+o(M))$ by the [embedding boxes](../2026-12-19/the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit). The [fixed-distance inequality (1)](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md) on these sites gives

~~~math
      \mathbb E[p(V)\mid V\subseteq[0,l)]
           \ge\frac1{(k+1)Y}-(Ck/l)^{k/2}
           \ge \exp(-vM-o(M)).
~~~

The last inequality uses $k\asymp M$ and $k/l\to0$. Indeed the probability on the left is the fraction of ordered disjoint equal sums of size $k/2$ multiplied by $\binom{k}{k/2}2^{-k}$. Thus Jensen gives for every real $r\ge1$

~~~math
       \liminf\frac1k\ln\mathbb E_k p(V)^r
                    \ge \ln v-rv/\lambda .
~~~

Taking $v=\min(1,\lambda/r)$ gives $g(\lambda/r)$.

## The fractional upper bound

Fix $r>3$. Put $Z_{r,k}=\sum_{|V|=k}p(V)^r$ and take $\mu(V)=p(V)^r/Z_{r,k}$ on the $k$-sets. This has relative entropy $O(M)$ against $\pi$. Indeed its relative entropy against the uniform $k$-set is at most $-\ln\mathbb E_k p(V)^r=O(M)$ by the lower bound, and the negative log probability of size $k$ under $\pi$ is $O(M)$ by Stirling. We may therefore use (5).

For a fixed real $a\ge r$, apply the entropy identity for the weighted sum, writing $\mathsf H$ for Shannon entropy. By (5),

~~~math
 \begin{aligned}
     \ln\big((aH)^k Z_{r,k}\big)
          &=\mathsf H(\mu)+\mathbb E_\mu[3\ln p(V)+k\ln(aH)]
                              +(r-3)\mathbb E_\mu\ln p(V)
      \\ &\le \mathsf H(\mu)
             +\mathbb E\left[3\ln p(V)+\sum_{i\in V}\ln u_i
                                      -(r-3)H\sum_i F_i\right]
                                 +(r-3)\tau M,
       \\ u_i&=aH\exp(-(r-3)c_0(1-F_i)).
 \end{aligned}
~~~

Condition on the independent seed of the list. The entropy of $V$ is unchanged. The displayed expectation is at most the one using the best list member for each $V$. By the entropy bound for a weighted sum, the first two terms in the upper bound together are at most the expected log of

~~~math
       \sum_{F\ \mathrm{in\ the\ list}}
          \exp\left(-(r-3)H\sum_i F_i\right)
          \sum_{V\subseteq[0,n)}p(V)^3\prod_{i\in V}u_i .
~~~

Indeed one may replace a maximum of nonnegative weights by their sum and include all sizes. The expected log list size is $o(M)$ by Jensen. For each member apply (7) with $j=3$.

The decisive inequality is pointwise on the profile. For $0\le x\le1$,

~~~math
        \left(a e^{-(r-3)c_0(1-x)}-3\right)_+-(r-3)x\le a-r.         \tag{8}
~~~

The left side is convex in $x$. At $x=1$ we have equality. At $x=0$ it suffices that $r e^{-(r-3)c_0}\le3$, since $a\ge r$. This follows from $c_0=(\ln2)/2>1/3$ and $\ln(r/3)\le(r-3)/3$. Hence (7) and (8) give, sending $\tau$ to zero,

~~~math
             \limsup M^{-1}\ln\big((aH)^k Z_{r,k}\big)\le a-r .
~~~

For $r=1,2,3$ this last estimate follows directly from (7) with all weights $aH$ and $j=r$. In all cases

~~~math
       \ln\left(\binom nk(aH)^k\right)
               = k\left(1+\ln(a/\lambda)\right)+o(M).
~~~

Take $a=\max(r,\lambda)$ and subtract this expression, giving precisely the matching upper bound in (1).

## The continuous tail

The formula (2) follows from (1) by weighting with $T(V)$ and using $T(V)=2^k p(V)$. At $\lambda=1$ use Markov's inequality at $s=1/c-1\ge2$. Formula (2) gives the upper bound in (3).

For the lower bound, take $0<v<c$ and require the relation to be confined to the prefix of relative length $v$. Under the return law this event has log probability

~~~math
            k\ln v-kv+k+o(k)
~~~

by (1) at order one on the prefix and on the full interval. On the prefix the relative size parameter is $1/v>1$, so the average number of balanced zero signings per set is $2^k e^{-vk+o(k)}$. Under the return law there, the probability of fewer than $(2e^{-c})^k$ signings is at most $e^{-(c-v)k+o(k)}$ by size weighting. This gives the matching lower bound by letting $v$ increase to $c$.

## Orders below three

For $1\le r\le2$ and $\lambda\le1$ there is a different exact limit,

~~~math
          \frac1k\ln\mathbb E_k p(V)^r
                   \longrightarrow g(\lambda)-(r-1)\ln2 .            \tag{9}
~~~

Indeed $p(V)>0$ implies $p(V)\ge2^{-k}$, giving the lower bound from the first moment. The upper bound follows by Hölder interpolation between orders one and two since $g(\lambda/2)=g(\lambda)-\ln2$. In particular the expression $g(\lambda/r)$ in (1) cannot hold throughout this range.

For $1\le r\le2$ and $\lambda\ge2$, (1) does hold by interpolation and the matching lower bound, since $g(\lambda/j)=-j/\lambda$ for $1\le j\le2$. This same argument applies to $2\le r\le3$ and $\lambda\ge3$. For $2<r<3$ the method also proves (1) whenever

~~~math
         \lambda\ge \frac{r-2}{1-\exp(-(r-2)c_0)} .                   \tag{10}
~~~

This last threshold tends to $2/\ln2<3$ as $r$ decreases to two. To check (10), in the fractional proof retain $p(V)^2$ and charge the remaining power $r-2$ by (5). Use $j=2$ in (7) and $a=\lambda$. The needed inequality in place of (8) is

~~~math
        \left(a e^{-(r-2)c_0(1-x)}-2\right)_+-(r-2)x\le a-r .
~~~

At $x=0$ this follows from (10), which also implies $a\ge r$ since $\ln(r/2)/(r-2)\ge\ln(3/2)>c_0$ for $2<r<3$. At $x=1$ it is an equality. This proves the assertion by convexity.

For the remaining nonintegral orders between one and three the bounds above need not match. In particular (8) with two copies fails at $x=0$ when $a=r$ and $2<r<3$. The continuous tail beyond $c=1/3$ at $\lambda=1$ is not settled here. The laws proved here are necessary along a small-measure sequence and leave the uniform growth question open.

## Locating the sets that realize the tail

There is a structural conclusion in the interior of (3). Keep $\lambda=1$ and $0<c<1/3$, and let

~~~math
       \mathcal V_c=\{V:|V|=k,\ p(V)\ge e^{-ck}\}.
~~~

Then $|\mathcal V_c|/\binom nk=\exp(k\ln c+o(k))$. Moreover there exists a deterministic family $\mathcal A$ of size $\exp(o(k))$, each $A\in\mathcal A$ of size $cn+o(n)$, such that for a uniform $V\in\mathcal V_c$,

~~~math
                       \min_{A\in\mathcal A}|V\setminus A|=o(k)
                  \quad\text{in probability}.                       \tag{11}
~~~

The family can be taken to satisfy, uniformly for $A\in\mathcal A$ and $r=1/c$,

~~~math
       \ln\mathbb E_\chi\exp\left(rH\sum_{i\in A}
                       \Re\chi(\alpha^i)\right)
                     \ge (r-1)H|A|-o(M) .                           \tag{12}
~~~

Here $\chi$ is Haar on the characters of $\mathbb Z[\alpha]$. In particular these are [tight sets](../2026-12-19/a-common-space-of-dimension-below-the-log-count-for-tight-masks.md) after reduction at the selected inputs. Reduction only adds nonnegative Fourier terms, so the same lower bound applies there.

For the size assertion, Markov at order $r=1/c$ in (1) gives the upper bound. Restrict to the prefix of fraction $v<c$ as in the tail proof. On that prefix the first two moments of $p(V)$ are $\exp(-vk+o(k))$ and $\exp(-2vk+o(k))$ by (1). Cauchy–Schwarz therefore gives probability at least $\exp(-o(k))$ of $p(V)\ge e^{-ck}$ there. Letting $v$ increase to $c$ proves the assertion.

Take $\mu$ uniform on $\mathcal V_c$. The size assertion gives $D(\mu\Vert\pi)=O(M)$, and

~~~math
      \mathsf H(\mu)+k\ln(rH)+r\mathbb E_\mu\ln p(V)\ge-o(M)
~~~

by $rc=1$. For (5) and its independent list we claim that

~~~math
        \mathbb E\sum_{i\in V}(1-F_i)\le O_r(\tau)M+o(M),
                   \qquad
        \mathbb E\sum_{i\lt n}F_i\le(c+\tau+o(1))n .
~~~

The second inequality follows directly from (5) and the definition of $\mathcal V_c$. For the first, repeat the upper bound at $a=r$ for the entropy expression just displayed. In the definition of $u_i$ replace $(r-3)c_0$ by $(r-3)c_0-\delta$ with $\delta>0$ sufficiently small. This is allowed because $r e^{-(r-3)c_0}<3$ strictly for $r>3$, so (8) still holds. The upper bound gains the term $-\delta\mathbb E\sum_{i\in V}(1-F_i)$, proving the claim.

Take $\tau\downarrow0$ sufficiently slowly using the subsequence principle in (5). More explicitly, on any subsequence pass to a diagonal further subsequence with both errors $o(1)$ after division by $M,n$ respectively and expected list size $\exp(o(M))$. The argument below yields all assertions there. This proves existence along the full sequence by contradiction at any fixed positive tolerance for the normalized errors.

Threshold every listed profile at $1-\eta$, for $\eta\downarrow0$ slowly enough that the selected set $`A=\{i:F_i\ge1-\eta\}`$ satisfies $\mathbb E|V\setminus A|=o(k)$. We have $\mathbb E|A|\le(c+o(1))n$. For any fixed $0<\gamma<c$, a given set of size at most $(c-\gamma)n$ contains all but $o(k)$ sites of at most a fraction

~~~math
                      \exp\big(k\ln(c-\gamma)+o(k)\big)
~~~

of all $k$-sets. Indeed in a uniform ordering choose the exceptional slots in $\exp(o(k))$ ways and require every other slot to lie in the set. The size assertion and independence of the list imply that even its expected coverage by such small sets is $o(1)$ under $\mu$. Hence $|A|/n\ge c-o(1)$ in probability, so the mean upper bound implies $|A|/n\to c$ in probability.

Keep only sets of size $cn+o(n)$ with the tolerance decreasing sufficiently slowly. By Markov and averaging choose a deterministic list of size $\exp(o(k))$ covering a fraction $1-o(1)$ of $\mathcal V_c$ with $o(k)$ exceptions in each covered set of positions. This proves (11). We may discard all list members covering fewer than $|\mathcal V_c|/(k|\mathcal A|)$ sets, losing at most another fraction $1/k$.

For any remaining $A$ take the one-character sum in (7) with weight $rH$ on $A$ and $\xi H$ outside, where $\xi\downarrow0$ so slowly that the exceptional slots cost $o(k)$ in the log. The covered sets alone give a log lower bound

~~~math
             \ln\binom nk+k\ln c+k\ln(rH)-ck-o(k)
                        =(1-c)k-o(k).
~~~

Replacing the product by an exponential, dropping balance by Fourier positivity and paying at most $\xi nH=o(M)$ to remove the exterior weights proves (12).
