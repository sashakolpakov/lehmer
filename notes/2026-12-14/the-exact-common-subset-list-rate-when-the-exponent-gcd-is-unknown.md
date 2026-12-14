# The exact common subset-list rate when the exponent gcd is unknown

A word of $n$ bits represents an ordinary subset of the positions $0,\ldots,n-1$. We want a single list of words, fixed before the input, whose subset sums are all different at every nontorsion algebraic unit in a specified class. Write $C(n,L)$ for the maximum size of such a list when the gcd of the positive exponents in the minimal polynomial is at least $L$. The same list works on every eligible prime prefix whose signed partition lifts to one of those units. A prefix without collisions accepts the entire cube. All logarithms in this note are to base two. [Finite-prime transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

For $1/3\le\lambda\le1/2$ there is an exact answer:
```math
  \lim_{n\to\infty}\frac{\log C(n,\lceil\lambda n\rceil)}{n}
                          = \frac34+\frac\lambda2 .
```
In particular a single list gives $2^{(11/12-o(1))n}$ distinct ordinary subset sums throughout the entire range of exponent gcds at least $n/3$. The upper bound already holds if the sole permitted gcds are any growing number of distinct integers within $o(n)$ of $\lambda n$ and at least $\lceil n/3\rceil$, for $\lambda<1/2$. For comparison, when $n=3h$ and only stride $h$ needs to be handled the optimal rate is $\frac13\log(4+2\sqrt2)>11/12$. Thus allowing an unknown stride changes the best possible fraction even when all admissible strides have asymptotically the same ratio to the width. [Exact fixed-stride calculation](one-code-of-binary-subsets-for-all-independent-power-classes.md#a-sharp-simultaneous-gain-from-three-site-rows)

## Constructing one list for the entire interval

If the minimal polynomial is $P(T^h)$, put $z=\beta^h$ at a root $\beta$. The field degree of $\beta$ over $\mathbb Q(z)$ is $h$, so subset equality is exactly equality in each residue class of exponents modulo $h$, with evaluations there at $z$. For $h\ge\lceil n/3\rceil$ a residue class contains at most three bits, and there are $k_h=(n-2h)_+$ three-bit classes. On one or two bits all readings are injective. On three bits the only nontorsion collision partitions come from $T^2-T-1$ and $T^2+T-1$. Indeed after trimming, a genuine non-torsion difference must have degree two, opposite end coefficients and a nonzero middle coefficient. Each partition merges a single complementary pair. For $(A,B,C)$ in order of increasing exponent the two pairs are $110,001$ and $100,011$. All other words are singletons.

At a fixed stride and one fixed quadratic, a uniform fair word on $n$ sites has a fiber of size $2^D$. Here $D$ is binomial with parameters $k_h$ and $1/4$ by independence of the triples. Hoeffding's inequality and a union bound over the at most $2n$ readings show that at least half of all words satisfy
```math
                 D\le k_L/4+\sqrt{n\ln(4n)}
```
at all readings at once, where $\ln$ denotes the natural logarithm. Select such a word and discard every word in any of its fibers, repeating greedily. Each choice discards at most $(2n+1)2^{k_L/4+\sqrt{n\ln(4n)}}$ words. This proves the claimed lower rate. For $L\ge n/2$ every single word can be included.

Both quadratics actually occur at each required stride. Write $\phi=(1+\sqrt5)/2$. It is primitive modulo torsion in the units of $\mathbb Q(\sqrt5)$: a positive unit strictly between $1$ and $\phi$ would have integral trace either in $(0,1)$ for norm minus one or in $(2,\sqrt5)$ for norm plus one. If $\phi$ were a nontrivial power modulo sign, taking the positive absolute value of its base would give such a unit. Using Dirichlet's unit theorem in this real quadratic field, the same primitivity holds for $-\phi$. If $\beta^h=\pm\phi$ and $e=[\mathbb Q(\beta):\mathbb Q(\sqrt5)]$, then the $`h`$th power of the relative norm of $\beta$ is $(\pm\phi)^e$. In the free unit group this forces $h\mid e$. Since $e\le h$, the substituted polynomial is irreducible, with exponent gcd exactly $h$. Hence the two readings used in the converse are genuine inputs.

## What two overlapping families of triples force

Write $H$ for Shannon entropy in bits and $f_+,f_-$ for the two three-bit maps. For any joint distribution of the three bits,
```math
 \frac{H(f_+(A,B,C))+H(f_-(A,B,C))}{2}
       \le 1+\tfrac12\big(H(A,C)+H(A+C)\big).                       \tag{1}
```
To see this, keep the actual marginal $\pi$ on $(A,C)$ and replace $B$ with an independent fair bit to define a reference law. Bound each output entropy by its cross entropy against the corresponding reference output law. The mean negative log probability under the reference input law is $1+H(\pi)$. At each triple with unequal endpoints exactly one of the two readings merges it with its complement. For that reading, the reference probability of the output is $(\pi_{01}+\pi_{10})/2$ instead of $\pi_{AC}/2$. Thus the average deduction is $H(A,C\mid A+C)/2$. This proves (1), including degenerate distributions by ignoring zero mass.

For independent endpoint bits $H(A,C)\le2$ and $H(A+C)\le3/2$. The latter follows from concavity of the entropy of a sum of independent Bernoulli variables in their parameters: complementary pairs of parameters give equal entropy and their midpoint gives the fair binomial law. The right side of (1) is then at most $11/4$. [Hillion and Johnson, Theorem 1.2](https://arxiv.org/abs/1503.01570)

We need near independence for endpoint pairs averaged over strides. Let $X$ be a uniform word of an arbitrary common list. Choose an integer $t$ uniformly in $0,\ldots,T-1$ and reveal $t$ positions sampled uniformly with replacement, independently of $X$. Let $W$ consist of $t$, their indices and their bit values. Revealing these bits costs at most $T$ bits of entropy. For each position $i$, telescoping $H(X_i\mid W_t)$ over $t$, with $W_t$ the record at fixed length $t$, gives
```math
                  \sum_{j=0}^{n-1} I(X_i;X_j\mid W)\le n/T .
```
Indeed adding one more uniform observation decreases that conditional entropy by $n^{-1}\sum_j I(X_i;X_j\mid W_t)$. The initial entropy is at most one.

Take $s\to\infty$ permitted strides all within $o(n)$ of $\lambda n$, with $1/3\le\lambda<1/2$. If only the lower cutoff was specified, take the first $\lfloor\sqrt n\rfloor$ strides from it. The triples have endpoint pairs $(i,i+2h)$ for $0\le i<k_h$, and all these ordered pairs are distinct across the strides. There are $((1-2\lambda)+o(1))ns$ of them. Take $T=\lceil n/\sqrt s\rceil$. Summing the telescoping inequality over $i$ shows that the mean conditional mutual information for these pairs tends to zero. Pinsker's inequality and Cauchy–Schwarz therefore make the mean total variation between their joint law given $W$ and the product of its two marginals tend to zero, averaged also over $W$. Entropy on the fixed four-point alphabet is uniformly continuous, as is entropy after taking the sum. The right side of (1) is consequently at most $11/4+o(1)$ on average. The middle bit may still depend on both endpoints.

For each allowed stride, each of its two readings is injective on the list. Its conditional entropy is therefore $H(X\mid W)$. Subadditivity bounds it by the sum of the conditional entropies of the individual residue outputs. Bound the sites outside the triples by one bit each. Averaging over strides and both readings gives
```math
 \log |\mathcal C|-T \le H(X\mid W)
 \le n-(1/4-o(1))\,s^{-1}\sum_h k_h .
```
Since $T=o(n)$, this gives the matching upper rate. At $\lambda=1/2$ the trivial cube bound suffices.

## A strictly larger list for any fixed number of candidate strides

Suppose there are at most $K$ possible exponent gcds, where $K$ is fixed. Suppose all lie within $o(n)$ of $\lambda n$, with $1/3\le\lambda<1/2$, and are at least $\lceil n/3\rceil$. One common list then has lower asymptotic rate at least
```math
          \frac34+\frac\lambda2+\frac{1-2\lambda}{128K^2}.
```
Together with the preceding upper bound, this distinguishes a fixed number of possible gcds from any number tending to infinity in the same window.

For each candidate $h$ its $k_h$ endpoint pairs form a matching. Set $r=\lfloor\min_h k_h/(2K)\rfloor$. Select $r$ edges per candidate so that the entire selection is a matching $M$. Indeed every previously selected edge forbids at most two edges at the next stride. Before any selection fewer than $Kr$ edges have been used, and the current matching has at least $2Kr$ edges. Endpoint pairs from different strides are distinct.

In each selected pair take fair marginal bits with probability $(1+\epsilon)/2$ of equality, independently across pairs. All unpaired sites are independent fair bits. With $h_2$ denoting binary entropy, the entire word has entropy $n-|M|d_\epsilon$, where
```math
      d_\epsilon=1-h_2((1-\epsilon)/2)\le\epsilon^2 .
```
The inequality follows by expanding the entropy deficit in even powers of $\epsilon$: the coefficients are positive and sum to one at $\epsilon=1$. Middle bits of the triples belong to no pair of $M$, since all first endpoints are below $n/3$, all last endpoints are at least $2n/3$, and a middle index is in $[n/3,2n/3)$. At either quadratic, a triple is ambiguous precisely when the endpoints differ and the middle has one specified value given their orientation. Thus for each candidate $\mathbb E D_h=k_h/4-\epsilon r/4$ at both readings.

For each fixed reading, changing one independent input block of at most two bits changes $D_h$ by at most two. Its variance is $O(n)$, for instance by the bounded-differences variance inequality. The word's negative log probability is itself a sum of independent bounded contributions and also has variance $O_K(n)$ for the choice of $\epsilon$ below. With probability tending to one the word has negative log probability at least $n-|M|d_\epsilon-o(n)$ and every $D_h$ is at most its mean plus $o(n)$: take error $n^{2/3}$ and use Chebyshev's inequality at the finitely many readings. These conditions give at least $2^{n-|M|d_\epsilon-o(n)}$ available words. Greedy selection excludes at most $`2K\,2^{\max_h k_h/4-\epsilon r/4+o(n)}`$ per choice. The gain over the unbiased rate is therefore at least $r(\epsilon/4-K\epsilon^2)/n-o(1)$. Taking $\epsilon=1/(8K)$ proves the claim.

## One list down to exponent gcd two

For $2\le L\le n$, put $R=\lceil n/L\rceil$. Let $\kappa_R$ be the minimum, over nontorsion units of degree less than $R$ and widths $1\le j\le R$, of the per-site negative log of the largest atom of a fair binary sum. Use the infimum if needed, and set $\kappa_R=1$ when there are no such units. Always $0<\kappa_R\le1$. One list works simultaneously at every exponent gcd at least $L$, with
```math
       C(n,L)\ \ge\ \frac{2^{\kappa_R(n-R)}}{1+n^3}.
```
Fix any word $U$ and choose $V$ uniformly. For each possible $L\le h\le n$, split both words into their residue classes. If they differ, choose a class where their difference is nonzero. Reveal the bits of $V$ in that class only. Its difference polynomial selects at most $R-1$ candidate nontorsion minimal polynomials, each of degree less than $R$. For each, the probability of the required equalities on all the other classes is at most $2^{-\kappa_R(n-R)}$ by independence. A union bound over the stride, chosen class and factor costs at most $n^3$. The event $V=U$ adds $2^{-n}$. A larger stride gives the discrete partition. The resulting uniform upper bound for the fraction excluded by each chosen word proves the greedy packing estimate. The list can be found by finite gcd tests on the nonzero class differences for each pair of words, excluding any pair with a shared nontorsion root in all those differences.

In particular $\kappa_R\gg(\ln\ln R/\ln R)^3$ for large $R$: every candidate has the degree-dependent Dobrowolski measure bound, and a positive fraction proportional to its capped logarithmic measure is dissociated at every width. Conditioning outside those sites bounds the largest atom. The rate loss in this construction depends on $n/L$, even though the stride is unknown. [Degree and atom bounds](how-long-a-second-binary-reading-must-be-to-distinguish-every-message.md#extending-an-arbitrary-message-by-one-binary-word)

A fixed positive exponential rate at any schedule $2\le L=o(n)$ along unbounded widths would give the uniform gap. For if a unit has small logarithmic measure, norm and torsion normalization give a unit of no greater logarithmic measure whose minimal polynomial $P$ has $P(T^h)$ irreducible with exponent gcd $h$ for every $h$. Use $h=L$. Each class has length $j\to\infty$ uniformly, and for this fixed $P$ it gives at most $\exp(j\ln M(P)+O_P(\ln(2j)))$ ordinary endpoints. Multiplying over classes gives at most $\exp(n(\ln M(P)+o(1)))$ endpoints for that input. Conversely, a uniform gap makes $\inf_R\kappa_R>0$, which suffices by the packing estimate since $L\ge2$. The uniform positive rate in this sublinear range remains open. [Normalization at every stride](counting-common-factors-with-one-prescribed-exponent-gcd.md#normalizing-the-source-and-keeping-every-stride)
