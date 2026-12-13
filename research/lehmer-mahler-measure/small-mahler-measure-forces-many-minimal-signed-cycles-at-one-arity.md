# Small Mahler measure forces many minimal signed cycles at one arity

For a nontorsion algebraic number $`\alpha\ne0`$, let $`H=\log M(\alpha)`$ and $`d=[\mathbb Q(\alpha):\mathbb Q]`$. Write $`a_s(\alpha;N)`$ for the number of signed relations

```math
                 \sum_{i=1}^s\epsilon_i\alpha^{j_i}=0,\qquad
       0=j_1\lt j_2\lt\cdots\lt j_s\lt N,\qquad \epsilon_i\in\{-1,1\},
```

having no nonempty proper vanishing subsum. The exponent shift has been removed and both global signs are counted. For every fixed $`K\ge3`$ and all sufficiently small $`H>0`$ depending only on $`K`$, set

```math
       N=\left\lceil\frac{100d}{H}\log\frac{10d}{H}\right\rceil .
```

**There exists a single $`s`$ with $`K\le s\le30HN`$ such that**

```math
                       a_s(\alpha;N)^{1/s}
                             \ge \tfrac14 H^{-1+1/K}.                 \tag{1}
```

Thus along any sequence with $`H\to0`$ the number of distinct patterns grows exponentially at some increasing arity within $`O(d\log(d/H))`$. The input can have any field signature.

## A finite inequality for signs on distinct generators

Let $`x`$ be an invertible element of a field, and put $`S_N(x)=\{\sum_{j<N}b_jx^j:b_j\in\{0,1\}\}`$. Define $`Z_{\le m}(t)`$ as the sum of $`t^{|\mathrm{supp}(F)|}`$ over the signed words $`F\in\{-1,0,1\}^N`$ that vanish at $`x`$ and have at most $`m`$ occupied sites. For $`0<t\le1/2`$, choose independent Bernoulli digits of parameter $`b`$ with $`b(1-b)=t/(1+2t)`$. The difference of two such words has single-digit probabilities proportional to $`(t,1,t)`$. Its probability of returning to zero is at least $`1/|S_N(x)|`$ by Cauchy–Schwarz, and its weight has binomial distribution with parameters $`N,2t/(1+2t)`$. Therefore

```math
 (1+2t)^N\left(\frac1{|S_N(x)|}
       -\Pr\!\left[\mathrm{Bin}\!\left(N,\frac{2t}{1+2t}\right)>m\right]\right)
 \le Z_{\le m}(t)
 \le \exp\!\left(N\sum_{s=1}^{m}a_s(x;N)t^s\right).                 \tag{2}
```

For the upper bound, split a vanishing word into disjoint inclusion-minimal vanishing subsets of its signed terms. Each translated signed pattern of size $`s`$ contributes a factor $`1+t^s`$ to the product over all possible occurrences. Every word on the left of this product comparison has at least one such decomposition. Distinct words are distinguished by the union of their signed occurrences. Allowing arbitrary subcollections in the product and using at most $`N`$ translates per normalized pattern gives (2). This argument works directly in a finite field as well.

## The scale and the arity

For $`0<H\le1/32`$ the minimal polynomial is monic and its constant coefficient is a unit, since each of their absolute values is at most $`e^H<2`$. For each embedding $`\sigma`$, a binary sum has modulus at most $`N\max(1,|\sigma(\alpha)|)^{N-1}`$. In real coordinates at the archimedean places, two different algebraic integers in the same cube of side $`1/2`$ would have a nonzero difference of absolute norm below one. Counting cubes gives

```math
              |S_N(\alpha)|\le(8N)^d e^{NH}\le e^{1.1HN}.             \tag{3}
```

For the last inequality put $`U=10d/H`$. Then $`N\le11U\log U`$, $`\log(8N)\le10\log U`$, and $`HN\ge100d\log U`$.

Take $`t=2H`$ and $`m=\lfloor30HN\rfloor`$. The binomial tail in (2) is at most $`\exp((4(e-1)-30)HN)\le e^{-23HN}`$ by the exponential moment at one. At least half the lower bound for the untruncated return probability survives. Using $`\log(1+4H)\ge4H-8H^2`$ gives $`\log Z_{\le m}(2H)\ge2HN`$. Hence

```math
                         \sum_{s\le m}a_s(\alpha;N)(2H)^s\ge2H.       \tag{4}
```

There are no one- or two-term patterns for nontorsion $`\alpha`$. For each fixed $`s\ge3`$ there is a uniform bound $`a_s(\alpha;N)\le C_s`$. For fixed signs, division by the constant term gives a nondegenerate unit equation in $`s-1`$ variables in the product of $`s-1`$ copies of $`\langle\alpha\rangle`$. The powers determine their exponents since $`\alpha`$ has infinite order. In particular one may take $`C_s=2^s\exp(s(6s)^{3s})`$. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04).

The contribution below $`K`$ to (4) is $`O_K(H^3)`$. If every remaining arity failed (1), its total contribution would be at most $`\sum_{s\ge K}(H^{1/K}/2)^s\le2^{1-K}H`$, contradicting (4). For an explicit increasing arity bound, put $`T=\log\log(1/H)`$ and $`K=\lfloor T/(12\log T)\rfloor`$ for $`H`$ sufficiently small. Then $`\log C_K\le \exp(T/2)=\sqrt{\log(1/H)}`$, so $`\sum_{3\le s<K}a_s(2H)^s\le C_K(2H)^3/(1-2H)=o(H)`$ by the same calculation. The arity in (1) is then at least $`K`$ and $`a_s^{1/s}\ge H^{-1+o(1)}`$ as $`H\to0`$.

## Every sufficiently large selection of exponents

Let $`U\subseteq\{0,\ldots,N-1\}`$ have size $`l`$ and put $`h=HN/l`$. Count only normalized patterns having a translate supported on $`U`$. For $`h`$ sufficiently small depending on $`K`$, some $`K\le s\le30HN`$ satisfies

```math
                          a_s(\alpha;U)^{1/s}\ge\tfrac14 h^{-1+1/K}.    \tag{5}
```

Indeed the binary support from $`U`$ is bounded by (3), which equals $`e^{1.1hl}`$ on its right. Each normalized pattern has at most $`l`$ translates on $`U`$ because its least occupied position belongs to $`U`$. Apply (2) to the selected sites with $`t=2h`$ and $`m=\lfloor30hl\rfloor`$. The binomial law has $`l`$ trials, and every remaining calculation uses $`h,l`$ in place of $`H,N`$. In particular the conclusion holds for arbitrary selections with $`l/(HN)\to\infty`$, including selections of density tending to zero.

Consequently one can partition all but $`O_K(HN)`$ of the original positions into disjoint supports of minimal signed relations, each having between $`K`$ and $`30HN`$ terms. While the remainder has more than $`HN/h_K`$ sites, apply (5) and remove one support, where $`h_K>0`$ is its fixed cutoff. For $`H`$ sufficiently small this yields at least $`1/(60H)`$ disjoint supports. Choosing their global signs independently gives vanishing signed words on their common union.

## Cycles before and after reduction

In the additive Cayley graph with generators $`\{\pm\alpha^j:0\le j<N\}`$, start at zero and traverse the terms of a minimal pattern in any order. A repetition of partial sums before completion would give a proper vanishing subsum. Thus each ordering gives a simple cycle. The step values determine their signs and exponents uniquely. Up to additive translation, each undirected cycle accounts for exactly $`2s`$ ordered signed lists, from the orientations and starting positions. The normalized patterns counted by $`a_s`$ therefore give $`a_s(s-1)!/2`$ distinct simple cycles up to additive translation.

These same cycles survive in the prime field for every prime $`p>N^d e^{NH}`$ at which the minimal polynomial has a root $`x`$. Indeed every nonzero native subword has absolute norm at most $`N^d e^{NH}`$, so it stays nonzero on reduction. Distinct generator labels up to sign also remain distinct by the two-term instance. This gives a finite sufficient prime bound for the characteristic-zero conclusion. For arbitrary primes, (2) applies directly to the actual minimal cycles of their own words. [Exact counts and the translated-pattern bound in two examples](verify_minimal_signed_cycle_counts.py).
