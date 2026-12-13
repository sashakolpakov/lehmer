# Removing independent residue classes without shortening the original list

Let $p$ be a prime, $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $x$ have multiplicative order at least $n$. Write $B_a(x)$ for the maximum number of positions one can keep in $1,x,\ldots,x^{a-1}$ while the total weight of nonempty subsets at each sum is at most one. Each subset of size $k$ has weight $2^{-k}$. Write $D_a(x)$ for the corresponding maximum with all subset sums distinct. Fully dissociated lists pass at every position. The following reduction concerns lists with a collision.

Use the stride $g=g_a(x)$, the gcd of all spacings inside minimal nonempty signed zero subwords. Minimality here means that no proper nonempty subset with the same signs sums to zero. Equivalently $g$ is the largest stride for which adding the subtotals in the residue classes is injective on the Cartesian product of their sets of possible values. Then $y=x^g$, at the **same prime and the same width** $a$, satisfies
```math
           g_a(y)=1,\qquad B_a(y)\le B_a(x),\qquad D_a(y)\le D_a(x).
```
In particular the map taking $x$ to $x^{g_a(x)}$ on colliding lists is idempotent. A passing set for $y$ gives a passing set of the same size for $x$ by an explicit permutation. [Minimal signed subwords and the independent-class criterion](how-many-independent-residue-classes-an-inverse-power-contributes.md#reading-the-independent-residue-classes-from-the-subset-sums)

## The permutation of the full list

The argument works at any width $a$ and in any field with $x\ne0$. List the old positions class by class. For $0\le r<g$ put $l_r=1+\lfloor(a-1-r)/g\rfloor$ and $c_r=\sum_{h<r}l_h$. Send the old position $r+gi$ to the new position $c_r+i$, for $0\le i<l_r$. These blocks partition all $a$ new positions. Within one block the old and new powers are $x^r y^i$ and $y^{c_r}y^i$.

Take any two words with the same sum at $x$. Independence of the class subtotals implies equality within each class separately. Multiplying the class equalities by $y^{c_r}/x^r$ and adding gives equal sums at $y$ after the permutation. In particular the partition of the binary words at $x$ refines the partition at $y$. This also holds after restricting the words to any selection of positions. The permutation preserves cardinalities and maps the empty word to itself, so the sum of nonempty weights in each old fiber is at most the sum in its containing new fiber. This proves both assertions about selections, including those with nonempty subsets of sum zero. It also proves $|\Sigma_a(x)|\ge|\Sigma_a(y)|$ for the two ordinary subset-sum sets.

Put $l=\lceil a/g\rceil$. Every minimal zero subword in the original list is contained in one class. Dividing its spacings by $g$ gives a minimal zero subword among the first $l$ powers of $y$. Conversely the longest class, starting at position zero, contains every such subword. Thus the spacings for $y$ at width $l$ already have gcd one. These words remain minimal at width $a$, since minimality tests only their own subwords. This gives $g_a(y)=1$.

For a finite example take the prime $p=227^4-227^2-1=2655186311$. Here $n=32$, $a=5$, $x=227$ and $y=x^2=51529$ are both eligible, as can be checked by raising each to the exponents $1$ through $31$. The relation $x^4=x^2+1$ lies in the even positions. The even class has seven sums and the odd class has four. Enumerating the 32 binary words gives 28 distinct sums at $x$, so the two classes are independent and $g_5(x)=2$. At $y$ one has $y^2=y+1$ and hence $g_5(y)=1$. Its five positions give 20 distinct sums. The largest dissociated selections have sizes four at $x$ and three at $y$.

## When the resulting order falls below the cutoff

For every sufficiently large $p$, if $y$ has order $R<n$, the original list at $x$ admits at least $0.2925a$ positions with distinct subset sums. For this claim let $\alpha$ be the nontorsion algebraic unit lifting all signed equalities through width $a$ at the eligible $x$, and let $\beta=\alpha^g$. Its degree $d$ is at most $a$. Its reduction at the prime in question is $y$. The nonzero integer norm of $\beta^R-1$ is divisible by $p$, so
```math
       \ln p\le d\ln2+R\ln M(\beta),\qquad
       \ln M(\beta)\ge \frac{\ln p-a\ln2}{n-1}
                        \ge \ln2-o(1).
```
The bounds are uniform in the prime and the input. Each class of length $l_r$ at $x$ has precisely the native binary partition at $\beta$ through that length. Indeed its word differences after scalar division have the form $P(x^g)$ with $g\deg P<a$. The integer-amplification bound on signed supports gives $D_{l_r}(\beta)\ge0.2925l_r$ uniformly at every length when $\ln M(\beta)\ge\ln2-o(1)$. Explicitly its twofold amplification at squared measure $16-o(1)$ gives a fraction strictly larger than $0.585$ before division by two. The independent classes allow all of these selections to be retained together. [Signed transfer](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix) · [Numerical signed-support bound and twofold amplification](how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md#a-bound-using-just-the-finite-order)

Consequently, for every fixed $0<\delta\le0.2925$ and at **each** sufficiently large prime, a failure of the fraction $\delta$ among eligible inputs is equivalent to a failure at an eligible input with $g_a=1$. This applies to either $B_a$ or $D_a$. There is no loss in the threshold or change in the length at that prime. In particular the minimum over eligible inputs and the minimum over eligible colliding inputs with $g_a=1$ agree after both are capped at $0.2925a$ (use $a$ for an empty minimum).

## Which orders can witness a strict weighted failure

For any fixed $0<\delta<1$, a strict weighted failure at even one eligible input propagates to an element $x$ of odd squarefree order above $p^{1/2+h}$ on a positive proportion of the primes in each sufficiently large dyad, for some fixed $h>0$. Apply the full-list permutation there. The order of $y=x^g$ is still odd and squarefree and is at least $`\mathop{\mathrm{ord}}(x)/g>p^{1/2+h}/a>\sqrt p`$. Thus for **every** such $\delta$ a strict failure forces full-width failures with $g_a(y)=1$ at these high orders and at the same fraction. The problem remaining in this reduction is to obtain a uniform positive fraction on the lists with $g_a=1$. [Positive-proportion propagation of the original weighted threshold](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md#positive-density-primes-with-a-prescribed-set-of-inverse-indices)
