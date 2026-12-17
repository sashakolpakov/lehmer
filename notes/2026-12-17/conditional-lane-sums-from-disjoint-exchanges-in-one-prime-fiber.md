# Conditional lane sums from disjoint exchanges in one prime fiber

For a prime $`p`$, put $`n=\lceil\log_2p\rceil`$. Take $`x\in\mathbb F_p^\times`$ of order at least $`n`$. The binary endpoint is $`T(v)=\sum_{i<n}v_ix^i`$, and $`Y`$ denotes the number of its values on the entire cube. In a nonempty full fiber $`F=T^{-1}(y)`$ take the uniform distribution and write $`r=\ln(2^n/|F|)`$. For an integer $`q\ge2`$ and a residue class $`j\bmod q`$ write $`Z_j(v)=\sum_{i\equiv j\bmod q}v_ix^i`$, with $`0\le i<n`$.

Suppose a signed polynomial $`W(T)=\sum_{i\in S}\sigma_iT^i`$, with $`\sigma_i\in\{-1,1\}`$, $`\min S=0`$, $`|S|=w`$, and $`\max S\le(1-\delta)n`$ for $`0<\delta\le1`$, satisfies

~~~math
 W(x)=0,\qquad c_j=\sum_{i\in S,\,i\equiv j\bmod q}\sigma_i x^i\ne0 .
~~~

Let $`b`$ be the largest cardinality of a set of the $`n`$ positions on which all binary subset sums are distinct. Define $`\rho=2^{1-w}`$ and $`K_0=\delta n/[q(w(w-1)+1)]`$. For every list of at most $`L`$ possible values of $`Z_j`$,

~~~math
 \Pr_F\{Z_j\text{ belongs to the list}\}
 \ \le\ \exp(r-\rho K_0/8)+L\,2^{-\rho K_0 b/(4n)}.                  \tag{1}
~~~

The same bound permits a different list for each orbit of the exchanges constructed below, including a list chosen after observing all bits outside the selected patches.

For example take $`q=2`$, $`w\le8`$ and span at most $`n/2`$. If on a largest fiber one parity sum takes at most $`n^{100}`$ values and the relation changes that parity sum, then $`Y>\exp(n/466944)`$ at every sufficiently large eligible prime. Indeed $`K_0\ge n/228`$ and $`\rho\ge1/128`$. The all-prime bound $`b\gg n(\ln\ln n/\ln n)^3`$ makes the second term in (1) tend to zero. If $`\ln Y\le n/466944`$ then $`r\le\ln Y\le\rho K_0/16`$ and the first term tends to zero too. For arbitrary fixed $`q,w,\delta`$, the same argument gives $`\ln Y>\rho K_0/16`$ when a list of size $`\exp(o(b))`$ predicts the lane sum on a largest fiber with probability bounded below. [Dissociated positions at every eligible prime](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#a-tail-estimate-from-a-dissociated-subset)

## Exchanges within the conditioned fiber

There are at least $`\delta n/q`$ multiples $`h`$ of $`q`$ such that $`0\le h`$ and $`h+S\subset[0,n)`$. Choose a maximal collection of disjoint translates. Each selected translate rules out at most $`w(w-1)+1`$ starts, including its own, since intersection requires the start difference to lie in $`S-S`$. The collection therefore has $`K\ge K_0`$ patches.

On each patch, exchange the pattern with ones exactly at the positive coefficients and the pattern with ones exactly at the negative coefficients, fixing all other patterns. The two patterns have equal full endpoints and their lane endpoints differ by $`c_jx^h`$. All these involutions commute and preserve every full fiber. A patch is active if it has one of those two patterns. Under uniform unconditioned bits their activity indicators are independent Bernoulli variables of mean $`\rho`$. The Chernoff bound makes the probability of fewer than $`\rho K/2`$ active patches at most $`\exp(-\rho K/8)`$. Conditioning on $`F`$ increases this upper bound by at most $`e^r`$.

On each orbit the orientations of the active patches are independent fair choices under uniform sampling from $`F`$. Let $`I`$ be the set of active starts in the orbit, with $`|I|\ge\rho K/2`$. Fix a dissociated mask of size $`b`$ in $`[0,n)`$. Its integer translates through $`1-n,\ldots,n-1`$ cover every position exactly $`b`$ times. Some translate therefore contains at least $`b|I|/(2n-1)\ge b\rho K/(4n)`$ members of $`I`$. The corresponding powers are dissociated since translation multiplies them all by the same nonzero scalar. Conditional on all other orientations, these choices give distinct values of $`Z_j`$ with equal probability, since $`c_j\ne0`$. This proves (1). The argument works with arbitrarily spaced nonzero sites in the observed relation.

## A restriction on the remaining uniform-growth problem

Put $`g=(\ln Y)/n`$ and $`\epsilon(g)=\exp(-g^{-1/3})`$. For the full uniform bound $`g\ge c>0`$ at all sufficiently large eligible primes, it suffices to prove it at the following multipliers on a density-one set of primes:

* The order lies in $`(\sqrt p,(p-1)/2]`$.
* On **every** largest fiber, for every $`2\le q\le g^{-1/2}`$ and every $`1\le k<q`$, the joint distribution of any $`k`$ of the lane endpoints satisfies
~~~math
    \max_{\mathbf z}\Pr_F\{(Z_{j_1},\ldots,Z_{j_k})=\mathbf z\}
        \le Y^{-k(1-\epsilon(g))}.                                      \tag{2}
~~~

In particular this restriction only uses deterministic residue classes of positions. The almost full joint min-entropy in (2) is required even when all but one lane are specified.

To prove sufficiency, failure of the full bound supplies nontorsion units of arbitrarily small $`H=\ln M(\alpha)>0`$ by the all-prime inverse. They can be chosen power-stable, meaning that distinct conjugates do not have a root of unity as their quotient. Indeed partition the conjugates by having a torsion quotient and multiply the conjugates in each class. Galois symmetry makes the products one orbit, their Mahler measure is unchanged, and products from distinct classes still have nontorsion quotient. Fix such an $`\alpha`$ of degree $`d`$ before increasing the width. Then $`\alpha^q`$ has degree $`d`$ and log measure $`qH`$ for every $`q`$. [All-prime inverse and order restriction](xor-doubling-and-bitwise-intersections-in-an-ordinary-prime-fiber.md) · [Power-stable descent](a-uniform-gap-from-the-index-of-frobenius-in-the-residual-unit-group.md#from-the-common-exponent-to-a-gap-in-every-degree)

Use independent native fair bits at $`\alpha`$. For the whole word the embedding lattice bound gives $`Y_n(\alpha)\le C_\alpha(1+n)^d e^{nH}`$. The maximum-atom estimate at width $`m`$ for a unit of sufficiently small log measure $`h`$ is $`\exp[-mh(1-Ce^{-c/h})]`$ with absolute constants. In particular $`H/2\le g\le H+O_\alpha(\ln(2n)/n)`$ at all sufficiently large native widths for fixed small $`H`$. Apply the same maximum-atom estimate to each lane with base $`\alpha^q`$ and length at least $`n/q-1`$. [Native peak estimate, equation (5)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

Fix a total endpoint $`y`$, specify $`k`$ lane values, and choose one additional lane. Condition on all bits outside these $`k+1`$ lanes. To realize the event, the first $`k`$ lanes must take their specified values and the total endpoint forces a single value on the additional lane. Independence thus bounds the joint probability by the product of the $`k+1`$ peak bounds. A largest total fiber has probability at least $`1/Y`$. Dividing by this probability yields

~~~math
 -\ln\max_{\mathbf z}\Pr_F\{(Z_{j_i})_{i=1}^k=\mathbf z\}
 \ge (k+1)(n-q)H(1-Ce^{-c/(qH)})-ng.                                 \tag{3}
~~~

For $`q\le g^{-1/2}`$ one has $`qH\le\sqrt{2H}`$. Consequently $`Ce^{-c/(qH)}=o(\exp[-(2/H)^{1/3}])`$ as $`H\downarrow0`$, uniformly in these $`q`$. Fix $`H`$ sufficiently small and then $`n`$ large enough that $`g\le H+O_\alpha(\ln(2n)/n)`$ can absorb the finite-width error in (3). More precisely the relative loss in replacing $`(1-q/n)H(1-Ce^{-c/(qH)})`$ by $`g`$ is at most $`\epsilon(g)/2`$ for all such $`q`$, since $`\epsilon(g)\ge\exp[-(2/H)^{1/3}]`$. Now $`k+1\le2k`$, giving (2).

At every sufficiently large scalar reduction of this fixed $`\alpha`$, the entire partition of the natural-width cube is identical to the native partition. Otherwise a signed difference of degree below $`n`$ with a new modular zero would give a nonzero integral norm bounded by $`n^d e^{nH}<p`$ and divisible by $`p`$. The same applies to the masked differences, so joint lane probabilities agree exactly. A positive lower proportion of primes admit such reductions with order in the displayed interval. Thus any absolute positive growth bound on the restricted class would contradict arbitrarily small fixed $`H`$. A proof of that bound for all the remaining multipliers is open. [Positive proportion in the order interval](xor-doubling-and-bitwise-intersections-in-an-ordinary-prime-fiber.md)
