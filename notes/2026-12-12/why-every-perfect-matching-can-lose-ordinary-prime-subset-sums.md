# Why every perfect matching can lose ordinary prime subset sums

Let $`p`$ be prime and $`n=2\lfloor(\log_2p)/2\rfloor`$. Let $`S_n(x)`$ denote the unrestricted binary sums on the first $`n`$ powers of $`x`$. For a perfect matching $`M`$ of the **positions**, let $`S_M(x)`$ be the residues attained by selecting precisely one site from each of its pairs. Even after optimizing over all such matchings, there are high-order inputs with a strictly positive loss in the exponential rate, at rates below the capacity bound of one bit per pair.

Let $`\lambda=1.17628\ldots`$ be Lehmer's Salem number. For every $`\eta>0`$ there exist $`a\in[\log_2\lambda,\log_2\lambda+\eta)`$, $`c>0`$ and a set of primes of positive relative natural density such that at every sufficiently large prime in the set there is an $`x`$ of order $`>p^{1/3}`$ for which

```math
 |S_n(x)|=p^{a+o(1)},\qquad
 \max_{M}|S_M(x)|\le p^{-c}|S_n(x)|.
```

Here $`a`$ can always be chosen below $`1/2`$. At primes with even $`\lfloor\log_2p\rfloor`$ this is precisely the original width. At odd widths the same conclusion holds on leaving one position unpaired and allowing either bit there. Thus the failure of exact exponent recovery is simultaneous for every permissible matching at one ordinary multiplier. The estimates concern a fixed positive rate and permit first-order agreement of exponents as that rate tends to zero. [Degree-free comparison for average matching collisions](what-a-random-perfect-matching-retains-from-ordinary-binary-collisions.md)

## A product of independent power lanes

More generally take any fixed nontorsion algebraic unit $`\beta`$ with $`h(\beta)=\lim_m m^{-1}\log |S_m(\beta)|<\log2`$. Fix a large integer $`l`$ with $`K=|S_l(\beta)|<2^l`$. For each allowed width $`n`$, choose the largest prime $`t\le n/l`$. The prime number theorem gives $`t\sim n/l`$ at fixed $`l`$. Write $`n=lt+s`$, with $`0\le s=o(t)`$. For large $`n`$, the residue classes of the exponents modulo $`t`$ give $`t-s`$ lanes of length $`l`$ and $`s`$ of length $`l+1`$.

For all sufficiently large $`t`$, $`T^t-\beta`$ is irreducible over the fixed field $`K_0=\mathbb Q(\beta)`$. Indeed a proper monic factor of degree $`j<t`$ gives the product $`v`$ of its roots in $`K_0`$ with $`v^t=\beta^j`$. Bézout then gives a $`t`$th root of $`\beta`$ in $`K_0`$. It would be a nontorsion unit of absolute logarithmic height $`h_{\rm Weil}(\beta)/t`$, precluded by fixed-degree Northcott finiteness as $`t\to\infty`$. For a root $`u`$ of $`T^t-\beta`$, the powers through $`u^{t-1}`$ therefore form a basis over $`K_0`$. The distinct occupied endpoints are in bijection with the full Cartesian product of the lane endpoints, to which we give the uniform product measure. Thus their number is

```math
 A_n=K^{t-s}|S_{l+1}(\beta)|^s
       =\exp\!\left((n/l)\log K+o(n)\right).
```

Take any matching on the positions and project it to a multigraph on the lanes, allowing loops. Each lane is incident to at most $`l+1`$ position-pairs. Select an edge, remove all edges incident to its one or two lanes, and continue greedily. Each selected edge removes at most $`2(l+1)`$ edges, so at least $`n/[4(l+1)]`$ selected edges have disjoint lane sets. With one free position replace $`n`$ by $`n-1`$ in the numerator.

A selected edge forbids a positive fraction of the lane endpoint tuples, uniformly over its location. At an individual site choose a real linear functional on $`K_0\otimes_\mathbb Q\mathbb R`$ which is negative on its site vector and nonzero on all other site vectors in that lane. Its unique maximizing word has zero at the specified site, and the resulting endpoint has no other representing word. When two sites belong to one lane, their two vectors are linearly independent: a real proportionality between rational coordinate vectors would make some nonzero power of $`\beta`$ a rational unit and hence $`\pm1`$. A functional negative on both and generic elsewhere therefore supplies a uniquely represented endpoint with both bits zero. Complementing every bit produces a second uniquely represented endpoint with the specified bit or bits all one. For an edge meeting two lanes impose these choices in each lane. Both the all-zero and the all-one endpoint patterns on that edge preclude choosing exactly one of its sites. For $`B=|S_{l+1}(\beta)|`$, their total probability under uniform lane endpoints is at least $`2/B^2`$, also for a loop. The disjoint lane sets make the forbidden events independent, so simultaneously for every matching

```math
 |S_M(u)|\le A_n(1-2/B^2)^{(n-1)/(4(l+1))}.
```

For a positive real $`\beta`$ one may simply use each lane's minimum and maximum endpoints. The linear-functional argument covers all signatures.

## Transfer at the natural prime width

On a dyad $`X<p\le2X`$ there are at most two possible even widths, hence at most two choices of $`t`$. Choose one representing binary word for every native endpoint. A difference between two representatives is a nonzero algebraic integer in degree $`d t`$ for $`d=[K_0:\mathbb Q]`$. At every embedding its modulus is at most $`n\max(1,M(\beta))^{n/t}`$. The log absolute norm is therefore $`O_{\beta,l}(n\log(2+n))`$, so each pair contributes at most $`O_{\beta,l}(\log(2+n))`$ rational prime divisors in the dyad. If $`a=(\log_2K)/l<1/2`$, testing all $`A_n^2=X^{2a+o(1)}`$ pairs excludes $`o(X/\log X)`$ primes and gives exact injection at every remaining scalar reduction. More generally for any $`a<1`$ discard primes on which more than $`A_nX^{-\epsilon}`$ pairs have a norm divisible by $`p`$, with $`0<\epsilon<1-a`$. The pair count divided by this threshold is $`X^{a+\epsilon+o(1)}`$. At a retained prime at least $`(1-X^{-\epsilon})A_n`$ distinct reductions remain by deleting at most one representative per colliding pair. Every matching's reduced image is bounded above by its native size regardless of these possible collisions.

Take the primes splitting completely in the normal closure of $`K_0`$, a fixed set of positive density by Chebotarev. Among these, the primes where some scalar reduction of $`\beta`$ has order at most $`(2X)^{1/3}`$ divide the product of the nonzero norms of $`\beta^j-1`$ through that exponent. Its log absolute value is $`O_\beta(X^{2/3})`$, so these primes have density zero. For each possible $`t`$, Brun–Titchmarsh discards only $`O(X/(t\log(X/t)))=o(X/\log X)`$ primes with $`p\equiv1\pmod t`$. At the remaining primes any scalar root $`y`$ of $`\beta`$ has a unique $`t`$th root $`x\in\mathbb F_p^\times`$, since raising to $`t`$ is a bijection. The minimal polynomial of $`u`$ is the minimal polynomial of $`\beta`$ at $`T^t`$, so $`x`$ is a scalar reduction of $`u`$, of order at least that of $`y`$. The dyadic density-zero bounds also hold for initial subintervals of these dyads by domination by the whole dyad. This proves the assertion at positive relative natural density, and the same proof works directly at the odd width when one site is unpaired. [Fixed-field prime and order sieve at varying radical degrees](where-reversal-matchings-lose-exponential-growth-near-the-plastic-number.md#transfer-at-the-logarithmic-prime-width) · [Chebotarev's theorem](https://www.jmilne.org/math/CourseNotes/ANTc.pdf#page=149) · [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

Finally $`|S_l(\lambda)|\asymp_\lambda\lambda^l l^8`$, so $`a\to\log_2\lambda`$ from above as $`l`$ tends to infinity. The lower sign follows from subadditivity, which identifies the limiting rate with the infimum. The comparison above takes $`l`$ fixed before passing to primes. For a concrete permissible loss one may use $`c=-\log(1-2/B^2)/(8(l+1)\log2)`$. If the infimum of the ordinary binary rates of nontorsion units is zero, the same construction at those fixed units gives strict matching losses at arbitrarily small fixed positive ordinary rates. [Fixed-source Salem support estimate](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)
