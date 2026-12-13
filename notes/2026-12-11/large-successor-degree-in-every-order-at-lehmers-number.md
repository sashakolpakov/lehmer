# Large successor degree in every order at Lehmer's number

Let $`\lambda=1.176280818\ldots`$ be Lehmer's Salem number and set $`\alpha=-\lambda`$. There are positive zero words on $`N`$ of the first $`N+10`$ powers of this one unit with the following property. For every integer $`k\ge1`$ there is a fixed part-size cap $`s_k`$ such that, in **every ordering** of the occupied sites, all but $`O_k(1)`$ sites have at least $`k`$ distinct neighbors. A pair counts only when its sites are consecutive within one part of a **complete** partition of this very word into primitive zero sums of size at most $`s_k`$. Each such part can also be required to have physical span at most $`s_k+10`$ in the exhibited partition. The same word works for all choices of $`k`$ once its width is large enough.

Consequently the minimum over orderings of the mean directed successor degree tends to infinity for any preassigned cap $`s(N)\to\infty`$. In contrast, the number of full primitive partitions has a bounded exponential rate per site at this fixed unit. The rate of its ordinary binary sums is the fixed positive number $`\ln\lambda`$. Arbitrarily high successor degree in every ordering thus occurs at high-order reductions of one explicit unit. The cap needed for a prescribed degree can grow with that degree. [Lehmer's polynomial](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey0814.pdf#page=5) · [Necessary mean-degree bound, PR #1333](https://github.com/1337isnot1337/solved-conjectures/pull/1333)

## A dense binary zero word with movable boundaries

The minimal polynomial of $`\alpha`$ is

```math
 P(X)=1-X+X^3-X^4+X^5-X^6+X^7-X^9+X^{10}.
```

Its nonzero coefficients alternate, starting and ending with one. For $`L\ge10`$ put $`W_L(X)=P(X)(1+X+\cdots+X^{L-1})`$. The initial ten coefficients are partial sums of coefficients of $`P`$, belonging to $`\{0,1\}`$. Its last ten coefficients are their complements. Between them every coefficient is $`P(1)=1`$. Thus $`W_L`$ is binary, returns to zero at $`\alpha`$, occupies exactly $`L`$ sites and includes every index from 10 through $`L-1`$ when this interval is nonempty. In physical width $`L+10`$ it has exactly ten holes. For all $`L,M\ge10`$,

```math
                   W_{L+M}=W_L+X^L W_M .
```

The two summands have disjoint occupied sites, since their coefficients and those of their sum are binary. Thus a boundary may be placed at any chosen index with at least ten sites of length parameter on either side. Every outer segment of parameter at least ten further splits into segments with parameters from ten through nineteen: write the parameter as $`10q+r`$ and use one $`10+r`$ and $`q-1`$ tens.

## A distinguished site with arbitrarily distant partners

We use the native representation theorem that every element of $`\mathbb Z[\lambda]`$ is a sum of distinct Laurent powers of $`-\lambda`$, with all coefficients positive, outside any prescribed finite set of exponents. Its hypothesis $`\lambda^2\lt\sqrt2`$ holds. The proof applies the two real embeddings to the even and odd powers separately and intersects two sets of lattice points of density one. [Precise representation theorem and proof](../2026-12-09/disjoint-nonzero-binary-representations-at-minus-lehmers-number.md#positive-representations-after-forbidding-any-finite-set)

Given an integer $`R\ge1`$, represent $`-1`$ outside $`[-R,R]`$. Choose an inclusion-minimal subset of this representation still summing to $`-1`$. It has no nonempty zero subsum, since deleting one would preserve the target. Adjoining exponent zero gives an all-positive primitive zero word $`E`$ with a distinguished site at zero. A proper zero subsum containing zero would give a smaller representation of $`-1`$. Every other site has physical distance greater than $`R`$ from the distinguished site.

Choose $`k`$ such templates $`E_j`$ in succession. Choose each new exclusion radius greater than the entire span of every preceding template. The physical lengths of edges incident to the distinguished site therefore fall in disjoint intervals for different $`j`$. Write $`D=\max_{j,e\in E_j}|e|`$.

Fix an arbitrary ordering of the occupied sites of $`W_N`$. For each integer $`x`$ with $`D+20\le x\le N-D-20`$, the translates $`x+E_j`$ are all contained in its solid interval. Within the order induced on each template, $`x`$ has at least one neighbor. These $`k`$ neighbors are distinct by the disjoint physical length intervals, regardless of the chosen order.

Each neighbor survives the cap and the requirement of a complete partition. Set $`B=2D+20`$, $`a=x-D-10`$. The central summand $`X^aW_B`$ in the decomposition

```math
          W_N=W_a+X^aW_B+X^{a+B}W_{N-a-B}
```

contains $`x+E_j`$ in its solid interval. The outer parameters are at least ten. After removing the nominated primitive part, the remaining occupied sites of the central summand still sum to zero and hence split into primitive parts. Do the same independently in the ten- through nineteen-site outer summands. All parts have at most $`B`$ sites and span at most $`B+9`$. This proves the theorem with $`s_k=B`$. Summing the undirected degrees and dividing by twice the site count gives mean directed outdegree at least $`k/2-O_k(1/N)`$ in every ordering. Monotonicity in the cap gives the assertion for every diverging $`s(N)`$.

The same construction permits simultaneous choices at separated sites. Decompose the word into consecutive summands of parameter $`B`$, reserving a last summand of parameter from ten through $`B+9`$. Split the last summand into parameters from ten through nineteen. Each full summand admits any one of its $`k`$ nominated parts at its center. The part containing each center recovers the choice, so the number of resulting partitions is at least $`k^{N/B-O(1)}`$. This rate depends on the width $`B`$ needed to realize the alternatives.

## How often the exhibited parts can actually occur

Let $`s`$ be the size of a primitive positive zero word with an internal gap of length $`g`$. The partial sum on the upper side, normalized by the power at its first site, is a nonzero algebraic integer. At the expanding embedding its modulus is at most $`\lambda^{-g}/(1-\lambda^{-1})`$ by the lower side. At the contracting embedding it is at most $`1/(1-\lambda^{-1})`$ by the upper side. At each of the eight unit-circle embeddings use the smaller side, which has at most $`s/2`$ terms. The integral norm is at least one, so

```math
 s\ge 2\exp\!\left(\frac{g\ln\lambda-A}{8}\right),
 \qquad A=2\ln\frac1{1-\lambda^{-1}} .
```

Every nominated template whose distinguished site is isolated to radius $`R`$ has such a gap with $`g>R`$. In any one partition the fraction of all sites serving as distinguished sites of these nominated parts is therefore at most $`\frac12\exp((A-R\ln\lambda)/8)`$. Indeed the templates have distinct spans, every translate has one specified anchor, and parts in the partition are disjoint. The estimate holds also in expectation under any distribution on partitions. It concerns the exhibited alternatives; other parts may witness the same graph edge. Independently, the fixed-source bound for all primitive templates gives $`Z(W_N)\le C_\lambda^N`$ with finite $`C_\lambda`$ independent of the arity cap. [Uniform-in-arity fixed-source partition bound](../2026-12-09/how-many-primitive-factorizations-one-signed-power-word-can-have.md#an-upper-bound-from-the-primitive-returns-beginning-at-one-site)

For these particular words there is also an explicit lower bound independent of the distant templates. A fixed pair of different primitive partitions on a subset of 19 consecutive sites fits on each disjoint 19-site interval in the solid middle. Their contributions vanish separately, so the remaining sites still form a return. This gives at least $`2^{(N-O(1))/19}`$ partitions. Exact enumeration in the integral power basis gives 3, 6, 15, 59 and 207 partitions at parameters 14, 17, 20, 23 and 26 respectively. [The four primitive parts of the 19-site example](sign-patterns-that-exclude-any-return-at-a-fixed-algebraic-unit.md)

## The original finite cyclic reading

At a reducing prime set $`n=\lfloor\log_2 p\rfloor`$ and $`N=n-10`$. Every nonzero signed sum of distinct native powers on these sites has nonzero integral norm of absolute value at most $`n^{10}\lambda^{n-1}\lt p`$ eventually. Thus the full signed zero-subsum family, every primitive partition, and every successor graph above agree at the reduction. Completely split primes have positive density. In a dyad $`[X,2X]`$, primes where any reduction has order at most $`p^{1/3}`$ divide the product of the nonzero norms of $`\alpha^j-1`$ for $`j\le(2X)^{1/3}`$, whose logarithm is $`O_\lambda(X^{2/3})`$. Deleting them preserves the positive density. The same examples at the positive Lehmer number follow by alternating the prescribed signs with exponent parity.

The counts of binary sums at $`\alpha`$ and $`\lambda`$ agree by complementing the odd bits, which changes all readings by the same translation. At fixed $`1<\lambda<2`$ the real binary sums have successive gaps at most one, by iteratively adjoining a translate by the next power. Their range gives at least $`\lambda^n`$ sums. The conjugate-box upper bound gives $`O_\lambda(n^8\lambda^n)`$. Consequently $`h=n^{-1}\ln K\to\ln\lambda`$ along the stated primes. The example separates individual extendibility from joint partition counts at a genuine power list. Obtaining a uniform bound on the latter as $`h\to0`$ remains open.
