# The first extra bit in two mixed binary rows

## A strict gain before the two rows overlap heavily

Write $`S_j(z)`$ for the binary subset sums of $1,z,\ldots,z^{j-1}$. Put

~~~math
               w=\sqrt2,\qquad \lambda=2+w,\qquad
               \rho=\lambda\exp(1/100000).
~~~

In the [prime stride test](rounding-the-number-of-independent-binary-rows.md#an-integer-from-two-ordinary-counts), let $d$ be the degree of the unit $\beta$ lifting $x^Q$. Thus $Q$ is prime, $2\le Q\le\exp(\sqrt m)$, the prime $p$ has $2Qm$ bits, $x$ has order above $\sqrt p$, and $`B_j=S_j(x^Q)`$ satisfies $`|B_t|\le2^{t/150}`$ at $t=\lfloor\sqrt m\rfloor$.

**Theorem.** For every sufficiently large $m$, simultaneously for $1\le i\lt Q$ and $1\le j\le 2d/3$,

~~~math
                 |B_j+x^i B_j|\ \ge\ \rho^j,
                  \qquad |B_j|=2^j .                               \tag{1}
~~~

This includes $e=1$, where every pair of rows eventually collides in the test. At any fixed pair of rows the first length with count below $\rho^j$ must exceed $2d/3$. This concerns the first drop below a specified exponential rate. A single collision may occur earlier.

The constant $\lambda$ is [sharp for general rational functions](../2026-12-09/the-sharp-expansion-of-two-binary-lanes-at-square-root-strides.md#an-indeterminate-and-one-rational-function). We show that the only possible obstructions to a strict uniform improvement are signed monomials, signed binomials and their reciprocals, allowing monomial shifts. The gain comes from retaining a third possible assignment of bits at some coefficients where two assignments already suffice for $\lambda$.

## From the prime to a single rational function

By [exact reduction of the full binary partition](rounding-the-number-of-independent-binary-rows.md#a-common-field-and-exact-reduction-for-the-full-word), work over the number field with $\alpha$ reducing to $x$, $\alpha^Q=\beta$, and $\ln M(\alpha)\le (\ln 2)/150$. The nontorsion unit $\alpha$ is conjugate to its inverse by [Smyth's nonreciprocal bound](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7). There is no signed trinomial relation at $\alpha$. Indeed after removing a monomial, subtract from the trinomial its reversal with sign chosen to cancel the two ends. A nonzero result forces torsion or has only one term. An identically zero result gives $1\pm T^a+T^{2a}$ up to sign, also impossible.

We need an elementary bound on a list of $n$ rational vectors partitioned into two internally independent lists. If the total rank is $n-r$, the subset sum count is at least

~~~math
                            2^{n-2r}3^r .                            \tag{2}
~~~

Induct on $n$. For $r=0$ this is immediate. Otherwise choose a vector $v$ occurring in a dependence and delete it. The remaining subset sums give at least $2^{n-2r+1}3^{r-1}$ points by induction. Adding their translate by $v$ to the union gains at least one new point on each occupied line parallel to $v$, by finiteness. To count lines, project the remaining vectors modulo $\mathbb Q v$. The list originally containing $v$ stays independent after removing $v$. The other list loses at most one rank, so we can delete zero or one dependent column there without changing the total projected rank $n-r-1$. The projected list after this deletion has either $n-1$ entries and nullity $r$, or $n-2$ entries and nullity $r-1$. Both induction bounds are at least $2^{n-2r}3^{r-1}$. This proves (2).

Set $u=\alpha^i$ and let $`V_j`$ be the rational span of the first $j$ powers of $\beta$ starting with one, and their multiples by $u$. The two lists are internally independent for $j\le d$. If $`\dim V_j\ge d`$, (2) gives (1) since $2j-d\le j/2$ and $2\sqrt3>\rho$.

Suppose now that $`\dim V_j\lt d`$. The increments of $`\dim V_l`$, starting at $`V_0=0`$, are nonincreasing because multiplication by $\beta$ maps successive quotients onto the next ones. A zero increment implies stability under $\beta$ and hence dimension at least $d$. Thus up to $j$ the increments consist of twos followed by ones. If they are all twos the count is $4^j$. Otherwise write $s$ for the number of twos. Take a nonzero relation

~~~math
            P(\beta)+u D(\beta)=0,\qquad
             \max(\deg P,\deg D)=s .
~~~

Both polynomials are nonzero since $s\lt d$. The first $j-s$ polynomial shifts of this pair are independent and span all relations at length $j$ by the dimension count. Consequently the entire partition of the two rows agrees with that at the indeterminate $T$ and rational function $f=-P/D$. Every native relation is a formal one by the span statement, and the converse follows by evaluation since $D(\beta)\ne0$.

The function $f$ cannot be a signed monomial since $i$ is nonzero modulo $Q$. A signed binomial times a monomial, or its reciprocal, would give a signed trinomial relation at $\alpha$ with distinct exponents, after clearing the denominator and any negative exponents. This excludes all exceptions to the following lemma.

## Two delayed coefficients

**Lemma.** Take $f\in\mathbb Q(T)^\times$ outside the list

~~~math
              \pm T^a,\qquad \pm T^a(1\pm T^b)^{\pm1}
                              \qquad(a\in\mathbb Z,\ b\ge1).
~~~

Then for every $j\ge1$,

~~~math
                     |S_j(T)+fS_j(T)|\ge\rho^j .                    \tag{3}
~~~

Consider the formal Laurent series of $f$ at zero. Translating the output by complementing bits allows a sign change on either input. Interchanging the two inputs and scaling the output replaces $f$ by $1/f$. If the leading coefficient of $f$ is different from both signs, all $4^j$ pairs are distinct, by the first differing bit position after aligning the leading exponents. Otherwise write $f=T^a R$ with $R(0)=1$. At the first nonconstant term put

~~~math
          Z=R-1=cT^k+\cdots,\qquad k\ge1,\quad c\ne0 .
~~~

When $c=\pm1$, there is a second nonzero term $bT^{k+l}$ of $Z$, $l\ge1$, since the binomial is excluded. If $l=k$ and $b=1$, invert $f$ before proceeding. The coefficient at $2k$ then becomes $c^2-b=0$, the coefficient at $k$ changes sign, and another nonzero term still exists by exclusion of the inverse binomial. Hence when $l=k$ we can assume $b\ne1$.

After a common shift, there are $`N=\max(0,j-|a|)`$ consecutive sites at which both inputs start a bit. Label these $0,\ldots,N-1$. There are $j-N$ single bits on each side if $N>0$. When $N=0$, the coefficients through the end of the earlier input determine its bits successively. Subtracting that input then determines the later one. Assume $N>0$. A pair of bits $X,Y$ at a shared site contributes $X+RY$ relative to that site. A single bit contributes either $X$ or $RY$. Read coefficients in increasing order, including later sites with no fresh bits when necessary.

A history fixes a prefix of output coefficients. We keep a collection of independent choices among assignments giving that prefix. Every retained assignment involves actual input bits. When a choice is resolved, its later contributions are known. In addition to fixed contributions we keep the following choices, with their indicated weights. The weight of a history is the product of the weights of its choices.

* An ordinary unresolved bit has weight $w$. It arises at a shared site by keeping $X+Y=1$, and contributes the unknown term $YZ$ relative to that site. It first affects the output $k$ sites later.
* In the case $c=\pm1$ we sometimes keep three assignments, with weight $W=w+1/128$. Relative to the site where they are kept, their unknown contribution is
  ~~~math
                  YZ+B Z',\qquad Z'=cT^{-k}Z-1,\qquad
              (Y,B)\in\{(0,0),(1,0),(0,1)\}.                        \tag{4}
  ~~~
  The two leading delays are $k$ and $l$. If one variable is fixed before the other arrives, a remaining free $Y$ has ordinary weight $w$ and a remaining free $B$ has weight $v=17/16$.

Here and below a variable arrives when its first nonzero coefficient is read. We specify the rule generating (4) and the schedule before estimating the number of outputs.

## The choices to keep

At a shared site, first suppose all arriving variables are independent bits. If their possible contributions give $s$ distinct shifts, use each of those shifts plus one as an output, fixing one assignment of the arriving variables for that shift and keeping the new $Y$ unresolved. Also use the smallest shift and the largest shift plus two, fixing the new bits at zero and at one respectively. All $s+2$ outputs are distinct and the sum of the new weights is $2+sw$, omitting factors untouched by the step. At a single-bit site or a site without fresh bits take one assignment per distinct output, resolving all arrivals. There are at least $s+1$ or $s$ such outputs respectively.

For one ordinary arrival and $c=\pm1$, the shifts are zero and one after translation and possibly complementing the arriving bit. At selected shared sites upgrade the branch with translated output one. The two choices at old shift zero and $X+Y=1$ can be joined by the third choice at old shift one and $X=Y=0$. Relative to the choice at old shift zero with $Y=0$, changing the old bit changes its series by $cT^{-k}Z$ and removes the contribution of $X=1$. This proves (4). The old bit was independent and is consumed by the new choice, so independence from the other choices persists.

When $c=\pm1$ and $k\le N/2$, schedule upgrades on a set $I\subseteq[k,N)$ of integers with

~~~math
                  |I|\ge (N-k)/11
~~~

by forbidding the positive distances among $`k,l,|k-l|,2k,k+l`$. Indeed greedily choosing a site and deleting it and its at most ten neighbors suffices. For each $s\in I$ the three sites $s,s+k,s+l$ are disjoint from those for every other scheduled site. Also $s-k$ is an ordinary shared site with no arrival from a scheduled choice. At $s$ upgrade only if an ordinary bit arrives. At $s+k$ no other ordinary bit can arrive if the upgrade branch (4) was taken, since only the site $s$ could have supplied one. At $s+l$ with $l\ne k$ there may also be one ordinary arrival.

There are no upgrades for $k>N/2$ or $c\ne\pm1$. For $c\ne\pm1$ we have another gain. With one old bit arriving, the two translates of $`\{0,1,2\}`$ by shifts differing by $c$ give at least five outputs. Keep the usual two unresolved branches and at least three resolved branches.

## Checking the weights through both delays

At an ordinary shared site without an arrival, or with one ordinary arrival, the factor multiplying total weight is at least

~~~math
                      2+w=(2+2w)/w=\lambda .
~~~

A scheduled upgrade with an arrival gives factor $\lambda+1/(128w)$. The gain with $c\ne\pm1$ and an arrival is larger. In either case the factor is at least $\lambda(1+1/1000)$.

The required factors at a shared, single-bit and empty site are respectively $\lambda,2,1$. We verify them for all arrivals, using local weights only. An ordinary bit alone meets the latter two requirements by $3\ge2w$ and $2\ge w$.

* An independent $B$ from (4) alone, or together with one ordinary bit, gives at least two or three shifts respectively. The shared-site bounds are $2+2w\ge\lambda v$ and $2+3w\ge\lambda wv$. At single-bit sites use $3\ge2v$ and $4\ge2wv$. At empty sites use $2\ge v$ and $3\ge wv$.
* When $l=k$, the three shifts in (4) are distinct since their coefficients are $0,c,cb$ with $b\ne1$. There is no other arrival. The bounds $2+3w\ge\lambda W$, $4\ge2W$, $3\ge W$ suffice.
* When $k\lt l$, resolve $Y$ in (4) first. Use the ordinary rule with that arrival. In at least one of the selected extreme branches $Y=0$, leaving $B$ free with weight $v$. Thus at a shared site the output weight is at least $2+2w+v-1\ge\lambda W$. At a single-bit or empty site $3\ge2W$ and $2\ge W$ already suffice.
* When $l\lt k$, first use $B=0$, leaving the ordinary choice of $Y$ free with weight $w$. This meets the required factor relative to that weight, including when one additional ordinary bit arrives. With $B=1$ and $Y=0$ there is at least one further output since a nonzero translate of a finite nonempty set cannot be contained in the set. Here the ordinary shared-site rule with zero or one ordinary arrival uses **every** possible output since $c=\pm1$. Keep one resolved assignment on this further output. Writing $L$ for the required factor and $`u\in\{1,w\}`$ for the other arriving weight, we have $Luw+1\ge LuW$, as needed.

Thus the required factors hold regardless of the order in which the two delays occur. After the input ends continue through the last possible arrival, including ordinary ones. This finite stopping time can be taken the same on all paths, with final weights one. Distinct branches have different output prefixes at their first separation.

## Accumulating a strict gain

At each step choose a child with probability proportional to its weight. Write $`M_s`$ for the sum of child weights divided by the current weight at the site $s$. The number of leaves equals $`\mathbb E\prod_s M_s`$, by multiplying the transition probabilities along each path. Its logarithm is at least $`\sum_s\mathbb E\ln M_s`$ by Jensen.

First suppose $k\le N/2$. When $c=\pm1$ use the schedule above. For $c\ne\pm1$ take all sites in $[k,N)$ for the gain. At each such site $s$, an ordinary bit arrives with probability at least $1/4$. Indeed at $s-k$ an ordinary unresolved branch is created with conditional probability at least $1/4$, whether there is an arrival there or not. The weights of the unresolved branches are $w$ out of $2+w$, or $2w$ out of at most $4+2w$. This choice is untouched until $s$. There are at least $N/22$ gain sites. Thus the expected log gain above the required factors totals at least

~~~math
                   (N/88)\ln(1+1/1000)>N/100000 .
~~~

For $k>N/2$, at least $N/2$ shared sites create, with probability at least $1/4$ each, an ordinary choice whose arrival is after the shared sites. These arrivals are at distinct sites. Each such arrival gives a factor above the required one by a ratio at least $3/(2w)$, using also $2/w\ge3/(2w)$ at empty sites. This yields an even larger expected log gain.

The leaf count is therefore at least $4^{j-N}\lambda^N\exp(N/100000)\ge\rho^j$. This proves (3), and hence (1). The argument leaves open the exclusion of a collision at the full length $m$ for a fixed stride.
