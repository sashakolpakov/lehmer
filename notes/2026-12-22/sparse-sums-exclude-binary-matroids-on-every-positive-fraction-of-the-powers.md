# Sparse sums exclude binary matroids on every positive fraction of the powers

Let $`y_i`$ be a list in an abelian group without elements of order two. Call a set of indices **dissociated** if all its binary subset sums are distinct, and write $r(I)$ for the maximum size of such a subset in $I$. A circuit is a minimal set that is not dissociated. Say that $I$ **admits a binary representation** if its dissociated subsets are exactly the independent sets of a matroid represented over $`\mathbb F_2`$. We only ask for independence to agree.

## A finite problem in prime cycles

At an odd $n$-bit prime $p$ let $x$ have multiplicative order at least $n$. Take $`y_i=x^i`$ in the additive group for $`0\le i<n`$, and set

~~~math
 b_x(n)=\max\{|I|: I\subseteq[0,n),\ I\text{ admits a binary representation}\}.
~~~

The following are equivalent.

1. There is an absolute $c>0$ giving at least $\exp(cn)$ distinct binary sums at every sufficiently large input.
2. For some $\eta>0$ and infinitely many bit lengths $n$, at **every** eligible input of that length there is an $I$ of size at least $\eta n$ admitting a binary representation.
3. For some fixed $C,K$ and $\eta>0$, at infinitely many bit lengths, at every eligible input there is a set of at most $C r([0,n))$ group elements whose sums of at most $K$ signed terms, allowing repetitions, include at least $\eta n$ of the powers.

One can restrict the inputs in 2 and 3 to order greater than $p^{1/3}$. A proof of either existence statement is open. The point of 2 is that the positions may be chosen after seeing the entire list, with no intervals or progressions required. In 3 the group elements need not be powers. For 2 it is equivalent to ask that the symmetric difference of every two distinct circuits in $I$ contain a circuit, by [the pivot argument](two-minimal-relations-whose-symmetric-difference-is-dissociated.md#from-the-local-condition-to-a-totally-unimodular-matrix).

Under failure of 1 we obtain inputs with $`b_x(n)=o(n)`$ and $r([0,n))=o(n)$. On these inputs **every** maximal packing by disjoint inclusion-minimal unions of two circuits with dissociated symmetric difference covers $n-o(n)$ positions. Each union has size at most $r([0,n))+2$. Indeed the uncovered positions admit a binary representation. Apply the pivot argument inside each minimal union to find a bad pair inside a maximum dissociated subset plus two positions. By minimality the pair uses the whole union.

## Encoding a binary representation by differences

**Lemma.** For every nonempty $I$ admitting a binary representation there is a set $D$ of at most $1+9r(I)$ elements of the original group with

~~~math
                        y_i\in D-D\qquad(i\in I).                     \tag{1}
~~~

Zero weights may be discarded and we can keep just one representative of each class up to sign. The discarded values follow automatically from (1). The remaining matroid is simple. By the [pivot argument](two-minimal-relations-whose-symmetric-difference-is-dissociated.md#from-the-local-condition-to-a-totally-unimodular-matrix), it is regular. Moreover, on **any restriction** and in the coordinates of **any basis**, it has a totally unimodular representation whose columns express the actual weights as integer combinations of the basis weights. This last assertion matters for counting sums.

Split a restriction of rank $s\ge4$ whenever there is a partition into two parts whose binary spans are proper subspaces meeting in dimension at most two. If their ranks are $a,b$, then $`a,b<s`$ and $a+b\le s+2$. The function $f(s)=\max(1,s-2)$ satisfies

~~~math
                          f(a)+f(b)\le f(s).
~~~

When both ranks are at least three this is the rank inequality. When one rank is smaller use properness of the other and $s\ge4$. Stop at rank at most three or when there is no split. The final ranks $`s_j`$ therefore satisfy $`\sum_j s_j\le3\sum_j f(s_j)\le3r(I)`$ for positive initial rank.

Each final piece is graphic or has at most $`3s_j`$ elements. For rank at most three use simplicity over $`\mathbb F_2`$. For larger rank use [Seymour's decomposition theorem](https://web.math.princeton.edu/~pds/papers/regular/paper.pdf#page=2) as in the [vertical connectivity argument](linear-rank-when-the-dissociated-subsets-of-powers-form-a-regular-matroid.md#detecting-graphic-restrictions-by-rank). A decomposition would give a forbidden split. The ten-element exception satisfies the size bound, and the dual graph for a simple cographic piece has nonisolated vertices of nonloop degree at least three after loops are ignored. Its graphic rank is at most two thirds the number of edges, giving the asserted bound by duality.

Start $D$ with zero. For each piece of size at most $`3s_j`$ include all its weights. For a graphic piece we need at most $`s_j`$ new elements, as follows.

Orient the edges and choose a spanning forest $T$. In forest coordinates the incidence representation is $`[1_T\mid A]`$, with identity on $T$. Here a column of $A$ gives the signed path in $T$ between the endpoints. This matrix is totally unimodular. Indeed, remove one incidence row per component. The maximal minors are zero or signed one by dependence on a cycle and leaf elimination on a forest. The basis change leaves this true, and every nonzero smaller minor can be completed with identity columns. Write $`[1_T\mid B]`$ for the totally unimodular matrix expressing the given weights in the same basis. The supports of $A,B$ agree by the fundamental circuits.

On the bipartite graph of this support put the sign $`B_{te}/A_{te}`$ at entry $(t,e)$. Around each chordless cycle the product of the signs is one. In fact the corresponding square submatrices have just two nonzero permutation terms each. Those terms must cancel in each matrix by total unimodularity. Splitting along chords now gives product one on every cycle. Propagating signs along a spanning forest of the support graph gives

~~~math
                    B_{te}=u_t A_{te} v_e,\qquad u_t,v_e\in\{\pm1\}.
~~~

Assign potential zero to a root in each component of the original graph and prescribe potential increments $`u_t y_t`$ on the oriented forest edges. The increment at any other edge $e$ is then $`v_e y_e`$. Add the nonroot potentials to $D$. Both signs of every difference are available, proving (1).

## Sparse sampling and the size of the set of generators

For $m$ selected powers indexed by $I$ we use either of the following scales.

* At a nontorsion algebraic unit $\alpha$ let $H=\ln M(\alpha)\to0$, take $`0<\sigma\le H`$ and allow any distinct integer exponents. A reduction retaining the binary equality partition on $I$ works as well.
* At the prime and multiplier above take $\sigma\to0$ with $`0<\sigma\le1/100`$ and $\sigma\le\ln M(\beta)$ for every nontorsion unit $\beta$ of degree at most $n/20$ whose minimal polynomial vanishes at $x$ modulo $p$.

Put $M=m\sigma$. There is no requirement that $M$ grow. Suppose every selected weight is a sum of at most $K$ signed terms from a set $D$, with fixed $K$. Then

~~~math
             \boxed{\displaystyle |D|/(m\sigma)\longrightarrow\infty.} \tag{2}
~~~

Consequently for any nonempty $I$ admitting a binary representation, $r(I)/(m\sigma)\to\infty$ by (1) and $r(I)\ge1$.

To prove (2), fix one such expression per position and put $`h=|D|`$. Let $Y$ be the sum of independent Bernoulli digits of mean $\lambda\sigma$ times the selected weights for fixed $\lambda>0$. By the [sparse entropy theorem (1)](../2026-12-19/sparse-shannon-entropy-in-every-set-of-prime-cycle-powers.md#statement), $\mathsf H(Y)\ge(1-o(1))M$ in nats. Count separately the occurrences of each generator with each sign in the chosen terms. These $2h$ nonnegative integer counts determine $Y$ and have total mean at most $K\lambda M$.

For any $`0<z<1`$, compare their joint law with independent geometric counts of law $(1-z)z^j$ for $j\ge0$. Nonnegative relative entropy gives

~~~math
    (1-o(1))M\le\mathsf H(Y)
            \le 2h\ln\frac1{1-z}+K\lambda M\ln\frac1z.               \tag{3}
~~~

This uses the generating function $(1-z)^{-2h}$ for the counts. Along a subsequence with $h\le A M$, choose $z$ small enough to make the first term at most $M/4$. Then choose $\lambda$ small enough to make the second term at most $M/4$, before taking the limit. This contradicts (3). The lower bound at **every fixed positive** $\lambda$ is essential.

In particular, if $r([0,n))=O(n\sigma)$ in either setting, even a collection of binary restrictions of total rank $O(n\sigma)$ covers only $o(n)$ positions. Take the union of their sets in (1), sharing the element zero.

## Proof of the equivalence

Statement 1 implies a linear lower bound for $r([0,n))$ by the [binary Sauer bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support). Indeed the number of sums is at most $`\sum_{j\le r}\binom nj`$ for $r=r([0,n))$. Any dissociated set itself gives a free binary matroid, proving 2. The lemma gives 3 with $C=10$ and $K=2$.

Suppose 1 fails. The [common lift (1)–(2)](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) applied to the full lists of log count per site tending to zero gives nontorsion units $`\alpha_j`$ of degrees $`d_j`$ with $`H_j=\ln M(\alpha_j)\to0`$. We will use fresh primes, so we must address the quantifier on bit lengths.

For each fixed $`\alpha_j`$ and every sufficiently large bit length $n$, the [prime ideal theorem argument](../2026-12-20/the-abel-limit-of-additive-dimensions-at-finite-primes.md#upper-bounds-at-every-large-bit-length) supplies $`\gg_j 2^n/n`$ primes of that length at which the minimal polynomial has a root. Exclude primes dividing the norms of $`\alpha_j^l-1`$ for $1\le l\le 2^{n/3}$. The sum of their log absolute norms is $`O_j(2^{2n/3})`$ since the individual bounds are $`d_j\ln 2+lH_j`$. We can therefore take a reduction $x$ of order greater than $p^{1/3}$.

Choose increasing thresholds in $n$ so that the preceding selection works at index $j$ and $`d_j\ln(6n)\le nH_j/j`$ above its threshold. Use the largest qualifying $j$ at each $n$, so $j\to\infty$. Every nonzero difference between binary sums at this unit has absolute norm at most $`n^{d_j}\exp(nH_j)<p`$ eventually. Thus reduction preserves their equality partition. The [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) now gives

~~~math
            r([0,n))\ln2\le \ln\#\{\text{binary sums}\}
                  \le nH_j+d_j\ln(6n)=(1+o(1))nH_j .
~~~

Apply (2) with $`\sigma=H_j`$ on any $\eta n$ or more positions. The required $`|D|`$ divided by $`nH_j`$ tends to infinity for each fixed $K$. This excludes 3 for every fixed $C,K,\eta$ at every sufficiently large bit length. It also proves the assertion on packings, with their [internal structure described here](the-blocks-in-a-minimal-failure-of-binary-circuit-elimination.md#packing-the-original-positions).

## The Abel average and its converse

There is a convergent version of 2 using a polynomial with zero-one coefficients. For any width $w$ let $`b_y(w)`$ denote the largest size admitting a binary representation among the first $w$ powers of $y$, with $`b_y(0)=0`$. Write

~~~math
 \begin{aligned}
  F_{x,n}(s)&=s\sum_{w=1}^{n}(b_x(w)-b_x(w-1))(1-s)^{w-1},
  \\ \beta&=\inf_{\alpha}\inf_{w\ge1} b_\alpha(w)/w ,
 \end{aligned}
~~~

where the infimum uses nontorsion algebraic units $\alpha$ and positive integer widths $w$. Take $`s=s_n\to0`$ with $ns/\ln n\to\infty$, for example $1/\lceil\sqrt n\rceil$. Then

~~~math
   \boxed{\displaystyle
   \lim_{n\to\infty}\ \min_{p,x} F_{x,n}(s_n)=\beta.}                \tag{4}
~~~

The minimum uses the original eligible inputs and the same conclusion holds if we require order greater than $p^{1/3}$. **The limit is positive exactly when 1 holds.**

Here are both directions of the averaging argument. Restriction preserves a binary representation, so $`b_y`$ is nondecreasing with increments at most one. It is subadditive by splitting an interval and scaling the second part back to start at one. Let $T=\lceil1/s\rceil\le n$. Summation by parts gives

~~~math
 F_{x,n}(s)=s^2\sum_{w\ge1}b_x(\min(w,n))(1-s)^{w-1},
 \qquad
 s(1-s)^{T-1}b_x(T)\le F_{x,n}(s)\le 2s b_x(T).                     \tag{5}
~~~

For the lower bound keep $w\ge T$. For the upper bound use $`b_x(\min(w,n))\le(1+w/T)b_x(T)`$. In particular a lower bound for the average gives one at a single width. This is the Tauberian step. It does not require monotonicity of the zero-one coefficients.

For the exact limit, put $L=\lfloor n/(2\ln n)\rfloor$. The [determinant cutoff argument](../2026-12-20/the-abel-limit-of-additive-dimensions-at-finite-primes.md#an-exact-lower-bound-before-the-determinant-cutoff) identifies **all** signed relations up to width $L$ with those at a single nontorsion unit, unless the list is dissociated. Thus $`b_x(w)\ge\beta w`$ for $w\le L$. The normalized weights $s^2w(1-s)^{w-1}$ sum to one and have mass $(1+sL)(1-s)^L=o(1)$ beyond $L$. This gives the lower limit.

Conversely fix a unit $\alpha$ and a positive width $a$. At every sufficiently large bit length we can take a reduction of order greater than $p^{1/3}$ as above. All nonzero differences at width $a$ stay nonzero since there are only finitely many fixed norms. So $`b_x(a)=b_\alpha(a)`$, and splitting into blocks gives

~~~math
               F_{x,n}(s)\le b_\alpha(a)/a+s b_\alpha(a) .
~~~

Let $n$ tend to infinity and then take the infimum over $\alpha,a$. This proves (4) without assuming that arbitrary reductions preserve binary representability.

Finally, even with only $`s_n\to0`$ and $`ns_n\ge1`$, positivity of the **limsup** of the minimum is equivalent to 1. If 1 holds, the linear rank bound at $n$ implies $`b_x(T)\gg T`$ by splitting, so use (5). If 1 fails, the proof using sparse entropy gives $`b_{\alpha_j}(n)/n\to0`$ at the units themselves along the chosen sequence. This makes $\beta=0$, and the upper bound with a fixed block $a$ applies at every such scale. This proves the equivalence. The comparison controls the averaging step. A positive lower bound for the minimum on any one of these scales remains open.
