# A simultaneous obstruction in the primitive matching graph

Fix one endpoint and one group of moves with matching residue patterns. How many of the moves can be recovered by looking at a small set of coordinates? In the binary matching criterion one can require a restriction on **every** such choice of coordinates, at both endpoints of every edge.

For example let each move change $K$ bits and let $Q$ be the inverse sampling density up to a constant. For one modulus at most $K+1$, two disjoint sets of coordinates that each determine the whole affine span of the moves force its dimension to be $\gg KQ^2$. At dimension $O(KQ)$, each progression of an allowed step containing a positive fraction of the changes in even one move must support $\gg KQ$ independent differences of actual incident moves agreeing everywhere outside that progression. This applies even when most of the move lies outside.

## The finite test

Start with the [matching test with long gaps and dispersed moves](long-gaps-and-dispersed-moves-in-the-binary-matching-test.md#statement), including its [joint probability tests](the-size-of-a-component-in-the-primitive-matching-test.md#graphs-and-the-stronger-local-check). In particular the prime has $n$ bits, $x$ has order at least $n$, $B_0=\lfloor n/16\rfloor$, and the sites are

~~~math
       I=[-2B_0,2B_0+1]\setminus\{0\},\quad N=4B_0+1,\quad
       Q\ge2048\text{ even},\quad m=\lfloor N/Q\rfloor .
~~~

At a vertex take any nonempty group consisting of **all** current incident edges with the given weight $k$ and joint data for a nonempty set of moduli $\mathcal J$. Recall that the data specify ordered residues and signs at every $q\in\mathcal J$ and also signed counts up to the cutoff in the joint test. Put

~~~math
       K=k-1,\qquad A=\prod_{q\in\mathcal J}64(1+q/k).
~~~

For an edge $e$ in the group let $v_e$ be its left word minus its right word, on $I$ alone. Thus $`D(e)=\mathrm{supp}\,v_e`$ has size $K$. Fixing the vertex fixes the sign of every nonzero entry at each position, on either side of the graph.

Write $U=\bigcup_e D(e)$ in this group, and work over the rationals. For any edge $e_0$ of the group put

~~~math
       V=\mathrm{span}_{\mathbb Q}\{v_e-v_{e_0}: e\text{ in the group}\}
                    \subseteq\mathbb Q^U,\qquad r=\dim V .
~~~

Call $J\subseteq U$ a coordinate basis if $|J|=r$ and projection on $J$ is injective on $V$. For $T\subseteq U$ let $\mathbb Q^T$ mean the subspace supported there, and put

~~~math
          l(T)=\dim(V\cap\mathbb Q^T),\qquad
          r^*(T)=|T|-l(T).
~~~

Thus $`r^*(T)`$ is the dimension spanned by the images of the coordinate vectors on $T$ in $\mathbb Q^U/V$.

We impose new checks only when $r\le KQ^2$. Use the following partitions of $U$, allowing also any merging of parts.

* List up to $\lfloor\sqrt k\rfloor$ finite arithmetic progressions with arbitrary starts and lengths. Each may have its own integer step between $1$ and $2^{k^{1/4}}$. Assign sites of $U$ to the first progression containing them and put uncovered sites together in one remaining part.
* For each integer $2\le s\le\sqrt k$ take a smallest set $T_s$ maximizing $`|T|-s r^*(T)`$. Partition its complement into $s$ sets $C_i$ with $l(C_i)=0$, allowing empty sets. Use these sets and $T_s$ as parts. The existence proof is given below. Take the first choices in lexicographic order whenever needed, using the order of the sites.

Discard empty parts. For each partition $(B_i)$, edge $e$ in the group and coordinate basis $J$, put $m_i=|D(e)\cap B_i|$ and $j_i=|J\cap B_i|$. Require

~~~math
 \boxed{\displaystyle
       \prod_{i:m_i>0}\left(1+\frac{j_i}{m_i}\right)^{m_i}
                         \ge (Q/A)^K .}                              \tag{1}
~~~

All the tests are finite. The first and last used sites of a progression and its step suffice to specify its intersection with $U$ when that intersection is nonempty.

There is a second check. For any part $B'$ in these partitions, put $a=|D(e)\cap B'|$ and

~~~math
     T_{B',a}=\sum_{j=0}^{K-a}\binom{r-l(B')}{j},
     \qquad
     \mathcal F_{B'}(e)=\{f:v_f=v_e\text{ off }B'\}
~~~

within this same incident group. Use the convention that binomial coefficients with bottom index exceeding the top are zero. With $\alpha=1/(4Q)$, draw a fresh mask $W$ on $B'$ with independent retention $\alpha$. Require

~~~math
 \boxed{\displaystyle
 \Pr\big(D(f)\cap B'\subseteq W\text{ for some }f\in\mathcal F_{B'}(e)\big)
         \ge \frac{(4A)^{-K}}{\alpha^{K-a} T_{B',a}} .}              \tag{1a}
~~~

**Theorem.** With (1) and (1a) added, the [equivalence with uniform exponential growth](a-binary-matching-test-at-every-small-modulus.md#the-test) still holds. Under failure there are examples with $Q\to\infty$ where the mean matching fraction for a uniform $m$-site mask is at least $0.9$.

## The partitions from the quotient

Write $T=T_s$. Comparison with the empty set and $l(T)\le r$ give

~~~math
           r^*(T)\le |T|/s,\qquad |T|\le sr/(s-1).                   \tag{2}
~~~

For each $X\subseteq U\setminus T$, comparison with $T\cup X$ gives

~~~math
           |X|\le s(r^*(T\cup X)-r^*(T))\le s r^*(X).
~~~

Here is a proof that the complement can be partitioned as stated. In a direct sum of $s$ copies of the quotient $\mathbb Q^U/V$, give site $i$ the subspace $W_i$ generated by the $s$ separate copies of its coordinate image. The dimension of the sum for any $X$ is $`s r^*(X)\ge |X|`$.

Such subspaces admit independent representatives, one from each. Induct on their number, the single subspace case being immediate. If a nonempty proper subcollection attains equality, choose representatives there first and pass to the quotient by their span for the rest. The dimension condition in that quotient follows by adjoining the tight subcollection to each tested set. If there is no such subcollection, choose any nonzero vector in one subspace and pass to the quotient by its line. The strict inequalities for the remaining sets allow this loss of one dimension. In both cases lift the representatives back to their original subspaces.

Expanding a nonzero minor by multilinearity, some choice of one of the separate copies at each site still gives independent vectors. Group sites according to which copy they used. In each resulting $C_i$ the coordinate images are independent, which is $l(C_i)=0$.

## Charging a violation to its count vector

At the vertex the occupied coordinates on **any** one coordinate basis determine the entire move, by the fixed signs and the definition of $V$. For fixed partition and count vector $(m_i)$, their number of possibilities on a basis is at most

~~~math
         \prod_i\sum_{a=0}^{m_i}\binom{j_i}{a}
             \le \prod_i\binom{j_i+m_i}{m_i}
             \le \mathrm e^K
                    \prod_{i:m_i>0}(1+j_i/m_i)^{m_i}.
~~~

For the first inequality, pad a subset with an initial segment of $m_i$ extra positions to make the size exactly $m_i$. Thus if **any** basis violates (1), the entire count vector accounts for fewer than $(\mathrm e Q/A)^K$ edges. There is no factor counting bases. In a simple graph one move at a fixed vertex determines the edge.

When the checks apply, there are only $e^{o(K)}$ partition and count vector choices, uniformly even when $N$ is very large. Indeed $r+1$ affinely independent moves cover $U$, since a coordinate zero on all these moves is zero throughout their affine span. Thus $|U|\le K(r+1)$ is polynomial in $k$, using $Q\le k^5$. Each progression gives at most $1+2^{k^{1/4}}|U|^2$ traces on $U$. Listing the progressions, merging parts and choosing their counts costs at most

~~~math
                  \exp\big(O(k^{3/4}+\sqrt k\ln k)\big).
~~~

The second type of partition uses deterministic choices and fits the same bound.

Use the [matching weights and pruning](the-size-of-a-component-in-the-primitive-matching-test.md#pruning-by-matching-probability) for independent site retention $\alpha=1/(4Q)$. Each edge has weight at most $\alpha^K$. Start after imposing the restrictions on the individual moves in the [long gap construction](long-gaps-and-dispersed-moves-in-the-binary-matching-test.md#imposing-the-vertex-conditions). Impose (1) by deleting violating count vectors, iterating together with deletions of incident groups whose remaining matching weight is below $A^{-K}$ and the following deletions for (1a). Keep the original weights on surviving edges.

For fixed $B',a$ the number of possible outside restrictions is at most $T_{B',a}$. Indeed the projection of $V$ off $B'$ has dimension $r-l(B')$. The outside restrictions are determined by that many outside coordinates, at most $K-a$ of which can be occupied. Delete any nonempty $\mathcal F_{B'}(e)$ of remaining matching weight below $(4A)^{-K}/T_{B',a}$. At termination the total weight in each surviving family is bounded above by the probability of covering one of its moves on the full mask, since the edges share a vertex. This probability factors as $\alpha^{K-a}$ times the probability in (1a), by the common outside restriction.

During this iteration the affine span of a fixed group at a vertex can only shrink. While its dimension stays the same, the span and $U$ stay the same, as do all the partitions and the available bases. A bad count vector for one partition can then be charged only once. Likewise each outside restriction for fixed $B',a$ is deleted at most once, costing at most $(4A)^{-K}$ summed over those restrictions. After the dimension has reached $KQ^2$ or less, there are at most $KQ^2+1$ dimensions to consider. This factor is polynomial in $k$. Thus throughout the iteration the total additional matching weight charged to this group is at most

~~~math
          e^{o(K)}(\mathrm e/4)^K A^{-K}.
~~~

This is smaller than $A^{-K}$ for large $k$. The [sum over all groups and both endpoints](the-size-of-a-component-in-the-primitive-matching-test.md#pruning-by-matching-probability) of these latter budgets, divided by $2^N$, tends to zero. The same proof there gives the independence and multiplicity requirements from the surviving weights, since it applies to any remaining subfamily at a pattern. Passing to the uniform mask of size $m$ therefore still gives mean at least $0.9$ eventually. The converse implication under uniform growth holds for every graph of the original test.

## What each move forces inside a set of sites

Put

~~~math
      F=\ln\frac{A(r+K)}{KQ},\qquad
      \pi_i=m_i/K,\qquad p_i=(j_i+m_i)/(r+K).
~~~

Condition (1) says exactly that the relative entropy $D(\pi\Vert p)$ is at most $F$, in particular $F\ge0$. For any part $B$ of any allowed partition the smallest possible $|J\cap B|$ is $l(B)$. Indeed the projection on its complement has rank $r-l(B)$, so take that many independent coordinates there and extend to a basis. With this choice, grouping into $B$ and its complement and using binary entropy at most $\ln2$ gives

~~~math
 \boxed{\displaystyle
    \frac{|D(e)\cap B|}{K}
          \ln\frac{r+K}{l(B)+K}\le F+\ln2 .}                         \tag{3}
~~~

Here one can take $B$ to be a union of any of the listed progressions intersected with $U$. When $A$ is bounded and $r\le C KQ$ for fixed $C$, we have $r+K\gg KQ$ and $F=O(1)$. If $B$ contains at least $\tau K$ changes, $\tau>0$ fixed, (3) then gives $l(B)\gg_{\tau,C,A}KQ$ for large $Q$.

In fact the moves in $\mathcal F_B(e)$ alone have affine dimension $\gg_{\tau,C,A}KQ$. Indeed $T_{B,a}\le Q^{K-a}e^{O_C(K)}$ by the padded binomial bound with $j_i\le CKQ$ and $m_i=K-a$, using $u\ln(1/u)=O(1)$ for $0<u\le1$. Hence (1a) requires probability at least $\exp(-O_{C,A}(K))$. Each candidate uses $a$ sites in $B$, so

~~~math
            |\mathcal F_B(e)|\ge Q^a\exp(-O_{C,A}(K)).
~~~

If the affine dimension within this family is $r'$, projection on $r'$ determining coordinates in $B$ gives at most $\binom{r'+a}{a}\le(\mathrm e(1+r'/a))^a$ possibilities, proving the assertion. Every difference here is supported in $B$.

On the input sequence used in the proof, each $v\in V$ satisfies $\sum_i v_i\beta^i=0$ at the [lifting unit](long-gaps-and-dispersed-moves-in-the-binary-matching-test.md#preserving-the-matching-in-separated-intervals) of degree $d$. In fact the original binary equalities lift, and subtraction removes the common marked term. Every positive power of $\beta$ has degree $d$. Thus $l(B)=0$ on a single progression of any allowed step and length at most $d$, since its powers are rationally independent. In the same regime $A=O(1)$ and $r=O(KQ)$, **each such progression contains at most $O(K/\ln Q)$ changes of any edge**. No condition is imposed here on the remaining positions of the edge.

## A simultaneous restriction on the whole group

For each $s$ the sets $C_i$ partitioning the complement of $T_s$ have $l(C_i)=0$. Applying (3) to each gives

~~~math
         |D(e)\setminus T_s|
              \le \frac{s(F+\ln 2)}{\ln(1+r/K)} K                    \tag{4}
~~~

when $r>0$. If two disjoint coordinate bases exist, then $`|X|\le 2r^*(X)`$ for every $X\subseteq U$. Indeed each point lies outside at least one basis, and each basis complement has independent coordinate images in the quotient. Thus $T_2$ is empty by its smallest-size convention. For $0<r\le KQ^2$ this gives $1+r/K\ge Q^2/(4A^2)$ from (4), and the same lower bound holds trivially at larger dimension. At $r=0$ use $F\ge0$. This proves the quadratic obstruction in the introduction as $Q\to\infty$ with bounded $A$.

More generally, suppose $A=O(1)$ and $r\le KQ^{1+o(1)}$. Then $F=o(\ln Q)$ and $\ln(1+r/K)\sim\ln Q$. Take $s\to\infty$ sufficiently slowly that $s(F+\ln2)=o(\ln Q)$. Equations (2) and (4) show that **one set $T_s$ works for every move in the group**. It has size at most $(1+o(1))r$, its coordinate images in the quotient span dimension $o(|T_s|)$, and each edge changes $(1-o(1))K$ positions inside it. On the lifted inputs the rational rank of the powers in $T_s$ is at most $`r^*(T_s)`$, since evaluation annihilates $V$.

Also $|T_s|\gg KQ$. Indeed the joint probability test requires probability at least $A^{-K}$ of covering some move in the group. For large $Q$ this requires retaining at least $\lceil K/2\rceil$ sites of $T_s$. With $b=\lceil K/2\rceil$, the probability is at most $\binom{|T_s|}{b}(4Q)^{-b}\le(\mathrm e|T_s|/(4Qb))^b$, giving the claim.

## Components with the entire outside fixed

Fix a weight, joint data with bounded $A$, and a set $B$ given by the union of at most $\sqrt k$ progressions of allowed steps. Keep the moves of these data with one prescribed signed restriction off $B$. They all change the same number $a$ of sites in $B$. Take a component containing an edge. Suppose $a\ge\tau K$ and at every vertex in this component the incident group before the outside restriction has $r\le C KQ$. The dimension hypothesis holds automatically if $N\le C KQ$.

For sufficiently large $Q$ there are $\exp(c KQ)$ vertices of the component on one side with pairwise distances at least $cKQ$, for $c>0$ depending on $\tau,C$ and the bound on $A$. All their words agree off $B$. Indeed the outside restriction cancels on a return crossing. On either side the outside word is fixed, so projection to $B$ preserves distinct vertices on that side. At each vertex apply (1a) to $B\cap U$. A fresh mask on $B$ covers the inside of an incident edge in the component with probability at least $A_0^{-a}$ for a fixed $A_0$ by the estimate above and $a\ge\tau K$. Apply the [walk with independent masks](the-size-of-a-component-in-the-primitive-matching-test.md#growth-inside-any-one-group-of-patterns) to the words on $B$, with $a$ in place of $K$ and $A_0$ in place of $A$. That counting proof uses just the conditional step probability and the number of flipped bits. An even number of steps comparable to $Q$ gives the claim.

These restrictions apply independently at both endpoints and simultaneously for all joint data in the test. They do not yet exclude a family with very large dimension, or concentration on sets with small rational rank as above.
