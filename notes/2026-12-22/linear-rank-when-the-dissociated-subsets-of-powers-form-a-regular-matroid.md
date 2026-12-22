# Linear rank when the dissociated subsets of powers form a regular matroid

Take $x\ne0$ in any field and use the weights $1,x,\ldots,x^{n-1}$. A set of positions is dissociated if all its binary sums are distinct. Assume these sets are precisely the independent sets of a regular matroid. This includes any representation of their independence by a totally unimodular matrix. We do **not** require that the representation preserve the signs of relations or the equality partition of the cube.

## The growth theorem

Let $r$ be the maximum dissociated size. Then

~~~math
 \boxed{\begin{aligned}
 x^j\ne\pm1\quad(1\le j\lt n)&\quad\Longrightarrow\quad n\le 8r ,
 \\ \mathop{\mathrm{ord}}(x)\ge n&\quad\Longrightarrow\quad n\le16r .
 \end{aligned}}                                                     \tag{1}
~~~

This gives at least $2^{n/16}$ ordinary sums in the second case, with no bit length restriction. If **every set of at most four positions is dissociated**, then $n\le4r$.

In particular this covers every exact incidence graph model and every exact totally unimodular model of ordinary binary equalities. For such a matrix, dependence contains a signed circuit by taking coordinates on a column basis using a nonzero maximal minor. Conversely independence excludes every signed relation. There is no irreducibility assumption on a recurrence, no bound on root multiplicities in finite characteristic and no cyclic symmetry hypothesis on the full list.

At the [first failure with the dissociated dimension](a-theta-series-from-square-numbers-of-rows-in-one-prime-cycle.md#the-integer-crossing-and-the-return-to-finite-groups), for every integer $L\ge8$ and every witness of length $t+1=Lr+1$, the dissociated sets fail to form a regular matroid. By the [exchange theorem](exchanging-positions-in-a-largest-dissociated-mask.md#the-exchange-theorem), **some largest dissociated subset has two different ternary words with the same reading**. This rules out the whole totally unimodular alternative there, even when the ranks drop at every small prime stride.

## The linear shift over two elements

It suffices to prove the first line of (1) and the four-position assertion. Indeed if the order is at least $n$, the first $\lceil n/2\rceil$ positions have no equality up to sign and regularity passes to restrictions.

Assume henceforth that the powers are distinct up to sign. Use a representation by columns $`v_i`$ spanning $`\mathbb F_2^r`$. Such a representation exists by regularity. The columns are distinct and nonzero. A common shift of the indices of a subset, when it fits, preserves independence because it scales every reading by the same nonzero scalar. This preserves circuits. In a binary representation each circuit has its column sum zero, and every zero sum is a disjoint union of circuits by successively removing a minimal one.

If the first dependent prefix has length $a+1$, its first $a$ and last $a$ columns are independent. Its circuit thus includes both endpoints. Translate its column sum to express all later columns in the span of the first $a$. Hence $a=r$. If the whole list is independent the bounds are automatic. Otherwise the two consecutive bases at the start and translation of all circuits give an invertible map

~~~math
                     S v_i=v_{i+1}\qquad(0\le i\lt n-1).
~~~

We only have this shift on the given interval. There is no prescription for $`S v_{n-1}`$.

## Detecting graphic restrictions by rank

Use $C=7$ in general and $C=3$ when every set of at most four positions is independent. Call a subset of rank $s\ge3$ dense here if it has more than $C(s-2)$ elements.

Every dense subset has rank at least four. In the general case rank three has at most seven nonzero vectors. In the four-position case any set of $m$ columns of rank $s$ satisfies

~~~math
                       1+m+\binom m2\le 2^s,
~~~

as all binary sums of size at most two are distinct in the representation. This even rules out dense subsets through rank five.

A spanning list in $W$ is vertically 4-connected if, whenever its columns are partitioned into two parts spanning **proper** subspaces of $W$, those spans meet in dimension at least three. The property is preserved on adding columns within $W$, by restricting a proposed partition to the old columns.

We use the following consequence of [Seymour's decomposition theorem](https://web.math.princeton.edu/~pds/papers/regular/paper.pdf#page=2).

**Claim.** A vertically 4-connected restriction containing a dense subset is graphic.

Indeed by [the separation criterion (2.10)](https://web.math.princeton.edu/~pds/papers/regular/paper.pdf#page=8), a decomposable binary matroid has a partition with the two spans meeting in dimension at most $0,1,2$ and the two part sizes at least $1,2,4$ respectively, using the applicable case. By simplicity each part has rank at least $1,2,3$ respectively. Thus neither span can be full. This excludes every such decomposition. The remaining possibilities are graphic, cographic or $`R_{10}`$.

The ten-element exception cannot contain a dense subset by the rank bounds just given. Neither can a cographic matroid. Its restriction to the proposed dense subset would itself be simple cographic. In a graph representing its dual, ignore graph loops at first. A vertex with incident nonloop edges has at least $g$ such edges, where $g=3$ in general and $g=5$ in the four-position case. Indeed each nonempty cut contains a bond, which is a circuit of the cographic matroid. Hence for $m$ edges including loops, the graphic rank is at most $2m/g$, and the dual rank $s$ is at least $(1-2/g)m$. For $s\ge4$ the bound $m\le3s$ excludes density at $C=7$, and $m\le5s/3$ excludes it at $C=3$. This proves the claim.

## Tracking the subspaces as one column is added

For a prefix of length $m$ let $`\mathcal W_m`$ consist of the maximal subspaces $W$ spanned by a vertically 4-connected restriction containing a dense subset. Always use the full list of prefix columns lying in $W$ once it qualifies. The preceding claim applies to this list.

For any subspace $U$ of dimension at least two we have

~~~math
      \sum_{W\in\mathcal W_m,\ W\subseteq U}(\dim W-2)
                                \le \dim U-2.                        \tag{2}
~~~

For the proof, shrink $U$ to the span of its prefix columns. The assertion is trivial when no $W$ occurs. If the resulting restriction is vertically 4-connected and contains a $W$, it qualifies itself, so maximality gives the bound. Otherwise split into proper spans $`U_1,U_2`$ meeting in dimension at most two. Each $W$ lies in one of them, since the induced partition inside $W$ has the same intersection bound. No $W$ lies in both. Induct and add, using $`\dim U_1+\dim U_2\le\dim U+2`$. If only one side contributes, induction there suffices.

Also $`\mathcal W_m`$ is nonempty whenever the prefix rank is $s\ge3$ and $m>C(s-2)$. Indeed if no restriction qualifies, a vertically 4-connected list of rank $s$ already satisfies $m\le C(s-2)$. Otherwise split into two proper spans as before. For $s=3$ the bound follows from the rank-three count above. At $s\ge4$, if both sides have rank at least three, apply induction to the two parts and add. A side of rank at most two has at most three elements. One such side costs at most $C$ while the other has rank at most $s-1$, and two such sides have at most six elements altogether.

For $r\ge4$ define the integer

~~~math
     \Phi_m=\sum_{W\in\mathcal W_m}(\dim W-3),\qquad
                    0\le \Phi_m\le r-3 .                            \tag{3}
~~~

It increases strictly whenever the family changes. Every old member lies in a new member by persistence under addition. Assign it to one such member. If $a\ge2$ old members go to $W'$, (2) on the old family inside $W'$ bounds their total contribution by $\dim W'-2-a$, giving gain at least $a-1$. One old member gives strict gain unless it equals $W'$. No old member gives gain at least one.

Suppose now $n>(C+1)r$. The small ranks $r\le3$ are impossible by the size bounds. From length $C(r-2)+1$ onward the family is nonempty. By (3) there is a step $m$ to $m+1$ in this range at which the family is unchanged. As $S$ takes a prefix restriction to an isomorphic restriction of the longer prefix, it maps each member of largest dimension into a member of at least that dimension. Thus it **permutes** the members of largest dimension. Choose one of dimension $s$ in an orbit of length $k$. Applying (2) gives

~~~math
                             k(s-2)\le r-2 .                         \tag{4}
~~~

## How the shift acts on a graphic restriction

For each space in the chosen orbit, represent the longer prefix restriction in it by a simple graph. Such a graph is connected after deleting isolated vertices, since otherwise the components give a forbidden split. It has $s+1$ vertices. Identify the space with the even vectors over $`\mathbb F_2`$ on those vertices, sending edges to sums of their two endpoint vectors. This is a linear isomorphism because circuits determine all binary dependences.

The shorter prefix graph in the same space spans, hence is connected on those same vertices. It is 3-vertex-connected. Indeed a cut of one or two vertices would partition the edges into two subgraphs on proper vertex subsets meeting in at most two vertices. Each part has rank at most its vertex count minus one, so the spans would be proper with intersection of dimension at most one. The same argument applies to the image of this shorter list under $S$ in the next space of the orbit, since the image spans and has the same matroid.

For clarity, in these graphs a cycle matroid isomorphism is induced by a vertex bijection. One can recognize the vertex stars as the minimal cuts whose deletion leaves a connected cycle matroid. Minimal cuts are the minimal sets whose deletion lowers the rank. Deleting a star leaves a 2-vertex-connected graph on the other vertices, in which any two incident edges lie on a common cycle by connectivity after deleting their shared vertex. Hence the cycle matroid is connected. Any other minimal cut leaves two components each with edges, giving a disconnected matroid. This recovers all stars and thus both ends of every edge.

Apply this to the shorter list and its image. The vertex bijection agrees with $S$ on the spanning edges, so it gives $S$ on the entire space, including every pair of vertices whether joined or not. After $k$ steps, $S^k$ is induced on this space by a permutation $\sigma$ of its $s+1$ vertices.

## The rectangle contradiction

Some $`v_i`$ is an edge in the chosen space. All columns with indices congruent to $i$ modulo $k$ are therefore pairs of vertices following the same permutation, also going backwards. Write $l$ for the first such index. There are at least $\lfloor n/k\rfloor\ge(C+1)(s-2)$ consecutive terms of this orbit by (4), all distinct. We have $s\ge4$ for $C=7$ and $s\ge6$ for $C=3$.

If the two ends of the first pair lie in the same cycle, this orbit has length at most $s+1$, impossible. Otherwise take their cycle lengths $a,b$, with $a+b\le s+1$. The term numbered $j$ starting from zero is the edge between the sites

~~~math
                   (j\bmod a,\ j\bmod b)
~~~

in the two cycles with origins chosen at the first pair. All indices through $a+b$ are available, since $(C+1)(s-2)>s+1$. The four terms numbered $0,a,b,a+b$ give a four-cycle by distinctness. This is a circuit, already impossible for $C=3$.

For $C=7$ all terms through $a+3b$ are available since $8(s-2)>3(s+1)$. For $j=1,2,3$ the four terms numbered $0,a,jb,a+jb$ give a four-cycle. Its columns form a minimally dependent set, so on the original powers there must be a signed relation using all four positions. After dividing by $x^l$, put $A=x^{ka}$ and $B=x^{kb}$. The relation has the form

~~~math
                       1\pm A+B^j(\pm1\pm A)=0 .
~~~

Since $A\ne\pm1$ and $B^j\ne\pm1$, each of $B,B^2,B^3$ equals, up to sign, one of just two values

~~~math
                           \frac{1+A}{1-A},\qquad
                           \frac{1-A}{1+A}.
~~~

They are pairwise distinct up to sign by the hypothesis on the powers. This contradiction proves the theorem. No consistency of the signs between the three circuits was used.

## What a counterexample must do repeatedly

If the full dissociated size is $r$ and the powers are distinct up to sign, **every** arithmetic progression of $8r+1$ positions inside the word fails to have a regular matroid of dissociated sets. Indeed it gives a word at a new ratio after a common scaling, has rank at most $r$ in the sense of maximum dissociated size, and still has no repetition up to sign. With the four-position condition one can use $4r+1$. In characteristic zero or greater than three, the exchange theorem therefore supplies a ternary collision on a largest dissociated mask of each such progression. Splitting into disjoint intervals gives at least $\lfloor n/(8r+1)\rfloor$ disjoint supports for these collisions. Each mask is maximum locally.

For fields of characteristic different from two, [the symmetric difference argument](two-minimal-relations-whose-symmetric-difference-is-dissociated.md#the-finite-obstruction) extends these bounds to every binary matroid. It shows exactly what two minimal relation supports must do to violate the bound. Whether that behavior can occur at arbitrarily small relative rank remains open.
