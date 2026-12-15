# How many binary words can a collection of signed moves leave isolated?

A signed move on $a$ binary positions is a nonzero vector $`d\in\{-1,0,1\}^a`$, identified with $-d$. Wherever the indicated bits permit it one may add or subtract $d$. Positions outside its support may carry arbitrary bits. One move thus describes a whole family of pairs of binary words. Count a translate on different positions as a separate move.

Suppose each of $M$ moves uses at least three positions and there are complex numbers $z_i$ of modulus one such that $\sum_i d_i z_i=0$ for every move. For every $0\le q\le1$ there is a Boolean subcube of dimension at least

~~~math
                   \frac{2qa}{3}-2Mq^2
~~~

whose words are all isolated in the graph of these moves on the entire binary cube. In particular $M\le Ka$, $K\ge1$, gives dimension at least $a/(18K)$ by taking $q=1/(6K)$. The circle points may coincide, provided every move has the stated minimum support. Each word in the subcube has no incident edge even to words outside it.

If the moves preserve subset sums at a list of group elements and connect every endpoint fiber, the list has at least $2^{a/(18K)}$ different ordinary subset sums. The same conclusion holds if only directed moves are specified and every nonminimal word admits an outgoing lexicographically decreasing move. A dictionary of $K$ signed patterns generates at most $Ka$ placements on a consecutive interval of length $a$. The bound permits unbounded spans and arbitrarily many unspecified bits inside each pattern. [Earlier avoidance bounds for concrete binary blocks](../2026-12-09/how-many-concrete-forbidden-blocks-can-explain-slow-normal-words.md)

## Directed reductions in every signature

There is a positive bound for ordinary subset sums at **every eligible prime** when a presentation uses graded lexicographic order. Order words first by their number of ones and break ties lexicographically. Suppose a dictionary of at most $Ka$ placed signed moves, oriented toward the smaller word in this order, provides an available move at every word other than the least representative of its endpoint. Then

~~~math
                          Y\ge 2^{a/(4K)}\qquad(K\ge1).
~~~

This requires no circle realization. It holds in any abelian group if all true moves under consideration use at least three positions. In a graded-decreasing move the starting side prescribes at least as many ones as the finishing side. The two counts add to the size $t$ of its support, so the starting side prescribes at least $\lceil t/2\rceil\ge2$ ones. Take the empty word as corner and retain each site with probability $q$. A move can start anywhere in the resulting subcube only if all its prescribed ones have been retained. Freeze one such site to zero for each move that can start. The expected remaining dimension is at least $qa-\sum_d q^{m(d)}$, where $m(d)$ counts the ones required by its starting side. At $q=1/(2K)$ this is at least $a/(4K)$. Every surviving word is a least representative by the presentation hypothesis.

One may therefore allow more directions of large arity. For example if the number of placed rules with $m(d)=j$ is at most $a B^{j-1}$ for every $j\ge2$ and some fixed $B\ge1$, take $q=1/(3B)$. The geometric series bounds the expected number of removed sites by $aBq^2/(1-Bq)=aq/2$. The exponent in base two is then at least $1/(6B)$ per site.

A sufficient presentation consists of all conformally primitive moves, oriented by the specified order. Here conformally primitive means that no nonempty proper subsum of the signed terms is zero with the inherited signs. Given a word and a smaller equal word, decompose their signed difference into disjoint conformally primitive moves by successively removing a minimal zero subsum. Each is available at the initial word. If the smaller word has fewer ones, at least one of these moves reduces the number of ones. For a tie in the total weight, either a move reduces weight or all moves preserve it. In the latter case the move containing the first differing position decreases the lexicographic tie breaker. A smaller dictionary giving the same decreasing-move property suffices too. An undirected path between representatives can pass through a word of higher weight, so mere connectivity uses the separate circle argument below.

## A projection of a zero sum on the circle

Suppose $v_1,\ldots,v_k$ have modulus one, $k\ge3$, $\sum v_j=0$, and all their real and imaginary components are nonzero. If exactly one real component is positive, say $t$, then $t>\sqrt{3}/2$.

Indeed, the absolute values $u_1,\ldots,u_{k-1}$ of the negative real components sum to $t$. Put $f(u)=1-\sqrt{1-u^2}$. Its strict convexity on $[0,1]$ and $f(0)=0$ give $\sum_j f(u_j)<f(t)$ because at least two summands are positive. At each vector the deficit of the absolute imaginary component from one is $f(|\Re v_j|)$. Since the imaginary components sum to zero, the difference between the counts of positive and negative imaginary components equals the difference between the corresponding sums of deficits. Its magnitude is therefore strictly less than $2f(t)$. If $t\le\sqrt{3}/2$, this is at most one, so the integer count difference is zero. The deficit totals on the two sides must then agree. The side containing the unique positive real component already has deficit at least $f(t)$, exceeding the total at all the other vectors. This contradiction proves the claim. Negating the vectors gives the same conclusion for a unique negative real component.

The threshold in this geometric lemma is sharp for arbitrary unit vectors. With three vectors spaced by $2\pi/3$ and the first of argument $\theta\in(0,\pi/6)$, the only positive real component is $\cos\theta$. It tends to $\sqrt{3}/2$ as $\theta$ increases to $\pi/6$.

## Isolating a subcube

Rotate all the $z_i$ by the same unit $u$ and write $s_i=\Re(uz_i)$. Choose $u$ so that every real and imaginary component is nonzero and at least $2a/3$ positions have $|s_i|\le\sqrt{3}/2$. Such a choice exists by averaging the rotation: each site passes for a fraction $2/3$ of the circle, and only finitely many angles have zero components. Denote the passing set by $J$. Use the corner word $c_i=\mathbf1_{s_i>0}$.

For an oriented move $d$, a starting word must have bit zero wherever $d_i=1$ and bit one wherever $d_i=-1$. Its required starting bits thus disagree with the corner at exactly those supported sites with $d_i s_i>0$. There is at least one such site since $\sum_i d_i s_i=0$ on nonzero terms. If every disagreement lies in $J$, there must be at least two by the circle lemma applied to the vectors $d_i u z_i$ on the support.

Retain each site of $J$ independently with probability $q$, and set the bits at all unretained sites equal to the corner. An orientation can be activated in this subcube exactly when every disagreement has been retained. This event is impossible if any disagreement is outside $J$ and otherwise has probability at most $q^2$. After sampling, freeze one retained disagreement back at its corner value for each activated orientation. Further freezing cannot activate an orientation that was previously unavailable. The expected number of free sites left is at least $q|J|-2Mq^2$. Some choice realizes at least this dimension.

There is a quantitative consequence even for moves that generate only part of each fiber. If $Y$ is the ordinary support size, some endpoint fiber contains at least $2^{a/(18K)}/Y$ individually isolated words. Along any sequence with $\log Y=o(a)$, every fixed linear budget leaves exponentially many isolated words together in one fiber. The statement concerns the existence of a fiber. It makes no assertion about the proportion of a typical fiber reached by these moves.

## When the circle condition holds for the original powers

At a prime $p$, take $x$ of order at least $\lceil\log_2 p\rceil$ and $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. At every sufficiently large prime a genuine signed return on the first $a$ powers uses at least three sites: one site is nonzero and a two-site return would give $x^j=\pm1$ for some $1\le j<a$, impossible since the order exceeds $2a$. The theorem therefore applies whenever the ordinary integer polynomials corresponding to the prescribed moves share a zero $z$ of modulus one. Take $z_i=z^i$. In particular it applies if the common nontorsion lift of the short binary equalities has a unit-circle conjugate, as for a Salem number. A common circle zero of just the selected moves also suffices, including a root of unity. No hypothesis on quotients of native roots is needed. [Common lift and preservation of the exact equality partition](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

A simpler bound of $a/(8K)$ applies if the signed polynomials vanish at a real pair $\lambda,\lambda^{-1}$ with $\lambda>0$. Each side of each move must then use at least two positions. In fact a singleton side at exponent $j$ would give $\sum_{i\in S}\lambda^{i-j}=\sum_{i\in S}\lambda^{j-i}=1$ on the other side, forcing $|S|\le1$ by Cauchy–Schwarz. An empty side is excluded by positivity. Take the all-zero corner, retain each site with probability $1/(4K)$, and apply the two-disagreement deletion argument to all positions. For a negative real inverse pair, complement every odd bit. This conjugates the move graph to one with coefficients $(-1)^i d_i$, to which the positive-pair argument applies. Salem lifts satisfy the positive-pair hypothesis as well.

Without a circle or real inverse-pair assumption there is still an elementary statement about moves preserving the number of ones. In the original cyclic list, each side of such a move has at least two sites, since there are no two-site returns. If at most $Ka$ such moves connect every fiber of the pair consisting of endpoint and number of ones, the same all-zero-corner proof gives $Y\ge 2^{a/(8K)}/(a+1)$. There are only $a+1$ possible weights.

## The need for a hypothesis on ordinary moves

At the positive golden ratio, the one translated rule $100\leftrightarrow011$ is a genuine equality when reading from highest exponent to lowest. Its isolated words avoid both displayed blocks. Once the first bit change occurs, the subsequent bits must alternate: a changed bit followed by its own repeat would complete one of the two blocks. Conversely any word of this form avoids the moves. Thus there are exactly $2a$ isolated words in length $a\ge1$, choosing the first bit and the location of the first change, with no change also allowed. The same signed moves exist at modular roots of $T^2-T-1$. In particular there is no uniform exponential lower bound for the number of isolated words for arbitrary nontorsion lifts, even for a single translated rule. The exponential support question for all eligible cyclic rows remains open.
