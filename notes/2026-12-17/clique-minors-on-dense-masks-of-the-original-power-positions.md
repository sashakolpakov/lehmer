# Clique minors on dense masks of the original power positions

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and let $`x`$ in the prime field have multiplicative order at least $`n`$. Write $`Y`$ for the number of distinct binary subset sums on $`1,x,\ldots,x^{n-1}`$ and $`g=(\ln Y)/n`$. For any nonempty selection of nonzero signed relations on these positions, forget the signs and take the monic gcd $`C`$ of the resulting support polynomials in $`\mathbb F_2[T]`$. For example, the support polynomial of a collision of two words records the positions at which they differ. Take any nonconstant monic reciprocal divisor $`f`$ of $`C`$ with constant term one, allowing repeated factors. For a nonempty mask $`I\subseteq\{0,\ldots,n-1\}`$ form the binary vector matroid on the distinct columns

~~~math
             \{ T^i\bmod f : i\in I\}\ \subset\ \mathbb F_2[T]/(f).
~~~

The independent sets are the linearly independent column sets. Write $`N_f(I)`$ for the number of columns after repetitions have been discarded, and $`r_f(I)`$ for their rank. A minor can be obtained by removing columns and by quotienting by the span of contracted columns. The cycle matroid $`M(K_s)`$ of a complete graph on $`s`$ vertices has its forests as independent sets.

**Theorem.** On a set of primes of relative density one, every sequence of eligible multipliers with $`p\to\infty`$ and $`g\to0`$ has a reciprocal divisor $`f`$ of the observed gcd, at each sufficiently large prime, such that simultaneously for **every** nonempty mask $`I`$,

~~~math
       \frac{N_f(I)}{r_f(I)}\ge
       \left(\frac{\ln5}{4}-o(1)\right)\frac{|I|}{ng}.                  \tag{1}
~~~

The same divisor works for every selection of collision rows at that multiplier. Two consequences give sufficient conditions for exponential growth.

1. Fix an integer $`s\ge3`$ and $`0<\delta\le1`$. Suppose each reciprocal divisor $`f`$ has some mask $`I_f`$ of size at least $`\delta n`$ whose matroid omits $`M(K_s)`$ as a minor. Then $`Y\ge\exp(c_{s,\delta} n)`$ at all sufficiently large primes of the density-one set, for a constant $`c_{s,\delta}>0`$. Along a sequence with $`g\to0`$, the same divisor actually forces this minor on every mask of size larger than $`B_s g n`$ for a constant $`B_s`$. In particular any fixed number of disjoint positive-density masks carries separate minor witnesses.
2. Suppose instead that each divisor has a mask of size at least $`\delta n`$ with a trivalent tree whose leaves are the distinct columns of that mask. Across each edge, let the cut rank be the dimension of the intersection of the two column spans. If the largest cut rank is at most a fixed $`w`$, the same positive conclusion holds. Quantitatively, on a slow sequence the divisor in (1) requires every tree on every such mask to have maximum cut rank at least $`\tfrac12\log_2(\delta/g)-O(1)`$. There is no restriction on how the leaves are ordered.

Both positive conclusions also hold at **every** sufficiently large prime if the selected collision rows each have at most a fixed number of nonzero entries. Their supports may span the full width. More generally, at arbitrary primes (1) holds whenever $`g\to0`$ and the maximum selected weight $`v`$ satisfies $`g\ln v/\ln(1/g)\le\ln2-\epsilon`$ for some fixed $`\epsilon>0`$. In this version the divisor works simultaneously for every row family satisfying the weight bound.

## From the prime-field equalities to one divisor

Use the all-prime inverse estimate for the ordinary binary word. Along any such slow sequence there is a monic irreducible polynomial $`P`$ of a nontorsion unit $`\alpha`$, with $`P(x)=0\bmod p`$, degree $`d`$ and log measure $`H=\ln M(P)`$ satisfying

~~~math
            H\le(1+o(1))g,\qquad
            d/n\le(1+o(1))g/\ln(1/g).
~~~

The nonreciprocal measure bound makes $`P`$ reciprocal for all sufficiently small $`g`$. On a density-one set, every binary collision at this marked polynomial lifts to $`\alpha`$. In applying the simultaneous lifting result one can take this same polynomial because the sieve covers every marked polynomial of the indicated small measure and degree. Thus $`f=P\bmod2`$ divides all selected supports, and has degree $`d`$. [Joint all-prime degree and measure bounds](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Simultaneous lifting for the marked catalogue](simultaneously-lifting-all-bounded-digit-collisions-at-a-slow-prime.md#counting-native-evaluations) · [Reciprocity and the unsigned gcd](short-period-factors-of-the-unsigned-collision-gcd.md#why-the-same-divisor-governs-the-selected-supports)

At an arbitrary prime consider a selected signed row $`F`$ of weight at most $`v`$. If $`F(\alpha)\ne0`$, its nonzero integer norm is divisible by $`p`$ because $`P(x)=F(x)=0\bmod p`$. The log absolute norm is bounded above by $`d\ln v+(n-1)H`$. Under the stated assumption on $`v`$, this is at most $`n(\ln2-\epsilon+o(1))<\ln p`$ for large $`p`$. Every such row therefore lifts at this prime as well, and reduction gives the same common divisor assertion. For bounded $`v`$ the weight assumption holds automatically along slow sequences.

## Periods and the density on each mask

Let $`t`$ be the multiplicative order of $`T`$ in the finite unit group of $`\mathbb F_2[T]/(f)`$. The constant term of $`f`$ makes $`T`$ invertible even when the ring has nilpotents. Put $`\beta=\alpha^t`$. Since $`\mathbb Z[\alpha]/2\mathbb Z[\alpha]\simeq\mathbb F_2[T]/(f)`$, one has $`\beta\equiv1\bmod 2\mathbb Z[\alpha]`$. It follows that $`\beta^2-1\in4\mathbb Z[\alpha]`$ and $`\beta^2+1\in2\mathbb Z[\alpha]`$. For $`A(Z)=(Z^2-1)^4(Z^2+1)`$ the nonzero algebraic integer $`A(\beta)`$ belongs to $`2^9\mathbb Z[\alpha]`$. Its absolute norm from $`\mathbb Q(\alpha)`$ is at least $`2^{9d}`$.

On the unit circle, writing $`Z=e^{iu}`$ gives $`|A(Z)|=2^5|\sin u|^4|\cos u|`$. The maximum occurs at $`\sin^2 u=4/5`$ and equals $`2^9/5^{5/2}`$. Apply the maximum modulus principle to $`A`$ and its reciprocal polynomial. Multiplying the resulting bound $`|A(z)|\le(2^9/5^{5/2})\max(1,|z|)^{10}`$ over the embeddings of $`\alpha`$ gives

~~~math
             2^{9d}\le (2^9/5^{5/2})^d e^{10tH},\qquad
             tH\ge \kappa d,\qquad \kappa=\tfrac14\ln5.
~~~

Two orbit columns agree precisely when their index difference is divisible by $`t`$. A column repeats at most $`\lceil n/t\rceil`$ times among the original positions. For $`\eta=|I|/n`$ one therefore has

~~~math
 \frac{N_f(I)}{r_f(I)}\ge\frac{|I|}{d\lceil n/t\rceil}
 \ge \frac{\eta}{d/n+d/t}\ge\frac{\eta}{d/n+H/\kappa}.
~~~

The joint inverse estimate gives (1), including for masks chosen after seeing $`f`$ and the field observations.

## The forced graphic minor

For every fixed $`s`$, the growth-rate theorem for minor-closed classes of matroids gives a finite constant $`L_s`$ such that every simple binary matroid excluding $`M(K_s)`$ as a minor has at most $`L_s`$ times its rank many elements. Indeed the class is binary, so it omits the rank-two simple matroid on four elements. The quadratic and exponential alternatives of the theorem both contain every graphic matroid. Excluding $`M(K_s)`$ leaves only the linear alternative. [Geelen, Kung and Whittle, Growth rates of minor-closed classes of matroids](https://www.sciencedirect.com/science/article/pii/S0095895608001007) · [Growth-rate alternatives, stated by Geelen and Nelson](https://www.math.uwaterloo.ca/~jfgeelen/Publications/expdense2.pdf#page=2)

Apply this to each simplified column set in (1). For all sufficiently slow multipliers the choice $`B_s=2L_s/\kappa`$ suffices. If every divisor instead has a minor-free mask of fixed positive density and there were no uniform positive exponent, a sequence with $`g\to0`$ would violate (1). The same contradiction applies at arbitrary primes under the bounded-weight assumption. Which clique minors can be excluded for unrestricted slow multipliers is an open arithmetic question.

## An explicit bound for trees of small cut rank

Let $`N`$ distinct nonzero binary vectors have total rank $`r\ge2`$. Suppose a trivalent leaf tree for the vectors has maximum cut rank $`w`$. Then

~~~math
                       N\le r+(2r-3)(2^{2w}-1)\le 2^{2w+1}r.           \tag{2}
~~~

Mark the leaves of a basis and take their minimal connecting subtree. Suppressing its degree-two vertices gives a tree with at most $`2r-3`$ edges. Every unmarked leaf is attached to the interior of the path corresponding to one of these edges because a branching vertex of the suppressed tree already uses all three incident edges of the original tree. For such a path, the two ends separate the marked basis into two sets with spans $`U,V`$ and the full span is $`U\oplus V`$.

On a path with attachments, cut its first edge at the $`U`$ end. The outer component contains all basis leaves in $`U`$. The other component contains all attached leaves and all basis leaves in $`V`$. For any vector $`a`$ of an attached leaf, its projection to $`U`$ is $`a-\pi_V(a)`$, which belongs to the span on the other side as well as to $`U`$. Hence these $`U`$ projections lie in a subspace of dimension at most $`w`$. The cut at the $`V`$ end gives the same bound on their $`V`$ projections. The attached vectors lie in the direct sum of those two subspaces, which contains at most $`2^{2w}-1`$ distinct nonzero vectors. Sum over the suppressed edges and add the marked basis. This proves (2). Rank one has just one nonzero vector. Combining (2) with (1) proves the cut-rank assertion.
