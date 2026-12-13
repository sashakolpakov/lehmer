# How one parity collision detects ordinary subset-sum growth

Let $p$ be an odd prime and $x\in\mathbb F_p^\times$. Take two independent uniformly random subsets of $`\{0,\ldots,n-1\}`$, write their generating polynomials as $U,V$, and put $G=U-V$. Define

```math
 Q_n(x)=\Pr[G(x)=0],\qquad
 R_n(x)=\Pr[G(x)=0,\ G(-x)\ne0].
```

The second probability counts pairs whose sums at $x$ agree and whose contributions from the even positions differ. Write $J=\lceil\log_2n\rceil$. For every $n\ge1$ and every $x$,

```math
 Q_n(x)-2^{-n}\ \le\ \sum_{j=0}^{J-1} R_n(x^{2^j}).                   \tag{1}
```

All the counts on the right use the original width $n$. The diagonal probability $2^{-n}$ is exact. In particular, writing $S_n(x)$ for the ordinary subset sums of $1,x,\ldots,x^{n-1}$,

```math
 |S_n(x)|\ \ge
 \ \frac{1}{2^{-n}+\sum_{j\lt J}R_n(x^{2^j})}.                           \tag{2}
```

This holds pointwise in the prime and multiplier, with no hypothesis about which signed relations exist. It also bounds the collision entropy $-\ln Q_n(x)$ from below. It complements the [simultaneous tests at several powers](counting-one-binary-collision-through-successive-squarings.md), which require the same pair to pass every test.

## Splitting and reordering the positions

At level $j$ put $a=2^j$ and $y=x^a$. In the word difference, group together positions having the same residue $h$ modulo $a$. The polynomial within this group is $G_h(T)=\sum_{i\equiv h\bmod a}G_i T^{(i-h)/a}$. Let $A_j$ be the event that $G_h(y)=0$ for every nonempty group. The children of a group are its even and odd positions in this indexing. Thus $A_{j+1}\subseteq A_j$. As $p$ is odd, on $A_j$ both children in a group have equal subset sums exactly when $G_h(-y)=0$. The endpoints of this decreasing sequence give

```math
  \Pr A_0=Q_n(x),\qquad \Pr A_J=2^{-n},\qquad
  Q_n(x)-2^{-n}=\sum_{j\lt J}\Pr(A_j\setminus A_{j+1}).
```

Reorder the groups consecutively into a new pair of words of the same width, and evaluate them at $y$. This is a permutation of independent fair bits. Form a matrix with one row per group and two columns according to the global parity in the reordered words. A cell is the difference of the weighted sums in that cell at $y$. The cells are independent. Each has a symmetric distribution maximal at zero by the autocorrelation Cauchy–Schwarz inequality. Reordering multiplies the contribution of each group by a nonzero scalar, and possibly exchanges its two parities. Thus $A_j$ means all row sums vanish, and $A_{j+1}$ means all entries vanish. A zero total with a nonzero column sum is exactly the test counted by $R_n(y)$.

For independent entries with these laws, the probability of zero rows and at least one nonzero entry is at most the probability of zero total and a nonzero column sum. This statement works for any number of columns and any finite abelian group. Arrays already having nonzero column sums count directly. In each other nonzero array with zero rows and zero columns, keep its lexicographically first nonzero entry $v$ at position $(h,r)$, erase all other entries of its row and column, and negate every entry outside that row and column. The latter submatrix originally summed to $v$, so the new total is zero. Both the pivot row and pivot column sum to $v$. This map is injective: the pivot remains lexicographically first, and the original zero rows and columns determine every erased entry. Negation preserves each cell weight and erasing an entry can only increase it. The image has a nonzero row and is disjoint from the arrays already counted. This proves the probability comparison. Applying it at each level proves (1), and Cauchy–Schwarz gives (2). The constant one in (1) is attained at $n=2$, $x=1$, for every odd $p$.

## Keeping the multiplier fixed

For any partition $\mathcal P$ of the original positions let $F(\mathcal P)$ be the probability that the word sums agree separately on every part, using the original weights $x^i$. Let $\mathcal P\wedge\mathcal R$ be common refinement, and $\mathcal P\vee\mathcal R$ the finest common coarsening. The same injection gives

```math
 F(\mathcal P)+F(\mathcal R)
       \le F(\mathcal P\wedge\mathcal R)+F(\mathcal P\vee\mathcal R).     \tag{3}
```

Use rows and columns for the two partitions and an entry for each intersection. An empty cell is identically zero. The arrays being mapped have zero total in each join part. After the change the join part containing the pivot still totals zero, and the other parts have been negated. This proves (3). It also applies to any independent, symmetric, zero-modal variables, including differences of independent copies of nonidentically distributed group elements.

In particular let $R^{(b)}_n(x)$ be the probability of total agreement at $x$ with a disagreement on at least one residue class of positions modulo $b$. For any integers $b_1,\ldots,b_t$ whose least common multiple is at least $n$,

```math
             Q_n(x)-2^{-n}\le\sum_{i=1}^t R^{(b_i)}_n(x).                \tag{4}
```

Indeed subtract $F$ from the constant $Q_n(x)$ and iterate (3), using that $F$ of any coarsening never exceeds $Q_n(x)$. The common refinement in (4) consists of single positions. The same conclusion holds for any family of partitions that separates positions, for instance the binary digits of their indices. All tests in (4) keep $x$ fixed; an odd prime stride requires only grouping indices, so it makes sense even if the field lacks the corresponding roots of unity.

## A sparse collision at an odd prime stride of the original multiplier

Suppose $\mathop{\mathrm{ord}}_p(x)\ge n$, set $s=\ln |S_n(x)|$, and assume $\lambda=\ln(n/s)\ge4$. Put $m=\lceil s/\lambda\rceil$. There is an odd prime $q\ll\ln(2m)$ and a signed difference $B$ of two subsets of the original $n$ positions such that

```math
 B(x)=0,\qquad
 \sum_{i\equiv a\bmod q} B_i x^i\ne0\ \text{for some }a,\qquad
               0<|\{i:B_i\ne0\}|\le 2m.                                 \tag{5}
```

Both subsets can be taken to have exactly $m$ elements. For the same $q$ the ordinary fair-pair probability satisfies $R^{(q)}_n(x)\ge 4^{-2m}/(2|S_n(x)|)$. The stride is bounded in terms of the observed support. The hypotheses allow the differing positions to span the entire word.

Choose an odd squarefree integer $D$ between $m$ and $3m$ whose prime factors are $O(\ln(2m))$. To see this, take the first odd primes until their product reaches $m$. The largest one is $O(\ln(2m))$ by the Chebyshev bound for the sum of the logarithms of the primes. Consecutive divisors of this product, in increasing order, have ratio at most three. This holds for the divisors of $3$ and persists when adjoining the next prime $q$, since the old divisors and their $q$-multiples each have this spacing and $q\le3$ times the old product by Bertrand's postulate. Take the first divisor at least $m$. [Chebyshev’s estimates and Bertrand’s postulate](https://homepage.univie.ac.at/dietrich.burde/papers/burde_81_annt_course.pdf#page=49)

The order assumption gives $|S_n(x)|\ge n+1$ and hence $m\ge2$.

Use the first $m$ residue classes $i$ modulo $D$. In each, choose independently exactly one of the $b=\lfloor n/D\rfloor$ positions $i,i+D,\ldots,i+(b-1)D$. Compare two independent words sampled in this manner. Each of the $m$ contributions is a difference of two independent observations with the same law, so (3) applies to partitions of these $m$ choices. All selected powers within a class are distinct by the order hypothesis. Consequently the probability of agreement in every individual class is $b^{-m}$. The probability of total agreement is at least $e^{-s}$ by Cauchy–Schwarz. To bound $b^{-m}$ put $t=s/m$. Then $\lambda/2\le t\le\lambda$ since $s\ge\lambda$. For $m\ge3$, $D\le3m$ gives $b e^{-t}\ge e^{\lambda-t}(t/3-e^{-\lambda})\ge\lambda/3-e^{-\lambda}>2^{1/3}$. The middle expression decreases with $t\ge2$. For $m=2$ use $D=3$ and replace $t/3$ by $2t/3$, giving $b e^{-t}>\sqrt2$. In both cases $b^{-m}\le e^{-s}/2$.

The partitions of the $m$ classes by the prime factors of $D$ separate all classes. Each agrees with the partition of the actual selected positions modulo that prime. Equation (3), iterated as in (4), therefore gives a prime $q\mid D$ with event probability at least $e^{-s}/(2\omega(D))$ under this sampling, where $\omega(D)$ is the number of distinct prime factors. Each such event yields (5).

For a particular prime and word there is also an exact finite condition. Any odd squarefree $D\ge m\ge2$ with $b=\lfloor n/D\rfloor$ and $b^m>|S_n(x)|$ gives the same existence conclusion on at most $2m$ sites, with $q$ dividing $D$. The probability bound under one-per-class sampling is $(1/|S_n(x)|-b^{-m})/\omega(D)$. Thus the slowness assumption above is needed only for the stated closed-form choices of $m$ and $q$.

Finally fix the witnessed differences on their $w\le2m$ nonzero positions of two ordinary independent fair words, at cost $4^{-w}$. The other positions have probability at least $Q_n(x)$ of positive agreement, because adding independent positions contracts the squared $\ell^2$ norm of the word law. Conditional on that agreement, their contribution to the witnessed residue class has a symmetric law by interchanging the two words. Any specified nonzero value has probability at most $1/2$ at odd $p$. Thus with probability at least $4^{-w}Q_n(x)/2$ the combined words pass the same stride test. This proves the fair-pair estimate.

## The finite graph and the order cutoff

Let $\nu_{m,u}$ be the distribution of a difference of two independent binary sums at $u$ of width $m$. Splitting even and odd positions gives the one-coordinate identity

```math
 R_n(y)=\sum_{z\in\mathbb F_p^\times}
     \nu_{\lfloor n/2\rfloor,y^2}(z)
     \nu_{\lceil n/2\rceil,y^2}(yz).
```

Indeed the positive equality determines the even difference as $-y$ times the odd difference. The negative disagreement requires that the latter be nonzero, and the even difference law is symmetric. For even $n$ both factors use the same function. The graph in this formula consists of the cycles of $z\mapsto yz$ on the nonzero field elements, each of length $\mathop{\mathrm{ord}}_p y$.

Suppose $R_n(y)\le B$ for every $y$ of order greater than $D$ at this prime. Then $Q_n(x)\le2^{-n}+J B$ for every $x$ of order greater than $nD$: the largest tested exponent $2^j$ is less than $n$. For $x$ of odd order the same conclusion requires only $\mathop{\mathrm{ord}}_p x>D$, since squaring preserves its order. More precisely, for any nonempty set $\mathcal O$ on which squaring acts by permutation, at this individual prime,

```math
  \max_{y\in\mathcal O}R_n(y)\ \le\ \max_{x\in\mathcal O}Q_n(x)
       \ \le\ 2^{-n}+J\max_{y\in\mathcal O}R_n(y).
```

The same inequalities hold with normalized averages over $\mathcal O$. Thus the single-edge count and ordinary collision probability on each odd doubling orbit have the same exponential rate whenever the latter exceeds its diagonal by an exponential factor.

## A fixed single-edge estimate equivalent to Lehmer

Set $n=\lceil\log_2 p\rceil$. A uniform Mahler gap is equivalent to the following statement: for some fixed $\eta>0$, outside a set of primes of relative density zero, $R_n(y)\le p^{-\eta}$ for every $y$ of order greater than $2n^2$.

For the forward implication, the all-prime inverse theorem for the largest atom of an ordinary binary sum gives a monic marked nontorsion unit with $\ln M\ll (-\ln m_n(y))/n$ whenever the largest atom $m_n(y)$ has sufficiently small normalized negative logarithm. A Mahler gap therefore gives $R_n(y)\le Q_n(y)\le m_n(y)\le p^{-\eta}$ at every sufficiently large prime. [Observed-atom lifting theorem](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

For the converse, fix $0<\eta<1$ satisfying the stated bound, decreasing it if necessary. At each nonexceptional prime (2) gives at least $p^\eta/(1+J)$ ordinary sums at every multiplier of order greater than $2n^3$. If the gap failed, choose a fixed nontorsion algebraic unit $\alpha$ with $\ln M(\alpha)<(\eta/2)\ln2$. At primes splitting completely in its normal closure, reduce it to $x$. Counting native endpoints in the fixed archimedean embedding lattice gives $|S_n(x)|\le (C_\alpha n)^{\deg\alpha} M(\alpha)^n$. This is eventually less than the finite lower bound. The split primes have positive proportion on every sufficiently large dyadic interval. Removing primes dividing a norm of $\alpha^i-1$ for $1\le i\le 2\lceil\log_2(2X)\rceil^3$ preserves this proportion on $[X,2X]$, since the log of the product of these absolute norms is $O_\alpha((\ln X)^6)$. This supplies the required order greater than $2n^3$ and proves the converse. [Lattice count and split-prime argument](counting-one-binary-collision-through-successive-squarings.md#split-reductions-in-the-absence-of-a-gap)

The unresolved estimate concerns a single dilation of the explicit half-word difference distribution. Formula (2) transfers any bound on this overlap to the ordinary cube with only the displayed logarithmic factor.
