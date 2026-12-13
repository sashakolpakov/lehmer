# Reading ordinary prime subset sums from the matching spectrum

Let $x$ be nonzero modulo a prime $p$. A word $U$ of length $n$ is a polynomial with coefficients in $`\{0,1\}`$ and degree below $n$, allowing the zero word. Let $S_n(x)$ be its possible evaluations at $x$ and put $Y=|S_n(x)|$. Form a simple bipartite graph $B$ by putting one edge between $U(x)$ on the left and $U(x^{-1})$ on the right for each **distinct attainable pair**. Keep the occupied vertices on each side of two copies of the additive prime cycle. Reversing the digits changes $U(x^{-1})$ into $x^{1-n}$ times the ordinary forward evaluation of the reversed word. Both sides therefore have $Y$ vertices. All operations defining $B$ take place at this one prime.

Let $m_j$ count the matchings with exactly $j$ edges in $B$, including $m_0=1$. Write $Z(t)=\sum_j m_j t^j$ for the monomer–dimer partition function and $\nu=\deg Z$. If $\lambda_1,\ldots,\lambda_\nu$ are the squared **positive** roots of the ordinary matching polynomial, including multiplicities, then
```math
  \sqrt{Y/2}\ \le\ \nu\ \le\ Y,\qquad
  \nu/2\ \le\ Z'(1)/Z(1)\ \le\ \nu,\qquad
  \#\{i:\lambda_i\ge 1/2\}\ \ge\ \nu/4.                              \tag{1}
```
In particular, at $n=\lfloor\log_2 p\rfloor$ uniform exponential ordinary growth on the high-order marks is equivalent to a uniform exponential lower bound for this one root count, or for the single expected matching size $Z'(1)/Z(1)$. These equivalences hold in both directions separately at every prime. At every hypothetical high-order sequence with $\ln Y=o(n)$, the root count, expected matching size, and maximum matching all have logarithm $(1-o(1))\ln Y$. The stronger comparison at small growth is proved below.

## One common set of ordinary words

Join two words in a second graph if their difference $W$ satisfies $W(x)W(x^{-1})\ne0$ in the prime field. A clique is precisely a list of words distinguished separately at both multipliers. Its greatest size is $\nu$. Every independent set of words has all its paired endpoints in a single row or a single column. Indeed, once two distinct pairs on the same row with different columns are present, a third pair meeting both must be on that row. The column argument is identical, and a single pair belongs to either of its two stars. A cover by rows and columns is therefore equivalent to a coloring, and the minimum size of the cover equals $\nu$ by the bipartite matching theorem.

Put $k=\lfloor n/2\rfloor$. In the low block of $k$ sites choose a word by sampling its first endpoint uniformly from $S_k(x)$ and using one representative per value. In the next block choose a word independently by making its second endpoint uniform on $S_k(x^{-1})$. Set any remaining bit to zero. The final law puts mass at most $1/|S_k(x)|$ on each row and each column, since convolution with an independent variable cannot raise the maximum atom. Any row–column cover has size at least $|S_k(x)|$. The block decomposition gives $Y\le 2|S_k(x)|^2$, with factor one for even $n$. This proves the first pair of bounds in (1). Another choice is the uniform law on all words. Both marginals have its ordinary maximal atom $e^{-E}$, hence $\nu\ge e^E$.

## The monomer–dimer count at one positive activity

Under the probability assigning a matching $M$ mass proportional to $t^{|M|}$, its mean size is $tZ'(t)/Z(t)$. Fix a maximum matching $M_0$, write $j=|M|$, $i=|M\cap M_0|$, and let $u$ be the number of edges of $M_0$ with neither end matched by $M$. For each fixed edge of $M_0$, adding it bijects the matchings missing both its ends with matchings containing it. Thus $\mathbb E_t u=t^{-1}\mathbb E_t i$. At most $2j-i$ edges of $M_0$ touch the endpoints of $M$. Consequently
```math
 \nu\le 2\mathbb E_t j+(t^{-1}-1)\mathbb E_t i .
```
At $t=1$ this proves the second pair of bounds. A disjoint union of edges attains its lower endpoint.

The matching polynomial is $z^{2Y}Z(-1/z^2)$. Its roots are real by Heilmann and Lieb, so $Z(t)=\prod_{i=1}^\nu(1+t\lambda_i)$ with $\lambda_i>0$. In particular $Z'(1)/Z(1)=\sum_i\lambda_i/(1+\lambda_i)$. For $0<q<1$, each term below $q$ contributes less than $q/(1+q)$ and the others contribute at most one. At least $(1-q)\nu/2$ of the $\lambda_i$ must therefore be at least $q$. This proves (1). Their sum is $m_1=|E(B)|\le 2^n$, by comparison of the linear coefficients in $Z$. Pigeonholing the roots of size at least $1/2$ produces one dyadic band $[2^a,2^{a+1})$ with $-1\le a\le n$ containing at least $\nu/[4(n+2)]$ squared roots. [Heilmann and Lieb, Theory of monomer–dimer systems](https://doi.org/10.1007/BF01877590)

The polynomial and its roots are defined from the graph independently of any edge signing. The matching polynomial is also the expected characteristic polynomial of the symmetric bipartite adjacency matrix with independent fair edge signs. In the determinant expansion, a permutation containing a cycle of length at least three has an unpaired edge sign and zero mean. Fixed points and transpositions give exactly the matching terms. The roots above refer to this expected polynomial. The unsigned incidence matrix gives another estimate below.

## A fixed eigenvalue threshold for an actual positive operator

Put an independent fair sign on every **distinct** attainable incidence, and use zero on all other pairs, to form a random real matrix $W_\pm$ on the two copies of the prime cycle. Define $N(W_\pm)$ as the number of eigenvalues of $`W_\pm^*W_\pm`$ in $[1,\infty)$, with multiplicity. For every prime, width and $0<\eta<1/2$,
```math
 \Pr\left(N(W_\pm)<(1/2-\eta)\nu\right)\le e^{-2\eta^2\nu},
 \qquad N(W_\pm)\le\nu .                                                \tag{3}
```
Thus at least $\nu/4$ actual eigenvalues exceed or equal one with probability at least $1-e^{-\nu/8}$. The signing is sampled without computing a matching.

For the proof take the square submatrix on the ends of a maximum matching and order its two sides to put that matching on the diagonal. Denote the submatrix by $C$, its diagonal by $D$, and the submatrix with opposite diagonal signs by $C'=C-2D$. The matrix $D$ preserves Euclidean length. In the right singular subspace of $C$ for singular values strictly below one, $`\|Cv\|<\|v\|`$ for every nonzero vector. The analogous subspace for $C'$ has trivial intersection with it: the triangle inequality would contradict $`\|(C-C')v\|=2\|v\|`$. Therefore their codimensions sum to at least $\nu$. After fixing the off-diagonal signs, symmetry under flipping the entire diagonal gives $\mathbb E N(C)\ge\nu/2$, where $N(C)$ uses singular values at least one.

Changing one diagonal sign changes $N(C)$ by at most one. To see the rank-one bound intersect a subspace on which $`\|Cv\|\ge\|v\|`$ with the kernel of the perturbation and use the singular-value min–max principle in both directions. Expose the $\nu$ independent diagonal signs in order. Each increment of the conditional-mean martingale lies, conditionally on the past, in an interval of length at most one. The exponential moment bound $e^{s^2/8}$ for a centered variable in such an interval and Markov's inequality give the lower tail $e^{-2\eta^2\nu}$. Enlarging a submatrix cannot decrease its singular values at a fixed index, by the min–max principle or contraction by coordinate projections. Finally the rank of any matrix supported on $B$ is at most $\nu$, since every nonzero minor gives a matching from a nonzero permutation term. These facts prove (3).

There is also a deterministic pair of signings if a maximum matching is available. Take the unsigned incidence and the matrix with just the signs on this matching flipped. The same intersection argument guarantees that one of them has at least $\nu/2$ squared singular values at least one. For either operator, the sum of all its eigenvalues is $|E(B)|\le2^n$. Hence on the event in (3) some dyadic annulus between one and $2^n$ contains at least $(1/2-\eta)\nu/(n+1)$ eigenvalues.

Cauchy–Binet also gives $`\mathbb E\det(I+tW_\pm^*W_\pm)=Z(t)`$: expand each squared minor and average the edge signs, leaving one term for every matching on its row and column sets. This identity gives the matching-root interpretation above for the averaged characteristic polynomial. Estimate (3) applies to the individual signed operator.

## The loss at every slow high-order mark

Assume $n=\lfloor\log_2p\rfloor$, $\mathop{\rm ord}_p(x)>p^{1/3}$, and that $E/n$ is below a sufficiently small absolute constant. With $E$ the negative natural logarithm of the fair word's largest atom, put
```math
       w=\frac{(\ln2)\ln p}{8E},\qquad
       \epsilon=K(1+w)e^{-2w}
```
for an absolute $K$. At every sufficiently large prime, every vertex of $B$ has degree at most $e^{n\epsilon}$. In consequence
```math
       0\le\ln Y-\ln\nu\le n\epsilon .                                  \tag{2}
```

Here the observed-atom lift applies with width comparable to $\ln p$ and parameters uniform over a fixed compact interval of width ratios, as seen from its proof using upper and lower ratio bounds. Equivalently apply the stated ceiling-width theorem to $n'$ equal to $\lceil\log_2p\rceil$; the extra bit changes the atom exponent by at most $\ln2$. To obtain the specific value of $w$ above apply its proof at width $n$ directly. It constructs a marked integral unit $\alpha$ reducing to $x$, of log Mahler measure $H\ll E/n$. In its rational relation subspace $V$, each integral word difference vanishes at $\alpha$. In each individual width-$`n`$ modular fiber there are at most $\exp(Kn(1+w)e^{-2w})$ distinct orthogonal projections off $V$. Thus each such fiber contains at most this many **distinct values** $U(\alpha)$. This uses the projection count for each fiber before the proof takes its largest atom. For small enough $E/n$ the minimal polynomial is reciprocal, by Smyth's nonreciprocal bound; cyclotomic labels would also have the required reciprocal equality. Reduction of equality at $\alpha$ now gives equality at $x^{-1}$ as well, by conjugating to $\alpha^{-1}$ and using $x\ne0$. This proves the degree bound on the left. Reversal and nonzero rescaling interchange the sides, giving the same bound on the right. [Observed-atom inverse and projection estimate](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

There are at least $Y$ edges. Each vertex in a minimum vertex cover can cover at most $e^{n\epsilon}$ edges, giving (2). Since $E\le\ln Y$ and $w\asymp n/E$, we have $n\epsilon=o(E)$ whenever $E/n\to0$. At the stated orders $Y\to\infty$ even by distinctness of the individual powers. Thus all the log comparisons after (1) hold. If $n\epsilon<\ln2$, the graph is a matching on all $Y$ pairs, $Z(t)=(1+t)^Y$, and all its squared positive matching roots equal one. The conclusions concern every small-growth prime, with no hypothesis on spectral annulus abundance.

The stronger all-prime exact-partition theorem shows that $E\le c n\ln\ln n/\ln n$ already suffices for $B$ to be a matching on all $Y$ endpoints, with an absolute $c>0$ for all sufficiently large $n$ at the stated orders. It supplies the same complete binary partition at a marked unit of $H\le E/n+O((E/n)^2)$, whose minimal polynomial is reciprocal. Thus even a single nonunit squared positive matching root, or a single row of degree at least two, implies $E\gg n\ln\ln n/\ln n$ here. Conversely if all squared positive matching roots equal one then their sum $|E(B)|$ is $\nu$, so all edges are disjoint. [All-prime exact transfer for small binary atoms](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-geometric-binary-fibers-at-every-prime.md)

There is a simultaneous masked version. For any chosen set $J$ of $s$ sites use only the bits in $J$ in defining the two endpoints. Padding the sparse word with zeros carries the low subspace for the same cutoff $w$ into $V$, by the quotient determinant comparison in the lift. In one modular fiber the projected masked words lie in a translated lattice in a ball of radius $\sqrt s/2$ and rank at most $s$. The same Gaussian estimate gives at most $e^{s\epsilon}$ native values. Reflection of the mask applies the same argument on the right. Therefore, writing $Y_1,Y_2$ for the two possibly different masked support sizes and $\nu_J$ for their incidence matching size, we obtain
```math
          e^{-s\epsilon}\max(Y_1,Y_2)\le\nu_J\le\min(Y_1,Y_2).
```
Every pair of masked words gives the same collision answer at both marks when $s\epsilon<\ln 2$. All masks use the same native mark as in (2). [Projected-lattice argument on each mask](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#testing-a-largest-native-dissociated-set)

## A positive operator directly on the prime cycle

Take the unsigned $0/1$ incidence matrix $A$ of $B$, with zeros on unoccupied vertices. Write $W=D_L^{-1/2}AD_R^{-1/2}$, using zero on any vanishing degree. Cauchy–Schwarz on the sum over edges gives $`\|W\|\le1`$, with equality at the square-root degree vectors. Let $b$ be the maximum degree on either side. Then
```math
 \mathop{\rm Tr}(W^*W)=\sum_{u\sim v}\frac{1}{d_ud_v}\ge Y/b,
 \qquad
 \#\{\lambda(W^*W)\in[1/(2b),1]\}\ge\frac{Y}{2b-1}.
```
For the trace estimate, each occupied row contributes at least $1/b$. For the count, there are at most $Y$ nonzero eigenvalues, and each lies in $[0,1]$. With (2) this also retains $(1-o(1))\ln Y$ in the logarithm at every sequence of slow marks. Its cutoff can vary with the prime. The matching-polynomial cutoff in (1) is fixed.

## Two finite examples

At $p=71$, $n=6$, and $x=3$ the order is $35$. The original 64 words give 47 residues at each mark and 64 distinct joint pairs. A matching of size 36 and a cover of size 36 certify the chromatic and clique numbers. Each of the graph's connected components has at most five vertices. Deletion at a vertex gives $Z(1)=1349945170560000$ and $Z'(1)/Z(1)=2263/105$. Exactly 34 squared positive matching roots strictly exceed $1/2$, by the sign variations after shifting the real-rooted polynomial. [Exact verification](verify_prime_reversal_matching.py)

At $p=5$, $x=2$ and width five the incidence has 12 edges and a matching of size five. Across all $2^{12}$ signings, the exact counts of Gram eigenvalues at least one are two in 512 cases, three in 2560 cases and four in 1024 cases. The verifier counts the real roots of the shifted Gram characteristic polynomial with integer arithmetic.

For a permutation example, take either of the two degree-ten Lehmer roots of order $(p-1)/2$ at the 6144-bit prime of RFC 3526 group 17. At width $6143$ the norm calculation gives exact native transfer. The reciprocal irreducible polynomial implies reversal preservation, so every occupied vertex has degree one and $Z(t)=(1+t)^Y$. The real expanding conjugate $\lambda$ is between $1.17628$ and $1.17629$. Its ordinary support has $Y\ge\lambda^{6142}$ by the maximum-gap bound for sums of the real powers with $1<\lambda<2$. Here $117628^{6142}>2^{1438}100000^{6142}$. Thus more than $2^{1438}$ eigenvalues of the unweighted $`W^*W`$ are exactly one, as are all $Y$ squared positive matching roots. [Real support and prime-field certificates](how-many-colors-the-binary-trace-graph-at-a-salem-number-needs.md#two-multipliers-in-a-prime-cyclic-group)

At moving primes the gap between $Y$ and the matching size can itself be exponential in $n$ when the original growth rate stays positive. The tensor construction using roots of the golden polynomial gives such an example at the natural binary width. [Golden-ratio construction and prime transfer](how-many-ordinary-sums-can-be-matched-under-reversal-at-the-binary-width.md#keeping-the-natural-width-at-the-reducing-primes)

The missing bound is a positive absolute exponential rate for the expected matching size, or equivalently for the fixed matching-root count, over all high-order marks. The comparisons above transfer this bound in either direction with no exceptional primes.
