# Preserving subset sums while excluding sparse multiples of collision polynomials

Fix a word length $a\ge2$ and an integer $k\ge2$. There is an explicit binary linear code $L_{a,k}$ with the following property. For two different words $b,b'$ in the same coset, form the integer polynomial

```math
                   Q(T)=\sum_{i=0}^{a-1}(b_i-b'_i)T^i.
```

Remove its initial monomial, make it monic by fixing the sign, and remove all its cyclotomic factors with multiplicity. The remaining polynomial $N$ is nonconstant. **Every product of $N$ with any collection of cyclotomic polynomials has more than $k$ nonzero coefficients.** This holds simultaneously for all pairs in every coset, whether their subset sums coincide or differ.

For any list $w_0,\ldots,w_{a-1}$ in any abelian group, let $Y$ count all ordinary subset sums and $Y_s$ count those represented in a particular nonempty coset of $L_{a,k}$. Writing $r$ for the binary codimension of the code, one has

```math
                        Y/3^r\le Y_s\le Y .
```

One may take $k=\lfloor c\log a\rfloor$ for any fixed $0<c<2/\log 3$ and all sufficiently large $a$. Then $r=o(a)$, so the logarithmic support per original position differs by $o(1)$, uniformly in the weights. In particular the all-prime assertion of uniform exponential growth at the doubly logarithmic width is equivalent to its restriction to the single zero coset at this choice of $k$. This reduces the problem to words whose actual collisions require a growing number of terms even after their cyclotomic factors have been changed arbitrarily. The required positive exponent still needs a proof. [Natural-width subset-sum problem](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

## Bounding the exponents of a sparse multiple

For concreteness put

```math
 A_k=2^{6\cdot3^{\lceil k/2\rceil} k^2\lceil\log_2(2k)\rceil},
 \qquad U_a=2a(1+\lceil\log_2 a\rceil).
```

If a monic cyclotomic-free polynomial $N\in\mathbb Z[T]$ of degree between one and $a$ and with nonzero constant term has a cyclotomic multiple with at most $k$ terms, it has one of degree at most $A_k a$.

Choose a monic cyclotomic multiple $F$ with as few terms as possible. Its number of terms $j$ lies between two and $k$. Apply Dobrowolski's Theorem 2 at $j$. Both constants $c_1(j),c_2(j)$ in either exponent-symmetry case are bounded above by $A_k$ by the explicit estimates in the theorem. If $\deg F>c_1(j)\deg N$, the degree of its cyclotomic part exceeds $(1-1/c_1(j))\deg F$. In the first alternative, $F=F_0(T^g)$ with $\deg F_0\le c_2(j)$. Some root of $F_0$ is nontorsion, so its $g$ distinct preimages are nontorsion roots of $F$ and belong to $N$. This gives $g\le\deg N$. In the second alternative $F$ is a product of cyclotomic polynomials in monomials times an integer polynomial $F_2$ with strictly fewer terms by Corollary 1. Those removed factors have only roots of unity, so $F_2$, up to sign, is another cyclotomic multiple of $N$. Minimality excludes this alternative. These statements give the degree bound in every case. [Dobrowolski, Theorem 2 and Corollary 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=2)

Every integer $q$ with $\varphi(q)\le a$ satisfies $q\le U_a$. In fact $q\le 2\varphi(q)^2$, by the prime-power formula. Also, if $q$ has $h$ distinct prime divisors, the $`i`$th smallest is at least $i+1$. Consequently $q/\varphi(q)\le\prod_{i=1}^h(i+1)/i=h+1\le1+\log_2 q$. Substituting the first bound into the second proves the claim.

## The code and its codimension

Take the least positive $t$ such that $2^t-1>\max(A_k a,kU_a)$. Choose a primitive element $z$ of $\mathbb F_{2^t}$. The code imposes

```math
             \sum_{i=0}^{a-1} b_i z^{ij}=0
                   \qquad(1\le j\le k,\ j\text{ odd}).
```

For a deterministic choice one may enumerate monic binary polynomials of degree $t$ in coefficient order until finding a primitive one, using irreducibility and order tests, and take the residue of $T$. The construction uses only $a,k$. Each displayed equation imposes at most $t$ binary linear constraints. Squaring in characteristic two gives the equations at every even $j\le k$ as well. This is the consecutive-root check used in binary BCH codes. [BCH bound and Vandermonde argument](https://user.eng.umd.edu/~abarg/626-2009/notes2005/lecture14.pdf)

On reducing a difference $Q$ modulo two, its coefficient vector is the sum of the two binary words. Hence it vanishes at $z^j$ for all $1\le j\le k$ when the words are in the same coset. Each $z^j$ has order at least $(2^t-1)/k>U_a$. A cyclotomic divisor $\Phi_q$ of $Q$ has $\varphi(q)<a$ and divides $T^q-1$ over the integers, so it cannot vanish at any of these field elements. Initial monomials are nonzero there as well. Thus the remaining monic $N$ vanishes at all the same elements, and must have positive degree.

If $N$ has any cyclotomic multiple with at most $k$ terms, the previous degree bound gives a monic such $F$ of degree at most $A_k a<2^t-1$. Its reduction modulo two is nonzero. Let $h_1,\ldots,h_s$, $s\le k$, be the surviving exponents. Then $z^{h_1},\ldots,z^{h_s}$ are distinct and nonzero. Evaluation at $z^1,\ldots,z^s$ forces the matrix $((z^{h_i})^j)_{1\le j,i\le s}$ to annihilate the all-ones vector. The matrix is a Vandermonde times an invertible diagonal matrix. This contradiction proves the assertion on every nonzero difference.

The codimension satisfies

```math
 r\le \min\{a,\lceil k/2\rceil t\},\qquad
 r=O\!\left(k\log(2a)+3^{k/2}k^3\log(2k)\right)
 \quad (2\le k\le a).
```

The latter estimate gives $r=o(a)$ in the stated logarithmic range. For fixed $k$, the explicit choices above give $r\le\lceil k/2\rceil(\log_2 a+O_k(\log\log(3a)))$. When $k$ is even the coefficient of $\log_2 a$ is optimal. Indeed any code with the asserted property has binary minimum distance greater than $k$, since the original trimmed polynomial is itself a cyclotomic multiple of its remaining part. Radius-$`\lfloor k/2\rfloor`$ Hamming balls around its words are disjoint, giving $r\ge\log_2\sum_{i\le\lfloor k/2\rfloor}\binom ai$.

## Recovering ordinary support from any one coset

Select $r$ pivot columns of a binary parity-check matrix of rank $r$. Every binary word can be changed only at these columns to belong to any prescribed nonempty coset. Its original subset sum therefore differs from one in that coset by a signed sum of pivot weights with coefficients in $`\{-1,0,1\}`$. There are at most $3^r$ such corrections, proving the support comparison. The prescribed zero coset requires no measurements of the weights or their sums. The asymptotic inequality preserves the limiting rates of individual sequences and their infima. A statement at an exact numerical endpoint at each finite width can incur the displayed $3^r$ factor.

In the cyclic problem every collision in this coset consequently has a nonconstant cyclotomic-free part requiring more than $k$ terms after every cyclotomic multiplication. Conversely, suppose all collisions from this coset at a particular input have a nonconstant cyclotomic-free part admitting a multiple of that kind with at most $k$ terms, or have only cyclotomic factors after trimming. Then the coset is injective at that input and gives $Y\ge2^{a-r}$. The constraint on all differences comes from the code before a multiplier is selected. [Integer-moment restrictions on binary words](../../research/lehmer-mahler-measure/how-much-binary-growth-survives-prescribing-integer-moments.md) · [Measure estimates from sparse cyclotomic multiples](the-degree-cutoff-for-reciprocal-polynomials-with-three-coefficient-runs.md)

## Two comparisons in one coset recover every shorter equality

There is an exact property for geometric powers at all odd primes. Let $L$ be any binary linear code of codimension $r$ in width $a$, fix one coset, and take $m\ge1$ such that $(2r+1)m\le a$. For each pair of different words in the first $m$ sites there are two pairs of words in the fixed coset such that, **simultaneously for every odd prime and every nonzero multiplier**, the original two sums agree exactly when both new comparisons agree. The pairs are chosen using only the code and the original words. In the code constructed above, each of the two new differences individually has the stated lower bound on the number of terms after the cyclotomic factors are changed.

Let $Q$ be the signed difference of the original two words. Partition the first $(2r+1)m$ positions into disjoint length-$`m`$ windows. At most $r$ of the windows contain pivot sites for the parity checks. From the remaining windows choose $r+1$. In each, compute the binary syndrome of the translate of $Q\bmod2$. The $r+1$ syndromes are linearly dependent in dimension $r$. Take a nonempty collection of their windows with syndrome sum zero, and write $J$ for its set of starting indices.

Write the two original words in the indicated order in every window of $J$, producing two longer words with equal syndrome. Fill their unoccupied pivots identically to reach the prescribed coset. The difference is $D_+=Q\sum_{i\in J}T^i$. For a second pair, interchange the words in just the first window $h=\min J$ and adjust the common pivot filler for this new pair. The syndrome of the difference is unchanged in characteristic two, so the same coset can again be reached. The second signed difference satisfies

```math
               Q\mid D_+,\quad Q\mid D_-,\qquad D_+-D_-=2T^h Q .
```

Both differences are nonzero over the integers, since the translated windows are disjoint. The common zeros of the two differences away from zero are exactly the zeros of $Q$ in every field of characteristic different from two, even if $J$ has just one member. In characteristic zero the monic gcd after stripping initial monomials is the monic trim of $Q$. Thus a simple factor of an original return can still be recovered from pairs of returns whose individual cyclotomic-free parts all require many terms.

## Removing these returns directly from the ordinary collision probability

For two independent, uniformly random binary words $b,b'$ of length $a$, let $J$ be the probability that their original group sums coincide. Define $J_{>k}$ by counting the same pairs, keeping equal words and keeping a pair of different words only when its monic cyclotomic-free part is nonconstant and requires more than $k$ terms after every cyclotomic multiplication. Then for all groups and weights,

```math
 0\le J-J_{>k}
 \le 2^{-a}\exp\!\left(O\!\left(\sqrt a+k\log(2a)
                         +3^{k/2} k^3\log(2k)\right)\right)
 \qquad(2\le k\le a).
```

In particular, for $k=\lfloor c\log a\rfloor$ as above, retaining these collisions changes $-a^{-1}\log J$ by $o(1)$ uniformly. Indeed equal words alone give $J_{>k}\ge2^{-a}$.

To see this, count every nonzero signed difference of length $a$ which the restriction discards, even if the original group sums differ. For its monic trim, $M(N)=M(Q)\le\sqrt a$ by Jensen and Parseval. When $N\ne1$, use the sparse multiple $F$ of degree at most $D=A_k a$ proved above. Its measure equals $M(N)$. By the sparse coefficient bound, each coefficient of $F$ has magnitude at most $2^k\sqrt a$. There are at most $k(D+1)^k(2^{k+1}\sqrt a+1)^k$ choices, and each $F$ determines its core by factorization. This contributes at most the last two terms of the displayed exponent, including the option $N=1$. [Akhtari and Vaaler, Theorem 1.1](https://arxiv.org/abs/1810.12413)

Every cyclotomic product of degree below $a$ has a unique expression $\prod_{j\ge0}H_j^{2^j}$ with squarefree cyclotomic products $H_j$ of degree at most $a/2^j$, by binary expansion of each multiplicity. The squarefree cyclotomic partition estimate bounds the number of such $H_j$ through degree $s\ge1$ by $\exp(O(\sqrt s))$. Summing $\sqrt{a/2^j}$ gives $O(\sqrt a)$. At most $2a$ choices of sign and initial monomial restore the original difference. Finally the probability of any prescribed signed difference of Hamming weight $w$ is $2^{-a-w}$. This proves the uniform error bound. [Squarefree cyclotomic partition asymptotic](cyclotomic-partitions-and-the-last-exceptional-degree.md#two-finite-counts)

The ordinary positive support rate is equivalent to an exponentially decaying $J$ at the same sequence of widths, with a possible change of positive constant. In one direction Cauchy–Schwarz gives $Y\ge1/J$. In the other, if $Y\ge\exp(\eta a)$, the shattering bound for lexicographically first representatives gives at least $\delta(\eta)a$ dissociated positions, for some $\delta(\eta)>0$. Conditioning on the complementary bits bounds every ordinary atom and hence $J$ by $2^{-\delta(\eta)a}$. Thus a uniform positive collision bound on the restricted $J_{>k}$ is another sufficient and necessary finite-group test. It uses the original independent words. [Dissociated positions and the shattering bound](../../research/lehmer-mahler-measure/one-positive-abel-trace-at-three-quarters-detects-slow-binary-subset-sums.md#an-upper-bound-from-dissociated-positions)
