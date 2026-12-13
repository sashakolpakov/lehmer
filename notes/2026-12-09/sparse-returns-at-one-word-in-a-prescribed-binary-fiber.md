# Sparse returns at one word in a prescribed binary fiber

Let a fair binary word of width $n$ have collision probability $e^{-E}$ at a multiplier of order greater than $\sqrt p$, with $n=\lceil\log_2p\rceil$. Write $v=E/n\to0$, $L=\ln(1/v)$, and $r=\lceil E/L\rceil$. At every such prime there is an irreducible nontorsion unit polynomial $P$ reducing to zero at the multiplier, for which the native fair collision exponent is $E'=E+o(r)$. The stronger archived estimate gives $(E'-E)/r=o(1)$ also at the second cutoff below. All endpoints in the following family agree both modulo $P$ and at the original prime. [Two-return theorem and every-prime comparison](two-collisions-below-the-entropy-scale-in-a-prime-cycle.md)

For fixed $0<\gamma<1$, draw an anchor $w$ from the first tape of two independent fair words conditioned to have the same native endpoint modulo $P$. With probability at least $1-2e^{-\sqrt r}$ there are
$$
 \exp[(1-\gamma-o(1))r\ln L]
$$
other binary words in its own endpoint fiber, at Hamming distance at most $2r$ from $w$. The signed differences from $w$ have distinct normalizations, and the gcd of every two has logarithmic Mahler measure at most $L^{-\gamma}$. One can alternatively select
$$
 \exp[((1-\gamma)/3-o(1))r\ln L]                                      \tag{1}
$$
vertices, including $w$, with the same pairwise gcd and distinct-normalization conclusions for **all** edges of their complete graph. Each edge has weight at most $4r$, and each edge incident to $w$ has weight at most $2r$. Normalization removes a monomial and chooses positive leading coefficient. The common fiber and all the vertices are on the original $n$ binary sites.

## The squared sphere walk pinned to its first word

For any subset $F$ of the binary cube, write $\mu=|F|2^{-n}>0$. Let $A_r$ be convolution with the uniform law on $r$-subsets of the sites, with subsets acting by bit flips. Starting at a fixed tape $w$, the walk $K=A_r^2$ flips $S=M\mathbin\triangle M'$ for independent uniform $r$-subsets $M,M'$. For every $0<\epsilon<1$, all but an $\epsilon$ fraction of anchors in $F$ have
$$
 K1_F(w)\ge\epsilon\mu.                                                 \tag{2}
$$
Indeed $A_r$ is symmetric. For the set $U$ of failing anchors, the uniform cube inner product gives
$$
 \mu(U)^2\le \|A_r1_U\|_2^2=\langle1_U,K1_U\rangle
 \le\langle1_U,K1_F\rangle\le\epsilon\mu\,\mu(U).
$$
In this display $\mu(U)=|U|2^{-n}$. This argument allows any prescribed subset of a fiber.

Fix $w$ and put $\sigma_i=1-2w_i$. For any monic unit polynomial $G$ let $b$ be the maximal size of a dissociated subset of the first $n$ powers modulo $G$. Uniformly over every prescribed residue $z$ in $\mathbb Z[T]/G$ and every $1\le r\le n/4$, the polynomial change satisfies
$$
 \Pr\!\left[\sum_{i\in S}\sigma_i T^i=z\pmod G\right]
 \le \exp(4r^2/n)(Cr/b)^r.                                              \tag{3}
$$
To prove this, condition on $u=|M\cap M'|$. Then $S$ is a uniform subset of size $k=2(r-u)$. With replacement, Fourier inversion at the specified residue is bounded by the integral of the absolute $k$th power of $n^{-1}\sum_i\chi(\sigma_iT^i)$. The translated dissociated-mask moment bound (4) of the linked two-return theorem bounds this integral by $(C_0r/b)^{r-u}$; at $k=0$ use one. Conditioning the $k$ positions to be distinct costs at most $\exp(k^2/n)$. Finally $\Pr(u\ge j)\le\binom rj(r/n)^j$, by a union bound over subsets of the first mask. Summing gives $\exp(4r^2/n)(C_0r/b+r/n)^r$, which implies (3) since $b\le n$. Every prescribed tape also has probability at most $1/\binom nr$ since $M$ and the final tape determine $M'$.

## One native endpoint and all its pair differences

The native endpoint $z$ of an actual fair collision has law $\mu_z^2 e^{E'}$, where $\mu_z$ is the fair density of its fiber $F_z$. Thus $\mu_z\ge e^{-E'-s}$ except with probability at most $e^{-s}$. Given $z$ the first tape is uniform on its fiber. By (2), except on another event of probability at most $e^{-s}$, conditioning the walk from $w$ to finish in $F_z$ costs at most $e^{E'+2s}$. Set $s=\sqrt r$. The same conclusion, with conditioning cost $(\epsilon\mu)^{-1}$, holds for the anchors in (2) of any prescribed fiber or subfamily.

A fixed signed difference of width at most $n$ has at most $J\ll\ln^4(2n)$ nontorsion factors counted with multiplicity. Its noncyclotomic part has at most $2^J$ monic divisors. A divisor $G$ with $H(G)=\ln M(G)\ge h$, $0<h<1$, has $b\ge cnh$ by full-polynomial dissociation. For any previous nonzero signed word $D$ and any fixed binary tape $y_i$, the conditional probability that a fresh vertex $y$ has $H(\gcd(y-y_i,D))\ge h$ is at most
$$
 q_h=\exp(E'+2s+J\ln2+4r^2/n)(Cr/(nh))^r.                              \tag{4}
$$
Here (3) is used at the residue of $y_i-w$, and divisibility is invariant under trimming. The proof uses only the fixed center signs, so the bound holds for every set of previously chosen vertices. All finite inputs for the rank and factor-count estimates are in the [two-return theorem](two-collisions-below-the-entropy-scale-in-a-prime-cycle.md).

At $h=L^{-\gamma}$ we have $q_h\le\exp[-(1-\gamma-o(1))r\ln L]$, since $E'/r=L+o(1)$ and $\ln(n/r)=L+\ln L+o(1)$. The conditional probability of any prescribed tape is at most $q_0=e^{E'+2s}/\binom nr\le\exp[-(1-o(1))r\ln L]$. Comparing a new difference from $w$ with each earlier difference costs $q_h+O(nq_0)$ per comparison. Greedy selection proves the first count.

For (1), suppose there are already $K$ vertices. For a new edge $y-y_i$ and an old edge, (4) gives $q_h$ for each of $O(K^3)$ comparisons. If two new edges $y-y_i,y-y_j$ have a common divisor, it divides $y_i-y_j$, so $O(K^2)$ further comparisons suffice. A duplicate normalization between a new and an old edge prescribes $y$ after choosing the sign and one of at most $2n-1$ shifts. Between two new edges it yields $(1\pm T^a)y=y_i\pm T^a y_j$ with compatible signs in the Laurent polynomial ring. This determines at most one tape for each sign and shift: if the multiplier vanishes the equation would require two equal old vertices. Repeated vertices are excluded as well. Thus the failure probability is at most $C K^3(q_h+nq_0)$ at every step. Since $\ln n=o(r\ln L)$, greedy selection proves (1).

The two-edge conclusion at one anchor also holds with $h=C/L$ for large absolute $C$, and at $r=\lceil E/(L+\ln L-a)\rceil$ with $h=C e^{-a}$ whenever $a\to\infty$ and $a=o(L)$. Indeed (4) is then at most $e^{-cr}$ for large $C$, while $nq_0=o(1)$ by the binomial margin in the two-return theorem. One can start with any nonzero admissible edge already incident to that anchor.

These constructions put the selected vertices in a ball of radius $2r$ about their shared word. Requiring them all to lie on one sphere of radius $r$ imposes an additional condition. A proposed uniform single-list concentration bound of exponent $(1-o(1))r\ln(n/r)$ already fails modulo $G=T^2-T-1$: use signs $(-,-,+)$ on consecutive disjoint triples. For $3\mid r$, unions of $r/3$ full triples give zero, with probability at least $\binom{\lfloor n/3\rfloor}{r/3}/\binom nr=\exp[-(2/3+o(1))r\ln(n/r)]$ as $n/r\to\infty$. This example limits that proof method and does not decide the single-sphere question for slow marked primes.

## An anchor from the actual modular collision

The same family sizes, weights and cutoffs hold with probability at least $1-2e^{-\sqrt r}$ when the anchor is instead the first tape of two independent fair tapes conditioned only on equality at the original prime. The vertices can all have the same value under the entire native projection supplied by the lift. Hence every difference is divisible by the full primitive polynomial defining its space of relations, including the marked factor $P$.

Let $\Pi$ be the archived orthogonal projection at a padded width below $2n$, and $\Gamma$ the image of the modular relation lattice. For an ordinary fair binary tape $Y$ put $a_u=\Pr(\Pi Y=u)$ and $Z_0=\sum_u a_u^2$. Equality after projection implies equality at the marked unit and hence at the prime, so $Z_0\le e^{-E}$. If two tapes agree at the prime, their projected difference belongs to $\Gamma$. At every $g$, the tilted atom comparison gives
$$
 \sum_u a_u a_{u+g}\le Z_0 e^{-\|g\|^2/2}.
$$
Write $T_\Gamma=\sum_{g\in\Gamma}e^{-\|g\|^2/4}$. The same weakly stable lattice estimate, now at Gaussian parameter squared $4\pi$, gives $\ln T_\Gamma\ll n\exp[-c\exp(c'/v)]=o(r)$. Both facts and the kernel description are in the [projected atom and Gaussian lattice estimates (2)–(4)](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#bounding-each-projected-atom-relative-to-the-zero-atom).

Set $A=e^{-E-s}$ with $s>0$. For each fixed $g$, the sum restricted to $a_u<A$ is also bounded by $A\sum_u a_{u+g}\le A$. Taking the geometric mean of the two bounds and summing over $\Gamma$ proves
$$
 \Pr\big[a_{\Pi Y}<e^{-E-s}\mid Y(x)=Y'(x)\big]\le T_\Gamma e^{-s/2},       \tag{5}
$$
where $Y'$ is an independent fair tape. Given the projection of $Y$, its modular value is fixed. The collision conditioning therefore keeps $Y$ uniform in that exact projected fiber. With $s=2\ln T_\Gamma+2\sqrt r$, inequality (2) shows that the cost to condition the pinned walk to return to this fiber is at most $\exp(E+s+\sqrt r)$ except with probability at most $2e^{-\sqrt r}$ under the original modular collision. Since $s=o(r)$, every exponent and cutoff above survives. Projected equality means the signed difference lies in the kernel space, whose rational polynomials are multiples of the full primitive plateau polynomial. Gauss's lemma gives integral divisibility, and trimming removes only a monomial in addition to the leading sign.

The walk from the anchor has just $r$ possible positive Hamming distances. Restricting the neighbors to the most populated one retains at least $1/r$ of either exponential family. All these neighbors can thus share one exact even Hamming radius, at most $2r$, without changing the exponents in the counts.

## A nearly full integral minor at the same anchor

Fix $\kappa>0$ with $2\kappa+\gamma<1$. In the complete graph (1), the edges incident to $w$ can include $n-O(n/L^\kappa)$ signed rows with distinct first changed sites. The corresponding square submatrix on those sites is triangular with diagonal entries $\pm1$. Its rows therefore span a direct summand of that rank in $\mathbb Z^n$. This applies to the placed coefficients before normalization. The probability of the simultaneous conclusions for an actual modular collision anchor is at least $1-O(e^{-\sqrt r})$. The minor is obtained before any optional restriction of the family to a single even radius.

Here is the finite counting argument. Fix the projected fiber $F$ of density $\mu$. Write $N=\binom nr$ and $V=\binom mr$ for $r\le m\le n$. For each anchor $u\in F$ choose a maximal collection of neighbors at distance at most $2r$ in $F$ with two conditions. Their first changed sites relative to $u$ are distinct, and the edges of the complete graph including $u$ have distinct normalizations and pairwise gcd measure at most $h=L^{-\gamma}$. There are at most $n$ chosen neighbors; all choices may depend on $u$. Let $U$ be the anchors with at least $m$ unused first sites. For each $u\in U$, choose any $m$ of these unused coordinates and send $u$ to the $V$ binary centers obtained by flipping $r$ of the chosen coordinates. For a uniform center $C$ let $X$ be its number of received anchors. Then $\mathbb E X=\mu(U)V$, with $\mu(U)=|U|2^{-n}$.

Suppose $C$ receives two distinct anchors $u,u'$. They are at distance at most $2r$. At their first differing coordinate at least one of them differs from $C$, say $u$. That coordinate is unused for $u$. Thus $u'$ would give a new first site, and maximality implies that its addition violates a gcd or normalization condition of the complete graph already chosen at $u$. If $u'$ was already in that graph, it could not give an unused first site.

In the unconditioned walk $A_r^2$ from this fixed $u$, the probability of any such violation is at most
$$
 q_* = C n^3\left( 2^J e^{4r^2/n}(C r/(nh))^r+n/N\right).
$$
This is the same old-edge/new-edge and shared-vertex comparison as in (4), now without paying to return to $F$. All existing vertices and divisors can be chosen after fixing $u$. There are $N^2$ ordered mask pairs from $u$, and any triple $(u,C,u')$ counted above specifies one such pair. Summing over $u\in F$ and allowing either orientation gives $\mathbb E[X(X-1)]\le2\mu N^2q_*$. Since $\mathbb E X\le1+\sqrt{\mathbb E[X(X-1)]}$, the failing fraction satisfies
$$
 \frac{|U|}{|F|}
 \le \frac1{\mu V}+\frac N V\sqrt{2q_*/\mu}.                            \tag{6}
$$

Take $m=\lceil n/L^\kappa\rceil$. For the projected fibers in (5) outside its exceptional set, $-\ln\mu\le E+o(r)$. We have $N/V\le\exp[(\kappa+o(1))r\ln L]$ by the falling-factorial ratio and $r/m=o(1)$. Also $\ln(\mu V)\ge(1-\kappa-o(1))r\ln L$ and $q_*/\mu\le\exp[-(1-\gamma-o(1))r\ln L]$. Thus (6) is exponentially small in $r\ln L$. Conditional on the projected endpoint the original modular collision anchor is uniform, as in (5). On also imposing (2) in its fiber, the resulting near-full system can be extended to all the vertices in (1): retain its existing graph, drop the requirement of a new first site and use (4) for each additional vertex.

There is a sharper outside-coordinate estimate if pairwise arithmetic conditions are omitted. For each $u\in F$, let $J(u)$ be the complement of the first changed positions of *all* other words of $F$ within distance $2r$. The sets of centers obtained by flipping at most $r$ positions in $J(u)$ are pairwise disjoint. At a common center, the first difference of the two anchors would both be a first changed position for each of them and belong to $J(u)$ for at least one. Consequently
$$
 \sum_{u\in F}\sum_{i=0}^{\min(r,|J(u)|)}\binom{|J(u)|}{i}\le 2^n .
$$
For the projected fibers above this gives $|J(u)|=O(n/L)$ for all but an exponentially small fraction of anchors: use $m=\lceil C n/L\rceil$ and $\mu\binom mr\ge\exp[(\ln C-o(1))r]$ for a fixed $C>1$. This last counting inequality holds for every prescribed subset of the cube.
