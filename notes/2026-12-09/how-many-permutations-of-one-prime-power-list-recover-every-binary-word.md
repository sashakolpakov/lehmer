# How many permutations of one prime power list recover every binary word?

Fix a width $n\ge6$. A layout $\pi$ assigns the bits of the original word to the sites $1,y,\ldots,y^{n-1}$ in the order prescribed by a permutation. Each output
$$
 X_\pi(w;y)=\sum_{i=0}^{n-1} w_{\pi(i)} y^i
$$
belongs to the original support $S_n(y)$ and has the original fair law when $w$ is uniform. Write $b=b_n(y)$ for the largest size of a set of sites with all its binary sums distinct. Require $y$ to have multiplicative order greater than $n$; the statement allows characteristic zero and infinite order as well.

There is an absolute $C$ and, for each $n$, **one list of permutations chosen independently of both the prime and the multiplier** such that its first $1+\lceil C n/b\rceil$ outputs recover every binary word at every eligible multiplier over every odd prime field. The same schedules work over all odd-characteristic field extensions and at complex numbers. More precisely the first layout is the identity, the remaining layouts can be taken independently uniform, and the asserted simultaneous success has probability at least $1-O_A(n^{-A})$ upon using $C_A$ in place of $C$. A successful schedule recovers every power substitution $X(w;y^j)$ simultaneously, at the same width, by decoding the underlying word.

Any $K$ layouts recovering every word satisfy $K H(X_\mathrm{id})\ge n\ln 2$ by Shannon subadditivity, and $|S_n(y)|^K\ge 2^n$. Conversely exponential original support implies $b\gg n$ by Sauer–Shelah on the lexicographically first representatives. Indeed any shattered site set must be dissociated, since otherwise replacing the later of two equal partial sums would contradict the representative rule. Thus the density-one finite-prime form of Lehmer is equivalent to a **fixed** bound on the number of layouts required by a single schedule per width simultaneously at every prescribed mark on that set of primes. The existing unconditional dissociation bound gives $O((\ln(3g)/\ln\ln(3g))^3)$ layouts at natural width for every sufficiently large eligible prime. The first injective prefix also gives $O(n/(g-1))$ when $g>1$ is the first signed collision width. [Original-width dissociation estimate](how-the-shortest-relation-controls-binary-collisions-and-closed-walk-meetings.md) · [Substitution detection](how-many-short-power-substitutions-one-binary-endpoint-can-predict.md)

## Extracting positions with a wider digit alphabet

For $1\le h<p$ in characteristic $p$, or any positive integer $h$ in characteristic zero, every binary-dissociated set of $b$ sites contains at least $c b/h^2$ sites carrying no nonzero integral relation with coefficients in $[-h,h]$. For $h=2$ their ternary digit sums are all distinct. The fixed-$h$ proportional extraction also follows from Hare and Yang's Proposition 3.3 applied to the additive characters at these sites, since multiplication by $1,\ldots,h$ preserves binary dissociation. Here is a finite proof including the dependence on $h$. [Hare and Yang, Sidon sets are proportionally Sidon with small Sidon constants](https://doi.org/10.4153/S0008439518000620)

Write the dissociated values as $a_i$. Average characters $\chi$ over the compact dual of their discrete additive group; orthogonality tests whether an integral combination is zero. For $1\le j\le h$ put $v_i=\Re\chi(ja_i)$. When $|\lambda|\le1/2$,
$$
 \mathbb E_\chi\exp(\lambda\sum_i v_i)
 \le e^{\lambda^2 b}\mathbb E_\chi\prod_i(1+\lambda v_i)=e^{\lambda^2 b}.
$$
Use $u-\ln(1+u)\le u^2$ on this interval. All nonconstant terms in the product have zero average by dissociation of $j a_i$. Let $N_l$ count the relations of weight $l$ with coefficients in $[-h,h]$, including the zero relation at $l=0$. For $t=1/(256h^2)$,
$$
 \sum_l N_l (2t)^l
 =\mathbb E_\chi\prod_i\left(1+4t\sum_{j=1}^h\Re\chi(j a_i)\right)
 \le e^{16 t^2 h^2 b}.
$$
The factors are positive. Bound them by exponentials, use Hölder over the $h$ harmonics, and apply the preceding exponential estimate with $\lambda=4th$.

On retaining sites independently with probability $t$, the probability that any relation of weight at least $tb/4$ survives is at most $2^{-tb/4}e^{16t^2h^2b}$. The probability that fewer than $tb/2$ sites survive is at most $e^{-tb/8}$. When $tb$ exceeds an absolute constant the two bad probabilities sum to less than one. In a good realization remove the support of one largest surviving relation, using the empty relation if necessary. Any remaining relation could be added on disjoint sites, contradicting maximal weight. At least $tb/4$ sites remain. When $tb$ is bounded, one site suffices after decreasing $c$.

## Anti-concentration on every orbit of signed words

Let $W=(W_i)_{i<n}$ be any nonconstant word with symbols $-1,0,1$, and $M=n!/(N_{-1}!N_0!N_1!)$ the number of its distinct rearrangements. At every $y$ under consideration and every target $z$, uniform scrambling obeys
$$
 \Pr_\pi\!\left(\sum_i W_{\pi(i)}y^i=z\right)\ \le\ M^{-c b/n}.           \tag{1}
$$
This bound uses the actual rank $b$ at that mark, with an absolute constant, even for very sparse changes. On binary words of prescribed weight the extraction step can be omitted.

Take a ternary-dissociated set $D\subset[0,n)$ of size $r\ge cb$. Let $X$ be uniform on the rearrangements at the specified target, assuming that this fiber is nonempty. For each $s=1-n,\ldots,n-1$ set $I_s=(s+D)\cap[0,n)$. Its ternary sums are all distinct, by translation and clipping. The coordinates of $X$ outside $I_s$ determine those in $I_s$, because the total sum is fixed. Write $H_i$ for the marginal entropy at coordinate $i$. Each site is covered exactly $r$ times, so
$$
 \ln|\text{fiber}|=H(X)\le
 \frac{1}{2n-1}\sum_s\sum_{i\notin I_s}H_i
 \le \left(1-\frac{r}{2n-1}\right)n H(N_{-1}/n,N_0/n,N_1/n).
$$
The last inequality uses concavity and the fixed histogram. The last entropy times $n$ is at most $\ln M+3\ln(n+1)$. For example, the histogram is a mode of independent sampling with these proportions; the mode has probability at least $(n+1)^{-3}$. To see modal maximality, compare the multinomial mass at any other histogram by moving counts from surplus coordinates to deficit coordinates, which can only increase the mass until the specified means are attained.

There is also the unconditional probability bound $3/n$. Label one occurrence of a symbol different from a most frequent symbol. Reveal all non-majority occurrences except this one in a uniform rearrangement of labeled entries. Its remaining site is uniform among at least $n/3+1$ choices, and each gives a different sum by distinctness of the powers (and characteristic different from two). Thus the negative log probability is at least the larger of $[r/(2n-1)]\ln M-3\ln(n+1)$ and $\ln(n/3)$. Since $n\ge6$, this is at least $c'(r/n)\ln M$ for an absolute $c'>0$, proving (1).

## One schedule for all primes and all ranks

For a rank threshold $1\le R\le n$ take identity followed by $K=\lceil C_A n/R\rceil$ independent permutations in each of two independent batches. For any nonconstant signed $W$ and any fixed qualifying $y$ with $b_n(y)\ge R$, the probability of vanishing at every scrambled layout of one batch is at most $M^{-c C_A}$ by (1). We need one choice that simultaneously handles every possible characteristic.

First consider the complex roots of $W(T)=\sum_i W_i T^i$. There are fewer than $n$ nonzero roots. Among them eliminate all those of rank at least $R$ and order greater than $n$, including infinite order. There are $M$ words with one prescribed nonconstant histogram, and $M\ge n$. Summing the preceding bad probability over all words, their roots and at most $(n+1)^2$ histograms shows failure probability $O_A(n^{-A-2})$ with $C_A$ sufficiently large.

Condition on success of that batch. For any modular $y$ of order greater than $n$ and rank at least $R$ at which $W$ vanishes, there is a monic irreducible factor $P$ of $W$ over the integers vanishing at $y$ modulo the characteristic. Strip initial powers and normalize the leading sign first. A complex root $\alpha$ of $P$ has order greater than $n$ and native rank at least $R$. Indeed each native equality of binary words specializes at $y$, and the same holds for every equality $\alpha^j=1$. One first-batch word $W_\pi$ therefore has nonzero $\operatorname{Res}(P,W_\pi)$. Fix one such layout for each eligible $P$. Any characteristic surviving the batch divides this nonzero integer. Its log absolute value is at most $C n\ln(2n)$: each root factor in the resultant is bounded by $n\max(1,|\alpha_i|)^{n-1}$, and $M(P)\le M(W)\le\sqrt n$ by multiplicativity, Jensen and Parseval. Thus, across all factors, all characteristics and all the roots in an algebraic closure of each finite field, only $O(n^3\ln(2n))$ pairs can survive **per signed word**. The zero count for a degree-$d$ polynomial gives the field-root bound, including inseparable reductions. Characteristic-zero algebraic solutions were already handled by the first batch.

The second batch handles these finitely many candidates by (1), with the same histogram union bound and a larger absolute multiple in $C_A$. The two nonzero constant words cannot return even in the identity layout, since $1+y+\cdots+y^{n-1}\ne0$. A word difference is signed, so exclusion of every nonzero returning difference proves injectivity. Finally interleave two independently generated lists, using the respective first $K$ entries at each dyadic threshold $R=1,2,4,\ldots$. The union bound over the $O(\ln n)$ thresholds costs less than the extra power saved. For a mark of rank $b$ take its largest dyadic threshold at most $b$. This proves the asserted ordered schedule.

## Recovery with missing or corrupted readings

Fix $0<\epsilon<1$. The same assertion with $C_{A,\epsilon}n/b$ layouts holds even if **any** $\epsilon$-fraction of those outputs are the only ones available. The image code has relative Hamming distance at least $1-\epsilon$ up to the integer rounding of the number of rows. It also permits unique recovery when fewer than half that distance of the readings are replaced arbitrarily.

For clarity use one sequence of independently uniform layouts. At a given dyadic threshold take a prefix of $K=\lceil C_{A,\epsilon} n/R\rceil$ rows and choose any subset of $\lceil\epsilon K\rceil$ rows. Condition on its first layout, which can be converted to the identity by relabeling all input words. The remaining rows form two independent batches of at least $l=\lfloor(\lceil\epsilon K\rceil-1)/2\rfloor$ each, discarding at most one excess row. In the preceding proof a fixed candidate in either batch now survives with probability at most
$$
          (3/n)^{l/2} M^{-c R l/(2n)}.
$$
This follows by taking the geometric mean of (1) and the one-free-site bound. Choose $C_{A,\epsilon}$ large enough that the second factor pays for all histograms, candidate words, factors and primes with the required inverse power of $n$ to spare. For sufficiently large $n$ depending only on $\epsilon$, the first factor pays for all $2^K$ subsets, since $l\ge\epsilon K/4$. The threshold union bound goes through as before. A common relabeling of all inputs permits the first row of the final sequence to be the identity. The assertion can also be obtained with $K=O_A(n/(\epsilon R))$ once $n$ exceeds a threshold depending on $\epsilon$.

## What four layouts miss at an actual Salem multiplier

For a fixed nontorsion unit $\alpha$ with $H=\ln M(\alpha)<\ln 2$, its native binary support has size at most $C_\alpha(n+1)^d e^{nH}$, where $d$ is its degree. This is the integral-lattice count in the conjugate embeddings, bounding each expanding coordinate by $C_\alpha|\alpha_i|^n$, each neutral one by $n$, and each contracting one by a constant, then counting points in bounded-diameter boxes. Every reduction has at most this support. Conversely a native dissociated set has size at least $c n\min(1,H)$ uniformly at every width. At a fixed source with $H<\ln2$ and all sufficiently large reducing primes of width $n=\lfloor\log_2 p\rfloor$, every signed difference with nonzero native evaluation has norm at most $n^d e^{(n-1)H}<p$. Thus binary rank transfers, and the least number of layouts guaranteeing full recovery there is between $(\ln2)/H-o_\alpha(1)$ and $O(1/H)$, with absolute upper coefficient. [Dissociation density and the Mahler gap](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md)

In particular take Lehmer's degree-ten Salem number $\beta$. Its real root lies below $59/50$, whose fourth power is $12117361/6250000<2$. Indeed the trace polynomial $Q(Z)=Z^5+Z^4-5Z^3-5Z^2+4Z+3$ has just one root above two, $Q(2)<0$, and $Q(5981/2950)>0$ with $5981/2950=59/50+50/59$. Then four readings at any reduction distinguish at most $C_\beta^4(n+1)^{40}\beta^{4n}=o(2^n)$ possible records. This upper bound holds even if each next layout is chosen adaptively from the earlier outputs, by counting decision-tree leaves. At a positive-density set of splitting primes there is a root of order $>p^{1/3}$: the completely split primes have positive density by Chebotarev, and on $X<p\le 2X$ the small-order exceptions divide $\prod_{j\le(2X)^{1/3}}|N(\beta^j-1)|$, with logarithm $O_\beta(X^{2/3})$. Consequently **at least five layouts are necessary** for any eventual density-one solution of the bounded-layout criterion. [Trace polynomial and exact prime example](how-forward-and-reversed-integer-readings-bound-the-original-binary-collisions.md)

## A constructive schedule when the multiplier is supplied

Choose from the ternary-dissociated set a subset of nonconsecutive physical sites $i<n-1$ of size $d\gg b$ when $b$ is large. The pairs $(i,i+1)$ are disjoint. A matching of at most $d$ desired pairs of *input* bits can be placed arbitrarily on those physical pairs by one permutation. A second layout swaps just these pairs. Subtracting its output from the first and dividing by $1-y$ gives
$$
                       \sum_{i} y^i(w_{u_i}-w_{v_i}).
$$
The difference alphabet is ternary, so every indicated bit difference is recovered from this one field value, without knowing any of the other bits. Split the edges of the path on all input bits into its two alternating matchings and divide each into batches of at most $d$ edges. The resulting $O(n/b)$ ordinary layouts recover all adjacent differences, determining a nonconstant word uniquely since its bits are zero or one. For the two constant words the original endpoint distinguishes them. At bounded $b$ use a single physical pair per comparison. This construction uses no separate masked readings or word lengths exceeding $n$.

The schedule theorem expresses the unresolved gap using exact reconstruction from a bounded number of observations. Its proved upper bound still grows with $n/b$.

## Exact finite certificate for a schedule at all characteristics

At width nine take the following six layouts, with each line listing input indices in physical power order:
```text
0 1 2 3 4 5 6 7 8
2 0 7 3 8 4 6 1 5
8 4 1 0 7 2 6 5 3
1 0 6 5 8 3 2 4 7
3 8 6 5 1 2 4 7 0
7 2 5 4 3 8 1 6 0
```
The **first four** recover every word over every finite field of characteristic greater than 139 and every complex multiplier of order greater than nine. This includes every prime with original width nine. All six recover every word at order greater than nine in every odd characteristic.

The calculation enumerated all $(3^9-1)/2=9841$ nonzero signed words up to negating all their coefficients. Across these words the first polynomial had 9849 distinct-factor occurrences after dropping $T$ and the cyclotomic factors of orders at most nine. For each remaining monic irreducible $P$ take the gcd of $|\operatorname{Res}(P,W_\pi)|$ over subsequent layouts. With either four or six rows every such gcd was nonzero, which establishes the complex check. For each odd prime divisor of this gcd, compute the polynomial gcd modulo that prime of $P$ and all subsequent words, and factor it. Each irreducible factor other than $T$ is disqualified if it divides $T^j-1$ for some $1\le j\le9$. With four rows there were 2819 prime-divisor tests and 13 surviving factor occurrences, the greatest characteristic being 139. With six rows there were 2650 tests and none survived. No finite-field degree cutoff enters this calculation. As a separate scale check, the six layouts obtained from the identity and the five permutations $4982510673,5407239861,5198403672,1973408625,3845107962$ at width ten passed the same unrestricted-characteristic certificate on all 29,524 signed words up to sign.
