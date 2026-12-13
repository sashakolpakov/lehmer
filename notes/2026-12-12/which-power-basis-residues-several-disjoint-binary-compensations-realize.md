# Which power-basis residues several disjoint binary compensations realize

Let $S_m$ be the ordinary binary subset sums of $1,\alpha,\ldots,\alpha^{m-1}$ at a nontorsion algebraic unit of degree $d$. Put $J=\lfloor m/d\rfloor$ and $H_m=\log|S_m|$. Suppose $1\le r<J$ and $0<\delta<1/2$. Inside one translate of the integer box $[0,r+1]^d$, expressed in an actual consecutive power basis, there are endpoints of genuine width-$`m`$ binary words with the following property. On a set $K$ of original basis coordinates, simultaneously for every integer $2\le q\le(1/2-\delta)r$, they represent **all** residue vectors in $(\mathbb Z/q\mathbb Z)^K$. One can ensure
```math
 \frac{|K|}{d}\ \ge
 \ 1-\frac{2r H_m}{\delta^2 Jd}-\exp(-\delta^2r/2).                      \qquad(1)
```
For instance when $H_m/(Jd)\to0$, one may take $r\to\infty$ subject to $rH_m/(Jd)\to0$ and $r<J$. At each fixed $\delta>0$, all but a vanishing fraction of the $d$ coordinates then admit every residue pattern, up to moduli growing proportionally to $r$. This is an exact surjectivity statement in the power coordinates of the actual unit. [Localized integer grid from ordinary words](a-large-integer-grid-inside-one-ordinary-prime-cycle-sumset.md)

## A common family of full changes at several disjoint sets of sites

Take the first $J$ consecutive $d$-site packets, or any $J$ disjoint packets of $d$ sites. Choose a uniform distinguished packet $I$ and partition the others uniformly into $r$ labeled parts $R_j$ of prescribed sizes differing by at most one. Give all sites independent fair bits. Denote the distinguished packet settings by $b$ and let $T_j$ be the subtotal on $I$ together with the packets in $R_j$. At given observations, let $`B_j\subseteq\{0,1\}^d`$ be all packet settings compatible with $T_j$. Put $a_j=\log(2^d/|B_j|)$. As in the linked construction, packet exchangeability and the chain rule give, averaging also over the random partition,
```math
 \sum_{j=1}^r I(b;T_j\mid I,R_1,\ldots,R_r)
               \le H_m\sum_{j=1}^r\frac1{1+|R_j|}
               \le \frac{r^2H_m}{J}.
```
Indeed conditional on $I\cup R_j$, the distinguished vector is uniform among the independent packets in this union. The sum of the informations of these packets with their subtotal is bounded by the entropy of that subtotal. Each $1+|R_j|\ge J/r$.

There is a single family $B=\bigcap_j B_j$ of **full** settings, each of which works separately with every compensation reservoir. Conditional on the partition and $b$, the $T_j$ are independent, since they use disjoint further bits. Hence the information in the entire tuple about $b$ is at most the sum of the individual informations. The conditional support of $b$ given the tuple is exactly $B$, since the further choices can be combined. Consequently
```math
  \mathbb E\log(2^d/|B|)\le r^2 H_m/J,\qquad
  \mathbb E\sum_j a_j\le r^2H_m/J .                                    \qquad(2)
```
The same bound controls the expected number of forced packet bits times $\log 2$ in the prefix tree of the common family, when this tree is followed down the *actual* bits $b$. Each forced bit has conditional entropy zero after its preceding bits and the tuple are given. The others have entropy at most $\log2$.

For each unforced index of that path choose a full alternative in $B$ agreeing with $b$ up to that index and differing at the index. The signed changes have a triangular minor with diagonal entries $\pm1$ on these pivot coordinates. Thus in a power basis they generate a primitive direct summand of the indicated rank in $\mathbb Z[\alpha]$. Every one of these same signed vectors is realized, with the opposite sign, by changing only the actual bits of **each** private reservoir. The resulting signed polynomials using the packet and any one compensating reservoir vanish at $\alpha$ and share its actual minimal polynomial. There is a realization with at least $d-r^2 H_m/(J\log2)$ such pivots. This rank claim and the summed-loss claim used for (1) need not use the optimizing realization of each other.

## Full modular projections

For (1) fix a realization at which $\sum_j a_j\le r^2H_m/J$. On the distinguished packet write $\pi$ for power-basis evaluation. Changing the $`j`$th reservoir to compensate $b_j\in B_j$ contributes $\pi(b-b_j)$ on its sites. Therefore for one fixed translation the evaluations of the integer vectors
```math
   G=\{0,1\}^d+A_1+\cdots+A_r,\qquad A_j=\mathbf1-B_j,
```
are all ordinary width-$`m`$ endpoints. We establish (1) using only this representation and the summed logarithmic loss of the binary families $A_j$.

For a binary family, compress a coordinate by moving its nonempty singleton sections in that coordinate to $`\{0\}`$ and keeping its double sections $`\{0,1\}`$. Compressing all coordinates once produces a downward-closed family of the same size: compressing a new coordinate preserves the previously established downward inclusions. Denote the resulting families by $A_j^\downarrow$.

For any prescribed coordinate subset $K$, simultaneous compression of the input families never increases the cardinality of their **projected modular sum** in $(\mathbb Z/q\mathbb Z)^K$, for any integer $q\ge2$. To check one compression outside $K$, the projection of each input family is unchanged. For a compression at $i\in K$, projecting a compressed input family is contained in the compression of its projected input family: before projection, each compressed section has length no larger than the union of the corresponding original sections. It remains to check the effect of compression on sums in the projected space. Fix all output coordinates except $i$, and fix a decomposition of those coordinates among the projected summands. Every nonempty binary input section is a singleton or $`\{0,1\}`$. Their sum in coordinate $i$ is a translated cyclic interval of length $`\min(q,1+\#\{\text{double sections}\})`$. After compression all such intervals start at zero and are nested over the decompositions. Their union therefore has no more residues than the original union. Sum over the fixed output coordinates and iterate. This proof permits different moduli at different coordinates.

In the compressed families take independent uniform vectors and let $p_{ji}$ be the probability that the $`i`$th coordinate of vector $j$ is one. Entropy subadditivity and $\log2-h(p)\ge2(p-1/2)^2$ give
```math
                 2\sum_{i,j}(p_{ji}-1/2)^2\le\sum_j a_j .
```
At any coordinate where $\sum_j p_{ji}<(1/2-\delta/2)r$, the squared discrepancies for that coordinate sum to more than $\delta^2r/4$. There are at most $2\sum_j a_j/(\delta^2r)$ such coordinates. Elsewhere the probability of fewer than $(1/2-\delta)r$ coverings by the chosen vectors is at most $\exp(-\delta^2r/2)$ by Hoeffding. Some realization thus covers every coordinate of a set $K$ satisfying (1) at least $(1/2-\delta)r$ times. For any target in $`\{0,\ldots,q-1\}^K`$, retain exactly its target number of ones at each of these coordinates across the chosen vectors. Each vector only loses entries and remains in its compressed family. This realizes every prescribed residue pattern in the compressed sum. Its modular projection has size $q^{|K|}$, hence so does the projection of the uncompressed sum by the compression inequality. The chosen $K$ works for all allowable moduli and also for mixtures of allowable moduli across the coordinates.

For packets evaluated directly at a prime $p$, the compensation construction and the coefficient-vector statement still hold. Distinct reduced scalar values are guaranteed when evaluation is injective on the localized grid, for example at a reduction preserving the original binary partition of the native source (use binary representatives of the grid points). A scalar in $\mathbb F_p$ by itself has no prescribed vector of power-basis coordinates.

## How large a box can the family argument give?

The restriction to residue classes matters for the stated coverage of nearly all coordinates. For even $d$ take every $A_j$ to be the middle Hamming layer of the binary cube. Its logarithmic size deficit is only $O(\log d)$. Every point in $G$ has total coordinate sum between $rd/2$ and $rd/2+d$, and each coordinate lies between zero and $r+1$. Therefore on any $k$ coordinates the sum of the projected entries varies over an interval of length at most $d+(r+1)(d-k)$. Containing an actual translate of the integer box of side $q$ would require
```math
                 (q-1)k\le d+(r+1)(d-k).
```
At $q/r\to1/2$ and $r\to\infty$ this forces $k/d\le 2/3+o(1)$, even though (1) allows full modular projection onto a fraction tending to one when $d$ also tends to infinity and $\log d/d\to0$.

The same example limits the constant $1/2$ in the modular alphabet size for an argument based on binary-family size alone. On a projected set of $k$ coordinates, the residue pattern with every entry equal to $q-1$ consumes at least $(q-1)k$ of the available sum $rd/2+d$. Thus $k/d\to1$ requires $q/r\le1/2+o(1)$ as $r\to\infty$. These examples concern abstract binary families; they do not assert that a nontorsion unit realizes the middle layer as every compensation family.

## Compensation on opposite sides of the same cut

A different choice of two reservoirs gives a bound on typical packets in their original order. Keep the first $J$ consecutive packets. For packet $j$ take as private reservoirs the earlier packets and the later packets. Let $T_-$ be the full prefix subtotal through $j$ and $T_+$ the full suffix subtotal starting at $j$. The compatible family $B_j^\pm$ consists of the settings of packet $j$ which can each be compensated from either side separately. The increment in the prefix-subtotal entropy on adding packet $j$ equals the mutual information of that packet with $T_-$. These increments telescope to at most $H_m$; the same is true from the other end. Conditional independence of the two flanks given the packet bits gives
```math
 \sum_{j=1}^J\mathbb E\log(2^d/|B_j^\pm|)\le 2H_m,\qquad
 \sum_{j=1}^J\mathbb E f_j\le 2H_m/\log2,                              \qquad(3)
```
where $f_j$ is the number of forced bits on the actual packet path in the prefix tree of $B_j^\pm$. Thus most packets of a typical word have a nearly full primitive rank of **the same** changes realizable from both disjoint flanks if $H_m/(Jd)$ is small. Quantitatively, the expected fraction of packets with more than $\eta d$ forced bits is at most $2H_m/(\eta Jd\log2)$; Markov gives the corresponding probability bound for the fraction of bad packets of a uniform word.

The flanks impose arithmetic constraints on these changes at the true degree-$`d`$ source. Normalize a change by dividing by the power at the start of its packet. At any expanding conjugate $z$ its absolute value is at most $1/(|z|-1)$ by its negative-power representation in the past. At any contracting conjugate $z$ its absolute value is at most $|z|^d/(1-|z|)$ by its representation using powers starting at $d$ in the future. For each packet setting $b$, let $N_\alpha(b)$ count the settings $b'$ whose difference from $b$ obeys all of these inequalities upon evaluation. Equation (3) in particular supplies the width-uniform lower bound
```math
       \frac{\log|S_m|}{Jd}\ \ge
       \ \frac1{2d}\,\mathbb E_{b\ {\rm fair}}
                   \log\!\left(\frac{2^d}{N_\alpha(b)}\right).            \qquad(4)
```
For each $j$, $B_j^\pm$ lies in the indicated set for its actual $b$, and every packet marginal is fair. The same bound holds on passing to the limiting support exponent at fixed $\alpha$. One may replace the absolute-value conditions in the count by actual finite signed representations on the two separate infinite flanks, which still contain every permitted change. A lower bound on (4) uniform over all nontorsion units is still missing.
