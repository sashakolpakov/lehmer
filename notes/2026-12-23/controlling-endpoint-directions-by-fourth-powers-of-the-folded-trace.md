# Controlling endpoint directions by fourth powers of the folded trace

Let $\theta$ be a nontorsion algebraic unit of degree $d$ and $H=\ln M(\theta)$. We prove a fourth-moment bound when

~~~math
                      d\to\infty,\qquad H\ln d\to0 .                 \tag{1}
~~~

There is no restriction on root separation, multiplicative relations or the relative number of neutral conjugates. This range includes $H=O((\ln\ln d/\ln d)^3)$.

Use one of the two endpoint blocks, either all embeddings of modulus below one, or the inverses at all embeddings of modulus above one. Thus $T$ acts by multiplication by the selected numbers on the associated real space of dimension $m$, with a plane for each complex pair. Put $`v_i=T^i\mathbf1`$ for $i\ge0$. These vectors span by Vandermonde, decay exponentially for each fixed input, and $`|\det T|=e^{-H}`$.

## A normalization of the endpoint

In suitable linear coordinates write

~~~math
             v_i=c_i u_i,\qquad c_i>0,\qquad
             \|u_i\|=1,\qquad \sum_i c_i u_i u_i^{\mathsf T}=I_m.
                                                                         \tag{2}
~~~

This is the Lewis position of the zonotope of segments. For existence, minimize $`\sum_i\sqrt{v_i^{\mathsf T}Gv_i}`$ over positive definite $G$ of determinant one in the original coordinates. The sum controls the operator norm of $G^{1/2}$ by spanning, giving compact sublevel sets. At a minimum vary the transformed vectors by $\exp(tA)$ for traceless symmetric $A$. Exponential decay permits differentiation of the sum. The matrix on the left of (2) is orthogonal to every such $A$ for the trace pairing, hence scalar. Rescale all vectors to give (2). Conjugate $T$ by the same coordinate change.

**Theorem.** With this normalization,

~~~math
      \boxed{\displaystyle
        W:=\sum_{i,j\ge0}c_i c_j\langle u_i,u_j\rangle^4=o(d).}       \tag{3}
~~~

When $m$ is a positive fraction of $d$ this is exactly the [small fourth moment condition (1)](the-energy-of-a-zonoid-with-small-fourth-moment.md#the-statement) for probabilities $`c_i/m`$.

First,

~~~math
 T T^{\mathsf T}=\sum_{i\ge0}
      \frac{c_{i+1}}{c_i} c_{i+1}u_{i+1}u_{i+1}^{\mathsf T}
                      \preceq \|T\|(I_m-c_0u_0u_0^{\mathsf T}).
~~~

Taking norms proves $`\|T\|\le1`$. Thus $`c_i`$ decreases weakly, and taking determinants gives $`c_0\le1-e^{-2H}\le2H`$. For all $i,h\ge0$,

~~~math
                 T^h u_i=(c_{i+h}/c_i)u_{i+h}.                       \tag{4}
~~~

## Arithmetic control of the trace

Fold each conjugate $`z_i`$ into the unit disk by $`w_i=z_i/\max(1,|z_i|)^2`$, counting all $d$ conjugates. Put $`s_h=\sum_i w_i^h`$. For every fixed $B>0$ we have

~~~math
           \boxed{\displaystyle
           \sum_{h=1}^{\lfloor d^B\rfloor}\frac{|s_h|^4}{h}
                            =o(d^3/\ln d).}                          \tag{5}
~~~

Here is the proof. Let $f$ be the size of one class of conjugates modulo roots of unity and $D=d/f$. By the [class product argument](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree) there is a reduced unit of degree $D$ with the same $H$. Thus $D\to\infty$ by finiteness in bounded degree and measure. The [degree lower bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) implies $D>(\ln d)^A$ eventually for every fixed $A$ by (1).

The number of ordered equalities $`z_i z_j=z_k z_l`$ is $O(fd^2)$. Indeed on distinct rational lines any at most four conjugates are independent modulo torsion for large $D$, by the [short relation theorem](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#a-simultaneous-independence-theorem). On any one line the vectors of conjugates in the rationalized multiplicative group are equal up to sign by equality of their positive heights. Thus for a nontorsion product the two classes are determined up to order, giving at most $2f$ choices for the ordered pair representing that exact product. There are at most $df$ ordered pairs giving torsion products and each exact value has at most $d$ representations.

For $`0<\rho<1`$, with $`R_i=\max(1,|z_i|)`$, we have

~~~math
     \frac{|z_i z_j-z_k z_l|}{R_i R_j R_k R_l}
          \le |1-w_i w_j\overline{w_k w_l}|
          \le\rho^{-1/2}|1-\rho w_i w_j\overline{w_k w_l}|.
~~~

For the first inequality the two normalized moduli on the left are $a,b\le1$ with $`ab=|w_iw_jw_kw_l|`$. Squaring leaves the nonnegative difference $(1-a^2)(1-b^2)$. The second follows by squaring again.

The product of all nonzero ordered differences before normalization is a nonzero rational integer by Galois invariance and integrality. Sum the log inequality over them and include the equalities on the right at cost at most $\ln(1/(1-\rho))$ each. The power series of the logarithm yields

~~~math
        \sum_{h\ge1}\frac{\rho^h |s_h|^4}{h}
          \le 4d^3 H+\tfrac12 d^4\ln(1/\rho)
                        +O(fd^2\ln(1/(1-\rho))).
~~~

Taking $\rho=\exp(-d^{-B-2})$ proves (5).

## Truncating the positions

For every $\epsilon>0$ we can discard a tail beyond $`d^{B_0}`$ of total mass at most $\epsilon d$, with fixed $`B_0`$ depending on $\epsilon$. Indeed the [bound on reciprocal distances (4)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs) gives at most $C d/A$ eigenvalues of $T$ of modulus above $\exp(-d^{-A})$ for large fixed $A$. Put these first in a complex unitary Schur triangularization. For $N=\lfloor d^{A+3}\rfloor$ the lower diagonal block to power $N$ has norm $o(1)$. To see this expand the diagonal plus the strictly upper triangular part. Products with $d$ strict factors vanish, and the sum of the remaining norm bounds is at most
$`\sum_{j<d}\binom Nj 2^j\exp(-(N-j)d^{-A})=o(1)`$.
The first rows each have norm at most one since $T$ is a contraction. Thus (2), (4) and Cauchy–Schwarz give

~~~math
       \sum_{i\ge0} c_{i+N}
          \le \sqrt{m\sum_i c_i\|T^N u_i\|^2}
          =\sqrt{m\,\mathop{\mathrm{tr}}((T^N)^*T^N)}
          \le d\sqrt{C/A+o(1)}.
~~~

Take $A$ sufficiently large and fix $`B_0=A+3`$. In particular we may restrict to $`c_i\ge d^{-B_0-2}`$ at cost at most $\epsilon d+o(1)$ in mass.

## Large correlations have comparable weights

Suppose for a contradiction that $`W\ge\epsilon_0 d`$ on a subsequence for a fixed $`\epsilon_0>0`$. All constants in the rest of the proof may depend on $`\epsilon_0`$. Write $`p_{ij}=\langle u_i,u_j\rangle`$. By (2), $`\sum_j c_j p_{ij}^2=1`$. Hence we can restrict to $`|p_{ij}|\ge\tau`$ for sufficiently small fixed $\tau>0$ with loss at most $\tau^2 d$.

We show that the contribution with $`c_i/c_j`$ outside a fixed compact interval of positive numbers is small on this restriction. For $a$ running over the powers of two at most one, consider $`a\le c_i<2a`$ and put $`h_a=\#\{k:c_k\ge\tau a/4\}`$. By geometric summation

~~~math
                         \sum_a a h_a\le 8m/\tau.
~~~

By (4) we have $`\|T^{h_a}u_i\|\le\tau/4`$. For every $j$ with $`|p_{ij}|\ge\tau`$, split the inner product using $`(T^{h_a})^*T^{h_a}`$ and its positive complement. This gives

~~~math
      \tau\le \tau/4+\sqrt{1-(c_{j+h_a}/c_j)^2},
                      \qquad c_j-c_{j+h_a}\gg\tau^2 c_j.
~~~

Thus the total weight of all $j$ with $`c_j<\delta a`$ and such a correlation with **any** $i$ in the bin is $`O(\tau^{-2}h_a\delta a)`$, by telescoping over the tail beginning where $`c_j<\delta a`$. Each such $j$ costs at most $`c_j`$ since $`\sum_i c_i p_{ij}^4\le1`$. Summing over $a$ and interchanging $i,j$ gives a loss $O(\delta\tau^{-3}d)$ for ratios outside $[\delta/2,2/\delta]$. Choose $\delta>0$ small enough.

Call a position good if the $j$ with these comparable weights and $`|p_{ij}|\ge\tau`$ have total weight at least a sufficiently small fixed $\gamma>0$. The good positions have weight $\gg d$, since the remaining terms at any nongood position cost at most $`\gamma c_i`$. We may ignore the positions below the cutoff in the truncation argument by taking its $\epsilon$ small.

## Bins with many returns

Use finer bins

~~~math
       I_l=\{i:a_l\le c_i<(1+\eta)a_l\},\qquad
       a_l=(1+\eta)^{-l},\qquad
       M_l=\sum_{i\in I_l}c_i,\qquad \nu_l=M_l/d .
~~~

Here $\eta>0$ is fixed sufficiently small depending on $\tau$. Each bin is an interval. For large $d$ all occupied bins have $l\ge1$, and the least occupied index tends to infinity since $`c_0\le2H`$. Keep whole bins meeting the cutoff, so $l=O(\ln d)$. We may keep a subcollection of total weight $\gg d$ with these properties.

1. At least a fixed fraction of each bin consists of good positions. This follows by discarding bins with too few good positions and using the factor $1+\eta$ within each bin.
2. The total weight in all bins within a fixed number of indices of $l$, enough to contain all comparable neighbors of $`I_l`$, is $`O(M_l)`$. Indeed the sum of these enlarged weights over all $l$ is $O(d)$ by bounded overlap. Discard bins where the ratio exceeds a sufficiently large constant.
3. We have $`\nu_l\ge a_l^{1/10}`$. The discarded normalized mass tends to zero by the geometric tail from the least occupied index.

Fix a retained bin of length $L$, mass $M=\nu d$ and lower weight $`a=a_l`$. Among its good indices, a subfamily with pairwise correlations of modulus below $\tau^2/2$ has size $O(M)$. Indeed each vector has neighbors of weight at least $\gamma$ in the enlarged bin. Any single neighbor can serve at most $2/\tau^2$ members of the subfamily. For $s$ such members the squared correlations against a unit vector sum to at most $1+(s-1)\tau^2/2$ by the row sums of their Gram matrix, while each term is at least $\tau^2$. Double counting proves the claim.

Consequently among $s$ good indices there are $\gg s^2/M$ ordered pairs with $`|p_{ij}|\ge\tau^2/2`$, including the diagonal. For instance a graph joining distinct such pairs has independence number at least $`s^2/(s+2|E|)`$ by retaining each vertex that precedes all its neighbors in a random ordering and using Cauchy–Schwarz.

Take any integer $N$ with $C M\le N\le L/4$, for $C$ sufficiently large. Some interval of at most $N$ positions in the bin has $\gg N$ good indices, by partition into consecutive pieces. Hence there are $\gg N/M$ distinct positive lags $`h<N`$ of highly correlated pairs, since at most $N$ ordered pairs give each lag and the diagonal can be discarded.

For each such lag **all** pairs in the bin with that lag have absolute correlation at least $\tau^2/4$ and the same sign. Indeed shifting both positions forward by $s$ within the bin changes their inner product by $O(\eta)$, by (4) and Cauchy–Schwarz on $`I-(T^s)^*T^s`$. Both norm ratios are between $(1+\eta)^{-1}$ and one. Choose $\eta$ to make this change less than $\tau^2/4$.

Define the positive matrix $`B_l=\sum_{i\text{ in first half of }I_l}c_i u_i u_i^{\mathsf T}`$ using the first $\lfloor L/2\rfloor$ indices. The lag conclusion and (4) now give

~~~math
 \boxed{\displaystyle
      |\mathop{\mathrm{tr}}(B_l T^h)|\gg M
                 \quad\text{for at least }c N/M
                      \text{ integers }1\le h\lt N .}                   \tag{6}
~~~

Here $c>0$ is independent of the bin and $N$. The sum of these matrices over all retained bins is at most the identity.

## Combining all bins without cancellation

For every positive matrix $B'$ the sequence $`\mathop{\mathrm{tr}}(B'T^h)`$ for $h\ge0$, extended by conjugation at negative indices, is positive definite. For example on a countable direct sum the map

~~~math
       (x_0,x_1,\ldots)\mapsto
        (Tx_0,(I-T^*T)^{1/2}x_0,x_1,\ldots)
~~~

is an isometry whose powers compress to the powers of $T$ in the first coordinate. Take scalar Gram matrices and decompose $B'$ into positive rank-one terms.

Consequently $`s_h`$ is a sum of positive definite sequences including all $`\mathop{\mathrm{tr}}(B_lT^h)`$ as separate summands. Indeed on this endpoint block $`\mathop{\mathrm{tr}} T^h`$ is the sum of the corresponding folded powers, since the whole block is closed under conjugation. Use the positive remainder $`I-\sum_l B_l`$ there. Every remaining folded root gives a positive definite sequence by the scalar version of the argument. Extend $`s_h`$ to negative $h$ by conjugation.

Expand $`|s_h|^4`$ as two factors and two conjugate factors. Each resulting product is positive definite by tensoring Gram vectors. Its sum against $`1-|h|/(2N)`$ for $`|h|<2N`$ is nonnegative, by testing the Gram matrix on $2N$ ones and dividing by $2N$. We can therefore retain just the fourth powers from any choice of bins. By (6), with an absolute change in the implicit constants depending on our fixed parameters,

~~~math
          d^4+2\sum_{h=1}^{2N}|s_h|^4
                      \ge c'\sum_l N M_l^3,                          \tag{7}
~~~

where the sum is over retained bins satisfying $`C M_l\le N\le |I_l|/4`$. Restrict this sum further by imposing $`N\ge C' d/\nu_l^3`$ with $C'$ large. If any bin remains, its contribution alone pays at least twice $d^4$. Thus

~~~math
               \frac1N\sum_{h=1}^{2N}|s_h|^4
                      \gg \sum_{\text{remaining }l} M_l^3 .
~~~

Sum over powers of two up to $`d^{B_0+5}`$. For a given bin the ratio of upper to lower cutoffs is at least a constant times $`\nu_l^4/a_l\ge a_l^{-3/5}`$. All bin lengths are at most $`d^{B_0+4}`$ by the cutoff and $`\sum c_i=m`$. Thus each retained bin occurs at $\gg l$ scales, since the least index tends to infinity. Each frequency on the left has total weight $O(1/h)$. We obtain

~~~math
        \sum_{h\le d^{B_0+6}}\frac{|s_h|^4}{h}
                   \gg d^3\sum_l l\nu_l^3\gg \frac{d^3}{\ln d}.
~~~

The last step uses $`\sum_l\nu_l\gg1`$ on the retained bins and Hölder with $`\sum_{l\ll\ln d}l^{-1/2}\ll\sqrt{\ln d}`$. This contradicts (5), proving (3).
