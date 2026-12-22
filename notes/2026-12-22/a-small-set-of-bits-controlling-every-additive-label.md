# A small set of bits controlling every additive label

This gives exact coverage at a prime modulus with **no dependence on the length** in the choice of the prime. It uses [Keevash's preprint on the additive basis conjecture, Theorem 1.1 and Corollary 1.3](https://arxiv.org/pdf/2612.28575#page=2) together with an order bound from minimality. The prime of the labels can be entirely different from the prime of the original cyclic group.

## A finite statement on binary words

Take weights $`v_i`$ in an abelian group on a nonempty set of positions $I$ of size $m$. For example take indexed powers $`v_i=x^i`$ in a prime field. For $J\subseteq I$ put $`A_J=\sum_{i\in J}\{0,v_i\}`$. Suppose for $`0<h\le1/32`$ that

~~~math
         \ln|A_I|\lt hm,\qquad
         \ln |A_J|\ge h|J|\qquad(J\subsetneq I).                     \tag{1}
~~~

Any word with too few distinct sums contains such a set of positions.

For a prime $p$ let $`C_p`$ consist of vectors $`a\in\mathbb F_p^I`$ for which the value of $`\sum a_i b_i`$ on binary words $b$ is determined by the original sum $`\sum b_i v_i`$. Thus $`C_p`$ is the nullspace over $`\mathbb F_p`$ of the matrix whose rows are differences of **all** pairs of words with equal sums. Put

~~~math
     r=\dim C_p,\qquad
     k=\left\lfloor\frac1h\ln\frac{p}{1+(1-e^{-h})p}\right\rfloor .
~~~

The simultaneous label of a word is the functional on $`C_p`$ given by its dot product with that word.

**Theorem.** Suppose $r>0$ and $k\ge2(p-1)$. First prescribe any $s\le k-2(p-1)$ positions to avoid. Among the others there are at least

~~~math
        \left\lfloor\frac{k-s}{2(p-1)}\right\rfloor                   \tag{2}
~~~

pairwise disjoint sets $T$, **each** with all the following properties.

* $`|T|=(p-1)r`$. Fix the bits outside $T$ arbitrarily. By choosing the bits on $T$ one can obtain every functional on $`C_p`$.
* The same choice of $T$ works if on each of its positions the two symbols are changed to any two distinct elements of $`\mathbb F_p`$, independently across the positions. Here we just evaluate dot products for the new alphabet.
* For each fixed choice of such alphabets, the number of completions using an even number of second symbols minus the number using an odd number is a **nonzero constant modulo $p$**, independent of the prescribed functional and the fixed outside symbols.

In particular for the original bits, every functional occurs on at least $2^{m-(p-1)r}$ full words. At the same time

~~~math
                    r\ln p\le\ln |A_I|\lt hm .                         \tag{3}
~~~

For every fixed $\epsilon\in(0,1/2)$ and sufficiently small $h$, the conclusions apply simultaneously at each prime with $r>0$ satisfying

~~~math
                 p\le(1/2-\epsilon)\frac{\ln(1/h)}h .              \tag{4}
~~~

The sets $T$ may depend on the prime. At every such prime the fraction of positions needed for one $T$ is at most $1/2-\epsilon+o(1)$. Thus more than half the positions may be left outside the chosen set, with **all** their bits subsequently specified freely. This is separate from the initial choice of $s$ forbidden positions.

## From a small binary support to disjoint bases

Write $`V=C_p^*`$ for the dual vector space and let $`g_i\in V`$ be evaluation at coordinate $i$. These vectors span $V$. For each subspace $W\le V$ with codimension $j$, the quotient $V/W$ gives a permitted labelling for the [suffix inequality (3)](a-fourier-bound-for-all-modular-labels-of-a-minimal-mask.md#what-minimality-pays-for-in-each-quotient). Put the positions with $`g_i\in W`$ first. Among the remaining positions exactly $j$ steps have order $p$ modulo their predecessors. Thus

~~~math
       |\{i:g_i\notin W\}|
              \ge\frac jh\ln\frac{p}{1+(1-e^{-h})p}\ge kj.           \tag{5}
~~~

After the $s$ prescribed deletions the count is at least $(k-s)j$ for $j\ge1$. By [Edmonds' base packing theorem](https://kostochk.web.illinois.edu/math583/matroids3.pdf#page=8), the remaining columns contain $k-s$ disjoint bases of $V$. Indeed for any set of remaining columns apply this estimate with $W$ its span. This gives the required lower bound on the size of its complement in terms of its rank deficit.

Group the bases into disjoint batches of $2(p-1)$, discarding any leftover ones. Apply Keevash's Corollary 1.3 to the matrix of each batch, in any fixed basis of $V$. This gives a set $T$ of $(p-1)r$ columns whose square matrix after repeating each coordinate row $p-1$ times has nonzero permanent over $`\mathbb F_p`$. The positions are labelled throughout, so equal columns do not create an ambiguity.

## A constant signed count for every target

Write the two symbols on position $i\in T$ as $`c_i,c_i+d_i`$ with $`d_i\ne0`$. Absorb the first symbols and all outside contributions into the desired target $y$. The polynomial

~~~math
       Q_y(X)=\prod_{j=1}^r\left[
                1-\left(\sum_{i\in T}g_{i,j}d_i X_i-y_j\right)^{p-1}
                                  \right]
~~~

indicates the desired target on the binary choices of second symbols. Its degree is at most $`|T|`$. Taking the alternating sum over the Boolean cube with signs $`(-1)^{|T|-\sum_i X_i}`$ extracts the coefficient of $`\prod_{i\in T}X_i`$. Any monomial missing a position cancels, and the degree bound leaves only this monomial involving all positions. The coefficient is

~~~math
                    (-1)^r\left(\prod_{i\in T}d_i\right)
                             \mathop{\rm per}(M_T),
~~~

where $`M_T`$ is the repeated-row matrix. This proves the signed assertion up to the fixed sign $`(-1)^{|T|}`$ converting the convention. In particular each target occurs, giving the completion count. As the label is determined by the original reading for binary symbols, (3) follows.

To see (4), the function $x\mapsto\ln(x/(1+\delta x))$ with $\delta=1-e^{-h}$ is concave. At $x=2$ its value exceeds $2h(x-1)$ for small $h$. At the right endpoint in (4) its value is $\ln(1/h)+o(1)$, while $2h(x-1)\le(1-2\epsilon)\ln(1/h)$. This gives $k\ge2(p-1)$ on the whole interval. Finally $`(p-1)r/m<h(p-1)/\ln p`$ by (3), and $(x-1)/\ln x$ increases for $x>1$.
