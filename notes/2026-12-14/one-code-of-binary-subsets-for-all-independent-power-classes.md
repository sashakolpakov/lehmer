# One code of binary subsets for all independent power classes

At width $L$, a binary word $u$ represents the polynomial $U(T)=\sum_{j=0}^{L-1}u_jT^j$. For each nontorsion algebraic unit $\alpha$, let $f_\alpha$ send the word to $U(\alpha)$. Only the partition into fibers matters. There are $r\le 1+L3^L$ different partitions. A nondiscrete partition has a marked minimal polynomial dividing a signed difference of degree below $L$. Each such difference has at most $L$ irreducible factors, each producing a single partition. The discrete partition also occurs, for instance at a unit of degree greater than $L$. The family can be computed by factoring the signed differences.

An array of $h$ words gives one subset of the $hL$ positions: the word in row $i$ occupies exponents $i+hj$, with $0\le i<h$. Write $C_L(h)$ for the largest number of arrays in one list such that, for *every* native partition $f$, the coordinatewise reading $f^h$ is injective on the list. Equivalently, for every pair of different arrays the nonzero row differences have only monomial or cyclotomic common factors over the rationals. At any marked unit $\beta$ with $\beta^h=\alpha$ and $[\mathbb Q(\beta):\mathbb Q(\alpha)]=h$, different readings are different ordinary subset sums at $\beta$. Indeed, the signed row differences are multiplied by $1,\beta,\ldots,\beta^{h-1}$, which are independent over $\mathbb Q(\alpha)$. Thus a single list works for all these inputs and for their eligible finite-field realizations. [Transfer of the signed partitions](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## Finite bounds from one input law

Use natural logarithms for entropy and let $\mu$ range over probability measures on the $2^L$ binary words. Define
```math
        R_L=\max_\mu\min_f H(f_*\mu),\qquad
        U=L\ln2+\ln(h+1),\qquad
        v=U\sqrt{\frac{\ln(2r)}{2h}} .
```
Then at every $h\ge1$,
```math
 R_L-\frac{R_L}{h+1}-v-\frac{\ln(2r)}h
             \ \le\ \frac{\ln C_L(h)}h\ \le\ R_L .                   \tag{1}
```
In particular the normalized error after dividing by $L$ tends to zero whenever $h/L\to\infty$. This applies to total width $a=L^3$ and stride $h=L^2=o(a)$. The distribution attaining the maximum exists by finite-dimensional compactness.

For the upper bound take a uniform codeword and let $\mu_i$ be its $`i`$th row law. Under every $f$ the tuple of outputs has entropy $\ln C_L(h)$. Subadditivity and concavity bound it above by $`hH(f_*\bar\mu)`$, where $\bar\mu$ is the average of the row laws. Minimize over $f$.

For the lower bound mix a maximizing law with weight $1/(h+1)$ of the uniform distribution on all binary words. Call the result $\nu$. For every $f$, $`H_f=H(f_*\nu)\ge h R_L/(h+1)`$. Sample $h$ rows independently with law $\nu$. A row's observed value has negative log probability in $[0,U]$, with mean $H_f$. Hoeffding's inequality gives probability at most $1/(2r)$ that the sum for a particular $f$ is less than $h(H_f-v)$. With probability at least $1/2$, all readings satisfy their bounds. For each such array the full inverse image of its $f$-reading has product probability at most $\exp[-h(H_f-v)]$. Greedily choose an array from the good set and remove all arrays agreeing with it at any $f$. Each choice removes probability at most $r\exp[-h(hR_L/(h+1)-v)]$. This proves (1). Since $r\le1+L3^L$ and $R_L\le L\ln2$, the normalized error is $O((1+\ln(h+1)/L)\sqrt{L/h}+1/h)$.

The same proof gives **one ordered list with a different guaranteed length for each input**. Start with any law having positive mass on all words, use $U$ equal to the largest negative log probability of a word, and form $v$ as above. Set
```math
             K_f=\left\lfloor e^{h(H_f-v)}/(4r)\right\rfloor .
```
At index $j\le\max_f K_f$ require a new array to have a different reading from all previous arrays only at those $f$ with $K_f\ge j$. Their forbidden fibers use at most $\sum_{f:K_f\ge j}(j-1)e^{-h(H_f-v)}\le1/4$ of the sampling mass. A good choice remains. For each $f$, its first $K_f$ arrays have genuinely distinct ordinary endpoints at full relative degree $h$.

A positive lower bound for $R_L/L$ along unbounded $L$ would give a uniform measure gap. Indeed for each fixed nontorsion unit $\alpha$, $R_L$ is at most the logarithm of its number of endpoints. This is at most $L\ln M(\alpha)+O_\alpha(\ln(2L))$ by the conjugate-coordinate lattice count. Conversely a positive gap gives a uniform positive fraction of independent positions at every $L$ and every native unit. Under the common law of independent fair bits, their sum has entropy equal to their count times $\ln2$. Adding the independent sum on the remaining sites preserves this lower bound by conditioning. This proves the equivalence, including for the single array schedule $h=L^2$ in (1). Establishing the positive lower bound on $R_L/L$ as $L$ grows is open. [Endpoint volume bound](two-binary-polynomial-divisibility-tests-at-each-original-width.md#what-one-width-proves-about-every-degree-up-to-a-cutoff) · [All-width independent selection](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## A sharp simultaneous gain from three-site rows

At $L=3$ the only nontorsion factors giving a collision are $T^2-T-1$ and $T^2+T-1$. A signed quadratic with leading and constant coefficients of magnitude one is either one of these up to sign, or has only roots of unity. Number the words by $u_0+2u_1+4u_2$. The two partitions identify the pair $`\{3,4\}`$ and the disjoint pair $`\{1,6\}`$ respectively. The words $0,2,5,7$ are singletons in both. Both golden-unit sources give actual independent extensions of every order $h$. The positive golden ratio $\varphi$ is primitive modulo torsion in its real quadratic field because a positive unit $1<u<\varphi$ would have nonintegral trace $u+1/u\in(2,\sqrt5)$ or $u-1/u\in(0,1)$. Consequently it cannot be a proper power modulo sign. Negation preserves primitivity. Taking the relative norm of any $`h`$th root gives degree $h$ by the primitive-unit argument. [Relative norm and primitive units](counting-common-factors-with-one-prescribed-exponent-gcd.md#normalizing-the-source-and-keeping-every-stride)

The exact maximum is
```math
 C_3(h)=\sum_{i+j+k=h}\frac{h!}{i!j!k!}\,4^k\,2^{\min(i,j)}
       \asymp \frac{(4+2\sqrt2)^h}{\sqrt{h}}\qquad(h\ge1).            \tag{2}
```
Fix the positions of the $i$ words in the first pair, the $j$ in the other pair, and the precise values of the remaining $k$ words. Both outputs recover this pattern. On it one partition reads the $j$ within-pair bits and the other reads the $i$ bits. A matching between the possible $i$- and $j$-bit strings has size at most $2^{\min(i,j)}$, achieved by padding the shorter string with zeros on the longer side. Summing over recoverable patterns proves (2). For the asymptotic, set $Z=4+2\sqrt2$ and take a lazy symmetric walk with step probabilities $\sqrt2/Z,4/Z,\sqrt2/Z$ at $-1,0,1$ respectively. The sum divided by $Z^h$ is $\mathbb E 2^{-|S_h|/2}$. The characteristic function $(4+2\sqrt2\cos t)/Z$ is positive. Fourier inversion bounds every atom by the atom at zero, and the latter is of order $1/\sqrt h$ by integrating over $[-\pi,\pi]$ using $1-\cos t\asymp t^2$. Summing the geometric weights gives the upper bound and the zero atom gives the lower bound.

Thus the optimal one-row list contains six words and either individual partition admits seven. Sharing letters between rows gives the strictly intermediate per-row factor $4+2\sqrt2$ in the limit. A maximizing input law gives mass $1/Z$ to each of the four singleton words and $1/(Z\sqrt2)$ to each of the four paired words: both nontrivial projections have entropy $\ln Z$. For $h=1,2,3,4$ the maxima are $6,38,246,1610$. They can be checked independently by a maximum matching of the two actual evaluation maps. Its two vertex classes consist of tuples of exact quadratic remainders, with one edge for each original array.
```python
from itertools import product
from math import comb

def remainder(word, sign):
    low, middle, high = ((word >> j) & 1 for j in range(3))
    return (low + high, middle + sign * high)

def max_common_code(h):
    edges = {}
    for words in product(range(8), repeat=h):
        a = tuple(remainder(w, 1) for w in words)
        b = tuple(remainder(w, -1) for w in words)
        edges.setdefault(a, set()).add(b)
    mate = {}
    def augment(a, visited):
        for b in edges[a]:
            if b in visited:
                continue
            visited.add(b)
            if b not in mate or augment(mate[b], visited):
                mate[b] = a
                return True
        return False
    return sum(augment(a, set()) for a in edges)

for h in range(1, 5):
    value = sum(comb(h, i)*comb(h-i, j)*4**(h-i-j)*2**min(i, j)
                for i in range(h+1) for j in range(h-i+1))
    assert max_common_code(h) == value == [6, 38, 246, 1610][h-1]
```
