# How many sums survive at fixed offsets of a real power

Let an algebraic number $\alpha$ have a real conjugate of absolute value $\lambda>1$. Fix a stride $b\ge1$ and a nonempty set $I$ of $r$ distinct residues represented in $[0,b-1]$. Write
```math
 T_k(I)=\left\{\sum_{j\in I}\sum_{h=0}^{k-1}\epsilon_{jh}\alpha^{j+bh}:
                       \epsilon_{jh}\in\{0,1\}\right\}.
```
There is an explicit lower bound at **every** row length, including fixed stride and unbounded row length. When $\lambda^b>2$, every pair of distinct offsets also gives a strict exponential improvement on the largest fiber obtainable by conditioning on one row. Both statements apply to reductions preserving the equality partition. They complement the count of offsets at which two rows add injectively. [Exceptional offsets for two rows](four-exceptional-offsets-for-two-rows-of-binary-powers.md)

## Counting distinguishable words by the gaps between offsets

For $j,j'\in I$, let $`d(j,j')\in\{1,\ldots,b\}`$ represent $j-j'$ modulo $b$. Define $t_I>1$ by
```math
       \min_{j\in I}\sum_{j'\in I}t_I^{-d(j,j')}=1-t_I^{-b}.
       \tag{1}
```
The left side decreases continuously and strictly from $r$ to zero, and the right side increases from zero to one. For every $k\ge1$,
```math
                  |T_k(I)|\ge\min(\lambda,t_I)^{bk}.
                  \tag{2}
```
In particular the right side is at least $\min(\lambda^b,r+1)^k$.

Set $t=\min(\lambda,t_I)$, $Q=t^b$ and $C=(\sum_{j\in I}t^j)/(Q-1)$. In the doubly infinite sequence of allowed powers of $t$, the total weight preceding $w=t^{j+bh}$ is
```math
               \frac{w}{1-Q^{-1}}\sum_{j'\in I}t^{-d(j,j')}\ge w .
```
Deleting the periods with $h<0$ removes total weight $C$. Each remaining weight is at most $C$ plus the sum of the smaller remaining weights. The finite list for $0\le h<k$ sums to $C(Q^k-1)$. For every real target in $[0,CQ^k]$ take the largest remaining weight whenever it fits. After processing a weight, the residual is between zero and $C$ plus the total of the unprocessed weights. This follows by subtraction when the weight fits and by the preceding weight inequality when it is skipped. The final residual lies in $[0,C]$. The intervals of length $C$ starting at the greedy sums therefore cover an interval of length $CQ^k$.

These greedy words remain distinct when evaluated at $\lambda\ge t$. For two different words take their largest differing site $m$. The lower digits of the word skipping $m$ have total strictly less than $t^m$, since the residual was strictly smaller than $t^m$ there. After division by $t^m$ each lower weight decreases as the base increases. At $\lambda$ their total is strictly less than $\lambda^m$, and the other word includes this weight. Evaluation at a real conjugate detects the distinction. For a negative conjugate, complementing every digit at an odd site turns its signed sum into a positive-base sum plus a fixed translation. This bijection preserves all fiber sizes.

**The weakest ordering of $r$ offsets.** Let $t_{b,r}>1$ be the unique root of
```math
                   t^b=1+\sum_{i=0}^{r-1}t^i .
                   \tag{3}
```
Then $t_I\ge t_{b,r}$, with equality for cyclically consecutive residues. Indeed the $r$ distinct backward distances include $b$. The smallest possible preceding sum at one residue uses precisely the $r$ largest distances $b-r+1,\ldots,b$. Consecutive offsets attain that choice at their first residue. Substitution in (1) gives (3) and $t_{b,r}^b\ge r+1$. This is sharp for the ordered-weight test (1). For $2\le r\le b$ it gives $t_{b,r}^b>r+1$. For equally spaced residues with $r\mid b$ the consecutive allowed sites have ratio $t^{b/r}$, giving $t_I^b=2^r$. For $`I=\{0,j\}`$ the full test at the actual real base takes the particular form
```math
                 \lambda^b\le 2+\lambda^{\min(j,b-j)}.
                 \tag{4}
```

There is also an exact interval interpretation of (1). At any base $t>1$, let $K_I(t)$ be the compact set of sums on the allowed sites in all periods $h<0$. Its two endpoints are $0$ and $C$. If $t\le t_I$, scaling the finite greedy covering by $Q^{-k}$ approximates every point of $[0,C]$ by a point of $K_I(t)$ within $CQ^{-k}$, for every $k$. Thus $K_I(t)=[0,C]$. If $t>t_I$, take a failing site of weight $w$ in period $h=-1$. The total of all its predecessors is less than $w$, and any word using this or a later site has weight at least $w$. This leaves a nonempty open interval missing from $K_I(t)$. In particular (3) is the exact threshold for interval coverage **simultaneously at every choice** of $r$ offsets. A gap in this real compact set alone places no strict upper bound on the exponential rate of the finite cardinalities.

At the other end, if the **maximum** of the preceding sums in (1) at $t=\lambda$ is at most $1-\lambda^{-b}$, then $|T_k(I)|=2^{rk}$ for every $k$. Each active weight is at least the sum of all its infinite predecessors and strictly exceeds the sum of its finite predecessors. The largest differing digit therefore distinguishes any two words. For two residues the condition is $\lambda^b\ge 2+\lambda^{\max(j,b-j)}$. For any number of rows it suffices that every cyclic gap between selected sites is at least $\delta b$ and $\lambda^{\delta b}\ge2$, since the preceding weights then have ratios at most $1/2$.

**The best ordering for both tests.** For fixed $b,r$ the set $`I=\{\lfloor ib/r\rfloor:0\le i<r\}`$ simultaneously maximizes the minimum preceding sum in (1) and minimizes its maximum. The two optimal values at any $t>1$ are, respectively,
```math
         \sum_{m=1}^r t^{-\lceil mb/r\rceil},\qquad
         \sum_{m=1}^r t^{-\lfloor mb/r\rfloor}.
```
Indeed, extend any increasing enumeration $z_i$ of the offsets by $z_{i+r}=z_i+b$. At an index maximizing the periodic difference $z_i-ib/r$, every backward distance $z_i-z_{i-m}$ is at least $\lceil mb/r\rceil$. At a minimizing index every such distance is at most $\lfloor mb/r\rfloor$. The displayed choice of $I$ has all these distances between the two bounds, hence attains both. Comparing the two sums with $1-t^{-b}$ gives the exact best thresholds for the interval and leading-digit tests, including strides indivisible by the number of rows. For $r=1$ both tests meet at $t^b=2$, and for $r=b$ they meet at $t=2$.

## Exact support growth and collisions

Suppose $\alpha$ is an algebraic integer with precisely one expanding conjugate, a real one of modulus $\lambda$. For each $k$,
```math
    |T_k(I)|\le C_\alpha(1+bk)^{\deg\alpha}\lambda^{bk}.
```
Under the embeddings of $\mathbb Z[\alpha]$, every sum lies in a box of coordinate radii at most $bk\max(1,|\sigma\alpha|)^{bk}$. Thickening by one fixed fundamental parallelotope bounds the number of lattice points by the displayed expression, counting two real coordinates for a complex pair. Thus
```math
    \lambda\le t_I\quad\Longrightarrow\quad
    \lim_{k\to\infty}\frac{\ln|T_k(I)|}{k}=b\ln\lambda .
    \tag{5}
```
This applies in particular to Pisot and Salem numbers. If $2<q=\lambda^b<2^r$ and $\lambda\le t_I$, each row separately has exactly $2^k$ values by its real leading digit, yet the average number of representations per occupied value is $(2^r/q)^{k+o(k)}$. Hence there are genuine collisions between tuples of distinct row values at every sufficiently large width.

## A bound on every two-row fiber

Let $q=\lambda^b>2$. Select two distinct offsets $i,j$ and put
```math
 c=\lambda^{-|j-i|},\qquad g=1-2/q,\qquad
 \varepsilon=\tfrac14\min(c-1/q,g(1-c)),\qquad
 L=1+\left\lceil\frac{\ln(c/\varepsilon)}{\ln q}\right\rceil .
```
Here $1/q<c<1$. Every joint value of these two rows has at most
```math
               2^k(1-2^{-L})^{\lfloor k/L\rfloor}
               \tag{6}
```
representations. In particular, for uniform independent bits its largest atom is at most $2^{-k}(1-2^{-L})^{\lfloor k/L\rfloor}$. Adding any other independent rows preserves this upper bound on the atom. The gain is uniform across varying strides and sources whenever $q\ge q_0>2$ and $\delta\le |j-i|/b\le1-\delta$ for fixed $\delta>0$. Indeed $c=q^{-|j-i|/b}$ gives $4\varepsilon/c\ge (1-2/q_0)(1-q_0^{-\delta})$, so $L$ is uniformly bounded.

To see this, let $K\subset[0,1]$ consist of all infinite sums of the digits $0,q-1$ at the places $q^{-1},q^{-2},\ldots$. Its two first cylinders (the subsets with a fixed first digit) have hull lengths $1/q$ and gap $g$. Each subsequent gap is a scaled copy of this gap. Thus the largest interval between two points of $cK$ that contains no point of $cK$ in its interior has length $cg$. After reversing the finite digit indexing and multiplying by a common constant, the smaller row runs through $cK_k$, the larger through $K_k$, where $K_k$ uses zero digits after position $k$. No two words in one row give the same value. For a prescribed total the first row point must belong to a translate of $-K_k\subset -K=K-1$.

Fix a prefix of length $n$ of the smaller row. Translate and scale by $q^n$ so its infinite descendants form $cK$. The target is contained in a union of translates of $K$ with unit hulls separated by gaps of at least $q-2$. These are the rescaled depth-$`n`$ target cylinders. For $n=0$ there is just one. Some point of $cK$ has distance greater than $\varepsilon$ from this union. Otherwise the gaps between the $\varepsilon$-enlarged hulls have width at least $q-2-2\varepsilon>cg$. The set $cK$ would have to lie in a single enlarged hull, since crossing a wider gap contradicts its largest gap. Within that hull, points of $cK$ would lie in the two enlarged first-cylinder hulls. Each has length $1/q+2\varepsilon<c$, so $cK$, having diameter $c$, must cross their gap of width $g-2\varepsilon>cg$. This is impossible.

The entire depth-$`L`$ child containing the uncovered point misses the target: its diameter is $cq^{-L}<\varepsilon$. At most $2^L-1$ out of $2^L$ children can contribute to the prescribed total, for every prefix. Iterate in blocks of $L$ and count any leftover digits freely. This proves (6).

## An exact example at every offset and transfer to primes

Take the positive root $\alpha$ of $X^3-X-1$ and $b=4$. The cubic is irreducible by the rational root test. Its unique real root lies between $1.32$ and $1.33$ and the other two roots have modulus $\alpha^{-1/2}<1$. Here
```math
                3\lt q=\alpha^4=\alpha^2+\alpha<2+\alpha .
```
Thus (4) holds at **every** offset $j=1,2,3$, even though $q>3$. At each of them the exact growth rate is $\ln q$, the average fiber grows at rate $\ln(4/q)$, and (6) bounds the largest fiber. At $k=6$ both rows have $64$ values. In offset order the pairs (number of occupied values, largest fiber) are $(1478,13),(1938,7),(1772,8)$, out of $4096$ ordered pairs per offset.

For any fixed integral source $\alpha$ of degree $d$ and Mahler measure $M$, let $x$ be a scalar root of its minimal polynomial modulo a prime $p$. All the row partitions above, including each fiber multiplicity, are preserved whenever
```math
                      (rk)^d M^{bk-1}\lt p .
```
Indeed a signed difference has at most $rk$ terms and degree at most $bk-1$, so this bounds its absolute integral norm. A nonzero difference disappearing at $x$ would have norm divisible by $p$. This criterion holds eventually at the original width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, $k=\lfloor a/b\rfloor$, for every fixed source and stride. For the cubic, $M=\alpha<2$ also gives $2^d M^h<p$ for every $1\le h\le\lceil\log_2p\rceil$ when $p$ is large. Applying the norm bound to $\alpha^h-1$ proves eligibility of every scalar root there. Completely split primes of this fixed field have positive density. Consequently the simultaneous conclusions at all offsets hold at eligible marks in a positive proportion of arbitrarily large primes, with $k$ growing. [Dyadic splitting at the original width](which-divisor-sets-can-occur-at-the-original-binary-width.md#many-gcds-on-primes-at-the-prescribed-width)

Here is an exact finite check at a specified prime and a separate specified row width. The norm cutoff holds since $12^3(4/3)^{23}<p$.

```python
from collections import Counter
from fractions import Fraction
from math import isqrt

x = 1003
p = x**3 - x - 1
assert p == 1009026023
assert all(p % t for t in range(2, isqrt(p) + 1))
assert all(pow(x, h, p) != 1 for h in range(1, p.bit_length() + 1))
assert 12**3 * Fraction(4, 3)**23 < p

def row(j):
    values = [0]
    for h in range(6):
        w = pow(x, 4*h + j, p)
        values += [(u + w) % p for u in values]
    assert len(set(values)) == 64
    return values

base = row(0)
counts = []
for j in range(1, 4):
    fibers = Counter((u + v) % p for u in base for v in row(j))
    counts.append((len(fibers), max(fibers.values())))
assert counts == [(1478, 13), (1938, 7), (1772, 8)]
```
