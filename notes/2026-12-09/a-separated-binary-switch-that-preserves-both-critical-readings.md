# A separated binary switch that preserves both critical readings

Fix an integer $k\ge3$. Let $q\in(0,1)$ solve $q+q^k=1$ and put $\lambda=1/q$. There is a signed polynomial $D$ whose positive sites are $k$-separated and whose positive and negative parts have equal values at **both** $q$ and $\lambda$. The extra factors in this construction are cyclotomic.

Specifically set $d=6k-5$ and
```math
 E(T)=1+T^{2k-1}-T^{k-2}-\sum_{j=k}^{2k-3}T^j-T^{2k},
 \qquad D(T)=E(T)+T^dE(T^{-1}).
```
The two positive and two negative supports of the two copies are disjoint, since $d-2k>2k$ for $k\ge3$. The four positive sites are $0,2k-1,4k-4,6k-5$ and their gaps are $2k-1,2k-3,2k-1$. Direct multiplication gives
```math
 D(T)=(1-T-T^k)(1+T^{k-1}-T^k)
       (1+T+\cdots+T^{k-3})(1+T^k)(1-T^{k-1}+T^{2k-2}).
```
One can verify the identity by multiplying both sides by $1-T$ and using $(1-T)\sum_{j=k}^{2k-3}T^j=T^k-T^{2k-2}$. A root modulo $p$ of one of the last three factors has order dividing $k-2$, $2k$ or $6(k-1)$ respectively. Indeed $(1+X)(1-X+X^2)=1+X^3$. For $k=12$ the switch has width 68. It replaces the four sites $0,23,44,67$ by $10$, $12$ through $21$, $24$, and their reflections about the midpoint $67/2$.

## Many words with distinct readings in the same prime fiber

Let $p$ be an odd prime, $y\ne0$, $n=\lfloor\log_2p\rfloor$, and $R_k(p,y)$ the least nonzero circle distance of a signed sum using sites $k,\ldots,n-1$. Assume $R_k(p,y)>1$ and $D(y)\ne0$. Put $m=n-k$ and $L=d+k=7k-5$. Tile any $m$ sites by zero tiles of length one, ordinary tiles $10^{k-1}$ of length $k$, and special tiles of length $L$. The ordinary rendering of a special tile is the positive side of $D$ followed by enough zeros to fill the tile. Its marked rendering uses the negative side instead. Use the marked rendering for every occurrence of a special tile.

Rendering each special tile on its positive side gives a binary word $A$ whose ones are at distance at least $k$. Both critical readings of the marked word equal those of $A$. Finite $k$-separated words have distinct $q$-readings: orient the first differing bit to be a positive one; the opposite word from that point onward contributes strictly less than $q/(1-q^k)=1$. Reversing the words at fixed width proves their $\lambda$-readings are also distinct.

At a fixed $A$ the marked reading at $y$ differs from $A(y)$ by $-D(y)\sum_{i\in J}y^i$, where $J$ is the set of special tile starts. The start set is a subset of the separated ones of $A$. Distinct possible start sets therefore give distinct values: a collision between any separated words at width $m=n-k$ would produce $R_k=1$. The flattened skeleton $A$ and the set of starts determine the tiling, by a left-to-right scan. Hence for **each** ordinary prime endpoint $z$, all tilings above $z$ give different readings at $q$ and also different readings at $\lambda$. Every difference of two such words vanishes at $y$ and vanishes at neither critical real point. [Normalization of a separated collision](how-widely-separated-ones-force-a-small-nonzero-signed-tail.md)

Let $K_m(y)$ count the full binary support at width $m$ and let $F_m$ count the tilings. The recurrence $F_m=F_{m-1}+F_{m-k}+F_{m-L}$ has $F_0=1$ and $F_j=0$ for $j<0$. For the unique solution $\Lambda>1$ of
```math
                     \Lambda^{-1}+\Lambda^{-k}+\Lambda^{-L}=1
```
one has $F_m\ge\Lambda^{m-L+1}$ by induction from $0\le m<L$, where $F_m\ge1$. In particular $\Lambda>\lambda$. A single prime endpoint has at least $F_m/K_m(y)$ words with both critical readings pairwise distinct. The number of unordered pairs of this kind across the fibers is at least $(F_m^2/K_m(y)-F_m)/2$ by Cauchy–Schwarz. At $k=12$, $\log_2\Lambda=0.230144289615\ldots$ whereas $\log_2\lambda=0.230142438611\ldots$. Thus on any sequence at which $R_{12}>1$, $D(y)\ne0$ and $\log_2 K_m\le (\log_2\lambda+o(1))n$, one endpoint has at least $2^{(0.0000018509+o(1))n}$ pairwise distinct readings at each of the two critical real values. The first bound is on the joint readings. Its transfer to the ordinary support alone requires a matching upper bound on this conditional multiplicity.

For the two smaller indices the switch cannot exist. At $k=1$ finite binary words have unique values at $1/2$. At $k=2$, compress any adjacent ones at the beginning of a run using $011\mapsto100$, reading powers from lowest to highest and prepending zeros as needed. The rewrite preserves evaluation at $q=1/\varphi$ and reduces the number of ones, so it terminates at a separated finite Laurent word. Such a word is unique by the same geometric bound after shifting all sites together. Each rewrite strictly decreases the value at $\lambda=\varphi$ since $1-\lambda-\lambda^2<0$. Hence a word matching both readings of a separated skeleton is that skeleton itself.

## The exceptional critical multipliers at index twelve

At $k=12$, every sufficiently large prime and every $y$ of order above $72$ satisfying $D(y)=0$ has
```math
                  R_{12}(p,y)\le p(\lambda\,1.006^2)^{-(n-12)} .
```
In particular these multipliers give a strict exponent gain even for the **ordinary** support.

Indeed $y$ or $y^{-1}$ is a root of $f(T)=T^{12}-T^{11}-1$. This polynomial is irreducible over the rationals: under reciprocal substitution followed by $T\mapsto-T$ it becomes, up to sign, $T^{12}-T-1$, to which Selmer's theorem applies. [Selmer, Theorem 1](https://www.mscand.dk/article/download/10478/8499#page=3)

In addition to $1.17<\lambda<1.18$ there is a conjugate $\zeta$ with $1.006<|\zeta|<1.01$. Here is a rational disk certificate. For $z_0=(5803+8232i)/10000$, direct integer arithmetic gives $1.007<|z_0|<1.008$, $|f(z_0)|<0.001$, and $|f'(z_0)|>11$. On $|z-z_0|\le0.001$ the bound $|f''(z)|\le132(1.01)^{10}+110(1.01)^9<300$ holds. On its boundary the linear term $f'(z_0)(z-z_0)$ has magnitude above $0.011$, whereas the constant and the Taylor remainder together have magnitude below $0.00115$. Rouché's theorem gives the conjugate.

The inverse expanding embeddings $\lambda^{-1},\zeta^{-1},\bar\zeta^{-1}$ define a three-dimensional real contraction with a cyclic vector given by the common digit one, by Vandermonde. The absolute determinant exceeds $2^{-1/3}$ since $\lambda|\zeta|^2<1.18(1.01)^2<2^{1/3}$. The binary self-affine attractor has nonempty interior by Hare and Sidorov. Its volume and the volumes of the depth-$`m`$ cylinders show there are at least $(\lambda|\zeta|^2)^m$ distinct translation vectors. Reversing and scaling the words gives the same distinct readings for the expanding embeddings. Each is determined by the reading at $\lambda$. [Hare and Sidorov, Theorem 1.1](https://arxiv.org/pdf/1506.08714#page=1)

Full-field norm transfer at $m=n-12$ holds for all sufficiently large reducing primes. A nonzero signed difference of native values has nonzero integer norm bounded by $m^{12}M(f)^m$, with $M(f)\le\sqrt3$ by Jensen and the squared coefficient norm. This is less than $p$ eventually. The same support bound applies to roots of the reciprocal polynomial by reversal. Shift the original support by $y^{12}$ and use the shortest cyclic gap. Thus the two actual factors omitted in the switch argument cannot supply an obstruction to its strict twelfth-erasure threshold.
