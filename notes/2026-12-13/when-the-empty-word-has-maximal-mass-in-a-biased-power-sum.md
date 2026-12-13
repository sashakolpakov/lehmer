# When the empty word has maximal mass in a biased power sum

Let $a$ be a nontorsion algebraic unit. For a finite set $J$ of integer exponents and a target $y$, write $R_t(J,y)$ for the number of $t$-element subsets whose powers of $a$ sum to $y$. Write $M_t(a)$ for the supremum over the mask and target, with $M_0=1$. A mask can always be enlarged to a full interval. Translation of an interval rescales its targets, so intervals beginning at zero suffice. Put
```math
     F(J,y;z)=\sum_{t\ge0}R_t(J,y)z^t,\qquad
     K(a)=\sup_{t\ge1}M_t(a)^{1/t}.
```

The largest possible value of $F$ is exactly one for $0\le z\le 1/K(a)$ and is unbounded for $z>1/K(a)$. At the golden ratio $K=2$. More generally there is an exact formula for every multinacci number and the same value survives in radical extensions of full relative degree. These conclusions transfer to the logarithmic-width lists at prime reductions of a fixed unit of measure below two. The general uniform bound needed for Lehmer remains open. [One-cardinality criterion](testing-ordinary-subset-sums-at-one-arbitrarily-slowly-growing-cardinality.md) · [Positive conjugate estimates](positive-real-conjugates-bound-the-largest-ordinary-subset-fiber.md)

## Concatenation and the biased atom

Translate two finite intervals apart. Independent choices of representations on them give distinct representations of their combined target. Hence $M_{s+t}\ge M_s M_t$, and $M_t^{1/t}\to K(a)$, with infinity allowed. If some $M_s=\infty$, padding by fixed sites gives $M_t=\infty$ for all $t\ge s$. If a single finite block has $F(J,y;z)>1$, repeating that block $r$ times gives a target with weighted fiber at least $F(J,y;z)^r$. On the other hand, when $K<\infty$ and $z\le1/K$, each layer of that repeated block contributes at most $M_s z^s\le1$, and there are at most $r|J|+1$ layers. This proves $F\le1$, **including at the boundary**. When $z>1/K$, the definition of $K$ gives a finite block with a single layer of weight greater than one. At $z=0$ the empty subset contributes one at zero and every other contribution vanishes.

For independent inclusions of probability $q<1$, the mass at $y$ is $(1-q)^{|J|}F(J,y;q/(1-q))$. Thus up to and including $q=1/(K+1)$ every atom is bounded by the probability of the empty word. Above this threshold the ratio to the empty word's probability can grow exponentially in the width by repeating a finite block. If a nonempty ordinary subset sums to zero, its disjoint translates are arbitrarily many representations of zero at the same weight, so $K=\infty$. Conversely, if there is no such subset, every nonempty representation is a primitive representation of its nonzero target, and the fixed-unit exponential primitive count gives $K<\infty$. A positive real conjugate guarantees the latter possibility. [Fixed-unit primitive count](../2026-12-09/how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md)

## A finite computation for each layer

Suppose no nonempty subset of distinct integer powers of $a$ sums to zero. Let $d=[\mathbb Q(a):\mathbb Q]$, $H=\ln M(a)>0$, and fix $t\ge1$. Put
```math
       g=\left\lfloor d\ln(2t)/H\right\rfloor,\qquad
       W_t=t(2tg+1).
```
Then $M_t(a)$ equals the largest $t$-subset multiplicity on the first $W_t$ powers. This lets one calculate it over a single finite interval by reducing the subset polynomials modulo the minimal polynomial, with no search over targets beyond the resulting values.

Fix a reference representation $A$ of size $t$. For any other representation $B$ of the same size and target, remove their common sites and partition the signed difference into minimal nonempty vanishing subrelations. Every such subrelation contains at least one site of $A$ because a one-sided vanishing relation is excluded. Each gap between consecutive sites of the subrelation is at most $g$. Indeed, if it has $s\le2t$ terms and consecutive sites $b,b+h$, divide the sum on the right by $a^{b+h}$. It is a nonzero algebraic integer. At embeddings of modulus at most one the right side bounds its modulus by $s$. At expanding embeddings the opposite left side bounds it by $s|\sigma a|^{-h}$. Taking the norm gives $1\le s^d e^{-hH}$.

From every site of $B\setminus A$, walk along its subrelation to the nearest site of $A$ in either available direction. Up to that first anchor there are at most $t$ gaps, so every site of $B$ lies in the union $U$ of the integer intervals $[i-tg,i+tg]$, $i\in A$. The entire support of each subrelation is inside a **single** connected component of $U$. To see this, any run of $B$ sites between consecutive anchors in that subrelation has at most $t$ terms and gaps at most $g$. The anchors are at distance at most $(t+1)g\le2tg$ and their intervals overlap. A leading or trailing run is covered by the interval of its adjacent anchor. The conclusion also holds when two anchors are consecutive with no intervening site. Thus $A$ and $B$ have equal sums separately in each component. Translate the components to disjoint consecutive intervals, applying the same map to every representation. Their separate target equalities persist and distinct subsets stay distinct. The total number of sites is at most $W_t$.

Let $`L_{n,t}(a)=\max_y R_t(\{0,\ldots,n-1\},y)`$. Even without an effective value of $W_t$, for every sequence $t\to\infty$, $t=o(n)$ one has
```math
                        L_{n,t}(a)^{1/t}\longrightarrow K(a).
```
Indeed choose any finite block with $r$ equal representations of size $s$. Repeat it $\lfloor t/s\rfloor$ times, and pad the remaining $t\bmod s$ sites with fixed terms. Its width is $O_{\text{block}}(t)$ and the resulting fiber has size at least $r^{\lfloor t/s\rfloor}$. Taking the supremum over blocks proves the lower bound, also for infinite $K$. The upper bound follows from $M_t$. For a fixed $a$ with $M(a)<2$, any nonzero difference of binary words on the first $n=\lceil\log_2 p\rceil$ powers has nonzero integral norm of magnitude at most $n^d M(a)^{n-1}<p$ for all sufficiently large $p$. Thus at **every** prime at which the minimal polynomial has a root, for any choice of root, the modular and native endpoint partitions agree at that width once $p$ is sufficiently large. The same diagonal limit holds there, and $L_{n,t}=M_t$ exactly whenever $n\ge W_t$ in the zero-free case. Here the prime threshold may depend on the unit.

## Exact thresholds in increasing degree

For $m\ge2$, let $\beta_m>1$ be the positive root of $1=\beta_m^{-1}+\cdots+\beta_m^{-m}$. Then
```math
              K(\beta_m)=1/z_m,\qquad z_m+z_m^{m-1}=1,\quad 0\lt z_m<1 .
```
Write $\beta=\beta_m$. It lies between the golden ratio and two, and $2-\beta=\beta^{-m}$. For $Y>0$ choose $k$ so $\beta^k\le Y<\beta^{k+1}$. Any finite representation uses sites at most $k$. A representation omitting $k$ must include **all** the sites $k-1,\ldots,k-(m-1)$. Omitting $k-j$ for some $1\le j\le m-1$ leaves a sum strictly below
```math
              \frac{\beta^k}{\beta-1}-\beta^{k-j}\le \beta^k .
```
The second inequality follows from $2-\beta=\beta^{-m}$ and $\beta(\beta-1)\ge1$. The strict inequality in the finite tail also handles $Y=\beta^k$. Branch on whether the representation uses $k$. Remove that one site in the first branch and the $m-1$ forced sites in the other. If a required site is absent from the mask the corresponding branch contributes zero. Induction on the size of the mask gives $F(J,Y;z)\le1$ for $z+z^{m-1}\le1$. The target zero contains just the empty word, and negative targets have no representations.

For the reverse inequality start with the singleton representing one and repeatedly replace the smallest occupied power by the preceding $m$ powers. This keeps all sites distinct and gives one representation at each size $1+h(m-1)$ for $h\ge0$. Their weights sum to $z/(1-z^{m-1})$ for $0<z<1$. For $z_m<z<1$ a finite initial segment already has total weight greater than one. Monotonicity covers $z\ge1$.

At $\varphi=\beta_2$ this yields $K=2$ and critical inclusion probability $1/3$. One can see the rate directly at every size $t$. Take $k$ sufficiently separated translates of the preceding one-target construction. Distribute $t$ sites into positive counts over the $k$ blocks. Every composition gives a distinct representation of one common target, so
```math
           \binom{t-1}{\lfloor(t-1)/2\rfloor}\le M_t(\varphi)\le 2^{t-1}.
```
For the upper estimate, when $m=2$ there are at most two possible largest sites and after one is removed the same observation applies; $M_1=1$.

Finally suppose $\theta^b=\beta$ and $[\mathbb Q(\theta):\mathbb Q(\beta)]=b$. Split positions into their residue classes modulo $b$. The basis $1,\theta,\ldots,\theta^{b-1}$ makes the target in each class unique. Hence the weighted fiber is a product of $b$ individual weighted fibers at $\beta$. Using one residue class gives the reverse comparison, so $K(\theta)=K(\beta)$. In particular $\theta_s=\varphi^{1/2^s}$ has degree $2^{s+1}$ and $K(\theta_s)=2$ for every $s\ge0$. Indeed $\varphi$ has a negative real conjugate, and at each subsequent quadratic extension the embedding sending the new root to its negative gives another negative real conjugate. Such an element cannot be a square in its own field. This proves the successive doublings. Its minimal polynomial is $X^{2b}-X^b-1$ for $b=2^s$, hence its Mahler measure is $\varphi$ and its largest conjugate modulus tends to one. For every fixed $s$, all sufficiently large prime reductions share the same sparse-layer rate two at the original width. The finite threshold in $p$ is allowed to vary with $s$.

## A bound uniform in the degree and the sparse prime-field layer

The golden-ratio family also permits the degree to grow with the prime. Let $b$ be a power of two, $x$ any root of $X^{2b}-X^b-1$ modulo $p$ and $n=\lceil\log_2p\rceil$. If $t\to\infty$, $t=o(n)$ and $b=o(n/\ln(2t))$, then
```math
     \left(\max_{y\in C_p}\#\{I\subset[0,n): |I|=t,\ \sum_{i\in I}x^i=y\}\right)^{1/t}
          \longrightarrow 2 .
```
Both degree and width vary in this assertion. There is no order restriction on the chosen roots.

First work at $\theta=\varphi^{1/b}$. Choose any $L\ge2$ with $(2L-1)(t+b)\le n$. Within each class modulo $b$ take disjoint consecutive blocks of $2L-1$ class sites. The number of blocks is at least $n/(2L-1)-b\ge t$. In each block its highest power has a representation of every size $1,\ldots,L$ using sites of that same block, by repeatedly splitting the lowest occupied golden-ratio power. Let $u_t$ count ordered compositions of $t$ with parts at most $L$. Then $u_0=1$ and $u_j=2^{j-1}$ for $1\le j\le L$. Thereafter $u_j=u_{j-1}+\cdots+u_{j-L}$, which gives $u_t\ge\beta_L^t/2$ by induction. Some number $k\le t$ of parts accounts for at least $u_t/t$ compositions. Use the same $k$ blocks for all these compositions. Assign successive parts to their blocks to get distinct $t$-subsets of one target. Together with the weighted upper bound this proves
```math
                    \frac{\beta_L^t}{2t}\le L_{n,t}(\theta)\le 2^t .
```
In the stated regime $n/(t+b)\to\infty$ allows $L\to\infty$, and $\beta_L\to2$.

To transfer the upper bound uniformly let $W$ be a difference of two layer words with $W(\theta)\ne0$. Its coefficients are $0,1,-1$ and occupy at most $2t$ positions. Put $C=(1-1/\varphi)^{-1}$, and let $\zeta$ be a primitive $`b`$th root of unity. In the expanding embeddings $\theta\zeta^j$ normalize the readings by $\theta^{n-1}$. Group the polynomial by residue modulo $b$. The contribution of each residue before the phase $\zeta^{jr}$ has modulus at most $C$ by the geometric series with ratio $\theta^{-b}=1/\varphi$. At most $\min(b,2t)$ residues occur. Parseval for the $b$ rotations bounds the mean squared normalized reading by $C^2\min(b,2t)$. The other $b$ embeddings are $\lambda\zeta^j$ with $\lambda^b=-1/\varphi$. They satisfy the same mean-square bound without normalization, since now the terms decrease along each residue. The geometric mean of the squared moduli is at most their arithmetic mean. Taking the product over the two groups gives
```math
              1\le |N(W(\theta))|
                   \le \varphi^{n-1}\big(C^2\min(b,2t)\big)^b.
```
A modular equality at any root of the minimal polynomial would force $p$ to divide that integer. As $p>2^{n-1}$, the whole layer partition survives whenever $b\ln(C^2\min(b,2t))\le(n-1)\ln(2/\varphi)$. In particular it survives throughout the stated asymptotic regime. The Mahler measure of this family stays fixed at $\varphi$.

For example, take $b=4$, $x=1018$ and the prime $p=x^8-x^4-1=1153406047091985084783599$. At width $80$, enumerating triples gives exactly $79{,}736$ distinct endpoints both modulo the polynomial over the integers and modulo $p$. To reproduce this, for each triple $i<j<k<80$ record the coefficient vector of $(X^i+X^j+X^k)\bmod(X^8-X^4-1)$ and its evaluation at $1018$ modulo $p$. Each residue has exactly one such vector. At smaller primes extra equalities can occur. For $b=2$, $p=71$ and $x=3$, the two pairs $`\{0,3\}`$ and $`\{2,6\}`$ both read $28$. Their native readings differ by $\theta^2(3-\theta)\ne0$ up to sign.

## The exact limit when the degree is comparable to the width

Fix an integer $h\ge1$ and take $n=hb$, $b=2^s\to\infty$, $t\to\infty$, $t=o(b)$. Put $L=\lceil h/2\rceil$ and define $\beta_1=1$. At prime roots in the dyad $2^{n-1}<p<2^n$ the limiting $`t`$th root of the largest $t$-subset fiber is **exactly** $\beta_L$, after omitting at most $\exp(o(n))$ primes per dyad. Thus it is one for $h=1,2$, the golden ratio for $h=3,4$, and the tribonacci number for $h=5,6$.

In one lane of $h$ golden-ratio sites the exact activity threshold is $z=1/\beta_L$. To prove the upper bound, it suffices to handle any submask of $[0,h)$. If $Y>0$ is represented, choose $\varphi^k\le Y<\varphi^{k+1}$. Then $0\le k\le h$ by the sum of all available powers. If site $k$ is missing from a representation, $k-1$ must occur, since all smaller powers in a finite mask sum strictly below $\varphi^k$. After subtracting $\varphi^{k-1}$ the residual is at least $\varphi^{k-2}$. Continue down in steps of two. The first used site $k-2(j-1)$ of the same parity as $k$, together with the forced intervening sites of the opposite parity, represents precisely $\varphi^k$ with $j$ terms. Every representation has such a first site because even the infinite sum of the opposite-parity sites strictly below $k$ is only $\varphi^k$. There are at most $L$ possible positive values of $j$. For $k<h$ this follows from the length of the interval; for $k=h$ the first value $j=1$ is unavailable. The rest is a representation on fewer available sites. Induction on the submask size bounds its weighted mass by one when $z+\cdots+z^L\le1$, and then the sum over branches is bounded by $z+\cdots+z^L$ since $0\le z\le1$. For the lower bound, the highest power in a full lane has representations of all sizes $1,\ldots,L$.

The $b$ lanes have independent native readings. Their product thus bounds every layer multiplicity by $\beta_L^t$. For the matching lower bound there are at least $t$ full lanes, so the preceding composition argument gives $\beta_L^t/(2t)$ using the expansions of the highest power in each lane. This also covers $L=1$ directly with unique native readings.

To transfer this sparse partition, there are $\exp(o(n))$ signed differences of weight at most $2t$, by the binomial bound and $t=o(n)$. Each nonzero native value has norm of logarithm $O(n\ln(2n))$ by the preceding estimate. Its prime divisors in the dyad number $O(\ln(2n))$. The union of exceptional primes still has size $\exp(o(n))$. There are actual high-order marks throughout these dyads. For every prime $p\equiv11\pmod{20}$ the quadratic $X^2-X-1$ splits, and its roots have nonsquare product $-1$, so one root is a square. Since $p-1$ is twice an odd integer, every square is a $`b`$th power for $s\ge1$. Marks of order at most $n$ would force $p$ to divide $\prod_{j=1}^n |N_{\mathbb Q(\varphi)/\mathbb Q}(\varphi^j-1)|$, whose logarithm is $O(n^2)$. Discarding these and the sparse-transfer exceptions still leaves asymptotically one eighth of the primes of the dyad in this progression. [Prime number theorem for a fixed arithmetic progression](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf)
