# Exponentially many common targets in every largest fiber

Let $\alpha$ be a nontorsion algebraic unit, $H=\ln M(\alpha)$, and $s\ge2$. Set $K=2^s-1$ and
```math
               \kappa=-\frac{2^{1-s}\ln(1-2^{1-s})}{2K}.
```
For $s=2$ one can take the larger value $\kappa=(1-1/w)\ln2$, where $w$ is any lower bound on the number of sites in a nonempty signed return at $\alpha$. One may always use $w=3$, and for a reciprocal minimal polynomial one may use $w=5$.

Suppose $H<\kappa$. For all sufficiently large widths $n$, **every** largest fiber $A$ of the binary endpoint map has a reference $x\in A$ and at least $\exp(c_{\alpha,s}n)$ distinct nonzero targets $c$ with the following properties. There are $K$ pairwise disjoint signed representations of $c$ on the original positions. With the signs fixed to $(-1)^{x_i}$, $(K+1)/2$ of the blocks sum to $c$, and the other $(K-1)/2$ sum to $-c$. Writing $a$ for the endpoint of $A$ and $r=\ln(2^n/|A|)$, every integer $j$ between $-(K-1)/2$ and $(K+1)/2$ satisfies
```math
                 |F^{-1}(a+jc)|\ge |A|e^{-r},\qquad
                 F(x)=\sum_{i=0}^{n-1}x_i\alpha^i .                 \tag{1}
```
The targets are realized by punctured binary cubes. Their disjoint-block switches produce the progressions through $a$. In particular (1) implies the earlier large-fiber requirement for every endpoint of the progression. [Disjoint representations and the destination-fiber bound](how-many-native-directions-have-disjoint-representations-at-one-center.md)

This gives a positive rate criterion allowing the number of targets to grow with width. If along unbounded widths some largest fiber allows at most $\exp(o(n))$ such targets at each of its references, then $H\ge\kappa$. The usual all-width transfer gives a fixed positive retained fraction at the marked prime. For three representations the putative uniform upper bound $C^d$ on the number of targets at a largest fiber fails on an explicit reciprocal family even at original prime width $n=d^2$, as shown below. [All-width transfer from a measure gap](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

## How large a local fiber can be without a target

In a block of $m$ consecutive sites, call a fiber good if some reference has a punctured $s$-cube with nonzero normalized far-corner difference. In a fiber of size $2^m e^{-b}$, the punctured-cube estimate gives a reference for which the digit distribution obeys
```math
           |\widehat\mu(\lambda)|\le
                \exp(K b)\,(1-2^{1-s})^{2^{1-s}v(\lambda)} .
```
Here $v(\lambda)$ counts the columns on which the mod-two functional $\lambda$ is nonzero. A uniform functional has mean weight $m/2$, since every power is a unit modulo two. In a fiber that is not good all these biases are one. Choosing a functional of at least the mean weight yields $b\ge\kappa m$. [Cube estimate, including arbitrary exact fibers](how-many-higher-binary-digits-occur-in-a-single-signed-return.md#the-bias-of-one-digit-on-the-allowed-cubes)

At $s=2$ the absence of a nonzero target means that the binary xor of any three fiber words stays in the fiber. Thus the fiber is an affine coset $x+U$ over $\mathbb F_2$. Let $\ell_i$ be the restriction to $U$ of coordinate $i$. For every $u\in U$ the equation $\sum_i(-1)^{x_i}\alpha^i\ell_i(u)=0$ holds with the functional values read as ordinary bits. Multiply by a nontrivial Walsh character $(-1)^{\ell(u)}$ and average over $U$. This gives a signed zero sum on the sites with $\ell_i=\ell$. Every nonempty such class therefore has at least $w$ sites. The occurring nonzero functionals span $`U^*`$, so $\dim U\le m/w$. This proves the sharper local deficit $b\ge(1-1/w)m\ln2$.

For a reciprocal unit any three or four distinct signed powers $z_i=\pm\alpha^{e_i}$ summing to zero also satisfy $\sum z_i^{-1}=0$. At three sites the first two elementary symmetric functions vanish, making all cubes $z_i^3$ equal. At four sites the first and third vanish, making the monic polynomial of the four signed powers even, so some two are opposite. Both contradict nontorsion. [Short reciprocal signed relations](cancelling-a-common-endpoint-of-two-minimal-signed-returns.md#bounded-intersections-in-the-original-list)

## The number of ways to join neighboring blocks

Fix a reference $z$ in one full fiber, and divide the sites into blocks of width $m$ with a possibly shorter last block. For another word $y$ in the fiber define its carry at a boundary $h$ by
```math
        w_h=\alpha^{-h}\sum_{i\lt h}(y_i-z_i)\alpha^i\in\mathbb Z[\alpha].
```
At an embedding with $|\sigma\alpha|>1$, the initial sum bounds $|\sigma w_h|$ by $1/(|\sigma\alpha|-1)$. At $|\sigma\alpha|<1$, use the remaining terms of the full zero sum to bound it by $1/(1-|\sigma\alpha|)$. At a unit-circle embedding, two successive boundaries $h,h+l$ satisfy
```math
          |\sigma w_{h+l}-(\sigma\alpha)^{-l}\sigma w_h|\le l\le m .
```
Given one carry, the next thus belongs to a translate of an embedding box of bounded width at every noncompact embedding and width $O(m+1)$ at the unit-circle embeddings. The order $\mathbb Z[\alpha]$ is a full lattice in the real embedding space. Adding a bounded fundamental cell to the box bounds the number of possible next carries by $B_\alpha(m)\le C_\alpha(m+1)^v$, where $v$ counts unit-circle embeddings with both members of a conjugate pair counted. This bound is uniform in the position of the block and in the reference.

There are at most $B_\alpha(m)^{\lceil n/m\rceil}$ paths of carries, starting at zero. Fixing one path prescribes exactly one native endpoint in each block: the endpoint of the reference block, normalized to start at exponent zero, plus $\alpha^l w_{h+l}-w_h$. For that path all the choices in the individual block fibers can be made independently. Their product is contained in the full fiber.

## Combining the local targets

Write $Y_n$ for the total number of endpoints. In the embedding coordinates, all the endpoints have absolute value $O_\alpha(|\sigma\alpha|^n)$ at each expanding place, $O_\alpha(1)$ at a contracting place, and $O(n)$ on the unit circle. Lattice counting as above gives $\ln Y_n\le Hn+O_\alpha(\ln(n+1))$. Thus the deficit $r$ of any largest fiber is at most $Hn+O_\alpha(\ln(n+1))$. There is also $r\ge n(\ln2)/h_0$ with a fixed integer $h_0$: choose an expanding embedding and take $|\sigma\alpha|^{h_0}\ge2$. The sites $0,h_0,2h_0,\ldots$ are dissociated by domination of the largest term, so conditioning on the other bits bounds the maximum fiber probability.

Fix $m$ so large that $\ln B_\alpha(m)/m$ is less than both $(\kappa-H)/4$ and $(\ln2)/(4h_0)$, and $|\sigma\alpha|^m\ge2$. Some path of carries has a product of block fibers of size at least $|A|B_\alpha(m)^{-\lceil n/m\rceil}$. Its total deficit is at most $r+\lceil n/m\rceil\ln B_\alpha(m)$. Every full block without a nonzero cube target contributes at least $\kappa m$ to this deficit. Consequently at least $\delta n/m$ full blocks are good for some fixed $\delta>0$ and every sufficiently large $n$.

Choose one cube in each good local fiber and assemble their references in this product of fibers. Each nonzero local target, before restoring the starting exponent, is a signed sum on $m$ sites by the exact disjoint representations identity. There are only finitely many such targets at the fixed $m$. Hence linearly many blocks have one identical nonzero target $c_0$. Keep a positive fraction of them small enough that the number $b$ kept satisfies $mb\ln2\le r/4$. This still leaves $b\ge c'_{\alpha,s} n$ for large $n$.

For every nonempty subset $J$ of the kept block indices, combine their cube directions on the disjoint blocks, setting the directions to zero elsewhere. At every proper vertex all local readings have their reference values. The common target of the resulting cube is
```math
                         c_J=c_0\sum_{j\in J}\alpha^{jm}.
```
All $2^b-1$ targets are distinct by domination at the expanding embedding. For each switch giving a point on (1), fix the changed bits in the selected blocks. All unselected block fibers from the same product can vary freely. The size of the destination fiber is at least $|A|B_\alpha(m)^{-\lceil n/m\rceil}2^{-mb}\ge |A|e^{-r}$ for sufficiently large $n$ by the choices of $m$ and $b$. This completes the proof.

## A reciprocal family at prescribed prime widths

Let $P(T)=T^4-T^3-T^2-T+1$ and let $\beta$ be its positive exterior root. It is a degree-four Salem number. Since $P(19/11)=543/14641>0$, $P(1)<0$, and there is only one exterior positive root,
```math
                1<\beta<19/11<2^{4/5},
```
where $16-(19/11)^5=100717/161051$. Thus $\ln M(\beta)=\ln\beta<(4/5)\ln2$, the three-representation threshold for reciprocal units.

For every odd $M$ the polynomial $P(T^M)$ is irreducible of degree $d=4M$ by the quartic relative-norm argument. Put $\alpha=\beta^{1/M}$. The powers $1,\alpha,\ldots,\alpha^{M-1}$ are a basis over $\mathbb Q(\beta)$. Therefore the binary fibers and their sizes split exactly over the $M$ residue classes modulo $M$, giving independent lists of consecutive powers of $\beta$. A largest fiber must be a product of largest fibers in every lane. [Degree and relative basis for this reciprocal family](when-rotating-the-residue-roots-recovers-an-exact-factor-of-the-power-word.md#a-reciprocal-family-at-which-every-prime-has-many-roots)

Each lane of length $l$ sufficiently large now gives at least $\exp(c_\beta l)$ three-representation targets through one reference. Choose one in every lane. Matching the labeled cube directions across lanes produces their sum with the matching powers of $\alpha$ as coefficients. The relative basis makes distinct target tuples give distinct targets. The product of the destination-fiber estimates (1) is exactly $|A|e^{-r}$ for the full deficit. Hence every largest fiber on the full list has at least $\exp(c_\beta n)$ such targets whenever $\lfloor n/M\rfloor$ exceeds a fixed threshold independent of $M$. In particular $n=d^2$ works for all large $M$.

These exact quadratic widths occur at eligible prime inputs. Take $M=3^k$ and let the fixed Galois field be the compositum of the splitting field of $P$ and $\mathbb Q(\zeta_3)$. Complex conjugation fixes $\beta$ and inverts $\zeta_3$. Its Frobenius conjugacy class gives a positive proportion of primes in every sufficiently large dyad where $P$ has a root and $p\equiv2\pmod 3$, by the Chebotarev density theorem. Raising to $M$ is bijective modulo such primes, so there is $x$ with $P(x^M)=0$. For $n=d^2$ choose the dyad with left endpoint $X=2^{3\cdot 2^{n-1}}$. For large $n$ every prime in this dyad has $\lfloor\log_2\lceil\log_2p\rceil\rfloor=n$. If $t$ is the order of $x$, the nonzero resultant with $T^t-1$ gives $p\le2^d\beta^t$. Since $\beta<2$ and $d=o(\ln p)$, this forces $t\ge\lceil\log_2p\rceil$. Any nonzero signed difference at $\alpha$ on the first $n$ positions has absolute norm at most $n^d\beta^{n-1}<p$. Consequently all native binary fibers, distinct centers and destinations transfer exactly. The same dyad construction works for any prescribed sequence of integer widths with $n/d\to\infty$, since $d\ln n+n\ln\beta=o(2^n)$ there. [Fixed-field Frobenius densities](https://www.impan.pl/shop/en/publication/transaction/download/product/91016#page=22)

The example establishes failure of the three-representation $C^d$ bound at these widths. Its Mahler measure is the fixed number $\beta>1$ and it supplies no counterexample to uniform exponential growth. For general $K$ the result gives an exponential lower bound on rich targets under $H<\kappa$; a universal growth proof still needs a restriction on the surviving inputs.
