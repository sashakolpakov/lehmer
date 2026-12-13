# How many affine vertices return at every large length for a small Salem number?

Fix a Salem number $1<\beta<\sqrt2$ of degree $d$, and write $O=\mathbb Z[\beta]$. Let $S_L$ consist of the binary sums of $1,\beta,\ldots,\beta^{L-1}$. The starts of closed $L$-step walks under the maps $z\mapsto\beta z$ and $z\mapsto\beta z+1$ form $C_L=S_L/(1-\beta^L)$. Then, as $m\to\infty$,

$$
 \left|\bigcap_{L\ge m} C_L\right|
 \asymp_\beta |C_m\cap C_{m+1}|\asymp_\beta m^{d-2}.                 \tag{1}
$$

At a prime reduction $\beta\mapsto y\in\mathbb F_p$, both conclusions also hold for $m=\lfloor\log_2 p\rfloor$ and sufficiently large $p$, with constants depending only on $\beta$. In particular, two successive lengths and **all** subsequent lengths have the same order of growth. This sharpens an earlier upper bound. [Common periods of a binary affine vertex](which-other-block-lengths-can-return-to-the-same-binary-affine-vertex.md)

## Which integral endpoints are binary sums?

Put $A_L=(\beta^L-1)/(\beta-1)$ and denote the two real embeddings by $+$ and $-$, with $\beta_+=\beta$ and $\beta_-=\beta^{-1}$. Write $v(B)$ for the vector at one place from each complex pair. For every closed interval $I\subset(0,1)$, there are $c>0$ and $L_0$ such that

$$
 B\in O,\quad (B/A_L)_\pm\in I,\quad \|v(B)\|\le cL,
 \quad L\ge L_0 \quad\Longrightarrow\quad B\in S_L.                  \tag{2}
$$

First take $L=2h+1$. Both real coordinates of $\beta^{-h} A_L$ equal $(\beta^{h+1}-\beta^{-h})/(\beta-1)$. The native inner box centered at $C\beta^{h+1}$ in both coordinates, with $C=\beta/[2(\beta^2-1)]$, contains **every order point** satisfying its three coordinate bounds. Multiplication by $\beta^h$ turns its symmetric words into ordinary words. This proves (2) for odd $L$ and some interval $J$ around $t_0=C(\beta-1)=\beta/[2(\beta+1)]$. [Native inner box, equation (5) and its completion argument](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

For general $I,L$, reserve $K$ bottom and $s\in\{K,K+1\}$ top digits so $b=L-K-s$ is odd. Given $a=B/A_L$, choose bottom and top words $D\in S_K$ and $U\in S_s$, and set $E=\beta^{-K}(B-D-\beta^{L-s}U)\in O$. If $D^{\rm rev}$ is the bottom word read backwards, summing the geometric series at the two real embeddings gives

$$
 (E/A_b)_+=\beta^s a_+-(\beta-1)U_++o(1),\qquad
 (E/A_b)_-=\beta^K a_--(\beta-1)D^{\rm rev}_++o(1).
$$

The errors tend uniformly to zero as $L\to\infty$ with $K$ fixed. The real binary mesh approximates $(\beta^s a_+-t_0)/(\beta-1)$ and $(\beta^K a_--t_0)/(\beta-1)$ to any fixed accuracy once $K$ is large. Indeed both targets stay at distance $\gg_I\beta^s$ or $\gg_I\beta^K$ from either endpoint of their respective ranges. Choose $U$ and $D^{\rm rev}$ independently so that both residuals lie in $J$. Rotations at the complex places give $\|v(E)\|\le\|v(B)\|+O_\beta(K+1)$. Reducing $c$ and increasing $L_0$ now gives $E\in S_b$ by the odd-length case, proving (2). [Finite real mesh from Feng's gap theorem](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#a-real-mesh-inside-the-native-covering)

## The common divisor and its unit-circle angles

Let $g,k\ge1$, put $M=kg$, and for the $d-2$ complex embeddings $\sigma$ put $\gamma_\sigma=|1-(\sigma\beta)^g|$. Count both conjugates in the product. Uniformly as $M\to\infty$,

$$
 \left|\bigcap_{j\ge k}C_{jg}\right|
 \asymp_\beta\left|\bigcap_{k\le j\le 2k}C_{jg}\right|
 \asymp_\beta \beta^g\prod_\sigma R_\sigma,
 \qquad R_\sigma=\max\{g,M\gamma_\sigma\}.                              \tag{3}
$$

For a common start $z$ write $B_j=(1-\beta^{jg})z$. Then $w=B_{k+1}-\beta^g B_k=(1-\beta^g)z\in O$. At both real places $a=(1-\beta)z=B_k/A_M$ belongs to $[0,1]$, since it is a weighted mean of bits with positive weights. Thus $w_\pm$ lie in real intervals of lengths $A_{g,+}\asymp_\beta\beta^g$ and $A_{g,-}\asymp_\beta1$.

At a complex place write $\zeta=(\sigma\beta)^g$. For $k\le j\le2k$ we have $|1-\zeta^j||\sigma z|\le2M$. Also

$$
 \max_{k\le j\le2k}|1-\zeta^j|\gg\min\{1,k|1-\zeta|\}.
$$

Indeed the maximum controls half the maximum over $1\le i\le k$ by comparing $\zeta^k$ to $\zeta^{k+i}$. For $t$ the angular distance of $\zeta$ from $1$ in turns, take $i=k$ when $kt\le1/4$, and otherwise $i=\lceil1/(4t)\rceil$, for which $it\in[1/4,3/4]$. This yields $|\sigma w|\ll R_\sigma$.

Conversely, fix an interval $I$ of positive length strictly inside $(0,1)$. Take every $w\in O$ with $(w/A_g)_\pm\in I$ and $|\sigma w|\le c' R_\sigma$, and set $z=w/(1-\beta^g)$. For every $j\ge k$, $B_j=(1+\beta^g+\cdots+\beta^{(j-1)g})w\in O$. Its normalized real coordinates lie in $I$. At a complex place the geometric sum has size at most $\min(j,2/\gamma_\sigma)$, so $|\sigma B_j|\le2c'jg$. With $c'$ sufficiently small, (2) makes $B_j$ a binary sum at every such length simultaneously.

Both the lower and upper boxes just obtained contain $\asymp_\beta V$ lattice points, where $V=\beta^g\prod_\sigma R_\sigma\to\infty$. To see this even for narrow real intervals, scale each coordinate by its box width, using the same scale on both axes of a complex coordinate. The scaled Minkowski lattice has covolume $\asymp_\beta V^{-1}$. Every nonzero order element has integral nonzero norm, so the shortest scaled vector has length $\gg_\beta V^{-1/d}$. Minkowski's second theorem bounds the last successive minimum by $O_\beta(V^{-1/d})$, hence also the covering radius. Voronoi cells therefore give the count by volume with relative error $O_\beta(V^{-1/d})$ in either scaled box. This proves (3). For (1), the lower bound follows from (3) with $g=1$. For the upper bound using only $m,m+1$, $w=(1-\beta)z=B_{m+1}-\beta B_m$ with $B_L=(1-\beta^L)z$ satisfies $|\sigma w|\le 2m+1$ at every complex place and $w_\pm\in[0,1]$.

More generally, for **any** nonempty family of positive lengths $\mathcal L$, finite or infinite, put $g=\gcd\mathcal L$. Uniformly as $\min\mathcal L\to\infty$,

$$
 \left|\bigcap_{L\in\mathcal L}C_L\right|
 \asymp_\beta\beta^g\prod_\sigma
 T_\sigma,\qquad T_\sigma=\inf_{L\in\mathcal L}
 \frac{L|1-(\sigma\beta)^g|}{|1-(\sigma\beta)^L|}.                         \tag{4}
$$

Indeed the integers $n$ for which $(1-\beta^n)z\in O$ form a subgroup since $\beta$ is a unit. Thus $w=(1-\beta^g)z\in O$ at any common start. The binary bounds at each $L$ give $|\sigma w|\le T_\sigma$. Conversely take $(w/A_g)_\pm\in I$ and $|\sigma w|\le c'T_\sigma$. For every $L\in\mathcal L$ the integral numerator $(1-\beta^L)z$ then has each complex component bounded by $c'L$, so (2) supplies a return. The lattice count applies because $T_\sigma\ge g$ by geometric summation, while for bounded $g$ each $T_\sigma\ge (\min\mathcal L)|1-(\sigma\beta)^g|/2\to\infty$. All complex denominators are nonzero since a Salem conjugate cannot be a root of unity.

The individual return lengths also have an eventual description. For $z\in\mathbb Q(\beta)$ with $((1-\beta)z)_\pm\in(0,1)$, let $e$ be the orbit length of $z+O$ under multiplication by $\beta$ on $D^{-1}O/O$, where $Dz\in O$. This is a permutation of a finite group. Integrality of $(1-\beta^L)z$ holds exactly at multiples of $e$. Its complex components are bounded by $2|\sigma z|$, so (2) shows all sufficiently large multiples of $e$ are returns. If a normalized real coordinate is $0$ or $1$, injectivity of that embedding gives the two constant-digit starts. A real coordinate outside $[0,1]$ excludes every return.

## Reduction to a prime field

Define $C_L(y)$ by $(1-y^L)z\in S_L(y)$, including when $y^L=1$. For signed differences of ordinary binary words of width $t$, every nonzero $F(\beta)$ satisfies $|N(F(\beta))|\le K_\beta\beta^t(1+t)^{d-2}$ by geometric summation at both real places and the bound $t$ at every complex place. If this upper bound is less than $p$, a word equality of width at most $t$ modulo $p$ lifts to an equality at $\beta$. Enlarging $K_\beta$ also excludes $y^L=1$ for $L<t$, by applying the same bound to $\beta^L-1$.

For (3) it suffices that $K'_\beta\beta^{2M+g}(1+M)^{d-2}<p$. Choose return words at lengths $M,M+g$ for a modular shared start. The corresponding affine maps fix the same point, so concatenating the words in either order gives equal translations. This equality lifts at width $2M+g$. The native maps have multipliers different from one, so commuting gives a common native fixed point $z$. Thus $w=(1-\beta^g)z\in O$, with $|w_+|\ll_\beta\beta^g$, $|w_-|\ll_\beta1$ and $|\sigma w|\le 2M+g$, by the two binary numerators.

For any other tested return word with native numerator $D_j$, the order element $(1-\beta^g)D_j-(1-\beta^{jg})w$ reduces to zero. Its expanding, contracting and complex absolute values are respectively $O_\beta(\beta^{jg+g})$, $O_\beta(1)$ and $O(M)$. Its norm is therefore less than $p$ in the same range, so it vanishes. This lifts all remaining tested returns. Reduction is injective on native length-$M$ starts by the width-$M$ word bound. Each native start from the lower box reduces and supplies every future return by reducing its words. This proves (3) over $\mathbb F_p$ in the given range. For (1) the initial pair alone suffices, with $t=2m+1$. At $m=\lfloor\log_2 p\rfloor$, the norm bound is $o_\beta(p)$ since $\beta^2<2$.

For any finite family in (4), its native and modular intersections are in bijection if the signed-word bound holds with $t=\min\mathcal L+\max\mathcal L$. Compare each modular return word with the same shortest one in both concatenation orders. Lifting all those equalities gives a common native fixed point, and the shortest word also gives injectivity of reduction.

For example, at Lehmer's Salem root, exact enumeration of the two binary sumsets $(1-\beta^{m+1})S_m$ and $(1-\beta^m)S_{m+1}$ gives intersection sizes $6,30,62,28,140,28,56,538,1116,202$ for $m=9,\ldots,18$; the size is $2$ for $1\le m\le8$. Their sizes and intersection sizes agree with reduction at each of $(p,y)=(92788947497,17),(43224104285449,23),(6266306782301,43)$ for all $1\le m\le18$. These are support counts for one fixed Salem number. The constants in (1)–(3) depend on that number, and a degree-uniform Mahler gap remains open.
