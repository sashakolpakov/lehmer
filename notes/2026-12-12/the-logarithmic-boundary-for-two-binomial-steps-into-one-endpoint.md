# The logarithmic boundary for two binomial steps into one endpoint

Let $\beta$ be a fixed algebraic unit of infinite order. Write $H=\log M(\beta)$, $O=\mathbb Z[\beta]$ and $u$ for the real dimension of its unit-circle embeddings. Let $A_n$ be the nonzero values of the ordinary binary words of width $n$. Fix distinct integer offsets $0=h_1<h_2<\cdots<h_k$ with $k\ge2$. Define
```math
 U_i=1+\beta^i,\qquad
 T_{n,j}=A_n\cap\bigcap_{a=1}^k U_{j+h_a} A_n,\qquad
 V_{n,j}=e^{(n-kj-\sum_a h_a)H}(1+n)^u .
```
Constants below can depend on the source and the fixed offsets. For every sufficiently large $j$ with $j+h_k<n$,
```math
 |T_{n,j}|\ll 1+V_{n,j},\qquad T_{n,j}=\varnothing\quad\text{if }V_{n,j}\lt c
```
for some $c>0$. This upper estimate works in every signature. The neutral coordinates are controlled by using every prescribed quotient as an ordinary endpoint.

Suppose in addition that the source admits an open native binary window with a neutral radius linear in its width, as described below. Then, for any fixed $\epsilon>0$, at large widths and $j\to\infty$ with $j+h_k\le (1-\epsilon)n$, one has
```math
             |T_{n,j}|\asymp V_{n,j}\qquad\text{if }V_{n,j}\ge C_\epsilon
```
for a sufficiently large fixed constant. Consequently the largest $j$ with $0<j+h_k<n$ and a nonempty intersection is
```math
       j_{\max}(n)=
        \frac{n-\sum_a h_a}{k}+\frac{u}{kH}\log n+O(1).
```
This includes every Salem source $1<\beta<\sqrt2$ and, more generally, the several-place window theorem when $u>0$ and $4H\max(r_+,r_-)\le\log2$, where $r_+,r_-$ count the real dimensions of the expanding and contracting embeddings. The counts and the threshold also transfer at every sufficiently large degree-one prime reduction of the fixed source if $2H<\log2$, at width $n=\lfloor\log_2 p\rfloor$. [Salem coverage, equation (5)](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class) · [Several-place window](a-native-binary-window-with-several-expanding-places.md) · [Two prescribed incoming steps](two-prescribed-binomial-steps-into-one-ordinary-endpoint.md)

## The upper estimate from the simultaneous quotients

Put $b=\prod_a U_{j+h_a}$. Every $t\in T_{n,j}$ yields $z=t/b$ in a fixed fractional ideal of the maximal order. Indeed $U_{j+h_b}-\beta^{h_b-h_a}U_{j+h_a}=1-\beta^{h_b-h_a}$, so every pairwise ideal gcd divides a fixed nonzero principal ideal. The product of the pairwise gcds contains enough prime factors to divide $b$ by the least common multiple of the tags: at each prime, the sum of all $k$ valuations less their maximum is at most the sum of their pairwise minima. Clearing by the fixed element $D=\prod_{a<b}(1-\beta^{h_b-h_a})$ therefore gives $Dz$ integral.

At each expanding embedding $v$, the ordinary word bound on $t$ gives $|z_v|\ll |\beta_v|^{n-kj-\sum h_a}$, since all $U_{j+h_a}/\beta^{j+h_a}$ tend to one there. At each contracting embedding $|z_v|\ll1$. At a neutral embedding put $\zeta=\beta_v$. The $k$ unit-circle points $\zeta^{j+h_a}$ have pairwise distances in a fixed finite set of positive numbers since $\zeta$ is nontorsion. All but at most one of the $k$ numbers $|1+\zeta^{j+h_a}|$ thus exceed a fixed positive constant. Drop the smallest one, with index $a_v$. The ordinary quotient $t/U_{j+h_{a_v}}$ has modulus at most $n$, so that $|z_v|\ll n$. The choice of omitted factor may differ by embedding.

The product of these bounding radii, with a complex radius counted twice, is $O(V_{n,j})$. Nonzero members of the fixed fractional ideal have norm bounded away from zero, giving the emptiness threshold. To count, rescale the box to unit radii. Distinct lattice points have separation $\gg V_{n,j}^{-1/d}$ by the norm of their difference, where $d=[\mathbb Q(\beta):\mathbb Q]$. Packing gives the upper estimate.

## Removing a progression restriction in a native binary window

Write $B$ for multiplication by $\beta$ on its expanding space, and $e$ there for the image of one. A native window on a progression of widths $m\equiv a\pmod P$ means that for two nonempty open boxes $U_+,U_-$ and some $c'>0$ every order point satisfying
```math
       B^{-(m-1)}y_+\in U_+,\qquad y_-\in U_-,
       \qquad \|y_0\|\le c'm
```
has an ordinary binary representation at all sufficiently large such widths. Equivalent product norms can be used on the neutral space. The same statement holds on **all sufficiently large widths** after replacing these boxes and $c'$ by suitable others.

For the lattice estimate used here, rescale an archimedean box of product of radii $W$ in the order lattice, counting complex radii twice. We use rectangles with comparable real and imaginary side lengths at each complex place; rotations there preserve lengths. The rescaled lattice has covolume $\asymp W^{-1}$ and first successive minimum $\gg W^{-1/d}$ by the norm of differences. All its successive minima are $O(W^{-1/d})$ by Minkowski's second theorem. The lattice covering radius is then $O(W^{-1/d})$, by taking independent vectors in a suitable ball and their fundamental parallelepiped. In particular each such box contains $\gg W$ lattice points if $W$ exceeds a sufficiently large constant: cover a fixed smaller concentric box by Voronoi cells and use their common volume. These estimates are uniform in the aspect ratios across places and in the center.

Let $E$ be the compact attractor of $f_b(y)=be+B^{-1}y$, $`b\in\{0,1\}`$. Its points are infinite normalized expanding binary sums. Then $U_+\subseteq E$. For any subbox in $U_+$ take a smaller archimedean box there, contracting coordinates in $U_-$ and the specified neutral ball. At eligible widths the unnormalized product of radii tends to infinity. The lattice estimate supplies an order point and the binary window puts its normalized expanding projection in $E$, by appending zero digits to the infinite expansion. Thus such projections are dense in $U_+$, and $E$ is closed.

For each $r$ modulo $P$, let $G_r$ be the union of $f_w(U_+)$ over compositions for all binary words of lengths congruent to $r$. Each $G_r$ is open, contained in $E$, and dense in $E$. In fact for any infinite code, the image of $E$ under its prefix contains the coded point, and its diameter tends uniformly to zero even restricting lengths to one residue. Each such image meets $G_r$. The finite intersection of all $G_r$ contains a point in the interior of $E$, by successive intersection of relatively open dense sets. Choose a nonempty box $W_+$ compactly inside a single chosen word image for each residue, and $W_-$ compactly inside $U_-$. At a general width $m$ use the fixed upper suffix for residue $r=m-a$ followed, in descending powers, by a progression word. The inverse of that suffix sends each normalized expanding target in $W_+$ into $U_+$. Removing the suffix changes the contracting coordinates by $o(1)$ and the neutral coordinates by $O(1)$, uniformly because only finitely many suffixes occur. The remaining target is an order point in the progression window; the neutral radius may be decreased to $c'm/2$ in the all-width window. This proves the claim.

## Counting common endpoints in the window

Use the resulting all-width charts $W_+,W_-$ and smaller boxes compactly inside them. The boxes can be chosen away from zero. Put $L=kj+\sum_a h_a$, and select $z\in O$ with $B^{-(n-1-L)}z_+$ in the smaller expanding box, $z_-$ in the smaller contracting box, and all neutral moduli at most $c''n$ for a sufficiently small constant $c''$ depending also on $\epsilon$. This box has product of radii comparable to $V_{n,j}$. The lattice count yields $\gg V_{n,j}$ choices above the constant threshold, including when the expanding box shrinks.

For each choice, set $t=zb$. The normalized expanding coordinates of $t$ at width $n$ differ by $o(1)$ from $B^{-(n-1-L)}z_+$ since $\prod_a(1+\beta_v^{-(j+h_a)})\to1$ at each expanding embedding. At a contracting embedding the multiplier tends to one as well. Its neutral moduli are at most $2^k$. The same comparisons work for each $z b/U_{j+h_a}$, using width $n-j-h_a$ for that quotient; all these widths are at least $\epsilon n$. Thus the window gives ordinary representations for the target and its quotients simultaneously. Distinct selected scalars give distinct nonzero targets. The upper and lower estimates applied on opposite sides of the fixed volume thresholds yield the formula for $j_{\max}$ by rounding.

For transfer, each incidence $t=U_i y$ at a reducing prime compares a width-$`n`$ endpoint with a binomial times another such endpoint. A nonzero difference has absolute algebraic norm bounded by $\exp(2nH+O_\beta(\log n))$, below $p$ eventually if $2H<\log 2$. The endpoints themselves also inject. The statement follows for the whole incidence graph.

For the two original offsets $0,1$, the coefficient of $\log n$ is $u/(2H)$. In particular, an overshoot growing more slowly than $\log n$ still permits actual common endpoints at every fixed small Salem source, including its prime-field reductions. The remaining finite-group question asks for common endpoints beyond the source-dependent logarithmic range whenever the number of distinct ordinary sums has small exponential rate.
