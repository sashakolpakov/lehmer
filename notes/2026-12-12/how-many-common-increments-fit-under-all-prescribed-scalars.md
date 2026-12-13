# How many common increments fit under all prescribed scalars

For a finite set $S$ in a field, a finite scalar set $\Gamma$ containing 1, and an integer $t\ge1$, let $M(S,\Gamma,t)$ be the largest size of a set $B$ containing zero such that one $c\in S$ satisfies
```math
        c+\gamma_1 B+\cdots+\gamma_t B\ \subseteq S
                 \qquad(\gamma_1,\ldots,\gamma_t\in\Gamma).
```
The same center and alphabet must work for every choice, and the $t$ letters may be chosen independently. A zero scalar may be discarded.

Fix a Salem number $1<\beta<\sqrt2$, put $K=\mathbb Q(\beta)$, $d=[K:\mathbb Q]$ and $H=\log\beta$. Let $S_n$ be the ordinary binary sums on the first $n$ powers. For any finite $\Gamma\subset K$ containing 1 let $J(\Gamma)=d h([\gamma]_{\gamma\in\Gamma})$ be the relative logarithmic projective height of its coordinates, one of which is 1. For all sufficiently large $n$,
```math
 M(S_n,\Gamma,t)\ \asymp_\beta    \max\{1,\ e^{nH} n^{d-2}e^{-J(\Gamma)}t^{-d}\}.
```
The constants and starting width depend only on $\beta$. The number of scalars, their denominators, and $t$ may all grow with $n$. The lower bound even uses one center $c_n$ fixed for all $\Gamma,t$. There is a corresponding exact identification of this finite optimization at every sufficiently large prime-field reduction at the natural width, given below.

## A height upper bound in every signature

For any nontorsion unit $\alpha$ in its native field $K$ of degree $d$, write $O=\mathbb Z[\alpha]$ and let $O_K$ be the maximal order. Set
```math
 W_\sigma=\sum_{j\lt n}|\sigma\alpha|^j,\qquad
 G_\sigma=\max_{\gamma\in\Gamma}|\sigma\gamma|,\qquad
 \mathfrak d=\{u\in O_K:u\gamma\in O_K\text{ for all }\gamma\in\Gamma\}.
```
Then $J(\Gamma)=\log N\mathfrak d+\sum_\sigma\log G_\sigma$, with complex places counted twice. Indeed $\mathfrak d$ uses the largest denominator exponent at each finite prime, exactly the finite-place contribution in the projective height. For any valid alphabet, $c+b$ and $c+\gamma b$ are ordinary by the zero letter and the choice $1\in\Gamma$. In particular the letters and their differences belong to $\mathfrak d$. Also $c+t\gamma b$ is ordinary for every $b$. Two different letters have difference of modulus at most $W_\sigma/(tG_\sigma)$ at each embedding. Their difference has absolute norm at least $N\mathfrak d$ by ideal containment. Scale the embedding coordinates by $tG_\sigma/W_\sigma$. All scaled letters lie in a unit ball centered at zero because $0\in B$. Distinct letters are separated in maximum norm by at least $X^{-1/d}$ with $X=t^{-d}e^{-J(\Gamma)}\prod_\sigma W_\sigma$. Disjoint balls of half this radius show
```math
             M(S_n,\Gamma,t)\le(1+2X^{1/d})^d .
```
Moreover $M\ge2$ requires $X\ge1$ by the norm of a nonzero letter. This improves the single-delay upper bound to entire scalar lists, including finite places. Since $\prod W_\sigma\ll_\beta e^{nH}n^{d-2}$ for the fixed Salem source, it proves the required upper estimate.

## A common center and a matching lower bound

The fixed-source binary covering theorem gives a translated box in centered exponent coordinates $[-m,m]$ all of whose order points are binary sums. The two real radii are bounded below by a constant times $\beta^m$, and each neutral real dimension has radius bounded below by a constant times $m$. Take $m=\lfloor(n-1)/2\rfloor$. Since all these radii tend to infinity in the centered coordinates, rounding the center using a fixed fundamental cell of $O$ gives an order point about which the box still contains a concentric product of intervals and complex discs of half those radii, up to a fixed dimension constant. Multiplication by $\beta^m$ translates the exponents into the first $n$ positions. Consequently there is $c_n\in S_n$ and radii $a_\sigma$ such that every order point $z$ with $|\sigma(z-c_n)|\le a_\sigma$ is ordinary and $\prod_\sigma a_\sigma\gg_\beta e^{nH}n^{d-2}$. [Fixed-source full binary box, equation (5) and its completion proof](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

Choose a fixed positive integer $f$ with $f O_K\subseteq O$. In the lattice $f\mathfrak d$, take all points in the centered box of radii $a_\sigma/(tG_\sigma)$ as $B$. For every $b\in B$ and $\gamma\in\Gamma$ the product $\gamma b$ belongs to $O$. Every sum of $t$ such products fits in the guaranteed box after adding $c_n$. The covolume of this lattice is a fixed constant times $N\mathfrak d$. Any centered product of intervals and discs contains at least its volume divided by $2^d$ times the reciprocal covolume in lattice points. Indeed, average the number of lattice points in a translate of the half-sized box, fix one point in a maximizing translate and subtract it from every point found there. The resulting distinct differences all lie in the centered full box. Including zero gives the stated lower estimate even at volume below one.

## Recovering the optimization in a prime cycle

Let $x\in\mathbb F_p$ reduce $\alpha$, and set $n=\lfloor\log_2 p\rfloor$. This paragraph also applies at the original varying minimizing marks. Write $D=S_n(\alpha)-S_n(\alpha)$ and $`R=(D\setminus\{0\})/(D\setminus\{0\})`$. Suppose $(4n^2)^d\exp(2(n-1)H)<p$, true for every sufficiently large reducing prime at the fixed Salem source and eventually at the original minimizing marks. Nonzero differences in $D$ survive reduction, and each nonzero modular slope between pairs of ordinary endpoints has a unique native lift in $R$. In fact an accidental equality of two ratios would give a nonzero cross-product difference of absolute norm at most $(2n^2)^d e^{2(n-1)H}$ divisible by $p$. Equalities of differences of ordinary endpoints lift as well.

For a modular menu $\Gamma_p$ containing 1, any scalar outside the reduction of $R$ forces $M=1$ if it is nonzero. Otherwise let $\Gamma$ be the coordinatewise lift in $R$, discarding zero. Then
```math
      M(S_n(x),\Gamma_p,t)=M(S_n(\alpha),\Gamma,t)
```
for every $t\ge1$. Reduction preserves a native alphabet's cardinality because its translate by the center lies in the faithful ordinary set. Conversely for a modular alphabet choose the native lift of $c$ and lift $b$ as the difference between the native words for $c+b$ and $c$. Each step $\gamma b$ also lifts as a difference of ordinary endpoints, and the cross-product test identifies it with the product of the corresponding native scalar and letter. To lift a complete sum, follow its partial sums starting at $c$. All are ordinary because zero may be used in the unused positions. At each step the difference of the two consecutive endpoint lifts equals the known lift of $\gamma b$ by uniqueness of differences. Adding proves the required containment for every tuple, without any bound depending on $t$ or on the menu size. [Faithful minimizing marks and native height bound](counting-ordinary-sums-over-arithmetic-progressions-at-the-minimizing-multipliers.md)

## A consequence for harmonic progressions in the ordinary sums

Take $\alpha=\beta$ as in the first theorem. Let $k_n$ be the largest $k<p$ such that $c$ and all $c+b/j$ for $1\le j\le k$ are ordinary residues for some $b\ne0$. The same $c,b$ must work throughout. Put $\psi(k)=\log\mathrm{lcm}(1,\ldots,k)$. At $k=O_\beta(n)$ the rational menu has $J=d\psi(k)$, because all archimedean maxima are one and the common denominator ideal is the integer least common multiple times $O_K$. All these rational scalars reduce for large $p$. Whenever the modular pattern exists its native lifts really are $1/j$ at these indices. The equality $j(w_{c+b/j}-w_c)=w_{c+b}-w_c$ lifts since its nonzero norm would be bounded by $((j+1)n)^d e^{(n-1)H}<p$. Thus the upper bound for a nonzero letter shows $d\psi(k)\le nH+(d-2)\log n+O_\beta(1)$, and the common-center lower bound guarantees the pattern whenever $d\psi(k)\le nH+(d-2)\log n-C_\beta$ with a sufficiently large constant. By the prime number theorem $\psi(k)\sim k$. Testing the integer parts of $(H/d\pm\epsilon)n$ for small fixed $\epsilon>0$ and using monotonicity gives
```math
                      k_n/n\longrightarrow H/d.
```
This counts a pattern in the ordinary prime group with no menu of algebraic conjugates in its definition. Ordinary arithmetic progressions instead have maximal length comparable, up to fixed-source constants, to $e^{nH/d}n^{(d-2)/d}$ by taking $`\Gamma=\{1\}`$ and the largest $t$ for which there is a nonzero letter. These fixed-source constants do not give a degree-uniform lower bound on $H$ or on the full ordinary growth rate.

## Counting progression directions from a single center

Let $U_n(t)$ be the maximum, over ordinary centers $c$, of the number of directions $b$ for which $c,c+b,\ldots,c+tb$ are all ordinary. Include the zero direction. The same estimates show uniformly for integers $t\ge1$ that
```math
   U_n(t)\asymp_\beta\max\{1,e^{nH}n^{d-2}/t^d\}.
```
Indeed the common alphabet already provides this many directions at the one center $c_n$. For the opposite inequality, all steps at any one center satisfy the same embedding bounds by the progression endpoints, and the integral-lattice packing argument applies to their differences. In the prime field the repeated differences lift successively as in the transfer proof. For fixed $\theta\ge0$, the number of directions supporting progressions of $\lceil e^{\theta n}\rceil$ steps therefore has normalized logarithm tending to $\max(0,H-d\theta)$. At two polynomial step counts even the degree is measurable in the original prime group, since $\log(U_n(n)/U_n(n^2))=d\log n+O_\beta(1)$.

## Independent additions starting at zero

For $1<\beta<2^{1/4}$ the sharp estimate for positive integer progressions even holds at the prescribed center zero. More strongly, write $tB$ for the sum of $t$ independently chosen members of $B$. Then, uniformly for all positive integers $t$,
```math
 \max\{|B|:0\in B,\ tB\subseteq S_n\}
 \ \asymp_\beta\ \max\{1,\beta^n n^{d-2}/t^d\}.
```
The largest length of an ordinary arithmetic progression starting at zero is therefore comparable to $\beta^{n/d}n^{(d-2)/d}$. Also the largest $k$ for which a nonzero $b$ has $b/j\in S_n$ for every $1\le j\le k$ still satisfies $k/n\to H/d$. Both assertions transfer to the ordinary prime-field sums at the natural width.

We use the stronger fixed-source interior theorem at stride two, available under $\beta^2<\sqrt2$. In its coordinates for an interval $[a,b]$ of exponents, every order point with its positive real readings $y_+/\beta^b$ and $y_-\beta^a$ in the compact interval $[\beta^{-1},1]$, and neutral norm at most $\epsilon_\beta(b-a+1)$, has an ordinary word there when the interval is long enough. Indeed that real interval is interior to each of the two limiting real factors. The neutral limiting body contains a ball about zero, since its support function is half the average absolute projection of a full-dimensional product of circles. Multiplication by an integral power of the unit shifts the interval and rotates the neutral coordinates, preserving that ball. [Compact-subset interior theorem, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-order-points-inside-the-salem-binary-zonotope-are-represented.md)

We also use the lattice count in a specified translated box, which requires enough volume. For a fixed order lattice, a box of real intervals and complex discs with product of radii $V$ contains $\gg_\beta V$ lattice points in every translate once $V$ exceeds a sufficiently large fixed constant. Indeed scaling coordinates by the radii gives covolume $\asymp_\beta V^{-1}$ and first minimum $\gg V^{-1/d}$ by integral norm. Minkowski's second theorem bounds the last minimum, and hence the covering radius, by $O_\beta(V^{-1/d})$. When this is sufficiently small, the fundamental Voronoi cells about lattice points in the box cover a concentric box of half the side lengths. Comparing volumes gives the count. For the scaled lattice $D O$ with integer $D\ge1$, replace $V$ by $V/D^d$. [Uniform box covering by the ideal lattice](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

For the addition statement take the zero letter and all order points $z$ with
```math
 \frac{\beta^{n-1}}{3t}\le z_+\le\frac{\beta^{n-1}}{2t},\qquad
 \frac1{3t}\le z_-\le\frac1{2t},\qquad
 \|z_{\rm neutral}\|\le \epsilon n/t .
```
Take $\epsilon>0$ sufficiently small depending only on $\beta$. These ranges contain a product of intervals and complex discs of volume comparable to $\beta^n n^{d-2}/t^d$. We need only treat the case where that quantity exceeds a fixed large constant, since the zero letter always works. In this range $\log t\le nH/d+O_\beta(\log n)$. For any nonzero sum $y$ of up to $t$ letters, the real readings satisfy $0<y_-\le1/2$ and $0<y_+\le\beta^{n-1}/2$. Set $a=\lfloor-\log y_-/H\rfloor$ and $b=\lceil\log y_+/H\rceil$. Their normalized readings belong to the required compact interval and $a\ge0$, $b\le n-1$. Positivity at both real embeddings gives $y_+y_-\ge\beta^{n-1}/(9t^2)$. Hence the interval length is at least $(1-2/d)n-O_\beta(\log n)$, a positive fraction of $n$ since $d\ge4$. Its neutral norm is at most $\epsilon n$. The interior theorem places the sum in the original word. The general upper estimate already applies at center zero.

For the harmonic statement take $k=O_\beta(n)$, $D=\mathrm{lcm}(1,\ldots,k)$, and the same box with $t=1$ in the lattice $D O$. If $\beta^n n^{d-2}/D^d$ is sufficiently large there is a nonzero order point $z$ there. Each $y=z/j$ belongs to $O$ and has $y_+y_-\ge\beta^{n-1}/(9k^2)$. The same choice of exponents yields a word of allowed width, now with span at least $n-O_\beta(\log n)$. This proves the lower bound with prescribed center zero. The preceding upper bound did not depend on the center. The construction supplies ordinary words individually before reduction, so the stated prime-field lower bounds follow directly.
