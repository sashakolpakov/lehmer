# How sphere packing forces collisions before prime subset sums fill the cycle

Fix a Salem number $1<\beta<2$ of degree $d=2s+2$. At any prime $p$ admitting a root $y$ of its minimal polynomial, put $n=\lfloor\log_2p\rfloor$. Let $N_n(a)$ denote the number of distinct native sums on those $n$ sites with digits $0,\ldots,a$. Let $R$ be the first cap at which two **distinct native sums** coincide at $y$. Equivalently it is the least maximum absolute coefficient of a signed word of width $n$ which is nonzero at $\beta$ and zero at $y$. Let $a_0$ be the least integer cap for which $N_n(a_0)>p$. Define
```math
 D_s=\left(\frac{\sqrt{s}\,\Gamma(s)}{\Gamma(s+1/2)}\right)^{2s},
 \qquad c_s=\min(1,D_s\,\Delta_{2s}),\qquad q_s=c_s^{1/d},
```
where $\Delta_j$ is the supremal density of packings by equal Euclidean balls in $j$ dimensions. Along all sufficiently large reducing primes,
```math
             R\le (q_s+o_\beta(1))a_0 .                                  \tag{1}
```
Thus a strict bound $q_s<1$ forces an interval of caps where the reduction has collisions and still omits residues. At the cap $a_0$ itself, the proportion of missing residues has lower limit at least $(1-q_s)^d$.

Lehmer's degree-ten number has $2s=8$. Viazovska's bound $\Delta_8=\pi^4/384$ gives $q_4<0.893834$. At degree 26, the exact value $\Delta_{24}=\pi^{12}/12!$ gives $q_{12}<0.793907$. The bounds refer to the actual first cap that exceeds $p$ natively at the original width. For growing degrees $D_s=O(1)$ and the Kabatiansky–Levenshtein bound gives $q_s\le 2^{-0.5990\ldots+o(1)}$. Take the prime limit first at each fixed source. [Viazovska, dimension eight](https://arxiv.org/abs/1603.04246) · [Cohn, Kumar, Miller, Radchenko and Viazovska, dimension 24](https://arxiv.org/abs/1603.06518) · [Cohn and Zhao on the high-dimensional estimate](https://arxiv.org/pdf/1212.5966#page=2)

There is a single cap ratio valid in **every** Salem degree. More precisely, each fixed $\beta<2$ satisfies
```math
               \limsup_{p\to\infty} R/a_0
                  \le [\pi/(2\sqrt3)]^{1/4}=0.97586515\ldots .           \tag{4}
```
The onset in $p$ may depend on $\beta$. When $s=1$, the neutral body itself is a disk, so the inscribed-ball volume comparison has ratio one if its actual radius $1/\pi$ is used. The hexagonal packing bound gives (4). For $s=2$, the bound $\Delta_4<0.65$ and $D_2=1024/(81\pi^2)$ give a strictly smaller sixth root. For $s=3$, Blichfeldt's elementary estimate $\Delta_{2s}\le(s+1)2^{-s}$ gives an eighth root below $0.947$ using the stated gamma formula. For $s\ge4$, the gamma recurrence and Cauchy–Schwarz under the gamma integral give $\Gamma(s+1)^2\le\Gamma(s+1/2)\Gamma(s+3/2)$, hence $D_s\le(1+1/(2s))^s<\sqrt e$. The bound $[\sqrt e(s+1)2^{-s}]^{1/(2s+2)}$ decreases for $s\ge4$ and starts below $0.937$. For completeness, for unit balls Blichfeldt uses the weight $(1-|x|^2/2)_+$. Its sum over centers is at most one since $m$ centers at mutual distances at least two satisfy $m\sum|x_i|^2\ge\sum_{i<j}|x_i-x_j|^2\ge2m(m-1)$. Integration gives the stated density bound. [Henry Cohn's packing density table and references](https://cohn.mit.edu/sphere-packing/)

## A finite-width inequality for every integral unit

Let $P$ be the monic minimal polynomial of an algebraic unit $\alpha$, put $`B=\|P\|_1/2`$ and assume $n\ge d=\deg P$. In $O\otimes\mathbb R$, $O=\mathbb Z[\alpha]$, form the symmetric zonotope $Z_n=\sum_{i<n}[-1,1]\alpha^i$, with volume $V_n$ in units of the covolume of $O$. For $I=\ker(O\to\mathbb F_p)$ put $g=(p/V_n)^{1/d}$. This index-$`p`$ lattice avoids the interior of $\lambda Z_n$ up to its first nonzero vector, at gauge $\lambda$. Thus the translates of $(\lambda/2)Z_n$ by $I$ form a packing and
```math
             R\le \lambda+B+1\le
               2g\,\delta_{\rm L}(Z_n)^{1/d}+B+1,                        \tag{2}
```
where $\delta_{\rm L}$ is the supremal lattice packing density of a body. For the first inequality, represent a lattice point in $\lambda Z_n$ both by an integral power-basis polynomial and by real coefficients bounded by $\lambda$. Their difference is $P$ times a real cofactor. Round every cofactor coefficient to the nearest integer and use the resulting integral representation. Rounding adds at most $B$ to each coefficient.

The same argument gives a uniform count at every cap. The positive digit hull is a translate of $(a/2)Z_n$. The translate of $(a/2-B)Z_n$ with the same center contains only representable order points because rounding preserves the target and keeps digits in $[0,a]$. An order fundamental cell on the first $d$ powers lies in $Z_n/2$. Tiling with these cells gives
```math
 \bigl((a-2B-1)_+/2\bigr)^d V_n\ \le N_n(a)\le
                   ((a+1)/2)^d V_n .
```
Consequently $a_0=2g+O(B+1)$, with absolute error constant. Both inequalities apply to each reducing prime. [Earlier integral rounding and volume estimates](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-infimum-from-one-binary-list-in-a-prime-field.md)

## Slicing the packing in the neutral coordinates

Center the width-$`n`$ word by multiplying by $\beta^{-\lfloor n/2\rfloor}$. In the two real coordinates divide by their respective endpoint powers of $\beta$, and in the $2s$ remaining real coordinates divide by $n$. For fixed $\beta$, the positive digit hull converges to $I_0^2\times Z$, where $I_0=[0,\beta/(\beta-1)]$ and $Z\subset\mathbb R^{2s}$ is centered. The symmetric zonotope differs from twice this hull only by translation. The support function of $Z$ on $\mathbb C^s$ is $\pi^{-1}\mathbb E|\sum_i\bar w_i U_i|$, with independent uniform unit phases. It contains the ball of radius $r=1/(2\sqrt\pi)$. Its spherical mean support is $`r\sqrt{s}\,\Gamma(s)/\Gamma(s+1/2)`$. Urysohn's inequality gives $\mathrm{vol}(Z)/\mathrm{vol}(r\mathbb B^{2s})\le D_s$. The two real coordinates contribute interval lengths which cancel in this volume ratio. In particular $V_n\asymp_\beta\beta^n n^{2s}$, so $g\to\infty$ at the original width for $\beta<2$. [Limiting hull and mean support](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-volume-constant-and-missing-binary-words-at-a-salem-number.md)

The density of a packing of a product of a rectangle and a ball by translations is at most $\Delta_{2s}$. Slice at the real coordinates. Away from rectangle boundaries the neutral balls in each slice have disjoint interiors. For uniformity, the volume fraction of any ball packing in a cube of side $L$ is at most $\Delta_{2s}(1+O_s(r/L))^{2s}$ for fixed radius $r$ and $L$ large: periodize the finitely many balls meeting the cube inside a larger cube with a margin of two radii on each face. Integrate the uniform estimate over the rectangle-coordinate slices. Now inscribe the product using the ball $r\mathbb B^{2s}$ in $I_0^2\times Z$. A shrunken copy of the inscribed product lies in each sufficiently large normalized hull, by convex convergence and interior. Passing to the limit in the ratio of the two volumes gives $\limsup_n\delta_{\rm L}(Z_n)\le c_s$. Formulae (1) and (2) follow with their stated order of limits.

## Missing residues at the native volume threshold

A relation at cap $R$ gives two cap-$`R`$ native endpoints $u,v$ with $u-v\ne0$ and identical reduction. For every cap-$`a-R`$ endpoint $w$, connect $v+w$ to $u+w$ in the native cap-$`a`$ set. These $N_n(a-R)$ edges form disjoint paths. Each vertex has at most one predecessor and one successor, and translation by $u-v$ has infinite order. Reduction is constant along each path. Hence for $a\ge R$,
```math
       |S_{n,a}(y)|\le N_n(a)-N_n(a-R).
```
At $a=a_0$ the volume bounds give $N_n(a_0)=(1+o_\beta(1))p$. If $q_s<1$, those same bounds and (1) give $N_n(a_0-R)\ge ((1-q_s)^d-o_\beta(1))p$. More generally, at $a=\lfloor za_0\rfloor$ with $q_s<z\le1$, one has
```math
        \limsup_{p\to\infty}\frac{|S_{n,a}(y)|}{p}
                       \le z^d-(z-q_s)^d .
```
All bounds hold independently of the choice of reducing root.

For a small finite check, the degree-ten Lehmer polynomial $P(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ has root $655$ modulo $1033$. The original width is ten, so each of the $1024$ binary words is distinct natively. Enumerating residues gives $615$ distinct values and $418$ holes. The signed word $1-X^3+X^4+X^5$ vanishes at that prime root. In this example $R=1$ and $a_0=2$. The cap-two native count is $3^{10}$ and cap two covers the prime; the limiting assertion at $a_0$ requires sufficiently large primes.

## Holding the digits binary and increasing the width

There is a separate packing consequence for ordinary bits. Let $w=w(p)$ be the last width at which reduction is injective on distinct native binary endpoints and put $K_w=N_w(1)$. A last width exists, since the native supports are unbounded and reduction maps to $p$ residues. It tends to infinity because any fixed width has finitely many nonzero native differences. Let an integer $k\ge2$ satisfy $\beta^k<\sqrt2$, and write $v=1-1/(2k)$. Then
```math
       \limsup_{p\to\infty} K_w/p
                         \ \le\ \min(1,D_s\Delta_{2s}/v^{2s}).           \tag{3}
```
Here the collision takes place at width $w+1$. The signed differences of binary words allow two independent binary layers, which is the origin of $2k$.

For clarity, in centered coordinates write the signed digit at each site as the sum of two bits minus one. Normalize the two real readings and the neutral readings as above. The signed convex hull converges to $[-|I_0|,|I_0|]^2\times 2Z$. Every scaled order point in a fixed compact subset of
```math
              (-|I_0|,|I_0|)^2\times\mathrm{int}(2vZ)
```
is represented by a signed word for all sufficiently large widths. Here is the adjustment to the ordinary interior-coverage proof. Reserve **one** of the two binary layers on the stride $k$ for the final exact correction, leaving all other copies free. On the centered stride the ordinary interior box theorem at $\gamma=\beta^k<\sqrt2$ permits two real errors bounded by fixed positive multiples of their exponential scales about prescribed centers and a neutral error of order $w$. Use it on a centered subwindow of this stride with the last $J$ positions at either end excluded. A bounded number of further free bits meet all residue classes of $O/\mathbb Z[\beta^k]$, as in the linked proof. The shift subtracting one at every site is itself in $O$. Work first with the two nonnegative binary layers and then translate.

At each real end the limiting nonnegative target interval is $2I_0$. The total idealized free sum omits at most $|I_0|\beta^{-J+O(1)}$, and the reserved center on this scale is also $O_\beta(\beta^{-J+O(1)})$. Choose $J$ for the desired compact interior. Every site at the high end keeps at least one free bit. Its subsequent infinite geometric tail is larger than its last available copy because $\beta<2$. Thus the idealized end subsums fill the entire interval up to the free total. Fix sufficiently many leading free bits at both ends to put the two real residuals inside the reserved box, uniformly over all later choices. Opposite-end contributions tend to zero and the remaining real tails are geometric. After removing these end and residue-correction sites, the normalized continuous neutral zonotope of the free layers tends to $(2-1/k)Z$ by equidistribution on each stride. Rounding an extreme point of the fiber introduces a bounded error there. Correct the finite order coset with the saved bits and then represent the remaining order element in the reserved stride box. This proves the asserted signed interior coverage. [Stride box, cosets, end subsums and integral completion](../../solved-conjectures/research/lehmer-mahler-measure/how-many-order-points-inside-the-salem-binary-zonotope-are-represented.md)

Use the scaled evaluation-ideal lattice at width $w$. It contains no nonzero signed endpoint, by injectivity of the binary sums. The interior coverage just proved excludes this lattice from any fixed compact interior rectangle times a ball of radius arbitrarily close to $2vr$. Thus one half of this centrally symmetric product packs by that lattice. Its real rectangle tends to a translate of $I_0^2$ and its neutral ball has radius tending to $vr$. The full binary hull bounds $K_w$ from above by its lattice-point count, asymptotic to its volume in units of the scaled order covolume. The fundamental cells shrink to zero under this centering and scaling. Comparing volumes and slicing as above proves (3).

Along any hypothetical sequence of Salem numbers tending to one, the degree tends to infinity, and $k$ can be chosen tending to infinity. Formula (3) gives a first collision when the preceding binary support occupies at most $2^{-(0.5990\ldots-o(1))d}$ of the cycle, taking the prime limit first at each source. The ratio between a first-collision width and the original $\lfloor\log_2p\rfloor$ need not be bounded uniformly in that sequence. This binary collision bound therefore leaves open the required lower bound for the ordinary support at the original width.

A width formulation compares the last injective window to the full native hull volume. Let $C_\beta$ be the leading constant for its order-lattice count, which is $C_\beta\beta^w w^{2s}(1+o_\beta(1))$, and solve $C_\beta\beta^{t_0}t_0^{2s}=p$ for the positive real $t_0=t_0(p)$. The proof of (3) bounds this full-hull count at $w$ by $p(D_s\Delta_{2s}/v^{2s}+o_\beta(1))$. Also $w/t_0\to1$. The upper side follows from that hull count, while the lower side follows because every nonzero binary difference at width $j$ has norm $O_\beta(\beta^j j^{2s})$ and hence cannot vanish when this bound is below $p$. Consequently
```math
  \liminf_{p\to\infty}(t_0-w)\ln\beta
             \ge \ln\frac{v^{2s}}{D_s\Delta_{2s}}.
```
For a hypothetical sequence tending to one this forces the first collision at least $(0.5990\ldots\ln2-o(1))d/\ln\beta$ sites before the full-hull volume threshold, in the iterated limits. This correction concerns widths of leading order $\ln p/\ln\beta$.

The signed cap threshold $\rho(p)$ in the digit-cap theorem is $\lceil a_0/2\rceil$, since signed cap $r$ is a translate of ordinary cap $2r$. When its moving-degree hypotheses hold, that theorem gives $R/a_0\ge1/2-o(1)$. The geometric upper coefficient $2^{-0.5990\ldots+o(1)}$ is about $0.6602$, leaving room between the two thresholds even before addressing their different orders of limits. Thus the proved early collision supplies no contradiction to the small binary support assumption. [Digit-cap lower bound and its growing-degree hypotheses](what-all-digit-caps-must-gain-at-an-original-width-with-small-binary-support.md)

For other reciprocal signatures the limiting body changes. At every fixed unit of measure strictly between one and two there is still a source-dependent strict loss before the cap threshold. [Limiting products and the arithmetic obstruction to tiling](why-a-small-fixed-unit-cannot-tile-the-prime-cycle-with-its-last-injective-digit-box.md)
