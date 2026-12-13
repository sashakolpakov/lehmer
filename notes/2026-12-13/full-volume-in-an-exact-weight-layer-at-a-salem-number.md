# Full volume in an exact weight layer at a Salem number

Let $1<q<\sqrt2$ be a fixed Salem number, let $d$ be its degree, and put $u=d-2$. Write $S_{n,k}$ for the values of binary words of length $n$ and weight $k$, starting at power zero. Let $\rho_q$ be the mean weight per position for the full branches of the greedy expansion, defined in (3) of the [exact weight note](ordinary-subset-sums-with-an-exact-number-of-ones-in-every-block.md#computing-a-sufficient-density-from-the-base). For every fixed $\rho_q<\theta<1-\rho_q$, at every prime $p$ and every reducing root $x$,

```math
 |S_{n,\lfloor\theta n\rfloor}(q)|\asymp_{q,\theta} q^n n^u,
 \qquad
 |S_{n,\lfloor\theta n\rfloor}(x)|
             \asymp_{q,\theta}\min(p,q^n n^u).                       \tag{1}
```

At $\theta=\rho_q$ or $1-\rho_q$ the native lower bound is $\gg_q q^n n^{u/2}$, when $\rho_q<1/2$. The constants in (1) are uniform on compact subintervals of the stated open range. Thus for Lehmer's number $\tau$ the six-percent layer has size $\asymp_\tau\tau^n n^8$. For $q=\tau^2$ the same conclusion holds at fifteen percent, with $(\tau^2)^n n^8$. These statements retain the full polynomial factor seen with unrestricted weights. The two density computations, $\rho_\tau=0.05646418\ldots$ and $\rho_{\tau^2}=0.14908377\ldots$, use the exact periodic expansions in the linked note.

## A second high-sign change

Write $s=u/2$ and let $z=(z_1,\ldots,z_s)$ be one of each pair of circular conjugates of $q$. Their angles are rationally independent together with one. In fact an automorphism taking $z_i$ to $q$ takes its reciprocal to the unique contracting root. Applying this to any multiplicative relation among the selected conjugates up to torsion forces the exponent of $z_i$ to vanish. We use the two real paths from the [unrestricted Salem construction](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md#two-real-paths-force-a-decrease), adding the signed digit sum as one real coordinate.

Put $r=q^2$. Choose a positive odd $M$ with $(2-r)A\ge1$ for $A=q^M$. At step $i$ the signs $`b_i,a_i\in\{-1,1\}`$ use positions $2i,2i+M$. In descending order the real update is $y'=ry+b_i+Aa_i$. Given $|y|\le A$, either low sign $b_i$ admits a high sign $a_i$ keeping $|y'|\le A$.

There is $k$ depending only on $q,M$ such that the following holds over any $k+1$ steps. Try both choices of the first low sign and keep all subsequent low signs the same on the two paths. For any prescribed sequence of high signs, at least one real-admissible path differs from that sequence in at least two places, for any choice of admissible continuations on both paths from a common initial state. Indeed, if both paths had at most one deviation, subtraction of their final real states, followed by division by $2r^k$, would give

```math
      \left|1-A\sum_{j\in J}\epsilon_j r^{-j}\right|\le A r^{-k},
        \qquad J\subseteq\{0,\ldots,k\},\quad |J|\le2,\quad
        \epsilon_j\in\{-1,1\}.                                      \tag{2}
```

The sums using at most two distinct nonnegative indices form a compact set, since terms escaping to infinity tend to zero. It contains no $A^{-1}$. A one-term equality is excluded by odd $M$. A two-term equality gives a signed trinomial in distinct powers of $q$ with all coefficients of modulus one. Moving signs to opposite sides gives one positive power equal to the sum of two others, with arbitrary integer exponents. Its exponent must exceed both others at $q>1$ and be smaller than both at its conjugate $q^{-1}$. Thus the distance from $A^{-1}$ to this compact set is positive. Take $k$ large enough to exclude (2).

## Uniform control of the weight and all circular coordinates

For a unit direction $w=(w_0,w_1,\ldots,w_s)\in\mathbb R\times\mathbb C^s$ let

```math
       f_w(t)=w_0+\mathop{\mathrm{Re}}\sum_{j=1}^s\overline{w_j}t_j,
       \qquad P_w(t)=|f_w(t)|,\qquad t\in\mathbb T^s .
```

Put $`V=\{M-2j:0\le j\le k\}`$. For each $w$ there is an open patch on which $P_w(t)>0$ and $P_w(t)<\tfrac32\min_{v\in V}P_w(z^v t)$. For a constant $P_w$ this is immediate since it is a nonzero constant. Otherwise fix a nonzero circular coefficient and condition on the other phases. The arcsine distribution of a cosine gives $\Pr(P_w\le h)\le C_w\sqrt h$ for $0<h<1$, uniformly in the conditioned shift. This follows, for example, by integrating its density $(\pi\sqrt{1-t^2})^{-1}$ on an interval of length $O_w(h)$. If the strict patch did not exist, from any point with positive $P_w$ one could successively shift by indices in $V$ to reduce $P_w$ by a factor of at least $3/2$ each time. Start off the countable union of the translates of its zero set. After $l$ steps one of $O_V(l+1)$ translates would have value at most $`\|P_w\|_\infty(2/3)^l`$. The union bound and the sublevel estimate make their total Haar probability tend to zero, contradicting this property on a set of measure one.

By continuity and compactness of the direction sphere, choose a finite cover of directions with one open patch per member, and a uniform $\delta>0$ such that throughout each corresponding patch

```math
           4\min_{v\in V}P_w(z^v t)-2P_w(t)>2\delta .
```

The rotation by $z^{-2}$ enters each of the finitely many patches in at most $B$ successive positions, uniformly in the initial phase, by minimality and compactness.

For details of the steering, represent the extra weight coordinate by $1$ at every site. At the end of a block of $L$ paired steps the successive low and high contributions to the projection on $w$ are $b f_w(t)+a f_w(z^M t)$, for phases $t=z^{2(L-1)},\ldots,1$. Normally choose $b$ opposite to the sign of $f_w(t)$, fixing either choice at zero. Any chosen real-admissible $a$ then gives an upper bound $g_w(t)=P_w(z^M t)-P_w(t)$ for that contribution. The torus integral of $g_w$ is zero. Unique ergodicity, or trigonometric approximation, gives uniform convergence of block averages to zero in both the initial phase and the unit direction (the family is equicontinuous).

Divide a block into cells of $B+k$ steps. Within the first $B$ of each cell take an occurrence of its patch for $w$. Follow the normal lows until that occurrence. Try both low signs there and on the next $k$ steps keep the normal lows on both paths. At each of these $k+1$ places prescribe the high sign maximizing $a f_w(z^M t)$, uniquely determined on the patch and its designated shifts; choose real-admissible paths as above. Keep a path deviating in at least two high signs. Each deviation gains twice the associated $P_w$ from its upper bound and the exceptional low sign costs at most $2P_w(t)$ at the original patch point. This improves the total bound by at least $2\delta$ per cell. All remaining choices can follow the normal lows. Choose $L$ a sufficiently large multiple of $B+k$ so the ordinary sum of $g_w$ is smaller in absolute value than $L\delta/(B+k)$. The final directional gain is at least $a_0L$ for $a_0=\delta/(B+k)>0$.

For clarity, in the augmented space $\mathbb R\times\mathbb C^s$ the step rotation $R$ is the identity on the signed weight and multiplication by $z^2$ elsewhere. The displacement over $L$ steps from the rotated starting vector $R^L Z$ has norm at most $K=2L\sqrt{s+1}$. Taking $w$ in the direction of $R^LZ$ gives

```math
             \|Z_{\rm new}\|^2\le\|Z\|^2-2a_0L\|Z\|+K^2 .
```

Thus above a fixed radius the norm falls by at least $a_0L/2$ per block. Once inside that radius enlarged by $K$ the block-boundary states remain there. For $N$ pairs divisible by $L$, initialize the real state at $-r^{-N}$ times the real target and the augmented compact state at $-R^{-N}$ times the compact-and-weight target. All targets of real absolute value at most $Ar^N$ and augmented norm at most $a_0 N/4$ are attained with uniformly bounded final errors. Converting signs to bits on the $2N$ distinct sites translates and halves these charts. Their weight center is $N$ and their circular center stays bounded by summing the fixed geometric series. The real interval has length comparable to $q^{2N}$, and one may vary the weight in a fixed small multiple of $N$ around its center while retaining a circular ball of radius comparable to $N$.

Given the desired width $n$, reserve a fixed number $D$ of final positions and take the largest $N$ divisible by $L$ with $2N+M\le n-D$. Leave all unoccupied paired-region positions zero. Target weight $k-\lfloor D/2\rfloor$ within the chart, where $D$ exceeds twice its absolute weight error plus four. Then every constructed word has a weight between $k-D$ and $k$. For $|k-n/2|\le\eta_q n$ with $\eta_q>0$ sufficiently small this construction works at all sufficiently large $n$: the lost and unused positions are bounded in terms of $q$. Covering the product of the real interval and circular ball by bounded-error cells supplies $\gg_q q^n n^u$ distinct endpoints before padding. There are at most $D+1$ realized weights, so fix one realized weight carrying at least that proportion of endpoints and pad identically on the $D$ reserved sites to reach $k$. This proves (1) natively throughout a neighborhood of one half.

## Extending the density interval

Consider $\rho_q<\theta<1/2$. Choose $l$ to be a nearest integer to $n(\theta-\rho_q)/(1/2-\rho_q)$ and put $h=n-l$. On the high $h$ sites use full greedy renewal words. For every small fixed $\epsilon>0$ at least $c_q q^h$ different words have weight in $[\rho_q h-\epsilon h,\rho_q h+\epsilon h]$ for large $h$, as follows from the renewal law in the [exact weight note](ordinary-subset-sums-with-an-exact-number-of-ones-in-every-block.md#computing-a-sufficient-density-from-the-base). Distinct full words have real values at distance at least one because their unit-interval cylinders are disjoint intervals of the same length $q^{-h}$. Choose $\epsilon$ small enough that for each such high word of weight $j$, the required low weight $\lfloor\theta n\rfloor-j$ lies in $l/2\pm\eta_q l$. There are $\gg_q q^l l^u$ low endpoints at that exact weight. Since the high values have spacing at least $q^l$ after placement, and low sums lie in $[0,q^l/(q-1)]$, each total endpoint involves at most $1+\lceil1/(q-1)\rceil$ high values. Within one high word distinct low endpoints stay distinct. As $l\asymp_{q,\theta}n$ this proves the full lower bound. Complementation proves the assertion above half. Near half the previously obtained neighborhood applies directly.

At the endpoint set $l=\lfloor\sqrt n\rfloor$. The central limit theorem for the reward on full length-$`h`$ words has positive asymptotic variance, as proved in the cited note. The desired high-weight interval has center $\rho_q h-(1/2-\rho_q)l+O(1)$ and half-width $\eta_q l/2$. It therefore retains a fixed positive fraction of full words. The identical count gives the claimed $n^{u/2}$ factor.

The ordinary conjugate box gives the matching upper bound in (1). Two distinct native values with equal reduction have difference of absolute norm divisible by $p$. Their contracting difference is bounded and the product of the circular moduli of their difference, counted with multiplicities, is $O_q(n^u)$. Their real values are therefore separated by $\gg_q p/n^u$, and all lie in an interval of length $O_q(q^n)$. Dividing by the resulting fiber bound $1+O_q(q^n n^u/p)$ proves (1) at every reduction.

## A quadratic direction in the original power list

Let $\beta$ be a fixed Salem number with $\beta^2<\sqrt2$, let $H=\ln\beta$ and take $\rho_{\beta^2}<\theta<1-\rho_{\beta^2}$. Choose a fixed nonzero squarefree integer $D$ with $\sqrt D\notin\mathbb Q(\beta)$. At each sufficiently large reducing prime $p$ where $D$ has a square root $s$, let $T$ be the first width with $a=s b\ne0$ in the field, in which $a,b$ are differences of two exact-$`\theta`$ words on the even and odd sites, respectively. Each lane uses $\lfloor\theta m\rfloor$ ones when it has $m$ available sites. Then

```math
                 T=\frac{\ln p-2(d-2)\ln\ln p}{2H}
                            +O_{\beta,\theta,D}(1).                   \tag{3}
```

Indeed $\beta^2$ still has degree $d$ as the unique expanding conjugate precludes opposite conjugates. At an even width $N$, (1) gives each lane $\gg_{\beta,\theta}\min(p,e^{NH}N^u)$ values. The odd lane has an additional factor $x$ in each value which preserves its size. When the product exceeds $p$, the map $(v,w)\mapsto v-s w$ on the two layer sets has a collision. Both resulting differences are nonzero. This gives the upper bound of (3). For the lower bound, the algebraic integer $A(\beta)^2-D B(\beta)^2$ from the two differences has nonzero norm divisible by $p$, since $\sqrt D\notin\mathbb Q(\beta)$ and the reductions are nonzero. Its expanding modulus is $O_\beta((1+|D|)\beta^{2N})$, contracting modulus $O_\beta(1+|D|)$ and circular moduli $O((1+|D|)N^2)$. Hence

```math
       p\le C_\beta(1+|D|)^d e^{2NH}N^{2u}.                          \tag{4}
```

Equations (1) and (4) give (3), including the lower bound at odd widths. For $\tau$, exact fifteen-percent words on both parities suffice, and the coefficient in the numerator is $2u=16$. For $D=-1$ its hypothesis on the field holds since $\mathbb Q(\beta)$ has a real embedding. The split primes in (3) are then precisely the reducing primes congruent to one modulo four, apart from two.

One can choose a direction by a universal rule at *every* prime. Take any fixed function $f(p)\to\infty$ with $\ln f(p)=o(\ln\ln p)$. Starting at $\lceil f(p)\rceil$, pick one prime in each of three successive disjoint doubled intervals (Bertrand's postulate). Multiply the first two in that order with equal Legendre symbols modulo $p$, and take either square root of their product $D_p$ modulo $p$. The squarefree $D_p$ tend to infinity, so $\sqrt{D_p}\notin\mathbb Q(\beta)$ eventually as a fixed number field has only finitely many quadratic subfields. The upper bound in (3) is uniform in the slope. By (4) its lower bound loses only $O_\beta(1+\ln f(p))$. Hence the coefficient of $\ln\ln p$ in (3) is the same along every reducing prime for this choice of varying direction. The source-dependent estimates leave open the bound uniform over all high-order multipliers that would give Lehmer's conjecture.

## Covering every allowed residue at exact middle weight

There is $e_q>0$ such that the following stronger assertion holds for each fixed $|\theta-1/2|<e_q$. Let $O=\mathbb Z[q]$ and let $\mathfrak a$ be any finite-index ideal of index $P$. At width $n$ put $k=\lfloor\theta n\rfloor$. Every word of weight $k$ belongs to $k+(q-1)O$ since $q^j\equiv1\pmod{(q-1)O}$. The first width representing **every** residue of $k+(q-1)O$ modulo $\mathfrak a$ satisfies, as $P\to\infty$,

```math
             n=\frac{\ln P-(d-2)\ln\ln P}{\ln q}+O_q(1).             \tag{5}
```

The constants can be taken uniform after shrinking $e_q$. At every sufficiently large reducing prime the allowed set is the entire prime field. Indeed $q-1$ is invertible modulo its reduction ideal whenever $x\ne1$, and a prime with $x=1$ divides the fixed nonzero norm of $q-1$.

Here are the details of the augmented lattice completion. In the space of the two real embeddings, the $u$ circular coordinates, and one real weight coordinate, the lattice generated by $g_j=(q^j,1)$ at integer exponents is

```math
       \Lambda=\{(a,h)\in O\times\mathbb Z:a-h\in(q-1)O\}.
```

For the reverse inclusion, $g_{j+1}-g_j=((q-1)q^j,0)$ and $g_0=(1,1)$. Its rank is $d+1$ since $q-1\ne0$. Denote by $A_I$ the augmented binary sums over the sites in an interval $I$. Shifting every site by $j$ acts as $(a,h)\mapsto(q^j a,h)$.

First the real accuracy of the positive-wing chart just proved can be made arbitrarily fine. For each fixed $\delta>0$, for all large wing lengths $h$ it approximates every expanding, circular and weight target of the form

```math
 |y-Cq^h|\le bq^h,\qquad
            \|(v,t-h/2)\|\le c_\delta h                                 \tag{6}
```

to errors $\delta$ in the expanding and $K_\delta$ in the augmented circular-and-weight coordinates, with constants $C,b>0$ independent of $\delta$. The contracting coordinates are bounded. To verify the refinement, use the real bottom mesh from the [unrestricted full window proof](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#a-real-mesh-inside-the-native-covering). There one takes $M$ odd and as large as needed, followed by the block length $L$. End the highest sign at $h-1$ by shifting all pairs up by $s=h+1-M-2N$ with $0\le s<2L$. Delete the low signs below $M+s$. The real residual is at most $q^{M+s}(1+q/(q^2-1))$. The factor in parentheses is strictly smaller than $1/(q-1)$ for $q<\sqrt2$. The signed mesh on the bottom $M+s$ sites reduces this residual below any fixed positive accuracy, taking $M$ large first as in the cited proof. Only $O_{q,\delta}(1)$ sites have changed or were unused in this construction, so the augmented error remains bounded and the unsigned weight center is $h/2+O_{q,\delta}(1)$. The unscaled circular center also stays bounded. The expanding center after conversion is $C(1+q^{-M})q^h+O_{q,\delta}(1)$ for $C=q/[2(q^2-1)]$, and its available radius is $q^{h+1}/2$. This gives (6) after shrinking the constant radii. The negative wing exchanges the two real places and preserves the norm on the augmented circular coordinates.

Let $G$ be the set of augmented values admitting a signed representation outside each prescribed finite interval of integer sites. It is an additive subgroup by using successively disjoint supports. It is invariant under both shifts. We claim $G=\Lambda$. For fixed cutoff $I$ use the two wings $A=A_{[I+1,m]}$ and $B=A_{[-m,-I-1]}$. By (1) at the $\asymp m$ individual weights near the middle, each has size $\gg_q q^{m-I}(m-I)^{u+1}$ for $m$ large depending on $I$. The differences common to the wings are $O_q(q^{-I})$ at each real place, $O_q(m)$ at the circular places and $O(m)$ in weight. The integral norm packing bound on the order component and direct counting on the weight component give total multiplicity at most

```math
                        C_q(m+1)(1+q^{-2I}m^u).
```

For completeness, the order-component packing bound in a product of real intervals and complex discs with product of radii $V$ (complex radii counted twice) is $O_q(1+V)$. Scaling by those radii puts the points in a fixed bounded set with pairwise spacing $\gg_q V^{-1/d}$ by the nonzero norm inequality. In particular $|A+B|\gg_q q^{2m}m^{u+1}$ for $m$ sufficiently large at each fixed $I$, with a lower constant independent of $I$. The centered bounding box has comparable volume, and every side tends to infinity. Partition into ordinary cubes of a fixed large side $T$. Some cube has at least $c_q T^{d+1}$ points, uniformly in $I$. A proper affine hyperplane has at most $O_q(T^d)$ lattice points there by Euclidean separation in that hyperplane. Fix $T$ large enough to find $d+2$ affinely independent points in that cube. Their differences from the first point are bounded independent of $I$. One tuple of $d+1$ linearly independent differences recurs along unbounded cutoffs since the lattice is discrete. Thus $G$ has full rank. In $\Lambda/G$ the shift is an automorphism of a finite abelian group and has finite period. The generating $g_j$ may therefore be repeated at arbitrarily distant positive sites to represent any desired class using binary coefficients, beyond any cutoff. The remaining error belongs to $G$ and has a signed representation on further disjoint sites. This gives $G=\Lambda$.

The following gives exact coverage of a whole lattice box. Write $r,r'$ for the two real coordinates, $v$ for the circular coordinates and $t$ for the weight. For all sufficiently large $m$, every point of $\Lambda$ inside

```math
 |r-Cq^{m+1}|,\ |r'-Cq^{m+1}|\le b' q^{m+1},
 \qquad \|(v,t-(2m+1)/2)\|\le c' m                                    \tag{7}
```

is represented on $[-m,m]$, for some fixed $b',c'>0$. We give the density and completion counts since the weight coordinate has trivial shift and can impose a genuine congruence.

Reserve a background bit on every site so that each $g\in\Lambda$ can be added by finite flips outside every cutoff, choosing disjoint signed representations for repeated enumerations of all $g$. Let $D_j$ be the $\Lambda$-points of the box in (7) at half-width $j$, using smaller constants $b_0,c_0$ strictly inside the chart (6) for $\delta=1$. They number $\asymp_q q^{2j}j^{u+1}$ and fixed translates change $o(|D_j|)$ points, by comparison with a fixed fundamental cell. For fixed $I$, freeze the sites in $[-I,I]$ at the background. In a cube of fixed large radius $T$ about any point of $D_j$, at least $c_q T^{d+1}$ distinct augmented values are attained by these frozen words once $T$ is sufficiently large depending on $I$ and then $j$ sufficiently large depending on both. Indeed aim independently in each wing at its large real target in a window of width comparable to $T$ and at half the residual augmented circular-and-weight target in a ball of radius comparable to $T$, subtracting the frozen word and centering each wing's weight at $(j-I)/2$. The fixed background costs $O_I(1)$ in the augmented targets. The two windows lie inside (6) as $j\to\infty$ by choosing $b_0,c_0$ sufficiently small. The expanding errors are $O_q(q^I)$, the augmented errors $O_q(1)$ and the opposite real coordinates $O_q(q^{-I})$. Volume comparison gives $\gg_q q^{-I} T^{u+2}$ augmented choices per wing. Take fixed small relative radii inside the original cube. Common differences now have augmented size $O_q(T)$, so each sum occurs at most $C_q(T+1)(1+q^{-2I} T^u)$ times. This proves the local density with a constant independent of $I$.

Here is how full density follows. At a uniformly sampled basepoint of $D_j$, mark all translates in $\Lambda$ admitting a word frozen at each level $I$. Along every subsequence a further subsequence gives a joint distributional limit for these countably many indicators by compactness. The law is translation invariant since $D_j$ is asymptotically invariant. Let $U_I$ be membership at zero for the $I$-frozen layer. Integrating the local lower bound on a sufficiently large fixed cube at level $I$ against any invariant event $F$ gives $\Pr(F\cap U_I)\ge c\Pr(F)$, uniformly in $I$, by stationarity. The intersection $U_\infty$ of these decreasing events is invariant up to null sets. In fact, to move by any fixed $g$ at level $I$, start at a deeper frozen level containing all sites of a background flip by $g$ outside $[-I,I]$; the same holds at every translate and for $-g$. These indicator inequalities persist in the limit. Take $F$ to be the complement of $U_\infty$ and let $I\to\infty$ to deduce $\Pr(U_\infty)=1$. Thus all but $o(|D_j|)$ points of $D_j$ have a word on $[-j,j]$.

For exact completion in (7), take $\delta$ sufficiently small relative to $b_0$, then fix $j$ large and $m$ sufficiently large depending on $j$. The two outer wings on $[j+1,m]$ and its negative each aim at the respective real target minus the center of $D_j$, with tolerance $b_0 q^{j+1}/4$ in the expanding place of that wing. The shifted real accuracy $\delta q^{j+1}$ is absorbed in this tolerance. The uncontrolled opposite real coordinate is $O_q(q^{-j})$. In the first wing range the augmented circular-and-weight target over a ball of radius $c_{\delta}(m-j)/8$ about its center. In the second wing range it over a ball of radius $c_0 j/4$ about the residual that leaves the center of $D_j$ in weight and zero in the circular coordinates. The centers of the two wings and the middle interval add up to $(2m+1)/2$ in weight. Taking $b',c'$ small ensures the indicated windows lie inside the corresponding charts. The bounded augmented errors are absorbed for large $j$. By volume comparison at least $c_q m^{u+1}j^{u+1}$ ordered pairs leave residuals in $D_j$. Each residual occurs at most $C_q(m+1)(1+q^{-2j}m^u)$ times by the same common-difference packing. For fixed $j$ and sufficiently large $m$ at least a fixed positive proportion of $D_j$ is reached, uniformly in $j$ and the target. Choose $j$ so that the missing middle words form a smaller proportion. A middle word and the two disjoint wings then give the target in (7).

Finally fix $k$ in a sufficiently small central interval $|k-(2m+1)/2|<e_q(2m+1)$. A section of (7) at weight $k$ contains, in the order component, a product box of radii product $V\asymp_q q^{2m}m^u$. Each allowed residue modulo $\mathfrak a$ has an order representative in $k+(q-1)O$ by definition. All representatives there for that residue form a translate of the ideal $J=\mathfrak a\cap(q-1)O$, of index at most $`P\,|N(q-1)|`$ in $O$. Rescale the product box to fixed radii. If $P'=[O:J]$, then the scaled lattice has covolume $C_q P'/V$ and shortest nonzero length $\gg_q(P'/V)^{1/d}$ since $P'$ divides the norm of each nonzero member. Minkowski's second theorem bounds its covering radius by $C'_q(P'/V)^{1/d}$. The translated box hence contains a representative whenever $V\ge C''_q P$. Equation (7) provides the word. Multiplying by $q^m$ converts it to ordinary nonnegative sites and permutes the allowed residue set, since $q$ is a unit congruent to one modulo $(q-1)O$. Taking the least odd width meeting the volume condition gives the upper bound of (5). In either parity the allowed residue set has size at least $P/|N(q-1)|$, since the image of $(q-1)O$ in the residue ring has at most this fixed index. Comparing with the ordinary upper bound $O_q(q^n n^u)$ proves the converse.

## A determinant condition without a Salem assumption

Let $\alpha$ be any fixed nontorsion algebraic unit. Put $H=\ln M(\alpha)$, let $u$ count its circular conjugates, and let $r_+,r_-$ count the conjugates strictly outside and strictly inside the unit circle, with multiplicity. If

```math
                   3H\min(r_+,r_-)\le\ln2 ,
```

there is $e_\alpha>0$ such that uniformly for $|k-n/2|\le e_\alpha n$, one has

```math
 |S_{n,k}(\alpha)|\asymp_\alpha e^{nH}n^u,\qquad
 |S_{n,k}(x)|\asymp_\alpha\min(p,e^{nH}n^u)                          \tag{8}
```

at all reducing primes and roots. This includes units with no circular conjugates. Word reversal preserves the weight and exchanges the two counts $r_+,r_-$ after inversion, so assume the hypothesis for $r_+$.

When cubing preserves the degree, use the [three-lane proof for several expanding places](../2026-12-12/binary-volume-with-several-expanding-and-neutral-conjugates.md#steering-the-unit-circle-coordinates). The determinant interior test there applies with stride three. In its free-lane and reserved-lane neutral zonotopes replace every circular column $U^j e$ by $(U^j e,1)$. The additional coordinate records the signed digit sum. The sum of the three limiting zonotopes again has interior in the whole augmented space. A functional annihilating their sum vanishes on all $(U^j e,1)$ by continuity and the Haar integral for their support functions. These vectors span by Vandermonde independence at the distinct circular conjugates and the additional number $1$, which is distinct from every conjugate of this nontorsion unit. When $u=0$ the augmented columns simply span one real dimension. The blockwise comparison in the cited proof is unchanged: over three blocks each lane occurs twice in the free limit and once in the reserved limit, and the rotation acts trivially on the new coordinate. Extreme-point rounding uses at most $u+1$ fractional positions. The same proof thus gives an expanding chart of projected volume $\gg_\alpha e^{nH}$ and a ball of radius $c_\alpha n$ in the augmented space with bounded final errors. Here a bounded width adjustment is allowed to fit periods and outer offsets.

After converting signs to ordinary bits, prescribe half the unused bits outside the steering mask to be one, rounding down. This puts the center in weight at half the width up to $O(1)$ and translates the other charts by constants depending on the mask. The translations do not affect their volumes. Reserve a fixed number of final sites as in the Salem proof, use one of the boundedly many realized weights and pad to $k$. This gives the claimed native lower bound at the original width, uniformly in the indicated central range.

If cubing drops the degree by a factor $s\ge2$, the new parameters for $\alpha^3$ are $r_+/s,u/s,3H/s$. Their determinant product drops by $3/s^2\le1$. Continue through the finitely many degree drops. To lift back one step, use the independent residue lanes of exponents $3i+j$ for $0\le j<s$: the first $s$ powers of $\alpha$ are linearly independent over $\mathbb Q(\alpha^3)$. At $n=3m+O(1)$ each of the three lanes has length $m+O(1)$. Allocate its target weight to a nearest integer to its length times $k/n$, adjusting by at most two in total to ensure the sum is $k$. Fill the unused lanes with any fixed words of their prescribed weights. The native lower bounds multiply across the $s$ active lanes. The product is $\gg_\alpha e^{3mH}m^u$ uniformly after shrinking the central range, by the three parameter identities. The upper bound at every step is the native conjugate-box packing estimate. Finally each fiber modulo a reducing prime has at most $O_\alpha(1+e^{nH}n^u/p)$ points: scale the conjugate box to fixed side lengths and use that each nonzero difference in the fiber has norm divisible by $p$. This proves (8).

In (8) one may prescribe the weight **separately in each residue class of the positions modulo any fixed $b$**. If class $j$ contains $n_j$ positions, every target $|k_j-n_j/2|\le e_{\alpha,b} n_j$ works. Replace the added column $1$ by the coordinate vector $e_{i\bmod b}$ at site $i$. The rotation on this part is the cyclic permutation of the $b$ coordinates. The joint columns span because their complex components, after Fourier transformation of the periodic coordinates, are powers of the $`b`$th roots of unity together with all distinct native circular conjugates. These are distinct since the latter are nontorsion. The closure of the rotation group may be disconnected; the Haar support-function argument of the three-lane proof holds verbatim for this compact group. Within each residue fix half its unused bits, reserve a fixed number of final sites in each residue, and pigeonhole over the bounded product of weight-error possibilities before padding. When lifting through a cubic degree drop, split each class's target proportionally among its at most three intersections with the lanes, adjusting by bounded amounts for rounding. Within a lane $3i+t$, the visited original classes correspond bijectively to classes of $i$ modulo $b/\gcd(b,3)$, so the inductive statement applies. Reversal permutes the $b$ classes. This proves the claimed simultaneous version of (8).

For a Salem $q$ with $3\ln q\le\ln2$ this also gives (1) when all $b$ classes are separately required to have weight $\lfloor\theta n_j\rfloor$, for any fixed $\rho_q<\theta<1-\rho_q$. For the greedy extension above, a positive fraction of the full high words simultaneously have weights within $\epsilon h$ of $\rho_q h/b$ in each class. To verify this, sample successive independent renewal lengths $J$. The starting position of the next block modulo $b$ is a finite irreducible Markov chain since $\Pr(J=1)>0$. Its stationary law is uniform. The expected contribution per block to one class, averaged over its uniformly distributed start, is $\mathbb E s_J/b$. The strong law for the chain and for the martingale differences between each observed reward and its conditional mean gives this asymptotic per-block reward almost surely. The latter differences have uniformly bounded second moments because the length has an exponential tail. Dividing by the average length gives $\rho_q/b$ per site. A target length $h$ is hit with probability bounded below, so simultaneously typical full words retain positive probability even on the event of hitting exactly $h$. Reading high digits in descending order only permutes the residue classes, as does placing them above the low block. The previous separated-cylinder count now applies with precisely adjusted low weights in all classes. For $\theta>1/2$, complementing changes a floor to a ceiling, an error of at most one in each target which the same argument allows. In particular, for Lehmer's number the full $\tau^n n^8$ count survives requiring exactly six percent separately in *every* class modulo any fixed $b$.
