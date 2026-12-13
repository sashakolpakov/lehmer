# An exact ordinary block increment at small Salem measure

Let $r$ be an algebraic number with $1<r\le1.0001$ and with a conjugate $\mu$ satisfying $u=|\mu|\ge1$ and $|1-\mu|\ge1$. Write $`P_n=\{\sum_{j=0}^{n-1}a_j r^j:a_j\in\{0,1\}\}`$. For every integer $m\ge1$ one has
```math
              |P_{2m}|\ge r^m|P_m|.
```
If $r^m>2$, the right-hand side can be multiplied by $1.01$. All constants are independent of the degree, conjugate angles and width. In particular this proves the finite increment with exact logarithmic rate $\log M(r)$ at every Salem number in the indicated range. Indeed for its minimal polynomial $F$ the nonzero integer $F(1)$ has absolute value
```math
          (r-1)(1-r^{-1})\prod_{|\mu|=1}|1-\mu|.
```
The first two factors have product less than one, so at least one neutral conjugate satisfies the required inequality. More generally every reciprocal algebraic unit with a real conjugate $r$ in this range has a qualifying second conjugate. If $|1-\mu|<1$ at each place of modulus at least one, the same is true at inverse places by $|1-1/\mu|=|1-\mu|/|\mu|$. This would give $0<|F(1)|<1$. Since $|1-r|<1$, the qualifying place differs from $r$. For a general reciprocal unit the displayed finite increment measures the contribution of $r$. The estimate permits a sequence of Salem numbers decreasing to one.

## Two low-block choices in a central real interval

Put $M=r^m$, $P=P_m$ and $L_j=(r^j-1)/(r-1)$. The extreme points of $P_j$ are zero and $L_j$. Its consecutive gaps have length at most one. In fact the two copies forming $P_{j+1}$ have this gap bound by induction, and the gap between their containing intervals, when positive, is $r^j-L_j\le1$. This argument works for every real multiplier in $(1,2]$.

Suppose $M>1.5$, so $m>4000$, and set $l=9\lfloor m/18\rfloor$. Thus $0.49m\le l\le m/2$. For each $x$ in the interval $[L_l/2,L_m-L_l/2]$, there exist $t_+,t_-\in P$ such that
```math
        |t_+-x|,|t_--x|\le1/2,\qquad
        |\sigma(t_+-t_-)|>0.17l ,
```
where $\sigma$ is the embedding sending $r$ to $\mu$.

To construct these points choose the same high digits in positions $l,\ldots,m-1$ for both. Their contribution ranges over $r^l P_{m-l}$ and can approximate $x-L_l/2$ within $r^l/2$ by the consecutive-gap bound and the stated range of $x$. In the first $l$ sites keep the multiples of nine free. Pair the eight remaining sites of each consecutive group of nine into four adjacent pairs. Define opposite assignments on each pair, one using $(1,0)$ and the other $(0,1)$. Their orientation can be chosen separately on each pair.

The total of the free real weights is $W=(r^l-1)/(r^9-1)$. The two opposite assignments have fixed-real-sum difference of magnitude at most $(r-1)L_l$, by summing $r^{j+1}-r^j$ over pairs. After adding $W/2$ their centers are symmetric about $L_l/2$. Each covers real targets to accuracy $1/2$ on the interval of length $W$ around its center: its free digits have base $r^9<2$ and start at exponent zero. Both real intervals contain the high-digit residual since
```math
                      W\ge r^l+(r-1)L_l .
```
For this inequality, $r^9-1<1/1000$ and $r^l=M^{l/m}>1.5^{0.49}>1.2$. Consequently $W>1000(r^l-1)>2r^l$ and $(r-1)L_l=r^l-1$.

For a projection angle $\phi$ the largest difference of the fixed projections at $\mu$, optimizing the pair orientations, is
```math
       \sum_{j\,\mathrm{first\ in\ pair}}
              |\Re(e^{-i\phi}\mu^j(1-\mu))|.
```
Its mean over $\phi$ is $(2/\pi)|1-\mu|$ times the sum of $u^j$ over first positions of pairs. Each group has its free position first and contains four first positions of pairs after that free position. Since $u\ge1$, this mean is at least $`(8/\pi)\sum_{j\,\mathrm{free}}u^j`$. Choose an angle attaining at least this mean and the corresponding orientations. The two subsequent free assignments affect this projected difference by at most $`\sum_{j\,\mathrm{free}}u^j`$. Hence its remaining magnitude is at least $(8/\pi-1)l/9>0.17l$, as claimed. The real construction worked for every orientation.

## Packing the real bins and counting the gain at the second place

Write $L=L_m$, $D=L/M$ and $g=D+2$. Choose $N=\lfloor L/g\rfloor+1$ equally spaced centers, with spacing $g$, placed symmetrically about $L/2$. For each center $x$ select a $t\in P$ with $|t-x|\le1/2$. At a center in the central interval from the preceding section use both $t_+,t_-$ instead. Within each bin take all of $P+Mt$ for each selected $t$. These are subsets of $P_{2m}$. Different bins have disjoint real ranges, since their centers are $g$ apart while the diameter of the containing interval of each bin is at most $L+M<Mg$ after the centers are multiplied by $M$.

A central bin contains more than $1.07|P|$ points. To see this put $v=M(t_+-t_-)$, so $|\sigma(v)|>0.17l u^m$. Any two elements of $P$ have separation at the second place at most $m u^{m-1}$, by summing the moduli of the individual digit differences. Along any arithmetic chain in $P$ of step $v$ there are at most $1+m/(0.17l)$ consecutive elements. Partitioning $P$ into its maximal runs of step $v$, translation by $v$ contributes one new point per run. The resulting gain as a fraction of $|P|$ is at least $1/(1+m/(0.17l))>0.07$ by $l\ge0.49m$.

For $M>1.5$ one has $M/L=(r-1)/(1-1/M)\le3(r-1)$. Thus
```math
                      N\ge M/(1+6(r-1)).
```
If $1.5<M\le2$, this implies $N\ge2$ and the individual bins suffice. If $M>2$, at least $N/4$ centers are central. In fact $L_l/L\le1/(1+\sqrt M)$, so the central interval has length $I=L-L_l\ge L/2$. As the chosen grid contains all its points inside $[0,L]$, it has at least $\lfloor I/g\rfloor\ge\lfloor(N-1)/2\rfloor$ points in the central interval. This is at least $N/4$ for $N\ge3$. For $N=2$, use $M>2$ to obtain $I/L\ge\sqrt2/(1+\sqrt2)>0.58$, while $g/L=1/M+2/L<0.501$ since $L>10^4$. Here $I\ge g$ also gives a central point. Summing over all bins now gives
```math
       |P_{2m}|/|P_m|\ge(1+0.07/4)N
                       \ge \frac{1.0175}{1.0006}M>1.01M.
```

Finally, for $M\le1.5$ the two subsets $P+M\min P$ and $\max P+MP$ meet only at $\max P+M\min P$, by their real order. Together they give $|P_{2m}|\ge2|P|-1\ge1.5|P|$ since $|P|\ge2$. This proves the bound at the remaining widths.


## A uniform polynomial surplus

Let $m_0=\lfloor\log 2/\log r\rfloor+1$. At every width $n$, the interval attractor for the real base $r$ gives $|P_n|\ge r^n$: its depth-$`n`$ cylinder cover has $|P_n|$ intervals of length equal to the attractor length divided by $r^n$. If $m\ge m_0$, passing from $m$ to $2m$ or $2m+1$ increases the normalized count $|P_m|/r^m$ by a factor at least $1.01/r>1.009$. For odd widths this also uses $P_{2m}\subseteq P_{2m+1}$. Repeated halving consequently gives, for $n\ge m_0$,
```math
       |P_n|\ge r^n (1.009)^{\lfloor\log_2(n/m_0)\rfloor}.
```
In particular $|P_n|\ge c r^n(1+n\log r)^{\log_2(1.009)}$ at all widths, with an absolute $c>0$, since $m_0\log r\le\log2+\log(1.0001)$.

## Arbitrarily large normalized increments along a Salem sequence

If $r_i$ are Salem numbers tending to one and $m_i\log r_i\to\infty$, then the original binary sums satisfy
```math
            \frac{|P_{2m_i}(r_i)|}{r_i^{m_i}|P_{m_i}(r_i)|}
                       \longrightarrow\infty.                             \tag{1}
```
Consequently for each fixed $A>0$ there are $c_A,H_A>0$ such that, whenever $r$ is Salem with $H=\log r\le H_A$, one has
```math
                      |P_n(r)|\ge c_A r^n(1+nH)^A
                           \quad\text{at every width }n .
```
The threshold in this assertion may depend on $A$.

Fix any integer $k\ge1$. In the following proof the real dimension of the neutral projection is $D=2k$. Pick $k$ distinct limiting angles in $(0,\pi)$ arbitrarily close to $\pi$ such that, after division by $2\pi$, they and one are rationally independent. The heights of the Salem numbers tend to zero. Their Galois orbits equidistribute on the unit circle by Bilu's theorem, so one can choose neutral conjugates $\mu_1,\ldots,\mu_k$ tending to these target phases. For this use of equidistribution the real pair $r_i,r_i^{-1}$ stays away from the chosen arcs. Repetitions along a sequence converging to one do not affect the assertion, by passing to distinct subsequences if necessary. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Suppress the sequence index. Write $v_j=(\mu_1^j,\ldots,\mu_k^j)$ in $\mathbb C^k=\mathbb R^D$. The centered convex hull of the selected neutral projections of $P_m$, divided by $m$, is
```math
                  C_m=\frac1{2m}\sum_{j\lt m}[-v_j,v_j].
```
It converges in Hausdorff distance to the centrally symmetric body $C$ with support function $`h_C(f)=\tfrac12\int|f(z)|\,dz`$ for normalized Haar measure on the product of $k$ unit circles. All functionals here are real. Indeed every nonconstant Fourier character has consecutive average tending to zero, by geometric summation since its value at the limiting phases differs from one. Approximate continuous functions by trigonometric polynomials, then use equicontinuity for the functions indexed by unit $f$. The same proof applies on the shifted range $m\le j<2m$. The body $C$ has positive inradius $b_k$ because the product torus spans the real space. Both $C$ and $b_k$ depend only on $k$.

Take odd integers $q\to\infty$ with $qH\to0$, for instance asymptotic to $H^{-1/2}$. Let $l$ be the largest multiple of $q$ at most $m-\sqrt{m/H}$. Eventually $l/m\to1$, $(m-l)H\to\infty$ and $lH\to\infty$. In each low group of $q$ sites keep only its first site free and pair all others adjacently. At a central real bin with center $x\in[L_l/2,L_m-L_l/2]$, all choices of pair orientations can be completed to a word $t\in P_m$ with $|t-x|\le1/2$. The high digits can be fixed independently of the pair choices. Indeed the same real argument now uses $W=(r^l-1)/(r^q-1)$, which exceeds $r^l+(r-1)L_l$ eventually since $r^q\to1$ and $r^l\to\infty$. Write $T_x$ for the resulting set of translations $r^mt$.

Let $\pi_m$ be the additive map from the field to $\mathbb R^D$ taking the chosen embeddings and dividing by $m$. Up to a fixed translation depending on $x$, $\pi_m(T_x)$ approximates every point of the real zonotope
```math
        E_m=\frac1{2m}\sum_{(j,j+1)\,\mathrm{paired}}
                      [-(v_{m+j}-v_{m+j+1}),v_{m+j}-v_{m+j+1}]
```
to distance $o(1)$, uniformly over bins. To see this, choose an extreme point of the fiber of the linear map from the box of real pair orientations to the specified point. At most $D$ coordinates are strictly between endpoints. Rounding them to endpoints costs $O_k(1/m)$. Completing the free digits costs at most $O_k(1/q)$ in the neutral projection. The fixed translation is the sum of the chosen high digits and the midpoints of the pairs, in the normalized projection of the translated word.

Fix $0<\eta<1$. By choosing the target phases sufficiently close to $-1$, for all sufficiently large indices one has
```math
                              E_m\supseteq (1-\eta/2)C_m .
```
For a unit functional $f$, replacing a pair of segments at $v_{m+j},v_{m+j+1}$ by the difference segment loses at most $|f(v_{m+j}+v_{m+j+1})|/(2m)$ in support, since $|a|+|b|-|a-b|\le|a+b|$. The total such loss is at most $\sqrt{k}\max_i |1+\mu_i|$. The omitted high and free sites cost $O_k((m-l)/m+1/q)$. The full shifted body converges to the same $C$ as $C_m$, and $C_m$ eventually contains a ball of radius $b_k/2$. The support estimates give the inclusion by taking the phase error sufficiently small in terms of $k,\eta,b_k$.

We record why this approximation to a convex body gives a cardinality gain for an arbitrary finite set of base points. For one bin translate the projection of $P_m$ by its center so that it is contained in $C_m$ and translate the projection of $T_x$ by its fixed center. At the output subtract the sum of these two centers. These choices preserve addition. In the resulting coordinates every point of $(1-\eta/2)C_m$ has a translation within distance $d_m=o(1)$. Choose a fixed cubic grid of side $h>0$ so small that every displacement of max-norm at most $5h$ has Euclidean norm at most $\eta b_k/4$. Thus any point within such a displacement of $(1-\eta)C_m$ lies in $(1-\eta/2)C_m$.

Randomly shift the base grid uniformly within one cell. Keep only base points at max-coordinate grid-boundary clearance greater than $d_m$, meaning that every coordinate is more than $d_m$ from a grid hyperplane in its direction. Some shift keeps at least $(1-2D d_m/h)|P_m|$ points. Use this shift also in the centered output coordinates and index cells by $a\in\mathbb Z^D$, with coordinates in units of $h$. For each occupied base cell $a$, choose output cells $b$ with integer coordinates satisfying
```math
      \lfloor (2-\eta)a_j+\theta_j\rfloor
        \le b_j < \lfloor (2-\eta)(a_j+1)+\theta_j\rfloor ,
             \qquad j=1,\ldots,D .
```
Here the $\theta_j$ are independent uniform offsets in $[0,1)$. Different base cells receive disjoint sets of output cells. For any retained base point $z$ in cell $a$ the displacement $h(b-a)$ is within $5h$ in max-norm of $(1-\eta)z$, because the shifted cell has $z/h$ within two units of $a$ in each coordinate. Thus there exists an actual translation whose centered projection is within $d_m$ of $h(b-a)$. Using it on the whole retained part of the base cell puts all its outputs in cell $b$, by the boundary clearance. The mean number of cells assigned to any $a$ is $(2-\eta)^D$, by averaging the difference of the floor functions in each coordinate. Therefore in this one real bin one obtains at least $(2-\eta)^D(1-o(1))|P_m|$ distinct outputs. No lower bound on the number of distinct neutral projections is required for the counting step: translation preserves all original base elements.

With spacing $L_m/r^m+2$, the central real bins number $(1-o(1))r^m$. Indeed $L_l/L_m\to0$, $r^m/L_m\to0$ and $r^m\to\infty$. Their output ranges are disjoint as in the finite-width proof. The lower limit of the normalized increment is consequently at least $(2-\eta)^{2k}$. Taking any fixed $\eta\in(0,1)$ and then arbitrary $k$ proves (1).

For the polynomial consequence, (1) supplies thresholds $H_A>0$ and $Z_A>0$ for which the normalized increment is at least $2^{A+1}$ whenever $H\le H_A$ and $mH\ge Z_A$. Otherwise thresholds tending to zero and infinity respectively would produce a contradictory sequence in (1). Decrease $H_A$ so $r\le2$. On halving the width repeatedly, odd widths lose at most the single factor $r$ per step. Each step with lower width at least $\lceil Z_A/H\rceil$ thus contributes at least $2^A$ in the normalized count. Below that width use the real interval bound $|P_n|\ge r^n$. This gives the stated inequality after decreasing $c_A$.

## The same surplus for a real place of a reciprocal unit

The divergence in (1) and its uniform polynomial consequence hold more generally when $r_i>1$ are real reciprocal algebraic units with $H_i=\log M(r_i)\to0$ and $m_i\log r_i\to\infty$. The exponential factor in the denominator of (1) is still $r_i^{m_i}$, and the polynomial factor is $(1+n\log r_i)^A$. The smallness threshold for the polynomial estimate applies to the total $H_i$.

In the real-bin construction use $\log r_i$ for choosing $q,l$. As before fix $k$ distinct rationally independent target angles, with the independence including $2\pi$, now all in $(2\pi/3,3\pi/4)$. Bilu's theorem again supplies conjugates approaching them. If a selected conjugate $\nu$ is contracting, use $1/\bar\nu$ instead, which has the same argument and is a conjugate by reciprocity. Thus the selected $\mu_j$ satisfy $1\le u_j=|\mu_j|\le e^{H_i}\to1$. Along any subsequence we can pass to one where each $m\log u_j$ has a limit in $[0,\infty]$. We verify the required lower bound on this further subsequence.

If one limit is infinite, write $\mu,u$ for that place and $V_b=\sum_{j<b}u^j$. In a low group the total free weight (its first weight) is at most $1/q$ of the total group weight. The sum of weights at first positions of pairs is exactly the nonfree weight divided by $1+u$. Therefore averaging over the projection direction as above gives a range of fixed-pair projections of length at least a positive absolute multiple of $u^m V_l$ after multiplication by $\mu^m$. Indeed the mean before multiplication is $2|1-\mu|/\pi$ times the sum of the first weights, and $|1-\mu|$ stays bounded below. Align the projection for this bound. To sweep the interval between the two extremal choices, switch the pair orientations one at a time in order of their indices. The switches give increasing scalar displacements with individual size $O(u^{m+l})$. Their real steering completions at any given central bin change the scalar projection, relative to the fixed-pair sum and the common high part, by at most $u^m V_l/q$. Hence available translations approximate every scalar value in the indicated interval up to $o(u^m V_l)$: here $u^l/V_l\to0$ because $u\to1$ and $l\log u\to\infty$. The base projection diameter is at most $V_m$, with
```math
                V_m/(u^m V_l)=(1-u^{-m})/(u^l-1)\longrightarrow0 .
```
For any fixed integer $J$, choose $J$ equally spaced target values in the interval. Eventually their approximants differ by more than $V_m$, giving $J$ disjoint translates in every central bin and proving divergence on this subsequence.

Otherwise write $a_j=\lim m\log u_j<\infty$, let $\lambda_j$ be the limiting phases, and let $D(t)$ be the real operator of componentwise complex multiplication by $e^{a_jt}$. In the earlier notation the centered base bodies converge to the body $C'$ with support function
```math
                h_{C'}(f)=\tfrac12\int_0^1\int |f(D(t)z)|\,dz\,dt .
```
This is the consecutive torus average with slowly varying radii: $u_j^h-e^{a_j h/m}$ tends uniformly to zero for $0\le h\le2m$, and one may first approximate $D(t)$ by piecewise constants. The body has positive inradius and is invariant under all independent complex coordinate rotations.

The paired translation bodies $E_m$ converge in Hausdorff distance to $BC'$ where $B$ acts in coordinate $j$ by the positive scalar $e^{a_j}|1-\lambda_j|/2$. To see the factor $1/2$, in each complete low group of $q$ positions the $(q-1)/2$ first pair positions run through every second exponent. For each fixed nontrivial Fourier character the average over these positions tends to zero uniformly over the starting position: the geometric ratio tends to the corresponding character at $(\lambda_1^2,\ldots,\lambda_k^2)$, which differs from one by the chosen rational independence. Average continuous functions by approximation, uniformly over the slowly varying $t$ by compactness. The change of $t$ over one group is $O(q/m)=o(1)$, and the groups fill a fraction tending to one of the whole range. At a first pair position $h$ the difference vector has coordinates $\mu_j^{m+h}(1-\mu_j)$. The factors from $\mu_j^m$ have limiting moduli $e^{a_j}$ and their phases disappear in the independent Haar averages (equivalently, first extract limiting phases). This proves the stated limit of support functions, uniformly over unit $f$ by equicontinuity.

Here $BC'\supseteq0.8C'$, since each diagonal scalar exceeds $\sqrt3/2$ and a convex body invariant under separate coordinate rotations is preserved by every separate contraction of modulus at most one. For the last fact, average the two opposite rotations in one coordinate with suitable weights to give any prescribed contraction there, then repeat. Thus $E_m\supseteq0.75 C_m$ eventually. Rounding and real completion again approximate $E_m$ to $o(1)$ because the selected powers have bounded magnitudes up to $2m$ on this subsequence. Apply the grid argument with expansion factor $1.7$, using the slack between $0.7C_m$ and $0.75C_m$. It gives a lower limit of at least $1.7^{2k}$ for the normalized increment. Together the two cases give this bound on a further subsequence of every subsequence. Now let $k$ increase. The same dyadic iteration as before proves the uniform polynomial consequence.
