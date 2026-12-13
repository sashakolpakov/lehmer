# Sparse random power sums with several expanding conjugates

Take a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ and put $`H=\ln M(\alpha)`$. From its first $`n`$ powers retain each site independently with probability $`\theta=\lambda H`$, for fixed $`\lambda>0`$. On the retained set $`J`$ take independent uniform digits in $`\{0,\ldots,q-1\}`$ with fixed integer $`q\ge2`$. Write $`E_q(J)`$ for the negative log probability of a collision of two independent digit tapes given the mask, and $`Y_q(J)`$ for the number of distinct sums. We consider $`H\to0`$ and $`d\ln(2n)=o(nH)`$. The following estimates hold natively and at every scalar reduction of the unit at a prime of width $`n=\lceil\log_2p\rceil`$.

Choose a conjugation-invariant list of expanding conjugates of the form $`e^{Hz_i}`$, where $`\Re z_i\ge\eta>0`$, $`|z_i|\le C`$ for fixed constants, and write $`c=\sum_i\Re z_i\le1`$. The nodes may approach one another arbitrarily closely. Then

```math
 \min(c,\lambda\ln q)-o(1)
 \le \frac{\mathbb E E_q(J)}{nH}
 \le \frac{\mathbb E\ln Y_q(J)}{nH}
 \le \min(1,\lambda\ln q)+o(1).                                      \tag{1}
```

Both random logarithms differ from their respective expectations by $`o_{\Pr}(nH)`$. In particular if positive real expanding conjugates of logarithmic moduli at least $`\eta H`$ carry a fraction tending to one as $`\eta\downarrow0`$, both exponents converge to $`\min(1,\lambda\ln q)`$. This includes a bounded number of positive real expanding conjugates carrying the full measure, even if none individually carries it. The same argument applies after replacing the unit by its negative or inverse. On a fixed mask the negative preserves the support size and collision probability by reflecting the symmetric digit alphabet about its midpoint at the odd sites. Inversion uses reversal of the mask and a common scaling. [Previous one-conjugate estimate](../2026-12-09/the-crossover-in-binary-doubling-on-a-rare-random-mask.md)

## A cost for each bin whose Fourier mean is large

Let $`y`$ be a Haar additive character on $`\mathbb Z[\alpha]`$. The characteristic function of one digit difference at a circle argument $`u`$ is

```math
 F_q(u)=q^{-2}\left|\sum_{a=0}^{q-1}e^{2\pi iau}\right|^2
       =q^{-1}+2q^{-2}\sum_{l=1}^{q-1}(q-l)\cos(2\pi l u).
```

Put $`L=\lfloor1/H\rfloor`$. A bin consists of $`b`$ successive cells of $`L`$ sites each, where $`b`$ is a large integer held fixed during the first limiting step. Write $`D=bLH`$. For fixed $`0<\epsilon<1-1/q`$ call a bin bad at $`y`$ if the mean of $`F_q(y(\alpha^j))`$ there exceeds $`1/q+\epsilon`$. For any prescribed $`s\ge1`$ different bins,

```math
 \Pr_y(\text{all }s\text{ bins are bad})
               \le e^{cD}(C_{\epsilon,q,\eta,C} b)^s e^{-csD} .         \tag{2}
```

The constant is independent of $`b,s,n`$, and (2) holds for all sufficiently small $`H`$ given $`b`$. The number $`r`$ of selected nodes is at most $`1/\eta`$. The case of an empty list in (1) follows by nonnegativity.

Each bad bin supplies a cell and a harmonic $`1\le l<q`$ whose complex average has modulus at least $`c_{\epsilon,q}>0`$, by the Fourier expansion above. Fix such choices. On each chosen cell independently sample $`r`$ positions uniformly with replacement. Restrict to the mesh boxes on which the interpolation Jacobian is bounded below, as follows. In scaled times $`u_j`$ in $`[0,1]`$ the function

```math
    \frac{\det(e^{z_i u_j})_{i,j=1}^r}{\prod_{i\lt j}(z_j-z_i)}
```

extends continuously to coincident nodes by divided differences. It is nonzero as an analytic function of the times, since its first nonzero homogeneous term about zero is, up to sign, the time Vandermonde divided by $`\prod_{j=0}^{r-1}j!`$. Compactness of the normalized nodes gives a fixed finite set of mesh boxes selected for each node tuple on which its modulus has a fixed positive lower bound, missing probability less than $`c_{\epsilon,q}^r/4`$ in continuous sampling. Indeed otherwise a convergent sequence of nodes would give a limiting analytic function with a positive-measure zero set. Uniform continuity permits a common mesh size. At small $`H`$ retain discrete tuples whose full $`H`$-side jitter boxes lie in these boxes, losing probability less than $`c_{\epsilon,q}^r/2`$. The restricted characteristic function $`\psi_i(y)`$ of the sum of the $`r`$ sampled powers times the chosen harmonic still has modulus at least $`c_{\epsilon,q}^r/2`$ at a witnessing frequency. [Cell restriction and interpolation coordinates](how-several-expanding-conjugates-control-the-same-arc-count.md#testing-a-cell-in-several-expanding-embeddings)

The chosen cells may have different offsets in different bins. Number the chosen bins $`j_1<\cdots<j_s`$, put $`u_i\in\{0,\ldots,b-1\}`$ for their cell offsets and $`t_i=L(b j_i+u_i)`$ for their first sites. Set $`u_0=u_1`$ and

```math
                   g_i=HL(b+u_i-u_{i-1}).
```

For each chosen cell divide its embedding coordinates by the corresponding conjugates to the power $`t_i`$, multiply them by $`e^{g_i z_j}`$, then interpolate by a polynomial of degree below $`r`$ on the nodes $`z_j`$ and take its real monomial coefficients. The matched complex pairs ensure reality. In these coordinates the sum of all contributions from earlier chosen cells belongs to a bounded box independent of $`b,s`$. Indeed a term of cell $`k<i`$ interpolates an exponential $`e^{z(v+g_i+H(t_k-t_i))}`$, $`0\le v\le1`$. For $`k=i-1`$ the nonpositive shift is at most zero by $`j_i-j_{i-1}\ge1`$. For $`k\le i-2`$ it is at most $`-(i-k-2)D`$, since earlier cell offsets differ by less than one full bin. There are at most two cells with no definite full-bin decay. The divided differences through order $`r-1`$ are bounded by $`C'(1+|a|)^{r-1}e^{-\eta |a|}`$ at nonpositive shift $`a`$, by the simplex formula for derivatives. Summing the exponential tails and converting from Newton to monomial coefficients proves the box bound, since there are at most $`r`$ terms per cell with coefficients at most $`q`$.

The absolute Jacobian for the current $`r`$ times is at least $`c' e^{cg_i}`$ on every retained mesh box. In fact differentiating the exponential columns contributes the product of the $`z_j`$, the determinant above and $`\prod_j e^{g_i\Re z_j}`$, with bounded nonzero factors from the harmonic and the passage to real coordinates. The map is one-to-one on each box. For two input tuples, subtract the outputs and average each derivative column along the segment in its individual time variable. The determinant of these averaged columns is the integral of the same signed determinant over the product of the segments and cannot vanish. Jittering each discrete time independently and uniformly over its $`H`$-interval changes the output by $`o(1)`$ at fixed $`b`$, by bounded divided differences since $`g_i\le2D`$. The jittered input density is uniformly bounded. Change of variables therefore bounds the probability of landing in *any* translate of the fixed earlier-contribution box by $`C' e^{-cg_i}`$.

Expose the cells from right to left. Agreement with any prescribed sum requires the current cell to hit such a translated box, independently given later samples, at each exposure. The maximal atom is at most $`(C')^s e^{-c\sum_i g_i}`$. The shifts telescope even when consecutive offsets move in opposite directions, giving $`\sum_i g_i\ge(s-1)D`$. Haar orthogonality identifies $`\int\prod_i|\psi_i|^2`$ with the collision probability, bounded by the maximal atom. On the specified witness event the integrand is at least $`(c_{\epsilon,q}^r/2)^{2s}`$. Finally sum over at most $`[b(q-1)]^s`$ choices of cells and harmonics. This proves (2).

## Keeping a fixed quota of actual sites

In each complete bin keep $`k=\lfloor(1-b^{-1/4})\lambda D\rfloor`$ sites uniformly without replacement from the retained sites if there are that many, dropping the bin otherwise. Drop the final incomplete bin. A full bin passes with probability $`1-O_\lambda(e^{-c_\lambda\sqrt b})`$ for large $`b`$ and then small $`H`$. Given the set of $`B`$ passing bins, the chosen sets are independent uniform $`k`$-subsets in them. An arithmetic mean bound for elementary symmetric means gives

```math
  \mathbb E_J\prod_{j\ {\rm chosen}} F_q(y(\alpha^j))
                      \le \prod_{i\ {\rm passing}} A_i(y)^k ,
```

conditionally on those bins, where $`A_i`$ is the full bin mean. The inequality follows by pairwise averaging the nonnegative entries at a fixed sum, which increases every elementary symmetric polynomial. Integrating gives an upper bound on the expected collision probability of the chosen sites.

For each $`y`$, the contribution of a bin with $`A_i\le1/q+\epsilon`$ is at most $`(1/q+\epsilon)^k`$, and the contribution of any bad bin is at most one. Expand the product of the bounds $`(1/q+\epsilon)^k+\mathbf1_{\rm bad}`$ and use (2) on each nonempty term. This bounds the conditional expected collision by

```math
        e^{cD}\left((1/q+\epsilon)^k+C_{\epsilon,q,\eta,C}b e^{-cD}\right)^B .
```

By Jensen this gives a lower bound on the expected negative log collision. Adding back the dropped independent digits can only increase that entropy, since the Fourier factors belong to $`[0,1]`$. The expected number of passing complete bins is their passing probability times $`\lfloor n/(bL)\rfloor`$. Divide by $`nH`$, let $`H\to0`$ at fixed $`b`$, then send $`b\to\infty`$ and $`\epsilon\downarrow0`$. This proves the lower side of (1), since $`k/D\to\lambda`$ in these limits.

The free count gives $`\ln Y_q\le |J|\ln q`$, and the archimedean box count at every mask gives $`\ln Y_q\le nH+O_q(d\ln(2n))`$. A nonzero signed difference has norm of absolute value at most $`(qn)^d e^{(n-1)H}<p`$ at the stated prime width, so reduction preserves every mask partition. Changing one occupancy bit changes each logarithm by at most $`\ln q`$. For collision entropy use the probability $`1/q`$ of matching new digits, together with monotonicity. The independent-coordinate variance inequality thus gives variance at most $`n\theta(1-\theta)(\ln q)^2=O_{q,\lambda}(nH)`$, proving concentration. [Archimedean counts and prime norm test](../2026-12-09/the-crossover-in-binary-doubling-on-a-rare-random-mask.md#from-radial-packing-to-algebraic-and-prime-endpoints)

## Several rapidly rotating pairs

One may add to the bounded-logarithm selection any fixed number $`l`$ of distinct complex conjugate pairs with expanding log moduli at least $`\eta H`$. Take one argument $`\vartheta_j`$ from each new pair. Assume

```math
       H^{-1}\left\|\sum_{j=1}^l k_j\vartheta_j/(2\pi)\right\|
                    \longrightarrow\infty
         \qquad(0\ne k\in\mathbb Z^l\text{ fixed}).
```

Then (1) holds with $`cH`$ equal to the total expanding log modulus of the enlarged selection, counting both roots per pair. It permits all the selected fast pairs to have the very same radial expansion rate.

Here is the change in (2). After passing to a subsequence the log moduli divided by $`H`$ converge to $`a_1,\ldots,a_l\ge\eta`$. At a uniform time in a unit cell the scaled time and the fast angle vector converge jointly to independent uniforms $`U\in[0,1]`$, $`V\in\mathbb T^l`$, with angles now taken in radians. For each fixed nonzero Fourier mode on the angular torus the finite geometric series divided by $`L`$ tends to zero on every subinterval of the cell, by the assumption. This proves the assertion by Fourier approximation. On the fast pairs the limiting observations are $`e^{a_j U+i V_j}`$.

Take $`m=\max(2,r)`$ independent samples in the cell, where $`r`$ counts only ordinary bounded-log nodes, possibly zero. To test the sum of the $`m`$ sampled powers, use the $`r`$ time coordinates of the first $`r`$ samples and the two angle coordinates $`V_{j,1},V_{j,2}`$ at each fast pair. Freeze all remaining variables. The corresponding Jacobian is block triangular, since the ordinary interpolated coordinates do not depend on the fast angles. Its determinant contains the ordinary divided-difference determinant and one planar determinant per fast pair. The absolute planar factors are $`e^{a_j(U_1+U_2)}|\sin(V_{j,1}-V_{j,2})|`$ up to harmonic scaling. Each factor vanishes on a null set. The ordinary determinant remains nonzero almost everywhere at coincident limiting nodes as shown above. Thus finitely many sufficiently small mesh boxes, omitting less probability than half the $`m`$-th power of the bias threshold, have a fixed lower bound on the absolute determinant. On each box the map in the selected variables has uniformly bounded inverse Jacobian and is one-to-one after a further fixed refinement: the derivatives are continuous on the compact parameter set, so throughout a sufficiently small box they differ from their value at its center by less than half its least singular value. Integration along a segment proves the lower Lipschitz bound on that box. This works uniformly in the frozen variables. The resulting restricted law has bounded density in $`r+2l`$ real dimensions. The divisibility of individual mesh edges at finite $`H`$ is unnecessary here: restricted discrete sampling converges to the same law by the just-proved equidistribution and the zero boundary measure of the mesh boxes.

For the chosen witnesses normalize the fast pairs by their own complex powers at the start of each cell, and increase each radius by the factor $`e^{g_i\ln|z|/H}`$ at a corresponding root $`z`$. The total real volume multiplier from all ordinary and fast coordinates is $`e^{cg_i}`$. Earlier contributions remain in a bounded box, using geometric decay in the fast coordinates. At fixed $`b`$ weak convergence to the bounded-density law gives the same $`C'e^{-cg_i}`$ small-box bound, uniformly in the translated target: take a convergent subsequence of centers in the compact range, apply an arbitrarily small enlargement, then use the density bound. The ordinary coordinates, after taking node limits, converge also in divided-difference form. The remainder of (2) and the quota proof apply unchanged.

In fact the angular hypothesis here is needed only for the integer multiples of $`\vartheta_i`$ and of $`\vartheta_i\pm\vartheta_j`$ with $`i\ne j`$. Thus higher angular relations such as $`\vartheta_2=2\vartheta_1`$ can be allowed. To verify this stronger version, pass to a subsequence on which each integer combination of angles has principal representative divided by $`H`$ either tending to a finite limit or tending to infinity in modulus. The combinations with finite limits form a subgroup $`\Lambda\subset\mathbb Z^l`$. The limit is additive there because the principal representatives of these combinations tend to zero. Extend its linear functional on $`\Lambda`$ to a vector $`w\in\mathbb R^l`$. In the cell the joint limiting angles at time $`U=u`$ are $`u w`$ plus Haar on the annihilator $`G`$ of $`\Lambda`$ in the angular torus. For a Fourier mode in $`\Lambda`$ the phase converges to its prescribed linear drift, and every other mode vanishes on time intervals by the geometric-series estimate. These coefficients determine the law. By Smith normal form the annihilator of $`G^0`$, its identity component, is the saturation of $`\Lambda`$ and $`G/G^0`$ is finite.

The coordinate characters and their inverses are all distinct and nontrivial on $`G^0`$ by the pairwise assumption. There is a periodic tangent direction on that torus with all coordinate velocities $`v_j`$ nonzero: in the lattice of one-parameter circles this excludes only finitely many proper hyperplanes. Take a primitive direction of this kind as a first lattice coordinate. Use $`m=\max(r,2l)`$ independent samples. At fixed time and fixed component of $`G`$, the one-column derivative in this direction has real span all of $`\mathbb C^l`$ as the angle $`y`$ varies in that component. Indeed its entries are $`iv_j e^{a_j u+i u w_j+i y_j}`$. A real linear relation on them would be a linear combination of the distinct characters and their inverses on $`G^0`$, and all coefficients must vanish by orthogonality. Given arbitrary fixed times and component choices, it follows successively that $`2l`$ such independent columns have a determinant which is a nonzero real analytic function of their separate torus variables. Its zero set has Haar measure zero. Use these angular derivatives on the first $`2l`$ samples in place of the planar blocks. The time derivatives on the ordinary coordinates are as before. By Fubini the combined determinant is nonzero almost everywhere, since the ordinary variables have their previous null exceptional set in the times alone. On each of the finitely many component products, local mesh restriction and freezing the unused variables now give the same bounded-density law. All constants may be chosen after passing to the subsequence but before choosing the large bin size $`b`$. This suffices for the asymptotic (1) by applying the argument to any putative violating subsequence.

## A nonreal conjugate pair at any angle

For **each** nonreal expanding conjugate $`z`$, (1) also holds with $`c=2\ln|z|/H`$, without restricting the argument of $`z`$. In particular, if one nonreal pair accounts asymptotically for all the expansion, every fixed retention ratio has the full crossover, including $`1<\lambda<2`$ for the binary alphabet. The same statement holds for a contracting pair after inversion.

It suffices to work on subsequences with $`a=\ln|z|/H`$ tending to some $`a_0>0`$. A subsequence with limit zero has a trivial lower bound. Write $`z=\exp(aH+i\vartheta)`$. First suppose that $`\|l\vartheta/(2\pi)\|/H\to\infty`$ for every fixed positive integer $`l`$. On a cell of length $`L=\lfloor1/H\rfloor`$, the normalized sample $`z^j`$, $`0\le j<L`$, then tends in law to $`e^{a_0 U+iV}`$ for independent uniform $`U\in[0,1]`$ and $`V\in[0,2\pi]`$. Indeed on every subinterval of these times the normalized nonconstant angular Fourier sums tend to zero by the finite geometric series. This planar law has bounded density in the annulus.

In the bin proof of (2), sample a single position in each witnessing cell and multiply its value by the witnessing harmonic. Its characteristic function has the required bias. At exponent $`t_i`$ divide the planar evaluation by $`z^{t_i}`$ and multiply by $`e^{ag_i}`$. The earlier contributions again lie in a fixed disk. The single normalized sample before multiplication by $`e^{ag_i}`$ lands in any disk of radius $`O(e^{-ag_i})`$ with probability at most $`C'e^{-2ag_i}`$ for all small enough $`H`$ at fixed bin size. To justify uniformity over centers, they may be taken in a compact disk and finite enlargements of the disks tested in the continuous limit. At fixed bin size there are finitely many choices for the offset difference and the limiting radii are positive. This proves (2) with $`c=2a`$ and the same telescoping sum. The constants in the exponential prefactors are independent of the bin size. The quota argument proves (1).

On any remaining subsequence we may pass further to

```math
          \vartheta=2\pi A/v+H\omega_H\bmod 2\pi,\qquad
          (A,v)=1,\quad v\ge1,\quad \omega_H\longrightarrow\omega
```

for fixed integers $`A,v`$ and finite real $`\omega`$. This follows from boundedness of $`\|l\vartheta/(2\pi)\|/H`$ along a subsequence for some $`l`$. Put $`\xi=e^{2\pi i A/v}`$. For $`\omega\ne0`$ the unit-cell sample converges to the equally weighted mixture $`\xi^r e^{(a_0+i\omega)U}`$, $`r\bmod v`$. For each fixed pair of residues, the map adding two independently sampled points on these curves has its two-dimensional Jacobian nonzero except on a finite union of lines on the parameter square. In fact up to a nonzero scalar and positive exponentials its determinant is $`\sin(\omega(U_1-U_2)+2\pi A(r_1-r_2)/v)`$. Discard mesh boxes of total probability less than half the square of the required Fourier bias so the Jacobian is bounded away from zero on the remaining boxes. These boxes and the bound can be fixed on this subsequence, independently of bin size. The determinant has constant sign on each box, giving injectivity there by the averaged-column argument. The resulting restricted two-point sum has bounded planar density in the limit and sufficient bias at every witnessing character. This gives the same $`C'e^{-2ag_i}`$ estimate as in the annulus case. Convergence at fixed bin size follows by uniform grid approximation in the finitely many residue pairs, and the limiting density estimate is uniform under translations. This proves (2) here as well.

If $`\omega=0`$ and $`v=1`$ or $`v=2`$, the normalized complex logarithms of the two roots are bounded after a common sign change. Formula (1) already handles these coalescing nodes. It remains to treat $`\omega=0`$ and $`v\ge3`$. At fixed scaled block length the $`v`$ residue classes in this case approach straight rays, and every two cyclically adjacent rays have independent real directions.

Take bins of $`vL'`$ sites with $`L'=\lceil D/(vH)\rceil`$, so their scaled duration $`D'=vL'H`$ tends to $`D`$. Group $`K`$ bins in one block. Each bin contains $`L'`$ sites of each residue class. Put $`k=\lfloor(1-D^{-1/4})\lambda D/v\rfloor`$. Keep a block if each of its $`Kv`$ bins by residue class supplies at least $`k`$ sites, and choose $`k`$ of them uniformly in an independently random order at each bin and residue. Otherwise drop the block. The loss probability tends to zero for $`K=D`$ as $`D\to\infty`$ after the small-height limit. Conditioned on keeping, each ordered sample is uniform without replacement from its physical sites. The difference of any two earlier selected digit sums, divided by the complex conjugate to the starting power of the current block, has magnitude at most $`R=(q-1)vk/(1-e^{-aD'})`$ by summing the preceding bins backwards.

For two independent tapes in this block let $`j_r`$ be the last bin with a different digit in residue class $`r`$, or $`-1`$ for all agreements. A prescribed index vector costs at most $`q^{-k\sum_r(K-1-j_r)}`$ in probability by the later forced agreements. Choose a pair of cyclically adjacent residue classes maximizing the sum of $`(j_r)_+`$ over those two. This sum is at least $`(2/v)\sum_r(j_r)_+`$ by averaging all adjacent pairs. In each chosen class with $`j_r\ge0`$ hide one position of a differing digit in its last differing bin. The labels determine which position to hide before exposing their physical indices. Reveal all other indices and digits, keeping the hidden digit differences fixed. The unexposed positions are independently uniform on their residue grids with at most $`k-1`$ deletions each.

At fixed $`D,K`$ the possible normalized vectors for such a hidden site approach the ray $`\xi^r e^{a_0(j_r D+u)}`$, $`0\le u\le D`$, with asymptotically uniform $`u`$. The complex rotation of the block start has been removed by the normalization. The error is uniform throughout the block because $`K D|\omega_H|\to0`$ at fixed $`K,D`$. Deleting a fixed number of positions has vanishing effect. Project onto the two real dual coordinates of the chosen ray basis. Each coordinate sees its own hidden digit multiplied by a nonzero integer. For the whole block difference to lie in any translated disk of radius $`R`$, each surviving scalar must lie in an interval of length at most $`C_v R`$ there. Its density in the limit is bounded by $`e^{-a_0 j_r D}/(a_0 D)`$. When a chosen class has no hidden site, impose only the other constraint. The estimates hold uniformly over centers by the compact normalized support at fixed $`K,D`$ and enlargement of the limiting intervals. Consequently the limiting conditional cost for the hidden sites is bounded above by

```math
           C_{q,\lambda,a_0,v}\exp\left[-(2a_0D/v)
                                                  \sum_r(j_r)_+\right].
```

Here $`R/D`$ stays bounded at large $`D`$. The $`(K+1)^v`$ possible index vectors cost $`O_v(\ln(2K))`$ in the log. Combining the forced agreements and hidden sites gives conditional close-pair entropy averaged over positions of at least $`(K-1)\min(vk\ln q,2a_0D)-O_{q,\lambda,a_0,v}(\ln(2K))`$ in the small-height lower limit for a kept block. To pass from this disk event to exact word collisions, for any fixed masks in successive blocks let $`X`$ be the sum of earlier blocks and $`Y`$ the current sum. A zero of $`X-X'+Y-Y'`$ requires the normalized $`Y-Y'`$ to lie in that disk. Independently the conditional probability that $`X-X'`$ hits the prescribed value is at most its zero probability by Cauchy–Schwarz. Thus the disk costs add over blocks, using Jensen for the negative logarithm at each random mask. Divide by $`nH`$, send $`H\to0`$ at fixed $`K=D`$ and then let the common integer tend to infinity. There are arbitrarily many complete blocks since $`nH\to\infty`$. This proves (1) at $`c=2a`$ in the final angular case. [Related residue-lane estimate for exact radicals](../2026-12-09/the-crossover-in-binary-doubling-on-a-rare-random-mask.md#proper-power-field-drops-and-moving-torsion-twists)

## Arbitrary arguments at the ends of the density range

Let $`c_\delta H`$ be the sum of *all* expanding log moduli at least $`\delta H`$ for fixed $`\delta>0`$, whatever their arguments. Then under the same width hypotheses,

```math
 \frac{\mathbb E E_q(J)}{nH}
 \ge \min_{0\le u\le1}
       \left(c_\delta u+\lambda\ln\frac{q}{1+(q-1)u}\right)-o_\delta(1).
                                                                            \tag{3}
```

In particular along sequences with $`\lim_{\delta\downarrow0}\liminf c_\delta=1`$, the full limit $`\min(1,\lambda\ln q)`$ holds for $`\lambda\le1/(q-1)`$ and $`\lambda\ge q/(q-1)`$, without angular restrictions. These two ranges for the binary sums are $`\lambda\le1`$ and $`\lambda\ge2`$.

To check (3), condition on the total mask size $`m`$ with $`m/(nH)\to\lambda`$ and use the elementary symmetric mean inequality over the whole window. Put $`F_q=q^{-1}(1+(q-1)C_q)`$. Here $`C_q`$ is a convex combination of cosines of harmonics $`1,\ldots,q-1`$. Its empirical average over all sites is $`\overline C_q`$. At the critical tilt the cosine pressure bound gives

```math
             \ln\int e^{nc_\delta H\overline C_q}\le o_\delta(nH).
```

Indeed Haar is invariant in distribution under multiplication of the character by each nonzero harmonic, and Hölder handles the convex combination. The fixed-unit limiting cosine pressure upper-bounds each finite-width pressure, by the nonnegative Fourier coefficients and separate zero returns on adjacent blocks. [Critical cosine tilt in all arguments and finite-width domination](what-the-largest-expanding-conjugates-force-in-one-cosine-tail.md#choosing-the-power-and-restoring-its-exact-rate)

For every $`u>0`$ the upper tail $`\overline C_q\ge u`$ thus costs at least $`c_\delta u nH-o_\delta(nH)`$ in its negative log probability. Subdivide $`[0,1]`$ into a fixed fine mesh and upper-bound the $`m`$-th power of the full mean of $`F_q`$ on each interval. Negative averages contribute at most $`q^{-m}`$. Integration, Jensen, and sending the mesh size to zero give (3) at the prescribed sizes. A binomial mask has $`m/(nH)\to\lambda`$ in probability. Restrict first to sizes within a fixed margin of $`\lambda`$, using monotonicity under nested masks, then send the margin to zero. For $`\lambda\le c_\delta/(q-1)`$ the minimum is at zero and equals $`\lambda\ln q`$. For $`\lambda\ge c_\delta q/(q-1)`$ it is at one and equals $`c_\delta`$. Continuity gives the endpoint conclusions. A degree-independent lower bound for $`H`$ itself is still open. [Finite-field formulation of Lehmer's problem](https://arxiv.org/pdf/1810.13363#page=3)

There is also a bound on **every individual fiber** of a random retained sum. Suppose one of the settings of (1) captures asymptotically all the measure and $`\lambda\ge2/\ln q`$. Then with probability tending to one over the mask the largest conditional digit-sum probability is $`\exp[-(1+o(1))nH]`$ in logarithmic scale. The same conclusion holds under the arbitrary-argument concentration hypothesis of (3) at $`\lambda\ge 2q/(q-1)`$. To prove it, independently give each retained site one of two equiprobable colors. Each color separately has independent site retention probability $`\lambda H/2`$. At this density the appropriate estimate makes both color collision entropies $`(1+o_{\Pr}(1))nH`$, simultaneously by a union bound. For every realized coloring the full endpoint law is the convolution of the two color laws. Its largest atom is at most the product of their $`\ell^2`$ norms by Cauchy–Schwarz. The support bound supplies the other side. The resulting largest atom depends only on the original mask, so the conclusion holds under its marginal law as stated.
