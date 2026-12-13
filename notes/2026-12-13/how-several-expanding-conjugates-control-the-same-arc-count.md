# How several expanding conjugates control the same arc count

Fix a circle arc $`I`$ of length $`a`$ with irrational ends, at positive distance from zero, and $`0<b<a`$. For each nontorsion algebraic unit $`\alpha`$ with $`H=\ln M(\alpha)<\ln2`$, let $`J_\alpha(b)`$ be the limiting negative logarithm per site of the probability that fewer than $`bn`$ of the $`n=\lceil\log_2p\rceil`$ original prime phases belong to $`I`$. Take the limit through degree-one reductions of this fixed unit. This limit equals the native Haar rate. Define $`H_\delta`$ to be the sum of the expanding logarithmic moduli at least $`\delta H`$, counting both members of a complex conjugate pair. Then for fixed $`\delta>0`$,

```math
       (1-b/a)H_\delta-o_\delta(H)
                 \ \le\ J_\alpha(b)\ \le\ (1-b/a)H
                        \qquad(H\to0).                                  \tag{1}
```

In particular, if $`\lim_{\delta\downarrow0}\liminf H_\delta/H=1`$, the ratio $`J_\alpha(b)/H`$ tends to $`1-b/a`$. This includes a bounded number of expanding conjugates, even when some of their moduli are much smaller than others or their arguments approach one another. The limits in (1) take the prime to infinity at each source first. A direct one-embedding argument also controls moving prime widths for Salem numbers. [Fixed-source arc rate and entropy formula](the-lower-tail-rate-for-an-arc-at-reductions-of-a-unit.md#the-exact-rate-at-a-fixed-source) · [Direct estimate at moving Salem reductions](the-sharp-cost-of-too-few-arc-visits-at-a-salem-reduction.md)

## Testing a cell in several expanding embeddings

First take a unit $`\beta`$ with a conjugation-invariant selection of $`r`$ distinct expanding images $`e^{h z_i}`$, where $`h`$ is the sum of their logarithmic moduli, $`\sum_i\Re z_i=1`$, $`\Re z_i\ge\eta>0`$ and $`|z_i|\le C`$. The nodes respect conjugation. Work uniformly for fixed $`r,\eta,C`$ as $`h\to0`$. On the native character torus take the first $`N`$ powers of $`\beta`$. Tile complete blocks of $`B=KL`$ sites into cells of $`L=\lfloor1/h\rfloor`$ sites. Choose $`K\to\infty`$ with $`D=hB=o(\ln(1/h))`$. In a bad cell the harmonic test from the one-embedding argument gives an absolute cell mean at least $`c>0`$ at some integer harmonic $`1\le l\le T`$. These constants depend only on the chosen occupancy margin and arc.

In a cell, sample $`r`$ independent uniform positions with replacement. The bias of their sum with common coefficient $`l`$ has modulus at least $`c^r`$ in a bad cell with this witness. We can restrict the sample to a set of tuples losing probability less than $`c^r/2`$ and retain bias at least $`c^r/2`$ after conditioning. Use the following restriction, common to all the cells. For the scaled times $`u_j`$ in $`[0,1]`$, let

```math
 A_z(u)=\frac{\det[e^{z_i u_j}]}{\prod_{i\lt j}(z_j-z_i)} .
```

This ratio extends continuously in the nodes by divided differences, including repeated limiting nodes. As a real analytic function of $`u`$ it is never identically zero. Its lowest homogeneous term at the origin is, up to sign, $`\prod_{i<j}(u_j-u_i)/\prod_{j=0}^{r-1}j!`$. Consequently the Lebesgue measure of $`|A_z|\le 3\epsilon`$ on the cube tends to zero uniformly on the compact node family as $`\epsilon\downarrow0`$. Otherwise convergent nodes and uniform convergence would give a limiting nonzero analytic function with a positive-measure zero set. Partition the cube into finitely many boxes of a sufficiently fine fixed mesh. Retain boxes on whose closures $`|A_z|>\epsilon`$. Uniform continuity gives discarded volume less than $`c^r/4`$ upon taking $`\epsilon`$ and then the mesh small enough. Keep discrete tuples whose entire jitter box $`\prod_j[hu_j',h(u_j'+1)]`$, with integer site offsets $`u_j'`$, lies in a retained box. Uniform grid approximation on the fixed mesh gives discarded discrete probability less than $`c^r/2`$ for small $`h`$. [Divided differences and the nonvanishing Taylor term](what-the-largest-expanding-conjugates-force-in-one-cosine-tail.md#bounded-complex-logarithms)

Fix selected blocks, a common cell offset, and one harmonic for each selected block. Sample an independent restricted tuple in each of those cells. If there are $`s`$ blocks, the maximal point mass of the native sum of all their weighted powers is at most

```math
                              (C_1e^{-D})^s.                            \tag{2}
```

Expose the blocks from highest index to lowest. In each embedding divide by the power at the beginning of the current cell, multiply by $`e^{Dz_i}`$, then take the real monomial coefficients of the unique degree-below-$`r`$ polynomial interpolating the transformed readings at $`z_i`$. The coefficients are real by conjugation. In these coordinates all possible contributions from earlier blocks lie in a fixed bounded box. Indeed each of their terms, after the exponential multiplication, interpolates $`e^{z(u-(q-1)D)}`$ with $`q\ge1`$ and $`0\le u\le1`$. Every divided difference of order at most $`r-1`$ is bounded by $`C_2(1+(q-1)D)^{r-1}e^{-\eta(q-1)D}`$ by the simplex integral. Summing over blocks, with at most $`r`$ terms and coefficient at most $`T`$ per block, and converting from Newton to monomial coefficients gives the bound. It holds also when some intervening blocks were omitted.

Jitter each discrete time in the current cell independently by a uniform amount in $`[0,h]`$. Its transformed sum changes by at most $`C_3 h(1+D)^r e^D=o(1)`$, by the same divided-difference bound applied to the time derivative of $`e^{(D+u)z}`$. The jittered joint density is bounded by a fixed constant since the retained discrete tuples have probability bounded below and $`hL\to1`$. In a retained mesh box the magnitude of the Jacobian of the map from times to transformed coefficients is

```math
                  l^r e^D\left|\prod_i z_i\right|\,|A_z(u)|
                                \ \ge\ c_1 e^D .
```

Each derivative column depends on its own time alone. The real Jacobian has constant nonzero sign on the box. The matrix of columns averaged along the individual segments between two tuples has determinant equal to the integral of that same signed determinant. It is invertible, proving injectivity on the box. Change of variables and the finite number of boxes bound the probability of reaching any prescribed translate of the enlarged earlier-contribution box by $`C_1e^{-D}`$. Every exact target requires this test to pass at every step of the exposure. Each conditional bound holds for any values of the already exposed higher blocks, proving (2).

The Haar mean squared modulus of the product of the restricted characteristic functions is their sum's collision probability, at most its maximal mass (2). At a witnessing frequency the squared product is at least $`(c^r/2)^{2s}`$. As in the one-embedding proof, fewer than $`bN`$ visits force one common cell offset and at least $`[1-(b+o(1))/(a-\epsilon')]\,\lfloor N/B\rfloor`$ bad blocks, with occupancy margin $`\epsilon'>0`$. The $`K(T+1)^{\lfloor N/B\rfloor}`$ possible templates cost $`o(Nh)`$ in their logarithm when the width tends to infinity for each source and then $`h\to0`$. Sending $`\epsilon'\downarrow0`$ proves a native lower rate bound $`(1-b/a-o(1))h`$ for each fixed $`b`$. Subdividing the possible occupancy fractions as in the single-embedding proof gives at its critical real tilt

```math
 L_\beta(h/a)=-h+o(h),\qquad
 L_\gamma(t)=\limsup_{N\to\infty}N^{-1}
                         \ln\mathbb E_{\rm Haar} e^{-tN_I}.              \tag{3}
```

Jensen supplies the lower bound in (3), since every single phase is Haar.

## Restoring the arguments and the original unit

At $`H_\delta>0`$ there are at most $`1/\delta`$ selected embeddings. Along a subsequence one can choose a power $`k`$ with $`kH\to0`$ for which all the selected arguments of $`\alpha^k`$ have size $`O(kH)`$ modulo $`2\pi`$. To recall the compactness argument, take a local Hausdorff limit of the closed groups $`\{(jH,j\theta):j\in\mathbf Z\}`$ in $`\mathbf R\times\mathbf T^r`$, with $`\theta`$ the argument vector in turns. Its projection is all of $`\mathbf R`$ by rounding $`t/H`$ and compactness of the torus. The closed subgroup theorem and countably many components give a one-parameter subgroup $`(t,tv)`$ in the limit. Approximating its points at $`t=1/m`$ with errors below $`t^2`$ and taking a diagonal subsequence gives the powers. [Power selection in the cosine problem](what-the-largest-expanding-conjugates-force-in-one-cosine-tail.md#choosing-the-power-and-restoring-its-exact-rate)

Set $`\beta=\alpha^k`$ and $`e=[\mathbf Q(\alpha):\mathbf Q(\beta)]`$. The selected embeddings form complete fibers of size $`e`$, because the selection uses only modulus. Their distinct images have total logarithmic modulus $`h=kH_\delta/e`$ and satisfy the compact normalized node conditions in (3). For any $`t\ge0`$,

```math
                   L_\alpha(t)\le(e/k)L_\beta(kt/e).                    \tag{4}
```

Indeed, split the sites into $`k`$ residue classes. Each cyclic interval of $`e`$ successive classes reads $`e`$ independent Haar lanes with base $`\beta`$. The multipliers of the classes are independent over $`\mathbf Q(\beta)`$ since they are consecutive powers of $`\alpha`$ up to a common scaling and individual factors of $`\beta`$ at a wrap. The additive groups they generate are a direct sum; restriction of Haar gives product Haar. Each class occurs in $`e`$ of the $`k`$ intervals. Apply Hölder to their exponential factors with equal exponents $`k`$ and inner tilt $`kt/e`$. Discarding fewer than $`k`$ last sites does not affect the limiting pressure for a fixed source and power.

Insert $`t=H_\delta/a`$ in (4) and use (3). Chernoff now gives the lower bound in (1) for native Haar and hence at the fixed-source prime limit. The subsequence choice is sufficient since it applies to every putative violating sequence. When the selected set is empty the lower bound follows from nonnegativity. The upper bound is the fixed-source construction mixing Haar with the character zero. [Entropy formula and mixture](the-lower-tail-rate-for-an-arc-at-reductions-of-a-unit.md#the-exact-rate-at-a-fixed-source)

## The finite prime width and the entropy of one phase

The same estimate holds directly for $`-n^{-1}\ln Q(b)`$ along moving reducing primes if $`d\ln(2n)=o(nH)`$. This version allows rational endpoints of $`I`$. Indeed couple all $`n`$ prime phases to native ones with maximum error $`o(1)`$, using the degree and width hypothesis in the lattice bound. Take a fixed closed arc of length $`a'<a`$ inside $`I`$ and then send $`a'\uparrow a`$. A prime deficit in $`I`$ forces a native deficit in the smaller arc. In the power selection above, $`kH\to0`$, $`e\le1/\delta`$ and $`h=kH_\delta/e`$. If the selected set is nonempty, $`H_\delta\ge\delta H`$, so $`k=o(n)`$ and a lane of length $`J=\lfloor n/k\rfloor`$ has $`Jh\to\infty`$. Apply the finite cell proof with $`D\to\infty`$ chosen slower than both $`\ln(1/h)`$ and $`Jh`$. Every error in the proof of (3) is then $`o(Jh)`$ in the unnormalized lane log moment. Use (4) in its finite form on $`kJ`$ sites. The last fewer than $`k`$ discarded positions can change the native exponential moment in log by at most $`kH_\delta/a'=o(nH)`$. This gives the lower rate at the original prime. The box construction gives the upper rate under the same width assumption. [Uniform phase coupling](prime-and-haar-frequencies-after-a-quiet-binary-prefix.md) · [Finite box estimate](the-lower-tail-rate-for-an-arc-at-reductions-of-a-unit.md#a-set-of-frequencies-with-a-quiet-prefix-and-a-spreading-suffix)

There is an entropy consequence. For any invariant probability $`\nu`$ on the character torus put $`q=\nu\{y:y(1)\in I\}`$. If $`q<b`$, the fixed-source formula gives $`h_\nu\le H-J_\alpha(b)`$. Thus along any sequence for which the selected conjugates capture asymptotically all of $`H`$, a subsequential weak limit $`\sigma`$ of the one-phase marginals satisfies

```math
                \sigma\ \ge\ \lambda\,m_{\mathbf T},\qquad
                 \lambda=\lim h_\nu/H,                                 \tag{5}
```

whenever the entropy ratios have a limit. Indeed, take closed arcs away from zero, with irrational ends and endpoints of zero $`\sigma`$-mass. If $`\sigma(I)/a<1`$, send $`b`$ down to this ratio times $`a`$ in (1). Otherwise the desired inequality already holds since $`\lambda\le1`$. These arcs determine the domination on the punctured circle by regularity, and Haar gives zero mass to the missing point. Formula (5) limits how far the phase distribution of an invariant measure of given entropy can depart from uniformity. It leaves open a uniform lower bound for $`H`$.
