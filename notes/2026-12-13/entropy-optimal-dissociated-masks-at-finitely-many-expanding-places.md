# Entropy-optimal dissociated masks at finitely many expanding places

For a nontorsion algebraic unit $\alpha$, let $r_N(\alpha)$ be the largest number of its first $N$ powers one can retain with **all** ordinary binary subset sums distinct, including the empty sum. Write $b_1(\alpha)=\lim_{N\to\infty}r_N(\alpha)/N$. This limit is the infimum of the ratios by restriction to consecutive intervals and subadditivity. For a fixed finite selection of expanding real conjugates and nonreal conjugate pairs, let $`H_*`$ be the sum of their logarithmic moduli, counting both members of every pair. As the largest selected logarithmic modulus $h$ tends to zero along any sequence of such units,
```math
                 \liminf\frac{b_1(\alpha)}{H_*}\ge\frac1{\ln 2}.             \tag{1}
```
The total degree, arguments and relative radial separations may vary. If $`H_*=(1-o(1))\ln M(\alpha)`$, the reverse inequality $b_1(\alpha)\le\ln M(\alpha)/\ln2$ gives the asymptotic equality. Thus ordinary subsets supported on a single periodic mask already attain the leading endpoint exponent in this regime. The upper bound follows from the embedding box: $r$ retained positions give $2^r$ distinct points among the $O_\alpha((N+1)^{\deg\alpha}M(\alpha)^N)$ possible native readings. The existence of a uniform positive lower bound for $b_1$ over all nontorsion units remains open. [Native dissociation and the embedding bound](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md)

## Assigning an exponent length to each direction

Pass to any subsequence realizing the lower limit and then to a further one on which each selected logarithmic modulus divided by $h$ has a limit $c$. Discard the places with $c=0$. Their combined contribution is $`o(H_*)`$ since their number is bounded and $`H_*\ge h`$. List the remaining real coordinate rates as $c_1\ge\cdots\ge c_D>0$, with two entries for each nonreal pair. The normalized power-orbit lemma supplies smooth arcs $\gamma_i(s)$, $1\le i\le D$, near $s=0$. Their centers $C_i=\gamma_i(0)$ form a basis, and their tangent vectors $v_i=\gamma_i'(0)$ form another basis. Points at distinct rescaled times on these arcs are simultaneously approximated by actual powers in a fixed bounded time interval, after an invertible linear change in each group of equal limiting rates. In these coordinates a shift backward by a period contracts each group at its rate $c$, with a polynomial factor in the rescaled period. [Limiting curves and the backward estimate](limiting-curves-of-powers-with-coalescing-expanding-conjugates.md)

Form the matrix with columns $v_1,\ldots,v_D$. For column $i$ let $r_i$ be the first row prefix on which the column is independent of its predecessors. Independence persists when more rows are included. For each row prefix of length $r$ there are exactly $r$ such independent columns in the left-to-right elimination, since those rows have rank $r$. Thus the $r_i$ permute $1,\ldots,D$. Assign direction $i$ the rate $p_i=c_{r_i}$. For each threshold $c$ among the rates, the columns with $p_i\ge c$ are linearly independent after projection onto the rows with rate at least $c$. Since there are finitely many thresholds, some $\sigma>0$ satisfies
```math
 \left\|\mathop{\mathrm{proj}}_{c_r\ge c}\sum_{p_i\ge c} a_i v_i\right\|_\infty
             \ge \sigma\max_{p_i\ge c}|a_i|
```
at every threshold. These constants depend on the limiting arcs and need only be positive.

## Geometric displacements along the arcs

Fix $q>2$. On arc $i$ take samples with small positive parameters
```math
                    s_{ij}=\tau_i q^{-j},\qquad 1\le j\le m_i,\qquad
                    m_i=\lfloor T p_i/\ln q\rfloor .
```
Here $T$ will tend to infinity. Choose $\tau_i$ from a common small interval bounded away from zero so that all rescaled times of distinct samples are distinct. Each prohibited equality between samples from different arcs is one affine condition on the $\tau_i$, and there are only countably many even allowing all $j$. Within an arc the times are automatically distinct.

For small $\tau_i$ write $\gamma_i(s)=C_i+s v_i+E_i(s)$ with $`\|E_i(s)\|_\infty\le\varepsilon s`$. Two different subsets of the samples have a difference with coefficients $`d_{ij}\in\{-1,0,1\}`$. Write $k_i=\sum_j d_{ij}$. If some $k_i\ne0$, the vector $\sum_i k_i C_i$ has norm bounded below by a fixed positive constant, since the centers form a basis and the $k_i$ are integers. The sum of the displacements from the centers is $O(\sum_i\tau_i/(q-1))$, independently of $T$. Shrinking the initial interval for $\tau_i$ makes this difference bounded away from zero.

If the counts $k_i$ are all zero, call a lane active when some $d_{ij}\ne0$. In every active lane let $s_i$ be the largest changed parameter and $a_i=\sum_j d_{ij}s_{ij}$. The smaller parameters have sum at most $s_i/(q-1)$, hence
```math
       |a_i|\ge \left(1-\frac1{q-1}\right)s_i,\qquad
       \left\|\sum_j d_{ij}E_i(s_{ij})\right\|_\infty
                  \le \varepsilon\frac q{q-2}|a_i|.
```
Let $p$ be the least assigned rate among the active lanes. Project onto rows with rates at least $p$, and choose $\varepsilon$ with $D\varepsilon q/(q-2)<\sigma/2$. The projected difference then has norm at least $(\sigma/2)\max_i|a_i|$. Some active lane has $p_i=p$ and its largest changed parameter satisfies $s_i\ge\tau_iq^{-m_i}\ge\tau_i e^{-pT}$.

Thus for all sufficiently large $T$ every two distinct subsets differ in some coordinate of rate $c_r$ by at least $\kappa e^{-c_r T}$, for a constant $\kappa>0$ independent of $T$. In the case of unequal counts use the fixed lower bound and $c_D>0$. In the case of equal counts the coordinate obtained has $c_r\ge p$, so a lower bound with $e^{-pT}$ suffices.

## Periodic repetition on the original positions

Fix a large $T$ first. Approximate all the finitely many samples simultaneously by distinct powers so closely that the total digit error in each coordinate is below $\kappa e^{-c_r T}/4$. The resulting within-block differences retain more than half the stated separation. The rescaled times of all samples are bounded independently of $T$. Choose an integer period $g$ with $hg\to T+C\ln(2+T)$ along the source sequence. The backward estimate in the orbit lemma, and $\sum_i m_i=O(T)$, ensure with a fixed sufficiently large $C$ that the difference contributed by *all* preceding periods in current-block coordinates is below $\kappa e^{-c_r T}/4$ in each row. Indeed coordinates of rate $c$ admit the bound $O(T(1+hg)^{d_c-1}e^{-c h g})$ in the fixed-period limit. For large $T$ the period exceeds the extent of the block.

Repeat the selected positions every $g$ original exponents. If two finite binary words on this periodic set differed, consider their latest differing block and divide all readings at each embedding by its starting power before applying the normalizing linear maps. The within-block difference exceeds the earlier contribution in some coordinate, so the sums are distinct. Translation gives the same conclusion for finite subsets anywhere on the extended periodic set. Its density is $\sum_i m_i/g$. Since $`H_*/h\to\sum_i p_i`$, first taking the lower limit along the source sequence yields
```math
       \liminf \frac{b_1(\alpha)}{H_*}
           \ge\frac{\sum_i\lfloor T p_i/\ln q\rfloor}
                     {(T+C\ln(2+T))\sum_i p_i}.
```
Let $T\to\infty$ and then $q\downarrow2$ to obtain (1). The same estimate holds with the selected contracting places and the absolute values of their logarithmic radii, by reversing each finite power list and applying the result to $\alpha^{-1}$.

For a fixed source and a prime reduction $x$, every binary difference $W(\alpha)\ne0$ from a prefix of width $a$ has nonzero integral norm of absolute value at most $a^{\deg\alpha}M(\alpha)^{a-1}$. If $a\to\infty$ and $a=o(\ln p)$ this is eventually less than $p$. Hence the complete binary equality partition, including the largest dissociated mask, agrees at every sufficiently large reducing prime with that at the native unit. For $M(\alpha)<2$ the same applies at $a=\lceil\log_2p\rceil$. These prime limits are taken for each fixed source first. In particular on these residue lists the retained positions give the stated number of distinct ordinary subset sums with no multiplicity allowance.
