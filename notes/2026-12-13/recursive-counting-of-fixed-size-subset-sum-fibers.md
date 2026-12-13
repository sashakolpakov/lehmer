# Counting the common subsets in a pair of equal sums

Let $p$ be prime. For $x\in\mathbb F_p^\times$ read the first $m$ powers $1,x,\ldots,x^{m-1}$. At a residue $y$, let $U_x(y)$ be the sum of $2^{-|S|}$ over the nonempty subsets of positions whose powers sum to $y$. There is an absolute constant $C$ such that, for all sufficiently large $m$, at most $C2^{18m/25}$ multipliers at any one prime fail the bound
```math
               \max_y U_x(y)\le \tfrac12+m2^{-m/1500}.
```
Every list has a singleton contributing $1/2$, so the limiting constant is sharp. In particular, for $m=\lceil\log_2p\rceil$ the whole prefix passes the cap of one outside $O(p^{18/25})$ multipliers. At $m=\lfloor c\log_2p\rfloor$ and fixed $c<25/18$, all but $o(p)$ multipliers give at least $(3/2)^m-1$ distinct nonempty subset sums. These conclusions permit exceptional multipliers of large order.

## Maximum multiplicities in fixed-size layers

Write $M_t(x)$ for the largest, over residues $y$, number of $t$-element subsets with sum $y$. Complementation pairs the fibers at $t$ with the fibers at $m-t$, so $M_t=M_{m-t}$. Put $b=274/4000$. Apart from the stated exceptions, at all $bm\le t\le m/2$ we have
```math
                          M_t(x)\le 2^{t-m/1500}.
```
At any one residue there is also at most one representation of size strictly below $bm$, across all these sizes combined. Indeed, two would give a nonzero signed polynomial relation on at most $2bm$ sites. The number of multipliers having any such relation is at most $m(m+1)2^{m(h(2b)+2b)}$, where $h$ denotes binary entropy in bits. Each nonzero signed polynomial has degree less than $m$ and hence fewer than $m$ roots. The inequality $h(2b)+2b<0.719$ is checked below. The single small nonempty word contributes at most $1/2$. The remaining sizes up through $m/2$ contribute at most $2^{-m/1500}$ per size. Above $m/2$ use complementation and the stronger decay of the original weight. This proves the opening bound once the fixed-size estimate is established.

## Induction using the common part of two words

For $0<u\le1/2$ assign a number $g(u)\ge0$ constant on each of finitely many intervals, with $g(u)=0$ below $b$. Discard the multipliers with short relations. For any remaining multiplier with $M_t(x)>2^{m g(t/m)}$ somewhere, choose the least such $t\le m/2$, put $u=t/m$, and choose a fiber $\mathcal F$ of $M=M_t(x)$ words at this layer.

Write $N=\binom mt$. For $q< u$ with $h(q)>h(u)-g(u)$ by a fixed positive margin, form the two-block family of words whose block densities are $q$ and $1-q$, up to integer rounding, with the prescribed total $t$. Its size is $2^{mh(q)+O(\log m)}$, and every subfamily has mean pair distance at most $2mq(1-q)+O(1)$. Sampling a coordinate permutation of the blocks gives some Hamming distance $2k\le2mq(1-q)+O(1)$ at which the fiber has at least
```math
 \frac{1}{2m(m+1)}\left(\frac{M}{N}\right)^2
       \binom m{2k}\binom{2k}{k}\binom{m-2k}{t-k}
```
ordered pairs of distinct words. One can also use the full $t$-layer with distance cutoff $2mu(1-u)+1$ whenever $M\ge2(m+1)$. These estimates hold for any fiber on the layer. [Sampling proof and the choice of the two blocks](sampling-close-pairs-in-a-heavy-subset-sum-fiber.md#relative-density-at-a-closer-distance)

Put $w=k/m$. The discarded signed relations ensure $w>b$. For each contributing pair of words the signed difference specifies its $k$ positive sites and $k$ negative sites. At a fixed $x$ and the chosen endpoint, the possible common parts all have size $t-k$ and the same sum, so their number is at most $M_{t-k}(x)\le 2^{mg(u-w)}$ by the earlier layers. This bound is valid even though the common parts must avoid the signed difference. Summing over multipliers assigned the same $t,k$ counts each signed polynomial at fewer than $m$ roots. The two binomial factors choosing its signed support cancel against those in the pair lower bound. The number of assigned multipliers is therefore at most a polynomial in $m$ times two to the power
```math
 m\left[
 2h(u)-2g(u)+g(u-w)-
 (1-2w)h\!\left(\frac{u-w}{1-2w}\right)
 \right].
```
Here we used $\binom ns\ge 2^{nh(s/n)}/(n+1)$ for the common-part binomial coefficient. At a zero remaining length its contribution to the exponent is zero by continuity. Bounding this expression by $0.719m$ for all allowed $t,k$ proves the count, since there are at most $m^2$ assignments and the polynomial factor is absorbed in $2^{0.720m}$.

## Finite certificate of the exponent

The grid has denominator $L=4000$. In the bin with $i=\lfloor Lu\rfloor$ write $g_i=g(u)$, including the singleton bin at $u=1/2$. Use $g_i=0$ for $i<274$. For the distance bin $j=\lfloor Lw\rfloor\ge274$, the bin of $u-w$ lies between $\max(0,i-j-1)$ and $\min(i+1,L/2)-j$. These indices are already treated. To bound the subtracted entropy, write
```math
 \Psi(u,w)=(1-2w)h((u-w)/(1-2w)).
```
It increases in $u$ for $w\le u\le1/2$. It decreases in $w$, since its derivative there is $\log_2((u-w)(1-u-w)/(1-2w)^2)$. Use $\Psi(i/L,(j+1)/L)$ as a lower bound when $j+1<i$, and zero otherwise.

The verifier selects $g_i$ in increasing order of $i$. Given a trial value it chooses the least grid point $q$ whose lower entropy bound exceeds the bin's upper bound on $h(u)-g_i$ by $1/5000$. If $q\ge i/L$ it uses the full layer with the bin's upper endpoint in the distance bound instead. It tests all distance bins through $\lfloor Lq(1-q)\rfloor+1$ to allow for rounding. Every profile value in the tested bins is positive, so the full layer has enough words whenever that choice is used. All block sizes and entropy margins in the two-block case are uniform in a bin, and there are finitely many bins.

Every comparison uses integers. For each integer $s$ the bit length of $s^{8192}$ gives the integer part of $8192\log_2s$. This encloses $s\log_2 s$ and all binary entropies needed by the grid. The verifier certifies the incidence bound in every bin and proves that the least value of $i/L-g_i$ over the 1,727 tested bins is at least $26420/32768000>1/1500$. The fixed-size bound follows. [Integer certificate](verify_recursive_layer_profile.py)
