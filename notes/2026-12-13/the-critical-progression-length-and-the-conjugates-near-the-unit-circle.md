# The critical progression length and the conjugates near the unit circle

At an eligible colliding prime-field input of width $a\ge20$ take the digit bound $L=4^a$ in the widened sumset on the original positions. Let $P$ be the longest homogeneous progression in that set, counted by its number of nonzero terms. Write $d$ for the degree recovered by rounding the base-two logarithm of the doubling ratio. The input lifts to a nontorsion unit $\alpha$ of degree $d<a$ with logarithmic Mahler measure $H$. Put $q=\lfloor a/d\rfloor$, $\eta_a=(2^{a-1}\sqrt a+1)/4^a$, and $t_\sigma=d|\ln|\sigma\alpha||$. Then
```math
 \frac P L\ \ge\ (1-\eta_a)e^{(q-1)H}
           \left(\prod_\sigma\sum_{j=0}^{q-1}e^{-jt_\sigma}\right)^{1/d}
 \ \ge\ (1-\eta_a)\frac{\sinh(qH)}{\sinh H}.                         \tag{1}
```
The quotient at $H=0$ is interpreted as $q$. The estimate controls the entire progression with one step. On the schedule $a=\lceil Cd\ln\ln(3d)\rceil$, **the critical constant $`C=1/H_*`$ works whenever $`H_*>0`$**, where $`H_*`$ is the infimum of the positive logarithmic measures of algebraic units. In particular a failure at a single qualifying input with $C=7$ forces $H<1/7$. The existence of a finite working constant remains open. [Fractional progression and prime transfer](how-long-an-arithmetic-progression-fits-in-one-widened-power-sumset.md#a-polynomial-digit-bound-from-one-doubling-count) · [Single width and the obstruction below the critical constant](a-logarithmic-progression-extension-at-one-width-per-dimension.md)

## Combining the gains from each complete power basis

Let $Z_b$ be the sum of the real line segments $[-\alpha^i,\alpha^i]$ for $0\le i<b$, in the real algebra of the order $\mathbb Z[\alpha]$. Normalize volume by declaring the power basis to have covolume one. The first $q$ complete power bases give
```math
 Z_a\supseteq \sum_{j=0}^{q-1}\alpha^{dj} Z_d,\qquad
 \frac{\mathrm{vol}(Z_a)}{2^d}\ge \prod_\sigma\left(\sum_{j=0}^{q-1}|\sigma\alpha|^{dj}\right).
```
The second inequality follows by successive symmetrization in each real embedding line and each conjugate complex plane. Replace each fiber parallel to the block by a centered interval or disk of equal volume in that block. Brunn–Minkowski within the block shows that the symmetrized sum contains the sum of the symmetrizations. The operation commutes with each power of $\alpha$, a similarity in each block. The initial block symmetries persist when later blocks are symmetrized. On the resulting body take the same point in each summand after undoing its independent block rotations. Their sum gives the image of that body under block scalings by the displayed sums of moduli. This proves the volume inequality, counting complex conjugates separately. [Simultaneous dilation inequality and full argument](../../research/lehmer-mahler-measure/adaptive-doubling-of-power-zonotopes.md#lower-bound-from-the-conjugate-moduli) · [Conlon and Lim, Theorem 3.1](https://arxiv.org/abs/2508.18586)

For $V=(2^{-d}\mathrm{vol}(Z_a))^{1/d}\ge1$, Minkowski's theorem followed by coefficient rounding gives $`P\ge\lfloor(L-\|f\|_1/2)V\rfloor`$, where $f$ is the minimal polynomial. The lift has $`\|f\|_1\le2^d\sqrt a`$, so $P/L\ge(1-\eta_a)V$. In the product lower bound for $V$, extract the last power at each expanding embedding. The combined contribution after taking the $`d`$th root is $e^{(q-1)H}$. The remaining factor is the first product of (1). The arithmetic mean of the $t_\sigma$ is $2H$ by the unit norm. Convexity of $t\mapsto\ln(\sum_{j<q}e^{-jt})$, whose second derivative is a variance, now gives the second inequality. The resulting function of $H$ is increasing for $H\ge0$. Pair opposite exponents in $\sinh(qH)/\sinh H=\sum_{j=0}^{q-1}e^{(q-1-2j)H}$.

## The boundary constants are attained

For every $C$ with $h=1/C\le\ln(6/5)$, suppose the lift has $H\ge h$ and $a=\lceil C d\ln\ln(3d)\rceil$. Since $d\ge2$, one has $q\ge2$. From $q>a/d-1$ at the lower bound $h$ one obtains
```math
 \frac{\sinh(qh)}{\sinh h}
   \ge e^{(a/d)h}\frac{1-e^{-2qh}}{e^{2h}-1}
   \ge e^{(a/d)h}(e^{-2h}+e^{-4h}).
```
Here $e^{-2h}+e^{-4h}\ge25/36+625/1296>1.17$, while $\eta_a<1/1000$. Since $e^{(a/d)h}\ge\ln(3d)>\lceil\ln d\rceil$, (1) proves $P\ge L\lceil\ln d\rceil$. The degree-ten example gives $`H_*<\ln(6/5)`$, so if $`H_*>0`$ the proof applies to every qualifying colliding input of width at least 20 for every $`C\ge1/H_*`$. Below that value even the endpoint version fails along unbounded exact widths. Thus any single failure at $C\ge1/\ln(6/5)$ implies failures at unbounded widths for the same $C$. More generally the critical bound $P\ge L\lceil e^{f(d)}\rceil$ at $`a=\lceil d f(d)/H_*\rceil`$ follows at all sufficiently large widths for every fixed positive $f(d)\to\infty$. [Sharp converse and qualifying prime reductions](a-logarithmic-progression-extension-at-one-width-per-dimension.md#reaching-the-width-equation-with-independent-residue-classes)

For the original test with variable $a/d$, the largest possible base $`e^{H_*}`$ also works. For $q\ge2$ and $`H_*>0`$, the preceding comparison at $`h=H_*`$ already gives $`P\ge L e^{(a/d)H_*}`$. If $q=1$, the independent-basis bound gives $P/L\ge(1-\eta_a)2^{(a-d)/d}$. Since $(a-d)/d\ge1/a$, $a\eta_a\to0$, and $`\ln2-H_*>0`$, this exceeds $`e^{(a-d)H_*/d}`$ uniformly for all large $a$. At $`H_*=0`$ the digit step one suffices. The same statements hold at digit bound $2^{a^2}$, where the rounding loss is smaller. [Original varying-ratio test and necessity](how-long-an-arithmetic-progression-fits-in-one-widened-power-sumset.md#taking-the-worst-input)

## What the near-circle conjugates contribute

If a proportion $\theta$ of the conjugates satisfy $t_\sigma\le A/q$, then the first inequality of (1) gives
```math
                 P/L\ge(1-\eta_a)e^{(q-1)H}(qe^{-A})^\theta .
```
Thus a failure at the scheduled width, with $k=\lceil\ln d\rceil$, forces
```math
               (q-1)H<\ln k-\theta\ln q+A\theta-\ln(1-\eta_a).
```
For fixed $C,A$, this subtracts $\theta\ln\ln\ln d/(C\ln\ln d)$ from the upper cutoff $1/C$ up to $O_{C,A}(1/\ln\ln d)$. The count includes all unit-circle conjugates with $A=0$. For example, at a Salem lift it includes $d-2$ of the $d$ conjugates.

There is an exact second term at every fixed source. Take a fixed nontorsion unit $\gamma$ of degree $d_0$, let $H_0=\ln M(\gamma)$ and let $\theta_0$ be its fraction of unit-circle conjugates. On a lane of $r$ powers of $\gamma$ take integer digits in $[-L,L]$, with $L$ sufficiently large in terms of $\gamma$. Then
```math
                 P_{r,L}/L\asymp_\gamma r^{\theta_0} e^{rH_0/d_0}.
```
For the lower bound use the complete-basis product before Jensen at $q=\lfloor r/d_0\rfloor$. Each neutral factor contributes $q$ and all other residual factors are at least one. For the upper bound, a nonzero integer step $w$ with its endpoint $Tw$ in the set satisfies
```math
 T/L\le\left(\prod_\sigma\sum_{j=0}^{r-1}|\sigma\gamma|^j\right)^{1/d_0}
```
by the norm of $w$. At each fixed nonneutral place the geometric series is at most a constant times its largest term. This proves the two-sided estimate for $r\ge d_0$. Smaller positive widths are absorbed into the constants.

Consequently, on the full-degree radical inputs of degree $d_l=l d_0$ used to reach $a_l=\lceil C d_l f(d_l)\rceil$, the measurable progression length satisfies
```math
            \ln(P/L)=C H_0 f(d_l)+\theta_0\ln f(d_l)+O_{\gamma,C}(1).
```
Indeed the longest progression in the independent product equals that on the longest lane, of length $r=\lceil a_l/l\rceil=C d_0 f(d_l)+O(1)$. The same norm-transfer argument applies to the varying radical at the specified prime widths. Thus the proportion of neutral conjugates can be recovered as the second logarithmic coefficient for each fixed radical family.

## A certificate from the multiplicative order at the given prime

Let $r$ be the multiplicative order of $x$. On the prescribed schedule write $h=1/C\le\ln(6/5)$ and $k=\lceil\ln d\rceil$. The following number uses only $p,r,d$ and integer cyclotomic polynomials:
```math
 u=\max\left(0,\max_{s\mid r}
          \frac{2\ln p-d\ln\|\Phi_s\|_1}{(r/s)\varphi(s)}\right).
```
The factor for $s=1$ uses $\Phi_1(T)=T-1$. If $u\ge h$ or if $(1-\eta_a)\sinh(qu)/\sinh(u)\ge k$, then the full $Lk$-term progression exists.

Indeed a failure would give $H<h$. Smyth's theorem makes the irreducible lift $f$ reciprocal since $6/5$ is below the least measure of a nonreciprocal algebraic unit. Hence $x$ and $x^{-1}$ are distinct roots of $f$ modulo $p$, both of order $r$. For every divisor $s$ of $r$, the cyclotomic test polynomial $G_s(T)=\Phi_s(T^{r/s})$ vanishes at both roots. The resultant of $f,G_s$ is therefore a nonzero multiple of $p^2$, by the kernel of the corresponding integer multiplication matrix modulo $p$. Bounding its archimedean absolute value by $`\|\Phi_s\|_1^d e^{(r/s)\varphi(s)H}`$ gives $H\ge u$. Monotonicity in (1) proves the certificate. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Cyclotomic resultant and coefficient bound](totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md#a-resultant-at-the-actual-order)

More explicitly, set $B_h=-\ln(e^{2h}-1)>0$. Along every sequence of failures with $d\to\infty$,
```math
 \liminf\ \ln\ln d\left(\frac{\varphi(r)}{2C\ln p}-1\right)\ge B_h .
```
To see this, it suffices to consider a subsequence on which the displayed expression is bounded above. Then $\varphi(r)=O(\ln p)$. The coefficient bound $`\ln\|\Phi_r\|_1=r^{o(1)}`$, the elementary bound $r\le2\varphi(r)^2$, and $d<a\le\log_2\lceil\log_2 p\rceil$ show that $`d\ln\|\Phi_r\|_1=o(\ln p/\ln\ln d)`$. The resultant at $s=r$ and $H<h$ give $H=h+O(1/\ln\ln d)$. Since $q\to\infty$, (1) and failure imply
```math
 \ln k>\ln(1-\eta_a)+(q+1)H+\ln(1-e^{-2qH})-\ln(e^{2H}-1)
         \ge C H\ln\ln(3d)+B_h+o(1).
```
Substitute $\ln k=\ln\ln d+o(1)$ and the resultant lower bound on $H$ to obtain the claim. In particular at $C=7$, every sufficiently large qualifying input with $\varphi(r)\le14\ln p$ passes. This is a restriction on the order of a possible failure that can be tested before lifting the input.
