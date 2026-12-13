# The largest norm of a signed witness between two prime cycles

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, with degree $d$ and logarithmic Mahler measure $H$. For $F(T)=\sum_{j<n}a_j T^j$ put $R_P(F)=\prod_{P(\gamma)=0}|F(\gamma)|$. For an integer word this is the absolute resultant. A signed word separating the primary and secondary cycles at a root of $P$ modulo $q$ must satisfy $R_P(F)\ge q$, since its native evaluation is nonzero. [Two-prime test](when-one-pair-of-binary-words-separates-two-prime-cycles.md)

## A degree-uniform upper bound

Fix any height ceiling $H_0$. For $H\le H_0$, $2\le d\le\ln n$ and every complex coefficient word,
```math
 R_P(F)\le e^{(n-1)H}
  \left(\sqrt{n/d}\,\|a\|_2\right)^d
  \exp\!\left[O_{H_0}\!\left(\frac{d\ln(2d)}{\ln n}\right)+o(1)\right].        \tag{1}
```
The little-oh is uniform as $n\to\infty$. In particular, at the selected inputs the least prime reproducing the whole binary partition is at most
```math
       2 e^{(n-1)H}(n/\sqrt d)^d
         \exp\!\left[O\!\left(\frac{d\ln(2d)}{\ln n}\right)+o(1)\right].        \tag{2}
```
The earlier dyadic prime existence theorem applies at the right side without the factor two. This threshold is at least $n^d$ at all large selected widths because $1/H\ll(1+d)^2$. If the secondary prime exceeds the bound for $R_P(F)$ in (1) with $`\|a\|_2=\sqrt{k}`$, every separating witness must use more than $k$ positions. These estimates retain the factor $e^{(n-1)H}$.

Write $l=\ln n$, $\eta=l^6/n$, and $\delta=l^9/n$. Normalize the evaluation row at $\gamma$ by setting $v_\gamma=(\gamma^j/\max(1,|\gamma|^{n-1}))_{0\le j<n}$. A root is called near the unit circle here when $|\ln|\gamma||\le\eta$. For all other roots a geometric series gives $`\|v_\gamma\|_2^2\le1/(1-e^{-2\eta})=O(n/l^6)`$.

Join two near roots when their unit arguments have chord distance at most $\delta$. For each connected component $C$, put $k_C=|C|$. The complex distances of all pairs in the same component are $O(d\delta)$ by the triangle inequality and the radial cutoff. Put $J=\sum_C k_C(k_C-1)/2$. Then
```math
 J\big[\ln n-O(\ln\ln n)\big]
      \le \tfrac d2\ln d+(d-1)H+o(1).                                  \tag{3}
```
Indeed the Vandermonde determinant on all roots has magnitude $`|\mathop{\mathrm{disc}}P|^{1/2}\ge1`$. In the rows of one near component, replace the evaluations at nodes $z_0,\ldots,z_{k_C-1}$ successively by their divided differences at $z_0,\ldots,z_j$ for $0\le j<k_C$. The determinant of the original rows is the transformed determinant times $\prod_{i<j}(z_j-z_i)$ block by block. The divided difference of $T^t$ of order $j$ is zero if $t<j$, and otherwise is the complete homogeneous polynomial of degree $t-j$ in these nodes. Its magnitude is at most $\binom tj e^{d\eta}\le d^j e^{d\eta}$. This identity follows by taking the coefficient of $s^{t-j}$ in $\prod_{i\le j}(1-z_i s)^{-1}$, or by divided-difference induction. For far roots the untransformed row has norm at most $\sqrt d\max(1,|\gamma|^{d-1})$. Hadamard therefore gives
```math
        1\le d^{d/2} e^{(d-1)H+d^2\eta}(C d^2\delta)^J.
```
Here $d^2\eta=o(1)$ and $C d^2\delta\le C l^{11}/n$, which prove (3).

Give every near row $v_\gamma$ the additional weight $k_C^{-1/2}$, and assign unit weight to far rows. On the near rows the diagonal Gram blocks have operator norm at most their traces, each at most $n$. Inner products between distinct blocks are $O(1/\delta)$ before the extra weighting. Indeed the normalized geometric weights at the successive powers form a monotone real sequence in $[0,1]$, whose Fourier sum at angular difference $\theta$ is $O(1/|1-e^{i\theta}|)$ by partial summation. The matrix of off-block terms has operator norm $O(d/\delta)$ by its maximum absolute row sum. On coefficient space the far rows add a positive operator of norm $O(dn/l^6)$ by the sum of their squared row norms. Thus the sum of squared weighted evaluations is bounded by $`n(1+O(d/l^6))\|a\|_2^2`$. Arithmetic-geometric mean on all $d$ rows now yields
```math
 R_P(F)\le e^{(n-1)H}
      (\sqrt{n/d}\,\|a\|_2)^d
      \exp[O(d^2/l^6)]\prod_C k_C^{k_C/2}.
```
Since $\ln k\le (k-1)\ln2$ for integers $k\ge1$, the log of the last factor is at most $(\ln2)J$. Equation (3) proves (1). This argument uses all embeddings, including reciprocal pairs and conjugates with unequal moduli.

## A sharp threshold for the size of signed resultants at a fixed Salem number

For a fixed Salem number $\beta$ of degree $2s+2$, let $A_{n,k}$ be the maximum of $R_P(F)$ over $`a_j\in\{-1,0,1\}`$ with at most $k$ nonzeros. Let $\Theta_1,\ldots,\Theta_s$ be independent uniform angles, $W_s=\sum_{i=1}^s\cos\Theta_i$, and let $t_\rho$ be the upper $\rho$ quantile of $|W_s|$ for $0<\rho\le1$, taking $t_1=0$. Put
```math
       D_s(\rho)=s^{-1}\mathbb E\big[|W_s|\,\mathbf1_{|W_s|\ge t_\rho}\big].
```
For every $k/n\to\rho>0$,
```math
       A_{n,k}\sim \frac{\beta^{n+1}}{(\beta-1)^2}\,
                      n^{2s}D_s(\rho)^{2s}.                              \tag{4}
```
At a fixed positive density, no change of the signs or positions improves this leading constant. For unrestricted signed words $D_s(1)\sim1/\sqrt{\pi s}$ as $s\to\infty$, by the central limit theorem and uniform integrability of $W_s/\sqrt s$ from its second moment. The width tends to infinity at each fixed source in (4).

Choose one root $z_i$ from each neutral conjugate pair. Their arguments in turns are rationally independent with one. If $\prod_i z_i^{m_i}$ is torsion, apply a normal-closure automorphism sending $z_j$ to $\beta$. The only other root whose image has modulus different from one is $z_j^{-1}$, which is absent from the chosen list. Absolute values give $\beta^{m_j}=1$, hence $m_j=0$ for every $j$. Consequently the vectors $(z_i^j)_i$ are equidistributed on the full torus by geometric summation of every nontrivial integral character and trigonometric approximation.

For any phases $\phi_i$ one has the scalar projections $w_j(\phi)=\sum_i\Re(e^{-i\phi_i} z_i^j)$. Align each phase with $F(z_i)$, giving $\sum_i |F(z_i)|=\sum_j a_j w_j(\phi)$. This is bounded by the sum of the $k$ largest $|w_j(\phi)|$. For any fixed $t\ge0$ this sum is at most $kt+\sum_{j<n}(|w_j(\phi)|-t)_+$. Equidistribution at $t=t_\rho$ evaluates the divided-by-$`n`$ limit uniformly in $\phi$, by compactness and equicontinuity in $\phi$. The bound is $sD_s(\rho)+o(1)$ after this division, since the law of $|W_s|$ has no atoms. Arithmetic-geometric mean bounds the product of the neutral moduli squared. The two real factors are at most $(\sum_{j<n}\beta^j)(\sum_{j<n}\beta^{-j})\sim\beta^{n+1}/(\beta-1)^2$.

To attain the bound, put $+1$ at the first and last $b_n$ positions where $b_n\to\infty$, $b_n=o(n)$. In the middle start with $`a_j=\mathop{\mathrm{sign}}(w_j(0))\mathbf1_{|w_j(0)|\ge t_\rho}`$. The real factors have their optimal equivalents independently of these middle signs. Equidistribution gives $(\rho+o(1))n$ occupied positions. Trim any excess above $k$ from the middle, changing $o(n)$ positions. Each limit $n^{-1}F(z_i)$ equals $D_s(\rho)$: sign reversal of the imaginary coordinate cancels its imaginary part, while permutation symmetry makes the $s$ real parts equal and their sum equals $sD_s(\rho)$. This proves (4).

If $k\to\infty$ and $k/n\to0$, there is instead the equivalent
```math
               A_{n,k}\sim\frac{\beta^{n+1}}{(\beta-1)^2}\,k^{2s}.       \tag{5}
```
The real estimates and $|F(z_i)|\le k$ give the upper bound. Put $b_n=\lfloor\sqrt k\rfloor$ ones at each end. Choose $k-2b_n$ ones in the middle where all $z_i^j$ are nearly one. Every fixed open neighborhood of the identity has positive limiting frequency, and $k/n\to0$, so the radius can be taken to zero sufficiently slowly. Then $F(z_i)/k\to1$ simultaneously. The real estimates are attained as above. Equations (4) and (5) give the largest possible size of an integer whose divisors can witness a secondary collision. Establishing a prime divisor of size $\exp(cn)$ at infinitely many of the selected sources is still open.

For a quartic Salem number $s=1$, integrating over the two arcs where $|\cos\theta|$ is largest gives $D_1(\rho)=2\sin(\pi\rho/2)/\pi$. In particular the unrestricted neutral factor in (4) is $4n^2/\pi^2$. At half occupancy it is $2n^2/\pi^2$.
