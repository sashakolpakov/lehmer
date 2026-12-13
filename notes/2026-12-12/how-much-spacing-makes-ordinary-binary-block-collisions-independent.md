# How much spacing makes ordinary binary block collisions independent

Fix a nontorsion algebraic unit $y$ of degree $d$. Write $H=\ln M(y)>0$, and let $u$ count the conjugates on the unit circle, counting a complex pair twice. Let $S_m$ be the subset sums of $1,y,\ldots,y^{m-1}$. For independent fair bits, write $\rho_m$ for the probability that two independent words give the same sum. Put $v=\lim_m -m^{-1}\ln\rho_m$. All constants with subscript $y$ can depend on the unit.

Use $k$ ordinary blocks of $m$ bits with $g$ unused sites between adjacent blocks. Write $R_k(m,g)$ for the collision probability when all $km$ bits are independent and fair. For $G=e^{gH}m^{-u/2}\ge1$,
```math
  1\ \le\ \frac{R_k(m,g)}{\rho_m^k}\ \le
       \ \left(1+C_y e^{-c_y G^{2/d}}\right)^{k-1} .                 \tag{1}
```
This holds for every $k$ with the same constants. Filling the unused sites gives the ordinary support lower bound
```math
 |S_{km+(k-1)g}|\ \ge
      \ \rho_m^{-k}\left(1+C_y e^{-c_y G^{2/d}}\right)^{-(k-1)} .
```
In particular, as $gH-(u/2)\ln m\to+\infty$, the extra collision entropy lost per boundary tends to zero. If $k$ varies, the stronger condition $gH-(u/2)\ln m-(d/2)\ln\ln(k+2)\to+\infty$ makes the whole ratio tend to one. Conditional on a collision, the probability that all $k$ corresponding block sums agree then tends to one. For Salem numbers below the plastic number, making every distinct tuple of block sums distinguishable already requires $gH\ge u\ln m+O_y(1)$ for two blocks. [Exact spacer for block supports](../../solved-conjectures/research/lehmer-mahler-measure/independent-binary-blocks-and-the-saturation-width-at-salem-primes.md)

The finite-width error in the ordinary fair collision exponent satisfies
```math
           0\le -\ln\rho_m-mv\le\frac{uv}{2H}\ln m+O_y(1).          \tag{2}
```
In fact $-\ln\rho_m$ is subadditive by independent block matches. Filling unused sites convolves the endpoint law with a probability measure and decreases its collision probability. Take logarithms in (1), divide by $k$ and pass to the limit with $g=\lceil u\ln m/(2H)\rceil$. This proves (2). When $u>0$ and $v<H$, it also gives $\rho_m/(m^{-u/2}e^{-mv})\to\infty$. The degree and constants in (1) and (2) leave open a uniform positive lower bound for $v$.

## A conditional variance bound for fair differences

Let $D_i$ be independent differences of two fair bits, with probabilities $1/4,1/2,1/4$ at $-1,0,1$. In any finitely generated abelian group take fixed sites $s_i$, write $W=\sum_i D_i s_i$ and $\rho=\Pr(W=0)$. For all real $c_i$, all real $t$ and all targets $w$,
```math
  \mathbb E\left[e^{t\sum_i c_iD_i}{\bf1}_{W=w}\right]
                  \le \rho\prod_i\cosh(tc_i).                        \tag{3}
```
In Fourier inversion the modulus of each tilted factor at angle $\theta_i$ is $(\cosh(tc_i)+\cos\theta_i)/2$. Expand each factor as $(1+\cos\theta_i)/2+(\cosh(tc_i)-1)/2$. Upon removing $j$ sites the remaining return probability is at most $2^j\rho$, since every removed digit can equal zero. Integration and expansion prove (3). For $w=0$ symmetry and comparison of the quadratic Taylor coefficients give
```math
       \mathop{\mathrm{Var}}\left(\sum_i c_iD_i\mid W=0\right)
                    \le\sum_i c_i^2 .
```

Let $\nu_m(w)=\Pr(\sum_{i<m}D_i y^i=w)$ and $B_{\sigma,m}^2=\sum_{i<m}|\sigma y|^{2i}$. Use in (3) the real linear functional given by the projection at $\sigma$ onto the direction of $\sigma w$. Optimizing $t$ yields $\nu_m(w)/\rho_m\le\exp(-|\sigma w|^2/(2 B_{\sigma,m}^2))$. The maximum over the places dominates their mean, hence
```math
 \frac{\nu_m(w)}{\rho_m}
 \le \exp\left[-\frac{1}{2d}\sum_\sigma
                         \frac{|\sigma w|^2}{B_{\sigma,m}^2}\right].  \tag{4}
```

## Summing the intermediate carries

Set $L=m+g$ and $O=\mathbb Z[y]$. A zero sum of block differences $w_0,\ldots,w_{k-1}$ is uniquely described by carries $z_0=z_k=0$, $z_i\in O$, with $w_i=y^Lz_{i+1}-z_i$. Indeed $z_i$ is the prefix sum divided by $y^{iL}$, and $y$ is a unit of $O$. At a conjugate of modulus $r\ne1$, the reverse triangle inequality for the two shifted vectors of consecutive carries gives
```math
 \sum_{i=0}^{k-1}\frac{|(\sigma y)^L\sigma z_{i+1}-\sigma z_i|^2}
                            {B_{\sigma,m}^2}
 \ge\frac{(r^L-1)^2}{B_{\sigma,m}^2}
                           \sum_{i=1}^{k-1}|\sigma z_i|^2 .
```
The coefficient is $\gg_y 1$ for $r<1$ and $\gg_y r^{2g}$ for $r>1$. At $r=1$ retain the increments with denominator $m$. For each $1\le i<k$, assign the increment from $z_{i-1}$ to $z_i$ to the variable $z_i$, and drop the last nonnegative increment. For fixed $z_{i-1}$ the resulting weight of $z_i$ is a translated Gaussian on the embedding lattice of $O$. Its radii are $1$ at the contracting places, $r^{-g}$ at the expanding places and $\sqrt m$ at the neutral places. The translation occurs only in the neutral coordinates. By Poisson summation this Gaussian lattice sum is largest when centered at zero, since all Fourier coefficients of the Gaussian are positive.

The product of the radii over all embeddings is $1/G$. The absolute norm of a nonzero algebraic integer is at least one, so every nonzero lattice vector in coordinates scaled by those radii has length at least $c_y G^{1/d}$. Packing disjoint balls and summing over successive annuli bounds the contribution of all nonzero vectors by $C_y\exp(-c_yG^{2/d})$ for $G\ge1$. Apply this bound successively when summing over $z_{k-1},\ldots,z_1$ in (4). The all-zero path gives the lower bound in (1).

## Two blocks at every reducing prime

Reduce $O$ onto $\mathbb F_p$, let $\rho_{m,p}$ be the single-block return there, and let $R_{m,p}(a)$ be the return of two independent blocks added with coefficients $1,\bar a$. Here $a\in O$ has nonzero image $\bar a$. Write $J=\prod_\sigma\max(1,|\sigma a|)$ and $B=\prod_\sigma B_{\sigma,m}\asymp_y e^{mH}m^{u/2}$. For $T=\min(J/B,p/(BJ))\ge1$,
```math
             1\le\frac{R_{m,p}(a)}{\rho_{m,p}^2}
                          \le 1+C_y e^{-c_y T^{2/d}}.                \tag{5}
```
Sum (4) twice, over all native pairs $(w,w')\in O^2$ with $w+aw'$ zero modulo the prime. They form a lattice. Use the Euclidean norm scaled by $B_{\sigma,m}$ in both copies, and denote the scaled length by $t$. If $w+aw'=0$ natively and the pair is nonzero, each $|\sigma w'|$ is at most $tB_{\sigma,m}/\max(1,|\sigma a|)$. Thus $1\le |N(w')|\le t^d B/J$. If $w+aw'\ne0$ natively, its norm is divisible by $p$ and $p\le(2t)^dBJ$. These bounds give minimum separation at least $T^{1/d}/2$ throughout the pair lattice. Gaussian packing in dimension $2d$ now bounds the return divided by $\rho_m^2$ as in (5). Since $\rho_{m,p}\ge\rho_m$, the same upper bound holds with the modular denominator. The two separate modular matches imply its lower bound.

For $a=y^{m+g}$ the two conditions $T\to\infty$ are $gH-(u/2)\ln m\to\infty$ and $\ln p-(2m+g)H-(u/2)\ln m\to\infty$. These suffice for relative independence of the two ordinary block returns.

The all-block estimate also transfers to every reducing prime. Let $N=km+(k-1)g$, $T_0=p e^{-NH}(km)^{-u/2}$ and $R_{k,p}$ be the modular collision probability of the spaced word. Whenever $G,T_0\ge1$,
```math
 1\le\frac{R_{k,p}}{\rho_{m,p}^{k}}
 \le (1+C_y e^{-c_yT_0^{2/d}})
         (1+C_y e^{-c_yG^{2/d}})^{k-1}.
```
Indeed (4) applies to the set of active sites with the sum defining $B_{\sigma,m}^2$ restricted to those sites instead. The product of these radii is at most $C_y e^{NH}(km)^{u/2}$, by geometric summation away from the circle. A nonzero point in the reduction ideal has absolute norm at least $p$, so its scaled length is at least $c_yT_0^{1/d}$. Summing the Gaussian on this ideal gives $R_{k,p}/R_k\le1+C_y e^{-c_yT_0^{2/d}}$. Combine this with (1) and $\rho_{m,p}\ge\rho_m$. Filling the intervening sites and taking the reciprocal gives a lower bound for the cardinality of the original ordinary support at width $N$.

## A finite group test from two sets of frequencies

Take any two lists of sites in $\mathbb F_p$, with independent fair difference sums $W_X,W_Y$, zero probabilities $\rho_X,\rho_Y$, and any $a\in\mathbb F_p^\times$. Write $R=\Pr(W_X+aW_Y=0)$ and let $A_X,A_Y$ consist of frequencies at which the respective totals $\sum_i\sin^2(\pi h s_i/p)$ are at most $b<1/\pi^2$. Then
```math
  1\le\frac{R}{\rho_X\rho_Y}
       \le \frac{p}{(1-\pi^2 b)|A_X+a^{-1}A_Y|}.                    \tag{6}
```
On the collision let $w=W_X=-aW_Y$. Its conditional law is proportional to $\Pr(W_X=w)\Pr(aW_Y=-w)$. Both factors have nonnegative Fourier transform because they are differences of independent identically distributed sums. Their product therefore has nonnegative Fourier transform as well.

For $h\in A_X$, $k\in A_Y$, the phase of $w$ at $h+a^{-1}k$ is the sum of the individual centered site phases on $X$ weighted by the first differences, minus those on $Y$ weighted by the second differences. Use radians in $[-\pi,\pi]$. Each squared phase is at most $\pi^2\sin^2(\pi h s_i/p)$, or the analogous expression for $k$. Conditional variance from (3) is at most $2\pi^2 b$. Hence the characteristic function there is at least $1-\pi^2 b$ by $\cos t\ge1-t^2/2$ and conditional symmetry. Its mean over all frequencies is the mass at zero, namely $\rho_X\rho_Y/R$. Positivity over the remaining frequencies proves (6).

There is also a tail bound. Put $\gamma=|A_X+a^{-1}A_Y|/p$ and suppose $\gamma p\ge4$ and $b>0$. Then
```math
            1-\rho_X\rho_Y/R\le 4 e^{-\gamma^2/(64b)}.             \tag{7}
```
For each covered frequency choose one of its representations. Under the collision condition its real phase sum has moment generating function at most $\exp(\pi^2 b t^2)$ by (3). Thus the probability of a centered circular phase of magnitude at least $\pi\gamma/4$ is at most $2e^{-\gamma^2/(64b)}$. For each fixed $w\ne0$ the phase on $w$ passes through all $p$ values over the full frequency group. At most $1+\gamma p/4\le\gamma p/2$ of the covered frequencies can have magnitude below $\pi\gamma/4$. Average the probability over the covered frequencies to obtain (7).

When $\gamma=1$ and the lists have lengths $m_X,m_Y$, the condition $\sqrt{2b(m_X+m_Y)}<1-1/p$ gives exact independence of their ordinary supports. Indeed any shared nonzero signed difference $w=W_X=-aW_Y$ would satisfy, at every frequency, a centered phase bound $\pi\sqrt{2b(m_X+m_Y)}$ by Cauchy–Schwarz on the digits. Its largest centered phase is at least $\pi(1-1/p)$. Thus addition is injective on the product of block supports, and $R=\rho_X\rho_Y$. In particular the covering theorem for the shrinking annulus gives this conclusion at every lag it specifies. [Coverage by two dilates](when-two-dilates-of-a-low-energy-annulus-add-to-every-residue.md)
