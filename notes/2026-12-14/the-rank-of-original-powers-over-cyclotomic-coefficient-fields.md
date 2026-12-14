# The rank of original powers over cyclotomic coefficient fields

Let $\alpha$ be a nontorsion algebraic unit, $d=[\mathbb Q(\alpha):\mathbb Q]$, and $h=h(\alpha)=\ln M(\alpha)/d$. Let $m_1,\ldots,m_k$ be distinct integers of span $E$. For any finite abelian extension $L/\mathbb Q$, put
```math
 n=\dim_L\mathop{\mathrm{span}}_L\{\alpha^{m_1},\ldots,\alpha^{m_k}\},
 \qquad \delta=1/n-1/k,\qquad v=Eh.
```
If $n<k$, there is an absolute constant $c>0$ such that
```math
 v\ge c\,\delta\,\frac{(\ln\ln(5/\delta))^4}{(\ln(2/\delta))^5}.       \tag{1}
```
This holds over the entire cyclotomic closure as well. Choose a finite cyclotomic field containing the coefficients expressing a spanning basis for the finitely many powers. The number of distinct exponents controls the estimate even if each coefficient uses an unbounded number of roots of unity. One dependence gives $\delta\ge1/(k(k-1))$. Rank at most $k/2$ gives $\delta\ge1/k$. In particular the height bound for one relation is $v\gg_\epsilon k^{-2-\epsilon}$ for every $\epsilon>0$. The previously obtained bound counted all the individual phases in the coefficients. [Earlier phase bound](sparse-relations-with-arbitrary-roots-of-unity-as-coefficients.md)

There is a density improvement when $k\ge2n$. Order the powers by exponent, and partition the first $2n\lfloor k/(2n)\rfloor$ of them into groups of $2n$ consecutive exponents. The spans of these groups sum to at most $E$. At least one has span at most $E/\lfloor k/(2n)\rfloor\le4nE/k$. Its rank is still at most $n$, so its $\delta$ is at least $1/(2n)$. Applying (1) on this group gives
```math
       E h(\alpha)\gg\frac{k}{n^2}\,
                 \frac{(\ln\ln(5n))^4}{(\ln(2n))^5}.                \tag{4}
```
For bounded rank this gives $\ln M(\alpha)\gg_n d k/E$ with a constant independent of the field, the coefficients, and the number of positions. A positive fraction of original positions follows as soon as $E\ll_n dk$. If $E=o(dk)$ the fraction tends to one. The factor $k$ comes from localizing a global dependence to a short group of original exponents.

## Angular averages over an embedding of the coefficient field

For a nontorsion unit $\gamma$, write $m=[L(\gamma):L]$. Above an embedding $\lambda:L\to\mathbb C$, let $w$ range over the $m$ images of $\gamma$. Define $b(w)=(w/|w|)\min(|w|,|w|^{-1})$ and $g(t)=(\ln(2t)+1/2)/t$. Then
```math
 \mathbb E_\lambda\left|m^{-1}\sum_{w\mid\lambda}b(w)\right|^2
 \le e^{1/m}(2h(\gamma)+g(m)).                                      \tag{2}
```
Indeed the relative minimal polynomial is monic and integral. Its nonzero discriminant has absolute rational norm at least one. Thus the average of the sum of $\ln|w-z|$ over ordered distinct pairs in one fiber is nonnegative. For any such pair,
```math
 |w-z|\le\max(1,|w|)\max(1,|z|)|1-b(w)\overline{b(z)}|.
```
For $\rho=e^{-1/m}$, the inequality $|1-t|\le\rho^{-1/2}|1-\rho t|$ holds on the closed unit disk. Combining both inequalities, averaging and including the diagonals gives
```math
 \mathbb E_\lambda\sum_{w,z\mid\lambda}-\ln|1-\rho b(w)\overline{b(z)}|
 \le 2m(m-1)h(\gamma)+(m-1)/2+m\ln(2m).
```
The last term uses $1-e^{-1/m}\ge1/(2m)$. Expand the left side into its absolutely convergent logarithmic series. Each coefficient is a nonnegative multiple of an averaged squared power sum. Keeping the first term proves (2). Replacing $b(w)$ by $w/|w|$ changes the mean by at most the mean of $1-|b(w)|$, bounded by one, whose average over $\lambda$ is at most $2h(\gamma)$ by the unit product formula. Hence the mean square of the angular mean is at most $2e^{1/m}(2h(\gamma)+g(m))+4h(\gamma)$. [Absolute discriminant argument](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md#one-angular-coefficient-at-the-degree-of-the-actual-power)

## A rank estimate

Shift all exponents to $[0,E]$. Set $N=[L(\alpha):L]$. In the fiber over $\lambda$ form the Gram matrix $G_\lambda$ of the $k$ columns indexed by $j$, with entries
```math
 \frac{(\tau\alpha)^{m_j}}{\sqrt N\max(1,|\tau\alpha|)^E},\qquad \tau|_L=\lambda.
```
Each matrix has rank at most $n$ since every $L$-linear relation specializes to one on the columns. The loss of a radial factor in any product of two entries, after removing the common $1/N$, is at most $\min(1,2E|\ln|\tau\alpha||)$. Its mean is at most $4v$. In particular the diagonal entries lie in $[0,1]$, and $`\mathbb E\mathop{\mathrm{tr}} G\ge k(1-4v)`$. For $i\ne j$ the angular mean is the mean for $\gamma=\alpha^{m_j-m_i}$, each relative conjugate repeated equally. Its mean-square error from $G_{ij}$ is at most $4v$ by the same radial estimate. Applying (2) and $|a+b|^2\le2|a|^2+2|b|^2$ gives
```math
 \mathbb E|G_{ij}|^2\le40v+11g(m_{ij}),\qquad m_{ij}=[L(\alpha^{m_i-m_j}):L].
```
Cauchy's inequality on the nonzero eigenvalues gives $`\mathop{\mathrm{tr}}G^2\ge(\mathop{\mathrm{tr}}G)^2/n`$. Jensen's inequality and $(1-4v)_+^2\ge1-8v$ give
```math
 \delta\le48v+\frac{11}{k^2}\sum_{i\ne j}g(m_{ij}).                  \tag{3}
```
If every positive power of $\alpha$ generates $\mathbb Q(\alpha)$, all $m_{ij}=N$. This holds when $\alpha$ has exactly one conjugate of maximal modulus. Indeed the selected maximal conjugate has no collision under powering, and all fibers on the conjugates have the same size by transitivity. In particular this applies to every Salem number. In this setting $g(N)\le\delta/22$ immediately gives $Eh(\alpha)\ge\delta/96$ without any relative height constant. At one relation a sufficient numerical condition is $N\ge22k(k-1)(\ln(2N)+1/2)$.

Let $B$ be the smallest positive integer satisfying $g(B)\le\delta/22$. Since $g$ decreases on $[1,\infty)$, either $v\ge\delta/96$ or $m_{ij}<B$ for some pair. In the latter case the relative degree $D$ of this nontorsion $\gamma$ over $\mathbb Q^{\rm ab}$ is at most $m_{ij}$. The relative height theorem gives an absolute positive lower bound for $h(\gamma)\le v$ at each bounded $D$. For the displayed rate in (1) we use Rovera's explicit Theorem 1.2, which gives
```math
 h(\gamma)\ge\frac{1}{1.4\cdot10^{42}D}
       \left(\frac{\ln\ln(5D)}{\ln(2D)}\right)^4.
```
The right side is eventually decreasing in $D$, with positive values at all remaining integers. Taking the minimum up to $B=O(\delta^{-1}\ln(2/\delta))$ proves (1). The qualitative fixed-rank conclusion also follows directly from Amoroso and Zannier. [Rovera, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2) · [Amoroso and Zannier, Theorem 1.1](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=3)

In the original power block a marked unit gives a dissociated set of at least $2a/(5\lceil\ln(3)/\ln M(\alpha)\rceil)$ original positions. Thus if $d/E$ compensates the loss on the right of (1), the retained proportion is positive. For example, dependence at $k$ exponents and $d/E\gg_\epsilon k^{2+\epsilon}$ suffices. If the degree is comparable to the span and the rank deficiency is only one, (1) alone gives a proportion tending to zero as $k$ grows. [Selection bound](how-many-original-positions-survive-at-large-mahler-measure.md)
