# Geometric run frequencies on the ordinary radical prime graphs

Write $A_m(\beta)$ for the binary subset sums of the first $m$ powers including zero, and $Y_m=|A_m(\beta)|$. Fix a nontorsion algebraic unit $\beta$. Let $\alpha^q=\beta$ with $[\mathbb Q(\alpha):\mathbb Q(\beta)]=q$. Work on the ordinary binary endpoints at $\alpha$, with the two multiplication steps $\alpha,\alpha^{-1}$ given weights $1/2$ each and exits killed. There is no additive thickening.

At an incomplete final block, $n=qm+r$ with $0<r<q$, put
```math
                Y=Y_m^{q-r}Y_{m+1}^r,\qquad p_0=Y_m/Y_{m+1}.
```
There are $Y-1$ nonzero vertices. For $0\le s\le r$ the exact number surviving $s$ consecutive forward steps is
```math
                                  Y p_0^s-1 .
```
For $1\le k<r$ the number of $k$-vertex path components is exactly $Y(1-p_0)^2p_0^{k-1}$. Thus a single base-width cardinality increment controls an entire interval of run lengths, even if the corresponding one-step graph at the base is unknown.

Indeed put $D_{-1}=Y_{m+1}$, and for integers $i\ge0$ put
```math
          D_i=\#\{z:\beta^j z\in A_m(\beta)\text{ for }0\le j\le i\}.
```
For **every** $s\ge0$ write $s-r=qt+e$, $0\le e<q$. The number of nonzero starts surviving these $s$ steps is exactly $D_t^{q-e}D_{t+1}^{e}-1$. The product expression applies to $r=0$ as well. [Complete-block half-window count](half-window-eigenvalues-under-a-radical-extension.md)

To verify the incomplete-block law, use the independent field coordinates $1,\alpha,\ldots,\alpha^{q-1}$. Positions $0$ through $r-1$ have digit sets $A_{m+1}$ and the remaining ones $A_m$. Multiplication by $\alpha$ rotates the coordinates, multiplying the one that wraps by $\beta$. Follow a coordinate starting at $j$. At the times $0,\ldots,s$ it visits a short position precisely in the sweeps whose integer index $h\ge0$ has $[hq+r,hq+q-1]$ intersecting $[j,j+s]$. This imposes $`z,\beta z,\ldots,\beta^{h_*}z\in A_m`$ with $`h_*=\lfloor(j+s-r)/q\rfloor`$. When $`h_*=-1`$ there is only the initial $A_{m+1}$ condition. Other long-position tests are automatic since $A_m\subseteq A_{m+1}$ and $\beta A_m\subseteq A_{m+1}$. The $q$ independent coordinates supply $q-e$ factors $D_t$ and $e$ factors $D_{t+1}$. Take second differences in the number of starts to count the paths of exact size. [Exact checks on 171 finite run counts](verify_incomplete_radical_survival.py)

## The spectral law at one finite base width

Fix $m\ge1$, let $q,r\to\infty$, $r<q$. The normalized eigenvalue counting measure on nonzero vertices converges in total variation to
```math
       (1-p_0)^2\sum_{k\ge1} p_0^{k-1}
                     \sum_{a=1}^k\delta_{\cos(\pi a/(k+1))}.
```
In fact the total variation error is at most $1/(Y-1)+p_0^{r-1}(1+(r-1)(1-p_0))$. The short-path contributions of size below $r$ differ only by the global normalization $Y/(Y-1)$. The omitted part of the displayed measure has the stated geometric tail, and both whole measures have mass one. The parameter is strictly below one because a nonempty finite subset of a characteristic-zero field cannot be invariant under translation by $\beta^m$. For example the proportion of unmatched vertices in a maximum matching tends to $(Y_{m+1}-Y_m)/(Y_{m+1}+Y_m)$, the mass at zero. The path eigenvalues follow directly from the sine eigenvectors. [Path spectrum and matching formula](mahler-measure-from-one-step-on-the-thickened-binary-subset-sums.md#zero-eigenvalues-and-unmatched-vertices)

When $q-r\to\infty$ as well, for each fixed $s$ the number present at both ends of the $s$ steps equals the number surviving throughout. In fact this holds for $s\le\min(r,q-r)$: no coordinate can both reach a short position and wrap into the long positions during these steps except when it starts short, where that test is already imposed. Thus in characteristic zero the spectral measure of the unrestricted multiplicative permutation at the normalized indicator of the nonzero endpoints has limiting Fourier coefficients $p_0^{|s|}$. The same holds for the prime construction below by also testing equalities at each of the finitely many lags needed for each Fourier coefficient. The limiting density against normalized arc length is the Poisson kernel of parameter $p_0$.

## Positive-density prime realization on every large dyad

Fix $0<\theta<1$ and $m\ge1$ satisfying
```math
      a_\theta=\frac{(1-\theta)\log Y_m+\theta\log Y_{m+1}}{m+\theta}
                   <(\log2)/2 .
```
On every sufficiently large dyad $2^n\le p<2^{n+1}$, outside a density-zero exception among the primes splitting completely in the fixed normal closure of $\mathbb Q(\beta)$, there is a mark $x$ of order above $p^{1/3}$ realizing the ordinary graph above, with $r/q\to\theta$. Along these marks $n^{-1}\log |A_n(x)|\to a_\theta$. The total variation error of the finite induced spectrum is exponentially small in $n$ for these fixed parameters.

Choose the two prime degrees immediately below $n/(m+\theta)$. Both are asymptotic to this quantity by the prime number theorem, and have integer part $\lfloor n/q\rfloor=m$ for large $n$. Except for $O(1+2^n/(q_1q_2))=o(2^n/n)$ integers per dyad, at least one degree is coprime to $p-1$. The power map is then invertible on the residue field, so any reduced seed has a $`q`$th root there. All sufficiently large prime degrees give full extensions: a proper relative degree $j<q$ would yield $z^q=\beta^j$ in the base field by relative norm and then a $`q`$th root of $\beta$ there by Bézout. Bounded-degree height finiteness excludes infinitely many such roots. For the order test exclude primes dividing some nonzero $N(\beta^j-1)$ up to $j=(2^{n+1})^{1/3}$; the log of their product is $O_\beta(2^{2n/3})$. [High-order radical reductions and norm sieve](../2026-12-11/isolation-of-centered-subset-sums-without-changing-the-worst-growth-exponent.md#prime-selection-and-comparison-of-pairs)

For each of the two degrees keep one binary word for each ordinary value. Its radical field has degree $qd$, $d=[\mathbb Q(\beta):\mathbb Q]$, and $M(\alpha)=M(\beta)$. The nonzero differences $\alpha^s a-b$ between representatives, for all $0\le s\le n$, have log absolute norm at most $qd\log(2n)+(2n)\log M(\beta)$. The number of such tests is at most $(n+1)Y^2$. Their union of prime divisors thus costs $2^{(2a_\theta/\log2+o(1))n}=o(2^n/n)$ primes per dyad. Other splitting primes preserve all vertices, directed edges and fixed-lag comparisons. Chebotarev gives positive relative density of the splitting primes. This proves the assertion.

In particular a fixed base of small support entropy $h=\inf_m (\log Y_m)/m$ supplies actual ordinary graphs whose geometric parameter is at least $e^{-h-o(1)}$ along suitable increasing base widths. The Cesàro mean of $\log(Y_{m+1}/Y_m)$ tends to $h$, hence infinitely many individual increments are at most $h+\epsilon$ for every $\epsilon>0$. The width rate $a_\theta$ tends to $h$ along these widths. All statements here specify either a base sequence or a prime family; the existence of an absolute gap at all the other marks remains open.
