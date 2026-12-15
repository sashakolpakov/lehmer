# How microscopic spacing of the conjugates forces exponential binary growth

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $x$, with degree $d$, conjugates $g_i$ and $H=\log M(P)$. Write $Y_n(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$. We give a finite test on the spacings of the conjugates that implies an explicit, degree-independent lower bound for $n^{-1}\log Y_n(x)$ at all widths. It applies to any signature, including inputs whose degrees fall under powering.

## A sum over blocks of consecutive gaps

For $m\ge2$ distinct points on the circle, list their angles in cyclic order, with $\theta_{i+m}=\theta_i+2\pi$. Normalize gaps by their mean spacing and put

~~~math
 s_i=\frac{m}{2\pi}(\theta_{i+1}-\theta_i),\qquad
 S_{i,k}=\sum_{j=0}^{k-1}s_{i+j},\qquad
 E=\sum_{k=1}^{m-1}\frac1m\sum_{i=1}^m\log\left(\frac{k}{S_{i,k}}\right).       \tag{1}
~~~

The arithmetic mean of $S_{i,k}$ over $i$ is $k$, so every one of the $m-1$ averages in (1) is nonnegative. Let $D_\theta=\prod_{i<j}|e^{i\theta_j}-e^{i\theta_i}|^2$. Then

~~~math
             E\ \le\ \log\left(\frac{m}{D_\theta^{1/m}}\right)
                  \ \le\ \frac{\pi^2}{2}E .                                \tag{2}
~~~

To prove this let $F(t)=\log(2\sin(\pi t/m))$ and $G(t)=\log t+\log(m-t)$ on $0<t<m$. The elementary upper and lower bounds on the sine by multiples of the distance to the nearer endpoint give

~~~math
    \tfrac12[-G''(t)]\le -F''(t)
       =\frac{\pi^2}{m^2\sin^2(\pi t/m)}
       \le \tfrac{\pi^2}{4}[-G''(t)] .
~~~

The same comparison holds for the difference between the tangent line at $k$ and the function value at $S_{i,k}$. In the sum over $i$ each linear term vanishes because the mean is $k$. The sum of $F(k)-F(S_{i,k})$ over all $i,k$ is $\log(m^m/D_\theta)$, since the squared Vandermonde of the regular $m$-gon is $m^m$ and the directed chords count each pair twice. The corresponding sum for $G$ is $2mE$ because $m-S_{i,k}=S_{i+k,m-k}$. This proves (2).

## An all-width bound for any root signature

Choose any real $\lambda$ with $|\lambda|\le d^{-1/2}$ for which the following marked angles are distinct modulo $2\pi$,

~~~math
                       \theta_i=\arg g_i+\lambda\log |g_i|.
~~~

Such choices always exist. Two unequal roots of equal modulus have different angles, and each remaining pair excludes finitely many choices in the interval. If the original angles are distinct one may take $\lambda=0$. Apply (1) with $m=d$ to the marked points. If $E\le B$, put $L=1/2+\pi^2 B/2$. Choose any integer $r\ge2$ with $(r^2-1)\log(2)/3-\log r>L$ and set

~~~math
 u=\frac{(r^2-1)\log(2)/3-\log r-L}{2(2^r-1)},\qquad
 c=\tfrac12\log\frac{\Theta(1/2)}{\Theta(e^{4u}/2)},\quad
 \Theta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}.
~~~

Then $H\ge u>0$ and $Y_n(x)\ge e^{cn}$ for every $n\ge1$. The constants depend only on the chosen bound $B$.

Indeed writing $g_i=|g_i|e^{ia_i}$, one has

~~~math
 \frac{|g_i-g_j|^2}{|g_i g_j|}
     =|e^{ia_i}-e^{ia_j}|^2+
                  4\sinh^2\left(\frac{\log|g_i|-\log|g_j|}{2}\right).
~~~

By the triangle inequality followed by Cauchy–Schwarz, $|e^{i\theta_i}-e^{i\theta_j}|^2$ is at most $1+\lambda^2$ times this quantity. Use $|e^{it}-1|\le |t|$ and $|t|\le2|\sinh(t/2)|$. The modulus normalization factors multiply to one because $x$ is a unit. Thus $\log D_\theta\le\log|\mathrm{disc}(P)|+\binom d2\log(1+1/d)\le\log|\mathrm{disc}(P)|+d/2$. By (2) the logarithmic discriminant deficit $\log(d/|\mathrm{disc}(P)|^{1/d})$ is at most $L$. The dyadic resultant inequality (1) in the linked proof now gives $H\ge u$, including when some powers decrease the degree. The two-group Gaussian bound gives the displayed positive $c$ by monotonicity of $\Theta$. [Dyadic resultant estimate for every nontorsion unit](../2026-12-11/dyadic-resultants-and-the-discriminant-of-the-original-unit.md) · [All-width Gaussian bound](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md#comparing-exponential-growth-with-an-explicit-remainder)

At any prime and width $a$, if $P$ divides all signed differences of binary words with the same residue, the finite cyclic support maps onto the support at $x$. Hence its counts satisfy the same bound at all $n\le a$. Conversely, along any sequence with $H\to0$, the dyadic resultant inequality and (2) force, for every admissible choice of $\lambda$,

~~~math
 E\ \ge\ \left(\frac{2}{3\pi^2\log 2}-o(1)\right)(\log(1/H))^2 .
~~~

This condition concerns consecutive gaps at all ranks, including ranks much smaller than the occupancy of an angular bin in the finite degree cutoff. [Finite cyclic word test and histogram estimate](a-finite-degree-cutoff-from-the-angular-discrepancy-of-a-cyclic-word-relation.md)

## An estimate in terms of observable spacing fluctuations

Let $p>1$, $T_p=(m^{-1}\sum_i(\log^+(1/s_i))^p)^{1/p}$, $V_k=m^{-1}\sum_i(S_{i,k}-k)^2$ and $z_k=V_k/k^2$. Writing $E_k$ for the $`k`$th average in (1) gives

~~~math
                  E_k\le 2z_k+ T_p\min(1,4z_k)^{1-1/p}.                    \tag{3}
~~~

Indeed $E_k$ is the mean of $v-1-\log v$ at $v=S_{i,k}/k$. For $v\ge1/2$ the integrand is at most $2(v-1)^2$ by Taylor's formula. On $v<1/2$ it is at most $\log^+(1/v)$ and this event has probability at most $4z_k$. By convexity, $\log^+(1/v)$ is bounded by the average of $\log^+(1/s_{i+j})$ on that block. Its $`p`$th moment over the cyclic starting points is at most $T_p^p$ by Jensen's inequality. Hölder's inequality gives (3).

For instance fix $A,T,\delta>0$ and $p>1+1/\delta$. If $T_p\le T$ and $V_k\le A k^{1-\delta}$ for $1\le k\le m/2$, then $E$ has an upper bound depending only on these four constants. Indeed $V_{m-k}=V_k$ and $z_{m-k}\le z_k$ for $k\le m/2$. Sum (3) and use $(1+\delta)(1-1/p)>1$. This criterion permits individual gaps far smaller than the mean spacing. It covers $V_k\le A\log(2+k)$ with bounded $T_p$ for any $p>2$, by choosing $1/(p-1)<\delta<1$.

## The cycle Laplacian on the ordered gaps

Put $v_i=s_i-1$ and let $L$ be the graph Laplacian of the cyclic ordering, acting by $(Lw)_i=2w_i-w_{i-1}-w_{i+1}$. The inner product below is the average over the $m$ indices. Define $L^{-1/2}$ on the mean-zero space and use zero on constants. If $s_i\ge b>0$ throughout, then

~~~math
 E\le\frac{\pi^2+2}{2b^2}\langle v,L^{-1/2}v\rangle .
~~~

If also $s_i\le B_1$ then $E\ge \langle v,L^{-1/2}v\rangle/(\pi B_1^2)$. This graph has one vertex per ordered angle, and the observed gap lengths enter through $v$.

Indeed $b\le1\le B_1$ and the second derivative of $v'-1-\log v'$ is $1/(v')^2$. Taylor at one bounds $E_k$ above by $z_k/(2b^2)$ and, with the upper gap bound, below by $z_k/(2B_1^2)$. For a nonconstant Fourier mode at frequency $\ell$, put $\nu=\min(\ell,m-\ell)/m$. The eigenvalue of $L^{-1/2}$ is $1/(2\sin(\pi\nu))$. Parseval applied to all consecutive block sums shows that the weight of the same mode in $\sum_{k=1}^{m-1}z_k$ is

~~~math
 \frac{1}{\sin^2(\pi\nu)}\sum_{k=1}^{m-1}\frac{\sin^2(\pi k\nu)}{k^2}.
~~~

The numerator sum is between $\nu$ and $(\pi^2+2)\nu$. For the lower bound keep $1\le k\le\lfloor1/(2\nu)\rfloor$ where $\sin(\pi k\nu)\ge2k\nu$. For the upper bound split at $\lfloor1/\nu\rfloor$ and use $|\sin(\pi k\nu)|\le\min(1,\pi k\nu)$. Since $2\nu\le\sin(\pi\nu)\le\pi\nu$, the two mode weights differ by a factor between $2/\pi$ and $\pi^2+2$, proving both inequalities.

Only dyadic block lengths are needed to compare the spectral energy with the variances. In $`\sum_{j:\,2^j\le m/2} V_{2^j}/2^j`$, with $j\ge0$, the numerator of the last mode weight becomes $\sum_j 2^{-j}\sin^2(\pi 2^j\nu)$. At least one available $j$ has $1/4\le2^j\nu\le1/2$, giving a contribution at least $\nu$. Splitting at $2^j\nu=1$ and summing two geometric series bounds the sum above by $(2\pi^2+2)\nu$. The resulting statistic is therefore comparable to the same energy with absolute constants.

For bounded gaps above and below, a sequence with $H\to0$ must therefore develop unbounded weighted energy at frequencies satisfying $\min(\ell,m-\ell)/m\to0$. More precisely, for every fixed $0<\epsilon<1/2$, the modes with $\nu\ge\epsilon$ contribute at most $\langle v,v\rangle/(2\sin(\pi\epsilon))=O_{B_1,\epsilon}(1)$. The whole energy must grow at least as a constant times $(\log(1/H))^2$ by (2) and the all-width argument.

## Checking just the unit-circle conjugates of a Salem number

Let $\beta$ be Salem of degree $d$, $1<\beta\le2$. Use the $m=d-2$ unit-circle conjugates for (1), directly at their given arguments, and put $t=(\beta-1)^2/\beta\le1/2$. Since the nonzero integer $P(1)$ has absolute value at least one, $\prod_{|z|=1}|1-z|\ge1/t$. For a neutral conjugate $z$ one has $|(z-\beta)(z-\beta^{-1})|=|1-z|^2+t$. The real pair has squared distance $t(t+4)$. Therefore

~~~math
 |\mathrm{disc}(P)|\ge t(t+4)t^{-4}D_\theta\ge D_\theta .
~~~

Also $\log d-(m/d)\log m\le(2/d)(1+\log d)\le2$. Thus the same finite test and rate bound hold with $L=2+\pi^2 B/2$ and $B$ an upper bound only on the neutral gap statistic. In particular a sequence of Salem measures tending to one must have unbounded total $E$ on these neutral angles. The lower bound grows at least quadratically in $\log(1/H)$ with the same leading constant as above. Establishing a positive exponential rate for the remaining unbounded-gap-statistic class stays open.

## Separating the Salem conjugates by a union of grids with surplus points

Let $K\ge1$ be an integer and take $K$ grids on the circle, given by $z^{q_j}=\sigma_j$ where $q_j\ge1$ and $`\sigma_j\in\{-1,1\}`$. Put $Q=\sum_j q_j$. Count grid points with their multiplicities across the grids. Suppose every gap between consecutive unit-circle conjugates of a Salem number $1<\beta\le2$ contains a grid point. No grid point equals a conjugate since an irreducible Salem polynomial has no root of unity. Thus $Q=m+b$ with $b\ge0$.

For fixed $K,C$, the criterion gives a uniform positive exponential rate whenever

~~~math
                    b\le C\sqrt{m/\log(2m)}.
~~~

There is no restriction on which gaps contain the surplus points. The single rotated regular polygon with exact interlacing is already covered by the finite cyclic coefficient test. Here several arithmetic grids can supply the separating points, and the number of unused points can grow with the degree. [Regular interlacing and the earlier coefficient certificate](../../research/lehmer-mahler-measure/finite-cyclic-coefficient-norms-and-regular-interlacing-for-salem-polynomials.md)

Write $W(T)=\prod_j(T^{q_j}-\sigma_j)$ and $R=Q/m$. On the circle $|W|\le2^K$ and its derivative in the angular parameter has modulus at most $Q2^K$ by the coefficient norm. In the gap after $z_i$ there is a zero of $W$ at angular distance at most $2\pi s_i/m$. Hence $|W(z_i)|\le 2\pi R2^K s_i$. The two real values satisfy $|W(\beta)W(\beta^{-1})|\le 2^{2K}e^{QH}$. The nonzero integral resultant of $P$ and $W$ has modulus at least one, so

~~~math
 \frac1m\sum_i\log^+(1/s_i)
 \le U=\log(2\pi R2^K)+(1+2/m)K\log2+RH .
~~~

Indeed the sum of the negative logarithmic parts of $|W(z_i)|$ is at most $mK\log2+2K\log2+QH$. Jensen's inequality for a block gives $E_k\le U$ for all $k$.

Let $1+h_i$ be the number of grid points in gap $i$, with $h_i\ge0$ and $\sum_i h_i=b$. The number of points from one grid in any given arc differs from its normalized length times $q_j$ by at most one. For every consecutive block of $k$ gaps,

~~~math
              \left|RS_{i,k}-k-\sum_{l=0}^{k-1}h_{i+l}\right|\le K .
~~~

The block sum of $h$ is between $0$ and $b$ and its mean over $i$ is $kb/m$. Its variance is at most $kb^2/m$. It follows that $V_k\le2K^2+2kb^2/m$. For $k\ge2K$ also $S_{i,k}/k\ge1/(2R)$, so Taylor's estimate on $v-1-\log v$ gives $E_k\le2R^2V_k/k^2$. Combining the two ranges yields

~~~math
 E\le 2KU+4R^2\left(\frac{\pi^2 K^2}{6}
                         +\frac{b^2}{m}(1+\log m)\right).
~~~

This is bounded in terms of $K,C$ alone since $H\le\log2$ and $m\ge2$. Together with the neutral-root estimate it proves the stated all-width bound for this class. Conversely, if $K$ and $R$ remain bounded on a Salem sequence with $H\to0$, every such union of grids must have $b\gg_{K,R}\log(1/H)\sqrt{m/\log(2m)}$ eventually.

For example, the eight neutral conjugates of Lehmer's degree-ten polynomial are separated by the tenth roots of unity, with two surplus points. The real value of $e^{-5it}P(e^{it})$ is $2\cos(5t)+2\cos(4t)-2\cos(2t)-2\cos t-1$. At $t=j\pi/5$, for $j=0,\ldots,5$, its values are $-1$, $(-7-3\sqrt5)/2$, $(3+\sqrt5)/2$, $(-7+3\sqrt5)/2$, $(3-\sqrt5)/2$, and $-1$. Reflection gives eight sign changes around the full grid. These account for every neutral conjugate, placing at most one in each grid cell.
