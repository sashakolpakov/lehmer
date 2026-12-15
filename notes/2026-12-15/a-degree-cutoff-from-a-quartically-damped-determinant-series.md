# A degree cutoff from a quartically damped determinant series

For each allowed degree $d$ let $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$, where the determinants are those of the Gram matrices of the consecutive coefficient shifts of $P$. Use all monic irreducible reciprocal noncyclotomic integer polynomials of even degree $d\ge8$ with coefficient magnitudes at most $2^{d+1}$ and with no root-of-unity quotient between distinct roots. Put

~~~math
 c_d=\sum_{\deg P=d}R(P)^{-d^2},\qquad
 Z_b(t)=1+\sum_{d\ge8}c_d\exp(bd^2-td^4)\qquad (b,t>0).
~~~

Each $c_d$ is rational, with value zero at empty degrees. The regulator $t$ lets us evaluate the series even at a tilt $b$ larger than the unknown log radius of the ordinary degree series. It gives a stopping rule involving one sequence of positive real values. [Determinant definition and finite lists](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [Coefficient bounds and radius](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#what-the-coefficients-actually-measure)

**Dyadic stopping rule.** Fix $0<a<b$ and $t_0>0$. Suppose one can prove

~~~math
 \sup_{j\ge0}\, (t_0/2^j)\log Z_b(t_0/2^j)<2a^2/9.                    \tag{1}
~~~

Then every polynomial with $R(P)\le e^{b-a}$ satisfies

~~~math
                           d^2\lt a/(3t_0).                                \tag{2}
~~~

Thus one would only have to enumerate the finitely many degrees in (2). A proof of the strict estimate for the full list remains open. A real upper bound for each *individual* regulated value is already effective. For example the list size is at most $e^{d^2}$ and $R(P)>1$. If $D^2\ge2(b+1)/t$ and $tD^3\ge2$, the error on dropping all $d\ge D$ is at most $e^{-D}/(1-e^{-1})$, since each term indexed by degree is bounded by $e^{-td^4/2}\le e^{-d}$.

For the stopping rule take any proposed exception, put $x=d^2$, and observe that its one positive term gives $t\log Z_b(t)\ge a(tx)-(tx)^2$. If $t_0x\ge a/3$, there is a dyadic sample with $a/3\le tx\le 2a/3$. On that interval the quadratic is at least $2a^2/9$. For any ratio $K>1$ the same argument works on $t=t_0K^{-j}$ with endpoints $a/(K+1)$ and $Ka/(K+1)$, and threshold $Ka^2/(K+1)^2$.

## The exact growth rate and the known saving

Write $g=\liminf_{d\to\infty}\min_{\deg P=d}\log R(P)$, assigning infinity at empty degrees. The coefficient census gives $g=\liminf_d(-\log c_d)/d^2$. It uses subexponentially many polynomials of bounded measure on the $d^2$ scale and a separate estimate for the higher measures. Then

~~~math
                \limsup_{t\downarrow0}t\log Z_b(t)
                    =\frac{(b-g)_+^2}{4}.                               \tag{3}
~~~

Here $u_+=\max(u,0)$ and the right side is zero at $g=\infty$. In particular, for *any* fixed $b>0$, proving a strict saving below $b^2/4$ in (3) is equivalent to a uniform positive determinant margin. A numerical value at finitely many regulators supplies a degree bound only over the bands those regulators test.

For the upper bound, for any real $v<g$ the tail satisfies $c_d\le e^{-v d^2}$. With $x=d^2$, complete the square in $(b-v)x-tx^2$. Summing over all nonnegative integer $x$ bounds the tail by $O((1+t^{-1/2})\exp((b-v)_+^2/(4t)))$ as $t\downarrow0$, by comparison with a translated Gaussian integral. The fixed initial sum stays bounded. Let $v$ increase to $g$. For $g<b$ use a sequence with $-\log c_d/d^2\to g$ and set $t=(b-g)/(2d^2)$. Its single term gives the reverse bound. When $g\ge b$, the constant term gives the lower bound zero.

The error in using the height bounds to prove a strict saving can also be determined. Put $\ell(v)=(\log\log v/\log v)^3$ for $v\ge16$ and let $A$ be the lower limit of $\log M(P)/\ell(d)$ on the degree lists as $d\to\infty$. The determinant comparison and counting estimate give $\liminf_d(-\log c_d)/(d^2\ell(d))=2A$, with $A\ge9/4$. Then for fixed $b>0$,

~~~math
  \liminf_{t\downarrow0}
       \frac{b^2/4-t\log Z_b(t)}{\ell(t^{-1/2})}=bA.                   \tag{4}
~~~

In particular the presently established saving is at least $(9b/4-o(1))\ell(t^{-1/2})$. It tends to zero. Neither a strict saving independent of $t$ in (3) nor an effective onset for (1) follows from this estimate. [Coefficient asymptotic from the height bounds](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#the-unconditional-asymptotic-for-the-derivatives) · [Louboutin's lower bound in Waldschmidt's survey](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/dalag.pdf#page=109)

To prove (4), put $e=\ell(t^{-1/2})$, $y=td^2$ and fix $0<v<2A$. Beyond a fixed degree the log coefficient is at most $-v d^2\ell(d)$. In the window $|y-b/2|\le e^{1/3}$, one has $\ell(d)/e\to1$ uniformly and $y=b/2+o(1)$. The identity $by-y^2=b^2/4-(y-b/2)^2$ gives a loss at least $(vb/2-o(1))e$ for the scaled log of each term. Outside this window with $y\le2b$, the loss from the square is at least $e^{2/3}$ and $c_d$ is globally bounded. Counting the $O_b(t^{-1/2})$ terms costs only $O_b(t\log(1/t))=o(e)$. For $y>2b$ the sum is bounded by a constant times $\sum_d e^{-td^4/2}=O(t^{-1/4})$. This proves the lower bound in (4) by sending $v$ to $2A$, also for $A=\infty$. For finite $A$, take a degree sequence attaining the coefficient liminf and $t=b/(2d^2)$. The one term peaks at $y=b/2$ and gives the reverse inequality since $\ell(t^{-1/2})/\ell(d)\to1$.

There is an explicit test of whether the known coefficient estimate could by itself give a finite last degree. Preserve any finite prefix and at every subsequent even degree take the rational coefficient $2^{-\lceil (9/(2\log 2))d^2\ell(d)\rceil}$, taking zero at odd degrees. This gives the coefficient liminf $2A=9/2$ and satisfies the unconditional upper tail bound $2\exp(-2d^2/(\log(3d))^3)$ eventually. Yet it has $g=0$ and reaches $b^2/4$ in (3). Instead, the same prefix can be followed by $2^{-d^2}$ at even degrees, with $g=\log2$. Thus the available estimates and every fixed prefix allow both outcomes as assertions about numerical sequences. Distinguishing them for the Gram coefficients requires arithmetic information.

## What information can be lost on dyadic samples?

In general, if $g<b$, writing $u=b-g$ gives

~~~math
 \frac{K}{(K+1)^2}u^2\le
   \limsup_{j\to\infty}t_0K^{-j}\log Z_b(t_0K^{-j})\le u^2/4 .         \tag{5}
~~~

For the left inequality apply the two-sample argument to any $0<a<u$ along degrees with $c_d\ge e^{-(b-a)d^2}$, then send $a$ to $u$. Bounds on finitely many initial degrees do not enter either constant.

The left constant in (5) is sharp for positive coefficient sequences with this exponential rate, even on even degrees and with rational coefficients. For each sufficiently large $j$ put a coefficient of size $\exp(-g d_j^2+O(1))$ at the nearest even integer $d_j$ to $\sqrt{uK^j/((K+1)t_0)}$. These degrees are eventually distinct. Use rational powers of two for the coefficients, by rounding the base-two logarithm, and use positive coefficients at most $e^{-d^4}$ elsewhere. At sample $t_j=t_0K^{-j}$, the scaled indices of these distinguished terms are $t_jd_{j+m}^2=uK^m/(K+1)+o(1)$ for fixed $m$. The maximum of $uy-y^2$ on that geometric list occurs at $m=0,1$ and equals $Ku^2/(K+1)^2$. Terms whose $y$ tends to zero have vanishing scaled logarithm. Terms with $y$ bounded away from zero and infinity have bounded $m$. The remaining large-$`y`$ tail is bounded by a quartic Gaussian. The number of degrees up to $y=2(u+1)$ is $O(t_j^{-1/2})$, giving the matching upper bound after taking the scaled logarithm. This example establishes sharpness for the sampling argument. The determinant coefficients have additional arithmetic structure.

## A family where the degree count is finite

For all shifts and both signs of the seed $X^3-X-1$ starting at shift three, the circle-root constraints give $R(P)/M(P)^2=1+1/d+O(d^{-2})$ for the distinct noncyclotomic irreducible factors. Here $M(P)$ tends exponentially to the positive root $\rho>1$ of the seed. Consequently the regulated series at $b=2\log\rho$ converges even at $t=0$. At the larger degree-dependent threshold $\rho^2(1+1/(4d))$, an effective tail inequality and exact enumeration give the degree count $z^8+3z^{10}$ for $d\ge8$. This uses the angular separation of the roots for this specific family. [Two-term asymptotic and the four exceptional factors](two-terms-for-the-gaussian-degree-sum-of-the-plastic-seed.md)
