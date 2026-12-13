# A Mahler lower bound for homoclinic energy at the original window radius

Fix a nontorsion algebraic unit with irreducible monic polynomial $P$, degree $d$, $M=M(P)$, $H=\ln M$ and $u$ conjugates on the unit circle. At every prime where $P$ has a root $x$, put $n=\lceil\log_2p\rceil$ and $\Phi_x(h)=n^{-1}\sum_{j<n}e^{2\pi i hx^j/p}$, with the sum starting at zero. Call $t$ a surviving window at $h$ if $|\Phi_x(hx^t)|\ge1-1/n$.

For **every fixed source of measure below two**, at all sufficiently large reducing primes and all roots, the optimal number of tests for simultaneous escape of every $h\ne0$ is
```math
                         k_P=\lceil\ln(2)/H\rceil.                            \tag{1}
```
The prescribed starts $j(n-s_P)$ for $0\le j<k_P$ attain it, where $s_P=|P(1)|^2$ suffices. One can take $s_P=0$ if $|P(1)|=1$. The least possible last start, when using every starting time through it, is
```math
           B_{p,x}=\frac{\ln p-(u/2)\ln\ln p}{H}-n+O_P(1).                   \tag{2}
```
These statements include hyperbolic units with $u=0$ and use no exceptional primes. The compactness length and the prime cutoff may depend on $P$; there is no uniform lower bound on $H$ in (1). For comparison, the earlier fixed-source argument obtained disjoint optimal blocks outside an exceptional set in the hyperbolic signature. [Shared-time and fixed-source results](testing-original-power-walks-by-shared-times-on-their-own-orbits.md#exact-number-of-adjacent-blocks-at-a-fixed-algebraic-source)

## The energy of a bilateral integer carry

Write $S$ for bilateral shift. Suppose that $b\in\ell^2(\mathbb Z)$ and $c=P(S)b$ has integer entries, at least one nonzero. Then
```math
                              \sum_j |b_j|^2\ge M(P)^{-2}.                    \tag{3}
```
Indeed $c$ is square summable, so its Laurent series is a nonzero integral Laurent polynomial $C$. Under the Fourier transform, $\widehat b=C/P$ on the unit circle almost everywhere, taking the convention that the forward shift is multiplication by the variable. Parseval, the arithmetic–geometric mean inequality and Jensen's formula give
```math
    \|b\|_2^2=\int_0^1\left|\frac{C(e^{2\pi it})}{P(e^{2\pi it})}\right|^2 dt
                \ \ge\ \frac{M(C)^2}{M(P)^2}\ \ge\ \frac1{M(P)^2}.
```
Both logarithms are integrable even with roots on the circle. The squared quotient is integrable by the hypothesis on $b$. A nonzero integral Laurent polynomial has Mahler measure at least one. Thus (3) gives a source-independent lower bound $1/4$ throughout the low-measure range. [Smyth, *The Mahler measure of algebraic numbers*, equation (2)](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=1)

## The equilibrium on one window and across a join

Let $\theta$ be the mean direction of a surviving window, expressed in turns. Choose the angular deviations $\epsilon_i$ from $\theta$ in the centered half interval. Their total real-part deficit satisfies
```math
        \sum_{i=0}^{n-1}(1-\cos(2\pi\epsilon_i))\le1,\qquad
        |\epsilon_i|\le1/4,\qquad \sum_i\epsilon_i^2\le1/16.                  \tag{4}
```
The last inequality uses $1-\cos(2\pi t)\ge16t^2$ on $|t|\le1/4$, by monotonicity of $\sin y/y$. Write $q=|P(1)|\ge1$. Every fitting evaluation $P(1)\theta+\sum_j P_j\epsilon_{i+j}$ is an integer. The squared distance of $P(1)\theta$ to the integers is at most the square of the convolution term, so summing gives
```math
     (n-d)\|P(1)\theta\|_{\mathbb R/\mathbb Z}^2
          \le \|P\|_1^2\sum_i\epsilon_i^2\le \|P\|_1^2/16.
```
Consequently $\theta$ is within $O_P(n^{-1/2})$ of an equilibrium $a/q$ modulo one. On the overlap of $s$ sites from two surviving windows, the triangle inequality and (4) give $`\|\theta-\theta'\|_{\mathbb R/\mathbb Z}\le1/(2\sqrt{s})`$. With $s=q^2$ their equilibria agree for all sufficiently large $n$. For $q=1$ the equilibrium always agrees, even across disjoint windows.

Take the $k_P$ prescribed successive windows, assumed all surviving at one $h\ne0$. Let $a/q$ be their common equilibrium. On their union form the centered lifts $b_j$ of $hx^j/p-a/q$ modulo one. Their squared norm on any one window is bounded by a constant depending only on $P$, using (4) and the $O_P(n^{-1/2})$ shift of center. The entries of $P(S)b$ on all fitting shifts are integers since $P(x)=0$ modulo $p$ and $P(1)a/q$ is integral.

There is a fixed $l(P)$ such that all these integer carries whose supports lie at distance at least $l(P)$ from both ends vanish. To prove it, suppose there were nonzero carries at increasing distances from the ends. Recenter the corresponding lists at these carries and take a pointwise convergent subsequence. The window boundaries are spaced $n-O_P(1)$ apart, so any fixed neighborhood of the origin is eventually covered by a single window or by two adjoining windows. In the limit the norm squared over that neighborhood is at most $2/16$, by (4): on a fixed number of sites the $O_P(n^{-1/2})$ change in center costs $o(1)$. This holds for every fixed neighborhood, hence the bilateral limit has total squared norm at most $1/8$. Its carries remain integral, and the carry at zero is nonzero by discreteness. This contradicts (3), since $M<2$. This reasoning also allows any fixed number of prescribed windows with the same spacing. For a single window the limiting upper bound is $1/16$.

It follows that off $O_P(1)$ end sites, $b$ satisfies the exact real recurrence $P$. The values $q b_j$ on that interval agree modulo one with the phases at the nonzero character $qh$ for all $p>q$. Match their first $d$ entries by the trace pairing on $1,\alpha,\ldots,\alpha^{d-1}$, then propagate by $P$. This produces a nontrivial trace-dual character at the origin of the trimmed interval. Its unwrapped squared trace energy on that interval is $O_P(1)$ by the per-window bound and the fixed number of windows. For width $m$, the unwrapped minimum $L_m$ over nontrivial characters satisfies
```math
               L_m\asymp_P\big(e^{mH}m^{u/2}/p\big)^{2/d}                    \tag{5}
```
at every sufficiently large reducing prime. [Trace-dual minimum and propagation on a block](the-last-width-with-a-large-binary-fourier-coefficient-at-every-reducing-prime.md#the-unwrapped-least-energy)

For the prescribed windows the trimmed width is $k_P n-O_P(1)$. Since $M$ is itself an algebraic unit, $k_P H>\ln2$. Equation (5) forces the minimum at this width to diverge, proving the upper bound in (1). At a reduction of this fixed source, fewer than $k_P$ arbitrary nonzero frequency multipliers always leave a common surviving frequency by the positive Fourier moment bound. This proves optimality. The single-window proof also shows that one test suffices at every reducing prime for each fixed source with $2<M<4$, using $M^{-2}>1/16$. [Moment lower bound for arbitrary tests](testing-original-power-walks-by-shared-times-on-their-own-orbits.md#reductions-with-high-order-and-a-lower-bound-for-all-times)

## Locating the last start and a binary consequence

Equation (1) gives $n+B_{p,x}=O_P(n)$. If all windows through a given width $m$ in this range survive, neighboring starts share $n-1$ sites, so every equilibrium agrees. A bounded number of these windows cover the entire list, giving $\sum_{j<m} b_j^2=O_P(1)$. In the same compactness argument every carry going arbitrarily far from both ends now lies arbitrarily deep inside a **single** surviving window: choose its start to center the carry as closely as the endpoints allow. Thus its bilateral limit has squared energy at most $1/16$. Equation (3) again forbids an interior nonzero carry. Consequently (5) gives $e^{mH}m^{u/2}/p=O_P(1)$. In the reverse direction a sufficiently small fixed value of $e^{mH}m^{u/2}/p$ supplies by (5) an unwrapped character of squared energy at most $1/(2\pi^2)$. Its real-part deficit on every subwindow is at most one. The two bounds, monotonicity in $m$, and $m\asymp_P\ln p$ give (2).

The same energy bound (3) applies to the ordinary binary Fourier coefficient $\prod_{j<m}|\cos(\pi h x^j/p)|$. For **any** fixed unit $P$, a level $\tau$ satisfying $\tau>\exp(-\pi^2/(2M(P)^2))$ makes the total centered squared energy at most $2\ln(1/\tau)/\pi^2<M(P)^{-2}$. Use the compactness argument directly with center zero to get exact integer recurrence away from $O_{P,\tau}(1)$ end sites. Conversely small fixed unwrapped energy makes the product at least $\tau$. Thus the last width with binary magnitude at least $\tau$ is $(\ln p-(u/2)\ln\ln p)/H+O_{P,\tau}(1)$ in all signatures. In particular the same levels $\tau\ge\exp(-\pi^2/8)$ work for **every fixed** $P$ of measure below two. This bounds a binary Fourier level; the constants in its last width still depend on the source.

## A universal overlap and fully disjoint blocks for near-one units

There is also a bound independent of $P(1)$. In (1) one can always take the fixed overlap $s=64$. Moreover, for every fixed source with
```math
                  M(P)<\frac{15}{8(1+\sqrt{3/5})}=1.056578\ldots                 \tag{6}
```
one can take $s=0$, so the exact optimum is attained by wholly disjoint consecutive blocks. The degree and signature are unrestricted. The prime cutoff still depends on $P$.

Lift the window centers successively with displacements of magnitude at most $1/(2\sqrt{s})$ for $s>0$, or at most $1/2$ for $s=0$. In the overlapping case $s=64$ the angle lifts agree on all common sites, since their difference is an integer of magnitude at most $1/2+1/(2\sqrt{s})<1$. Put $v_i$ equal to the first difference of successive lifted angles. Then $pv_i$ is integral and reduces to $(x-1)hx^i$. This is nontrivial for all sufficiently large reducing primes since $P(1)\ne0$. For a bounded number of windows the total squared norm of $v$ is bounded: decompose the lifted angles into deviations about their assigned window center and a step function with a bounded number of jumps of bounded size.

If nonzero carries $P(S)v$ persisted arbitrarily far from both endpoints, translate to such a carry and take a pointwise limit. For every join assign sites to the left window up to that join and to the right window thereafter, splitting the overlap at a fixed site. Consecutive joins are $n-O(1)$ apart. A further subsequence puts at most one join at finite distance from the origin, and the limiting differences have the form
```math
          v=\Delta e+\beta\mathbf 1_{\{j\}},\qquad
          \|e\|_2\le1/\sqrt8 ,
```
where $\Delta$ is the first difference and $\beta$ the jump between the two centers, taken as zero if no join remains. The norm bound follows by adding (4) on the two original windows. The limiting $P(S)v$ still has a nonzero integer carry, so the geometric mean of $|\widehat v|$ is at least $1/M(P)$ by the proof of (3).

First take $s=64$ and $\rho=3/4$. Divide $\widehat v(z)$ by $1-\rho z$, whose modulus has geometric mean one. The filtered squared-integrable function has norm at most
```math
      \frac{2}{\sqrt8(1+\rho)}+
      \frac{1}{2\sqrt{s(1-\rho^2)}}<\frac12.
```
The first term uses the maximum of $|z-1|/|1-\rho z|$ on the unit circle, and the second uses Parseval on the geometric series. This contradicts the lower bound for every $M(P)<2$. [Triangular filtering on finite windows](forcing-an-integer-recurrence-from-consecutive-unsigned-walk-windows.md#a-determinant-bound-with-a-fixed-filter)

For disjoint blocks take $\rho=1/4$ and $w(z)=|1-\rho z|^{-2}$, again with geometric mean one. By the arithmetic–geometric mean inequality and Cauchy–Schwarz, the geometric mean of $|\widehat v|$ is at most
```math
     \int w|\widehat v|
     \le \frac12\int w+\frac{1}{\sqrt8}
                       \left(\int |z-1|^2 w^2\right)^{1/2}
     =\frac{1+\sqrt{(1-\rho)/(1+\rho)}}{2(1-\rho^2)}
     =\frac8{15}(1+\sqrt{3/5}).
```
Integrals use normalized circle measure. The Fourier coefficients of $w$ are $\rho^{|j|}/(1-\rho^2)$, and the sum of the squares of their first differences is $2/((1-\rho)(1+\rho)^3)$. This proves the displayed bound and contradicts (6).

In both cases the central recurrence for $v$ is therefore exact after discarding $O_P(1)$ sites. The bounded total squared norm of $v$ gives an unwrapped trace of bounded energy on the central block at the nontrivial character $(x-1)h$, with the appropriate initial power shift. Equation (5) excludes survival at $k_P$ blocks. The earlier lower bound still allows arbitrary choices of fewer test frequencies.
