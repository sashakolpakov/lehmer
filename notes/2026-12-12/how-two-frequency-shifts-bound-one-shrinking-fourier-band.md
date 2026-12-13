# How two frequency shifts bound one shrinking Fourier band

Write $n=\lceil\log_2p\rceil$ at an odd prime. For $x\in\mathbb F_p^\times$ put $L(h)=-\sum_{j<n}\log|\cos(\pi h x^j/p)|$ and $`N_x(A,w)=\#\{h:A\le L(h)\le A+w\}`$. Write $b_n(x)$ for the largest size of a dissociated subset of the $n$ positions. Let $0<a_1<1$ be fixed.

Suppose $x$ is marked by a nontorsion algebraic unit $\alpha$ of degree $d$ and Mahler measure $M$ with $n^d M^{n-1}<p$. At every sufficiently large prime and every such root, allowing $\alpha,d,M$ to vary,
```math
 \frac{N_x(A,w)}p\ll_{a_1}(w+e_n)\exp[-c_{a_1} b_n(x)],
 \qquad e_n=\sqrt d\,(M^{n-1}/p)^{1/d},
 \quad 0\le A\le a_1\log p,\quad 0\lt w\le1 .                         \tag{1}
```
Here $b_n(x)\gg n\min(1,\log M)$. The bound has a factor linear in the log-band width down to $e_n$. Throughout any fixed interval $h_0\le\log M\le(1-\epsilon)\log2$, the exponential saves a uniform fixed power of $p$. Degrees up to a sufficiently small multiple of $\epsilon\log p/\log n$ qualify. For any fixed nontorsion unit of measure below two the hypothesis holds eventually at every reducing prime, and $e_n\asymp_\alpha p^{-(1-\log_2 M)/d}$. A second criterion below uses only the original count of Fourier amplitudes at least $1/2$. The unrestricted single-band saving remains open. [Single-annulus criterion](a-single-shrinking-annulus-for-the-binary-sum-problem-in-a-prime-field.md)

## A finite estimate for an arbitrary multiplier

Choose two additive frequency shifts $k_1,k_2\in\mathbb F_p$ and a positive integer $K$. Let $v_{ji}$ be the centered real representative of $k_i x^j/p$ modulo one. Form the real $n$-by-two matrix $V$ with entries $K v_{ji}$. Suppose its smaller singular value is $\gamma>0$. Put
```math
 a_j=K(|v_{j1}|+|v_{j2}|),\qquad
 S_1=\sum_{j\lt n}a_j,\qquad S_4=\sum_{j\lt n}(1+a_j)^{3/4}a_j^{1/4}.
```
Choose any $0<r<1$ and define $c_r=\log(2/(1+r))$, $\mu_r=\log(1+r^p)/p$, $J_r=2\pi r/(1-r)$ and $D=\log2-c_r-\mu_r-(A+w+J_r S_1)/n$. Then
```math
 \frac{N_x(A,w)}p\ll
 (1+S_4)^2\left(\frac{w}{\gamma^2}+\frac1K\right)
 \exp\!\left(-\frac{b_n(x)\max(D,0)^2}{8\log^2(1-r)}\right).       \tag{2}
```
This test concerns the actual centered residues at one prime. The two shifts may be linearly dependent over the finite field.

For a uniform starting frequency $h$, put $\theta_j$ equal to the centered representative of $hx^j/p$. On the real unit square with coordinates $t=(t_1,t_2)$, consider
```math
 F_h(t)=-\sum_{j\lt n}\log|\cos(\pi(\theta_j+V_j\cdot t))|.
```
At each grid point $t=(i_1,i_2)/K$ with $0\le i_1,i_2<K$, this is the loss at $h+i_1k_1+i_2k_2$. Averaging the number of band hits on this grid and dividing by $K^2$ gives exactly $N_x(A,w)/p$.

Poles cut the square by straight lines. On each open cell the Hessian of $F_h$ dominates $\pi^2 V^\top V$, hence $\pi^2\gamma^2 I$. On such a cell the area between levels $A,A+w$ is $O(w/\gamma^2)$, independently of $A$. Indeed, minimize $F_h$ on the closed cell, extending it by $+\infty$ on poles. From a minimizer each admissible radial restriction has outward derivative at least $\pi^2\gamma^2 s$ at radius $s$. The difference of squared radii across the band is therefore at most $2w/(\pi^2\gamma^2)$. Integrate in polar coordinates, allowing a boundary minimizer and rays cut by the sides of the square. Both sublevel sets are convex on the cell. For every convex subset of the unit square its grid count differs from $K^2$ times its area by $O(K)$, for either open or closed boundaries. Indeed the differing grid squares meet the convex boundary of uniformly bounded perimeter, whose $O(1/K)$ neighborhood has area $O(1/K)$. A segment or point also has grid count $O(K)$. Subtracting the strict lower sublevel from the closed upper sublevel gives $O(K^2 w/\gamma^2+K)$ band points per cell. No sampled grid point lies on a pole because $p$ is odd.

Let $Z$ be the number of pole lines meeting the square, counted with multiplicity. There are $O((1+Z)^2)$ cells. At site $j$ the number $Z_j$ of poles is at most $1+a_j$ and its expectation is exactly $a_j$. Indeed the image of that square under the phase functional is an interval of length $a_j$ whose starting offset from $\theta_j$ is an integer multiple of $1/p$. Averaging over its $p$ possible translates counts exactly $pa_j$ half-integer crossings summed over the translates. The endpoints cannot be half-integers. Thus $`\|Z\|_{L^4}\le S_4`$ by Minkowski's inequality.

To estimate the probability that the square has a hit, use
```math
 G_r(s)=\log2-c_r-\log|1+r e^{2\pi i s}|\le -\log|\cos(\pi s)|.
```
This follows by squaring $(1+r)|1+z|\le2|1+rz|$ on the unit circle. The function is $J_r$-Lipschitz. At any start whose square has a hit, $\sum_j G_r(\theta_j)\le A+w+J_r S_1$. The dissociated-sublist exponential moment for $\log|1+r e^{2\pi i s}|$ therefore bounds the fraction of such starts by $\exp[-b_n(x)\max(D,0)^2/(4\log^2(1-r))]$. Cauchy–Schwarz bounds the expected number of cells times this activity indicator by $O((1+S_4)^2)$ times the square root of this fraction. This proves (2). [Moment bound (3) for the smooth observable](../../solved-conjectures/research/lehmer-mahler-measure/how-many-singular-values-of-the-forward-affine-walk-can-be-large.md#exponential-moments-of-a-bounded-approximation)

With just one nonzero shift $k$, writing $v_j$ for its centered phase slopes gives the simpler center-uniform bound $`N_x(A,w)/p\ll\|v\|_1+\sqrt{w}\,\|v\|_1/\|v\|_2`$. On a parameter interval of length $K$, the second derivative between poles is at least $`\pi^2\|v\|_2^2`$. Each branch contributes at most $`2+O(\sqrt w/\|v\|_2)`$ sampled points by the one-dimensional radial bound. The expected number of branches is at most $`1+K\|v\|_1`$. Divide by $K$ and let $K\to\infty$.

## Two shifts at a reducing prime, uniformly in degree

Use the order $O=\mathbb Z[\alpha]$, the index-$`p`$ ideal $I=\ker(O\to\mathbb F_p,\alpha\mapsto x)$, and its trace dual $I^\vee$. Each $c\in I^\vee$ represents a frequency by its readings $`\mathop{\mathrm{Tr}}(c\alpha^j)`$ modulo one, since its trace character factors through $O/I$. Put $R_\sigma=\max(1,|\sigma\alpha|)^{-(n-1)}$. In the real Minkowski space, divide each coordinate by $R_\sigma$ and use squared Euclidean length $\sum_\sigma |z_\sigma|^2$, counting both embeddings in a complex pair. The Euclidean dual of the scaled $I^\vee$ is given by coordinatewise conjugation of the oppositely scaled $I$, because the trace pairing becomes the Euclidean pairing after conjugation. For nonzero $z\in I$ its integral norm is divisible by $p$, as $zO\subset I$. AM–GM bounds the dual minimum below by
```math
        \sqrt d\,(p\prod_\sigma R_\sigma)^{1/d}
          = \sqrt d\,(pM^{-(n-1)})^{1/d}.
```
Write $D_0=(M^{n-1}/p)^{1/d}$ and let $\Lambda$ be the scaled trace lattice. For $s=C_0D_0$ with a sufficiently large absolute $C_0$, the dual Gaussian mass away from zero, $`\sum_{z\in\Lambda^*\setminus\{0\}}e^{-\pi s^2\|z\|^2}`$, is less than $1/4$. Indeed let $m$ be the dual minimum. Disjoint balls of radius $m/2$ bound the number of points of norm at most $(j+1)m$ by $(2j+3)^d$. On the shell $`jm\le\|z\|<(j+1)m`$ the exponential is at most $\exp(-\pi C_0^2 j^2d)$. Sum over $j\ge1$.

For any target $y$ in the scaled space, choose $X\in\Lambda$ with probability proportional to $`e^{-\pi\|X-y\|^2/s^2}`$. Poisson summation and the dual tail bound place the normalizing mass between $3s^d/(4\det\Lambda)$ and $5s^d/(4\det\Lambda)$, uniformly in the center. Completing the square gives for every linear form $l$ and real $t$
```math
 \mathbb E e^{t\langle l,X-y\rangle}
   \le \tfrac53\exp(s^2t^2\|l\|^2/(4\pi)).
```
Chernoff's bound in both directions and tail integration give $`\mathbb E|\langle l,X-y\rangle|\ll s\|l\|`$. Each trace reading has linear-form norm at most $\sqrt d$ in these coordinates, since $R_\sigma|\sigma\alpha|^j\le1$. Consequently there is a lattice approximation for which the sum of the absolute reading errors at positions $0,n-1$ **plus the average absolute error on all sites** is $O(e_n)$. This last assertion follows by taking the expectation of the three nonnegative terms. It permits larger errors at individual intermediate sites. [Trace coordinates for approximating prime frequencies](../../solved-conjectures/research/lehmer-mahler-measure/how-a-real-conjugate-forces-escape-from-the-central-arc.md)

Dimitrov's theorem applied to the unit and its inverse gives conjugates $z_-,z_+$ with $|z_-|,|z_+|^{-1}\le r_d=2^{-1/(4d)}$. Take two native vectors with readings $c_j^-=\Re(z_-^j)$ and $c_j^+=\Re(z_+^{j-n+1})$, respectively. They arise from a single real embedding coordinate or a pair of conjugate coordinates. They satisfy $|c_j^-|\le r_d^j$, $|c_j^+|\le r_d^{n-1-j}$ and $c_0^-=c_{n-1}^+=1$. [Dimitrov, The Schinzel–Zassenhaus conjecture](https://annals.math.princeton.edu/articles/22975)

From $n^d M^{n-1}<p$ we have $d\le\log p/\log n$ and $e_n<\sqrt d/n=o(1)$ uniformly. In fact the shift construction needs only $d=o(n)$ and $e_n=o(1)$. Multiply each test vector by $C e_n$ for a large constant $C$ to be chosen depending only on $a_1$. Approximate in the trace lattice by the Gaussian argument and take $K=\lfloor(C e_n)^{-1}\rfloor$ in (2). Endpoint readings are centered for large $p$, and rows $0$ and $n-1$ of $V$ differ from the two coordinate vectors by $O(1/C)+o(1)$, since $n/d\to\infty$. Hence $\gamma\ge1/2$. Centering an intermediate reading only decreases its absolute value. The average absolute error bound and $\sum_{j<n}r_d^j\ll d$ give $S_1\ll d+n/C$. Hölder gives $S_4\le(n+S_1)^{3/4}S_1^{1/4}\ll n$, without any individual bound on intermediate errors. Take the smoothing parameter $r$ close enough to one and then $C$ large enough, both in terms of $a_1$. The centered deviation in (2) is at least $(1-a_1)\log2/2$ for sufficiently large $p$.

For any binary word difference $W$ of width $n$ with $W(\alpha)\ne0$, its nonzero absolute integral norm is at most $n^dM^{n-1}<p$. Thus all binary fibers at $x$ are native. The native dissociation bound gives $b_n(x)\gg n\min(1,\log M)$. Dobrowolski's lower bound at $d\le n$ then gives $b_n(x)\gg n(\log\log n/\log n)^3$, allowing bounded degrees by Northcott. Hence halving the positive coefficient of $b_n(x)$ absorbs the $O(n^2)$ prefactor in (2) uniformly. This proves (1). [Native rank bound](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md#erasing-positions-from-prescribed-supports) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

## A criterion using the count of peaks at amplitude one half

Let $`B=\#\{h:L(h)\le\log2\}`$ and impose the order cutoff of the fixed-amplitude inverse theorem, $`\mathop{\mathrm{ord}}_p(x)\ge (\log_2p)\log_2\log_2\log_2p`$. For fixed $0<\theta<1$ set $b_\theta=\theta/(2(1-\theta))$. Uniformly at primes and eligible marks with $B\ge p^\theta$, the count bound (1) holds with
```math
                         e_n\le n^{-b_\theta+o(1)}.
```
Here the inverse theorem gives native faithfulness directly in place of the sufficient norm bound $n^dM^{n-1}<p$. In fact it supplies a unit with $n\log M+(1/2-o(1))d\log n\le(1-\theta)\log p+o(n)$ and the exact original binary partition. Thus $d\le(2-2\theta+o(1))\log p/\log n$ and
```math
 \frac{\log p-(n-1)\log M}{d}
 \ge (1/2-o(1))\log n+\frac{(\theta-o(1))\log p}{d}
 \ge \left(\frac1{2(1-\theta)}-o(1)\right)\log n .
```
Multiply the reciprocal exponential by $\sqrt d\le\sqrt n$ to obtain the mesh estimate. In particular $d=o(n)$ and $e_n=o(1)$, sufficient for the Gaussian construction and (2). Native faithfulness then gives the dissociation bound used to absorb its polynomial prefactor. For each fixed $b<b_\theta$ and $n^{-b}\le w\le1$, the count is consequently $\ll_{a_1}p w\exp(-c_{a_1}b_n(x))$ at all sufficiently large primes. In particular $\theta>1/3$ suffices at width $n^{-1/4}$. On sequences with $B=p^{1-o(1)}$ this applies for every fixed polynomial width exponent.

Furthermore the first $d$ powers are rationally linearly independent, so $b_n(x)\ge d$. Together with $b_n(x)\gg n\log M$ and the converse estimate $\log(p/B)\ll n\log M+d\log n$, this gives $b_n(x)\gg\log(p/B)/\log n$. For $p^\theta\le B\le p^{1-\eta}$ with $\eta>0$ fixed, (1) saves a factor $\exp(-c_{a_1,\eta} n/\log n)$ in addition to the width factor. A fixed-exponent saving uniform as $\log M\to0$ remains open. [Fixed-amplitude inverse bound (2) and its converse](reading-a-small-degree-unit-from-the-number-of-large-binary-frequencies.md#a-direct-estimate-from-the-fourier-amplitudes)

## What the exact ratio under a multiplicative shift gives

The endpoint quotient under $h\mapsto xh$ yields a different, paired estimate. Suppose $x^n\ne\pm1$ and $0<w\le1$. In **any collection of disjoint log bands** of width at most $w$, the total number of adjacent pairs $(h,xh)$ lying together in one of the bands is
```math
 \ll \min\left(p\sqrt w+1,
      \ pw\log(2/w)+p/q+1\right),                                    \tag{3}
```
where $q$ is the shortest nonzero integer sup norm in the lattice $v\equiv c u\pmod p$, $c=(x^n+1)/(x^n-1)$. This bound includes center collisions between endpoints of closed bands only if those endpoints are assigned to a single band.

Indeed the endpoint log cosines differ by at most $w$. By subtracting their squared cosines one obtains
```math
 \left|\sin(\pi h(x^n-1)/p)\sin(\pi h(x^n+1)/p)\right|\le e^{2w}-1.
```
For the first estimate one factor must be $O(\sqrt w)$. For the second, centered integer representatives of $(u,v)=(h(x^n-1),h(x^n+1))$ satisfy $|uv|\ll p^2w$. A rectangle $|u|\le U$, $|v|\le V$ contains $O(1+UV/p+(U+V)/q)$ lattice points. For the rectangle norm the inverse first minimum is at most $\max(U,V)/q$ and the product of the inverse minima is $O(UV/p)$ by the determinant bound. The lattice-point estimate follows by counting along rows parallel to a shortest primitive vector, or by the successive-minima bound in dimension two. Cover the hyperbolic region by a box $|u|\ll pw$, $|v|\le p/2$ and dyadic boxes in $|u|$ from $\max(1,pw)$ to $p/2$. Their number is $O(\log(2/\max(w,1/p)))$, and the sum of their side lengths is $O(p)$. When $pw<1$, the first box contributes only the origin after taking $|u|<1$. The resulting logarithmic count of boxes is absorbed into $p/q$ since $q\ll\sqrt p$ by pigeonhole. This proves (3). For each prime at most $O(nQ^2)$ choices of $x$ have $q\le Q$ when $Q<p$ and the quotient is defined, by counting the ratios and then the at most $n$ roots of each possible $x^n$.

The paired count allows a sparse band to contain isolated points of many frequency orbits. Exact cyclotomic-unit independence already bounds an exact-level multiplicity by two for high-order multipliers. Inequality (2) controls a whole positive-width band at one multiplier by sampling it along additive shifts whose angular curvature can be measured. [Exact multiplicity, formula (4)](../../solved-conjectures/research/lehmer-mahler-measure/one-singular-value-identifies-a-high-order-binary-affine-walk.md#all-times-for-primitive-generators-and-exact-multiplicity)
