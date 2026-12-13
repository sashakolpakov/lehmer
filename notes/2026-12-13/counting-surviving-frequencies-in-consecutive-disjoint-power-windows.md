# Counting surviving frequencies in consecutive disjoint power windows

Let $p$ be prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ with $\varphi(\mathop{\rm ord}(x))>n-2$. Let $E_k=E_k(p,x)$ consist of frequencies $h$ for which **every one** of the $k$ consecutive disjoint windows passes
```math
     \left|\frac{1}{n}\sum_{i=0}^{n-1}e_p(hx^{jn+i})\right|\ge1-1/n,
       \qquad 0\le j\lt k,\qquad e_p(a)=e^{2\pi i a/p}.
```
This count includes zero. There are absolute constants $C$ and $p_0$ with the following property. At every $p>p_0$ and $5\le k\le n$, if $|E_k|>n^{Ck}$ then some marked nontorsion algebraic unit of degree below $n$ has $M^k<2$. In particular a bound $M\ge2^{1/5}$ for all nontorsion units would give **polynomially many** surviving frequencies in the five disjoint windows. Conversely a fixed unit with $M^5<2$ gives exponentially many at its large eligible reductions. A single-survivor inverse is known with a fixed overlap. [Overlapping-window Hankel theorem](forcing-an-integer-recurrence-from-consecutive-unsigned-walk-windows.md)

There is a quantitative bound even below the transition. When $|E_k|>n^{Ck}$, the proof supplies a monic unit polynomial $P$ with a marked nontorsion irreducible factor, $H=\ln M(P)$, $kH<\ln2$ and
```math
   \ln |E_k|\le \frac{\ln3}{A-2H}(\ln p-knH)_++O(k\ln n),
             \qquad A=-\ln(\sqrt2\cdot0.452)>0.44.                            \tag{1}
```
Here $A-2H$ is bounded below by a positive absolute constant. The marked irreducible factor has log measure at most $H$. The constants throughout are absolute. The polynomial size threshold concerns the number of surviving frequencies, so it allows exceptional individual survivors.

## Pairing frequencies without paying for a jump between windows

In a surviving window choose its mean direction $\theta$ in turns and deviations $e_i$ in the centered half interval. The sum of $1-\cos(2\pi e_i)$ is at most one, hence $|e_i|\le1/4$ and $\sum e_i^2\le1/16$. Call a site large if $|e_i|>1/100$. There are at most 625 such sites. Keep their positions and the intervals of width $10^{-5}$ containing their deviations. Also record the interval of width $10^{-6}$ containing the mean direction in $[0,1)$. There are $\exp(O(k\ln n))$ possible records on $k$ windows. Choose a largest class $S$.

On all other sites, $1-\cos(2\pi t)\ge 2\pi^2(1-\pi^2/30000)t^2$. Thus the vector of small-site deviations on each window has squared norm at most $b=[2\pi^2(1-\pi^2/30000)]^{-1}$. Call a pair good if the squared difference of its small-site vectors is at most $2b(1+10^{-3})$ on **each** window. If a pair fails, color it by one failing window. In one window a set of $m$ vectors of squared norm at most $b$ cannot have all pairwise squared distances greater than $2b(1+10^{-3})$ at $m\ge1001$. Indeed the sum over unordered pairs is at most $m^2b$, by subtracting the mean. Thus the graph of bad pairs has clique number less than $J=R_k(1002)$ by the multicolor Ramsey theorem. The elementary greedy bound gives $\ln J=O(k\ln(2k))$: on successively choosing vertices, retain a monochromatic neighbor class of size at least a $1/k$ fraction of the remaining neighbors in a complete bad subgraph; after $1002k$ choices some color has occurred at least 1002 times. By Turán's theorem, some vertex $h_0$ has at least $|S|/J-1$ good neighbors. Together with $h_0$ itself they therefore number at least $|E_k|\exp(-O(k\ln n))$.

Use the differences $g=h-h_0$ for all these neighbors and $h=h_0$. They are distinct. On each block their phases have real lifts $a_i=c+f_i$, with $c=\theta(h)-\theta(h_0)$ of magnitude at most $10^{-6}$. The large-site errors now contribute at most $625\cdot10^{-10}$ in squared norm and the other sites obey the good-pair bound. Consequently on every window
```math
                  \sum_{i} f_i^2\le2b(1+10^{-3})+625\cdot10^{-10}<0.1016.     \tag{2}
```
These are genuine lifts even at the joins. The center difference across a join has magnitude at most $2\cdot10^{-6}$.

Put $N=kn$, $m=N-1$, and $v_i=a_{i+1}-a_i$ for each tape, indexed from zero. The integers $pv_i$ reduce to $(x-1)gx^i$. A row of $r\le n-1$ consecutive differences uses angles from at most two blocks. Apply on the right the determinant-one triangular filter with entries $\rho^{j-i}$ for $i\le j$, $\rho=0.999$. By (2) the filtered row is a multiple, of bounded coefficient, of $(1,\rho,\ldots,\rho^{r-1})$ plus a vector of norm at most
```math
        \frac{2\sqrt{2\cdot0.1016}}{1+\rho}
                     +\frac{2\cdot10^{-6}}{\sqrt{1-\rho^2}}\lt c=0.452.           \tag{3}
```
Indeed extend the deviations on the row by zero. The filtered first difference has bilateral operator norm $2/(1+\rho)$. Cropping the left edge adds a multiple of the common geometric vector, and the filtered center jump contributes the second term in (3). [Finite-row filter and the endpoint term](forcing-an-integer-recurrence-from-consecutive-unsigned-walk-windows.md#a-determinant-bound-with-a-fixed-filter)

## One recurrence common to the entire family

Take $r=\lceil0.88n\rceil$. Every $r$-square determinant drawn from **all** rows of width $r$ of **all** tapes has modulus at most $c^r+O(r c^{r-1})<1/p$. This is the determinant expansion in (3), since two copies of the common line have zero determinant; the strict/exponential gain uses $0.88\ln(1/c)>\ln2$. All rows, scaled by $p$, lie in the same line modulo $p$, including rows drawn from different tapes and shifts. Their normalized determinant belongs to $p^{-1}\mathbb Z$, so every one vanishes. Take a primitive integer right-kernel vector, with $a,b$ leading and trailing zeros. Trim these ends on every tape and extend bilaterally by the remaining exact rational recurrence.

Let $P$ be the primitive integer joint minimal recurrence, equivalently the least common multiple over the rationals of the individual minimal recurrences with content removed. Write $d=\deg P\le r-1-a-b$. With a nonzero good neighbor, $d\ge1$. Its first fitting recurrence on the corresponding tape gives $P(x)=0$ modulo $p$. For every fixed initial position on the extended tapes, all width-$`d`$ rows with any of the first $d$ starting offsets, on all tapes jointly, span $\mathbb Q^d$. If a coefficient vector of smaller width annihilated this span, propagation by $P$ would make it a common recurrence of degree less than $d$.

On the shortened interval of length $L=m-a-b$, choose $d$ independent such initial rows. Translate each by $D=L-2d+1$ sites to form a second matrix. The common recurrence gives right multiplication by the same companion shift to power $D$. The mixed determinants again have rank at most one modulo $p$ after the integer scaling. Thus the primitive power resultant has measure $M(P)^D$ bounded by $p$ times the measure of the normalized determinant pencil. This works for a primitive, possibly nonmonic $P$: the characteristic polynomial of the rational companion gives proportionality over $\mathbb Q$, and the power resultant is primitive by reduction against the monic polynomial $T^D-Z$. The filtered rows in that pencil have residual norm at most $2c<1$ and bounded common-line coefficient, so its measure is $O(1)$. Since $D\ge kn-2r$, this yields
```math
                 H=\ln M(P)\le\frac{\ln p+O(1)}{kn-2r}
                         \le\frac{\ln2+o(1)}{5-1.76}<0.215.                    \tag{4}
```
Therefore $P$ has unit leading and constant coefficients and can be made monic. No marked cyclotomic factor is possible under the order condition, since its degree would be at least $\varphi(\mathop{\rm ord}(x))>n-2$. [Primitive Hankel pencil and its power resultant](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#one-survivor-supplies-the-polynomial)

## Counting with a maximal determinant

Write $u_i$ for each extended exact tape on the original interval of $m$ positions, and let $e_i=v_i-u_i$. The unit endpoints of $P$ imply that $p u_i$ are integers with the correct geometric congruence on the entire tape, by propagation in both directions. Thus each $e_i$ is integral and supported within the original two trimmed ends. Let $a',b'$ be the smallest lengths covering the front and back errors jointly across all tapes. Put $R=d+a'+b'\le r-1$ and $D=m-2R+1=kn-2R$.

Let $X$ be the set of width-$`d`$ rows of the exact tapes with starts $2a'+l$, $0\le l<d$. It spans by the joint minimal recurrence. Choose $d$ rows from $X$ maximizing the absolute determinant, denoted $D_{\max}>0$. They may come from different tapes and use the same shift on different tapes. Form a pencil of $R$ rows from the actual tapes, each row being its initial segment times $Z$ minus its translate by $D$. For the first $a'$ rows use starts $0,\ldots,a'-1$ on any one tape attaining the maximum front error length. For the next $d$ rows use starts $a'+l$ on the tapes and at the offsets of the maximizing rows. For the last $b'$ rows use starts $R-b',\ldots,R-1$ on any one tape attaining the maximum back error length. Empty corners require no choice.

Replacing the inputs by exact tapes gives a pencil of rank at most $d$ over $\mathbb Q(Z)$, since every width-$`R`$ row is in one common recurrence space. The change consists only of the upper left $a'$-square and lower right $b'$-square corners. Each is anti-triangular with a nonzero integral extreme entry on the anti-diagonal, the first also multiplied by $Z$. Initial rows miss the opposite end errors and final rows miss the front, since $k\ge5$ and $R\le0.88n+1$. In the complementary-minor identity the two rank bounds force the selection of both complete corners. Their determinants have Mahler measure at least one. The remaining middle minor has measure $D_{\max}M(P)^D$ by the companion identity. The actual full pencil therefore has measure at least that large.

For the upper estimate apply the triangular filter to its rows, then shrink the common-line direction by $(1+R)^{-1}$ while fixing its orthogonal complement. Each filtered row from either end now has norm at most $c+O(1/R)$. Averaging the logarithm of Hadamard's bound over $|Z|=1$ gives the factor $\sqrt2(c+O(1/R))$ per row by Jensen's inequality, since the mean squared norm of $Zu-v$ is $`\|u\|^2+\|v\|^2`$. Restore the line shrinkage at cost $1+R$. Hence
```math
      \ln(pD_{\max})+(A-2H)R
                   \le \ln p-knH+\ln(1+R)+O(1).                             \tag{5}
```
This is the end-restored determinant estimate with the middle rows selected from the entire family. [Corner factorization and circle average](forcing-an-integer-recurrence-from-consecutive-unsigned-walk-windows.md#exact-threshold-at-a-fixed-number-of-windows)

All members of $X$ belong to the lattice $\Lambda=\mathbb Z^d+p^{-1}\mathbb Z(1,[x]_p,\ldots,[x^{d-1}]_p)$, of covolume $1/p$. Its sublattice generated by the maximizing rows has index $I=pD_{\max}\ge1$. By Cramer's rule every element of $X$ has coordinates in $[-1,1]^d$ in this row basis. Within any one coset of its integer span at most $3^d$ points can have coordinates in this box. Thus $|X|\le 3^d I$. At the single offset $2a'$, the first entry already distinguishes the different $g$ modulo $p$ after scaling by $p$. This proves
```math
              \ln|E_k|\le\ln I+d\ln3+O(k\ln n).
```
Put $\tau=A-2H>0.01$ by (4). From (5), $\ln I+\tau R\le\ln p-knH+O(\ln n)$. As $d\le R$, $\ln I\ge0$ and $\ln3/\tau>1$, combining the two inequalities proves (1).

If $kH\ge\ln2$, (5) gives $\tau R\le\ln(1+R)+O(1)$ since $p\le2^n$. Thus $R$ is absolutely bounded. The bounded degree and Mahler measure leave finitely many possible $P$, each of positive Mahler measure in logarithmic units by its marked nontorsion factor. Equation (4) now bounds $k$ as well. Every $M(P)$ is an algebraic unit, being up to sign the product of the exterior roots of a monic unit polynomial. Hence none of the finitely many products $M(P)^k$ equals two. A fixed positive gap above two contradicts (5) for all sufficiently large $n$. This proves the strict conclusion uniformly over $5\le k\le n$.

## The spectral entropy at the degree scale

Write $F(n)=(\ln n/\ln\ln n)^3$ and $\mathcal D=\liminf_{\deg\alpha\to\infty} F(\deg\alpha)\ln M(\alpha)$ over nontorsion units. If $\mathcal D<\infty$, put $k=\lfloor v F(n)\rfloor$ at any fixed $v>0$. Equations (1) and (4) imply
```math
 (\ln2-v\mathcal D)_+
 \ \le\ \limsup_p\max_x \frac{\ln|E_k(p,x)|}{n}
 \ \le\ \min\!\left\{\ln2,\frac{\ln3}{A}(\ln2-v\mathcal D)_+\right\}.          \tag{6}
```
Here $x$ ranges over the prescribed totient condition. For $v\mathcal D>\ln2$ the count is at most $\exp(O(k\ln n))$ for all eligible marks at all sufficiently large primes. Indeed for each $0<D_1<\mathcal D$, the marked unit of degree below $n$ satisfies $H\ge D_1/F(n)$ for large $n$, using bounded-degree finiteness. Also $H=o(1)$ by (4). If $v\mathcal D>\ln2$ the strict unit conclusion excludes every large count. The same upper statement holds for every $v>0$ if $\mathcal D=\infty$.

For the lower bound use reductions with $\ln p=d_0(\ln d_0)^4+O(1)$ of degree-$`d_0`$ units realizing the liminf. They may be chosen of order greater than $2n^2$. At log measure $H_0$ the unsigned-walk moment $Q=p^{-1}\sum_h|n^{-1}\sum_{i<n}e_p(hx^i)|^{2n^2}$ is at least $\exp[-nH_0-d_0\ln(2+4n^2)]$ by native integer norm packing. Its dilations have nonnegative Fourier coefficients. The mean over $h$ of the product over $k$ dilations is therefore at least $Q^k$, and outside the simultaneous annuli it is at most $e^{-2n}$. Thus $|E_k|\ge p(Q^k-e^{-2n})$, giving (6) since $kd_0\ln n=o(n)$ and $F(d_0)\sim F(n)$. The same argument at any fixed nontorsion unit with $kH_0<\ln2$ gives $|E_k|\ge\exp((\ln2-kH_0)n-o(n))$ at all its sufficiently large reducing primes. [Degree-scale reductions and positive Fourier moments](testing-original-power-walks-by-shared-times-on-their-own-orbits.md#reductions-with-high-order-and-a-lower-bound-for-all-times)

One can also stack several copies of a frequency set. For $m_0\ge1$ with $5\le km_0\le n$, if
```math
                     |E_k|>p^{1-1/m_0}\exp(C k\ln n),
```
there is a marked nontorsion unit with $M^{km_0}<2$. Map $E_k^{m_0}$ to the $m_0-1$ differences $h_j-x^{jkn}h_0$ for $1\le j<m_0$. Some fiber has size at least $|E_k|^{m_0}/p^{m_0-1}$. Apply the record and good-pair construction on all $km_0$ windows in this fiber. The differences of the two chosen tuples have the form $(g,x^{kn}g,\ldots,x^{(m_0-1)kn}g)$, with $g\ne0$. The resulting difference list is a single geometric tape on all $km_0 n$ sites, with small joins by the separate records. The single-tape version of (4)–(5) gives the claim. The remaining issue for the five disjoint windows is whether **even one** nonzero frequency can survive without a low-measure unit.
