# Counting angles of near-unit frequencies of a binary sum at one prime

Fix a nontorsion algebraic unit with monic minimal polynomial $P$, degree $d$ and $H=\log M(P)<\log 2$. At each prime $p$ with $P(x)=0$ in $\mathbb F_p$, set $n=\lceil\log_2p\rceil$. Let $\mu$ be the distribution of the sum of independent fair binary digits on $1,x,\ldots,x^{n-1}$, and use the Fourier convention with positive sign in the exponent. Put

~~~math
 T(h)=\pi^{-1}\sqrt{-2\log|\widehat\mu(h)|},\qquad
 B(r)=\{h\in\mathbb F_p:T(h)\le r\}.
~~~

Write $[a]_p$ for the centered representative of a residue. One marked frequency in this spectral ball gives a degree-independent test. Uniformly over reducing primes and their scalar roots as $p\to\infty$,

~~~math
 \max_{h\in B(1/n)}\frac{n|[h]_p|}{p}\longrightarrow
                              \sqrt{1-e^{-2H}}.                          \tag{1}
~~~

The two coordinates $n([h]_p,[hx^{n-1}]_p)/p$ of the frequencies in that same ball converge as sets, in Hausdorff distance, to the entire closed disk of radius $\sqrt{1-e^{-2H}}$. The dimension $d$ affects their density within the disk. The limiting radius depends only on the measure.

In particular fix $0<c<1$. It would suffice to prove the following finite-group implication at all sufficiently large primes, or on one density-one set of primes. For each multiplier of order at least $n$ with fewer than $e^{n/16}$ distinct binary sums and $|B(1/n)|\ge p^{9/10}$, require **one** $h\in B(1/n)$ with $n|[h]_p|/p\ge c$. This would give

~~~math
             \log M(\alpha)\ge
              \min\big(1/16,-\tfrac12\log(1-c^2)\big)
~~~

for every nontorsion unit. Indeed a fixed source with $H$ below that minimum has at most $O_P(n^d e^{nH})$ binary sums by the embedding box, and the ball count below is $p^{1-H/\log2+o(1)}>p^{9/10}$. Splitting primes have positive density. Those with a marked root of order below $n$ have density zero, by the norms of $\alpha^j-1$ for $j\le\lceil\log_2(2X)\rceil$ in each dyadic interval $(X,2X]$. Formula (1) then contradicts the implication. Its unrestricted finite-group inequality remains open. [Embedding bound and reduction to primes](a-finite-degree-cutoff-when-capped-subset-sums-miss-one-residue.md)

## What a single observed angle proves at the prime

This bound holds at every odd prime and every multiplier in $\mathbb F_p^\times$, without prescribing an algebraic source. Put $A=\mathrm{supp}(\mu)$ and $g=\log|A|/n$. For any nonzero $h$ define

~~~math
 v(h)=\frac{|\tan(\pi[h]_p/p)|}{\sqrt{\exp(\pi^2T(h)^2)-1}},
 \qquad
 \psi(v)=\tfrac12\big((1+v)\log(1+v)+(1-v)\log(1-v)\big)
~~~

with $0\log 0=0$. Then $0\le v(h)\le1$ and $g\ge\psi(v(h))$. In particular, if $h\in B(r)$ and $|[h]_p|\ge par$ for $0<a\le1$, the actual binary count satisfies

~~~math
 |A|\ge\exp\!\left[n\,\psi\!\left(
            \frac{a\pi r}{\sqrt{\exp(\pi^2r^2)-1}}\right)\right].
~~~

The exponent per site tends to $\psi(a)\ge a^2/2$ as $r\to0$ at fixed $a$. Thus even one qualifying character forces a positive exponential rate on its own list.

Indeed write $Y$ for the fair endpoint, $S=(-1)^{\epsilon_0}$ for the first bit sign, and $Z=\exp(2\pi i hY/p)-\widehat\mu(h)$. Its variance is $1-|\widehat\mu(h)|^2$ and $|\mathbb E(SZ)|=|\widehat\mu(h)\tan(\pi [h]_p/p)|$ by independence. With $m(Y)=\mathbb E(S\mid Y)$, Cauchy–Schwarz gives $\mathbb E m(Y)^2\ge v(h)^2$. The first-bit information in nats is $\mathbb E\psi(m(Y))$. The function $t\mapsto\psi(\sqrt t)$ is increasing and convex on $[0,1]$, by its Taylor coefficients $1/((2j)(2j-1))$ for $t^j$, $j\ge1$. Hence this information is at least $\psi(v(h))$. At any shorter prefix width the corresponding first-bit information is at least as large, since the extra sites add independent noise. The entropy increment at each width equals that first-bit information: conditional on the first bit the remaining sum is a translate of the preceding word scaled by $x$. Summing gives $\log|A|\ge H(Y)\ge n\psi(v(h))$, where $H(Y)$ denotes Shannon entropy. Finally $|\tan(\pi[h]_p/p)|\ge\pi|[h]_p|/p$. [Related unnormalized single-bit Fourier contrast](../2026-12-14/one-prime-frequency-reads-the-last-bit-at-the-full-short-width.md)

## The normalized frequency ball

Let $v_j$ be the column of integral power-basis coordinates of $\alpha^j$, $G_n=\sum_{j<n}v_jv_j^{\mathsf T}$, $W_n=\sqrt{\det G_n}$, and $s_n=(W_n/p)^{1/d}$. All indices $j$ begin at zero. Earlier radial counts give $W_n\asymp_P e^{nH}n^{u/2}$, where $u$ counts unit-circle roots. They give a bijection between the small centered frequency trajectories and the points of the dual evaluation lattice

~~~math
     \Lambda_x=\mathbb Z^d+p^{-1}\mathbb Z(1,x,\ldots,x^{d-1})^{\mathsf T}.
~~~

In detail, if $y_j=[h x^j]_p/p$, then $\sum_j y_j^2\le T(h)^2$ by the log-cosine bound. Every shift of $P$ applied to $y$ is integral, and is zero when $`T(h)\|P\|_2<1`$. The trajectory is then $y_j=v_j^{\mathsf T}v$ for $v\in\Lambda_x$. Conversely every such $v$ with $`\|G_n^{1/2}v\|<1/2`$ is the unique centered lift of its character in that ball. Taylor expansion gives $`T(h)^2=\|G_n^{1/2}v\|^2+O(\|G_n^{1/2}v\|^4)`$. [Radial annuli and the exact recurrence lattice](../2026-12-09/the-near-unit-frequency-annuli-of-the-ordinary-subset-sum-cayley-graph.md)

The Euclidean lattice $G_n^{1/2}\Lambda_x$ has determinant $s_n^d$, covering radius $O_P(s_n)$, and shortest length at least $c_P s_n$. To see both radius estimates, multiplication by $\alpha$ has an integral matrix $C$, and $C^{\mathsf T}$ preserves $\Lambda_x$ since the primal kernel is an ideal. The shifts $(C^{\mathsf T})^jv$, $0\le j<d$, of any nonzero rational $v$ are independent by irreducibility of $P$. Their $G_n$ norms are bounded by $`O_P(\|v\|_{G_n})`$ because each of the next $d$ readings of the fixed recurrence is bounded by a constant times the Euclidean norm of the last $d$ readings. Taking the determinant of these shifted vectors proves the lower bound for the shortest length. Minkowski supplies a vector of length $O_d(s_n)$, and its $d$ shifts span a sublattice with a fundamental parallelepiped of diameter $O_P(s_n)$.

For any sequence $r\to0$ with $s_n/r\to0$, the points $w=G_n^{1/2}v/r$ of $B(r)$ converge to the unit ball both in Hausdorff distance and in distribution under uniform counting. Voronoi cells have diameter $O_P(s_n/r)$ on this scale, and the discrepancy between the two radial boundaries is $O(r^2)$. In particular

~~~math
               |B(r)|=\frac{p\kappa_d r^d}{W_n}
                         \big(1+O_P(r^2+s_n/r)\big),                   \tag{2}
~~~

where $\kappa_d$ is the unit ball volume. This applies to $r=1/n$. The same cell argument applies to bounded Lipschitz functions of $w$ and to intersections with half-spaces. [Related recovery of the degree from the radial counts alone](../2026-12-12/reading-the-degree-from-two-consecutive-energy-shells-at-one-prime.md)

## Two end coordinates and the determinant ratio

The linear map taking $w$ to the first and last readings divided by $r$ has rows $v_0^{\mathsf T}G_n^{-1/2}$ and $v_{n-1}^{\mathsf T}G_n^{-1/2}$. Write $a_n$ for the squared length of either row and $b_n$ for their inner product. Removing either endpoint from $G_n$ leaves a matrix of determinant $W_{n-1}^2$, since the columns after removing the first are a shift by $C$, and $|\det C|=1$. Removing both leaves determinant $W_{n-2}^2$. The rank-one and rank-two determinant identities give

~~~math
 a_n=1-\frac{W_{n-1}^2}{W_n^2},\qquad
 b_n^2=\left(\frac{W_{n-1}^2}{W_n^2}\right)^2-
                          \frac{W_{n-2}^2}{W_n^2}.                     \tag{3}
~~~

Here $W_n$ in fact has an asymptotic equivalent $c(P)e^{nH}n^{u/2}$ with $c(P)>0$. In embedding coordinates, divide each expanding row $(\lambda^j)_{j<n}$ by $\lambda^{n-1}$, each neutral row by $\sqrt n$, and leave contracting rows alone. The Hermitian Gram tends to a positive block diagonal matrix: the contracting and the reversed expanding blocks are Gram matrices of square-summable geometric sequences, and the neutral block tends to the identity by geometric summation. Cross terms between the two ends tend to zero by truncating their sequences to fixed, disjoint ends. The other cross terms tend to zero after the neutral normalization. The basis-change determinant is fixed in $n$. This proves the equivalent, so (3) gives $a_n\to1-e^{-2H}$ and $b_n\to0$. Taking the linear images of the balls in (2) proves (1) and the disk assertion. In distribution the two readings converge to $\sqrt{1-e^{-2H}}$ times the first two coordinates of a uniform vector in the real $d$-ball. This includes degree two, for which the pair is uniformly distributed over the disk.

There is an exact finite-width interpretation. The integer coefficient evaluation map with columns $v_j$ onto $\mathbb Z^d$ has the identity as its first $d$ columns. Its integer kernel has the shifts of $P$ as a basis by monic division. If its matrix is $[I\ B]$, a second integer kernel basis consists of the columns of $[-B^{\mathsf T}\ I]^{\mathsf T}$, understood as the vertical stacking of $-B$ over $I$. The bases are related by a unimodular matrix and $\det(I+B^{\mathsf T}B)=\det(I+BB^{\mathsf T})$. Thus $W_n^2=\Delta_{n-d}(P)$ for $n\ge d$, with $\Delta_0=1$. Formula (3) reads the reciprocal of the Gram ratio directly from the squared length of either endpoint row. [Degree-squared determinant target](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Arguments of the complex eigenvalues themselves

Choose the Fourier sign so that $\widehat\mu(h)=\prod_j(1+e^{2\pi i h x^j/p})/2$. Within $B(r)$ its argument modulo $2\pi$ is $\pi\sum_j y_j$. We claim that its principal argument divided by $\pi r$, under uniform counting on $B(r)$, converges in distribution to

~~~math
              \sqrt{J(P)}\ U_1,\qquad
              J(P)=\sum_{P(\lambda)=0,\ |\lambda|\ne1}
                      \frac{|1-|\lambda|^2|}{|1-\lambda|^2},          \tag{4}
~~~

where $U_1$ is the first coordinate of a uniform real $d$-ball. Consequently each angular interval on this scale has a limiting proportion determined by the integral of $(1-t^2)^{(d-1)/2}$ on its rescaled interval in $[-1,1]$, divided by the integral on the whole interval.

The squared length of the corresponding linear functional of $w$ is the squared norm of the orthogonal projection of the constant word onto the real recurrence space. In the normalized complex embedding rows from (3), the inner products with the constant word tend, at each end, to the sums of the corresponding geometric sequences. At each neutral row they tend to zero since $1$ is not a root of $P$. Thus the squared norm converges to the sum over the two ends of the squared norms of evaluation at one on the span of these square-summable sequences.

For completeness let $a_i$ be the distinct disk roots specifying one end, conjugating parameters as needed to identify the geometric sequences with the Hardy kernels $k_{a_i}(z)=(1-\bar a_i z)^{-1}$. These parameters are the contracting conjugates for one end and reciprocals of expanding conjugates for the other, up to conjugation. In their span an orthonormal basis consists of

~~~math
        \frac{\sqrt{1-|a_i|^2}}{1-\bar a_i z}
                   \prod_{j\lt i}\frac{z-a_j}{1-\bar a_j z}.
~~~

Each rational function belongs to the indicated span by partial fractions. Its norm is one since each prefactor in the product has modulus one on the circle. Its orthogonality to the earlier kernels follows from its zeros there and the reproducing identity for a geometric sequence. Summing the squared moduli of these basis functions at one gives $\sum_i(1-|a_i|^2)/|1-a_i|^2$. Replacing an expanding root by its inverse gives exactly its term in (4). Real and complex projection give the same norm because the rows and the constant word are closed under conjugation. This proves (4) by (2). In particular $\sum_j y_j=O_P(r)$ throughout the ball, so the principal argument has no wrap for all large primes.

## The collision sum before and at mixing

Let $k$ independent copies of the ordinary fair word be added and $k$ more be subtracted, and denote their endpoint law by $\nu_k$. For $k/\log p\to\infty$ and $k s_n^2\to0$,

~~~math
               p\nu_k(0)\sim
                      \frac{p}{\pi^{d/2} k^{d/2} W_n}.                \tag{5}
~~~

There is also a formula on the critical scale. Put $\mathcal L_n=s_n^{-1}G_n^{1/2}\Lambda_x$, a lattice of determinant one. Uniformly when $k s_n^2$ belongs to any compact subinterval of $(0,\infty)$,

~~~math
          p\nu_k(0)=\sum_{z\in\mathcal L_n}
                     e^{-\pi^2 k s_n^2\|z\|^2}+o_P(1).                 \tag{6}
~~~

Indeed $p\nu_k(0)=\sum_h |\widehat\mu(h)|^{2k}$. Outside a fixed sufficiently small spectral ball the sum costs at most $p e^{-c_P k}=o(1)$ in both ranges. Inside it the Taylor expansion gives Gaussian weight $`e^{-\pi^2 k\|v\|_{G_n}^2}(1+o(1))`$ uniformly on each fixed ball in $\sqrt k G_n^{1/2}v$. The rest is bounded by Gaussian tails using $`T(h)^2\ge\|v\|_{G_n}^2`$. Covering and packing from above bound the number in each radius-$`j`$ ball in the scaled lattice by $O_P(1+j/(s_n\sqrt k))^d$. In (5) the mesh tends to zero: the Riemann sum times its cell volume tends to $`\int_{\mathbb R^d}e^{-\pi^2\|z\|^2}\,dz=\pi^{-d/2}`$. In (6) the scaled shortest length stays bounded below, giving uniform summable tails before taking the growing cutoff.

The largest relative pointwise error of $\nu_k$ equals $p\nu_k(0)-1$ by nonnegativity of its Fourier multipliers. For error $1/2$ the first acceptable $k$ is of order $s_n^{-2}$, with constants depending on $P$. At a sufficiently large fixed multiple of $s_n^{-2}$, (6) and lattice packing give an error less than $1/2$. At a sufficiently small fixed multiple, the shortest vector has weight greater than $1/2$. This leaves the shape of the critical lattice visible in the return probability. All quantities in the angular test (1) come from a single fair word before this repeated convolution.

## A uniform error when the degree grows

At any fixed radius $0<r<1/4$ with $`r\|P\|_2<1`$, define the observed squared first-coordinate maximum

~~~math
          E(p,x,r)=\max_{h\in B(r)}\frac{[h]_p^2}{p^2r^2}.
~~~

For $n\ge2d$ put $m=n+d-1$. There is an absolute $C$ such that, with

~~~math
       S=C d^{3/2}\sqrt m\exp\big(((m-1)H-\log p)/d\big),
~~~

one has

~~~math
  0\le a_n-E(p,x,r)\le C(r^2+S/r),\qquad
  0\le a_n-(1-e^{-2H})
           \le\frac{2(d-1)H+d\log n}{n-d}.                             \tag{7}
~~~

The dimension only enters the displayed error terms. Consequently the single radius $r_n=\exp(-n^{1/3}\log^{2/3}(2n))$ gives $E(p,x,r_n)=1-e^{-2H}+o(1)$ for all sources and roots with $H\le1/16$ and $d=o((n/\log n)^{2/3})$. In this range $r_n^2+S/r_n$ is smaller than every fixed negative power of $n$, so the additive error in reading the measure is $O(d\log n/n)$. In particular if a source is marked at prime width $n=d^2+d$, the same statistic differs from $1-\Delta_{d^2-1}(P)/\Delta_{d^2}(P)$ by less than every fixed negative power of $d$ as $d$ grows.

For the first bound, apply Minkowski in $G_m^{1/2}\Lambda_x$ to obtain a nonzero $v$ of $G_m$ norm at most $C\sqrt d(W_m/p)^{1/d}$. Its first $d$ transpose-companion shifts all have $G_n$ norm bounded by this same quantity because their readings are subwindows of the original $m$ sites. They span a sublattice, so the covering radius at width $n$ is at most $C d^{3/2}(W_m/p)^{1/d}$. The embedding Gram determinant bound recalled in the [one-ratio reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) gives $W_m\le m^{d/2}e^{(m-1)H}$, by the Vandermonde determinant and Hadamard. This proves the claimed radius bound $S$ uniformly in $P$.

Every point counted by $B(r)$ has exact recurrence, which gives the upper bound $E\le a_n$. Conversely the Euclidean ball of radius $r(1-C_0r^2)$ in $G_n^{1/2}$ coordinates has all its lattice-point characters in $B(r)$, with an absolute constant $C_0$, by the coordinatewise log-cosine expansion. Approximate the extremum of the first row on a concentric ball of radius $r(1-C_0r^2)-S$ by a lattice point at distance at most $S$. The row has norm $\sqrt{a_n}\le1$. This gives the first error in (7) after squaring. If the smaller radius is nonpositive the estimate follows by enlarging the absolute constant. For the second error use $W_{n-1}^2/W_n^2=1/R_{n-d}(P)$ and $0\le\log R_{n-d}(P)-2H\le(2(d-1)H+d\log n)/(n-d)$ from the same Gram determinant bound.

Finally $`\log\|P\|_2\le C\sqrt d\log(2d)`$ at the stated measure cap. Under the growing-degree assumption this is $o(n^{1/3}\log^{2/3}(2n))$, whereas $n/d$ divided by $n^{1/3}\log^{2/3}(2n)$ tends to infinity. Thus $`r_n\|P\|_2<1`$ and $S/r_n$ decays faster than any fixed power of $1/n$. This gives (7) on the prescribed radius without a source-dependent onset beyond the stated growth conditions. [Confluent coefficient estimate](a-uniform-error-for-reading-the-degree-from-two-prime-field-word-tests.md#integer-representatives-of-the-separating-relation)

The prime dyad for this last assertion does contain roots. With $n=d^2+d$ and $X=2^{n-1}$, the Vandermonde discriminant bound $|\mathrm{disc}(P)|\le d^d e^{2(d-1)H}$ gives $\log|\Delta_{\mathbb Q(\alpha)}|+d\log(2d)=O(d\log(2d))=o(\log X)$. Hence the degree-one prime estimate gives $X^{1-o(1)}$ primes in $(X,2X)$ with a scalar reduction, uniformly at $H\le1/16$. Omitting the prime divisors of the norms of $\alpha^k-1$ for $k\le(2X)^{1/3}$ costs at most $O(d X^{1/3}+X^{2/3})$ primes: the $`k`$th absolute norm is nonzero and at most $2^d e^{kH}$. Thus $X^{1-o(1)}$ primes remain at which every scalar mark has multiplicative order greater than $p^{1/3}$. All of them measure $1-1/R_{d^2}(P)$ at the same width to the precision just proved. A sequence of vanishing determinant margins would be visible at that many primes in each of its own degree dyads. [Uniform degree-one prime estimate and its discriminant hypothesis](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#an-effective-count-of-degree-one-reductions)

## An equivalent angular inequality expressed entirely at prime marks

Write $`H_*`$ for the infimum of positive logarithmic Mahler measures of nontorsion algebraic units. Take one prescribed radius $r=\exp(-10\sqrt n)$. At each odd prime retain the residues $x$ satisfying

~~~math
              \mathrm{ord}_p(x)\ge n,\qquad B(r^2)\ne\{0\}.
~~~

Assign value $+\infty$ to an empty minimum. Then

~~~math
        \liminf_{p\to\infty}\ \min_{x\ {\rm passing}} E(p,x,r)
                              =1-e^{-2H_*}.                            \tag{8}
~~~

The equality persists after discarding any density-zero set of primes. Thus a positive gap is equivalent to a single implication for some $c>0$. At every sufficiently large prime and every multiplier of order at least $n$, the existence of one nonzero character in $B(r^2)$ must imply that some $h\in B(r)$ has $|[h]_p|\ge cpr$. That character itself certifies positive ordinary binary growth at its particular input by the single-character estimate above. The same exact limit holds with the alternative eligibility test $|B(r)|\ge\sqrt p$ in place of the inner-ball condition.

Here is a proof at every passing mark. Put $m=\lceil\sqrt n/10\rceil<0.11\sqrt n$ for all large $n$, and $L=n-m$. If a nonzero $h_0$ lies in $B(r^2)$, the Euclidean norm of its centered phase sequence is at most $r^2$. For each $1\le j\le\lfloor1/(2r)\rfloor$ the centered sequence of $jh_0$ is exactly $j$ times that sequence. The bound $-\log\cos(\pi t)\le\pi^2 t^2$ for $|t|\le1/4$ gives $T(jh_0)\le r$, and the residues are distinct since $p>1/r$. Consequently $|B(r)|\ge1/(3r)$ for large $n$. This lower estimate holds under the alternative eligibility test as well. For the fair binary prefix of width $L$ every Fourier amplitude on $B(r)$ is at least $\exp(-\pi^2r^2/2)$, since the product has fewer cosine factors. Thus its squared Fourier mass exceeds $2^m$ by $1/r=\exp(10\sqrt n)$. If all $2^L$ prefix values were distinct, Parseval would give squared Fourier mass $p/2^L\le2^m$. A collision therefore supplies a nonzero signed relation $F$ of degree less than $n-m$, removing any initial monomial and fixing the leading coefficient to be one. Both its end coefficients are units.

With $J=\lfloor1/(4(m+1)r)\rfloor$, there are $(J+1)^{m+1}>p$ words in digits $0,\ldots,J$ on the first $m+1$ positions, since $(m+1)\log(J+1)\ge n-O(\sqrt n\log n)>\log p$. A collision gives a second nonzero relation $D$ of degree at most $m$, with $`r\|D\|_1\le1/4`$. At any nonzero $h\in B(r)$ the centered trajectory on all $n$ sites satisfies both $F$ and $D$ over the rationals because the corresponding shifted sums are integers of absolute value less than one. Here $`r\|F\|_1<1`$.

Extend this nonzero trajectory bilaterally with $F$. Applying $D$ yields an $F$-trajectory vanishing on $n-\deg D\ge\deg F$ consecutive sites, hence everywhere. The monic rational gcd of $F,D$ therefore annihilates the bilateral trajectory. This gcd is integral as a monic divisor of $F$. The first gcd equation, multiplied by $p$ and reduced modulo $p$, shows the gcd vanishes at $x$. Choose one of its marked monic irreducible factors $P$. Its degree $d$ is at most $m$ and its constant term is a unit. A cyclotomic factor of conductor $q$ has $q\le2\varphi(q)^2\le2m^2<n$, contrary to the order test. All complex roots of $P$ have modulus less than two because $P$ divides the signed monic $F$. Thus $`\|P\|_1\le3^d`$. Since $`r\|P\|_1<1`$, **all** the trajectories in $B(r)$ satisfy this same $P$ exactly, by applying it modulo one on every window.

Let $l$ be the shortest nonzero length of $G_n^{1/2}\Lambda_x$. Under the inner-ball hypothesis $l\le r^2$ by the trajectory of $h_0$. Under the alternative count hypothesis, at least $\sqrt p$ lattice points lie in the ball of radius $r$. Disjoint balls give $\sqrt p\le(1+2r/l)^d$, hence $l\le4rp^{-1/(2d)}$ in that case. A trajectory of norm $l$ can be extended forward $d$ more sites with total norm at most $(1+d^2 96^d)l$. Indeed start with its last $d$ readings. The monic recurrence generates these and the next $d$ readings with series numerator of degree below $d$ and coefficient one-norm at most $`3^d\sqrt d\,l`$, by multiplying the initial readings by the reversed polynomial and truncating. Since every root has modulus less than two, each coefficient through degree $2d$ of the inverse of the reversed polynomial is bounded by $2^{2d}\binom{3d}{2d}\le32^d$. This gives the claimed continuation bound. The first $d$ successive shifts are independent in the same lattice as above, and each has at most that norm. Their parallelepiped gives a covering radius at most $d(1+d^2 96^d)l$. Under either hypothesis this is $r\exp(-\Omega(\sqrt n))$. For the first bound on $l$, use $d\log96<0.51\sqrt n$ and $-\log r=10\sqrt n$. For the second use $d^2\log96<0.06n$ and $(\log p)/2>0.34n$ eventually.

The extremum approximation from (7) now gives $E(p,x,r)\ge a_n-o(1)\ge1-e^{-2H(P)}-o(1)$ uniformly on the passing marks. This proves the lower side of (8). In fact the observed value estimates this source's $1-e^{-2H(P)}$ to $O(\log n/\sqrt n)$. The $d$ independent shifts all have $G_n$ norm less than one, so $W_n/p\le1$ by taking their determinant. Since $W_n\ge e^{(n-d)H(P)}$, one has $H(P)\le\log p/(n-d)\le1$ eventually and the second error in (7) applies.

For the reverse side take a fixed nontorsion unit with $H<1/4$. The preceding fixed-source argument gives $|B(r)|=p^{1-H/\log2+o(1)}>\sqrt p$ and $|B(r^2)|=p^{1-H/\log2+o(1)}>1$ because $d$ is fixed and $\log r=o(n)$. Such a source has positive-density split primes of order at least $n$, by the norm exclusion used above. At these marks $s_n/r\to0$, giving $E(p,x,r)\to1-e^{-2H}$ by (2) and (3). The degree-ten Lehmer example has $H<1/4$, so such $H$ can be taken arbitrarily close to $`H_*`$. This proves (8). The equivalence with the inner-ball test uses just the existence of one nonzero character there. A uniform positive lower bound on the resulting maximum remains open.

## Polynomial radii using a longer word for the inner test

Write $B_j(t)$ for the fair spectral ball at word length $j$. At each prime let $m=\lceil n/\log n\rceil$. Retain the multipliers with $`\mathrm{ord}_p(x)\ge n`$ and at least one nonzero $`h_0\in B_{n+m}(1/n^2)`$. On these marks we have the exact identity

~~~math
       \liminf_{p\to\infty}\ \min_{x\ {\rm retained}}
          \max_{h\in B_n(1/n)}\frac{n^2[h]_p^2}{p^2}=1-e^{-2H_*}.       \tag{9}
~~~

Again an empty minimum is infinite and any density-zero set of primes can be omitted. This uses polynomial tolerances and $m=o(n)$ extra readings for the eligibility test. The output character uses exactly the original $n$ sites.

Indeed $2^n>p$ for odd primes, so there is a signed monic relation $F$ with unit constant term and degree below $n$. There is also a nonzero integral relation $D$ of degree at most $m$ and coefficient magnitudes at most $J=\lfloor n^2/(4(m+1))\rfloor$. The number $(J+1)^{m+1}$ of such digit words exceeds $p$ for all large $n$ because its logarithm is at least $(1-o(1))n$. Apply both relations to the centered trajectory of $h_0$. Each shifted sum is integral, and its absolute value is below one by the length bound $1/n^2$ and the coefficient bounds. Extend the trajectory bilaterally using $F$. Applying $D$ leaves an $F$-trajectory vanishing on at least $n+m-\deg D\ge n$ consecutive sites, so $D$ also annihilates the extension.

Let $G$ be the monic minimal rational recurrence of the extension. It divides $F$ and $D$, so is integral with unit constant term and degree $1\le d\le m$. Reduction of its first recurrence equation shows $G(x)=0$ modulo $p$. Any marked irreducible factor is nontorsion at all sufficiently large $n$. For a cyclotomic factor with conductor $q$ one would have $q\ge n$, whereas $\varphi(q)\gg q/\sqrt{\log(2q)}\gg m$ uniformly in this range. For the elementary estimate, if $q$ has $k\ge2$ distinct prime factors, the $`i`$th smallest is at least $2i-1$ for $i\ge2$. Thus $q/\varphi(q)\le2\prod_{j=1}^{k-1}(1+1/(2j))\ll\sqrt k$, and $2^k\le q$. The case of one prime factor is immediate. Consequently $`\log M(G)\ge H_*`$, including when $G$ has several irreducible factors or repeated roots.

Inside the real $d$-dimensional space of trajectories of $G$ of length $n$, take the $d$ consecutive windows starting at offsets $0,\ldots,d-1$ of the observed trajectory of $h_0$. Each has norm at most $1/n^2$ and is, modulo one, the phase list of a character. They are independent over the reals. A dependence on these rational columns would give a nonzero rational polynomial of degree below $d$ annihilating the trajectory on $n$ consecutive sites. Its output still obeys $G$, hence vanishes bilaterally, contradicting minimality. Their integer span therefore covers the trajectory space to Euclidean distance at most $d/(2n^2)$. Each vector in that lattice, reduced modulo one, is still the full list of phases of one character.

The squared norm $a_n(G)$ of the first coordinate functional on this space is $1-1/R_{n-d}(G)$ by (3) and the integer kernel identity. Both hold for any monic polynomial with unit constant term. The Gram minimum and Jensen give $R_{n-d}(G)\ge M(G)^2$ regardless of root multiplicities. Use the lattice just constructed to approximate the maximizing direction on the radius-$`1/n`$ ball, shrinking the radius by $d/(2n^2)+O(n^{-3})$ before approximation as in (7). The resulting vector has centered phases in the fair ball $B_n(1/n)$. This proves the lower side of (9) with an absolute error $O(d/n+n^{-2})=O(1/\log n)$. This lower bound only needs the sublattice generated by the shifts of $h_0$.

For the other side fix a source with $H<1/4$. At its scalar reductions, the cost $W_{n+m}/p$ tends to zero exponentially since $m=o(n)$ and $W_j\asymp_P e^{jH}j^{u/2}$. Minkowski in the recurrence lattice at width $n+m$ then supplies a nonzero centered character with $T_{n+m}(h_0)\le1/n^2$. At the positive-density reductions of order at least $n$, the outer maximum tends to $1-e^{-2H}$ by (1). Taking $H$ to the infimum proves (9).
