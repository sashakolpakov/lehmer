# What sampled two-radius tests see at fast binary multipliers

At an odd prime $p$ let $n=\lceil\log_2p\rceil$, $1\ll f\le n^{1/3}$, $f\to\infty$, $K=2^{\lceil n/f\rceil}$, and $r=1/(2K)$. For $x,y\in\mathbb F_p^\times$ and a subset $J$ of $`\{0,\ldots,n-1\}`$, let $R_{x,J}(y;s)$ count the nonzero $h$ such that the centered residues of $hx^j$ and $y/(hx^j)$ have magnitude at most $ps$ for every $j\in J$. Let $S_n(x)$ be the set of distinct ordinary binary subset sums of the whole orbit.

For a fixed $0<c<1/4$, every sufficiently large $p$ has at most $p^{c+o(1)}$ exceptional multipliers outside which, simultaneously over all $y\ne0$, all $r\le s\le\sqrt2 r$, and every mask of size $k\le cf$,
```math
 R_{x,J}(y;s)=(p-1)(2s)^{2k}
             \left(1+O(n^{-4})+p^{-1/2+2c+o(1)}\right).             \tag{1}
```
A proportion $1-O(1/n)$ of all multipliers meet (1), have order at least $n$, and satisfy $|S_n(x)|\ge p/n^2$. Thus for any $k\to\infty$ with $k=o(f)$, even **every adaptively selected set of $k$ sites** has count $p^{1-o(1)}$ and ratio $R_{x,J}(y;\sqrt2r)/R_{x,J}(y;r)=(1+o(1))2^k$ at these fast binary multipliers. The sampled sites may span the entire original word. A second construction below allows every consecutive window of any prescribed sublinear length, including lengths much greater than $f$. These statements concern sampled tests at one multiplier. The aggregate ratio for genuine near-maximal counts on the full word remains open. [The full-word two-radius test and its present upper bound](when-the-reciprocal-progression-count-agrees-with-its-mean.md#measuring-recurrence-degree-by-widening-the-interval)

## Sparse masks at each prime

Put $H=\lceil n^6/r\rceil$. Exclude the roots in the prime field of all nonzero polynomials of degree less than $n$ having at most $\lfloor cf\rfloor$ nonzero integer coefficients, each of magnitude at most $H$. Since $H<p$ for large $p$, these polynomials stay nonzero modulo $p$. Their roots together number at most
```math
 n\sum_{j\le cf}\binom{n}{j}(2H)^j\le p^{c+o(1)} .
```
This exclusion applies simultaneously to the forward powers and to the inverse powers, since reversing the exponents about $n-1$ is another allowed mask.

For the arc $[-s,s]$ use the Selberg trigonometric majorant $U$ and minorant $V$ of degree $H$. They satisfy $0\le U$, $V\le\mathbf1_{[-s,s]}\le U$, have constant coefficients $2s\pm1/(H+1)$, respectively, and have absolute Fourier sums $O(\ln(2H))$. On the $2k$ coordinates the product of the $U$ is an upper bound. Subtracting the sum of the $2k$ products with one factor replaced by $U-V$ gives a lower bound by telescoping. Their independent integrals both equal $(2s)^{2k}(1+O(k/(sH)))$. [Selberg interval bounds and the product lower bound](../../solved-conjectures/research/lehmer-mahler-measure/when-an-exit-delay-first-detects-an-integer-recurrence.md)

In the Fourier expansion any nonconstant term gives a phase $uh+v/h$ with $(u,v)\ne(0,0)$ by the root exclusion, where the inverse coefficients include the nonzero scalar $y$. Summing over $h\ne0$ costs at most $2\sqrt p$ by Weil's Kloosterman bound. The total absolute error is $O(\sqrt p(2k+1)(C\ln(2H))^{2k})=p^{1/2+o(1)}$. The constant term gives $(p-1)$ times the independent integral. Since $(2s)^{2k}\ge p^{-2c-o(1)}$, this proves (1) uniformly as stated. [Complete Kloosterman estimate for orbit pairs](counting-long-geometric-progressions-on-one-modular-hyperbola.md#reciprocal-pairs-at-each-active-ratio)

For uniform $x\ne0$, the expected collision probability of the full binary sum is at most $2^{-n}+(n-1)/(p-1)$. Identical binary words give the first term. Distinct words have a nonzero difference polynomial of degree below $n$, so can collide at at most $n-1$ marks. Markov and Cauchy–Schwarz give $|S_n(x)|\ge p/n^2$ except on proportion $O(1/n)$. There are at most $n^2$ multipliers of order below $n$.

A true large full-word count can exhibit exactly the same law on its native independent masks. For example, suppose its ratio is marked by a monic irreducible unit polynomial $P$ of degree $d=O(f)$ with $n\ln M(P)+d\ln K\le(1-\epsilon)\ln p$ for fixed $\epsilon>0$. Let $N_0$ be the degree of the largest exponent of a forward or reversed mask polynomial, at most $n-1$. At a root $\alpha$ of $P$ every nonzero value of such a polynomial $G$, with coefficient magnitudes bounded by $H$, has absolute norm at most
```math
                (nH)^d M(P)^{N_0}\le p^{1-\epsilon+o(1)} .
```
Thus all its nonzero native values remain nonzero at the prime. If both the forward and reversed masks are linearly independent over the rationals at $\alpha$, the same Fourier proof gives (1) there. This includes any consecutive mask of length at most $d$ in the indicated $k\le cf$ range. For a reciprocal $P$, independence of the forward mask suffices, by the automorphism interchanging $\alpha$ and $\alpha^{-1}$. The measured two-radius gain on these masks records their rank in both the generic and native cases. [Arithmetic cost forced by a large count](when-the-reciprocal-progression-count-agrees-with-its-mean.md#bounding-the-volume-by-the-first-and-last-blocks)

## Every consecutive sublinear window at one genuine orbit

Fix any integer function $m(n)\to\infty$ with $m(n)=o(n)$. There are arbitrarily large primes and multipliers $x$ of order at least $n$, with degrees $d\to\infty$ along the construction, for which
```math
 |S_n(x)|=p^{1-o(1)},\qquad
 R_{x,J}(y;r)=p^{1-o(1)},\qquad
 \frac{R_{x,J}(y;\sqrt 2 r)}{R_{x,J}(y;r)}=(1+o(1))2^d              \tag{2}
```
simultaneously for every consecutive window $d\le|J|\le m(n)$ and every $y\ne0$. The native polynomial has consecutive nonzero coefficients, so the examples persist after excluding substitutions $Q(T^a)$ with $a>1$.

For each fixed $d\ge2$ use the multinacci unit $\beta_d$, whose monic irreducible polynomial is $P_d(T)=T^d-T^{d-1}-\cdots-1$. Its unique expanding conjugate is the positive root $\beta_d\in(1,2)$, so $M(P_d)=\beta_d<2$. The primes completely split in its normal closure have positive density. Remove those dividing a norm of $\beta_d^i-1$ for $i\le n$, which cost relative density zero by the dyadic norm product. All binary equalities and inequalities at width $n$ transfer to each remaining reduction for sufficiently large $p$ at this fixed $d$, because a nonzero word difference has absolute norm at most $n^d M(P_d)^{n-1}<p$. [Multinacci polynomial and the scalar reduction](the-typical-frozen-move-radius-at-high-order-multinacci-marks.md#unrestricted-moves-and-the-actual-scalar-reductions)

Words forbidding $d$ consecutive ones represent distinct real values at $\beta_d$. Indeed after a highest differing digit at $i$, in successive blocks of $d$ lower positions at least the weight of the smallest digit in each **complete** block is missing. Even in the bounding infinite word the sum of all lower weights is at most $\beta_d^i$: the largest infinite pattern in this comparison repeats $d-1$ ones and a zero, and its normalized sum is $(\sum_{j=1}^{d-1}\beta_d^{-j})/(1-\beta_d^{-d})=1$. A finite lower word has strict inequality, by extension using zeros. Restricting every $`d`$th digit to zero already supplies at least $2^{n-\lceil n/d\rceil}$ such words.

For a consecutive forward prefix of length $t\ge d$ the first $d$ centered readings form a lattice of covolume $1/p$ in the initial-value space. All starts at radius $s\le2r$ correspond exactly to lattice points of $s C_t(P_d)$, where $C_t$ bounds the maximum of all $t$ real readings by one. This follows from $`2r\|P_d\|_1<1`$. The volume is between $(c/d)^d M(P_d)^{-(t-1)}$ and $2^d$, the upper bound coming from the first $d$ readings. Thus for fixed $d$ the volume prediction $ps^d\mathrm{vol}(C_t)$ is $p^{1-o(1)}$ at $s=r$ and $s=\sqrt2r$, uniformly through $t\le m(n)$. The lattice covering estimate and reciprocal equidistribution at a fixed ratio then give
```math
 R_{x,[0,t)}(y;s)=(1+o(1))p s^{2d}\mathrm{vol}(C_t)^2
```
at both radii uniformly over $y,t$. For clarity the covering estimate uses $A^j$, $0\le j<d$, of norm $e^{O(d)}$ for the recurrence shift $A$ at **every** $t\ge d$. Its relative covering radius is exponentially small in $\ln p/d$ when the volume prediction exceeds a fixed power of $p$. Smoothing the box and applying Weil's bound uses just this estimate and a starting-value count above $p^{3/4+\epsilon}$, both uniform in $t$. Substituting $hx^a$ for $h$ handles a window starting at any index $a$. [Lattice covering, reciprocal equidistribution and the two volume bounds](when-the-reciprocal-progression-count-agrees-with-its-mean.md#a-lattice-in-the-space-of-real-initial-values)

Finally take $d\to\infty$ diagonally, choosing $p$ so large at each fixed $d$ that $m(n)\ge d$, the errors are at most $1/d$ in the radius ratio after division by $2^d$, and the count exponent is at least $1-1/d$. This proves (2). The diagonal assertion makes no claim of positive density uniform in $d$.
