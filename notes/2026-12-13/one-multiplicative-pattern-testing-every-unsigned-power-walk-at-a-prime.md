# One multiplicative pattern testing every unsigned power walk at a prime

Put $n=\lceil\log_2 p\rceil$. At a multiplier $x$ of order greater than $2n^2$ define
```math
 \Phi_x(h)=\frac1n\sum_{j=0}^{n-1}e^{2\pi i h x^j/p},\qquad
 A_x=\{h\in\mathbb F_p^\times:|\Phi_x(h)|\ge1-1/n\},\qquad
 \Delta_x=\ln\frac{p}{1+|A_x|}.
```
The added one counts the constant character in the density. For $U\subseteq\mathbb F_p^\times$, say $A_x$ contains a dilate of $U$ if $hU\subseteq A_x$ for some $h\ne0$. Let $m_p$ be the least size of a set $U$ such that **no** eligible $A_x$ contains a dilate of $U$. This set of test directions can depend on the prime. It is shared by every multiplier and every starting frequency at that prime. The results below ensure its existence for all sufficiently large primes.

Define $`H_*=\inf_\alpha\ln M(\alpha)`$ and $\mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)$ over nontorsion algebraic units, where $F(v)=(\ln v/\ln\ln v)^3$ for large $v$. Write $f=F(n)$. Then
```math
 \liminf_{p\to\infty}\min_x\Delta_x/n=H_*,
 \qquad
 \limsup_{p\to\infty}\frac{m_p}{f}=\frac{\ln2}{\mathcal D}
           \le \frac{4\ln2}{9},
 \qquad
 \limsup_{p\to\infty}m_p<\infty\ \Longleftrightarrow\ H_*>0 .
 \tag{1}
```
The right side of the middle equality is zero if $\mathcal D=+\infty$. For any fixed positive integer $k$ with $`kH_*>\ln2`$, a uniformly drawn $k$-element test set works simultaneously at all eligible $x$ with probability tending to one. For $`kH_*<\ln2`$, there are arbitrarily large primes with a single eligible multiplier at which **every** $k$-element test set has a dilate in the annulus. The strict statements leave the equality case undecided. These conclusions use both an every-mark upper bound and a count of the multipliers close enough to attain it. [Scalar count at radius $1/n$](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md#counting-the-eigenvalues-in-one-shrinking-outer-annulus)

## A direct counting argument for a shared test set

If $U$ is a uniform $k$-subset, the probability that some $hU$ is contained in a given $A_x$ is at most $p e^{-k\Delta_x}$ by counting the choices at each $h\ne0$. Under Lehmer the scalar annulus bound gives $\Delta_x\ge c n$ for an absolute $c>0$. Summing over the at most $p$ multipliers gives probability at most $p^2 e^{-kcn}$. Thus any fixed $k>2\ln(2)/c$ suffices for the boundedness assertion.

For the reverse bound use $s=n^2$ and let $Q_s=p^{-1}\sum_h|\Phi_x(h)|^{2s}$. The function $|\Phi_x|^{2s}$ has nonnegative Fourier coefficients summing to one, with constant coefficient $Q_s$. Indeed it is the characteristic function of the difference of two independent endpoints sampled with replacement. Hence the mean of $\prod_{u\in U}|\Phi_x(hu)|^{2s}$ is at least $Q_s^k$ by the all-zero choice of coefficients. Outside the simultaneous annulus the product is at most $(1-1/n)^{2s}\le e^{-2n}$. The constant character has mass $1/p$. In particular **every** $k$-set has a nonzero successful dilation whenever
```math
                         Q_s^k>e^{-2n}+1/p .
```
At arbitrarily large eligible reductions of a fixed unit of log measure $H$, the native support gives $Q_s\ge e^{-nH-o(n)}$. This proves that $`kH_*<\ln2`$ makes any $k$-set insufficient along some infinite sequence of primes. At degree-scale reductions attaining a finite $\mathcal D$, the support bound gives $Q_s\ge\exp[-(\mathcal D+o(1))n/f]$. Thus $k/f\to v$ with $v\mathcal D<\ln2$ also makes all $k$-sets insufficient along these primes. [Degree-scale and fixed-source estimates for the unsigned walk](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md#how-many-steps-suffice-for-the-arithmetic-lower-bound)

To get the upper bound with the sharp constant when $k/f\to v>0$, use a dissociated subset of $b$ sites, meaning that all its binary subsums differ. For $`h\in A_x\cup\{0\}`$ the centered phases at $(x-1)h$ have sum of squares at most one, by the adjacent-difference estimate below. On a maximizing subset $J$ of sites the Riesz product
```math
             \prod_{j\in J}\big(1+\tfrac12\cos(2\pi h'x^j/p)\big)
```
has average one over $h'$ by character orthogonality and dissociation. At $h'=(x-1)h$ it is at least $(3/2)^b e^{-C}$, since $`\ln(1+\tfrac12\cos(2\pi t))\ge\ln(3/2)-C\|t\|^2`$ with absolute $C$. Averaging gives $b\le(\Delta_x+C)/\ln(3/2)$. In particular the marks with $\Delta_x<n/\sqrt f$ have $b=O(n/\sqrt f)$. The measured-rank counting theorem bounds their number by $\exp(O(1+b_0^2/n))=\exp(O(n/f))$ with $b_0$ the common upper bound on $b$. [The rank catalogue, inequality (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

If $v\mathcal D>\ln2$, pick $0<D_0<\mathcal D$ with $vD_0>\ln2$. The scalar one-frequency coefficient gives $\Delta_x\ge D_0 n/f$ at every eligible mark for large $p$. The probability that any mark in the small-rank list contains a dilate is at most $\exp(O(n/f))p\exp(-kD_0n/f)=o(1)$. For the remaining marks it is at most $p^2\exp(-kn/\sqrt f)=o(1)$. The two strict inequalities on $v$ give the middle equality in (1), including the zero value when $\mathcal D=+\infty$. These arguments use the scalar theorem and the rank catalogue directly. The following estimates identify the threshold at each individual mark and the sharp fixed-integer test.

## A smaller centered ball inside the same annulus

For $r>0$ let $B_x(r)$ consist of all $h\in\mathbb F_p$ for which the vector of centered representatives of $hx^j/p$ in $[-1/2,1/2)$ has Euclidean norm at most $r$. Fix $r=1/(16\pi)$. Uniformly at all eligible marks as $p\to\infty$,
```math
 \ln\frac{p}{|B_x(r)|}=\Delta_x+
 O\!\left(\frac{\Delta_x}{\ln n}+\sqrt n\ln n\right)
 =(1+o(1))\Delta_x .
 \tag{2}
```
Indeed $`B_x(2r)\setminus\{0\}\subseteq A_x`$, since $1-\Re\Phi_x(h)\le 2\pi^2(2r)^2/n$ there. In the other direction $`(x-1)(A_x\cup\{0\})\subseteq B_x(1)`$. For $z_j=e^{2\pi i h x^j/p}$ and their mean $z$, the sum of $|z_{j+1}-z_j|^2$ over $j<n-1$ is at most $4n(1-|z|^2)\le8$. Each squared centered phase of the rescaled multiplier at these sites is at most $|z_{j+1}-z_j|^2/16$ by the chord bound. The last site contributes at most $1/4$. The factor $x-1$ is invertible.

For each prefix of width $t\le n$ let $\Lambda_t$ be the lattice of integral words evaluating to zero modulo $p$ at $x$. It has determinant $p$ and its dual contains the centered lifts of every character. Cut its stable filtration at slope $w=(\ln n)/4$. Write $V_t$ for the low subspace, $L_t=\Lambda_t\cap V_t$ and $b_t=\dim V_t^\perp$. With $T=2\ln n$, $g=e^w\sqrt{2eT}$ and an absolute $C>1$, the Gaussian return estimates give at every prefix
```math
 \ln\det L_t+(w-\ln C)b_t
 \le \Delta_x+\pi g^2+2ne^{-T}=\Delta_x+O(\sqrt n\ln n).
 \tag{3}
```
The lower bound on that Gaussian return uses the rescaled subset of $B_x(1)$, where every prefix has squared norm at most one. Each of its frequencies contributes at least $e^{-\pi g^2}$ to the product of the Gaussian digit transforms. The upper bound is $(\det L_t)^{-1}(C e^{-w})^{b_t}\exp(2te^{-T})$. It follows from Poisson summation on the low lattice and the Gaussian bound on its orthogonal quotient. In particular the argument only needs bounded total squared phase at the input frequencies. [Gaussian return bound for the two lattices](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber) · [Bounded phase input in the binary amplitude calculation](../2026-12-12/reading-a-small-degree-unit-from-the-number-of-large-binary-frequencies.md#a-direct-estimate-from-the-fourier-amplitudes)

At width $n$ we have $\det L_n\ge1$ by integrality and $\Delta_x\gg n/f$ by the scalar annulus bound, so $b_n=O(\Delta_x/\ln n)$. A centered lift from the rescaled set has projection to $V_n$ in $`L_n^*`$ of norm at most one. There are at most $\exp(\pi g^2+2ne^{-T})$ possible projections. Indeed $`e^wL_n^*`$ is weakly stable, and its Gaussian mass after scaling gives $`\sum_{u\in L_n^*}\exp(-\pi g^2\|u\|^2)\le\exp(2ne^{-T})`$. For each projection, cover the unit ball in $V_n^\perp$ by at most $(1+4/r)^{b_n}$ balls of radius $r/2$, by packing a maximal separated set. Within any resulting cell subtract one selected lift. All differences have norm at most $r$ and represent distinct characters of $B_x(r)$. Dividing $1+|A_x|$ by the number of cells gives (2). [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

## A marked polynomial and the scalar exponent

Here are the qualifications on extracting a polynomial from (3). If $b_t=0$ at any prefix, then $L_t=\Lambda_t$ has determinant $p$ and (3) gives $\Delta_x\ge\ln p-O(\sqrt n\ln n)$. Otherwise the rank is positive at every prefix. It is at most $\ln(p)/w$ since the low lattice has determinant at least one and the high orthogonal quotient has determinant strictly greater than $e^{w b_t}$. Once $V_t\ne0$ these ranks are nonincreasing. This follows from the two isometric padding maps giving $V_t+XV_t\subseteq V_{t+1}$, where $X$ denotes the polynomial variable. For the final half of the widths the low subspaces are nonzero, since $\ln(p)/w=o(n)$. There is a last equality $b_t=b_{t+1}=b>0$, and $n-t\le b$ by the subsequent strict drops and positivity.

At this equality $V_t=P_0\mathbb Q[X]_{<t-b}$ for a primitive integral polynomial $P_0$ of degree at most $b$. The shift-space equality follows from $\dim(V_t+XV_t)=1+\dim V_t$. Crucially $P_0(x)=0\pmod p$. Otherwise evaluation maps $V_t\cap\mathbb Z^t$ onto $\mathbb F_p$, and its kernel $L_t$ has index $p$ in that integral lattice. Its determinant would then be at least $p$, while multiplying by the determinant of the positive-rank high quotient, strictly greater than one, must yield exactly $p$. Thus all integral words in $V_t$ evaluate to zero. Gauss's lemma now identifies $L_t$ with the integral span of the $t-b$ consecutive shifts of $P_0$. Their determinant is at least $M(P_0)^{t-b}$. Consequently
```math
 (n-2b)\ln M(P_0)+wb<\ln p,\qquad
 \ln M(P_0)<\ln(p)/n\le\ln2 ,
```
where $w>2\ln(p)/n$ for large $n$. Some primitive irreducible factor $P$ satisfies $P(x)=0\pmod p$. Its constant term is nonzero because $x\ne0$. Its measure below two makes both endpoint coefficients units. It is noncyclotomic because a marked cyclotomic order is a multiple of $\mathop{\rm ord}_p x$, whose totient exceeds $n$ by $\varphi(m)\ge\sqrt{m/2}$. Hence $P$ gives a nontorsion unit of degree $d\le b=O(n/\ln n)$ and log measure $H<\ln2$. Using $\ln\det L_t\ge(n-2b)H$ in (3) gives
```math
 nH+(w-\ln C-2\ln2)d\le\Delta_x+O(\sqrt n\ln n).
 \tag{4}
```
This extraction is required only outside the full-low alternative above. [Saturation, marking and the equal-rank lemma](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows) · [Shift determinant and degree cost](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#a-finite-bound-involving-the-degree-and-the-measure)

It follows that $`\Delta_x\ge nH_*-o(n)`$ in either alternative, since $`H_*<\ln2`$. Also for each fixed $0<\epsilon<1$ the number of eligible multipliers with $\Delta_x<(1-\epsilon)\ln p$ is at most $\exp(O(n/\ln n))$. All such marks belong to the polynomial alternative at sufficiently large primes. There are at most $\exp(O(D))$ normalized irreducible integer polynomials of degree at most $D$ with measure at most two, and at most $D$ roots per polynomial. Apply this with $D=O(n/\ln n)$. [Dubickas and Konyagin, bounded-measure polynomial count](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

For the reverse inequality at the scalar level, fix any nontorsion unit with log measure $H<\ln2$ and degree $d$. It has arbitrarily large eligible reducing primes. At such a reduction use $s=n^2$ steps sampled with replacement from the original powers. Their endpoint support has log size at most $nH+d\ln(2+4s)$, by norm packing. Thus the collision probability $Q_s=p^{-1}\sum_h|\Phi_x(h)|^{2s}$ is at least $\exp(-nH-o(n))$. Outside the annulus the integrand is at most $e^{-2n}$. This gives $\Delta_x\le nH+o(n)$. Taking the infimum proves the first equality of (1). [Support estimate and fixed-unit reductions](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md#counting-the-eigenvalues-in-one-shrinking-outer-annulus)

## How many prescribed directions can always align

At a single mark let $K_x$ be the largest $`k\in\{0,\ldots,p-1\}`$ for which every $k$-set has a dilate in $A_x$. Put $S=B_x(r)$ and use the function
```math
 W(h)=|S\cap(h+S)|/|S| .
```
Its Fourier coefficients with probability normalization are nonnegative, their sum is $W(0)=1$, and the constant coefficient is $|S|/p$. Its support outside zero is contained in $`B_x(2r)\setminus\{0\}\subseteq A_x`$ by the triangle inequality. For any nonzero prescribed directions $u_1,\ldots,u_k$, orthogonality and the all-zero coefficient choice give
```math
 \#\{h\ne0:h u_i\in A_x\text{ for every }i\}
 \ge \sum_{h\in\mathbb F_p}\prod_i W(hu_i)-1
 \ge p(|S|/p)^k-1 .
 \tag{5}
```
Conversely, for a uniform $k$-subset $U$ of nonzero directions the expected number of successful $h\ne0$ is
```math
 (p-1)\frac{\binom{|A_x|}{k}}{\binom{p-1}{k}}
 \le(p-1)\left(\frac{|A_x|}{p-1}\right)^k
 \le p\,e^{-k\Delta_x}.
 \tag{6}
```
If this is below one some $k$-set has no successful dilation. The last inequality uses $|A_x|/(p-1)\le(1+|A_x|)/p$. Equations (2), (5) and (6) show that for any fixed $\epsilon>0$, every $k$-set succeeds when $k\Delta_x\le(1-\epsilon)\ln p$, and some $k$-set fails when $k\Delta_x\ge(1+\epsilon)\ln p$, for all large $p$. In particular on any sequence with $\Delta_x=o(n)$,
```math
                 K_x=(1+o(1))\frac{\ln p}{\Delta_x}.
```
The upper arithmetic constant for the deficit at a fixed source need not be assumed optimal for this pointwise statement.

## Choosing the same directions for all multipliers

Suppose first that $k$ is fixed and $`kH_*>\ln2`$. In particular $k\ge5$, by the known degree-ten unit $\tau=1.1762808\ldots$ with $M(\tau)=\tau$ and $\tau^4<2$. Choose a fixed $\epsilon>0$ with $k(1-\epsilon)>2$. For eligible marks with $\Delta_x\ge(1-\epsilon)\ln p$, (6) and a union bound over at most $p$ marks bound the probability of any successful dilation by $p^{2-k(1-\epsilon)}=o(1)$. The other marks number $\exp(o(n))$ by the preceding census. Equation (6) and $`\Delta_x\ge nH_*-o(n)`$ bound their probability by $`\exp(n\ln2-knH_*+o(n))=o(1)`$. This proves the simultaneous assertion. [Lehmer's degree-ten unit](https://arxiv.org/abs/math/0308213)

If $`kH_*<\ln2`$, choose a fixed unit with $kH<\ln2$. At its arbitrarily large eligible reductions, $k\Delta_x\le nkH+o(n)$, so (5) applies to every test set of this size. This proves the fixed-$`k`$ lower assertion and the last equivalence in (1). In particular every four directions occur simultaneously at arbitrarily large reductions of the degree-ten example. A bounded test set, if it exists, needs at least five directions along an infinite sequence of primes.

The growing-$`k`$ calculation in (1) gives an unconditional bound of $\lceil c F(n)\rceil$ test directions for any fixed $c>(4\ln2)/9$ at all sufficiently large primes. Whether their number can be bounded by an absolute constant remains open.
