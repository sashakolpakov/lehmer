# How many colors make each binary subset sum unique?

Color the positions of the binary word on \(1,x,\ldots,x^{n-1}\). A color is admissible if all subset sums using its positions are distinct. Equivalently, the support of each nonzero vanishing polynomial with coefficients in \(\{-1,0,1\}\) and degree below \(n\) must use at least two colors. Let \(\chi_n(x)\) be the fewest colors and let \(Y_n(x)\) count the distinct sums using all positions.

For a fixed Salem or Pisot unit \(1<\alpha<2\), put \(H=\ln\alpha\). For every sufficiently large prime admitting a reduction \(x\) of \(\alpha\), at \(n=\lceil\log_2 p\rceil\) one has
\[
                    \chi_n(x)=\left\lceil\frac{\ln2}{H}\right\rceil .
\]
The same equality holds in characteristic zero for every sufficiently large width. More generally, for every fixed number of colors \(k\), the optimal exponential rate in the *least* productive color, allowing collisions within colors, is exactly
\[
 \lim_{p\to\infty}\ \max_{[0,n)=J_1\sqcup\cdots\sqcup J_k}
       \min_j\frac1n\ln |S_{J_j}(x)|
       =\min\left(H,\frac{\ln2}{k}\right).                              \tag{1}
\]
Here \(S_J\) denotes the sums using positions in \(J\). The ordinary residue classes modulo \(k\) attain the limiting value. Both limits hold uniformly over the roots at each prime, with the algebraic unit fixed.

## Counting and separating the colors

In any field an admissible color has at most \(\ln Y_n/\ln2\) sites, so
\[
             \chi_n\ge \left\lceil n\ln2/\ln Y_n\right\rceil .            \tag{2}
\]
For the native algebraic unit let \(u\) count its conjugates of absolute value one, including both members of a complex pair. In its Minkowski embedding, the possible word values lie in a box whose expanding coordinate has size \(O_\alpha(e^{nH})\), contracting coordinates have bounded size, and neutral coordinates have size \(O(n)\). Enlarging the box by a fixed fundamental cell of the lattice of algebraic integers gives
\[
                         Y_n(\alpha)\le C_\alpha e^{nH}(n+1)^u.           \tag{3}
\]
For the matching color bound take \(k=\lceil\ln2/H\rceil\). Each class modulo \(k\) is a scaled consecutive word at \(\beta=\alpha^k\ge2\). Its highest differing digit exceeds the sum of all earlier powers, giving injectivity. Together with (2) and (3) this forces the claimed integer for all sufficiently large \(n\).

For (1), one color has at most \(n/k\) sites, and all colors lie in the full support. These give the two upper bounds. Each residue class has at least \(m=\lfloor n/k\rfloor\) sites. When \(1<\beta\le2\), the ordered length-\(m\) binary sums at \(\beta\) have maximum gap at most one. Indeed the next set is the union of the previous set and its translate by \(\beta^m\), and \(\beta^m-(\beta^m-1)/(\beta-1)\le1\). Induction from one digit proves the assertion. Their diameter is \((\beta^m-1)/(\beta-1)\), so their count is at least \(\beta^m\). For \(\beta\ge2\) their count is exactly \(2^m\).

A nonzero value of a signed difference \(F(\alpha)\) has absolute algebraic norm at most \(C'_\alpha e^{nH}n^u\), by the geometric-series bound at each conjugate. If \(F(x)=0\), that norm is divisible by \(p\). Thus whenever \(C'_\alpha e^{nH}n^u<p\) every mask, indeed every pair of binary words, has exactly its characteristic-zero collision pattern. At the stated width this condition holds eventually because \(H<\ln2\). This proves the prime statements. A family with varying degree requires control of the displayed norm threshold.

For Lehmer's degree-ten Salem number \(\lambda\), this gives **exactly five colors**, since \(\lambda^4<2<\lambda^5\). The defining polynomial is negative at \(7/6\) and positive at \(19/16\), with \((7/6)^5>2>(19/16)^4\). On a positive proportion of primes in each sufficiently large dyad one can also impose order \(>\sqrt p\) by the fixed-unit reduction theorem. Thus any universal integer-color bound for the original high-order problem must be at least five. [Lehmer's number and polynomial](https://www.ams.org/notices/200903/rtx090300374p.pdf) · [High-order reductions](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root)

## Several expanding conjugates

For any nontorsion algebraic unit \(a\) of logarithmic Mahler measure \(H\), one can still construct \(k\) disjoint colors with a common explicit lower rate. Choose \(q=ke\) with \(e=[\mathbb Q(a):\mathbb Q(a^q)]\). Starting at \(q_0=k\) and iterating \(q_{i+1}=k[\mathbb Q(a):\mathbb Q(a^{q_i})]\) gives a divisibility chain bounded by \(k\deg a\). Put \(b=a^q\), so \(\ln M(b)=kH\). [Power-field decomposition](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md)

Color residues modulo \(q\) in consecutive groups of \(e\). Within one group the \(e\) lane values over \(\mathbb Q(b)\) are independent coordinates because \(1,a,\ldots,a^{e-1}\) is a relative power basis. Consequently the size of the support on a color is the product of the lane sizes, and its fair collision probability is the product of their collision probabilities. For multiples of \(q\), each color has precisely \(Y_{n/q}(b)^e\) sums. In particular the exact support rate per original site on each color is \(\sigma(b)/k\), where \(\sigma(b)=\lim_m m^{-1}\ln Y_m(b)\) exists by subadditivity. Incomplete final periods have no effect on this fixed-source rate.

There is also a finite-width statement. As \(kH\downarrow0\), every color has negative logarithmic fair collision probability at least
\[
       \frac{(n-q)_+}{k}\left(kH-\frac{113}{2940}(kH)^3+O((kH)^4)\right).  \tag{4}
\]
The constant is independent of degree, color, and width. Apply the finite fair collision estimate at \(b\) to each lane; each contains at least \(\lfloor n/q\rfloor\) sites. Formula (4) transfers whenever all signed collisions through width \(n\) lift, for instance under the preceding norm criterion with the fixed constants for \(a\). [Fair collision estimate](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md)

Thus if \(kH\to0\) and \(k\deg(a)=o(n)\), even the least productive color carries at least \((1-o(1))nH\) log support. For Salem sources (1) gives the complete profile even when \(kH\) stays bounded away from zero. A uniform bound on \(\chi_n(x)\) for the high-order finite-field multipliers in the original problem would imply \(Y_n(x)\ge2^{n/\chi_n(x)}\) by (2). The formulas above determine this coloring invariant in one family and leave that uniform bound open.
