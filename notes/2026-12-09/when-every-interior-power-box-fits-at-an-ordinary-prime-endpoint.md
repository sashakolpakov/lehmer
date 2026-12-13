# When every interior power box fits at an ordinary prime endpoint

There are high-order multipliers on a positive proportion of primes for which the original binary support has size \(p^{\log_2\phi+o(1)}\), yet a single fair binary word admits large simultaneous changes to every interior coefficient of every long subwindow. Here \(\phi=(1+\sqrt5)/2\). The logarithm of the largest admissible coefficient height is determined by the distance to the nearer end of the window. The same examples have a fixed obstruction at the very first sites.

Fix \(0<a<1\) and \(0<\tau<1/2\). On a prime dyad \(X<p\le2X\), write \(N=\lceil\log_2 X\rceil\) and choose any odd prime \(N^a\le r\le 2N^a\). At a prime \(p\) set \(n=\lceil\log_2p\rceil\). On a proportion \(1/2-o(1)\) of primes in this dyad there exists \(x\in\mathbb F_p\) of order \(>\sqrt p\) satisfying
\[
 \ln |S_n(x)|=n\ln\phi+O(r),\qquad
 S_j(x)=\left\{\sum_{i<j}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\}. \tag{1}
\]
For independent fair bits \((\epsilon_i)_{0\le i<n}\), use the same tape for all the normalized window endpoints \(Y_{h,j}=\sum_{i<j}\epsilon_{h+i}x^i\), \(0\le h\le n-j\). For the interior \(I_j=\{i\in\mathbb Z:\tau j\le i\le(1-\tau)j,\ 0\le i<j\}\), let \(R_{h,j}\) be the largest integer \(R\) for which
\[
 Y_{h,j}+\sum_{i\in I_j} c_i x^i\in S_j(x)
       \quad\text{for every integer vector } (c_i)_{i\in I_j}
                       \text{ with }\max_i|c_i|\le R .
\]
The box here is its entire image, allowing coincident points. Multiplication by \(x^h\) and restoration of the other sampled bits puts the whole box at the original \(n\)-site endpoint.

There are absolute \(c,C>0\). For each integer \(t\ge1\), outside tape probability \(4n^2r\,2^{-t}\), simultaneously for every window with \(j/r\ge t+C\) and \((1-2\tau)j\ge2\),
\[
    \left\lfloor c\,\phi^{\tau j/r-t}\right\rfloor
                       \le R_{h,j}\le C\,\phi^{\tau j/r}.                \tag{2}
\]
The upper bound holds for every tape at all sufficiently large indicated primes. Thus at widths \(j/(r\ln n)\to\infty\), uniformly over window placements, \(\ln(1+R_{h,j})/(j/r)\to\tau\ln\phi\) in probability. The probability bound can be made \(O(n^{-A})\) for every fixed \(A\) by choosing \(t=\lceil(A+4)\log_2 n\rceil\). The number of distinct directions supplied even by the zero-one vectors on \(I_j\) is \(\exp(|I_j|\ln\phi+O(r))\). If \(|I_j|\ge2r\), the interior directions have rational dimension \(2r\) before reduction. Formula (2) concerns occupied sums and makes no assertion about the relative multiplicities of their representations.

## Choosing the primes and retaining the original binary partitions

The roots \(z\) of \(T^2-T-1\) occur on a fraction \(1/2+o(1)\) of each prime dyad, by the prime number theorem in the two splitting classes modulo five. Outside \(o(X/\ln X)\) primes every such \(z\) has order \(>\sqrt p\). In detail, orders \(\le\sqrt X/\ln X\) cost \(O(X/(\ln X)^3)\) primes by summing \(\ln|N(\phi^k-1)|=O(k)\). Ford's shifted-prime short-divisor estimate excludes another \(o(X/\ln X)\) primes for which \(p-1\) has a divisor between \(\sqrt X/\ln X\) and \(\sqrt{2X}\). Also discard \(p\equiv1\bmod r\); Brun–Titchmarsh costs \(O(X/((r-1)\ln(X/r)))=o(X/\ln X)\) uniformly in the selected \(r\). At each remaining split prime, for either \(z\) the equation \(x^r=z\) has exactly one solution and \(\operatorname{ord}_p x=\operatorname{ord}_p z\). [Dyadic order proof and Ford estimates](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

Let \(\alpha=\phi^{1/r}\). The field \(\mathbb Q(\alpha)\) has degree \(2r\). Indeed \(\phi\) is not an \(r\)-th power in \(\mathbb Q(\sqrt5)\). A hypothetical real positive \(r\)-th root there would be a unit \(v\) with \(1<v<\phi\); its trace would be either \(v+1/v\in(2,\sqrt5)\) or \(v-1/v\in(0,1)\), impossible for an integer. If \(T^r-\phi\) had a factor of degree \(0<k<r\), the product \(z_0\) of the roots in that factor would belong to the quadratic field and satisfy \(z_0^r=\phi^k\); Bézout would make \(\phi\) an \(r\)-th power there. Thus the minimal polynomial is \(T^{2r}-T^r-1\). A native sum splits uniquely into \(r\) independent lanes over \(\mathbb Q(\phi)\), using powers \(1,\alpha,\ldots,\alpha^{r-1}\).

There are \(r\) embeddings of modulus \(\phi^{1/r}\) and \(r\) of modulus \(\phi^{-1/r}\). For any binary word difference of width \(j\le n\), its absolute value is at most \(Cr\phi^{j/r}\) in each expanding embedding and \(Cr\) in each contracting one, by geometric summation. The absolute norm is at most \((Cr)^{2r}\phi^j<p\) for every large dyad, since \(r\ln r=o(n)\) and \(\phi<2\). Thus reduction preserves the entire binary partition simultaneously at these widths. At one golden lane of length \(l\), \(|S_l(\phi)|\asymp \phi^l\): the real endpoint gaps are at most one by induction, and the conjugate strip has bounded width, giving the upper bound by lattice counting. Multiplication of the lane counts gives (1), and applies to the consecutive interior interval after removing its common power. Any \(2r\) consecutive powers of \(\alpha\) are rationally independent. [Golden lane criterion and its two embeddings](the-gaps-between-ordinary-binary-sums-at-every-golden-reduction.md#which-points-of-the-quadratic-order-have-a-binary-expansion)

## Simultaneous changes to all coefficients

Write \(\psi=-1/\phi\), and use a prime to denote the other embedding of \(\mathbb Z[\phi]\). For length \(l\) put \(T_l=\sum_{i<l}\phi^i=\phi(\phi^l-1)\). The golden binary criterion quoted above says that \(0\le z<\phi^l\), \(-1<z'<\phi\) suffice for a length-\(l\) expansion of \(z\in\mathbb Z[\phi]\). Complementing every bit gives the same test on \(T_l-z\). Since \(T_l<2\phi^l\) and \(|T'_l-\phi^{-1}|\le\phi^{-l}\), together these criteria give
\[
 0\le z\le T_l,\quad -1+\phi^{-l}<z'<\phi-\phi^{-l}
                  \quad\Longrightarrow\quad z\in S_l(\phi).             \tag{3}
\]

Fix one window and one residue class \(s\bmod r\), \(0\le s<r\). In this lane the fair local tape has length \(l=j/r+O(1)\), and an interior site \(i=s+ru\) satisfies \(u\ge\tau j/r-O(1)\) and \(l-u\ge\tau j/r-O(1)\). A perturbation of coefficient height \(R\) therefore moves the two coordinates \((z/\phi^l,z')\) by at most \(C_1R\phi^{-\tau j/r}\) apiece. This bound uses the sum of the entire geometric tail in each embedding and holds simultaneously for all coefficient choices.

If \(l\ge t\), with probability at least \(1-4\,2^{-t}\) the sampled lane point is at distance at least \(\phi^{-t}\) from each end of its real range \([0,T_l/\phi^l]\) and each end of its conjugate range \([-1,\phi]\), in those coordinates. Near either real endpoint all of the last \(t\) bits must equal the corresponding extreme pattern. At the two conjugate endpoints all of the first \(t\) bits must equal the corresponding alternating extreme pattern, since one different bit already costs at least \(\phi^{-(t-1)}\) toward that distance. The absent terms beyond a finite tape can only increase the distance to the infinite conjugate extremes. Taking \(C\) large ensures \(\phi^{-l}\le\phi^{-t}/4\), and choosing \(c\) small ensures \(C_1R\phi^{-\tau j/r}\le\phi^{-t}/4\) on the claimed lower range. Equation (3) now supplies binary representatives in every lane. A union bound over the at most \(n^2\) windows and \(r\) lanes proves the lower bound at the same fair tape. It passes to the prime by reduction.

For the upper bound, put \(i=\lceil\tau j\rceil\in I_j\), \(i=s+ru\), and \(k=\lceil\phi^{u+2}/2\rceil\). If a radius-\(k\) box fits, its two extreme points in direction \(x^i\) give a binary word difference congruent to \(2k x^i\). This equality lifts. In the contracting embeddings \(2k|\alpha|^i\le C\), and in the expanding embeddings it is \(O(\phi^{2i/r})=O(\phi^{j/r})\). The same norm bound \((Cr)^{2r}\phi^j<p\), with a possibly larger absolute \(C\), applies to the difference after this monomial is subtracted. In the native lanes it would require a golden binary difference \(2k\phi^u\) in lane \(s\). Its conjugate has magnitude at least \(\phi^2\); every golden binary sum has conjugate strictly between \(-1\) and \(\phi\), an interval of length \(\phi^2\). This contradiction gives the upper bound in (2).

The same calculation at the first physical sites is absolute. For **every** nonzero difference \(D\) of two prefixes on the first \(r\) sites, no two original endpoints at these marks differ by \(3D(x)\). To lift the proposed equality, subtract \(3D(\alpha)\) from a word difference; this adds at most \(Cr\) in every embedding. A nonzero coefficient of \(D\) would then force the conjugate of a single golden lane difference to have magnitude three. In particular even a radius-two run of step \(D(x)\) cannot fit anywhere, since it contains two points three steps apart. Thus multiscale occupation across an entire middle portion of a word can coexist with a deterministic obstruction on its first powers. The example has the fixed support exponent \(\log_2\phi\); it leaves the regime of exponents tending to zero open.
