# How much of a widened prime walk can stay inside the common-prefix set

Fix a nonzero \(x\in\mathbb F_p\), let \(S_n=\{\sum_{j<n}a_jx^j:a_j\in\{0,1\}\}\), and put \(A=S_n\). For \(1\le b\le n\), let \(C\) be the set of endpoints admitting every initial word of length \(b\). All proportions below count *distinct* endpoints. Write \(\rho=|C|/|A|>0\). For any \(1\le d\le b\) of the initial sites let \(\Phi:\mathbb Z^d\to\mathbb F_p\) send their coordinate vectors to their powers. The complete prefix condition gives
\[
 C-S_b\subset x^bS_{n-b},\qquad C+S_b-S_b\subset A,\qquad
 C+\Phi(\{-1,0,1\}^d)\subset A .
\]
The comparison below uses these actual containments. A word with a fixed endpoint need only admit each prescribed prefix separately.

## Every integer digit cap at once

For \(L\ge1\) integral take independent uniform \(V,W\) in \(\{0,\ldots,L-1\}^d\) and \(c\) uniform on \(C\), independent of both. Then
\[
 \Pr\{c+\Phi(V-W)\in C\}
 =|C|\sum_y\Pr\{c+\Phi(V)=y\}^2
 \ \ge\
 \left[1+\frac{L+2}{2}\big(\rho^{-1/d}-1\big)\right]^{-d}. \tag{1}
\]
In particular \(\Pr\{\Phi(V)=\Phi(W)\}\) is at least the right side divided by \(|C|\), by contraction of the squared \(\ell^2\) norm under convolution. If \(q_L\) is this widened-digit collision probability, the inverse form is
\[
 |A|^{1/d}\ \ge\ \frac{L}{L+2}
       \left(|C|^{1/d}+\frac{2}{L}\,q_L^{-1/d}\right). \tag{2}
\]
When the \(L^d\) widened tapes are distinct the last summand in parentheses is exactly \(2\). More generally, if \(\rho\to1\) then (1) gives \(1-o(1)\) retention for every \(L=o(1/(1-\rho))\), uniformly in \(d\). For fixed \(d\) and \(0<\rho<1\), at unbounded \(L\) the exponent in (1) grows as \(d\ln L+O_{d,\rho}(1)\). This controls a much larger alphabet using only the original binary containment.

To prove (1), let \(I=\{0,\ldots,L-1\}\) and \(I^+=\{-1,\ldots,L\}\). For each \(g\in\mathbb F_p\) lift \(C\) and \(A\) to
\[
 C_g=\{v\in I^d:g+\Phi(v)\in C\},\qquad
 A_g=\{v\in(I^+)^d:g+\Phi(v)\in A\}.
\]
The integer inclusion \(C_g+\{-1,0,1\}^d\subset A_g\) holds regardless of the kernel of \(\Phi\). For nonempty finite \(T\subset\mathbb Z^d\), thickening each lattice point by \([0,1)^d\) and using Euclidean Brunn–Minkowski gives
\[
 |T+\{-1,0,1\}^d|\ge(|T|^{1/d}+2)^d .
\]
Indeed, further thickening by \([-1,1]^d\) reproduces exactly the union of those translated unit cubes up to null boundaries. Now \(\sum_g|A_g|=(L+2)^d|A|\) and \(\sum_g|C_g|=L^d|C|\). Weight each nonempty \(C_g\) proportionally to \(|C_g|\). The mean of \(|C_g|\) in this weighting is \(L^d M\), where \(M=\Pr\{c+\Phi(V-W)\in C\}\), by counting triples. Jensen for the convex decreasing function \((1+2u^{-1/d})^d\) gives \((1+2/L)^d/\rho\ge(1+2/(L M^{1/d}))^d\), as claimed. Self-collision of the independently smoothed endpoints gives the equality in (1).

The coefficient two in the injective consequence is necessary even in an original prime walk. At \(x=1,\ b=d=1,\ p>n+2\), one has \(A=[0,n]\) and \(C=[1,n-1]\). Let \(p\) grow and choose \(L\le p\) with \(n/L\to0\). Then \(|A|-|C|=2\), and the box correction \(2|A|/L\) tends to zero. For a fixed widely separated additive basis, integer coordinate boxes attain the same surface increment in each dimension.

## Simultaneous dilation and the wider physical word

Let \(R\ge1\) and \(C_*=\bigcap_{i=0}^{R-1}x^{ib}C\). Put \(\sigma=|C_*|/|A|\). The original suffix estimates give
\[
 \sigma\ \ge\ \rho-(R-1)\big(1-\rho+1-|S_{n-b}|/|A|\big)
 \ \ge\ 1-(2R-1)(1-\rho). \tag{3}
\]
Indeed \(x^bS_{n-b}\subset A\cap x^bA\) and \(|S_{n-b}|\ge|C|\). It follows that \(|C\setminus x^b C|\le |A|-|S_{n-b}|+|A|-|C|\). Membership in \(C\) followed by failure to belong to some successive dilate requires a first failed transition, proving (3).

Use the \(Rd\) actual powers obtained by translating the chosen sites by \(0,b,\ldots,(R-1)b\); write \(\Phi_R\) for their coefficient map. Assume \(\sigma>0\). The same sampling with \(c\) uniform on \(C_*\) and \(V,W\) uniform on \(I^{Rd}\) gives
\[
 M_R=\Pr\{c+\Phi_R(V-W)\in C_*\}
 \ge \left[1+\frac{L+2}{2}\big(\sigma^{-1/d}-1\big)\right]^{-Rd}.
 \tag{4}
\]
Consequently the collision probability of the *single physical word* on these \(Rd\) sites is at least \(M_R/|C_*|\). Choosing all sites in the \(b\)-block uses the consecutive width \(Rb\). In particular, as \(\rho\to1\), retention in (4) tends to one whenever \(L R^2(1-\rho)\to0\). For \(L R^2(1-\rho)=O(1)\) with \(R(1-\rho)=o(1)\) the collision exponent there is at most \(\ln |A|+O(1)\). These bounds permit \(Rb>n\).

For the proof set \(D=Rd\) and lift \(C_*\) to \(T_g\subset I^D\) for each translate \(g\), exactly as above. For block \(i\) lift \(x^{ib}A\) to \(A_{i,g}\) on the product which extends only that block to \(I^+\). The full block cube in the \(i\)th coordinates takes \(T_g\) into \(A_{i,g}\), since \(C_*\subset x^{ib}C\). At a fixed nonempty \(T_g\) let \(Z\) be uniform on it and write \(H_i=H(Z_i\mid Z_{-i})\) for the conditional entropy of this block. The normalized \(i\)th expansion obeys
\[
 |A_{i,g}|/|T_g|\ \ge\ (1+2e^{-H_i/d})^d.
\]
In fact each nonempty fiber of size \(v\) expands by a factor at least \((1+2v^{-1/d})^d\), and \(H_i\) is its mean log size under the size-biased fiber law. Jensen in the logarithm gives the displayed estimate. By the chain rule, \(\sum_iH_i\le H(Z)=\ln |T_g|\). Applying Jensen once more in \(i\) bounds the mean expansion below by \((1+2|T_g|^{-1/D})^d\). At each \(i\) the total extended volume is \((L+2)^d L^{D-d}|A|\). Summing over \(g\) and applying Jensen under the size-biased law of \(T_g\) gives
\[
 (1+2/L)^d/\sigma\ \ge\ (1+2/(L M_R^{1/D}))^d,
\]
which proves (4).

The distinction between uniform distinct endpoints and ordinary fair tapes matters to applying (1). For the latter law a complementary construction gives independent switches within disjoint lanes. The finite-prime estimate here does not require those switches to preserve fair weight. Existing one-increment estimates use affine path length to control individual translated intersections. The box argument uses one common set before counting all wide-digit shifts. [Fair switches at the original endpoint](how-many-initial-bits-can-be-switched-independently-at-a-fair-prime-endpoint.md) · [One-increment estimates](../../solved-conjectures/research/lehmer-mahler-measure/what-one-increment-of-binary-power-sums-forces.md) · [Native volume expansion at two widths](how-doubling-and-parity-change-between-two-widths-of-one-prime-walk.md)


## A lower loss when the starting point ranges over the whole support

One can separate the price of the digit cap from the price of the dilation. Write
\[
 \alpha=1-|S_{n-b}|/|A|,\quad \delta=1-\rho,\quad
 m_L=\left[1+\frac{L+2}{2}(\rho^{-1/d}-1)\right]^{-d}.
\]
Start instead at an independent *uniform point of \(A\)*. The actual widened difference over the \(R\) blocks then satisfies
\[
 \Pr\{a+\Phi_R(V-W)\in A\}
 \ \ge\ 1-R(1-\rho m_L)-\alpha R(R-1).                         \tag{5}
\]
In particular, if \(\delta\to0\), \(RL\delta+R^2\alpha\to0\), its collision probability is at least \((1-o(1))/|A|\). The estimates (4) and (5) concern different starting sets. Formula (5) can control longer physical words when both the number of dilations and the alphabet increase.

For each displacement \(s\), write \(e_D(s)=|D|-|D\cap(D+s)|=\tfrac12|D\mathbin{\triangle}(D+s)|\). For sets \(D,D'\) of equal size, the triangle inequality gives \(|e_D(s)-e_{D'}(s)|\le |D\mathbin{\triangle}D'|\). The \(i\)th dilate \(A_i=x^{ib}A\) satisfies \(|A_i\mathbin{\triangle}A|\le 2i\alpha|A|\). A single widened difference sends an independent uniform point of \(A\) back into \(A\) with probability at least \(\rho m_L\) by (1). At its \(i\)th dilation the probability is therefore at least \(\rho m_L-2i\alpha\).

To sum the losses, use the probability measure \(\pi(\xi)=|\sum_{a\in A} e^{2\pi i\xi a/p}|^2/(p|A|)\) on frequencies. If \(F_i(\xi)\) is the squared Fourier modulus of the widened tape law in block \(i\), its retention probability from \(A\) is \(\int F_i\,d\pi\). The joint probability is \(\int\prod_i F_i\,d\pi\). Since \(0\le F_i\le1\), the joint loss is at most the sum of the individual losses. This proves (5). When \(\delta\le1/2\) one has \(1-\rho m_L=O(L\delta)\) uniformly in \(d\), by \(\rho^{-1/d}-1=O(\delta/d)\). Convolution contraction gives the stated collision bound.

