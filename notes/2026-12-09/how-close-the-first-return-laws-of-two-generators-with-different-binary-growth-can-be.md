# How close the first-return laws of two generators with different binary growth can be

Fix a Salem or Pisot unit \(1<\lambda<2\), write \(d=[\mathbb Q(\lambda):\mathbb Q]\) and \(H=\ln\lambda\). Let \(Y_j(z)\) count the distinct ordinary binary sums on \(1,z,\ldots,z^{j-1}\), in the group containing \(z\). At a prime \(p\), write \(n=\lceil\log_2 p\rceil\) and let \(f_z\) be the law on positive integers of the first return to zero of \(a\mapsto za+B-B'\), started at zero with independent fair bits at every step.

For every fixed integer \(L\) with \(Y_L(\lambda)<2^L\), set \(s_L=\ln Y_L(\lambda)/(L\ln 2)<1\). On a positive proportion of primes in every sufficiently large dyad \(X<p\le2X\), two generators \(x,y\) of the **same** subgroup of order above \(\sqrt p\) satisfy
\[
 Y_n(x)=p^{s_L+o(1)},\qquad
 Y_n(y)\gg_\lambda p/(\ln p)^2,\qquad
 \sum_{j\ge1}|f_x(j)-f_y(j)|\le p^{-c_{\lambda,L}}
 \tag{1}
\]
for some \(c_{\lambda,L}>0\). Their full ordinary binary transition matrices are similar over \(\mathbb C\), and their full difference-walk matrices are also similar. All sufficiently large \(L\) qualify and \(s_L\to H/\ln2\).

There is also an exact-exponent version. For any choice of dyadic primes \(k=k(X)\to\infty\) with \(k=o(\ln X)\), on a positive proportion of primes of each sufficiently large dyad the same subgroup, similarity and fast-support conclusions hold and
\[
 Y_n(x)=p^{H/\ln 2+o(1)},\qquad
 \sum_{j\ge1}|f_x(j)-f_y(j)|\ll (1+kd)^4\,2^{-kd}.
 \tag{2}
\]
Here “dyadic primes \(k\)” means one auxiliary prime chosen for each dyad of the rational primes \(p\). Both positive-proportion lower bounds can use the same positive constant depending only on \(\lambda\). The threshold for the dyad and convergence of the exponents can depend on \(L\) or on the chosen sequence. For instance \(k\sim\ln X/A(X)\) gives error \(\exp[-(d\ln2+o(1))\ln X/A(X)]\) for any \(A(X)\to\infty\) with \(A(X)=o(\ln X)\).

## A fixed set of prime reductions

Write \(K=\mathbb Q(\lambda)\). Fix an odd prime \(s\) from the positive-proportion isospectral construction for \(\lambda\), with \(\lambda^s>2\). A positive proportion of the primes in each large dyad admit a reduction \(z\) of \(\lambda\) such that \(z\) and \(y=z^s\) generate the same subgroup of order \(>\sqrt p\) and \(Y_n(y)\gg_\lambda p/(\ln p)^2\). Equal orders give the claimed similarities because the nonzero character blocks are cyclic weighted shifts on the same cosets with the same products of weights. This choice of \(s\) and of the initial set of primes is independent of the moving radical. [Positive-proportion construction and similarity](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root)

For (1) choose a prime \(k\sim(\log_2 X)/L\) on the dyad, by the prime number theorem. For (2) use the prescribed \(k\). In both cases \(k\to\infty\) and \(k=O(\ln X)\). Discard primes \(p\equiv1\bmod k\). Brun–Titchmarsh bounds their number by \(O(X/((k-1)\ln(X/k)))=o(X/\ln X)\). At every remaining prime, define
\[
 x=z^{\,k^{-1}\bmod(p-1)}.
\]
Thus \(x^k=z\) and \(x,z,y\) have the same order.

Put \(\beta=\lambda^{1/k}>0\). For all sufficiently large prime \(k\), \(\lambda\) is not a \(k\)-th power in \(K\). Otherwise its \(k\)-th roots in \(K\) would have bounded degree and positive absolute logarithmic Weil height \(h(\lambda)/k\to0\), contradicting Northcott's theorem. If the degree \(e=[K(\beta):K]\) were less than \(k\), then \(N_{K(\beta)/K}(\beta)^k=\lambda^e\) and \(\gcd(e,k)=1\) would make \(\lambda\) a \(k\)-th power in \(K\). Thus \(e=k\). Since \(\beta^k=\lambda\), its absolute degree is \(kd\), its monic minimal polynomial is \(P_\lambda(T^k)\), and its logarithmic Mahler measure is \(H\). Every chosen \(x\) is a root of this minimal polynomial modulo \(p\). This uses only the chosen base reduction.

## Nearly every native endpoint survives at its original width

The free \(K\)-basis \(1,\beta,\ldots,\beta^{k-1}\) makes the native count \(M=Y_n(\beta)\) the product of the \(k\) counts \(Y_{m_i}(\lambda)\) on residue classes of positions modulo \(k\). Here \(m_i\in\{\lfloor n/k\rfloor,\lceil n/k\rceil\}\) and \(\sum_i m_i=n\). In (1), \(n/k\to L\), so all but \(o(k)\) lanes have length \(L\) and \(M=p^{s_L+o(1)}\). In (2), the minimum lane length diverges, and the Salem support limit \(\ln Y_m(\lambda)/m\to H\) gives \(M=p^{H/\ln2+o(1)}\). This same limit proves the assertions concerning \(s_L\). [Native Salem support rate](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#identical-eigenvalues-and-different-endpoints)

For each of the at most two widths on a dyad, select one ordinary binary word per native endpoint, uniformly weighted by \(1/M\). For two distinct representatives the signed difference \(W\) has nonzero integral norm at \(\beta\), with
\[
 \ln|N_{\mathbb Q(\beta)/\mathbb Q} W(\beta)|\le kd\ln n+(n-1)H.
\]
At each conjugate this follows by summing at most \(n\) powers and taking out the largest possible radial factor. A collision at any eligible reduction forces \(p\) to divide this norm, hence occurs on at most \(O_\lambda(\ln\ln X)\) dyadic primes. Therefore the sum over primes of the largest off-diagonal collision probability over reductions is \(O_\lambda(\ln\ln X)\). Indeed for each pair one can charge every rational prime dividing its norm before choosing a reduction. Remove the primes at which the probability exceeds \(1/(M\ln X)\). For each width this costs \(O_\lambda(M\ln X\ln\ln X)=o(X/\ln X)\) since both limiting exponents are strictly below one. The total collision probability of the representatives is then at most \((1+1/\ln X)/M\); Cauchy–Schwarz gives \(Y_n(x)\ge M/(1+1/\ln X)\). Every native equality reduces, so \(Y_n(x)\le M\).

## The whole first-return law

Fix \(0<c<\min(1/\ln3,1/(sH))\) and put \(w=\min(kd,\lfloor c\ln X\rfloor)\). Every nonzero signed polynomial of width at most \(w\) is nonzero at \(\beta\) by degree. All these words occur among the \(3^w\) coefficient vectors of length \(w\). Their nonzero norms cost \(O_\lambda(3^w\ln\ln X)=o(X/\ln X)\) dyadic primes by the same estimate. After this removal the shortest signed return at \(x\) has width \(>w\). At \(\lambda^s>2\), every nonzero signed polynomial is nonzero by leading-term dominance. For width at most \(w\) its absolute norm taken in \(K\) is at most \(w^d e^{(w-1)sH}<X\) for large \(X\). Consequently the shortest signed return at \(y\) also has width \(>w\).

At order \(>\sqrt p\), the physical first-return law for either multiplier differs in the sum of absolute probabilities from one and the same \(p\)-dependent geometric model by \(O((1+g)^4 2^{-g})\), where \(g\) is its shortest signed-return width. The triangle inequality therefore bounds the distance between the two actual laws by \(O((1+w)^4 2^{-w})\). For (1), \(w/\ln X\to\min(d/(L\ln2),c)>0\). For (2), \(w=kd\) eventually. The discarded sets all have size \(o(X/\ln X)\), so a fixed positive fraction of the original base primes remains. [Physical first-return estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-the-physical-first-return-channel-remembers-at-long-times.md)

## The exponent of the distance at the same prime

Let \(g_0\) be the first width at which two distinct binary words agree at \(\lambda\), and put \(b_0=g_0-1\). It is finite by the native support limit. In (1) the precise distance is
\[
                 \sum_{j\ge1}|f_x(j)-f_y(j)|=p^{-b_0/L+o(1)}.          \tag{3}
\]
In (2) its logarithm is \(-b_0 k\ln2+O_\lambda(\ln(2+k))\). Both assertions hold on the same positive-proportion set after a further deletion of zero relative density. We give a weighted comparison to control every return time, including those after the first signed relation.

For a prime or algebraic parameter \(z\), let \(u_j(z)\) be the collision probability of two independent fair binary words of width \(j\), with \(u_0=1\). Write \(Q=\ln X\), \(J=\lceil Q^4\rceil\), \(\gamma=\lambda^s\). For \(1\le j\le J\), sample two independent words of that width. A difference nonzero at \(\beta\) can cause an extra collision only at a prime dividing a nonzero norm of logarithm at most \(kd\ln(2j)+jH\); for \(\gamma\) the bound is \(d\ln(2j)+jsH\). Each is \(O_\lambda(Q^4)\). Charging each pair before choosing a reduction, then summing over \(j\), bounds by \(O_\lambda(Q^7)\) the sum over dyadic primes of the maximum, over eligible choices of \(z,x,y\), of
\[
   \sum_{j=1}^J\bigl(u_j(x)-u_j(\beta)+u_j(y)-u_j(\gamma)\bigr).
\]
All terms are nonnegative. Deleting \(O_\lambda(X/Q^3)=o(X/Q)\) more primes bounds the displayed sum there by \(Q^{10}/X=p^{-1+o(1)}\).

Put \(U_z(T)=\sum_{j\ge0}u_j(z)T^j\) and write \(F_z(T)=\sum_{j\ge1}f_z(j)T^j=1-1/U_z(T)\), allowing defective first-return laws in the native groups. Since \(\|1-F_z\|_1\le2\), formal series multiplication gives for each pair of walks, at every finite cutoff \(J\),
\[
 \|(F_z-F_{z'})_{\le J}\|_1\le4\|(U_z-U_{z'})_{\le J}\|_1.
\]
Indeed \(F_z-F_{z'}=(1-F_z)(1-F_{z'})(U_z-U_{z'})\), and the operators use only earlier coefficients. The same inequality holds without truncation when \(U_z-U_{z'}\) is absolutely summable.

For the two finite walks \(u_j-1/p\ge0\). Both orders exceed \(\sqrt p\), so for some block width \(T_0\ll Q^2\) the squared binary Fourier product at every nonzero frequency is at most \(1/2\). The same holds after any shift of the block. Thus the sum of the centered collision probabilities beyond \(J\) is \(O(T_0\,2^{-\lfloor J/T_0\rfloor})=O(e^{-c_1 Q^2})\) for an absolute \(c_1>0\) and large \(X\). The stationary constants cancel between the two prime walks. For the native walk at \(\lambda\), choose a fixed \(a\) with \(\lambda^a\ge2\). The first \(\lceil m/a\rceil\) powers at stride \(a\) have all binary sums distinct, so \(u_m(\lambda)\le 2^{-m/a}\) by conditioning. For \(j=mk+r\), \(0\le r<k\), independence of the native lanes gives
\[
       u_j(\beta)=u_m(\lambda)^{k-r}u_{m+1}(\lambda)^r\le 2^{-j/a},
       \qquad u_j(\gamma)=2^{-j}.
\]
In particular the sums of the two native tails beyond \(J\) are exponentially small in \(J\). The weighted prime comparisons now give
\[
 \|(U_x-U_y)-(U_\beta-U_\gamma)\|_1\le p^{-1+o(1)} .
\]
This subtraction is coefficientwise. [Block contraction at high order](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#pointwise-mixing-and-the-effect-of-a-linear-order-cutoff)

The native series first differ at \(j_0=b_0k+1\), with coefficient \(c_\lambda 2^{-b_0k}\), where \(c_\lambda=2^{b_0}(u_{g_0}(\lambda)-2^{-g_0})>0\). The first differing native first-return coefficient is the same, since \(U_\beta(0)=U_\gamma(0)=1\). By monotonicity \(u_j(\beta)\le u_{j_0-1}(\beta)=2^{-b_0k}\) for \(j\ge j_0\). Sum this up to \(\lceil a(b_0+1)k\rceil\), then use the exponential tail \(2^{-j/a}\). Since native collisions include the diagonal, \(\|U_\beta-U_\gamma\|_1\ll_\lambda (1+k)2^{-b_0k}\). The whole-series comparison bounds \(\|F_x-F_y\|_1\) above by four times this quantity plus \(p^{-1+o(1)}\). At \(j_0\le J\), the two separate truncated comparisons to the native walks bound it below by \(c_\lambda 2^{-b_0k}-p^{-1+o(1)}\). In (1), \(L\ge g_0\), so \(b_0/L<1\) and the sieve error is negligible. In (2), \(k=o(\ln X)\) gives the same conclusion. This proves (3) and the assertion following it.

For the golden ratio \(\phi\), \(g_0=3\), \(Y_2(\phi)=4\) and \(Y_3(\phi)=7\) since \(\phi^2=\phi+1\) is the only colliding pair of three-bit words. Thus \(L=3\) gives slow support \(p^{(\log_2 7)/3+o(1)}\), fast support \(p^{1-o(1)}\) and distance \(p^{-2/3+o(1)}\) on the same primes. More generally take \(k\sim(\log_2 X)/(2+\theta)\) for any fixed \(0<\theta\le1\). The lane proportions at lengths two and three tend to \(1-\theta\) and \(\theta\), with at most \(o(k)\) other lengths when \(\theta=1\). The same proofs apply because the native support exponent is strictly below one and \(b_0/(2+\theta)<1\). Writing \(\nu=2/(2+\theta)\), the slow support exponent is \(1-(1-\nu)\log_2(8/7)\), and the distance is \(p^{-\nu+o(1)}\).

The earlier isospectral example already gives the same-order growth contrast. The distinct-representative sieve measures the moving radical support, and weighting all extra collisions through \(J\) identifies the first-return distance on these same primes.

## The exact contribution of short and long return times

Put \(\theta=u_{g_0}(\lambda)/u_{b_0}(\lambda)\) and \(A_\lambda=(1-\theta)^{-1}-2\). In each regime above, including the golden interpolation, the same prime sets satisfy
\[
 \sum_{j\ge1}|f_x(j)-f_y(j)|
   =\left(\frac{A_\lambda}{2}(1+e^{-2})+o(1)\right)2^{-b_0 k}.        \tag{4}
\]
This is the sum of absolute probabilities. The convention for total variation using half that sum divides the constant by two. At \(\phi\), two of the eight three-bit words give the repeated value, so \(u_3(\phi)=5/32\), \(\theta=5/8\) and \(A_\phi=2/3\). The coefficient of \(4^{-k}\) in (4) is then \((1+e^{-2})/3\). The same local native excess appears in the prime Abel transform and the leading eigenvalue of the punctured matrices. [Abel and eigenvalue asymptotics](the-abel-transform-and-leading-resonance-for-two-high-order-generators.md)

One has \(1/2<\theta<1\). The first strict inequality is the extra collision at \(g_0\). For the second, adding a fair bit blends the preceding endpoint law with its translate by a nonzero element of the torsion-free native group. These two finite laws differ, so the squared Euclidean norm decreases strictly. For \(0\le r<k\) the normalized native excess at time \(b_0k+r\) is exactly \(\theta^r-2^{-r}\), by the lane factorization. At \(r=k\) it is bounded by \(\theta^k\); the normalized native collision remains at most \(\theta^k\) up to any fixed multiple of \(k\), by monotonicity. Beyond \(\lceil a(b_0+1)k\rceil\) the earlier exponential bound gives normalized sum \(O_\lambda(2^{-k})\). It follows in coefficient \(\ell^1\) that
\[
  2^{b_0k}(U_\beta-U_\gamma)
   =T^{b_0k}D_\lambda(T)+o_{\ell^1}(1),\qquad
  D_\lambda(T)=\frac1{1-\theta T}-\frac1{1-T/2}.
\]
The same approximation holds for \(U_x-U_y\), since \(2^{b_0 k}p^{-1+o(1)}\to0\) in all stated regimes.

Let \(\delta_j\) denote the point mass at \(j\), and let \(\nu_p\) be the probability law \(\nu_p(j)=(1-\rho)\rho^{j-1}\) on \(j\ge1\), with \(\rho=1-1/(2p)\). The common finite first-return model has \(1-F^\circ=(1-T/2)(1-\nu_p(T))\) as generating series. Both prime laws differ from \(F^\circ\) by \(o(1)\) in coefficient \(\ell^1\), since their shortest signed widths tend to infinity. Substitution into the renewal identity therefore gives, up to an \(\ell^1\) error tending to zero,
\[
  2^{b_0k}(f_x-f_y)=
   \delta_{b_0k}*H_\lambda*(\delta_0-2\nu_p+\nu_p*\nu_p),\qquad
  H_\lambda(T)=(1-T/2)^2D_\lambda(T)
     =(\theta-\tfrac12)T\,\frac{1-T/2}{1-\theta T}.
\]
The coefficients of \(H_\lambda\) are nonnegative, with sum \(m_\lambda=A_\lambda/4\). The mass from the first term is concentrated within a bounded distance of \(b_0k\) up to an arbitrarily small error.

Set \(C_p=\nu_p*\nu_p-2\nu_p\). For any fixed nonnegative integer \(l\), \(\|\delta_l*\nu_p-\nu_p\|_1=2(1-\rho^l)\to0\); convolution gives the same vanishing shift cost for \(C_p\). Truncating \(H_\lambda\) at a fixed length and then increasing that length shows \(\|H_\lambda*C_p-m_\lambda C_p\|_1\to0\). On any fixed initial interval \(C_p\) has vanishing absolute mass. The norm of \(H_\lambda+m_\lambda C_p\) is consequently \(m_\lambda(1+\|C_p\|_1)+o(1)\), by separating the same initial interval from its complement. For \(J_p\) of law \(\nu_p\), the explicit convolution gives
\[
 \|C_p\|_1
 =\mathbb E\left|\frac{(J_p-1)(1-\rho)}{\rho}-2\right|
 \longrightarrow \int_0^\infty |v-2|e^{-v}\,dv=1+2e^{-2}.
\]
Indeed the scaled geometric variable converges in law to a unit-mean exponential and has uniformly bounded second moment. The short contribution is \(m_\lambda\); the contribution at the geometric time scale is \(m_\lambda(1+2e^{-2})\), in the displayed normalization. Their sum gives (4).
