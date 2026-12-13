# Two meetings of affine walks at a geometric time and at the original width

Choose a prime uniformly from the primes in \((X,2X]\), set \(n=\lceil\log_2 p\rceil\), and choose \(x\) uniformly in \(\mathbb F_p^\times\) before drawing any digits. Discard a trial if \(\operatorname{ord}_p x\le n^2\). Start two affine walks at zero with multiplier \(x\). For the first stage each takes independent fair binary increments. Observe them at an independent geometric time \(J\), with \(\Pr(J=j)=(1-r)r^{j-1}\), \(j\ge1\), where \(0<r<1\) is fixed. Require the two digit strings to differ and the two positions to agree at \(J\). Then advance **both walks from that meeting** for a further \(n\) steps with fresh independent increments, and require a second meeting. Intermediate meetings are allowed. The same conclusions hold if the first observation is censored when \(J>n\), and at the least even width at least \(\log_2 p\).

For a nontorsion algebraic unit \(\alpha\) let \(c_{k,1}(\alpha)\) denote the probability that two independent fair binary sums of its first \(k\) powers agree. Put
\[
 e_* =\inf_\alpha \lim_{k\to\infty} -k^{-1}\ln c_{k,1}(\alpha),\qquad
 h_* =\inf_\alpha \ln M(\alpha).
\]
The first limit exists by supermultiplicativity of the collision probabilities. Both infima are below \(\ln2\), for example by the golden ratio embedding bound. Let \(\mathcal P_X\) be the success probability including the initial choice of \(x\). Then
\[
 \mathcal P_X=
 \begin{cases}
 X^{-1-e_*/\ln2+o(1)},&\text{fair binary increments in the second stage},\\
 X^{-1-h_*/\ln2+o(1)},&\text{each second-stage increment is the sum of }m=\lceil\ln(2+n)\rceil\text{ fresh fair bits}.
 \end{cases}                                                            \tag{1}
\]
The second conclusion holds for every prescribed integer \(m=m(n)\to\infty\) with \(\ln m=o(n)\). The first experiment uses only the original fair affine walk. Its excess exponent is positive exactly when Lehmer's conjecture holds by the native fair comparison. The widened second stage recovers the numerical log Mahler infimum. A related earlier experiment uses two deterministic prefix lengths and selects a root after reading the shorter word. [Earlier two-prefix result and native gap equivalence](reading-the-mahler-gap-from-two-prefixes-of-one-fair-difference-word.md)

## The prime average

Write \(c_{k,m}(x)\) for the meeting probability after \(k\) steps when each increment is a sum of \(m\) fair bits. Conditional on a first meeting, the initial common location makes no contribution to the new difference. Reversing the order of the iid digit differences writes it as a polynomial on \(1,x,\ldots,x^{n-1}\). Thus \((p-1)\) times the conditional success probability at \(p\) is exactly
\[
 S_p=\sum_{\operatorname{ord}_p x>n^2} b_p(x)c_{n,m}(x),\qquad
 b_p(x)=\sum_{j\ge1}(1-r)r^{j-1}(c_{j,1}(x)-2^{-j}).                   \tag{2}
\]
In the censored experiment stop this sum at \(n\). The subtracted term is precisely the probability that the first strings are identical.

Freeze their nonzero signed difference \(W\) at width \(j\); it has at most \(j-1\) field roots. Remove its initial monomial and normalize the leading sign. Every irreducible factor of the resulting polynomial is a monic unit polynomial with log Mahler measure at most \(\tfrac12\ln j\), by the coefficient two-norm bound. For \(j\le A_r n\) the cyclotomic factors cannot vanish at an eligible mark at large \(p\): its order divides their conductor, whose totient is at most \(j\), whereas \(\varphi(\operatorname{ord}_p x)\gg (\operatorname{ord}_p x)^{2/3}\gg n^{4/3}\). For the uncensored clock choose the fixed \(A_r>1\) large enough that \(r^{A_r}<1/4\). The total contribution beyond this cutoff is at most \(\sum_{j>A_r n}j(1-r)r^{j-1}\ll_r n 4^{-n}\) at every prime, by the same degree count averaged over \(W\).

For a noncyclotomic factor \(P\mid W\), let \(\alpha\) be a native root. If a second difference \(V\) is nonzero at \(\alpha\), its absolute integral norm has log at most \((\deg P)\ln(mn)+(n-1)\ln M(P)\). Each pair \((p,x)\) with \(P(x)=V(x)=0\) costs one factor of \(p\) in the norm: the distinct evaluation maps at a given \(p\) give independent quotient coordinates of the multiplication map on the power order. This argument includes ramified primes. Average over the independent second pair of digit strings and sum over the distinct factors of \(W\). For each of the bounded number of widths in a dyad the sum over prime-root pairs of the excess \(c_{n,m}(x)-c_{n,m}(\alpha)\) for these factors is at most
\[
 \frac{j\ln(mn)+(n-1)\ln(j)/2}{\ln X}\ll 1+j^2.
\]
The inequality uses the sum of the degrees and the sum of the log measures of the factors of the same signed host. For the native terms one can assign any one marked factor per permissible root. There are at most \(j-1\) such roots. Weighting by the true first-word probability and by the geometric clock gives total excess \(O_r(1)\) over all dyadic primes. Its prime mean is \(O_r(\ln X/X)\). [Prime-root norm charge for two independent differences](../../solved-conjectures/research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md)

For the ordinary fair stage, \(c_{n,1}(\alpha)\le e^{-ne_*}\) at every width by subadditivity of \(-\ln c_{n,1}\). For the widened stage the uniform native bound below is \(\exp[-nh_*+O(n/m)]\). These upper bounds, the finite mean of \(J\), and the prime-mean excess give the upper bounds in (1) after dividing by \(p-1\asymp X\).

For the reverse bounds, fix a unit as close as desired to the relevant infimum. It can be taken with a genuine nonzero signed return at some fixed width \(j\). In the fair case a unit of rate smaller than \(\ln2\) must have a collision. In the Mahler case, when \(H=\ln M(\alpha)<\ln2\), the embedding upper bound \(|S_k(\alpha)|\le (1+2k)^d e^{(k-1)H}\), \(d=\deg\alpha\), forces a collision. The specified signed return and time now have fixed positive probability. A positive proportion of dyadic primes split completely in the fixed normal closure; primes where any marked root has order \(\le n^2\) are negligible by the nonzero norms of \(\alpha^i-1\), \(i\le n^2\), whose total log size is \(O_\alpha(n^4)\). At these eligible reductions the second meeting probability is at least the native probability. In the fair case its logarithm divided by \(n\) tends to the negative native rate. In the widened case \(|mS_n(\alpha)|\le(1+2mn)^d e^{(n-1)H}\) by the same norm packing, and Cauchy–Schwarz gives \(c_{n,m}(\alpha)\ge |mS_n(\alpha)|^{-1}\). Take the dyadic limit before taking the infimum over the fixed units. The prime number theorem and Chebotarev here are only needed for fixed fields.

## A uniform bound for the widened fair law

The one-site difference has law \(b_m(j)=4^{-m}\binom{2m}{m+j}\), with value zero outside the support. Its centered ratio satisfies
\[
 b_m(j)\le b_m(0)\exp[-j^2/(m+1/2)].
\]
Indeed consecutive positive-side ratios are \((a-v)/(a+v)\) with \(a=m+1/2\), \(v=j-1/2\); summing their log bounds \(-2v/a\) proves the inequality. At a monic irreducible unit polynomial \(P\) of degree \(d\), the integral coefficient kernel through width \(n\) consists precisely of integer shifts of \(P\) and their integral combinations. Its basis \(P,TP,\ldots,T^{n-d-1}P\) is empty at \(d\ge n\). By the coefficient two-norm bound and Jensen, each Gram–Schmidt length is at least \(M(P)\): subtracting real multiples of earlier rows leaves \(P\) times a monic real polynomial.

Every translated one-dimensional Gaussian theta sum is at most the centered one by Poisson summation. Successive summation in Gram–Schmidt coordinates, starting with the coefficient of the first basis row after fixing later ones, therefore bounds the kernel Gaussian sum by \(\Theta^{\max(n-d,0)}\), where
\[
 \Theta=\sum_{j\in\mathbb Z}\exp[-e^{2h_*}j^2/(m+1/2)]
       =\sqrt{\pi(m+1/2)}\,e^{-h_*}(1+O(e^{-cm})).
\]
Here \(M(P)\ge e^{h_*}\), and all implied constants can be absolute since \(1\le e^{h_*}<2\). As \(\Theta\ge1\) and \(b_m(0)\le(\pi m)^{-1/2}\) by the central binomial bound, the independent one-site envelopes give
\[
               c_{n,m}(\alpha)\le [b_m(0)\Theta]^n
                              \le \exp[-nh_*+O(n/m)].                    \tag{3}
\]
This compares the actual widened collision probability throughout, including when the alphabet grows arbitrarily slowly.

## Reading the same exponents at a physical scattering frequency

For any second-stage digit law on \(\mathbb F_p\), used identically and independently by the two walks, let \(D_x\) be the transition matrix of their difference, with states updated by \(z\mapsto xz+B-B'\). Put \(c_s=(D_x^s)_{00}\). For \(|w|<1\) the delayed diagonal resolvent is \(U_n(w)=[D_x^n(I-wD_x)^{-1}]_{00}=\sum_{j\ge0}c_{n+j}w^j\). At \(w=-1\) take its radial Abel limit. Uniformly in the prime, multiplier, width and digit law,
\[
                        c_n/2\le U_n(-1)\le c_n.                         \tag{4}
\]
Indeed write \(f(t)=|\widehat{\mathcal L(B)}(t)|^2\in[0,1]\). Then \(c_s=\mathbb E_t\prod_{i<s} f(x^it)\) is nonincreasing. By shifting the Fourier variable, its second difference \(c_s-2c_{s+1}+c_{s+2}\) is \(\mathbb E_t(1-f(t))(1-f(x^{s+1}t))\prod_{i=1}^{s}f(x^it)\ge0\). Thus \(d_j=c_{n+j}-c_{n+j+1}\ge0\) decreases, with \(\sum d_j\le c_n\). Summation by parts gives \(2U_n(-1)=c_n+d_0-d_1+d_2-\cdots\in[c_n,2c_n]\), proving (4) even for a deterministic digit. It follows that replacing \(c_{n,m}(x)\) in (2) by \(U_n(-1)\) of its actual second-stage difference walk changes the whole positive statistic by at most a factor two. Both exponents in (1) remain unchanged. [Binary delayed resolvent and triangular decomposition](../../solved-conjectures/research/lehmer-mahler-measure/the-fair-binary-collision-at-one-physical-scattering-frequency.md)

More generally, on every closed scattering arc \(|w|=1,\ |1-w|\ge\delta>0\), the real part of \((1-w)U_n(w)\) lies between \(\min(1/2,\delta^3/8)c_n\) and \(2c_n\). To see this, write the decreasing convex sequence \(c_{n+j}\) as the constant \(c_\infty\) plus the triangular sequences \((1-j/L)_+\) with weights \(L(d_{L-1}-d_L)\), \(L\ge1\). Their weights and the constant sum to \(c_n\). Each triangle's transformed resolvent is \(1-L^{-1}\sum_{k=1}^L w^k\). For \(L\ge4/\delta\) its real part is at least \(1/2\) by the geometric sum. For smaller \(L\), the first summand in \(L^{-1}\sum_{k=1}^L(1-\Re w^k)\) alone contributes at least \(\delta^2/(2L)\). The constant sequence contributes its mass. The bounds pass to the Abel limit by domination and give both exponents uniformly on the arc.

## Unconditional decay of the normalized success probability

Put \(N=\lceil\log_2 X\rceil\). For all sufficiently large \(X\), with fixed \(r\), both experiments satisfy
\[
 X\mathcal P_X\le \exp\!\left[-c_r N
              \left(\frac{\ln\ln N}{\ln N}\right)^3\right].            \tag{5}
\]
This upper bound holds for every positive integer \(m\) at the second stage. For the fair law, every native factor of a first word of width at most \(A_r n\) has degree at most \(A_r n\). Dobrowolski's bound gives \(H=\ln M(P)\gg_r(\ln\ln N/\ln N)^3\) uniformly over these nontorsion factors, including bounded degrees. The native one-step bound gives \(c_{n,1}(\alpha)\le[(1+e^{-H})/2]^n\), hence the asserted decay. In the normalized prime mean, the first-word tail and the norm-charge error are \(O_r(N4^{-N}+\ln X/X)\), and the sum of the retained first-word weights over roots is at most \(\mathbb E J\). For any widened second stage the Fourier product at every single prime is the \(m\)-th power of the fair Fourier product, which lies in \([0,1]\). Thus \(c_{n,m}(x)\le c_{n,1}(x)\) before averaging. [Native one-step and degree-dependent bounds](the-exponential-rate-of-the-largest-binary-collision-in-a-prime-cycle.md#two-independent-binary-differences)

One may additionally require that the first meeting observed at \(J\) is the **first positive-time reunion** of the two paths. The same statements (1), (4) and (5) hold with this stricter first-stage weight in (2). The upper bounds follow from inclusion. For each fixed source in the lower bound, choose two specified binary tapes realizing a shortest nonzero signed collision at that source. Both endpoint coefficients of their difference are nonzero, since removing an endpoint zero would shorten the relation. Consequently the paths differ at their first step. Every proper nonempty chronological prefix has a nonzero difference polynomial (its first digit differs) and cannot end in equality at the native source by minimality. The norms of these finitely many nonzero prefix values exclude only finitely many primes. On all the remaining eligible split primes, observing these tapes at their fixed width is a genuine first positive-time reunion of fixed positive probability. The independent second-stage probabilities, and hence the limiting exponents, are as before.

## A pointwise upper bound for the widened walk

For every fixed \(D>0\), set \(n_D=\lceil D\ln p\rceil\). At every sufficiently large prime and every \(x\) of order at least \((\log_2 p)^2\), the physical second-stage collision satisfies
\[
 -\ln c_{n_D,m}(x)\ge \min(\ln p,n_Dh_*)-O_D(n_D/m)
       \qquad(m\ge m_D).                                                \tag{6}
\]
In particular, at the original width and at each individual prime, the normalized success probability \(S_p\) of (2) is at most \(\mathbb E[J]\exp[-nh_*+O(n/m)]\). This also holds under censoring or the first-reunion requirement. The near-minimizing fixed sources in the lower-bound proof show sharpness in the exponent on a positive fraction of every sufficiently large dyad, for any fixed tolerance when \(m\to\infty\) and \(\ln m=o(n)\).

For the proof, fix \(m\) throughout all prefixes of this one walk. At width \(t\le n_D\) let \(\Lambda_t=\{a\in\mathbb Z^t:\sum_i a_ix^i=0\pmod p\}\), and write \(\rho_g(\Lambda)=\sum_{a\in\Lambda}\exp(-\pi\|a\|^2/g^2)\). The one-site estimate used in (3) gives \(c_{t,m}(x)\le b_m(0)^t\rho_g(\Lambda_t)\) with \(g^2=\pi(m+1/2)\). Use the congruence-lattice filtration at level \(w=4+2/D\). If its low sublattice has determinant \(d_0\) and codimension \(k\), the established Gaussian mass bound for this filtration is
\[
 \rho_g(\Lambda_t)/g^t\le d_0^{-1}
        \exp[-(w-\ln K)k+O_D(t e^{-c_Dg^2})],
 \qquad K=(1-e^{-1/(2e)})^{-1},\quad g\ge g_D .
\]
As \(b_m(0)g\le\sqrt{1+1/(2m)}\), this yields \(-\ln c_{t,m}(x)\ge\ln d_0+(w-\ln K)k-O_D(t/m)\). If some prefix has \(k=0\), then \(d_0=p\). Otherwise the stationary prefix supplied by the filtration has \(\ln d_0\ge(n_D-2k)h_*\). The order hypothesis excludes a marked cyclotomic factor there. Since \(w-\ln K>2h_*\), either choice proves (6) by the monotonicity \(c_{n_D,m}(x)\le c_{t,m}(x)\). Finally \(\sum_x b_p(x)\le\mathbb E[J]\) by the first-word root count. [Gaussian mass bound and selection of the prefix](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber)
