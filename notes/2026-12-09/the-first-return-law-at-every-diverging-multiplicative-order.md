# The first-return law at every diverging multiplicative order

Let \(p\) be an odd prime, \(x\in\mathbb F_p^\times\), \(t=\operatorname{ord}_p(x)\) and \(d=\varphi(t)\). On \(\mathbb F_p\) take the transition matrix \(D\) of \(a\mapsto xa+B-B'\) with two independent fair bits at each step. Write \(u_j=D^j(0,0)\), \(v_j=u_j-1/p\) and \(V(z)=\sum_{j\ge0}v_jz^j\). For each fixed \(R\ge0\), uniformly over the primes and multipliers once \(t\) is sufficiently large in terms of \(R\),
\[
 \sum_{j\ge t}v_j e^{Rj/p}\ll_R d^{-1/2},\qquad
 \sum_{j\ge k}v_j e^{Rj/p}\ll_R k^{-1/2}+d^{-1/2}\quad(1\le k\le t). \tag{1}
\]
In particular the full complex power series converges absolutely on \(|z|\le e^{R/p}\). A one-vector norm bound alone gives a vanishing bulk tail when \(d\ln d-2\ln p=\omega(d)\). Counting the vectors of small energy gives (1) for every \(t\to\infty\).

Let \(g\) be the least width supporting a nonzero polynomial with coefficients in \(\{-1,0,1\}\) vanishing at \(x\) modulo \(p\). If \(g\to\infty\), then \(t\to\infty\) since \(g\le t+1\). Deleting the physical state zero gives a matrix \(K\) of spectral radius \(\rho_p\). Uniformly on every compact set of complex \(w\),
\[
 V(1+w/p)\longrightarrow 2,\qquad p(1-\rho_p)\longrightarrow \tfrac12 .
 \tag{2}
\]
The first positive return time \(\tau\), started at zero, has \(\tau/p\) converging in distribution to the equal mixture of an atom at zero and an exponential of mean two. These limits were previously proved for \(t>\sqrt p\). The new estimate is the uniform tail at lower orders. The earlier Dirichlet estimate packs the same cyclotomic vectors for starts with all coordinates small. Here their squared Euclidean energy is counted and the estimate is integrated across all levels. [Earlier punctured eigenvalue law](../../solved-conjectures/research/lehmer-mahler-measure/what-the-leading-eigenvalue-remembers-after-deleting-one-affine-state.md) · [Earlier first-return law](../../solved-conjectures/research/lehmer-mahler-measure/what-the-physical-first-return-channel-remembers-at-long-times.md) · [Complete-period packing for the Dirichlet bound](../../solved-conjectures/research/lehmer-mahler-measure/the-small-set-dirichlet-bound-at-every-prime-and-every-scale.md#using-a-complete-multiplicative-period)

## Two estimates for the number of small phase energies

Put \(A_j(\xi)=\sum_{i<j}\|\xi x^i/p\|_{\mathbb R/\mathbb Z}^2\) with \(i\ge0\), \(A=A_t\), and \(N_j(u)=\#\{\xi\ne0:A_j(\xi)\le u\}\). Fourier inversion of the independent digit differences gives
\[
 F_j(\xi)=\prod_{i<j}\cos^2(\pi\xi x^i/p)\le e^{-4A_j(\xi)},\qquad
 v_j=p^{-1}\sum_{\xi\ne0}F_j(\xi)\ge0 .
\]
Indeed \(|\sin\pi z|\ge2\|z\|\). The factors repeat every \(t\) steps.

For \(5\le j\le t\), \(0<u\le c_0j\), with \(c_0=1/(4\pi^2)\), one has
\[
 N_j(u)/p\ll \sqrt u\,j^{-3/2}. \tag{3}
\]
Write \(L_j(u)\) for the level including zero. On \(L_j(c_0j)\) the real part of the character sum on the first \(j\) powers is at least \(j/2\), by \(1-\cos(2\pi z)\le2\pi^2\|z\|^2\). Orthogonality of the distinct powers gives \(|L_j(c_0j)|\le4p/j<p\). For \(b=\lfloor\sqrt{c_0j/u}\rfloor\), the triangle inequality gives \(bL_j(u)\subseteq L_j(c_0j)\). Cauchy–Davenport now bounds \(1+bN_j(u)\) by \(4p/j\), proving (3). Integrating \(4 e^{-4u}N_j(u)/p\), using the trivial bound above \(c_0j\), gives \(v_j\ll j^{-3/2}\) through \(j=t\). Enlarging the constant covers \(1\le j\le4\).

The full period supplies a second estimate. For each \(\xi\) let \(a_i(\xi)\) be the centered integer representative of \(\xi x^i\), and set \(P_\xi(T)=\sum_{i<t}a_i(\xi)T^i\). Fix a primitive complex \(t\)-th root \(\zeta\). For distinct \(\xi,\xi'\), \(P_\xi-P_{\xi'}\) evaluated at a primitive \(t\)-th root in \(\mathbb F_p\) is zero except at \(x^{-1}\), where it equals \(t(\xi-\xi')\ne0\). This is the finite geometric series. Since \(t\mid p-1\), reduction of \(\mathbb Z[\zeta]\) modulo \(p\) is the product of \(d\) copies of \(\mathbb F_p\) indexed by these roots. The difference at \(\zeta\) is nonzero and its absolute integer norm is divisible by \(p^{d-1}\), from the \(d-1\) distinct prime ideals of norm \(p\).

Let \(Z_\xi=(P_\xi(\zeta^a))_{(a,t)=1}\), with \(a\) ranging through reduced residues modulo \(t\). In the Euclidean metric inherited from \(\mathbb C^d\), these vectors lie in a real space of dimension \(d\) by conjugation. The norm estimate and arithmetic-geometric mean give \(\|Z_\xi-Z_{\xi'}\|_2\ge S=\sqrt d\,p^{1-1/d}\). Full \(t\)-point Parseval gives \(\|Z_\xi\|_2^2\le t p^2 A(\xi)\). Since \(Z_0=0\), the least nonzero energy \(A_{\min}\) and the complete level count satisfy
\[
 A_{\min}\ge(d/t)p^{-2/d},\qquad
 N_t(u)/p\le \left(3\sqrt{tu/d}\right)^d . \tag{4}
\]
Indeed disjoint balls of radius \(S/2\) at the level points lie in a ball of radius \(p\sqrt{tu}+S/2\). Dividing their count by \(p\) yields \((p^{-1/d}+2\sqrt{tu/d})^d\). On a nonempty nonzero level the first term is at most \(\sqrt{tu/d}\) by separation from zero. An empty level already satisfies (4).

## Summing every later period with complex damping

For all nonzero \(\xi\), the \(t\) centered residues in \(A(\xi)\) are distinct. At most two have any given positive absolute value, so \(A_{\min}\gg t^3/p^2\). Together with (4) this shows \(t/(p A_{\min})=o(1)\) uniformly as \(t\to\infty\). Indeed for \(t\le\sqrt p\),
\[
 \frac{t}{p A_{\min}}\le\frac{t^2}{d}p^{2/d-1}\le t^{4/d}/d .
\]
For \(t>\sqrt p\), taking the geometric mean of the two upper bounds for the ratio gives \(t/(p A_{\min})\ll p^{1/d}/\sqrt d\le t^{2/d}/\sqrt d\). Here \(t\le2d^2\), since \(\varphi(t)^2/t=\prod_{\ell^a\parallel t}\ell^{a-2}(\ell-1)^2\ge1/2\).

Fix \(R\). For large enough \(t\), \(e^{Rt/p}F_t(\xi)\le e^{-3A(\xi)}\) for every \(\xi\ne0\). Since \(F_{kt+i}=F_t^kF_i\), \(0\le i<t\), \(0\le F_i\le1\), summing all \(k\ge1\) gives
\[
 \sum_{j\ge t} v_j e^{Rj/p}
 \le e^R\frac t p\sum_{\xi\ne0} G(A(\xi))
 = e^R t\int_0^\infty[-G'(u)]\,N_t(u)/p\,du,\qquad
 G(u)=\frac{1}{e^{3u}-1}. \tag{5}
\]
The equality identifies the upper bound with its level integral. The weight obeys \(-G'(u)\ll u^{-2}\) for all \(u>0\) and \(-G'(u)\ll e^{-3u}\) for \(u\ge1\). With just the minimum in (4), using (3) from \(A_{\min}\) to \(c_0t\) and the trivial bound above gives \(O_R(p^{1/d}/\sqrt d+t e^{-3c_0t})\). This explains the threshold \(d\ln d-2\ln p=\omega(d)\) from a single vector.

For the uniform estimate put \(u_0=d/(144t)\). Below \(u_0\), (4) bounds the normalized count by \(4^{-d}(u/u_0)^{d/2}\); its contribution to (5) is \(O_R(t4^{-d}/[u_0(d/2-1)])\). On \([u_0,c_0t]\), (3) gives \(O_R(t^{-1/2}\int_{u_0}^{c_0t}u^{-3/2}\,du)=O_R(d^{-1/2})\). The contribution above \(c_0t\) is \(O_R(t e^{-3c_0t})\). Since \(t\le2d^2\), the first and third errors are absorbed. This proves the first inequality of (1). Summing \(v_j\ll j^{-3/2}\) up to \(t-1\), with \(e^{Rj/p}\le e^R\), proves the second.

## The pole after deleting zero and the first-return distribution

For \(j<g\), the binary map is injective and \(u_j=2^{-j}\). Each \(F_j\) decreases with \(j\), so \(u_j\le2^{1-g}\) for \(j\ge g\). Summing \(\min(2^{1-g},Cj^{-3/2})\) gives \(O(2^{-g/3})\) by splitting at \(2^{2g/3}\). Equations (1) and \(g\le t+1\) therefore give the weighted coefficient estimate
\[
 \sum_{j\ge0}|v_j-2^{-j}|e^{Rj/p}
 \ll_R 2^{-g/3}+d^{-1/2}+g/p. \tag{6}
\]
Here the prefix \(j<g\) contributes at most \(e^{2R}g/p\), and the geometric reference beyond \(g\) contributes \(O_R(2^{-g})\) since \(g\le t+1\le p\). Pigeonholing gives \(g\le\lceil\log_2p\rceil\). As \(g\to\infty\), (6) and \(\sum 2^{-j}z^j=(1-z/2)^{-1}\) prove the compact uniform limit in (2).

The full diagonal resolvent is \(U(z)=[p(1-z)]^{-1}+V(z)\). Every centered entry of \(D^j\) is bounded in absolute value by \(v_j\), by the same Fourier inversion with a phase. Thus the full resolvent has only its simple stationary pole in \(|z|\le e^{R/p}\) for any fixed \(R\) and all sufficiently large \(t\). The punctured determinant satisfies \(\det(I-zK)=\det(I-zD)U(z)\). The finite chain is irreducible since its affine permutations generate translations, so \(K\) has spectral radius less than one. On the real interval just after \(1\), zeros of the punctured determinant are exactly the solutions of \(p(z-1)V(z)=1\). The left side increases strictly there since the coefficients of \(V\) are nonnegative and \(v_0>0\). By compact uniform convergence it first reaches one at \(z=1+(1/2+o(1))/p\). By Perron–Frobenius that first positive zero equals \(1/\rho_p\), proving (2).

First-return decomposition gives \(\mathbb E z^\tau=1-1/U(z)\) for \(0<z<1\). At \(z=e^{-s/p}\), \(s>0\), the limit is \(1-1/(1/s+2)=1/2+[2(1+2s)]^{-1}\), proving the asserted mixture. Equation (6) also gives an \(O(2^{-g/3}+d^{-1/2}+g/p)\) sum of absolute differences from the discrete model with mass \(1/2+1/(2p)\) at one and masses \((1-1/p)(1-1/(2p))^{j-2}/(4p)\) at \(j\ge2\). Indeed the renewal comparison in the cited first-return note uses only the unweighted coefficient bound in (6). These conclusions concern the physical return distribution; a uniform positive binary collision exponent at logarithmic width remains open.

## Fixed orders and the recurrence boundary

Fix \(t\) while \(p\to\infty\), and set \(G_t=\sum_{j\ge0}u_j(\zeta_t)\), with the same independent digit differences evaluated in the additive group of \(\mathbb Z[\zeta_t]\). At each fixed \(j\), every nonzero signed polynomial value at \(\zeta_t\) has nonzero integer norm. Only finitely many primes divide these finitely many norms. Thus \(u_j\to u_j(\zeta_t)\) uniformly in the primitive roots of the given order.

If \(d>2\), the first bound in (4) gives \(t/(p A_{\min})=O_t(p^{2/d-1})\to0\). With arbitrary fixed \(R\), (4) and integration against \(3k e^{-3ku}\) now bound each \(v_{kt+i}e^{R(kt+i)/p}\) by \(O_{t,R}(k^{-d/2})\) for \(k\ge1,\ 0\le i<t\), uniformly in sufficiently large \(p\). This is a summable majorant. Hence \(G_t<\infty\), \(V(1+w/p)\to G_t\) locally uniformly, and the same cofactor proof gives \(p(1-\rho_p)\to\eta_t=1/G_t\). The scaled return law has an atom \(1-\eta_t\) at zero and mass \(\eta_t\) in an exponential distribution of rate \(\eta_t\).

If \(d\le2\), the native \(k\)-period return satisfies \(u_{kt}(\zeta_t)\gg_t k^{-d/2}\). Indeed on the \(d\)-dimensional dual torus of the power-basis lattice, the product of the first period's squared cosines raised to power \(k\) is bounded below by a positive constant on a neighborhood of zero of radius \(c_t/\sqrt{k}\). Integrating gives the bound. Thus \(G_t=\infty\). For each \(s>0\) the finite-width convergence and positivity show \(\liminf U(e^{-s/p})\ge\sum_{j\le J}u_j(\zeta_t)\) for every fixed \(J\). Renewal gives \(\mathbb E e^{-s\tau/p}\to1\), or \(\tau/p\to0\) in probability. This includes precisely the fixed orders \(1,2,3,4,6\).

## The sharper error in the length of the first relation

Write \(\Delta=(1+g)^4 2^{-g}\). For any fixed \(R\), uniformly once \(t\) is sufficiently large in terms of \(R\),
\[
 \sum_{j\ge0}|v_j-2^{-j}|e^{Rj/p}\ll_R\Delta . \tag{7}
\]
In particular the discrete first-return law differs from the geometric model specified after (6) by \(O(\Delta)\) in the sum of absolute probabilities at **all** primes and orders. The bounded orders excluded when proving (7) at \(R=0\) have bounded \(g\le t+1\), so the elementary bound two on the distance of probability laws covers those cases.

Two earlier inputs cover precisely the following ranges. Put \(Q=\ln p\). For \(1\le j\le\min(t,Q)\), the first \(j\) sites have a dissociated subset of size at least \(c\sqrt j\); conditioning on the other bits gives \(u_j\le e^{-c'\sqrt j}\). Indeed the maximal atom of a uniform word on that subset is the reciprocal of its support size, which also bounds the collision probability after adding independent bits. For \(t\ge Q\), relative pointwise mixing supplies an integer \(T\ll(1+Q)^2\) with \(\max_{\xi\ne0}F_T(\xi)\le1/2\): equation (7) of the mixing estimate with fixed order constant \(1\) reaches relative error \(1/2\) by \(O(Q(\ln Q)^{O(1)})\) sites, which bounds each nonprincipal Fourier coefficient in absolute value. [Short-prefix dissociation with \(j\le \min(t,\ln p)\)](../../solved-conjectures/research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width) · [Mixing at the logarithmic order cutoff](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#pointwise-mixing-and-the-effect-of-a-linear-order-cutoff)

First consider \(t<Q\). In summing the complete periods, keep \(F_t\) in the numerator. The already proved inequality \(e^{Rt/p}F_t\le e^{-3A}\) gives
\[
 \sum_{j\ge t}v_j e^{Rj/p}
 \ll_R \frac t p\sum_{\xi\ne0}\frac{F_t(\xi)}{1-e^{-3A(\xi)}}
 \ll_R t^2u_t+t^2(3/\sqrt d)^d. \tag{8}
\]
Indeed \(A>1/t\) bounds the reciprocal denominator by \(O(t)\), and the mean of \(F_t\) is \(u_t\) when zero is included. For \(0<A\le1/t\), use \(F_t\le1\) and bound the reciprocal by \(O(1/A)\). In this range (4) gives \(N_t(u)/p\le(3/\sqrt d)^d(tu)^{d/2}\). The endpoint term \(tN_t(1/t)/p\) and the integral of \(N_t(u)/(pu^2)\) up to \(1/t\) together cost \(O(t(3/\sqrt d)^d)\) before multiplying by \(t\).

The last error in (8) is \(O(4^{-t})\). For an elementary check, if \(t\) has \(a\) odd prime divisors, their increasing sequence is at least \(2i+1\) at index \(i\). Thus \(t/d\le2\prod_{i=1}^a(1+1/(2i))\ll\sqrt{1+a}\ll\sqrt{\ln(2t)}\), and \(d\ln d/t\to\infty\).

Take \(J=\lceil C(1+g)^2\rceil\) with a sufficiently large absolute \(C\). If \(t\le J\), (8) costs \(O_R(\Delta)\): \(u_t\le2^{1-g}\) whether \(g\le t\) or \(g=t+1\). The intervening times \(g\le j<t\) also cost \(O_R(J2^{-g})\). If \(t>J\), use this latter bound up to \(J\), then sum \(e^{-c'\sqrt j}\) to \(t\). The remainder \(t^2 e^{-c'\sqrt t}+4^{-t}\) from (8) is \(O_R(\Delta)\) by the choice of \(C\).

For \(t\ge Q\), consecutive \(T\)-blocks give \(\sum_{i\ge0}v_{j+i}e^{R(j+i)/p}\ll_R T v_j\) at starting times \(j\le \max(g,Q)\): the block factor including damping is at most \(e^{RT/p}/2\le3/4\) for large \(p\). If \(\lfloor Q\rfloor<J\), start at \(g\) and use \(T\ll (1+g)^4\). Otherwise use \(v_j\le2^{1-g}\) from \(g\) to \(J\), the dissociation bound from \(J\) through \(\lfloor Q\rfloor\), and then \(O_R((1+Q)^2e^{-c'\sqrt{\lfloor Q\rfloor}})=O_R(\Delta)\) for the entire remaining tail. In both order ranges the prefix fee \(O_R(g/p)\) and the remaining geometric reference \(O_R(2^{-g})\) fit \(\Delta\), since \(2^{g-1}\le p\). This proves (7), and the same renewal comparison as for (6) gives the asserted error for the discrete probability law.
