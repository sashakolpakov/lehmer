# A Mahler gap from the end spacing of a binary return

Fix \(K\ge3\). Suppose a nontorsion algebraic number \(z\) has a signed return
\[
       c_0+c_1z^{e_1}+\cdots+c_{r-1}z^{e_{r-1}}=0,\qquad
       c_i\in\{-1,1\},\quad 0=e_0<\cdots<e_{r-1}=L,\quad r\le K.
\]
Put \(d=[\mathbb Q(z):\mathbb Q]\), \(H=\ln M(z)\), and \(g=\max(e_1,L-e_{r-2})\). There is an effectively computable \(\eta_K>0\) such that
\[
 H\ \ge\ \eta_K\,\frac dL,\qquad
 H\ \ge\ \frac{\eta_K\ln2}{4\ln(K-1)}\,\frac gL .                     \tag{1}
\]
Both bounds concern the irreducible minimal polynomial of \(z\), even when the return has many other factors. Thus any fixed positive lower bound on the relative end spacing gives a Mahler gap independent of degree. So does any fixed upper bound on \(L/d\).

There is an elementary choice of constant even when the return has proper vanishing subsums. Write \(W(T)=\sum_i c_i T^{e_i}\), \(Q=\prod_{\ell\le K,\ \ell\ {\rm prime}}\ell\), and \(T_0=1+(K-1)Q\). Take \(\eta_K=\ln(1+1/K)/T_0\). Suppose \(Lh(z)<\eta_K\). If \(W(z^v)=0\), \(\ell>K\) is prime and \(v\ell\le T_0\), Frobenius modulo \(\ell\) gives \(W(z^{v\ell})\in\ell\mathcal O_{\mathbb Q(z)}\). The number \(z\) is an algebraic unit, since both end coefficients of \(W\) have modulus one. If the latter value were nonzero, the logarithm of its absolute norm divided by \(d\) would be at least \(\ln\ell\). Bounding each conjugate gives the upper bound \(\ln K+v\ell Lh(z)<\ln(K+1)\). Therefore \(W(z^{v\ell})=0\). Every integer \(1+jQ\), \(0\le j<r\), has all its prime divisors greater than \(K\). Induction on the factors gives \(W(z^{1+jQ})=0\) for all these \(j\). These equations have Vandermonde matrix \(((z^{Qe_i})^j)_{j,i}\) on the nonzero vector \((c_i z^{e_i})_i\). Its nodes are distinct since \(z\) is nontorsion. The contradiction proves \(L h(z)\ge\eta_K\). Multiplying by \(d/L\) gives the first inequality of (1).

Reverse the word and replace \(z\) by \(z^{-1}\) if necessary so that the larger end spacing \(g\) is the top gap. The product formula gives the same \(H\) for the inverse. Every exterior conjugate \(w\) in this orientation has \(|w|^g\le r-1\) by comparison of the leading term with the remaining terms. Dimitrov's house theorem gives \(d\ln\max_w|w|\ge(\ln2)/4\). Thus \(d\ge g\ln2/(4\ln(K-1))\), proving (1). If \(t\) conjugates in the chosen orientation are exterior then \(H\le t\ln(K-1)/g\). In particular
\[
                 \frac{t}{d}\ge\frac{\eta_K}{\ln(K-1)}\frac gL .
\]
A reciprocal unit has the same exterior count in either orientation. Among reciprocal units with bounded exterior count and \(g/L\) bounded below, these relations force bounded degree and bounded span. In particular only finitely many Salem numbers admit such a return. [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545)

The earlier quadratic estimate gives a sharper dependence on relative end spacing. Put \(H=\ln M(z)\). In the selected orientation, \((1-3H)_+^2\le10d\sum_w(\ln^+|w|)^2\le10dH\ln(K-1)/g\). Substitution of \(d\le LH/\eta_K\) gives
\[
       H\ge \left(3+\sqrt{\frac{10L\ln(K-1)}{g\eta_K}}\right)^{-1}.
\]
There was already a linear-in-\(g/L\) gap from the same archived estimate and \(d\le L\); the span-height argument gives the square-root behavior as \(g/L\to0\). The bound for the first three sites at either end likewise improves upon combining the span-height estimate with the earlier Jensen inequality: for their width \(D_3\), one gets \((D_3/L)\eta_K(1-3H)_+^2\le40H^2(1+\ln^+(4\sqrt{K-2}/H))\). [One-sided quadratic bound](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Jensen bound for end triples](../../solved-conjectures/research/lehmer-mahler-measure/a-jensen-bound-for-small-factors-and-separated-leading-terms.md)

## An explicit lower bound for the octagon family

Let \(F\) be the ten-term octagon polynomial and \(k,D\) coprime with \(D/4\le k\le D/3\). Write \(H_F=\ln M(F)=0.3118758\ldots\). For **every** nontorsion root \(z\) of \(F(T^k,T^D)\) the point \((z^k,z^D)\) belongs to its fixed non-torsion rational irreducible curve of degree eight. Its height is exactly \(D h(z)\). The leading term of the specialized polynomial is separated from all lower terms by at least \(k\). As above,
\[
  d/D\ \ge\ \ln2/(16\ln9),\qquad
  \frac{t}{d}\ \ge\ \frac{D h(z)}{4\ln9}.
\]
The first inequality follows from Dimitrov at every nontorsion factor and the fact that every exterior conjugate satisfies \(|w|^k\le9\). The second follows from \(d h(z)\le t\ln9/k\). The leading term and its separation hold before combining any lower terms, even at a slope where some exponents coincide. [Octagon, curve and support construction](an-octagon-that-survives-seven-term-deletion-in-prime-cyclic-groups.md)

Pontreau's degree-eight bound at every nontorsion point gives
\[
 D h(z)\ge\frac{1.2\cdot10^{-16}}8
              \frac{(\ln\ln16)^{11}}{(\ln16)^{13}} .
\]
Zhang's successive-minima inequality gives a larger asymptotic bound. The canonical height of the curve equals its defining polynomial's logarithmic Mahler measure \(H_F\), so its essential minimum is at least \(H_F/(2\cdot8)\). For any fixed \(\epsilon>0\) only finitely many curve points have height below \(H_F/16-\epsilon\). A nontorsion point on the curve can appear at only one primitive positive slope since \(u^D=v^k\). Thus over the primitive slopes with \(D\to\infty\), taking the minimum over **all** nontorsion factors whenever there are any,
\[
 \liminf\ln M(z)\ \ge\ \frac{H_F\ln2}{256\ln9}
              =0.0003843197\ldots,\qquad
 \liminf\frac{t}{d}\ \ge\ \frac{H_F}{64\ln9}
              =0.0022178250\ldots .
\]
One can sharpen both estimates by using all nine lower monomials in the house bound. Write \(C=-4\ln u\), where \(0<u<1\) is the unique solution of
\[
 u^{20}+u^{19}+u^{16}+u^{15}+u^{13}+u^7+u^5+u^4+u=1 .
\]
At every exterior root the normalized exponent gap below the leading term for site \((i,j)\) is \((4-i)k/D+4-j\ge (4-i)/4+4-j\). Comparing the leading term to the other nine gives \(D\ln|w|\le C=1.7236222\ldots\). Thus \(t/d\ge Dh(z)/C\). Also \(d\le4(D+k)\le16D/3\); the archived quadratic inequality \(1\le(6+10d\ln\max|w|)H\) now yields \(H\ge (6+160C/3)^{-1}>0.01\) at **every** nontorsion factor in the wedge. For the strict numerical bound it suffices that \(u>647/1000\), verified by substituting this rational number in the polynomial, giving \(C<1.75\). As \(D\to\infty\) we can use the stronger estimate \(d=DH/(Dh(z))\) in \((1-3H)_+^2\le10dH C/D\). Zhang's lower bound then gives
\[
 \liminf \ln M(z)\ \ge\ (3+\sqrt{160C/H_F})^{-1}
      =0.0305469\ldots,\qquad
 \liminf t/d\ \ge\ H_F/(16C)=0.0113088\ldots .
\]
Every such degree grows at least linearly in \(D\). In particular sufficiently large primitive specializations in this wedge have no Salem factors. The native atom bound gives the corresponding binary statement: for any fixed \(\theta< I((3+\sqrt{160C/H_F})^{-1})/\ln2=0.0431833\ldots\), every sufficiently large primitive slope and every one of its nontorsion roots has at least \(2^{\theta j}\) distinct binary sums at **every** width \(j\). This persists at prime-field marks with the complete native partition, including the natural-width lifts at which all stride lanes split. Here \(I(s)=u_s\operatorname{arctanh}(u_s)-s\) with \(u_s=\sqrt{1-e^{-2s}}\). Estimates (1) for arbitrary signed words and these sharper family constants leave open the general lower bound when both \(d/L\) and \(g/L\) are small or when the minimum arity grows. [Native atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Pontreau, Theorem 2](https://arxiv.org/pdf/math/0509190#page=3) · [Curve height and Zhang's inequality, Section 2 of Avendaño, Krick and Sombra](https://www.maia.ub.es/~sombra/publications/factorizacion/AvKrSo06.pdf#page=8)

## A numerical certificate for the exponent 0.043

One needs only a rigorous lower bound on \(H_F\). For a univariate polynomial \(G\) of degree at most four, the product over \(\xi^N=-1\) of \(|G(\xi)|\) is at most \(2^4 M(G)^N\). Indeed each root \(\alpha\) contributes \(|1+\alpha^N|\le2\max(1,|\alpha|)^N\). Apply this in the \(X\)-variable and integrate its logarithm over the \(Y\)-circle to get
\[
 H_F\ge \frac1N\sum_{\xi^N=-1}\ln M_Y(F(\xi,Y))-\frac{4\ln2}{N}.
\]
For \(N=4096\) the accompanying ball-arithmetic script encloses the right side in \(0.31119959131277406\pm 8\cdot10^{-18}\). It uses \(2048\) conjugate pairs and isolates all four roots of every sampled fiber, including the leading factor in the univariate Jensen formula. Substituting the certified upper \(C<1.724\) gives lower bounds \(0.04313740\) for the asymptotic binary exponent and \(0.01128188\) for the asymptotic fraction of exterior conjugates. The earlier approximate decimal values use the tabulated Mahler measure. [Reproducible interval and modular checks](verify_octagon_binary_gap.py)

## Growth at ordinary primes even with additional modular collisions

Let \(n=bm\) be as in the prescribed-stride theorem, with \(b\) prime, \(m\to\infty\) and \(m\ln(2m)=o(\ln n)\). At each \(m\) take all irreducible nontorsion factors of the octagon hosts fitting in width \(m\) in the wedge above, restricting to primitive positive slopes with \(D\ge D_0(m)\to\infty\). The construction with \(D\asymp m\) supplies \(\gg m^2\) different factors for a suitably small proportional cutoff. For a prime \(2^{n-1}<p<2^n\), include **every** \(y\in\mathbb F_p\) such that \(P(y^b)=0\) for a selected factor. All residue classes of primes are allowed, and the conclusion has no multiplicative-order condition.

Outside a fraction at most \(2^{-0.957n+o(n)}\) of these primes, all such multipliers simultaneously satisfy
\[
          |S_j(y)|\ge 2^{0.043j}\qquad(1\le j\le n).
\]
At the longer time \(J=\lceil n/0.043\rceil\), for every fixed \(\varepsilon>0\), outside a fraction at most \(n^{-\varepsilon+o(1)}\), all such multipliers satisfy \(|S_J(y)|\ge p/n^{1+\varepsilon}\). These assertions are simultaneous over all roots actually present at a prime. The separate first and second moments above establish their occurrence among ordinary primes. [Prime means](the-prime-mean-at-one-prescribed-binary-splitting-stride.md) · [Prime frequency of the octagon family](an-octagon-that-survives-seven-term-deletion-in-prime-cyclic-groups.md#how-often-the-family-occurs-at-ordinary-primes)

Indeed choose \(\theta'=0.0431\), strictly below the certified exponent. At every selected \(P\) and every width \(u\), the preceding proof bounds the largest binary endpoint probability by \(2^{-\theta' u}\), hence \(c_u(P)\le2^{-\theta' u}\) for the fair collision probability. At a complex root \(\alpha\) of \(P(T^b)\), irreducibility and splitting into \(b\) lanes give \(c_j(\alpha)\le2^{-\theta' j}\) for every \(j\). The physical probability \(c_j(y)\) dominates \(c_j(\alpha)\) since native returns reduce at every such root. At any **one** \(j\le J\), the prime mean of the sum of the excesses over all labels and all their roots \(y\) is at most \(n^{1+o(1)}2^{-n}\). Freeze a single fair difference word \(W\) of length \(j\). If \(W(\alpha)\ne0\), the norm bound \(\ln|N(W(\alpha))|=O(n\ln n)\) pays for all the prime-root pairs simultaneously. For each distinct modular root \(y\) with \(P(y^b)=W(y)=0\), reduction gives a distinct maximal ideal of \(\mathbb Z[\alpha]/(W(\alpha))\) with residue field \(\mathbb F_p\). By the Chinese remainder theorem the product of the residue field sizes divides the size \(|N(W(\alpha))|\) of this finite quotient. Thus the total number of these pairs in the dyad is \(O(\ln n)\) per label and frozen word, including all lifts at the primes \(p\equiv1\bmod b\). Averaging over the word and the \(\asymp 2^n/n\) primes proves the estimate because there are at most \(m3^m=n^{o(1)}\) labels. This is the tape comparison with all lifts included. [Return probability and norm comparison](the-natural-width-scattering-measure-from-the-fair-return-process.md#comparing-the-full-visit-set-through-the-natural-time)

By Cauchy–Schwarz, failure of the claimed prefix bound implies \(c_j(y)>2^{-0.043j}\). For \(1\le j\le n\) the excess is then at least \((1-2^{-(\theta'-0.043)})2^{-0.043n}\). Sum the one-time estimate over the \(n\) possible times to obtain the first exceptional frequency. At \(J\) the native collision probability is \(o(2^{-n})\). Failure of the longer-time bound gives \(c_J(y)>n^{1+\varepsilon}/p\ge n^{1+\varepsilon}/2^n\), costing at most \(n^{-\varepsilon+o(1)}\) of the primes by the one-time estimate. This transfers the exponential lower bound to the ordinary prime group without requiring the complete native partition to survive.
