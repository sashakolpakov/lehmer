# Reading all short fair collision profiles from two punctured eigenvalues

Let \(n\to\infty\), \(2^{n-1}<p<2^n\), and let \(m\ge1\) satisfy \(m\ln(2m)\le c_0\ln n\) for a fixed sufficiently small absolute \(c_0>0\). Write \(B=n/m\). For \(z\in\mathbb F_p^\times\) the affine walk starts at zero and takes steps \(v\mapsto zv+e-e'\) with fresh independent fair bits. Write \(c_j(z)\) for the probability of a return at time \(j\), including paths with previous visits, and \(\rho_z\) for the Perron eigenvalue of the transition matrix with state zero deleted. Use the real transformed eigenvalue
\[
                         L_z=\frac{\rho_z}{p(1-\rho_z)}.
\]

Outside a relative fraction \(O(e^{-cB})\) of the primes in each such dyad, two transformed eigenvalue readings recover \(c_1(z),\ldots,c_m(z)\) exactly for **every** \(z\) of order \(>\sqrt p\), on one common good set of primes. The first reading is at \(z\) and can have absolute error \(4^{-m}/4\). The second is needed at no more than \(O((1+m)^4 4^m)\) marks in any one prime field. It is at \(y\) with \(y^\ell=z\), where a single prime \(\ell\in[B/2,B]\) is chosen coprime to \(p-1\), depending on \(p\) alone. Its allowed error is \(2^{-n+B/4}\). On the dyadic good set, the second reading removes all false positives from the first test. There is no preliminary list of accepted marks or assumed equality of prime and algebraic binary partitions.

## What the first eigenvalue can see at every prime

Let \(g=g_z\) be the least number of consecutive sites with a nontrivial binary collision, equivalently the shortest signed-return width; \(g\le n\) since \(2^n>p\). Put \(G_z=\sum_{j\ge0}(c_j(z)-1/p)\). Uniformly at orders at least \(\ln p\), one has, with absolute constants,
\[
 2\,4^{-g}-O(n^4/p)\ \le\ L_z-2\
               \le C(1+g)^4\,2^{-g}+O(n^4/p).                       \tag{1}
\]
Indeed \(c_j\ge2^{-j}\) by the coincident tapes, and \(c_j\ge1/p\) by Cauchy–Schwarz. At the first return width the ordered distinct colliding pair and its reverse give \(c_g\ge2^{-g}+2\,4^{-g}\). Thus \(G_z-2\ge 2\,4^{-g}-\sum_{j\ge0}\min(1/p,2^{-j})-1/p\). The absolute sum of the differences \(c_j-1/p-2^{-j}\) is at most \(C(1+g)^4 2^{-g}\) in this order range. Also \(\|D_{z,0}^T\|\le1/2\) for some \(T=O(n^2)\) on the nonconstant modes. The diagonal cofactor identity, with the derivative of the centered resolvent bounded by \(O(T^2)\) on \(|w|\le1+2/p\), gives \(L_z=G_z+O(T^2/p)\). These arguments apply even if the order is below \(\sqrt p\). [Absolute return-coefficient estimate and logarithmic order cutoff](the-first-return-law-at-every-diverging-multiplicative-order.md) · [Cofactor and Perron comparison](the-natural-width-scattering-measure-from-the-fair-return-process.md#the-whole-centered-resolvent-and-one-boundary-reading)

Accept the first reading if its value minus two is at least \(4^{-m}\). Since \(n^4/p=o(4^{-m})\), a rejected mark must have \(g>m\), so its entire desired profile is \(c_j=2^{-j}\) for \(1\le j\le m\). An accepted mark must have
\[
               g\le M=2m+\lceil C_1\ln(2m)\rceil                       \tag{2}
\]
for a sufficiently large absolute \(C_1\). This follows from the upper bound in (1), since \(C(1+g)^4 2^{-g}<4^{-m}/2\) throughout \(g>M\). Both implications have room for the stated error in the reading.

There is a sharper counting estimate than simply enumerating all width-\(M\) returns. For \(0<\tau\le1/4\) with \(\ln^2(2/\tau)\le c_1\ln p\) and sufficiently small absolute \(c_1>0\),
\[
 \#\{z:\operatorname{ord}_p(z)\ge\ln p,\ L_z-2\ge\tau\}
                     \ll \tau^{-1}\ln^4(2/\tau).                      \tag{3}
\]
Take \(J=\lceil C_2\ln^2(2/\tau)\rceil\le\lfloor\ln p\rfloor\). For \(j\le\lfloor\ln p\rfloor\) the short-site dissociation bound gives \(c_j\le e^{-c_2\sqrt j}\). The sum from \(J+1\) to \(\lfloor\ln p\rfloor\) is at most \(\tau/8\) for large \(C_2\). For \(j_0=\lfloor\ln p\rfloor\) the remaining centered tail is \(O(T(c_{j_0}-1/p))\): each complete further block of \(T\) steps multiplies every nonprincipal Fourier product by at most \(1/2\). This is \(O(n^2 e^{-c_2\sqrt {j_0}})\le\tau/8\) upon reducing \(c_1\). The comparison error \(O(n^4/p)\) is also at most \(\tau/8\). Thus each such mark satisfies \(\sum_{j\le J}(c_j(z)-2^{-j})\ge\tau/2\). For each \(j\), freeze the signed difference tape. If its polynomial is nonzero, it has at most \(j-1\) roots in the field, since its nonzero coefficients are \(\pm1\). Its probability of being identically zero is \(2^{-j}\). Summing over all \(z\) bounds \(\sum_z(c_j(z)-2^{-j})\) by \(j-1\) for \(j\ge1\). Summation through \(J\) proves (3), including the asserted candidate count with \(\tau=3\,4^{-m}/4\). [Dissociation and Fourier block estimates at these widths](the-first-return-law-at-every-diverging-multiplicative-order.md)

## Resolving every surviving mark on the same prime

The argument for (2) implies that every surviving \(z\) is a root of a width-\(M\) signed word. Every such nonzero word, after translation, has unit leading and constant coefficients. All its nontorsion irreducible unit factors together with those from the other words have total degree at most \(D=M3^M=n^{o(1)}\). The log discriminants of individual labels and pairwise products are \(O(M\ln(2M))\); the same bound applies to a nonzero norm of a width-\(M\) signed word at a label. These bounds are smaller than \(\ln p\), so each surviving \(z\) has one label \(P\), the natural short endpoint partition agrees there, and cyclotomic labels are excluded by the order \(>\sqrt p\). This is a consequence of the measured screen. [Short-word norm and distinct-label argument](the-prime-mean-at-one-prescribed-binary-splitting-stride.md#recovering-all-the-field-points-from-the-shorter-word)

For each prime \(\ell\in[B/2,B]\), \(P(T^\ell)\) is irreducible by the house bound and the prime binomial criterion from the same argument, since \(\ell\gg M^2\ln(2M)\). Fix \(\beta\) with minimal polynomial \(P\) and \(\alpha^\ell=\beta\). For any \(z\) labeled by \(P\), any \(y^\ell=z\) of order \(>\sqrt p\), and the corresponding native radical, the centered resolvent and native Green value at one have the mean bound
\[
 \mathbb E_n\sum_{\ell,P,z,y}
           |G_y-U_\alpha(1)|\ll n^{C_3}D\,2^{-n}.                    \tag{4}
\]
Here include every width-\(M\) label and every pair of actual roots at the indicated orders; each \(\ell\) and each \(y\) are charged separately. In detail, freeze the chronological fair tape through each \(j\le n^3\). A nonzero value \(W(\alpha)\) has log absolute norm \(O(\ell M\ln(2n^3)+n^3\ln(2M))\), hence at most \(O(n^{C})\) dyadic prime divisors. Per such prime there are at most \(\ell\deg P\) choices of \(y\). Sum these polynomial charges over times, over the at most \(n\) possible strides, and over the labels. The same tape at both places ensures inclusion of every native zero. Centering costs \(O(n^{C}D/p)\) per dyad after averaging. Beyond \(n^3\), the nonconstant contraction for \(y\) and the native atom bound \(c_j(\alpha)\le e^{-c j/M}\) make both tails smaller than every fixed inverse power of \(p\). Dividing the prime-incidence count by \(\asymp2^n/n\) gives (4). This proof of (4) is independent of whether the first screening measurement accepted a given \(z\). [Full centered-resolvent comparison and finite decoding](the-natural-width-scattering-measure-from-the-fair-return-process.md#the-whole-centered-resolvent-and-one-boundary-reading)

By Markov's inequality, except at relative frequency \(O(Dn^{C_3}2^{-B/4})\), every candidate in (4) is within \(2^{-n+B/4}\) of its native reading. Also \(L_y-G_y=O(n^4/p)=o(2^{-n+B/4})\). To decode from this reading, write \(c_u=c_u(\beta)\) and \(G_\ell(r)=1+r+\cdots+r^{\ell-1}\). Grouping the independent native lanes gives
\[
                  U_\alpha(1)=\sum_{u\ge0}c_u^\ell
                                      G_\ell(c_{u+1}/c_u).
\]
Recover \(c_1,\ldots,c_m\) successively starting at \(c_0=1\). Subtract the first \(u\) completed blocks using the exact choices already recovered, then divide by \(c_u^\ell\ge2^{-(m-1)\ell}\ge2^{-n+B/2}\). The normalized reading error is \(O(2^{-B/4})\). The native collision probability strictly decreases at each step, by the squared norm of the difference between the finite endpoint law and its translate by the nonzero step. The grid \(c_{u+1}\in4^{-(u+1)}\mathbb Z\) implies \(c_{u+1}/c_u\le1-4^{-m}\). Later time coefficients through \(n^3\) therefore contribute after division at most \(O(n^3(1-4^{-m})^\ell)\); the tail after that is \(O(p^{-2}/c_u^\ell)\). All these errors are \(o(4^{-m})\). Distinct candidates for \(c_{u+1}/c_u\) are at least \(4^{-m}\) apart, and \(G'_\ell\ge1\) on \([0,1]\). The nearest grid image yields the unique correct \(c_{u+1}\). Thus an accepted mark with \(m<g\le M\) is assigned the injective profile at every step, also removing all these initial false positives.

Finally, let \(Q=\prod_{B/2\le\ell\le B}\ell\), the product over primes. The prime number theorem gives \(\ln Q=(1/2+o(1))B\). If no allowed stride is invertible modulo \(p-1\), then \(p\equiv1\bmod Q\). Here \(\ln Q\le(1/2+o(1))n<0.8\ln(2^{n-1})\), and \(\varphi(Q)\gg Q\) since \(Q\) uses only primes in one dyadic interval. Brun–Titchmarsh bounds the relative frequency of these primes by \(O(1/\varphi(Q))=\exp[-(1/2+o(1))B]\). At every other prime choose, for instance, the least allowed stride coprime to \(p-1\). All \(z\) have their unique preimage \(y\), with unchanged order, and the comparison (4) already covers that common stride. The only residual error in the all-field classification is the stated exceptional set of primes.

## A shorter probe with deterministic norm control

There are positive absolute constants \(K,c\) with the following property. Take any real \(h\ge K(1+m)^2\) satisfying
\[
     hm\ln(2hm+\ln(2n))+\ln(2n)\ln(2m)\le c n.                       \tag{5}
\]
Use the same screen at \(z\), then any prime \(\ell\in[h,2h]\) coprime to \(p-1\). At **every** such prime field the two readings recover the whole short profile at every mark of order \(>\sqrt p\). An absolute error \(2^{-3\ell m}\) suffices in the transformed second eigenvalue. Thus the only primes that can fail this version of the protocol have every prime \(\ell\in[h,2h]\) dividing \(p-1\), a directly checkable condition. Their relative dyadic frequency is \(O(e^{-c' h})\) for an absolute \(c'>0\), by Brun–Titchmarsh at the product as above (for bounded \(h\) enlarge the absolute constant). In particular \(h=K(1+m)^2\) allows \(m\le c'(n/\ln(2n))^{1/3}\) after decreasing \(c'\). In this range the required second-eigenvalue precision is \(2^{-O(m^3)}\) after transformation, or \(p^{-1}2^{-O(m^3)}\) for the Perron eigenvalue itself. The screen cardinality (3) still applies throughout.

The improvement uses a uniform bound on how slowly a native fair collision probability can decrease. For any nontorsion algebraic unit \(\beta\) and \(u\ge0\),
\[
      \frac{c_{u+1}(\beta)}{c_u(\beta)}
            \le \frac12\left(1+\sqrt{\frac{u}{1+u}}\right)
            \le 1-\frac{1}{4(1+u)}.                                  \tag{6}
\]
Let \(\mu\) be the \(u\)-site binary endpoint law in the additive group \(\mathbb Z[\beta]\), and set \(f=\mu/\sqrt{c_u}\) in its real \(\ell^2\) space. Choose an embedding with \(|\sigma\beta|\ge1\). The real coordinate \(X(v)=\Re(\sigma v/(\sigma\beta)^u)\) increases by one under translation by \(\beta^u\). Its variance under the probability \(f^2\) is at most \(u/4\). Indeed \(f^2\) is exactly the law of the common endpoint of two independent fair tapes conditioned on equality. Given the complete difference tape, use the average of the two endpoints. At disagreement sites the average digit is \(1/2\). At agreement sites the common bits remain independent fair bits because the equality constraint depends only on the differences. The conditional mean is the same for every difference tape, and the squared coefficient of each centered bit in \(X\) is at most one. Averaging the variances proves the bound.

Let \(S\) translate by \(\beta^u\), so \([X,S]=S\) on finite-support vectors, and set \(a=\langle f,Sf\rangle\). Pairing the commutator against \(f\) and centering \(X\) gives
\[
        a\le 2\sqrt{\operatorname{Var}_{f^2}X}\,\sqrt{1-a^2}.
\]
Indeed in the two scalar products one may subtract \(af\) from \(Sf\) and \(S^*f\), respectively; each resulting vector has norm \(\sqrt{1-a^2}\). Adding one more fair bit gives \(c_{u+1}/c_u=(1+a)/2\), which proves (6). The order \(1/u\) of the guaranteed drop cannot be improved for general repeated equal sites, where \(a=u/(u+1)\) by the middle binomial coefficient identity.

As before, the screen forces one marked unit label of degree \(d\le M=O(1+m)\) at every accepted \(z\). Its log measure \(H\) satisfies \(0<H\le\ln\sqrt M\). The height lower bound \(\ln(2)/(4d^2)\) for a potential \(\ell\)-th root in its degree-\(d\) field rules out such a root once \(\ell>4dH/\ln2\), as is ensured by the stated \(h\). Hence \(P(T^\ell)\) is irreducible. Write \(I=I(H)\) for the native peak exponent. One has \(I\gg1/M\) and \(H/I\ll\max(1,H)\) by the house bound at \(P\), monotonicity of \(I\), and \(I(H)\sim H\) at zero. Set \(J=\lceil C(\ell m+\ln(2n))/I\rceil\) with \(C\) a sufficiently large absolute constant. For **every** signed word of length at most \(J\) with nonzero value at the radical,
\[
        \ln |N(W(\alpha))|\le\ell d\ln(2J)+JH<\ln p .
\]
In fact \(\ln(2J)\ll\ln(2hm+\ln(2n))\), and \(JH\ll(\ell m+\ln(2n))\ln(2m)\). Thus (5), with small enough \(c\), gives the strict inequality. The prime and native return coefficients coincide through \(J\) without a prime deletion. Beyond \(J\), the total centered prime tail is at most \(2T(c_J(y)-1/p)\le2T e^{-JI}\), by the same Fourier block contraction as in (3), and the native tail is \(O(e^{-JI}/I)\). Counting the \(O(J/p)\) cost of centering the early terms and the \(O(n^4/p)\) deterministic Perron error gives
\[
                       |L_y-U_\alpha(1)|\ll 2^{-4\ell m}.              \tag{7}
\]
Here (5) ensures all the polynomial multiples of \(1/p\) fit the error. The selection of \(J\) depends on the inferred label only in the proof. The decoder uses neither \(P\) nor \(J\).

Finally the unread native blocks after the one for \(u<m\) have combined normalized mass at most
\[
   \ell\sum_{v\ge u+1} (c_v/c_u)^\ell
          \ll \ell(1+m)^2(c_{u+1}/c_u)^\ell
          \ll \ell(1+m)^2 e^{-\ell/[4(1+m)]}.
\]
For the first bound inside the estimate use \(c_v\le c_{u+1}\) for \(v\le C M(u+1)\). Beyond this cutoff \(c_v\le e^{-v I}\), \(c_{u+1}\ge2^{-(u+1)}\) give a geometric tail bounded by \(O(1+1/(\ell I))c_{u+1}^{\ell}\). By (6) and the lower bound on \(h\), the displayed total is below \(4^{-m}/10\) for large enough absolute \(K\). After division by \(c_u^\ell\ge2^{-\ell(m-1)}\), the observation error and the error in (7) are also below \(4^{-m}/10\). The same nearest-grid induction proves the deterministic assertion. Converting the stated error tolerance to the untransformed eigenvalue costs at most an absolute constant times \(p\) in the forward sensitivity: (1) bounds \(L_y\) above by an absolute constant, and the identity \(1-\rho_y=1/(1+pL_y)\) gives the derivative \(1/[p(1-\rho_y)^2]=O(p)\).

## A one-step estimate from all expanding conjugates

Let \(\beta\) be a nontorsion algebraic unit of logarithmic Mahler measure \(H\). The fair collision probabilities at every native width satisfy
\[
             \frac{c_{u+1}(\beta)}{c_u(\beta)}
                          \le \frac{1+e^{-H}}{2}\qquad(u\ge0).          \tag{8}
\]
Use a real coordinate for each real expanding conjugate of \(\beta\) and two real coordinates for each conjugate pair of nonreal expanding conjugates. Let \(a_i\in\mathbb R^s\) represent \(\beta^i\) in these coordinates. Multiplication by \(\beta\) acts by a fixed invertible real matrix \(T\) with \(|\det T|=e^H\). The first \(s\) columns are independent by the Vandermonde determinant on the distinct expanding conjugates. For \(u<s\) the new bit therefore gives two disjoint translates and \(c_{u+1}/c_u=1/2\).

For \(u\ge s\), the matrix \(G_u=\sum_{i<u}a_i a_i^{\mathsf T}\) is positive definite. Put \(\lambda=a_u^{\mathsf T}G_u^{-1}a_u\). The two formulas for the same Gram matrix give
\[
  1+\lambda=\frac{\det(G_u+a_u a_u^{\mathsf T})}{\det G_u}
      =\frac{\det(TG_u T^{\mathsf T}+a_0a_0^{\mathsf T})}{\det G_u}
      \ge e^{2H}.
\]
The linear coordinate \(X(v)=a_u^{\mathsf T}G_u^{-1}v/\lambda\) increases by one at the next site and satisfies \(\sum_{i<u}X(a_i)^2=1/\lambda\). Under the squared-endpoint law in the proof of (6), its conditional mean given the difference tape is constant and its variance is at most \(1/(4\lambda)\). The commutator estimate there gives \(a\le1/\sqrt{1+\lambda}\), proving (8).

This gives an individual-step bound at the original prime. Suppose \(\operatorname{ord}_p(z)>\sqrt p\), \(2u^2<\sqrt p\), and \((u+1)^{3u/2}<p\) with \(u\ge1\). Put \(\Gamma_u=\max\{1,(\ln(2u)/\ln\ln(5u))^3\}\). For an absolute \(c_*>0\),
\[
       \frac{c_{u+1}(z)}{c_u(z)}
              \le \frac{1+\exp(-c_*/\Gamma_u)}2 .                    \tag{9}
\]
If the first \(u+1\) bits yield distinct endpoints the ratio is \(1/2\). Otherwise factor a nonzero signed return on these sites after removing its initial power of \(T\). Some monic irreducible unit factor \(P\) vanishes at \(z\) modulo \(p\). Its degree is at most \(u\), and \(H=\ln M(P)\le\frac12\ln(u+1)\) by Parseval and Jensen. A cyclotomic factor of degree at most \(u\) has order at most \(2u^2\), so the mark excludes it. At a root \(\beta\) of \(P\), any signed difference \(W\) on the \(u+1\) sites which is nonzero natively has
\[
               1\le |N(W(\beta))|\le(u+1)^{\deg P}e^{uH}<p.
\]
Consequently the prime and native binary partitions agree through these sites. Apply (8) and the uniform form \(H\ge c_*/\Gamma_u\) of [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401). This proves (9) simultaneously at each admissible width and mark, including \(u\le c\ln p/\ln\ln p\) for sufficiently small fixed \(c\).

In the deterministic decoder governed by (5), replace \(h\ge K(1+m)^2\) by \(h\ge K(1+m)\Gamma_m\). Every surviving marked label has degree \(O(1+m)\), hence \(H\gg1/\Gamma_m\). By (8) the normalized unread mass is at most \(C\ell(1+m)^2\exp(-c'\ell/\Gamma_m)<4^{-m}/10\) with sufficiently large absolute \(K\). The same \(h\) ensures the required \(\ell>4dH/\ln2\), since \(H\le\frac12\ln M\) and \(\Gamma_m\gg\ln(2m)\). All the estimates in (5) and (7) are unchanged. Taking \(h=K(1+m)\Gamma_m\) gives the simultaneous exact short-profile readout in the range
\[
              m\le c''\frac{\sqrt n\,(\ln\ln(9n))^{3/2}}
                                  {(\ln(2n))^2}.                       \tag{10}
\]
Indeed the leading term on the left of (5) is \(O(m^2\Gamma_m\ln(2hm+\ln(2n)))\), which is at most \(cn/2\) in (10) for small enough \(c''\). The second term is \(o(n)\). The screen still tests at most \(O((1+m)^4 4^m)\) candidates per field. The second reading needs absolute precision \(2^{-O((1+m)^2\Gamma_m)}\) after transformation, or a further factor \(p^{-1}\) before transformation. At every prime admitting the common stride it works at all the marks at once. The proportion of the other primes in the dyad is \(O(\exp(-c'(1+m)\Gamma_m))\).

## Including every multiplicative order

The outlier count (3) in fact holds for the **entire** punctured spectrum of multipliers, with the same absolute constants up to enlarging the implied constant:
\[
 \#\{z\in\mathbb F_p^\times:L_z-2\ge\tau\}
        \ll \tau^{-1}\ln^4(2/\tau),
 \qquad \ln^2(2/\tau)\le c_1\ln p,\quad 0<\tau\le1/4.                \tag{11}
\]
Keep \(J=\lceil C_2\ln^2(2/\tau)\rceil\) from (3). There are at most \(\sum_{t\le J}t=O(J^2)\) elements of order at most \(J\). For \(J<t<\ln p\), let \(V_z(w)=\sum_{j\ge0}(c_j(z)-1/p)w^j\). The all-order period estimate gives convergence of the centered full resolvent on \(|w|\le1+2/p\) for large enough \(t\), as ensured by the absolute choice of \(C_2\). By the cofactor identity, \(L_z=V_z(w_*)\), where \(w_*=1/\rho_z\in(1,1+2/p]\). Indeed \(p(w-1)V_z(w)\) increases from zero to at least \(2(1-1/p)>1\) on this interval.

From \(J+1\) to \(t-1\) the short-site dissociation bound gives \(c_j\le e^{-c_2\sqrt j}\). From \(t\) onwards, the [full-period bound (8) with damping \(e^{2j/p}\)](the-first-return-law-at-every-diverging-multiplicative-order.md#the-sharper-error-in-the-length-of-the-first-relation) gives a total centered tail \(O(t^2 e^{-c_2\sqrt t}+4^{-t})\). Together these costs are at most \(\tau/4\) for the chosen \(C_2\). For \(j\le J\), replacing \(w_*^j\) by one costs \(O(J^2/p)=o(\tau)\) in the sum. Thus each remaining outlier has \(\sum_{j\le J}(c_j(z)-2^{-j})\ge\tau/2\). The same lower bound holds for the outliers at \(t\ge\ln p\) by the proof of (3). Counting roots over the two ranges together costs \(O(J^2/\tau)\), proving (11).

For the whole-field profile readout in (10), there is a direct test for the small orders. With \(t=\operatorname{ord}_p(z)\), \(d_t=\varphi(t)\), use the exact profile of a primitive complex root \(\zeta_t\) whenever \(d_t\ln(m+1)\le\ln p\). Every nonzero value of a width-\(m\) signed word at \(\zeta_t\) has absolute integer norm at most \(m^{d_t}<p\). Reduction \(\zeta_t\mapsto z\) therefore preserves every equality through width \(m\). This branch uses the order alone. Since \(t\le2\varphi(t)^2\), testing powers up to \(2(\ln p/\ln(m+1))^2\) suffices to recognize it.

At all remaining orders the deterministic two-reading protocol applies. Here \(d_t>\ln p/\ln(m+1)>M\), so the measured short label is nontorsion. For \(t\ge\ln p\) the earlier Fourier contraction \(T=O(n^2)\) applies. If \(t<\ln p\), the [cyclotomic norm separation (4)](the-first-return-law-at-every-diverging-multiplicative-order.md#two-estimates-for-the-number-of-small-phase-energies) gives a least nonprincipal full-period energy of at least \((d_t/t)p^{-2/d_t}\). Repeating this period until the Fourier product is at most \(1/2\) gives a contraction block of length
\[
                T\ll t+(t^2/d_t)p^{2/d_t}\ll n^2(m+1)^2 .
\]
The same bound holds at the unique preimage \(y^\ell=z\) because its order is \(t\). In (1) and (7) the changes are a cofactor error \(O(T^2/p)\) and a centered tail \(O(T e^{-JI})\) at the norm-comparison cutoff \(J\) of (7). The former fits the claimed tolerances by (5); for the latter \(\ln T=O(\ln(2n))\), already paid in that choice of \(J\). The upper estimate of (1) for \(G_z-2\) uses the cited all-order coefficient estimate (7), valid since \(t\ge d_t\to\infty\). Thus at every prime admitting the common invertible stride, the order test and at most two Perron readings per mark give the exact width-\(m\) profile for **every** multiplier in the field. The second reading is needed at most \(O((1+m)^4 4^m)\) times by (11). The exceptional prime frequency and the precision budgets are unchanged from (10).
