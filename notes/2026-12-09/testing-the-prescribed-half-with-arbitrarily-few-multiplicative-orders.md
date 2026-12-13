# Testing the prescribed half with arbitrarily few multiplicative orders

Let \(X<p\le2X\), \(Q=\ln X\), \(Q_p=\ln p\), and let \(g(Q)\to\infty\) be any prescribed function. Choose \(t=t(X)\to\infty\) with
\[
      t\le \min\{\ln\ln\ln Q,\,(\ln g(Q))/4\}.
\]
Set \(Y=t,\ Z=X^{1/t},\ U=\exp(\sqrt t)\). Let \(\mathcal P_X\) consist of primes in this dyad such that
\[
 p-1=uv,\qquad
 u=\prod_{\ell\le Y}\ell^{v_\ell(p-1)}\le U,\qquad
 v\text{ is squarefree and all its prime factors exceed }Z.
\]
Every such prime has at most \(g(Q)\) different multiplicative orders. Each order either divides \(u\) or exceeds \(Z\). The family is determined entirely by \(p-1\) and
\[
                    |\mathcal P_X|\asymp {X\,t\ln t\over Q^2}.                  \tag{1}
\]

Write \(S_j(y)\) for the binary sums of \(1,y,\ldots,y^{j-1}\), and \(L_p(y)\) for the first width with \(2^{-1}\in K_p S_j(y)\), where \(K_p=\lceil A\sqrt{\ln(2Q_p)}\rceil\) for a sufficiently large absolute \(A\). Sort the \(p-1\) values in decreasing order, with multiplicity, denoting the \(k\)-th by \(L_p^{[k]}\). Let \(h\) be the infimum of positive log Mahler measures of algebraic units. For every fixed \(A_0\ge0\),
\[
 \lim_{X\to\infty}\max_{p\in\mathcal P_X}
 {L_p^{[\,u+\lfloor A_0 Q_p/\ln K_p\rfloor+1\,]}\over Q_p}={1\over h}.        \tag{2}
\]
The right side is infinite for \(h=0\). For \(A_0>0\) one may also omit \(u\) from the index. For each \(0<C<1/h\), a positive fraction of \(\mathcal P_X\) in every sufficiently large dyad has the indicated order statistic greater than \(C Q_p\). Consequently (2) survives the deletion of any \(o(|\mathcal P_X|)\) primes per dyad.

At width \(\lceil C Q_p\rceil\), for every fixed \(C>0\), every element of the subgroup of order \(u\) misses the prescribed half at every sufficiently large selected prime. If \(h>0\), the total number of misses at width \(\lceil Q_p/h\rceil\) is exactly \(u\).

## Roots of powers in the finite group

Let \(G\) be cyclic of order \(uv\), \((u,v)=1\), where all prime factors of \(v\) exceed \(Z\). For \(z\) of order \(q>Z\) and \(1\le R<Z\), put \(I=uv/q\). Counting distinct elements gives
\[
 \begin{split}
 \#\{y\in G:y^r=z\text{ for some }1\le r\le R\}
     &=\sum_{r\le R}(r,u)\,\mathbf1_{(r,u)\mid I},\\
 a_u(I)&={1\over u}\sum_{e\mid (u,I)}e\,\varphi(u/e),\\
 \left|\#\{y\}-R a_u(I)\right|&\le u a_u(I).                                  \tag{3}
 \end{split}
\]
Indeed \((r,uv)=(r,u)\) and the power map has that kernel size when \(z\) is in its image. The solution sets for different exponents are disjoint, since any common solution has order at least \(q\) dividing a nonzero exponent difference smaller than \(q\). A complete period of the summand has length \(u\) and total mass \(u a_u(I)\). The incomplete positive sum lies between the adjacent complete sums. All the solutions also have the same order after projection to the subgroup of order \(v\) as \(z\), since \(r\) acts invertibly on this subgroup.

For any \(D\mid (u,I)\),
\[
                     a_u(I)\ge {\varphi(u)\over u}\,\tau(D),                    \tag{4}
\]
where \(\tau\) is the divisor function. In fact \(e\varphi(u/e)\ge\varphi(u)\) at every divisor \(e\mid u\). For \(I=1\), \(a_u(1)=\varphi(u)/u\) exactly.

## A common set of primes

First retain the dyadic primes with no prime divisor of \(p-1\) in \((Y,Z]\). Call these primes \(\mathcal B\), and put \(V=\prod_{Y<\ell\le Z}(1-1/(\ell-1))\asymp t\ln t/Q\). For every fixed normal number field \(E/\mathbb Q\) of degree \(G_E\), the fraction of \(\mathcal B\) splitting completely in \(E\) is \(\gg 1/G_E\), with an absolute implied constant and a starting dyad allowed to depend on \(E\). Also \(|\mathcal B|\asymp (X/Q)V\) and, uniformly for \(d\le\sqrt X\),
\[
                    \Pr_{\mathcal B}(d\mid p-1)\ll 1/\varphi(d).                \tag{5}
\]
These are the band sieve estimates (2)–(3) in the linked proof. Their constants apply here as \(Y\to\infty\) and \(\ln Z/\ln X=1/t\to0\). All band moduli eventually avoid \(\operatorname{disc}(E)\). The Chebotarev–Bombieri–Vinogradov theorem gives a fixed positive distribution level \(X^{\delta(E)}\) for the completely split class. The dimension-one sieve parameter \(\delta(E)t\) tends to infinity and the total remainder is \(O_{E,B}(X/Q^B)=o(XV/Q)\) for fixed \(B>2\). For (5) use the absolute dimension-two upper sieve on \(p=dk+1\), of level \(X^{1/4}\), sieving through a small fixed power of \(X\) exceeding \(Z\). Its remainder \(O(X^{1/4}\ln X)\) is negligible even at \(d=\sqrt X\). [Band sieve and uniform modulus bound](testing-binary-growth-when-the-shifted-prime-has-boundedly-many-factors.md#a-sieve-on-primes-dividing-p1) · [Thorner, Theorem 1.1](https://arxiv.org/pdf/1405.5486#page=3)

The expected contribution to \(\ln u\) from prime powers \(\ell^a\le\sqrt X\), \(\ell\le Y\), is \(O(\ln Y)\) by (5) and summing the geometric series. If a larger power of a prime \(\ell\le Y\) divides \(p-1\), then its largest power at most \(\sqrt X\) also divides \(p-1\) and exceeds \(\sqrt X/Y\). The union of these events has probability \(O(Y^2/\sqrt X)\) by (5). Markov's inequality now gives \(u\le U\) outside a relative \(o(1)\). The number of integers \(p-1\) divisible by \(\ell^2\) for some \(\ell>Z\) is \(O(X/Z+\sqrt X)=o(|\mathcal B|)\). Thus \(\mathcal P_X\) contains \(1-o(1)\) of \(\mathcal B\), proving (1). The number of prime factors of \(v\) is at most \(2t\), so \(\tau(p-1)\le U\,2^{2t}\le g(Q)\) eventually.

## Upper count and attainment after discarding multipliers

Let \(y\) have order \(q\mid u\). A modular hit requires \(p\) to divide the norm of the nonzero algebraic integer \(2W(\zeta_q)-1\), where \(W\) has \(J\) digits between zero and \(K_p\). This norm has logarithmic absolute value at most \(\varphi(q)\ln(1+2K_p J)\). Uniformly through \(J=O(Q)\) this is at most \(U\ln(1+2K_p J)=o(Q)\), excluding the hit. All other multipliers have order greater than \(Z>Q_p^2\). When \(h>0\), the all-prime covering theorem reaches every residue at all those multipliers by \(\lceil Q_p/h\rceil\). This proves the upper assertions. [All-prime covering bound](the-digit-alphabet-needed-to-cover-every-multiplier-above-an-order-cutoff.md)

For \(0<C<1/h\) choose a fixed unit \(\beta\) with \(H=\ln M(\beta)>0\) and \(CH<1\), of degree \(d\). Put \(K=\max_{X<p\le 2X}K_p,\ J=\lceil C\ln(2X)\rceil\) and \(R=\lfloor bQ/\ln K\rfloor\), for a fixed \(0<b<(1-CH)/d\). At all but \(X^{CH+db+o(1)}=o(|\mathcal P_X|)\) primes, for every reduction \(z\) of \(\beta\) and every \(r\le R\), all roots \(y^r=z\) miss at width \(J\) and cap \(K\). Decomposing the sites modulo \(r\) uses at most \(e^{JH}[(1+2K)(1+J/r)]^{dr}\) representative native lane tuples. A hit forces a dyadic prime factor of the nonzero resultant of \(2W(T)-1\) and the minimal polynomial of \(\beta\) composed with \(T^r\), for a representative digit word \(W\). Each tuple costs at most a polynomial in \(Q\) primes. This estimate holds before imposing any conditions on \(p-1\). [Original-word norm estimate (10)](the-time-for-repeated-binary-subset-sums-to-cover-the-prime-cycle.md#how-many-multipliers-can-miss-the-same-prescribed-residue)

Choose a fixed squarefree \(D\) and let \(E\) be the compositum of the splitting field of \(\beta\), the \(D\)-th roots of unity and one \(D\)-th root of each conjugate of \(\beta\). This field is normal and \(G_E\le c_\beta D^{d+1}\). At every unramified completely split prime away from \(D\), every reduction \(z\) has \(D\mid I=(p-1)/\operatorname{ord}(z)\). Indeed \(D\mid p-1\) and \(z\) is a \(D\)-th power there. Eventually \(D\mid u\). Moreover \(z\) lies outside the subgroup of order \(u\), since otherwise \(p\) would divide the nonzero norm of \(\beta^u-1\), whose log is at most \(uH+d\ln2=o(Q)\). Thus all the roots in (3) have order exceeding \(Z\).

The probability under \(\mathcal B\) that \(\sum_{\ell\mid u,\,\ell>L}1/\ell>1\) is \(O(1/L)\) by (5). Choose \(L\) a sufficiently large absolute multiple of \(G_E+2\). On a proportion \(\gg1/G_E\) of \(\mathcal P_X\) the prime splits in \(E\), avoids the norm exceptions, and has \(\varphi(u)/u\gg1/\ln(2L)\), by Mertens' product through \(L\) and the bounded reciprocal tail. Equations (3)–(4) give at least
\[
                         (R-u)\,{\varphi(u)\over u}\tau(D)
                      \gg_\beta {bQ\over\ln K}\,{\tau(D)\over\ln(2D)}
\]
distinct misses outside the subgroup of order \(u\). The implied constant is independent of \(D\). Products of successive primes make \(\tau(D)/\ln(2D)\) arbitrarily large. Choosing \(D\) after \(A_0,b,\beta\) and before \(X\) proves the positive-fraction claim, since \(U=o(Q/\ln K)\) and \(\ln K_p/\ln K\to1\) uniformly. Varying \(C\) proves (2).

The earlier almost-prime test permits a fixed bound on the number of factors chosen after the arithmetic sources and asks about binary support at a selected order. Here one common dyadic family works for every source and for the unscreened first width of a single prescribed residue. The proof uses a divergent bound \(g\). A universal fixed number of possible orders would require a different input on primes.

## An unconditional count of the longest hitting times

At any odd prime \(p\), let \(y\) have exact order \(q\), \(d=\varphi(q)\), and put \(M=\lfloor p^{1/d}\rfloor\). For any integer digit cap \(K\ge1\) let \(L\) and \(T\) be respectively the first half-hitting and full-covering widths at this mark. Then
\[
 {p^{1/d}-1\over 2K}\ \le\ L\ \le\ T\ \le\
 q\left\lceil{\min\{dM+q-d,\sqrt{2(dM^2+q-d)\ln(4q)}\}\over K}\right\rceil .       \tag{6}
\]
In particular for \(p^{1/d}\ge\max(2,K)\), both \(\ln(KL)\) and \(\ln(KT)\) equal \((\ln p)/d+O(\ln(2q))\) with absolute constants. The proof uses only one full period of the multiplier and elementary lattice rounding.

The norm of \(2W(\zeta_q)-1\) proves the lower bound as above. For the upper, take the scalar evaluation map on the integral \(q\)-site coefficient vectors, identifying their cyclic shift with multiplication by \(T\) modulo \(T^q-1\). Since \((M+1)^d>p\), there is a nonzero integral vector \(B\) of degree below \(d\), of coefficient height at most \(M\), vanishing at \(y\). Its \(d\) cyclic shifts by \(0,\ldots,d-1\) have independent images in \(\mathbb Q[T]/\Phi_q\): multiplication by \(B(\zeta_q)\ne0\) is invertible there. Retain representatives of all \(q\) physical coordinates, so each shifted vector has height at most \(M\).

The kernel of evaluation at \(\zeta_q\) in \(\mathbb Q[T]/(T^q-1)\) is spanned by the cyclic shifts of
\[
                 1+T^{q/\ell}+\cdots+T^{(\ell-1)q/\ell},
                 \qquad \ell\text{ prime},\quad \ell\mid q.
\]
Indeed in the complex Fourier coordinates such a vector is supported exactly on the characters whose frequency index is divisible by \(\ell\), and its shifts span every one of those coordinate lines. Their union consists of all frequencies imprimitive modulo \(q\). Thus one can select \(q-d\) independent zero-one vectors from these shifts, each vanishing at \(y\) as well. For \(q=1\) this list is empty. Together the two families give a real basis of \(\mathbb R^q\) consisting of integral vectors in the finite kernel.

For a prescribed residue choose any integral coefficient vector representing it. Subtract an integer combination of the basis vectors to approximate the center of a translated coefficient cube. Nearest rounding of the basis coefficients leaves an error of at most \((dM+q-d)/2\) in each physical coordinate. Alternatively round independently to the neighboring integers with the original mean. The sum of squared ranges at each coordinate is at most \(d M^2+q-d\), so Hoeffding's inequality and the union bound yield one joint choice with all errors at most \(\sqrt{(d M^2+q-d)\ln(4q)/2}\). With \(b\) equal to the ceiling in (6), center the target cube at the all-\(Kb/2\) vector. Every residue therefore has an integral representative in \([0,Kb]^q\). Splitting each coefficient among its \(b\) occurrences in \(b\) complete physical periods proves (6).

On \(\mathcal P_X\) this identifies the first \(u\) entries of the unrestricted list without assuming a positive Mahler gap. They come exactly from the subgroup of order \(u\), grouped in order of **increasing** \(\varphi(q)\) over \(q\mid u\), with \(\varphi(q)\) entries per exact order \(q\). Equal totients give a common block. Every other mark covers every residue within
\[
                  J_0=\left\lceil C_0 Q
                    \left({\ln(3Q)\over\ln\ln(10Q)}\right)^3\right\rceil
\]
for a sufficiently large absolute \(C_0\) and the given sufficiently large \(A\). Indeed a missing residue at order \(>Z\) would, by the all-prime cube inverse with \(w=4\), give a marked nontorsion unit factor \(P\) of degree at most \(\ln p/4\) and \((J_0-\ln p/2-1)\ln M(P)\le\ln p\). Dobrowolski's lower bound contradicts this inequality for the stated \(C_0\). The cap qualifies since \(\ln J_0/\ln Q\to1\). [Cube inverse (4)](the-digit-alphabet-needed-to-cover-every-multiplier-above-an-order-cutoff.md#a-cube-covering-bound-in-the-finite-inverse) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

Consequently the entire unrestricted miss count is **exactly \(u\)** at every selected prime and every integer width
\[
                  J_0\le j < {p^{1/\varphi(u)}-1\over 2K_p}.                  \tag{7}
\]
Here \(\varphi(q)\le\varphi(u)\) for all \(q\mid u\). The interval is nonempty for all sufficiently large selected primes because \(u\le U\). Two unequal small-order totients give main exponents in (6) separated by at least \(Q/U^2\), which dominates their uniform \(O(\ln(2U))\) errors. This proves the claimed ordering as well. Equation (2) asks how far the lower endpoint of the interval of exact counts can be brought down on the logarithmic time scale.

## An order-by-order upper count on the whole unsifted field

The cyclic symmetry of the full physical period improves (6). At any prime, for every \(q=\operatorname{ord}_p y,\ d=\varphi(q)\) and \(K\ge1\),
\[
                    T\le q\left\lceil {C p^{1/d}\sqrt{\ln(2q)}\over K}\right\rceil            \tag{8}
\]
with an absolute constant \(C\). For this assertion let \(\Lambda\subset\mathbb Z^q\) be the kernel of evaluation at \(y\). Its dual is
\(\mathbb Z^q+\mathbb Z(1,y,\ldots,y^{q-1})/p\), using integral representatives for the powers. The cyclic shift preserves both lattices. We claim that every rank-\(k\) sublattice of this dual has determinant at least \(p^{-k/d}\).

In the dual choose a nonzero sublattice minimizing the \(k\)-th root of its determinant and, among ties, maximizing \(k\). This exists since bounded integral exterior vectors in each fixed dimension form a finite set after clearing denominators. It is saturated, and unique. Indeed the determinants of two saturated sublattices multiply to at least the determinant of their intersection times that of their saturated sum, with determinant one in rank zero. This follows by projecting off their intersection, adjoining bases and applying the volume inequality for the combined columns. Applied to two minimizers it makes the saturated sum another minimizer. The maximal-rank choice is therefore invariant under cyclic shift.

Let \(V\) be its rational span. If the sublattice is integral its determinant is at least one. Otherwise there is a vector \(v\) such that \(pv\bmod p\) is a nonzero multiple of \((1,y,\ldots,y^{q-1})\). The monic minimal polynomial of shift on \(V\) divides \(T^q-1\) over the rationals and belongs to \(\mathbb Z[T]\). Reducing its annihilation of \(pv\) modulo \(p\) shows that it vanishes at \(y\) or \(y^{-1}\), according to the convention for shift. Since \(p\nmid q\), \(T^q-1\) is separable modulo \(p\) and the only cyclotomic factor of \(T^q-1\) vanishing there is \(\Phi_q\). Thus the minimal polynomial contains \(\Phi_q\), so \(k\ge d\). The index over the intersection with the integral lattice is at most \(p\), and that intersection has determinant at least one. Hence the minimizing \(k\)-th root is at least \(p^{-1/k}\ge p^{-1/d}\), proving the claim for every sublattice.

It follows that \(p^{1/d}\Lambda^*\) is weakly stable. Applying the cube covering theorem to \(p^{-1/d}\Lambda\) gives covering radius at most \(\sqrt{2\mathrm e/\pi}\,\mathbb E\max_{i\le q}|G_i|\ll\sqrt{\ln(2q)}\) in the supremum norm for standard Gaussian coordinates. Scaling back and centering the positive coefficient cube therefore gives one representative of every residue in \([0,Kb]^q\) with \(b\) as in (8). Taking \(b\) physical periods proves the assertion. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/html/2610.29238v1#S1.Thm2)

Now take the original cap \(K=K_p\), and \(Q_p=\ln p\). Uniformly over the **entire** multiplicative group,
\[
 -O(1)\ \le\ \ln(KL)-{Q_p\over d}
       \ \le\ \ln(KT)-{Q_p\over d}
       \ \le\ \ln Q_p+O(\ln\ln Q_p).                                      \tag{9}
\]
The left side follows from (6) if \(p^{1/d}\ge2\), and from \(KL\ge1\) otherwise. For \(d\le Q_p/4\) use (8) and \(q\ll d\ln\ln(3d)\). This last inequality follows from Mertens' product through \(\ln q\), since the prime divisors beyond it have reciprocal sum \(O(1)\), and \(q\le2d^2\). For \(d>Q_p/4\) use the cube inverse and Dobrowolski exactly as for \(J_0\), now with \(Q_p\) throughout. Their argument needed only this totient cutoff. The coefficient of \(\ln Q_p\) in (9) is sharp even for \(L\) on primitive generators. At \(j=\lfloor Q_p/(2\ln(K+1))\rfloor\) the total number of multipliers hitting the half is at most \(j(K+1)^j\), by counting the field roots of all digit equations of degree below \(j\). None of these equations is identically zero, since \(2K+1<p\) eventually and its constant coefficient is odd. This leaves \(1-o(1)\) of the \(\varphi(p-1)\) primitive generators unhit. They have \(Q_p/\varphi(p-1)=o(1)\) and \(\ln(Kj)=\ln Q_p+O(\ln\ln Q_p)\).

There are widths at which the unscreened count is given by an exact divisor sum at **every** sufficiently large prime. Fix \(0<c<2\). For each even integer \(2\le s\le c\sqrt{Q_p/\ln Q_p}\), put \(j_s=\lfloor p^{1/s}/(8K)\rfloor\). Simultaneously at all these integers, the multipliers missing the half are exactly those of totient at most \(s\), and every other multiplier already covers the full field. Thus
\[
       \#\{y\ne0:2^{-1}\notin K S_{j_s}(y)\}
                =\sum_{\substack{q\mid p-1\\\varphi(q)\le s}}\varphi(q).       \tag{10}
\]
The same statement holds at \(s=1\). The lower bound in (6) excludes every \(d\le s\). For \(d>2s+4\), (9) suffices since \(Q_p/s-Q_p/d\gg Q_p/s\gg\ln Q_p\). In the remaining case \(s<d\le2s+4\), \(p^{1/d}\gg K\), and (8) gives
\(\ln(KT)\le Q_p/d+\ln(2s)+O(\ln\ln(3s))\).
For even \(s\) the next possible totient is at least \(s+2\). The difference \(Q_p/s-Q_p/(s+2)\) exceeds \(\ln(2s)+O(\ln\ln(3s))+\ln 8+1\) uniformly through the stated range: at the largest \(s\) its leading lower coefficient in units of \(\ln Q_p\) is \(2/c^2>1/2\). The case \(s=1\) uses \(d\ge2\) directly. This proves (10), including the rounding of the width. This classification concerns widths above the logarithmic scale of (2).
