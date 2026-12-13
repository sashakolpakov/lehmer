# Critical width at every prime from two reciprocal roots

Let \(p\) be an odd prime, \(q=\ln p\), and \(S_n(y)\) the ordinary binary subset sums of \(1,y,\ldots,y^{n-1}\) in \(\mathbb F_p\). The sum of \(K\) copies of this set has digits \(0,\ldots,K\). Take \(K=\lceil A\sqrt{\ln(2q)}\rceil\) for a sufficiently large absolute \(A\). Let \(P\) be a monic irreducible integer polynomial of degree \(d\le q\), with \(0<H=\ln M(P)\le\ln 1.3\), and let \(J=\lceil q/H\rceil\). All the conclusions below are simultaneous for every such \(P\) at each sufficiently large prime.

Write \(\Delta=|\operatorname{disc}(P)|\). A sufficient condition for **every** root \(y\) of \(P\bmod p\) to satisfy \(K S_J(y)=\mathbb F_p\) is
\[
               \tfrac12(d\ln J-\ln\Delta)+(d-1)H\le q.                 \tag{1}
\]
In particular, fix \(\epsilon>0\). All degrees \(d\le(2-\epsilon)q/\ln q\) satisfy this covering conclusion unconditionally. For \(\Delta\ge (a d)^d\) with any fixed \(a>0\), it also holds throughout \(d=o(q/\ln\ln q)\). The earlier simultaneous estimate allowed an exceptional set of primes and also treated degrees beyond these ranges. [Earlier prime-average result](uniform-critical-width-across-moving-unit-polynomials.md)

## The volume that a second residue root costs

For any monic integer polynomial \(F\) of degree \(f\), let \(B_n(F)\) be the \(f\)-by-\(n\) matrix of the powers through \(T^{n-1}\) in the integral power basis modulo \(F\). For \(n\ge f\) define
\[
  V_n(F)=\sqrt{\det(B_n(F)B_n(F)^{\mathsf T})},\qquad
  L_n(F)=\ln V_n(F)-(n-f)\ln M(F).
\]
The quantity \(L_n(F)\) starts at zero and is nondecreasing. Indeed \(V_n(F)\) is also the volume of the coefficient columns \(F,TF,\dots,T^{n-f-1}F\). These are an integral basis of the kernel of the surjective remainder map. The complementary maximal minors agree up to signs, since the remainder map starts with an identity block and the shift columns end with a unit triangular block. The Gram–Schmidt distance for the next shift is the least coefficient two-norm of \(FU\) over real monic \(U\) of the appropriate degree. By Parseval and Jensen that norm is at least \(M(FU)\ge M(F)\). This proof allows repeated factors.

Suppose a residue is missed at \(J\). The stationary lattice gives a monic \(D\) with \(D(y)=0\bmod p\) and integers \(e=\deg D\le c\le q/4\), \(J-2c-1\le N\le J\), such that
\[
       \ln V_N(D)\le q-4c,\qquad (J-2c-1)\ln M(D)+4c\le q.             \tag{2}
\]
The second bound and \(4c>(2c+1)H\) give \(\ln M(D)<H\), so \(P\) and \(D\) are coprime over \(\mathbb Q\). The cap required by the inverse is \(6e^4\sqrt{\ln(2J)}\). Dobrowolski's bound gives \(J\ll q(\ln(3q))^3\) uniformly for \(d\le q\), so one absolute \(A\) suffices. Also \(N\ge e+d\) for large \(p\), by \(H\le\ln1.3\). [Stationary lattice and its exact covolume](what-one-uncovered-residue-costs-in-degree-and-binary-collision-entropy.md#the-integral-lattice-at-the-missing-residue) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

All irreducible factors of \(P D\) have measure below the plastic number and are reciprocal up to sign, by Smyth's theorem and cyclotomic reciprocity. In particular \(y^{-1}\) is a second common root. Indeed \(P(1)\) and \(P(-1)\) are nonzero integers of absolute value at most \(2^d e^H<p\) here. In the Chinese remainder map
\[
  \mathbb Z[T]/(PD)\ \longrightarrow\ \mathbb Z[T]/P\oplus\mathbb Z[T]/D
\]
the determinant in power bases has absolute value \(|\operatorname{Res}(P,D)|\). This follows by using \(1,\dots,T^{d-1},P,\dots,T^{e-1}P\) as the source basis and taking the determinant of multiplication by \(P\) modulo \(D\). Modulo \(p\), the two independent differences of evaluations at \(y,y^{-1}\) vanish on the image. They are independent since evaluation at two distinct points is surjective on the \(P\)-component. Hence \(p^2\mid\operatorname{Res}(P,D)\) by Smith normal form. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Stack the two remainder matrices at length \(N\). The displayed Chinese remainder map times \(B_N(PD)\) is precisely this stack. The determinant inequality for a positive block matrix gives
\[
       p^2 V_N(PD)\le |\operatorname{Res}(P,D)|V_N(PD)
                        \le V_N(P)V_N(D).
\]
Use \(L_N(PD)\ge0\), \(L_N(P)\le L_J(P)\), and (2). After cancellation this gives
\[
         L_J(P)\ \ge\ q+4c-eH+(N-e-d)\ln M(D)>q.                     \tag{3}
\]
Thus the exact sufficient condition for this argument is \(L_J(P)\le q\). It uses the whole stationary \(D\), including its repeated or unmarked factors.

To obtain (1), evaluate the rows of \(B_J(P)\) in the \(d\) conjugate embeddings. The change of basis has determinant of modulus \(\sqrt\Delta\). Each resulting row at a root \(z\) has norm at most \(\sqrt J\max(1,|z|)^{J-1}\). Row Hadamard gives
\[
           L_J(P)\le \tfrac12(d\ln J-\ln\Delta)+(d-1)H .
\]
Now \(\ln J\le\ln q+O(\ln\ln q)\) and \(\Delta\ge1\), giving the unconditional degree range. In the stated large-discriminant range the bound becomes \(\tfrac d2\ln(J/d)+O_a(d)\), which is \(o(q)\) for \(d=o(q/\ln\ln q)\).

## An Abel sum that certifies coverage

For the \(d\) roots \(z_i\) of \(P\), set \(u_i=z_i/\max(1,|z_i|)^2\) and \(a_k=\sum_i u_i^k\). One can test (3) without the discriminant. For every \(0<t<1\),
\[
   2L_J(P)\ \le\ d(J-d)\ln(1/t)+
                       \sum_{k\ge1}\frac{t^k}{k}|a_k|^2.              \tag{4}
\]
If the right side is at most \(2q\) even at one radius, every marked root covers. At a fixed radius, truncation after \(m\) terms has error at most \(d^2t^{m+1}/((m+1)(1-t))\).

To see the exact finite identity behind (4), put \(F(T)=\prod_i(T-u_i)\). The boundary symbols on the unit circle satisfy \(|P|^2=e^{2H}|F|^2\). The Gram matrix of the \(J-d\) coefficient shifts therefore scales by \(e^{2H}\). For the reflected polynomial the complementary-minor identity still holds over \(\mathbb C\), with squared absolute values in Cauchy–Binet. Its remainder minors at columns \(0\le j_1<\cdots<j_d<J\) are the alternant quotients for the Schur polynomials \(s_\lambda(u)\), with \(\lambda_{d+1-i}=j_i-i+1\). This follows first at distinct \(u_i\) by evaluation and then everywhere by polynomial continuity. Consequently
\[
       e^{2L_J(P)}
           =\sum_{\ell(\lambda)\le d,\ \lambda_1\le J-d}|s_\lambda(u)|^2 .
\]
In the finite sum, \(|\lambda|\le d(J-d)\). Insert \(t^{|\lambda|}\) at a cost of at most \(t^{-d(J-d)}\), then extend the resulting positive sum over all partitions. Cauchy's identity at \(\sqrt t\,u_i,\sqrt t\,\bar u_i\) gives the exponential of the series in (4). The absolute convergence at \(t<1\) justifies the logarithmic expansion. [Schur alternants and Cauchy's identity](https://www.symmetricfunctions.com/schur.htm)

There is a finite trace test whose cutoff depends only on \(d,H\). Put \(\delta=H/(2d)\). For a sufficiently large absolute constant \(c_0\), take
\[
       m=\left\lceil c_0(d/H)\,[1+\ln\ln(3+d/H)]\right\rceil .
\]
A missed residue at \(J\) forces
\[
                     \sum_{k=1}^{m}\frac{e^{-k\delta}}{k}|a_k|^2>q .
\]
Indeed the first term of (4) at \(t=e^{-\delta}\) is at most \(q/2\), since \(J-d\le q/H\). The entire Abel sum must therefore exceed \(3q/2\). For \(t'=e^{-\delta/2}\), the reflected-root discriminant estimate bounds the sum at \(t'\) by
\[
          2(d-1)H+d(d-1)(1-t')+d\ln(1/(1-t'))
            \ll d[1+\ln(2+d/H)] .
\]
This follows by expanding the logarithm and separating the diagonal. For distinct roots \(z,w\), the distance divided by \(\max(1,|z|)\max(1,|w|)\) is at most \(2|1-t'u(z)\overline{u(w)}|/(1+t')\). The product of squared root differences is \(\Delta\ge1\). Thus the tail at \(t\) is at most \(e^{-m\delta/2}\) times the last bound, which is at most \(q/2\) by \(d\le q\) and the choice of \(c_0\). This trace test concerns the reflected algebraic conjugates of \(P\). [Reflected-root discriminant estimate](../../solved-conjectures/research/lehmer-mahler-measure/separating-the-factors-of-a-short-signed-recurrence-at-a-prime.md#a-mixed-resultant-from-two-root-sets)

## Lower bounds for the actual first widths

Let \(T_{\rm half}\) and \(T_{\rm full}\) denote first hit of \(1/2\bmod p\) and first full coverage with the same cap. For \(d=o(q/\ln q)\), uniformly at every prime and every marked root,
\[
                T_{\rm half}\sim T_{\rm full}\sim q/H.                 \tag{5}
\]
In fact for any \(n\le J\) with \(nH+d\ln(1+2KJ)<q\), the nonzero norm of \(2U(z)-1\) for a digit word \(U\) is strictly smaller than \(p\) in absolute value. It is nonzero because \(U(z)\) is integral. A hit at \(y\) would force \(p\) to divide it. The same bound lifts every collision of two digit words to the native algebraic root by applying it to their difference when the native difference is nonzero. This also proves exact lifting of collisions for the ordinary binary words at these widths. Taking \(n=\lfloor(1-\epsilon)q/H\rfloor\) for each fixed \(\epsilon>0\), and using (1) for the upper bound, proves (5).

For full coverage alone (5) holds more generally when \(L_J(P)=o(q)\) and \(d\ln\ln q=o(q)\). Indeed for \(d\le n\le J\) the integral endpoints, thickened by unit basis cubes with disjoint interiors, fit in the zonotope of the \(n\) power columns with each segment length \(K+1\). The basis columns are already among the generators. The volume formula, Cauchy–Schwarz on the maximal minors, and \(L_n(P)\le L_J(P)\) thus give
\[
    \ln |K S_n(y)|\le(n-d)H+L_J(P)+d\ln(K+1)+\tfrac12\ln\binom nd .
\]
At \(n=\lfloor(1-\epsilon)q/H\rfloor\) the last three terms after \((n-d)H\) are \(o(q)\), by \(J\ll q(\ln(3q))^3\). Thus even full coverage is impossible at that earlier width. This proves the all-prime first-cover asymptotic in the large-discriminant range above.

## Radical exponents proportional to the logarithm of the prime

Fix one \(P_0\) as above, now of fixed degree \(d_0\) and positive log measure \(H_0\). There exists \(\eta(P_0)>0\) such that at every sufficiently large prime, for every \(1\le r\le\eta(P_0)q\) and every irreducible factor \(G\mid P_0(T^r)\), all roots of \(G\bmod p\) cover at width \(\lceil q/\ln M(G)\rceil\).

First suppose \(P_0(T^r)\) is irreducible. In the power basis its \(r\) exponent classes have disjoint coordinate sets. Writing \(n_j=\#\{0\le i<J:i\equiv j\bmod r\}\) gives the exact identity
\[
       L_J(P_0(T^r))=\sum_{j=0}^{r-1}L_{n_j}(P_0),\qquad J\ge rd_0.
\]
Here \(H(P_0(T^r))=H_0\), by the unit-circle integral. The row estimate above bounds this sum by \(O_{P_0}(r[1+\ln(1+J/r)])\). With \(J=\lceil q/H_0\rceil\) this is less than \(q\) for \(r\le\eta q\) and sufficiently small fixed \(\eta>0\), also ensuring \(rd_0\le q\). Now apply (3). In the reducible case the finite radical description writes every \(G\) as \(P_\xi(T^g)\), irreducibly, with \(g\le r\) and \(P_\xi\) from a fixed finite list depending only on \(P_0\). Their log measures are positive and at most \(H_0\). Take the least of their finitely many admissible constants. [Finite description of all the irreducible radical factors](where-radicals-of-one-unit-first-hit-the-prescribed-half.md#the-transition-at-every-irreducible-factor)

The width in these results still depends on \(H\). The determinant and the Abel sum isolate the obstruction at a given prime. A uniform positive lower bound on \(H\) for nontorsion units remains open.
