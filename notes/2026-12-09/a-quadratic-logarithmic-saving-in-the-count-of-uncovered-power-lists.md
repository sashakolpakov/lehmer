# A quadratic logarithmic saving in the count of uncovered power lists

Let \(Q=\ln p\) at an odd prime, \(C\ge10,\ w\ge4,\ J=\lceil CQ\rceil\), and \(K\ge6e^w\sqrt{\ln(2J)}\). For the ordinary binary subset sums \(S_J(y)\) on the first \(J\) powers, count all nonzero marks \(y\) with \(\varphi(\operatorname{ord}_p y)>Q/w\) and \(K S_J(y)\ne\mathbb F_p\). Their number \(Z\) satisfies, with an absolute constant,
\[
       \ln(1+Z)\ll 1+\frac{Q}{C[w+\ln^2(Cw)]}.                         \tag{1}
\]
The bound holds at every sufficiently large prime and the parameters may vary. At the natural cap with \(w=4\) it gives an exponent \(O(1/(C\ln^2 C))\) of \(p\). It applies in particular to marks missing the prescribed half. The [previous all-prime estimate](what-one-uncovered-residue-costs-in-degree-and-binary-collision-entropy.md) has \((\ln(Cw))^{3/2}/\sqrt{\ln\ln(Cw)}\) in place of the squared logarithm. Here the counted algebraic label can have smaller degree than the marked factor.

Write \(D\) for the monic stationary polynomial from that inverse and \(b=\deg D\). For its \(b\)-row power-coordinate matrix of width \(N\), write \(G_N\) for the Gram matrix of the rows and \(V_N=\sqrt{\det G_N}\). We use only
\[
 b\le Q/w,\qquad N\ge J-2Q/w-1,\qquad \ln V_N\le Q,\qquad
 H_D=\ln M(D)\le 2/C .
\]
The monic polynomial \(D\) has unit constant term, can have repeated factors, and has a marked nontorsion irreducible factor \(P\). Put \(L=\ln(Cw)\). The previous estimate suffices if \(L\) is bounded or \(w\ge L^2\), so assume \(L\) is large and \(w<L^2\). For every irreducible factor of degree \(d\) of \(D\),
\[
                             dL\ll Q.                                    \tag{2}
\]
Indeed the entropy comparison with \(G_N\) in the previous estimate bounds its fair collision entropy by \(Q+O(b)\) regardless of which factor is marked. Each of the \(\lfloor N/d\rfloor\) disjoint length-\(d\) blocks is a rational basis. On the dual of its additive order the pushforward of Haar measure to the \(d\) basis characters is Haar on the \(d\)-torus. Hölder over the blocks bounds the collision probability by \(\big(4^{-v}\binom{2v}{v}\big)^d\), \(v=\lfloor N/d\rfloor\). Since \(N/d\gg Cw\), this gives (2).

## Which factor to count

Call two irreducible factors equivalent when a dyadic power of one root is conjugate over \(\mathbb Q\) to a dyadic power of the other. This is an equivalence relation by further powering and extending conjugacies. In the class of \(P\) choose a root \(\gamma\) of least absolute logarithmic Weil height \(h_*>0\). Write \(d=\deg\gamma\), and let \(g\) be the total degree of this class in \(D\), including all multiplicities. Then \(g h_*\le H_D\). The nested fields \(\mathbb Q(\gamma^{2^a})\) eventually stabilize to a field \(F\). Let \(m=[\mathbb Q(\gamma):F]\), a power of two, and \(\nu=N_{\mathbb Q(\gamma)/F}\gamma\). Thus
\[
 \deg\nu\le d/m,\qquad h(\nu)=m h_*,\qquad \ln M(\nu)\le d h_* .
\]
Indeed \(\nu=\xi\gamma^m\) for a dyadic root of unity \(\xi\). Every relative conjugate used in the norm has the same stabilized power and its ratio to \(\gamma\) lies in a two-root compositum of degree at most \(d^2\). The orders of these individual dyadic roots are at most \(2d^2\), so their product has the same bound. We shall prove
\[
               (\deg\nu)\ln M(\nu)\ll Q H_D/L^2 .                       \tag{3}
\]
If \(m\ge L^2\), the displayed bounds, \(d\le Q/w\) and \(d h_*\le H_D\) already prove (3).

## Divisibility in the integral power coordinates

Now \(m<L^2\). Put \(s=k=\lfloor L/(5\ln 2)\rfloor\), \(u_i=m2^{s+i}\) for \(0\le i<k\), and \(B=2kb\). Work in the power basis of \(\mathcal O=\mathbb Z[T]/D\), writing \(A\) for the image of \(T\). From \(m\) input polynomials \(W_r(Z)\) of degree below \(B\), form the stacked integer matrix \(H\) whose \(i\)-th block is
\[
               H_i(W)=\sum_{r=0}^{m-1}A^r W_r(A^{u_i})\ \in\mathcal O .
\]
Its columns in each block come from distinct physical sites since \(u_i\ge m\). They lie below \(N\) since \(2kb\,m\,2^{s+k}\le N\) for large \(L\). Thus \(H_iH_i^{\mathsf T}\le G_N\). Block Hadamard and \(G_N\ge I\) give
\[
              \tfrac12\ln\det(I+HH^{\mathsf T})
                   \le k\big(\ln V_N+\tfrac12 b\ln2\big).                \tag{4}
\]

Factor \(D=D_1D_2\), taking in \(D_1\) the entire chosen class with its multiplicities. Over \(\mathbb Q\) these factors give a direct product even when they are not squarefree. On \(\mathbb Q[T]/D_1\) let \(B_i(Z)\) be the characteristic polynomial of multiplication by \(A^{u_i}\). All are monic of degree \(g\), with integral coefficients, and \(B_i\equiv B_0\bmod 2^{s+1}\). Indeed consecutive dyadic powers agree at the characteristic-polynomial level modulo \(2^{a+1}\) between exponents \(2^a\) and \(2^{a+1}\). This follows by taking exterior powers of the integral multiplication matrix for \(A^m\) and partitioning the terms in the trace of a matrix power into cyclic rotations. It holds with multiplicities. [Integral coefficient congruence and its two-power determinant case](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#congruences-between-powers-and-their-binary-zonotopes)

In the full module \(\mathbb Z[Z]^m\) let \(U\) be the kernel of the stack reduced modulo \(D_2\), and \(U_t\) its intersection with inputs of degrees below \(t\). These are primitive integral subgroups. Multiplication by \(Z\) preserves \(U\), since in block \(i\) it multiplies the output by \(A^{u_i}\). Write \(R_2\) for the rational rank of this outside stack. Its rank is already attained at every width \(t\ge kb\). Reduction in each input polynomial modulo the product of all outside characteristic polynomials preserves every outside output.

At width \(B\) the full rank \(R\) is at least \(R_2+kd\). In fact project the chosen class further to \(\mathbb Q(\gamma)\) in each block. The minimal polynomials of \(\gamma^{u_i}\) are pairwise coprime, by their distinct positive heights. Their product has no factor in common with any outside characteristic polynomial, by the definition of the class. The total degree of these minimal polynomials and the product of the outside characteristic polynomials is at most \(kb\). The rational Chinese remainder theorem lets each \(W_r\) assign arbitrary values at the chosen powers while giving zero outside. For each \(i\) the first \(m\) powers of \(\gamma\) span \(\mathbb Q(\gamma)\) over \(\mathbb Q(\gamma^{u_i})\), since that relative degree is at most \(m\). This gives the asserted additional \(kd\) dimensions.

Consider the nested subgroups \(U^{(j)}=B_0^j U_{B-jg}\), for \(0\le j\le k\), inside the full integral inputs of width \(B\). Each is primitive. If a nonzero integer multiple of an input lies in \(B_0^j U_{B-jg}\), monic division in every lane first gives an integral quotient, and the primitivity of \(U\) then puts that quotient in \(U_{B-jg}\). The codimension of \(U^{(j)}\) in the full inputs is exactly \(R_2+jmg\), because \(B-jg\ge kb\). Moreover every entry of \(H\) on \(U^{(j)}\) is divisible by \(2^{sj}\). For an input of \(U\) its outside output is zero, and its full \(i\)-th output is killed by \(B_i(A^{u_i})\) by Cayley–Hamilton on the chosen component. This is an integral identity since \(\mathcal O\) is torsion-free. Writing \(B_0-B_i=2^s C_i\), multiplication by \(B_0(A^{u_i})^j\) on that output consequently contributes \(2^{sj}\).

Take a unimodular input basis adapted to these nested primitive subgroups. Every nonzero maximal-rank minor must use at least \((kd-jmg)_+\) columns of \(U^{(j)}\), since otherwise the number of its columns is less than \(R\). Counting one factor \(2^s\) per level, each such minor is a multiple of
\[
                    2^{\,s\sum_{j=1}^k(kd-jmg)_+}.
\]
The divisibility of all maximal minors is invariant under the input basis change, by Cauchy–Binet applied also to its integral inverse. At least one original minor is nonzero. Bounding that minor with (4) and using \(\sum_{j=1}^k(kd-jmg)_+\ge (kd)^2/(2mg)-kd\) yields
\[
               \frac{skd^2}{mg}\ll Q+b+sd\ll Q,
\]
by (2). This includes classes so large that the individual positive parts all vanish. Multiplying by \(g h_*\le H_D\) proves (3).

## Recovering the actual prime marks

Every marked root \(\alpha\) in the chosen class, after choosing a conjugate of \(\gamma\), has the form \(\alpha=\zeta\gamma^{2^j}\), \(j\ge0\). Indeed dyadic powers agree and \(h(\alpha)\ge h_*\). The dyadic order of \(\zeta\) is at most \(2b^2\) by the two-field degree bound. Dobrowolski gives \(h_*\gg 1/[b\ln^3(3b)]\) and \(h(\alpha)\le H_D\), so \(2^j=O(b\ln^3(3b))\). Given the minimal polynomial of \(\nu\), adjoining a root, choosing \(m,\xi\), taking an \(m\)-th root of \(\nu/\xi\), and finally choosing \(j,\zeta\) produces all possible marked roots, with only \(Q^{O(1)}\) choices including the reduction roots. In particular the eventual field-stabilization time needs no arithmetic upper bound.

We have \(0<\ln M(\nu)\le H_D\le2/C\). The [Dubickas–Konyagin bound](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4) counts the candidate polynomials of each degree \(v\le b\) with log measure at most \(h\le2/C\) by \(\exp[O(vh+\sqrt v)]\). At an occupied degree \(v\) the additive \(\sqrt v\) is \(O(v\ln M(\nu))\) by Dobrowolski and bounded-degree finiteness. Combining (3) with this count, and summing the polynomial overhead, gives (1). In the new range \(w<L^2\) this overhead is negligible. Nonemptiness implies \(C\ll \ln^3(3Q)\) by applying Dobrowolski to a marked factor; then \(L=\ln(Cw)\le\ln C+2\ln L\) implies \(L\ll 1+\ln\ln(3Q)\). Thus \(Q/(CL^2)\gg\ln Q\) uniformly there.
