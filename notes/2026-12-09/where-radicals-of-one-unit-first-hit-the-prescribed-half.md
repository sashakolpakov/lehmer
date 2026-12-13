# Where radicals of one unit first hit the prescribed half

Fix a nontorsion algebraic unit \(\beta\) with monic minimal polynomial \(P\), degree \(d\), log Mahler measure \(H\), and \(u\) conjugates on the unit circle, counting both members of a complex conjugate pair. Fix \(0<C<1/H\). Put \(Q=\ln X\), take primes \(X<p<2X\), and let \(J=\lceil C\ln p\rceil\). Take one integer cap \(K\to\infty\) per dyad with \(\ln K=Q^{o(1)}\). The cap from the single-residue criterion, of order \(\sqrt{\ln Q}\), is included. Write \(S_J(y)\) for the distinct sums of subsets of the first \(J\) successive powers of \(y\) starting with one.

Fix \(A\ge1\) and \(B>0\). There is a constant \(b=b(P,C,A,B)>0\) such that, outside an \(O_{P,C,A,B}(Q^{-B})\) proportion of the dyadic primes, the following statements hold simultaneously. Put
\[
    R_- = \frac{(1-CH)Q}{d\ln K+u\ln\ln K+b},
    \qquad R_+ = \frac{(1-CH)Q}{d\ln K+u\ln\ln K-b}.                 \tag{1}
\]
For every root \(y\) of \(P(T^r)\) in the field,
\[
 \begin{array}{ll}
  1\le r\le R_- &\Longrightarrow\quad 2^{-1}\notin K S_J(y),\\[2pt]
  R_+\le r\le Q^A,\ P(T^r)\text{ irreducible over }\mathbb Q
    &\Longrightarrow\quad K S_J(y)=\mathbb F_p.
 \end{array}                                                         \tag{2}
\]
The first line also holds simultaneously for any fixed finite set of nonintegral rational targets. The coordinate on which the transition occurs is the radical exponent. The transition window has length \(O_{P,C,A,B}(Q/(\ln K)^2)\), and the term \(u\ln\ln K\) in its denominator accounts for the conjugates on the unit circle. The proof of the upper estimate uses finite-group addition and multiplication on the original powers and gives nonnegative digits at the prescribed width.

## Native values and the primes below the transition

At a fixed seed, words of length \(t\ge d\) with digits \(0,\ldots,k\) have, for \(k\) sufficiently large depending on \(P\), between \(c_P k^d e^{tH}(1+t)^u\) and \(C_P k^d e^{tH}(1+t)^u\) distinct native values. The upper bound with an enlarged constant applies also at shorter lengths. The powers in each block of \(d\) consecutive positions span a product box in the embedding lattice. Adding these boxes gives coordinate radii comparable to \(\sum_{i<t}|\sigma\beta|^i\). Rounding the polynomial cofactor costs a bounded amount per digit for this fixed seed. These facts give the stated two-sided count. [Fixed-seed digit and volume bounds](which-orders-of-additive-relations-see-the-rank-of-a-growing-radical.md#counting-distinct-relations-and-forcing-full-real-rank-loss)

Write a digit word as \(U(T)=\sum_{a<r}T^a U_a(T^r)\). To test its modular value at any mark with \(P(y^r)=0\), retain just one representative word for each distinct tuple \((U_a(\beta))_{a<r}\). Each lane has length at most \(1+J/r\), and the lengths sum to \(J\). Thus, using the largest dyadic width, the logarithm of the number of tuples is at most
\[
          CHQ+dr\ln K+ur\ln(2+J_{\max}/r)+O_P(r)+O_{P,C}(1),
              \qquad J_{\max}=\lceil C\ln(2X)\rceil .                \tag{3}
\]
The bound increases with \(r\) after choosing a positive constant in its error. At \(r=R_-\), \(\ln(2+J_{\max}/r)=\ln\ln K+O_{P,C}(1)\), so choosing \(b\) large bounds (3) by \(Q-cR_-\) throughout the first range. At each tuple, \(\operatorname{Res}(P(T^r),2U(T)-1)\) is a nonzero integer since no algebraic integer equals \(1/2\). Its log absolute value is at most \(dr\ln(1+2KJ_{\max})+J_{\max}H\). Hence for the tuple only polynomially many dyadic primes can have a hit, and there are only polynomially many exponents to check. As \(R_-=Q^{1-o(1)}\), the resulting exceptional proportion is \(O_M(Q^{-M})\) for every fixed \(M\). Replacing \(2U-1\) by the numerator-cleared equation handles every stated rational target. [Single-target resultant count](the-time-for-repeated-binary-subset-sums-to-cover-the-prime-cycle.md#how-many-multipliers-can-miss-the-same-prescribed-residue)

## A short positive multiplier completes the cover

Set \(l=\lfloor\sqrt Q\rfloor\), \(J_0=\lfloor CQ\rfloor-l\), and fix a positive integer \(s\), to be chosen in terms of \(A,B\). Set \(k=\lfloor K/(2+2s)\rfloor\). For \(R_+\le r\le Q^A\) with \(P(T^r)\) irreducible, choose \(\gamma^r=\beta\). The first \(r\) powers of \(\gamma\) are independent over \(\mathbb Q(\beta)\). Let \(\mathcal A_r\) be the distinct native values at \(\gamma\) of the \(J_0\)-site words with cap \(k\). For all sufficiently large \(X\),
\[
                            |\mathcal A_r|\ge e^Q .                    \tag{4}
\]
Indeed for \(R_+\le r\le 2Q/(d\ln K)\), every lane has length comparable to \(\ln K\), so the lower fixed-seed count and independence give
\[
 \ln |\mathcal A_r|\ge CHQ-O_{P,C}(l+1)
                    +r[d\ln K+u\ln\ln K-O_{P,C,s}(1)] .
\]
Here \(l=o(R_+)\). Increase \(b\) in (1) to absorb this loss and the constants. For the remaining exponents, the first \(\min(dr,J_0)\) powers form an independent set over \(\mathbb Q\). Thus \(\ln |\mathcal A_r|\ge\min(dr,J_0)\ln(k+1)>Q\) eventually. The largest and smallest dyadic widths used in the two comparisons differ by only a bounded number of positions before the reserved \(l\) sites.

Choose a uniform element of \(\mathcal A_r\) using one representative word per value. At a residue root \(y\), denote its field distribution by \(\mu_y\). For fixed distinct representatives their difference has nonzero resultant with \(P(T^r)\), with log absolute value at most \(dr\ln(2+2kJ_0)+J_0H\). At any prime each distinct common residue root accounts for its own factor of \(p\) in the resultant, by the distinct evaluation ideals in \(\mathbb Z[T]/P(T^r)\). Averaging the ordered representative pairs and summing the primes gives
\[
  \sum_{X<p<2X}\ \sum_{P(y^r)=0}
          (\|\mu_y\|_2^2-|\mathcal A_r|^{-1})
       \ll \frac{dr\ln(2+2kJ_0)+J_0H}{Q}.
\]
All terms are nonnegative. Since \(p<2X\), the dyadic prime count is comparable to \(X/Q\) and \(\ln K=Q^{o(1)}\), summing \(r\le Q^A\) shows that outside an \(O(Q^{-B})\) proportion, simultaneously at all these roots,
\[
                         p\|\mu_y\|_2^2 \le 3+Q^D                     \tag{5}
\]
for any fixed \(D>2A+B+2\). The diagonal term here uses (4).

Consider the field values of all polynomials \(E(T)\) with exactly \(s\) unit coefficients on the first \(l\) positions and zero elsewhere. At all the tested roots these values are nonzero and pairwise distinct outside polynomially many further primes. Indeed \(l<dR_+\), so each difference between distinct such polynomials, also allowing zero, has degree below that of the irreducible \(P(T^r)\). Its nonzero resultant has log absolute value \(O_{P,s}(dr+l)\). The number of differences and exponents is polynomial in \(Q\) for fixed \(s,A\). Denote this set of nonzero field multipliers by \(\mathcal E_y\). Its size is \(\binom ls\gg_s Q^{s/2}\).

For the Fourier transform \(\widehat\mu_y(\xi)=\sum_t\mu_y(t)e^{2\pi i t\xi/p}\), Parseval gives \(\sum_\xi |\widehat\mu_y(\xi)|^2=p\|\mu_y\|_2^2\). For each nonzero \(\xi\), the points \(e\xi\), \(e\in\mathcal E_y\), are distinct. Hence
\[
 \frac1{|\mathcal E_y|}\sum_{e\in\mathcal E_y}
       \sum_{\xi\ne0}|\widehat\mu_y(\xi)|^2|\widehat\mu_y(e\xi)|^2
       \le\frac{(p\|\mu_y\|_2^2)^2}{|\mathcal E_y|}<1
\]
eventually on choosing \(s>4D\). Some \(e=E(y)\) satisfies the strict inequality individually. Fourier inversion then gives positive mass at every field point to the sum of two independent samples from \(\mu_y\) and two further independent samples multiplied by \(e\). Each such sum evaluates a polynomial \(U_1+U_2+E(U_3+U_4)\). Its coefficients lie in \([0,(2+2s)k]\subseteq[0,K]\), and it uses at most \(J_0+l\le J\) sites. This proves the positive-digit coverage in (2). The choice of \(D,s\) precedes the choice of the fixed constant \(b\).

The formula applies at the degree-ten Lehmer unit with \(d=10\), \(u=8\) and every positive radical exponent, since its compositions are irreducible. For arbitrary sources the proof controls all exponents in the second range satisfying the displayed irreducibility condition. The constants in the local volume comparisons depend on the seed. Thus (2) bounds the missed targets arising from each fixed seed and leaves the uniform bound over varying seeds open. [Admissibility of all radicals for the degree-ten unit](the-mean-number-of-full-width-multipliers-from-one-algebraic-unit.md)

## The transition at every irreducible factor

For each rational irreducible factor \(G\) of \(P(T^r)\), put
\[
        \kappa_G=\frac{dr}{\deg G},\qquad L_K=d\ln K+u\ln\ln K.
\]
There is a constant \(b_1=b_1(P,C,A,B)\) such that outside an \(O_{P,C,A,B}(Q^{-B})\) proportion of dyadic primes the following holds simultaneously for every \(r\le Q^A\), every such \(G\), and every field root \(y\) of \(G\):
\[
\begin{aligned}
 r\le\frac{(\kappa_G-CH)Q}{L_K+b_1}
    &\quad\Longrightarrow\quad 2^{-1}\notin K S_J(y),\\
 r\ge\frac{(\kappa_G-CH)Q}{L_K-b_1}
    &\quad\Longrightarrow\quad K S_J(y)=\mathbb F_p .
\end{aligned}                                                        \tag{6}
\]
The lower implication holds for any prescribed finite list of nonintegral rational targets. The possible \(\kappa_G\) belong to a finite set depending only on \(P\). For all sufficiently large \(X\), each root \(y\) of \(P(T^r)\) belongs to exactly one reduced factor in (6). Indeed \(p>r\), \(P(0)=\pm1\) and \(p\nmid\operatorname{disc}P\), so the derivative \(rT^{r-1}P'(T^r)\) is nonzero at every such root.

To prove (6), conjugate a root \(\gamma\) of \(G\) so that \(\gamma^r=\beta\). Put \(K_0=\mathbb Q(\beta)\), \(F=K_0(\zeta_r)\), and \(g=[F(\gamma):F]\). The extension is Galois and \(\sigma\mapsto\sigma(\gamma)/\gamma\) identifies its group with \(\mu_g\subseteq\mu_r\). Hence \(g\mid r\) and \(\eta=\gamma^g\) lies in \(F\). The uniform rank-one Kummer degree bound for the nontorsion element \(\beta\) gives \(g\gg_\beta r\). In particular \(t=r/g\) is bounded and \(\eta^t=\beta\). This gives finitely many possible \(\eta\) over all exponents. [Perucca and Sgobba, Kummer theory for number fields and the reductions of algebraic numbers](https://orbilu.uni.lu/handle/10993/35969)

Since \(\mathbb Q(\eta)\subseteq F\), the degree of \(\gamma\) over \(\mathbb Q(\eta)\) is at least \(g\), and \(T^g-\eta\) gives equality. If \(P_\eta\) is the monic minimal polynomial of \(\eta\), this proves \(G(T)=P_\eta(T^g)\), with the latter composition irreducible. Write \(f=[\mathbb Q(\eta):K_0]\le t\). Every embedding of \(K_0\) has \(f\) extensions to \(\mathbb Q(\eta)\), and the modulus of \(\eta\) at each extension is the \(t\)-th root of the corresponding modulus of \(\beta\). Thus the seed \(\eta\) has degree \(fd\), unit-circle count \(fu\), and log Mahler measure \(fH/t\). In particular \(C<1/H\) is in the required range for every seed. Apply (2) at exponent \(g=r/t\) to each of these finitely many seeds and take their common exceptional set. Multiplication by \(t\) gives (6) because \(\deg G=gfd\) and \(\kappa_G=t/f\). All constants may be taken uniformly over this list.

The factor dependence already occurs for \(\beta=\varphi^2\), with \(\varphi=(1+\sqrt5)/2\). For \(r=2g\), take \(g\) a power of two. The norm of \(\varphi\) is \(-1\), so it is a nonsquare in its real quadratic field. After each square-root step the positive root has negative norm to the preceding real field, so it too is a nonsquare there. Induction gives \([\mathbb Q(\varphi^{1/g}):\mathbb Q(\varphi)]=g\). Its degree-\(2g\) factor of \(P(T^{2g})\) has \(\kappa_G=2\), shifting the numerator in (6) from \(1-CH\) to \(2-CH\).
