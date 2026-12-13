# Sieving the prime norm of a difference at the critical radical width

Fix a nontorsion algebraic unit \(\beta\) with minimal polynomial \(P\), degree \(d\), and \(H=\ln M(P)>0\). Write \(Q=\ln X\), and sample primes uniformly on \(X<p<2X\). For fixed \(A\ge1,B>0\), an integer \(K\ge K_0(P,A,B)\), and \(J_p=\lceil(\ln p)/H\rceil\), one has
\[
 \Pr_p\{\exists\,r\le Q^A,\ P(T^r)\ \text{irreducible},\
     \exists\,y\in\mathbb F_p:\ P(y^r)=0,\ K S_{J_p}(y)\ne\mathbb F_p\}
      \ll_{P,A,B} e^{-c_P K^3}+Q^{-B}.                                \tag{1}
\]
Here \(S_j(y)\) is the support of ordinary binary words on the first \(j\) powers. Thus any rate of divergence \(K\to\infty\) suffices to cover the entire field, simultaneously at these roots, on a proportion tending to one. Large fixed \(K\) gives the displayed quantitative lower bound on the proportion. The result includes units with no conjugate on the unit circle. There is no multiplicative order restriction.

## The small-exponent bound at every prime

Let \(t=\lfloor J_p/r\rfloor\ge d\), choose \(\gamma^r=\beta\), and write \(S_z(t)=\sum_{i<t}|z|^i\) for each conjugate \(z\) of \(\beta\). In one lane the width-\(t\) box of real digits \([0,k]\) contains in real embedding coordinates a translate of the product of intervals and disks of radii \(c_P k S_z(t)\). Indeed \(d\) consecutive powers give an invertible real coordinate map, and the product boxes from disjoint \(d\)-blocks add. Every point of the power order in a slightly smaller translated box is represented by integer digits \(0,\ldots,k\), for \(k\ge C_P\). To see this, shrink the real digit box on each side by \(\|P\|_1/2\) and round the cofactor of \(P\) in the difference between a real representative and any integral representative. The resulting integral polynomial still has degree below \(t\). [Fixed-seed box and cofactor rounding](which-orders-of-additive-relations-see-the-rank-of-a-growing-radical.md#counting-distinct-relations-and-forcing-full-real-rank-loss)

Scale each of the \(r\) copies of the seed embedding space by \(S_z(t)^{-1}\) in each coordinate, using real and imaginary parts at complex places. The reduction kernel \(\Lambda\) in these coordinates has determinant \(p\,(c'_P/\prod_z S_z(t))^r\), where conjugate complex embeddings occur separately in the product. This follows from the direct integral basis \(\gamma^i\beta^j\), \(0\le i<r,\,0\le j<d\). For \(0\le h<dr\), multiplication by \(\gamma^h\) permutes lanes and multiplies each by \(\beta^e\) with \(0\le e\le d\). It preserves the kernel by inclusion and has norm \(\le C_P\) in the scaled Euclidean structure. Its adjoint therefore preserves \(\Lambda^*\) by inclusion. The orbit of any nonzero rational vector by these \(dr\) adjoints spans the full space because \(P(T^r)\) is irreducible. The minimum normalized sublattice determinant of \(\Lambda^*\) is at least \(C_P^{-1}(\det\Lambda^*)^{1/(dr)}\). Indeed, if \(\Gamma\) realizes that minimum \(\lambda\), append its shifted copies successively. A step adding \(j\) dimensions has projected exterior volume at most \((C_P\lambda)^j\) on basis extensions of the primitive overlap kernel. The kernel determinant is at least \(\lambda^{\operatorname{rank}\Gamma-j}\); this gives the claimed exterior bound on its orthogonal quotient before applying the shift. Multiplying the bounds produces a full rank dual sublattice of determinant \(\le(C_P\lambda)^{dr}\). [Flag determinant proof](covering-the-prime-cycle-from-a-short-rational-quotient-of-power-sums.md#the-leading-time-at-an-irreducible-rational-radical)

The cube covering theorem for weakly stable duals gives a representative of every coset in any translated cube of half-side \(C_P(\det\Lambda)^{1/(dr)}\sqrt{\ln(2r)}\). Since \(\prod_z S_z(t)\gg_P e^{tH}\) and \(0\le J_p-rt<r\), the determinant root is bounded by a fixed constant. Thus the original digit cap \(K\ge C_P\sqrt{\ln(2r)}\) suffices. In particular for a sufficiently small \(\epsilon_P>0\), all \(r\le\exp(\epsilon_P K^2)\) with \(t\ge d\) are covered. Neutral conjugates give the additional gain \((1+t)^{u/d}\) on the digit side if there are \(u\) of them. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/html/2610.29238v2#S1.Thm2)

## A balanced sample from the actual positive words

For the intermediate range take \(2\le r\le Q^\delta\), with \(\delta>0\) a sufficiently small constant depending only on \(P\), fixed below. Reserve \(l=\lfloor r/2\rfloor\) positions and put \(t=\lfloor(\lfloor Q/H\rfloor-l)/r\rfloor\). Let \(D=dr\) and \(W=\lceil(2X)^{1/D}\rceil\). There is a fixed digit cap \(k_0=k_0(P)\) such that the positive \(rt\)-site words contain representatives for a translate of
\[
     e_t\left\{\sum_{i<r,\,j<d} c_{ij}\gamma^i\beta^j:
                      0\le c_{ij}<W,\ c_{ij}\in\mathbb Z\right\},
                \qquad e_t\in\mathbb Z[\beta]^\times .                  \tag{2}
\]
Indeed Dirichlet's unit theorem makes the log-embedding vectors of the power-order units a lattice of full rank in the weighted sum-zero hyperplane. The units of the power order have finite index in the maximal-order units, by reducing modulo a conductor multiple. Thus one can choose \(e_t\) with \(|\sigma e_t|\asymp_P S_{\sigma\beta}(t)/(\prod_zS_z(t))^{1/d}\) at every embedding. Since \(tH\ge Q/r-O_P(1)\), we have \(W\ll_P(\prod_zS_z(t))^{1/d}\). After division by \(e_t\), each lane box from the preceding section therefore contains a translated power-basis integer cube of side \(W\) for fixed sufficiently large \(k_0\). The translation can be chosen in the order by rounding its center in the fixed power basis, at bounded coordinate cost. Multiplying back and summing the independently chosen lanes proves (2).

At each field root let \(\mu_y\) be the reduction of the uniform distribution on one such positive representative for each of the \(W^D\) tuples. For a constant \(C_2=C_2(P)\),
\[
   \mathbb E_p \sum_{P(y^r)=0}
           p\,\bigl(\|\mu_y\|_2^2-W^{-D}\bigr)\ll_P (2r)^{C_2}.
                                                                          \tag{3}
\]
The diagonal term at any individual root is at most \(1\) after multiplication by \(p\). The estimate for the excess holds uniformly over this range. It replaces the factor of order \(\ln X\) obtained by counting possible prime divisors of each nonzero norm without sieving.

To prove (3) freeze one tuple and subtract an independent uniform tuple. Remove the common unit and use the unscaled power-basis coefficients of the difference, denoting its value by \(Z\). For \(Z\ne0\),
\[
   |N_{\mathbb Q(\gamma)/\mathbb Q}Z|\le (C_Pr W)^D
                     \le X\exp(C_P r\ln(2r))< X^2
\]
for large \(X\). Each embedding sees the sum of \(dr\) bounded-coefficient terms, since \(|\sigma\gamma|^r=|\sigma\beta|\) and \(\beta\) is fixed. If a dyadic prime root divides the difference, there is at most one such pair \((p,y)\). Each distinct common root contributes a factor of \(p\) by the cokernel of multiplication by \(Z\) on the monic power order, reduced modulo \(p\). Fix \(Y=\exp((C_3r)^{C_3})\) with \(C_3\) sufficiently large depending on \(P\). A difference with such a dyadic root consequently has **no** rational prime divisor of its norm in \((Y,z]\) for \(Y<z<X\). We will only forbid the subset of these divisibilities witnessed by a root in the corresponding prime field.

## An upper sieve for the norm

For a prime \(v>Y\), write \(t_v\) for the number of roots of \(P(T^r)\) over \(\mathbb F_v\). Call the residue tuple forbidden when its difference vanishes at some such root. Its density under the uniform residue distribution is
\[
                 g(v)=1-(1-1/v)^{t_v}.
\]
The \(D\) coordinates of (2) correspond to the consecutive monomials of degrees below \(D\), so evaluation at the \(t_v\) distinct roots is surjective onto \(\mathbb F_v^{t_v}\). At squarefree products \(q\) the local densities multiply. For the actual independent uniform intervals after freezing the other tuple, the probability of satisfying the forbidden conditions at every \(v\mid q\) differs from \(g(q)\) by \(O(Dq\,g(q)/W)\) when \(Dq/W\le1/2\). In each coordinate every class modulo \(q\) has probability \(q^{-1}(1+O(q/W))\), uniformly in the translation.

Uniformly for \(z\ge Y\),
\[
       \sum_{Y<v\le z}g(v)=\ln(\ln z/\ln Y)+O_P(1),\qquad
       \sum_{Y<v\le z}g(v)\ln v\ll_P\ln z.                             \tag{4}
\]
Here irreducibility is used again. The splitting field of \(P(T^r)\) is contained in the normal closure of the seed field enlarged by \(\mu_r\) and \(r\)-th roots of its \(d\) conjugates. This is Galois of degree \(O_P(r^{d+1})\). All ramification divides \(r\Delta_P\) for fixed \(\Delta_P\), since the conjugates are units. The standard normal-extension different bound gives log discriminant \(\ll_P r^{d+1}\ln(2r)\). Every quadratic subfield has conductor \(\ll_P r\). For \(x\ge Y\), by increasing \(C_3\), effective normal Chebotarev therefore gives each conjugacy class its Haar fraction times \(\operatorname{Li}(x)(1+O_P((\ln x)^{-2}))\). A possible exceptional zero either stays at distance \(\gg 1/\ln|\operatorname{disc}|\) from one or comes from one of those quadratic subfields, where the effective lower bound for that distance is \(\gg1/(\sqrt f\ln^2(2f))\) at conductor \(f\). These estimates apply at every \(x\ge Y\), allowing partial summation with an integrable relative error. Transitivity gives mean fixed-root count one. Thus \(\sum_{v\le x}t_v=\operatorname{Li}(x)(1+O_P((\ln x)^{-2}))\) there, with the finitely many ramified terms absorbed. Since \(g(v)=t_v/v+O(D^2/v^2)\), partial summation proves (4). [Uniform normal-field estimate and quadratic descent](the-exact-prime-proportion-for-a-short-binary-collision-test.md#a-wider-range-from-the-probability-of-fixing-no-qualifying-root) · [Thorner and Zaman, Corollary 1.3](https://arxiv.org/pdf/1803.02823)

Here are the sieve weights and their error terms. Set \(Z_0=W^{1/10}\) and \(z=Z_0^\tau\) with a sufficiently small fixed \(\tau=\tau(P)>0\). Choose \(\delta\) so small that \(\ln W\gg Q^{1-\delta}\) up to a fixed seed constant and \(\ln Y=o(\ln W)\) uniformly for \(r\le Q^\delta\). Thus \(Y<z<X\) eventually. Use the squarefree integers composed only of \(Y<v\le z\) with \(g(v)>0\), put \(h(v)=g(v)/(1-g(v))\) multiplicatively, and let \(G_0=\sum_{q\le Z_0}h(q)\) over these integers, including one. There are real weights \(\lambda_q\), supported here, with \(\lambda_1=1,\ |\lambda_q|\le1\) and \(\sum_{i,j}\lambda_i\lambda_j g([i,j])=1/G_0\). Indeed the quadratic form is \(\sum_l h(l)^{-1}(\sum_{l\mid i}\lambda_i g(i))^2\); set its inner sum to \(\mu(l)h(l)/G_0\) and invert. This gives
\[
 |\lambda_q|=\frac{\prod_{v\mid q}(1+h(v))}{G_0}
                  \sum_{\substack{e\le Z_0/q\\(e,q)=1}}h(e)\le1,
\]
as every term counted in the numerator occurs at its own integer in \(G_0\). On avoiding all forbidden primes the sum of the indicated weights over the jointly satisfied divisibilities equals one. Majorize the avoidance indicator by its square. The preceding joint probability error, summed over at most \(Z_0^2\) pairs with lcm \(\le Z_0^2\), gives an avoidance probability at most \(1/G_0+O(D Z_0^4/W)\).

The full product \(\prod_{Y<v\le z}(1+h(v))\gg_P\ln z/\ln Y\) by (4). Under its normalized weights each prime is included independently with probability \(g(v)\); the expected logarithm of the random squarefree product is \(\ll_P\ln z\). By the choice of \(\tau\), at least half the product weight has integer value \(\le Z_0\). Hence
\[
       \Pr\{\text{avoidance}\}\ll_P
         \frac{\ln Y}{\ln W}+D W^{-3/5}\ll_P\frac{(2r)^{C_2}}{Q}.
\]
This bound is uniform in the frozen tuple. Summing the nonzero difference trials over all dyadic prime-root pairs counts each at most once by the norm observation. Averaging the frozen tuple, multiplying by \(p\le2X\) and dividing by the number \(\asymp X/Q\) of dyadic primes proves (3).

## Completing the coverage

First suppose \(\exp(\epsilon_P K^2)<r\le Q^\delta\). This interval can only be nonempty when \(K\ll_P\sqrt{\ln Q}\). Set \(s=\lfloor K/(4k_0)\rfloor\). At all the tested roots the \(\binom{l}{s}\) different positive polynomials with exactly \(s\) occupied positions in the first \(l=\lfloor r/2\rfloor\) sites give distinct nonzero values outside a set of prime proportion \(\exp(-Q+o(Q))\). Indeed every difference with another such polynomial or zero is nonzero of degree below \(dr\), and its resultant with the irreducible \(P(T^r)\) has polynomially bounded logarithm in \(Q\). Over every intermediate exponent there are altogether \(\exp(O_P((\ln Q)^{3/2}))\) polynomials and pairs. For \(K_0\) sufficiently large, \(s\le l\) and \(\binom ls\ge r^{s/2}\).

For any probability law \(\mu\) on the field write its unnormalized characteristic function as \(\widehat\mu\). Averaging over these nonzero dilations \(e\), with \(M_l\) of them, gives a choice for which
\[
 \sum_{\xi\ne0}|\widehat\mu(\xi)|^2|\widehat\mu(e\xi)|^2
                  \le(p\|\mu\|_2^2)^2/M_l .
\]
For each fixed \(\xi\ne0\) the points \(e\xi\) are distinct, so the claim follows by Parseval. If \(p\|\mu_y\|_2^2\le r^{s/5}\), the right side is strictly less than one. Fourier inversion then shows that two independent positive representative words plus \(e\) times two more cover every residue. The resulting word has width at most \(rt+l\le J_p\) and digit cap \((2+2s)k_0\le K\). By (3) and \(p/W^D\le1\), the probability of a failure at any root for this \(r\) is \(\ll_P(2r)^{C_2}r^{-s/5}\). Summing over \(r>\exp(\epsilon_P K^2)\) gives \(O_P(\exp(-c_P K^3))\) upon increasing \(K_0\).

For \(r\ge Q^\delta\) up to \(Q^A\), the elementary norm estimate and a shorter reserve suffice. Use \(l=\lfloor Q^{\delta/2}\rfloor\), a fixed cap \(k_1=k_1(P)\), and positive words on \(J_0=\lfloor Q/H\rfloor-l\) sites. If all lanes have length at least \(d\), their native product support has log size at least \(J_0H+r(d\ln k_1-O_P(1))\), which exceeds \(\ln(2X)\) for \(k_1\) sufficiently large. If a lane has length less than \(d\), then \(J_0<dr\) and all \(J_0\) positions are rationally independent; \((k_1+1)^{J_0}>2X\) after the same choice of \(k_1\). Using one representative per distinct value, the product norm of any nonzero difference has log size \(O_P(r\ln(2Q)+Q)\). Each distinct dyadic prime-root hit costs \(\ln X\). Thus outside an \(O_{P,A,B}(Q^{-B})\) proportion all such roots simultaneously have \(p\|\mu_y\|_2^2\le Q^{D_1}\) for any fixed \(D_1>2A+B+3\), by the dyadic prime count, summation over \(r\), and Markov. The same reserve provides \(\binom{l}{s_1}>Q^{2D_1}\) distinct nonzero dilations outside polynomially many primes, for a fixed \(s_1>4D_1/\delta\). Their degrees are below \(dr\). Take \(K_0\ge(2+2s_1)k_1\) and apply the same positive-word argument. Combining all three ranges proves (1). [Norm count and positive multiplier argument at polynomially many exponents](where-radicals-of-one-unit-first-hit-the-prescribed-half.md#a-short-positive-multiplier-completes-the-cover)

For reducible \(P(T^r)\), the factor description in the linked transition theorem rewrites each irreducible factor as \(P_\eta(T^g)\) for one of finitely many fixed seeds \(\eta\), with \(g\mid r\). The endpoint assertion applies at the corresponding time \(\lceil\ln p/\ln M(P_\eta)\rceil\). Those times can differ from \(\lceil\ln p/H\rceil\) when the factors have different measures. [Factor-specific parameters](where-radicals-of-one-unit-first-hit-the-prescribed-half.md#the-transition-at-every-irreducible-factor)
