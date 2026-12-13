# The natural-width scattering measure from the fair return process

Fix \(0<\delta<1\). Let \(b\) be prime, \(n=bm\to\infty\) and \(m\ln(2m)\le c_0\ln n\) for a sufficiently small absolute \(c_0>0\). Average uniformly over the primes \(2^{n-1}<p<2^n\), writing \(\mathbb E_n\) for this average. The physical width is \(n=\lceil\log_2p\rceil\). In sums of marked measurements use only \(p\not\equiv1\bmod b\), with an empty sum at other primes. For \(z\in\mathbb F_p^\times\) there is then a unique \(y\) with \(y^b=z\), and their orders coincide.

For \(v\) in a prime field or in a number field, start \(X_0=0\) and run \(X_{j+1}=vX_j+B_{j+1}-B'_{j+1}\) with fresh independent fair bits. Write \(c_j(v)=\Pr(X_j=0)\), including \(c_0=1\). At a prime let \(D_v\) be the transition matrix on the full field and \(K_v\) its principal submatrix with zero deleted. Cramer's rule gives the exact finite measurement
\[
 c_j(v)=[w^j]\,\frac{\det(I-wK_v)}{\det(I-wD_v)}.                    \tag{1}
\]
This is ordinary Taylor coefficient extraction at zero. At each time \(j\), \(c_j\) equals the sum of the squares of the fair binary endpoint masses. The powers in the recursion are read in reverse chronological order. Reversing the first \(j\) digits preserves this one-time law. In comparing paths below we run both chronological recursions on the very same tape.

Let \(\mathcal C_m\) consist of the distinct irreducible nontorsion unit polynomials \(P\) for which \(c_m(P)\ge 2^{-\delta m}\), evaluating at any complex root. The strict improvement over the diagonal contribution \(2^{-m}\) ensures that \(P\) divides a nonzero width-\(m\) signed word. Optionally restrict to any sublist determined by the complete labeled binary partition at width \(m\), and apply that same restriction at the short prime-field mark. Write \(Z_p\) for the prime-field marks \(z\) of order \(>\sqrt p\) meeting the short cutoff and the chosen restriction. With no restriction these are measured solely by the single cofactor coefficient \(c_m(z)\) and the order.

## Comparing the full visit set through the natural time

Every \(z\in Z_p\) has a unique label \(P\in\mathcal C_m\) at all sufficiently large primes in the dyad. For a fixed root \(\beta\) of \(P\) choose \(\alpha^b=\beta\) in characteristic zero, and define
\[
 v_{ub+r}(P)=c_u(P)^{\,b-r}c_{u+1}(P)^{\,r},
 \qquad 0\le r<b,\quad 0\le ub+r\le n.                              \tag{2}
\]
The visit set is the random subset \(\mathcal T_n(v)=\{1\le j\le n:X_j(v)=0\}\). Use total variation in the convention \(\sup_E|\Pr_1(E)-\Pr_2(E)|\). Uniformly over the indicated sublists,
\[
\begin{aligned}
 \mathbb E_n\sum_{z\in Z_p}
  d_{\rm TV}\big(\mathcal L(\mathcal T_n(y)),\mathcal L(\mathcal T_n(\alpha))\big)
    &\le 2^{-n+o(n)},\\
 \mathbb E_n\sum_{z\in Z_p}\max_{0\le j\le n}
                \left(\frac{c_j(y)}{v_j(P)}-1\right)
    &\le 2^{-(1-\delta)n+o(n)}.                                      \tag{3}
\end{aligned}
\]
In particular these comparisons allow \(\delta\) above \(1/2\). The first line also bounds the error in the first-return law censored after \(n\), including its no-return outcome. The second controls the relative excess for every nonzero nonnegative weighting of the first \(n+1\) coefficients, simultaneously. The coefficients on the prime side dominate their counterparts term by term.

Here are the arithmetic inputs used in (2) and (3). The degrees of all distinct irreducible factors of all signed width-\(m\) words, with initial zero coefficients stripped, sum to at most \(D=m3^m=n^{o(1)}\). Each such irreducible has \(M(P)\le\sqrt m\). The signed-word norm and the discriminants of products of any two distinct factors have logarithms \(O(m\ln(2m))\) whenever nonzero. Consequently the short partition is exact and distinct labels have no common prime-field root. A cyclotomic label has order at most \(2m^2\), outside the allowed order range. For each nontorsion label \(P\), \(P(T^b)\) is irreducible. Indeed if \(\beta\) were a \(b\)-th power in \(\mathbb Q(\beta)\), Dimitrov's lower bound on the house would give a nontorsion \(b\)-th root of absolute logarithmic height at least \(\ln(2)/(4m^2)\), contradicting \(h(\beta)\le(\ln m)/2\) at \(b=n/m\). The odd prime binomial criterion applies. Thus the \(b\) residue lanes are independent over \(\mathbb Q(\beta)\); the independent bits on their respective \(u\) or \(u+1\) sites give exactly \(c_{ub+r}(\alpha)=v_{ub+r}(P)\). Since convolution with another independent bit contracts the squared \(\ell^2\) norm, every \(v_j(P)\ge c_m(P)^b\ge2^{-\delta n}\). [Short-word lifting and irreducibility](the-prime-mean-at-one-prescribed-binary-splitting-stride.md#recovering-all-the-field-points-from-the-shorter-word) · [Dimitrov's house bound](https://arxiv.org/abs/1912.12545)

The map \(\mathbb Z[\alpha]\to\mathbb F_p\) taking \(\alpha\) to \(y\) intertwines every individual transition on the coupled tape. Thus every native visit is a modular visit. For a fixed time \(j\le n\), freeze the chronological signed word \(W(T)=\sum_{i=1}^j (B_i-B_i')T^{j-i}\). If \(W(\alpha)\ne0\), a modular visit implies \(p\mid N(W(\alpha))\). Its logarithmic absolute norm is at most \(b\deg(P)\ln(2n)+n\ln M(P)=O(n\ln(2n))\), since \(M(P(T^b))=M(P)\). At most \(O(\ln(2n))\) primes in the dyad divide it, each giving at most \(\deg P\) candidates \(y\) by invertibility of powering. This bound is uniform over the frozen tapes, whose probabilities sum to one. Sum over \(P\) and \(j\), then divide by the number \(\asymp 2^n/n\) of dyadic primes. The expected sum of the probabilities of all extra visits is \(O(D n^2\ln(2n)\,2^{-n})\). A union bound on the same coupled tape proves the first line of (3); dividing the nonnegative discrepancies by the uniform lower bound on \(v_j\) proves the second. For every \(0<\gamma<1-\delta\), the relative frequency of primes with even one mark and time whose excess exceeds \(2^{-\gamma n}\) is consequently at most \(2^{-(1-\delta-\gamma)n+o(n)}\). This last exceptional set concerns the marks actually present. Root existence and the distribution of their labels use a separate prime mean.

## The signed outer-annulus measurement at all Abel parameters

At a mark \(y\) as above remove the simple Perron eigenvalue of \(K_y\), and let \(\mathcal R_y\) contain all its remaining eigenvalues of modulus greater than \(1/2\), with algebraic multiplicities. For \(0\le a\le1\) put
\[
 f_a(t)=\frac{1}{2a}\ln\left|\frac{1+at}{1-at}\right|\quad(a>0),
 \qquad f_0(t)=\Re t,\qquad
 A_n(a;y)=-\sum_{\lambda\in\mathcal R_y} f_a(\lambda^n).
\]
The logarithm is real, and \(|\lambda|<1\) permits evaluation at \(a=1\). Since \(c_n(y)\ge2^{-\delta n}\) and \(\operatorname{ord}_p(y)>\sqrt p\), the [punctured Abel estimate (4)](opposite-angular-sectors-in-the-abel-determinant-of-the-punctured-affine-walk.md#the-outer-annulus-including-the-abel-boundary) makes \(A_n>0\) and gives \(|\ln A_n(a;y)-\ln c_n(y)|=O_\delta(\ln(2n))\) at **every** retained mark, uniformly on the closed Abel interval. Taking the positive real \(b\)-th root recovers the short native collision mass in prime mean. Precisely, for every function \(F:\mathbb R_{\ge0}\to[-1,1]\) with Lipschitz constant at most one,
\[
 \mathbb E_n\sum_{z\in Z_p} F\big(A_n(a_{p,z};y)^{1/b}\big)
                 =\sum_{P\in\mathcal C_m}F\big(c_m(P)\big)+o(1).        \tag{4}
\]
Both the error and the choice \(0\le a_{p,z}\le1\) are uniform. The same formula holds for \(F(t)=t\), giving the absolute weighted prime mean \(\sum_P c_m(P)+o(1)\). Each irreducible gets weight one before testing \(F\).

Indeed at most \(D\) marks occur per prime. The \(b\)-th root removes the Abel comparison at total absolute cost \(O_\delta(D\ln(2n)/b)=o(1)\), since \(c_n(y)\le1\). For \(R=c_n(y)/v_n(P)\ge1\),
\[
0\le c_n(y)^{1/b}-c_m(P)=c_m(P)(R^{1/b}-1)\le (R-1)/b.
\]
Apply (3). Finally the mean number of prime-field roots of each \(P\) is \(1+O(n^{-2})\) before the order and invertibility cuts. The uniform prime ideal estimate applies to the individual root fields of degrees at most \(m\), with log discriminants \(O(m\ln(2m))\). Simultaneously over all labels the small-order norm product and Ford's shifted-prime divisor bound discard relative frequency \(O(n^{-c})\) for an absolute \(c>0\); the noninvertible primes cost \(O(1/b)\). Multiplication by \(D\) gives \(o(1)\). These inputs depend only on the width-\(m\) signed factors and apply to every chosen sublist. They also justify normalizing (4) over just the invertible primes, since \(D/b=o(1)\). [Uniform prime mean and exceptional-zero range](the-prime-mean-at-one-prescribed-binary-splitting-stride.md#evaluating-the-prime-mean) · [Thorner–Zaman, Corollary 1.3 and Theorem 3.3](https://arxiv.org/pdf/1803.02823) · [Ford, Theorems 1 and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf)

## An approximate splitting test with two cofactor coefficients

Fix in advance any allowed prime stride schedule \(b=b_m\) with \(m\to\infty\). For \(0<\delta<1\) put \(\gamma=(1-\delta)/2\). At an invertible prime count the \(y\in\mathbb F_p^\times\) of order \(>\sqrt p\) satisfying
\[
   c_n(y)\ge 2^{-\delta n},\qquad
   c_n(y)\le(1+2^{-\gamma n})\,c_m(y^b)^b .                            \tag{5}
\]
Both measurements in (5) are given by (1). The reverse inequality \(c_n(y)\ge c_m(y^b)^b\) always holds because a return in every lane implies a return in the full word. Exact equality holds precisely when every fair-pair collision is separately a collision in every lane, as every labeled pair has positive probability. The tolerance in (5) allows additional modular collisions. Write \(L_p(\delta)\) for this count with zero at noninvertible primes. Then
\[
 \text{Lehmer's conjecture}\quad\Longleftrightarrow\quad
          \exists\,\delta\in(0,1):\
                \liminf_{m\to\infty}\mathbb E_n L_p(\delta)<\infty.     \tag{6}
\]

Under Lehmer let \(H_0>0\) be a uniform lower bound on the logarithmic Mahler measure of nontorsion units, and choose \(\delta\ln2<I(H_0)\), where \(I(H)>0\) is the increasing native largest-atom exponent. If (5) holds, then \(c_m(z)\ge 2^{-\delta m}(1+2^{-\gamma n})^{-1/b}>2^{-m}\) for all sufficiently large widths. The shorter mark therefore lifts to a nontorsion unit factor with its full partition as above. Its collision probability is at most its peak, which is at most \(e^{-m I(H_0)}\), contradicting the first lower bound. Thus the count eventually vanishes at every prime. [Native peak bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Under failure, fix \(\delta>0\). Infinitely many nonconjugate nontorsion units have log measure \(<\delta\ln2/2\). For any fixed one, the archimedean embedding box bounds its binary support at width \(m\) by \(\exp(m\ln M(P)+O_P(\ln(2m)))\). Cauchy–Schwarz gives a reciprocal lower bound on \(c_m(P)\). Every fixed finite sublist therefore belongs to the unrestricted \(\mathcal C_m\) at all large \(m\), so \(|\mathcal C_m|\to\infty\). Formula (4) with \(F=1\) counts its prime marks in absolute mean. Every such mark passes the lower cutoff in (5). By (3), the *mean number* failing the second test is at most \(2^{\gamma n}2^{-(1-\delta)n+o(n)}=o(1)\). Hence the mean in (6) tends to infinity for every \(\delta\). The argument establishes the equivalence and the transfer of the scattering measurements. A uniform upper bound at one fixed cutoff remains open.

## The whole centered resolvent and one boundary reading

In this section enlarge \(Z_p\) to **every** \(z\) of order \(>\sqrt p\) with at least one binary collision at width \(m\), equivalently \(c_m(z)>2^{-m}\). Continue to omit the noninvertible primes. All the earlier label and degree bounds apply to this full signed-factor catalogue. Extend (2) to all \(j\ge0\) by the same lane formula. Put
\[
 V_y(w)=\frac{\det(I-wK_y)}{\det(I-wD_y)}-\frac{1}{p(1-w)},\qquad
 U_\alpha(w)=\sum_{j\ge0}v_j(P)w^j.
\]
At \(w=1\) take the holomorphic value of the difference in \(V_y\). For each fixed integer \(s\ge0\) there is an absolute-for-\(s\) constant \(C_s\) with
\[
 \mathbb E_n\sum_{z\in Z_p}\sum_{j\ge0}(1+j)^s
       |c_j(y)-1/p-v_j(P)| \ \ll_s D n^{C_s}2^{-n}.                   \tag{7}
\]
This bounds the sum in prime mean of the supremum of the difference of the two functions, or of their \(s\)-th derivatives, over the **entire closed unit disk**. For \(s=0\) its exponential scale is necessary when the catalogue has a member: at \(w=0\) the discrepancy is exactly \(1/p\) at each mark.

For \(j\le J=\lceil n^3\rceil\), the logarithmic norm charge for one word becomes \(O(n\ln(2J)+J\ln(2m))\); it is zero when the word already vanishes natively. The weighted sum over these times is bounded as in (3), with the separate centering cost \(O(DJ^{s+1}2^{-n})\). The [nonconstant Fourier block contraction](../../solved-conjectures/research/lehmer-mahler-measure/the-delayed-scattering-intensity-in-an-angular-window.md#removing-the-abel-regulator-at-the-physical-boundary) gives \(T\ll n(\ln(2n))^B\), for an absolute \(B\), with \(\|D_{y,0}^T\|_{2\to2}\le1/2\); \(D_{y,0}\) is the restriction of \(D_y\) to the orthogonal complement of constants. The full walk is a contraction. Thus \(|c_j(y)-1/p|\le2^{-\lfloor j/T\rfloor}\). At the native radical, the stable companion peak estimate gives \(v_j(P)\le e^{-j I(\ln M(P))}\) directly since \(P(T^b)\) is irreducible with the same measure as \(P\). Dimitrov's house bound for \(P\) gives \(\ln M(P)\ge (\ln2)/(4m)\), and \(I(h)\sim h\) at zero. Thus \(v_j(P)\le e^{-c j/m}\) uniformly for an absolute \(c>0\). Each weighted tail after \(J\) is smaller than \(p^{-A}\) for any fixed \(A\) at all sufficiently large widths. These geometric tails justify differentiation at every point of the circle. The argument extends the fixed golden-source comparison to all marked short factors simultaneously. [Fixed-source Abel and leading-eigenvalue comparison](the-abel-transform-and-leading-resonance-for-two-high-order-generators.md)

Even a single real value determines the full short list of collision masses. Outside a set of relative prime frequency \(O(Dn^{C_0}2^{-b/2})\), the number \(V_y(1)\) given to absolute precision \(2^{-n+b/2}\) determines
\[
                      c_1(z),\ldots,c_m(z)                              \tag{8}
\]
exactly at every marked \(y\). In particular this detects the first noninjective prefix of \(z=y^b\). Either \(V_y(1)\) or the single transformed Perron eigenvalue \(\rho_y/[p(1-\rho_y)]\) at that precision gives (8).

To see this, Markov's inequality in (7) excludes the stated frequency of primes, ensuring \(|V_y(1)-U_\alpha(1)|\le2^{-n+b/2}\) at all remaining marks. Write \(G_b(r)=1+r+\cdots+r^{b-1}\). Summing (2) in blocks yields
\[
 U_\alpha(1)=\sum_{u\ge0} c_u(P)^b
                  G_b\!\left(\frac{c_{u+1}(P)}{c_u(P)}\right).
\]
Start at \(c_0(P)=1\). Once \(c_0,\ldots,c_u\) are known exactly with \(u<m\), subtract the first \(u\) completed blocks from the reading and divide by \(c_u^b\). Its next term is \(G_b(r)\) with \(r=c_{u+1}/c_u\). The previous blocks are recomputed from exact rational values at every step. The diagonal bound gives \(c_u^b\ge2^{-ub}\ge2^{-n+b}\). The error from the reading after division is therefore \(O(2^{-b/2})\).

For a nonzero native step the finite endpoint law \(\mu\) cannot equal its translate in the torsion-free additive group. In fact the drop in its squared norm on adjoining the next digit is \(\|\mu-\tau_{\beta^u}\mu\|_2^2/4>0\). The pair counts show \(c_v\in4^{-v}\mathbb Z\) for all \(v\), hence \(r\le1-4^{-m}\) when \(u<m\). All later terms of the original time series at \(j\ge(u+1)b\) are at most \(c_{u+1}^b\). After normalization their total through \(J\) is at most \((J+1)(1-4^{-m})^b\); by the native tail bound the remaining normalized cost is \(O(p^{-2}/c_u^b)\). These errors and the reading error sum to \(o(4^{-m})\), uniformly in \(u\), because \(m3^m=n^{o(1)}\) and \(b=n/m\). Among candidates on the grid \(c_{u+1}\in4^{-(u+1)}\mathbb Z\cap[0,c_u]\), different \(r\)'s differ by at least \(4^{-m}\). Their \(G_b\) values are separated by at least this much since \(G_b'(r)\ge1\) on \([0,1]\). The nearest candidate is unique and supplies the next exact value. This proves (8) by induction.

For the last assertion let \(D_{y,0}\) again denote the nonconstant restriction. The determinant \(\det(I-wD_{y,0})\) has no zero on \(|w|\le1+2/p\) for large \(p\), by the block contraction. The centered coefficients are nonnegative since each collision probability is at least \(1/p\). The same block majorant gives \(\sup_{|w|\le1+2/p}|V'_y(w)|=O(T^2)\). The exact identity
\[
 \frac{\det(I-wK_y)}{\det(I-wD_{y,0})}
                  =\frac1p+(1-w)V_y(w)
\]
places its first positive zero in \((1,1+2/p]\), since \(V_y(w)\ge1-1/p\) there. On \([0,1]\) the right side is positive; beyond one, \((w-1)V_y(w)\) strictly increases up to that zero. Perron–Frobenius identifies the zero with \(w_*=1/\rho_y\). Consequently
\[
 \left|V_y(1)-\frac{\rho_y}{p(1-\rho_y)}\right|
       =|V_y(1)-V_y(w_*)|\ll T^2/p=o(2^{-n+b/2}).
\]
This estimate is deterministic at every retained mark. The exponentially small exceptional proportion in (8) enters only when comparing the native and prime readings. On the good primes the required precision on \(\rho_y\) itself is at most a constant times \(p^{-1}2^{-n+b/2}\) as a sufficient error tolerance. Indeed the first \(b\) native powers are independent binary sites, and up to \(J\) every later return coefficient is at most \(2^{-b}\). The native tail after \(J\) is negligible, so \(U_\alpha(1)=2+o(1)\) uniformly. The transformed eigenvalue then tends to 2, and its derivative as a function of \(\rho_y\) is \((4+o(1))p\).
