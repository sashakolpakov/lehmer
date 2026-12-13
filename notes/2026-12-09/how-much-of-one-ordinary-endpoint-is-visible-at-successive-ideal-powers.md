# How much information the ordinary endpoint retains modulo successive powers of one ideal

Let \(P\) be a monic irreducible unit polynomial, \(\alpha\) a root, \(A=\mathbb Z[\alpha]\), \(d=\deg P\), \(H=\ln M(P)\). Put \(X_n=\sum_{i<n}B_i\alpha^i\) for independent fair bits. For integers \(b\ge2,\ k\ge1\) consider the single finite observation
\[
             Z_{n,k}=X_n\bmod(\alpha-b)^k A,\qquad
             |A/(\alpha-b)^k A|=|P(b)|^k.
\]
The cardinality follows from the determinant of multiplication on \(A\). Each quotient in this tower is a function of the ordinary endpoint. In particular it can be read from the single endpoint in \(C_p\) whenever all equalities of width \(n\) transfer to \(P\). This applies to a hypothetical slow high-order sequence on the density-one set in the [original-width transfer theorem](independent-positions-and-the-boundary-integral-for-binary-subset-sums.md#transferring-the-equalities-at-a-slow-base). The function is defined on the reached endpoints by lifting any representative. Each extra layer has \(|P(b)|\) possible values over a fixed value of the preceding layer. At \(k=1\) the observation is simply the integer \(\sum_i B_i b^i\bmod |P(b)|\).

Here is a bound at one finite width. For a discrete law write \(h_2=-\ln\Pr(Z=Z')\) for its fair collision entropy in nats. Let \(\vartheta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}\). Take \(L=64(d+k+\lceil H\rceil+1)\), \(N=L+k\), and \(s=\lfloor n/N\rfloor\ge1\). With \(v_j\) defined in the proof below,
\[
 0\le k\ln|P(b)|-h_2(Z_{n,k})
 \le \sum_{j=1}^L\ln\vartheta(\pi^2s/v_j),\qquad
 v_j\le \min\{(b+1)^{2k},\ b^{2k}(1+6^k(2/3)^j)^2\}.                \tag{1}
\]

In particular suppose \(H\to0\) through nontorsion units, \(n/d\to\infty\), and fix \(b\ge2\). Put \(v=\min(n/d,1/H)\). Then \(k=\lfloor \ln v/(2\ln b)\rfloor\) levels of this *one* quotient carry
\[
 h_2(Z_{n,k})=(1+o(1))\,k\ln|P(b)|
               =(\tfrac12+o(1))\,d\ln v.                               \tag{2}
\]
One can use \(b=2\) throughout. Also, writing \(h_{\rm Sh}\) for Shannon entropy,
\[
 h_{\rm Sh}(X_n)\ \ge\ nI(H)+(\tfrac12-o(1))d\ln v,                    \tag{3}
\]
where \(I(H)=z\,\mathrm{arctanh}(z)-H,\ z=\sqrt{1-e^{-2H}}\). Equation (3) counts the information from the initial word and the subsequent entropy increases on the same ordinary endpoint. The bounds permit both terms to be \(o(n)\).

## Integer carries determine the character

Write \(G=A/(\alpha-b)^k A\), \(R(T)=(T-b)^k=\sum_{i=0}^k r_i T^i\). For an additive character \(\chi\) of \(G\) let \(x_j\in[-1/2,1/2)\) represent its argument at \(\alpha^j\), in turns. For \(0\le j<L\) its integer carry is \(a_j=\sum_i r_i x_{j+i}\). The length-\(L\) carry word identifies \(\chi\).

Indeed if two characters have identical carries, their real coordinate differences \(w_t\), of absolute value at most one, solve \(R(T)w=0\) throughout the window. Here \(T\) denotes the forward shift. Thus \(w_t=b^t Q(t)\) for a real polynomial of degree less than \(k\). Interpolate \(Q\) at the last \(k\) positions \(L,\ldots,L+k-1\). For \(0\le t<d+k\),
\[
 |w_t|\le b^{d+k-L}\frac{[2(L+k)]^{k-1}}{(k-1)!}.
\]
This follows by taking absolute values in the Lagrange sum; at the interpolation sites \(|Q|\le b^{-L}\). The bound is smaller than \(1/\|P\|_1\): for the factorial term use \(\lambda^{k-1}/(k-1)!\le e^\lambda\) with \(\lambda=(L+k)/8\), paying the factor \(16^{k-1}\). The logarithm is then at most \((d+k-L)\ln2+(L+k)/8+(k-1)\ln16<-d\ln2-H\). Finally \(\|P\|_1\le2^d e^H\) by expanding its factors. Each \(P(T)w_j\) for \(0\le j<k\) is an integer since both characters kill \(P\), and the bound on \(w\) forces those integers to be zero. The companion action of \(T\) on the \(k\) initial values of an \(R\)-recurrence has characteristic polynomial \(R\), coprime to \(P\) as \(P(b)\ne0\). Thus \(P\) of that action is invertible and \(w_0,\ldots,w_{k-1}\) vanish. These powers generate \(G\) additively by the monic relation \(R\). The characters coincide.

## Fourier estimates with a bounded loss at the beginning

The squared Fourier multiplier of a fair bit at site \(j\) is \(\cos^2(\pi x_j)\le e^{-\pi^2x_j^2}\) by integrating the tangent bound. Normalized Parseval gives \(|G|e^{-h_2(Z_{n,k})}\) as the sum over \(\chi\) of the product of all these multipliers. Discard the incomplete block and use Hölder over the \(s\) complete blocks of \(N\) sites. They are identical up to permutations of the character group since \(\alpha\) is a unit. The sum is at most
\(\sum_\chi e^{-\pi^2 s\sum_{i<N}x_i^2}\).

Let \(B\) be the \(L\) by \(N\) matrix with rows given by consecutive shifts of the coefficient vector of \(R\). For the carry vector \(a=Bx\), least squares gives \(\|x\|_2^2\ge a^{\mathsf T}(BB^{\mathsf T})^{-1}a\). The carry injectivity permits summing over the full integer lattice in \(a\). Let \(v_j\) be the squared length of row \(j\) after orthogonal projection off the preceding rows, numbered starting at one. The Cholesky factor of \(BB^{\mathsf T}\) has diagonal \(\sqrt{v_j}\); summing the last integer coordinate first in the squared norm of its triangular inverse and iterating gives the theta product in (1). Each shifted Gaussian sum is bounded by the unshifted sum by Poisson summation.

The unprojected row length is at most \((b+1)^k\). For the other bound \(v_j\) is the minimum of \(\|RU\|_2^2\) over real monic \(U\) of degree \(j-1\), using the coefficient norm. Reversing \(U\) on the unit circle preserves its modulus. For the reversed polynomial take the first \(j\) coefficients of \((1-z/b)^{-k}\), including its unit constant term. On the circle the omitted tail has sup norm at most \((2/3)^j(1-3/(2b))^{-k}\) by its nonnegative Taylor coefficients. Multiplication by \((1-z/b)^k\) leaves a uniform error at most \(6^k(2/3)^j\) from one. Parseval proves (1). In particular \(v_j\le4b^{2k}\) once \(j\ge5k\).

## Precision and entropy on the original word

When \(H\to0\), \(d\to\infty\) by bounded-degree finiteness. The degree bound for the Mahler measure gives \(\ln(1/H)=O(\ln\ln(6d))\), hence \(k^2=o(d)\). To prove (2) already at the prefix \(m=\lfloor dv\rfloor\le n\), the integer \(s\) for this prefix is at least a constant times \(v\). Thus \(s/b^{2k}\) is bounded below by an absolute positive constant for all large sequence members. In (1) the \(j\ge5k\) summands have bounded logarithm and cost \(O(d)\) in total. Each of the first \(5k\) costs \(O_b(k+1)\), by \(\vartheta(t)\le1+\sqrt{\pi/t}\) and the first bound for \(v_j\). Therefore \(k\ln|P(b)|-h_2(Z_{m,k})=O_b(d+k^2)=O_b(d)\). Further independent digits only increase collision entropy. [Voutier's explicit degree bound](https://arxiv.org/abs/1211.3110)

For these units all conjugates have modulus between \(e^{-H}\) and \(e^H\), since the norm is a unit. Bilu's equidistribution theorem gives \((\ln|P(b)|)/d\to\int\ln|b-e^{it}|\,dt/(2\pi)=\ln b\). The integrand is bounded and continuous on the eventual annulus around the unit circle and the absolute logarithmic height is \(H/d\to0\). This proves (2). [Bilu's small-points theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

For (3), the Shannon increments for the native infinite sequence of fair powers decrease. The increment from prepending the first bit is its mutual information with the augmented sum; adding more independent bits to the sum decreases that information. Shifting scales all powers by an invertible scalar. Consequently every increment is at least the limiting entropy rate. That rate is at least \(I(H)\) by the [finite binary peak bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber). The first \(m\) bits have Shannon entropy at least \(h_2(Z_{m,k})\). Adding the next \(n-m\) increments proves (3), since \(mI(H)\le mH\le d\), using \(I(0)=0,\ I'(H)\le1\). Exact binary transfer applies to the resulting Shannon bound at width \(n\).

There is also a direct comparison without asymptotic equidistribution. For fixed \(b\) and any integer \(k=o(\sqrt d)\) with \(s/b^{2k}\to\infty\), (1) gives
\(k\ln|P(b)|-h_2(Z_{n,k})=o(d)\) when \(H=O(d)\); the \(O_b(k^2)\) initial loss still applies. The Shannon deficit is at most the collision-entropy deficit. By the Shannon chain rule for successive quotients, the nonnegative conditional entropy deficits of the individual layers sum to this same Shannon deficit.

For fixed \(P\) and a fixed level \(k\), (1) gives convergence to uniform in total variation as \(n\to\infty\), since the chi-squared divergence from uniform is \(|G|e^{-h_2}-1\). Uniformity over varying quotients in total variation would require an absolute \(o(1)\) error in the logarithm; (2) asserts an entropy estimate.

For an absolute-error version one can bound the evaluation directly. Fold each conjugate \(z_i\) outside the disk to \(w_i=1/\bar z_i\) and leave the other \(w_i=z_i\). For all \(i\ne j\),
\[
 |1-w_i\bar w_j|\ge
 \frac{|z_i-z_j|}{\max(1,|z_i|)\max(1,|z_j|)} .
\]
This follows from \(|1-a\bar b|^2-|a-b|^2=(1-|a|^2)(1-|b|^2)\) when the two points are on the same side, and is equality on opposite sides. At \(r=1-1/d,\ d\ge2\), expand \(-\ln|1-rw_i\bar w_j|\) and use \(|1-rv|\ge\sqrt r\,|1-v|\) on \(|v|\le1\). The diagonal terms cost \(d\ln d\), the other terms cost at most \(2(d-1)H-\ln|\operatorname{disc}P|-\tfrac12d(d-1)\ln r\). Hence
\[
 \sum_{\ell\ge1}\frac{r^\ell}{\ell}\left|\sum_iw_i^\ell\right|^2
              \ll d\ln(2d)+dH .
\]
Cauchy–Schwarz against \(b^{-\ell}/\ell\) and \(\sum_{\ell\ge1}(rb^2)^{-\ell}/\ell=O(1)\) bound the sum of \(\ln|1-w_i/b|\). For \(H\to0\), unfolding costs \(O_b(H)\), since all the points stay a positive distance from \(b\), and the sum of outward log moduli is \(H\). Consequently \(\ln|P(b)|=d\ln b+O_b(\sqrt{d\ln(2d)})\). Multiplication by \(k=O(\ln\ln(6d))\) leaves an evaluation error \(o(d)\). Thus (2) at the stated level has absolute error \(O_b(d)\) from \(kd\ln b\), and (3) holds with additive error \(O_b(d)\) below \(nI(H)+\tfrac12d\ln v\).

If \(k=\lfloor(\ln v-\omega)/(2\ln b)\rfloor\) where \(\omega\to\infty,\ \omega=o(\ln v)\), the same prefix has \(s/b^{2k}\gg e^\omega\). Now (1) costs \(o(d)\) including the \(O_b(k^2)\) initial terms. In particular **every** one of these levels, conditionally on all the preceding levels, contributes at least \(\ln|P(b)|-o(d)=d\ln b-o(d)\) of Shannon entropy, uniformly over the level number, by the chain rule. This conclusion concerns entropy averaged over earlier outcomes.

## Larger levels and the transition to full recovery

There is a complementary estimate for every finite-index ideal \(J\subset A\), including simultaneous observations combined into a single ideal. Put \(D_J=[A:J]\) and assume \(1\le d\le n,\ H>0\). Then
\[
 \frac{I(H)}{H}\big[\min(nH,\ln D_J)-d\ln(2n)-H\big]_+
 \ \le h_2(X_n\bmod J)
 \ \le \min\{\ln D_J,\ nH+C d\ln(2n)\}.                              \tag{4}
\]
To prove the lower bound keep the initial \(t\le n\) sites only. A signed difference \(F\) of width \(t\) with \(F(\alpha)\ne0\) has absolute norm at most \(t^d e^{(t-1)H}\). If \(F(\alpha)\in J\), then its principal ideal lies in \(J\), so this nonzero integer is a multiple of \(D_J\). Whenever \(t^d e^{(t-1)H}<D_J\), reduction exactly preserves the partition into endpoints at width \(t\). Take \(t=\lfloor[\min(nH,\ln D_J)-d\ln(2n)]_+/H\rfloor\), using the trivial lower bound if \(t=0\). The native peak estimate gives \(h_2(X_t)\ge t I(H)\) and convolution with the independent remaining digits can only increase collision entropy.

For the upper bound embed \(A\) using one real coordinate per real embedding and two per complex pair. Its covolume is \(2^{-r_2}\sqrt{|\operatorname{disc} P|}\ge2^{-r_2}\). The translates of a power-basis fundamental parallelepiped centered on different endpoints have disjoint interiors. In each real or complex embedding they lie in a box or disk of radius at most \((n+d)\max(1,|\alpha_i|)^{n-1}\). Indeed the endpoint has at most \(n\) terms and the parallelepiped contributes at most \(d\) more. Taking the volume, with each complex radius counted twice, gives \(\ln|S_n(\alpha)|\le(n-1)H+O(d\ln(2n))\). This also bounds entropy after projection and proves (4).

Consequently if \(H\to0\) and \(d\ln(2n)=o(\min\{nH,\ln D_J\})\), the quotient collision entropy is \((1+o(1))\min\{nH,\ln D_J\}\), uniformly in \(J\). In the tower at a fixed \(b\), this locates the change in growth at \(k\ln|P(b)|\sim nH\). Above the explicit threshold \(k\ln|P(b)|>(n-1)H+d\ln n\), every native word equality and inequality at width \(n\) is preserved exactly. All further levels then contribute zero conditional entropy. Below the transition (4) recovers nearly all the available entropy when the displayed dimension error is small. This is compatible with a small ordinary endpoint whenever \(H\to0\). The estimate (1) supplies information at early levels, where the \(d\ln(2n)\) error in (4) may exceed the whole observation.

For a version allowing an error probability \(\epsilon\) in recovering the native value, write \(V_i(t)=\sum_{j<t}|z_i|^{2j}\) at the individual embeddings and \(\mathcal V(t)=\tfrac12\sum_i\ln V_i(t)\). At least \(1-\epsilon\) of the fair words satisfy
\[
 \sum_i\frac{|X_t(z_i)-\mathbb EX_t(z_i)|^2}{V_i(t)}
                      \le d/(4\epsilon)
\]
by Markov's inequality and the independent digit variances. For any two such words their difference has normalized squared sum at most \(d/\epsilon\). The arithmetic-geometric mean inequality bounds its absolute algebraic norm by \(\epsilon^{-d/2}\exp(\mathcal V(t))\). Therefore \(D_J>\epsilon^{-d/2}\exp(\mathcal V(t))\) makes the quotient injective on the native values of these good words. A decoder recovers the native value with error at most \(\epsilon\). Concavity of entropy and the native peak bound give \(h_{\rm Sh}(X_n\bmod J)\ge(1-\epsilon)(t I(H)+\ln(1-\epsilon))\) for \(t\le n\). Here one uses the conditional law on good words and then convolution with the independent suffix. In particular \(\mathcal V(t)\le (t-1)H+\tfrac d2\ln t\), which halves the logarithmic width penalty in the exact norm test when a decoding error is allowed.

## The first level with a growing integer base

For \(k=1\) one can work entirely in a cyclic group. Let \(b\ge2,\ M>1,\ (b,M)=1\), and let \(\ell\) be the smallest positive integer with \(b^\ell>M\). If two frequencies modulo \(M\) have the same \(\ell\) centered carries \(bx_j-x_{j+1}\), their initial lifts differ by less than \(b^{-\ell}<1/M\), since the last difference has absolute value less than one. Thus they coincide. The same Fourier proof now gives
\[
   M c_n(b\bmod M)
      \le\vartheta\left(\frac{\pi^2\lfloor n/(\ell+1)\rfloor}{(b+1)^2}\right)^\ell,
      \qquad n\ge\ell+1.                                                \tag{5}
\]
For \(M=|P(b)|,\ H=O(1),\ n/d\to\infty\), take \(b=\lfloor\sqrt{n/d}\rfloor\). All conjugate moduli are bounded by \(e^H\), so \(\ln M=d\ln b+O(d e^H/b)\), and \(\ell=O(d)\). The single cyclic function of the original endpoint has collision entropy at least \(\tfrac12 d\ln(n/d)-O(d)\), with no cap \(v\le1/H\). Taking a smaller \(b\) with \(b\to\infty\) and \(n/(db^2)\to\infty\) makes the loss from \(\ln M\) be \(o(d)\). For a fixed integer multiplier, comparisons with the known mixing times for almost all moduli require their separate hypotheses. [Eberhard and Varjú on the affine walk](https://arxiv.org/abs/2003.08117)

## A cyclic description when the derivative is invertible

If \(\gcd(P(b),P'(b))=1\) and \(M=|P(b)|>1\), Hensel lifting, prime power by prime power, gives a residue \(b_k\bmod M^k\) with \(P(b_k)=0\) reducing to \(b\bmod M\). Evaluation at \(b_k\) kills \((\alpha-b)^k\) and gives a surjection \(G\to\mathbb Z/M^k\mathbb Z\) since constants cover the target. Both orders equal \(M^k\), so it is an isomorphism. In this case the entire test is an ordinary affine binary walk on one cyclic group of known order. In every case the first layer is cyclic, and each kernel between successive layers is additively isomorphic to \(A/(\alpha-b)\) by multiplication by the appropriate power of the nonzero element \(\alpha-b\).

## Building the observation from the finite cyclic group alone

For any prime \(p\), nonzero \(y\in\mathbb F_p\) and width \(n\) with a nonzero signed return, fix \(b\ge2\) and \(k\ge1\). In the additive lattice and ring \(D_k=\mathbb Z[t]/(t^k)\), form the ideal generated by \(F(b+t)\) for all actual width-\(n\) signed returns \(F\). Call its quotient \(U_k\). The class of \(W(b+t)\) for a binary word \(W\) depends only on its ordinary endpoint. The first quotient is cyclic of order \(\gcd_F|F(b)|\). These integers \(F(b)\) never vanish for nonzero signed words, by leading-term dominance at every integer \(b\ge2\).

This construction needs at most \(2n|S_n(y)|\) edge differences. At each time \(i\) choose a binary representative \(W_{i,v}\) for every reached sum \(v\), with \(W_{0,0}=0\). For the edge taking the digit \(e\in\{0,1\}\), record
\[
       W_{i,v}+eT^i-W_{i+1,v+ey^i}.
\]
Each is zero or a true signed return. Summing along a path telescopes to its word minus the chosen terminal representative. Thus their integer span contains every difference with equal endpoints, and the generated ideal after substitution is exactly the required one. Taking their first \(k\) shifts by \(1,t,\ldots,t^{k-1}\) gives an integer presentation suitable for Smith normal form.

Take any shortest signed return normalized to have nonzero constant coefficient, and denote its degree by \(u\). It remains a width-\(n\) return because \(y\ne0\). It has leading and constant coefficients of absolute value one, and its Mahler measure is at most \(\sqrt{u+1}\). Multiplication by \(F(b+t)\) has triangular determinant \(F(b)^k\), so \(U_k\) is finite of order at most \(|F(b)|^k\). Multiplication by \(b+t\) is an automorphism by the unit constant coefficient of \(F\). The proof of (1) works verbatim for \(U_k\) with \(F\) as the annihilating polynomial in the carry injection, \(d=u,\ H=\ln M(F)\). It only uses coprimality with \(T-b\), the coefficient bound and the two recurrences, not irreducibility. Thus (1) provides a certificate for the ordinary word from its finite presentation alone, using \(\ln|U_k|\) in place of \(k\ln|P(b)|\). When the presentation already gives sublinear log order, even perfect uniformity at that level supplies only sublinear entropy.

At an exactly transferred base \(P\) divides every \(F\). Consequently \(U_k\) surjects onto \(A/(\alpha-b)^k A\), compatibly with word evaluation. Its observed entropy is at least the native quotient's at each level. In particular if the native norm test gives complete recovery at a level, the finite presentation already recovers every distinct ordinary endpoint there. Conditional entropies across levels for \(U_k\) need a separate comparison; (2) and the individual layer estimates above concern the indicated native quotient.

The exact layer sizes of the finite presentation eventually become constant. Let \(G(T)\) be the monic gcd of all nonzero width-\(n\) returns, let \(\mathcal J\subset\mathbb Z[T]\) be their generated ideal, and write \(\mathcal J=G\mathcal J'\) by monic division. Then \(C=\mathbb Z[T]/\mathcal J'\) is finite (possibly the zero ring). Indeed the cofactors have gcd one over \(\mathbb Q[T]\), so their ideal contains a nonzero integer by clearing denominators in Bézout's identity. A monic cofactor of a signed return bounds the number of additive generators. In \(D_k\) multiplication by \(G(b+t)\) has nonzero determinant \(G(b)^k\), since \(G\) divides a signed return and none vanishes at \(b\). Multiplication therefore gives the index factorization
\[
          |U_k|=|G(b)|^k\, |C/(T-b)^k C|.
\]
The last factor stabilizes because \(C\) is finite. In particular the eventual kernel size of \(U_k\to U_{k-1}\) is exactly \(|G(b)|\), and the total logarithmic excess above \(k\ln|G(b)|\) is bounded by \(\ln|C|\) at all levels. This is computable using only actual modular returns. It allows \(G\) to have more factors than a chosen exact native label.

For Lehmer's degree-ten Salem polynomial \(P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1\), one has \(P(2)=1291\) and \(P'(2)=6661\), which are coprime. Thus the successive native observations are genuine cyclic groups of orders \(1291^k\); at the second level the lifted multiplier is \(121356\bmod 1291^2\). A different example shows why the derivative hypothesis matters. At the golden ratio \(\phi\), with \(b=3\), one has \((\phi-3)^2=5(2-\phi)\) with \(2-\phi\) a unit. The second quotient is \((\mathbb Z/5)^2\).
