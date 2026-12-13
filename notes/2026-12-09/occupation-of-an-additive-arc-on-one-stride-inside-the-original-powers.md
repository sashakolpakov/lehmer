# Occupation of an additive arc on one stride inside the original powers

Let \(n=\lfloor\log_2 p\rfloor\), \(F(n)=(\ln(6n)/\ln\ln(6n))^3\) and choose in advance any \(Q=Q(n)\) with \(Q/F(n)\to\infty\) and \(Q=o(n)\). Apart from \(X^{o(1)}\) primes up to \(X\), the following holds simultaneously for all \(y\in\mathbb F_p^\times\) of order greater than \(2n^2\). All but \(O(\ln n/\ln Q)\) prime strides \(q\in[Q,2Q]\) have the property below, for every residue class of original positions modulo \(q\). The excluded proportion tends to zero.

Choose any subset \(J\) of the positions in one such class of \([0,n)\), and write \(b=|J|\to\infty\). At frequency \(u\) record the points \(uy^j/p\bmod 1\), \(j\in J\), using any integer representatives in the numerator. The frequency can be uniform on \(\mathbb F_p\), or sampled as \(u=a\theta^k\) for a nonzero \(a\) and uniform \(k\) in **any** interval of length between \(p^\kappa\) and \(\operatorname{ord}_p(\theta)\), for any fixed \(\kappa>0\). The sampling orbit may be chosen independently of the tested multiplier. For every fixed arc of length \(0<\rho<1\), let \(N\) count its recorded points. For \(\rho<v<1\),
\[
 \frac1b\ln\Pr(N\ge vb)\longrightarrow
   -v\ln(v/\rho)-(1-v)\ln((1-v)/(1-\rho)).                         \tag{1}
\]
For \(0<v<\rho\) the same limit holds for \(\Pr(N\le vb)\). The full conclusion includes any fixed finite partition into arcs: its occupation vector has the independent multinomial log moment generating function per site at every fixed real tilt. These are large deviation exponents for a specified multiplier, sampled frequency law and original positions. In particular no averaging over multipliers or exceptional choices of the input orbit is required.

## One bounded-coefficient lift for all sparse observations

On each prime dyad use each of its at most two possible widths \(n\). Put \(K=\lceil n^6\rceil\), \(m=\lceil n/Q\rceil+1\), and take all nonzero integer polynomials of degree less than \(n\), with at most \(m\) nonzero coefficients and coefficient magnitudes at most \(K\). There are \(\exp(O((n/Q+1)\ln(2n)))=\exp(o(n))\) such polynomials by the binomial bound. Remove initial monomials and contents. Collect every distinct primitive irreducible nonconstant factor, up to sign. Each has degree below \(n\) and Mahler measure at most \(K\sqrt n\) by Jensen and Parseval. For distinct factors \(P_1,P_2\),
\[
 |\operatorname{Res}(P_1,P_2)|\le 2^{n^2} M(P_1)^n M(P_2)^n.
\]
This follows by bounding each conjugate-pair difference by twice the product of the larger of one and each modulus. The primes dividing any of these nonzero resultants thus number \(\exp(o(n))\) per dyad. The input contents are below \(p\) for large \(p\). Summing dyads gives the specified \(X^{o(1)}\) count.

At a remaining prime at most one collected factor \(P\) vanishes at \(y\). If none does, all the sparse tests have no modular return and one can use every stride with no deleted sites below. Otherwise \(P\) is nontorsion since the order of the reduction of a primitive root of unity of degree below \(n\) is at most \(2n^2\). With \(\alpha\) a root of \(P\), every tested polynomial vanishes at \(y\) if and only if it vanishes at \(\alpha\). This implication includes sparse tests with coefficients of both signs and all subsets of a class. For primes \(q\) outside \(O(\ln n/\ln Q)\) exceptions in the band, \(\alpha^q\) has the same degree as \(\alpha\). Indeed a full degree drop of index \(q\) requires \(q\mid\deg P\); an intermediate index forces a primitive \(q\)-th root of unity in \(\mathbb Q(\alpha)\) by taking the relative norm. Hence the product of \(q-1\) over distinct intermediate drops divides the field degree. The height power formula and the degree bound for nontorsion units give, on each remaining stride,
\[
          \ln M(\alpha^q)=q\ln M(\alpha)\gg Q/F(n)\longrightarrow\infty.
\]
For a primitive irreducible nonunit polynomial with nonzero constant coefficient one already has \(M(P)\ge2\). [Power fields and the norm argument](which-prime-strides-split-an-ordinary-binary-collision-into-separate-returns.md) · [Voutier's degree bound](https://arxiv.org/abs/1211.3110)

For any fixed integer \(D\), a subset \(J'\subset J\) of size \((1-o(1))b\) therefore admits no nonzero relation with coefficient magnitudes at most \(D\), even modulo \(p\). Indeed divide out the first power of \(\alpha\) in the class and apply the bounded-digit erasure estimate to the corresponding positions at \(\beta=\alpha^q\), with ratio \(V=M(\beta)/D\). Its lost fraction is \(O((1+\ln V)/V^2)\). The proof works for any primitive irreducible integral minimal polynomial, including a nonmonic one: by Gauss's lemma integer polynomial relations have integral cofactors, and reflecting the interior roots leaves the constant coefficient of absolute value \(M(\beta)\) in the norm-preserving polynomial. Transfer then applies to the signed relation on \(J'\), since \(D\le K\) and \(|J'|\le m\). [Erasure estimate, (4) and (5)](../../solved-conjectures/research/lehmer-mahler-measure/certifying-ordinary-binary-growth-by-digit-tests-on-the-original-powers.md#erasing-sites-for-an-arbitrary-digit-alphabet)

## The arc-occupation exponent

For a fixed continuous real potential \(f\) on the circle, fix \(\eta>0\) and choose a real trigonometric polynomial \(T\) of degree \(D\) satisfying \(e^{-\eta}e^f<T<e^\eta e^f\) pointwise. Its constant coefficient \(T_0\) is positive. The product \(\prod_{j\in J'}T(uy^j/p)\) has exact full-field mean \(T_0^{|J'|}\). Orthogonality and the bounded-coefficient property force every term contributing to the constant mode to take the constant term in every factor. On the specified multiplicative window the error from this mean is at most \(O_\kappa(p^{-\gamma}\|\widehat T\|_1^{|J'|})\), uniformly, by the incomplete exponential-sum bound applied to each nonconstant additive character. Here \(\gamma=\gamma(\kappa)>0\); use exponent \(\kappa/2\) in the theorem. The error relative to \(T_0^{|J'|}\) tends to zero since \(b=O(n/Q)=o(\ln p)\). The \(o(b)\) other sites change the logarithm of the exponential tilt by \(o(b)\) because \(f\) is bounded. Letting \(\eta\downarrow0\) gives
\[
      \lim\frac1b\ln\mathbb E_u
            \exp\!\left(\sum_{j\in J}f(uy^j/p)\right)
                =\ln\int_0^1e^{f(t)}\,dt.                            \tag{2}
\]
All asymptotic statements hold along every sequence of admissible choices. [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

For piecewise constant potentials on finitely many arcs, bound them above and below by continuous functions by modifying arbitrarily short neighborhoods of the endpoints. Their integrals of the exponential approach the same limit, so (2) still holds with either endpoint convention. For a single arc, the limiting function at real tilt \(t\) is \(\Lambda(t)=\ln(1-\rho+\rho e^t)\). Chernoff's inequality gives the upper exponents of (1). For the lower exponent choose a \(w\) in the interior of the target tail and tilt the law by \(\exp(tN)\) with \(\Lambda'(t)=w\). The log moment limit at \(t\pm s\) for small fixed \(s>0\) puts probability tending to one on \(N/b\in(w-\epsilon,w+\epsilon)\) under this tilt. Undo the tilt, let \(\epsilon\downarrow0\) and then \(w\to v\). This proves (1).

## The dependence still required at the ordinary mark

For any one admissible \(q\), if at least a fraction \(v>\rho\) of all \(n\) positions hits the arc, some full residue class has at least that fraction of hits. If \(\ln q=o(n/q)\), the union bound and (1) give
\[
  \Pr\{N_{\rm full}\ge vn\}
       \le\exp\bigl(-(D(v\Vert\rho)-o(1))n/q\bigr).
\]
For example one can prescribe \(Q=F(n)\ln\ln(6n)\). Every individual class has the independent rate at its own length. The joint upper bound for the full word still has speed \(n/q\). To obtain a fixed power saving in \(p\) from this occupation argument requires an exponential estimate at speed \(n\).

At a sequence with \(\log |S_n(y)|=o(n)\), the actual interclass dependence can be measured at this same stride. For a **central** arc \(I\) of fixed length \(0<\rho<1\) and a fixed \(v\in(\rho,1)\), let \(A_a\) be the event that at least a fraction \(v\) of class \(a\) falls in \(I\). The preceding theorem gives
\[
   \frac1n\log\frac{\Pr(\bigcap_{a<q}A_a)}{\prod_{a<q}\Pr(A_a)}
        \ \longrightarrow\ D(v\Vert\rho).                            \tag{3}
\]
Indeed the sum of the individual logarithms is \(-nD(v\Vert\rho)+o(n)\), uniformly over the classes, as their sizes all tend to infinity. To see that the joint logarithm is \(o(n)\), let \(B\) consist of additive frequencies whose phases at every original position have centered modulus at most \(\rho/4\). The fixed-arc inequality gives its uniform density \(\mu(B)\ge c_n(y)^{C_\rho}=\exp(-o(n))\), since \(c_n(y)\ge1/|S_n(y)|\). The normalized autocorrelation \(\phi=1_B*1_{-B}/\mu(B)\), using probability-normalized convolution, takes values between zero and one. It is supported on \(B-B\), where every phase lies in \(I\) (choose the slightly smaller radius \(\rho/5\) to avoid either endpoint). Its additive Fourier coefficient one-norm is \(\phi(0)=1\) by positivity and its mean is \(\mu(B)\). The incomplete exponential sum bound gives mean at least \(\mu(B)-O_\kappa(p^{-\gamma})\) also on each allowed sampling window. This proves (3). [Fixed-arc inequality, (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-fair-binary-collision-mass-stays-away-from-the-fourier-zeros.md)

## Testing every position in a class

There is a stronger conclusion at \(Q=C F(n)\ln n\) with \(C\) an absolute sufficiently large constant. At every good stride as above, prescribe any individual arc \(I_j\) on each tested site of one class, of lengths \(\rho_j\ge\rho_*>0\). For every such assignment,
\[
 \Pr\{uy^j/p\in I_j\ {\rm for\ all}\ j\in J\}
   =\left(1+O_{\rho_*}(b/n^2)+O_\kappa(p^{-\gamma/2})\right)
                      \prod_{j\in J}\rho_j.                            \tag{4}
\]
The second error is unnecessary for uniform sampling on the field. This estimates every prescribed rectangle, even one whose measure tends exponentially to zero in \(b\). With a fixed partition of the circle, it gives the product-law likelihood of every assignment of its cells to the sites.

At this stride \(M(\alpha^q)>n^6\sqrt n\) by increasing \(C\). Every nonzero polynomial on the one compressed class with coefficients of modulus at most \(K=n^6\) has Mahler measure at most \(K\sqrt n\). Thus no bounded test can vanish at the native root, and exact sparse transfer proves bounded-digit independence on **every** site. The same property holds when the catalogue has no marked factor.

For the rectangle estimate take \(\tau=n^{-2}\) and degree \(K=n^6\). The Fejér kernel \(H_K\) of integral one has mass \(e\ll1/(K\tau)\) outside centered radius \(\tau\), by its sine quotient formula. Convolve each arc enlarged by \(\tau\) with \(H_K\) and add \(e\) to obtain a nonnegative majorant \(U_j\) of its indicator. Contract the arc by \(\tau\), convolve and subtract \(e\) for a minorant \(L_j\), with the empty and full cases interpreted on the circle. Their integrals are \(\rho_j+O(\tau+e)\) and their Fourier coefficient one-norms are \(O(K)\), uniformly over all arcs. Pointwise the product indicator is at most \(\prod U_j\) and at least
\[
 \prod U_j-\sum_{j\in J}(U_j-L_j)\prod_{i\ne j}U_i.
\]
The lower inequality follows by telescoping from the product of the indicators and using \(0\le1_{I_i}\le U_i\). For the full-field expectation every product of these degree-\(K\) polynomials factorizes exactly by bounded-digit independence. The resulting relative error is \(O_{\rho_*}(b(\tau+e))\) since \(b=O(n/Q)\). On an orbit sampling window add \(O_\kappa((b+1)p^{-\gamma}(C_1 K)^b)\), which relative to \(\rho_*^b\) is \(O_\kappa(p^{-\gamma/2})\) for large \(p\), as \(b\ln n=o(\ln p)\). This proves (4).

Fix now the centered arc of length \(1/3\). Let \(E_a\) require that all sites in class \(a\) fall in this arc, and \(E_{\rm all}=\bigcap_a E_a\). Summing the relative errors in (4) gives
\[
     \prod_{a<q}\Pr(E_a)=(1+o(1))\,3^{-n}.
\]
Along every eligible sequence, at every such good stride and for each allowed frequency law, one has the equivalence
\[
 \frac1n\log\frac{\Pr(E_{\rm all})}{\prod_{a<q}\Pr(E_a)}
       \ \longrightarrow\ \ln 3
       \quad\Longleftrightarrow\quad \log|S_n(y)|=o(n).                \tag{5}
\]
Here the logarithm of probability zero is \(-\infty\). In the small-support direction the proof of (3) already bounds \(\Pr(E_{\rm all})\) from below. Conversely, if \(\Pr(E_{\rm all})=\exp(-o(n))\), take a maximum dissociated set \(D\) among the original powers. The positive product \(\prod_{j\in D}(1+t\cos(2\pi uy^j/p))\) has full-field mean one for \(0<t<1\). Its Fourier one-norm is at most \((1+t)^{|D|}\), and it is at least \((1+t/2)^{|D|}\) on \(E_{\rm all}\). For the orbit law choose \(t=t(\kappa)>0\) so small that \(p^{-\gamma}(1+t)^n=o(1)\); its mean is \(1+o(1)\) there too. The assumed probability forces \(|D|=o(n)\). The lexicographically first binary word per endpoint forms a family whose shattered coordinate sets are all dissociated, hence Sauer's bound gives \(|S_n(y)|\le\sum_{j\le |D|}\binom nj=\exp(o(n))\).

In particular (5) diagnoses maximal dependence on the original \(n\) sites even though the law on every single class approximates the product law in relative error on every fixed-alphabet word. Proving a uniform deficit from \(\ln3\) under the high-order prime quantifiers would give the missing fixed exponent.

## Information shared by the classes at typical frequencies

Fix an integer \(L\ge3\) and divide the circle into \(L\) equal half-open arcs. The partition may be rotated separately at every site. Let \(X_j\) be the resulting symbol of \(uy^j/p\) and \(X=(X_j)_{j<n}\). Write \(E=-\ln c_n(y)\). Uniformly for the full-field law and the multiplicative windows in the theorem, at every sufficiently large prime and every \(y\ne0\),
\[
 c_{\kappa,L} r_n(y)-o(1)
     \ \le\ H(X)\ \le\ C_{\kappa,L} E\ln(2n/E)+o(1),                 \tag{6}
\]
where \(r_n(y)\) is the maximum size of a binary dissociated subset of the original positions and all entropies here are in nats. The terms involving \(\kappa\) are needed only for the orbit law. In particular \(H(X)=o(n)\) if and only if \(\log |S_n(y)|=o(n)\).

For the lower bound use the dissociated set in the proof of (5). For any prescribed symbol word rotate each cosine in its Riesz product so that the peak points at the center of its required bin. The constant Fourier coefficient remains one and the coefficient one-norm remains at most \((1+t)^{r_n(y)}\). On that word each factor is at least \(1+t\cos(\pi/L)\). Thus its maximal atom is at most \((1+o(1))(1+t\cos(\pi/L))^{-r_n(y)}\). Shannon entropy dominates min-entropy.

For the upper bound write \(B(\epsilon)\) for the uniform-field set of frequencies whose phases at all sites have centered modulus at most \(\epsilon\). Use a maximal disjoint family of translates of \(B(\epsilon/2)\) in \(\mathbb F_p\). Its size is at most \(1/\mu(B(\epsilon/2))\le \exp(C E\ln(4/\epsilon))\) by the fixed-arc estimate. Every frequency is within \(B(\epsilon)\) of some center, since an uncovered translate could be added. Choose a center for each input. At each site the recorded symbol can differ from its center's symbol only within distance \(\epsilon\) of a fixed bin boundary. Each site has uniform-field probability at most \(2L\epsilon+O(L/p)\) there. The multiplicative-window probability adds at most \(O_{\kappa,L}(p^{-\gamma}\ln p)\) by Bourgain and the geometric-series bound \(O(\ln p)\) for the Fourier coefficient one-norm of any grid arc. Encoding the center, the error indicators, and at most \(L-1\) alternatives on each erroneous site gives an entropy bound
\[
    C E\ln(4/\epsilon)
          +n\bigl(h_2(\delta)+\delta\ln(L-1)\bigr),
\]
with \(\delta\) the average symbol-error probability and \(h_2\) the Bernoulli entropy. Choose \(\epsilon=E/(20Ln)\), using \(E\le n\ln2\) and \(E\ge\ln2\) for a nonzero first site. The additional probability from the sampling law is \(o(n^{-2})\). This proves (6); its converse implication uses the binomial support bound after (5).

Now let \(X_a\) denote the subword in class \(a\bmod q\) at any of the good strides of (4). Each class law assigns **every** possible word probability \((1+o(1))L^{-|J_a|}\). Summing the error bounds of (4) over the classes gives
\[
 \sum_{a<q} H(X_a)=n\ln L-o(1),\qquad
 \sum_{a<q}H(X_a)-H(X)=n\ln L-H(X)-o(1).                             \tag{7}
\]
The difference on the left is the relative entropy of the actual joint law from the product of its class marginals. Thus the ordinary support has subexponential size if and only if this relative entropy is \(n\ln L-o(n)\). This gives a dependence test at typical frequencies as well as the individual survival event in (5).

For a small-support sequence, the chain rule and monotonicity of conditional entropy give \(\sum_a H(X_a\mid (X_b)_{b\ne a})\le H(X)=o(n)\). Since each class has \((1+o(1))n/q\) sites, for a fraction \(1-o(1)\) of the classes the mutual information between that class and the other classes is \((\ln L-o(1))n/q\). This statement permits the other classes to enter jointly and assumes no pairwise independence between them.
