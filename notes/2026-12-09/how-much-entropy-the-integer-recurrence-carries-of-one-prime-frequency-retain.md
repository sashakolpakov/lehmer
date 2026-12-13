# How much entropy the integer recurrence carries of one prime frequency retain

Fix a monic irreducible integer polynomial \(P=\sum_{j=0}^d a_jT^j\), with nonzero constant term and positive logarithmic Mahler measure \(H\). Let \(r\ge1\) satisfy **irreducibility of \(P(T^r)\) over \(\mathbb Q\)**. At any prime \(p\) take any \(x\in\mathbb F_p^\times\) with \(P(x^r)=0\). Constants indexed by \(P\) can depend on the entire polynomial. The statements permit arbitrary multiplicative order and arbitrary \(r\) subject to the irreducibility condition.

Give the individual frequency \(h\in\mathbb F_p\) any probability law. Set \(\theta_i=[hx^i/p]\in[-1/2,1/2)\), using centered representatives modulo one, and record the actual integer carries
\[
 K_i=\sum_{j=0}^d a_j\theta_{i+rj},\qquad 0\le i<N-dr.
\]
Write \(E=\sum_{i<N}\mathbb E\theta_i^2\), and \(\psi(t)=t\ln(e/t)\), with \(\psi(0)=0\). At every \(N\ge C_P(\ln p+r)\),
\[
 \begin{split}
 \operatorname{Ent}(K)&\le C_P N\psi(E/N),\\
 \operatorname{Ent}(h\mid K)&\le C_P\lambda E_\partial+C_P r e^{-c\lambda}
       \qquad(\lambda\ge1),\\
 \operatorname{Ent}(h)&\le C_P N\psi(E/N).                              \tag{1}
 \end{split}
\]
Here \(E_\partial\) sums the same squared phases just over the first \(dr\) sites and the \(dr\) sites starting at \(r(\lfloor N/r\rfloor-d)\), counting overlap twice. In particular the carry record retains all but its displayed conditional entropy of the actual single frequency. The constants in the horizon and estimates are independent of its law.

At the original width \(n=\lceil\log_2 p\rceil\), let \(v_n=-n^{-1}\ln\Pr(S_n=S'_n)\) for two independent ordinary fair binary words evaluated at \(x\). Let \(u_n=\ln(Z_{n-1}/Z_n)\) for the resolvent count \(Z_N=p^{-1}\sum_h\prod_{i<N}(2-\cos(2\pi hx^i/p))^{-1}\). Then
\[
        \psi(v_n)\gg_P {n\over n+r},\qquad
        \psi(u_n)\gg_P {n\over n+r}.                                    \tag{2}
\]
Consequently at all \(r\le Bn\), the original binary word has collision probability at most \(e^{-c_{P,B}n}\), and the last resolvent increment is at least \(c_{P,B}>0\). Reversal gives the same conclusions if \(P(x^{-r})=0\). For \(P=T-2\) or \(T+2\) all \(r\) qualify by Eisenstein. The argument uses a finite prime lattice throughout. Previous estimates using the same lattice slopes control ordinary support and covering at moving radicals. [Moving-radical lattice estimates, (2) and (4)](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md)

## The entropy of an individual carry fiber

Each carry is integral by the modular recurrence, has absolute value at most \(\|P\|_1/2\), and \(\sum_i\Pr(K_i\ne0)\le\sum_i\mathbb E K_i^2\le\|P\|_1^2 E\) by weighted Cauchy–Schwarz. The entropy of its zero indicator and at most \(O_P(1)\) nonzero values, followed by concavity, gives the first line of (1). Equivalently, one can pad the carry vector to \(N\) sites by zeros, apply the binary entropy bound to the mean occupied fraction, and use the trivial constant bound per site when \(E/N\gg_P1\).

Put \(m=\lfloor N/r\rfloor-d\), increasing \(C_P\) so \(m\ge0\). Form the \(r\) initial states \(v_j=(\theta_{j+ar})_{0\le a<d}\), \(0\le j<r\). Conditional on the whole carry record draw two independent frequencies, with initial-state differences \(w_j\). Their corresponding state differences after \(m\) complete lane steps are exactly \(A^m w_j\), where \(A\) is the integral forward companion matrix of \(P\). The monic recurrence gives this assertion also at overlapping boundary blocks.

Choose a fixed real change of coordinates \(S\) in which \(A\) acts as multiplication by \(\alpha\) in each real root coordinate or complex root pair, using two real coordinates for a pair. This is possible since \(P\) is separable. In lane \(j\) multiply this root coordinate of \(S w_j\) by
\[
              |\alpha|^{-j/r}\max(1,|\alpha|)^m .
\]
Call the full block transformation \(L\). For \(|\alpha|\le1\) use the initial state in estimating the resulting length, and for \(|\alpha|>1\) use the terminal state, where the extra factor is a rotation or sign. Conditional independence gives the two copies the same unconditioned marginal law. Consequently \(\mathbb E\|Lw\|^2\le C_P E_\partial\).

Order the \(dr\) coordinates by their physical exponents, with the permutation into lanes implicit. The initial differences belong to
\(\Gamma_0=\mathbb Z^{dr}+\mathbb Z(1,x,\ldots,x^{dr-1})/p\) of determinant \(1/p\). In \(\Gamma=L\Gamma_0\),
\[
              \ln\det\Gamma\ \ge NH-\ln p-C_Pr .
\]
Indeed row scaling contributes \(mrH-(r-1)\ln|a_0|/2\), the change of coordinates contributes \(r\ln|\det S|\), and \(N-mr<(d+1)r\). The shift on states sends \((v_0,\ldots,v_{r-1})\) to \((v_1,\ldots,v_{r-1},Av_0)\). It preserves \(\Gamma_0\) because it acts on the generating modular vector by \(x\). Its characteristic polynomial \(P(T^r)\) follows from the companion recurrence on the \(dr\) consecutive sites. In the coordinates \(L\) its Euclidean norm is \(\max_\alpha|\alpha|^{1/r}\). Each root block is a cyclic permutation times this root's own radius to the power \(1/r\) and an isometry. The irreducible-shift slope bound therefore puts the least log-determinant per rank of any nonzero sublattice of \(\Gamma\) at least \((NH-\ln p)/(dr)-C_P\). Indeed adjacent slopes differ by at most the logarithm of the shift norm, and their mean is \(\ln\det\Gamma/(dr)\). Our choice of horizon makes \(\Gamma\) weakly stable, meaning all its nonzero sublattices have determinant at least one. [Irreducible-shift slope proof](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md)

Given the carry word and one reference frequency in its fiber, the map from a possible other frequency to \(Lw\in\Gamma\) is injective by the site at exponent zero. Compare its conditional probability to the normalized lattice Gaussian proportional to \(e^{-\lambda\|z\|^2}\). The weakly stable Gaussian bound gives log normalizing constant at most \(-dr\ln(1-e^{-\lambda/(2\pi e)})\). Nonnegativity of relative entropy bounds the conditional entropy by this log constant plus \(\lambda\) times the conditional mean squared distance. Averaging over the carry and the independent reference gives the middle inequality of (1). Taking \(\lambda=C\ln(eN/E)\) with sufficiently large absolute \(C\), using \(E_\partial\le2E\), proves the last inequality. When \(E=0\), the first site forces \(h=0\). [Gaussian mass bound for weakly stable lattices](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber)

## Applying the entropy bound to the two actual frequency laws

For either factor \(f(t)=\cos^2(\pi t)\) or \(f(t)=(2-\cos(2\pi t))^{-1}\) let \(\chi_N=\prod_{i<N}f(\theta_i)\), normalize \(\chi_N\) against uniform frequency to make a probability \(\nu_N\), and write \(J_N=-\ln(p^{-1}\sum_h\chi_N(h))\). Under \(\nu_N\), nonnegativity of relative entropy with respect to the uniform law gives \(\mathbb E[-\ln\chi_N]\le J_N\), and \(\operatorname{Ent}(h)\ge\ln p-J_N\) by the largest possible atom. Both factors satisfy \(-\ln f(t)\ge c[t]^2\). Thus \(E\le C J_N\). At a horizon \(N=\lceil C_P(\ln p+r)\rceil\), inequality (1) implies
\[
       \ln p\le J_N+C_P N\psi(E/N).                                     \tag{3}
\]

For ordinary binary digits, Fourier inversion identifies \(e^{-J_N}\) with the true independent-word collision probability. Concatenate independent shorter differences returning to zero and use monotonicity under deleting final factors. This gives \(J_N\le\lceil N/n\rceil n v_n\). Substitution into (3) gives (2), using monotonicity of \(\psi\) on \([0,1]\) for small \(v_n\) and its constant lower bound elsewhere in \([0,\ln2]\).

For the resolvent, the zero digit at every site has probability \(1/\sqrt3\) in its integer Fourier law. Thus \(J_n\le n\ln\sqrt3\), and decreasing last increments give \(J_N\le n\ln\sqrt3+(N-n)u_n\). Moreover under \(\nu_N\) each site satisfies \(\mathbb E[1-\cos(2\pi\theta_i)]\le e^{u_n}-1\) once \(N\ge2n\). To see this, take a consecutive width-\(n\) window with the site as either endpoint. In its own tilted law the expectation is exactly \(e^{u_n}-1\), by deleting that factor. Adding the other factors can only increase the cosine expectation by the positive cosine-covariance inequality. Therefore \(E\ll Nu_n\). Using \(n\ln\sqrt3/\ln p\to\log_2\sqrt3<1\) in (3) yields (2) at large primes. At any of the finitely many smaller primes \(u_n>0\), since all factors are positive and every nonzero frequency has terminal factor strictly below one. Decreasing constants handles those primes too. [Resolvent monotonicity and the cosine-covariance inequality](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md)

## Keeping the original carry word for every exponent of a fixed source

With the fixed-source Kummer degree bound, **(1) and (2) hold for every \(r\ge1\)** under the other standing hypotheses, with constants depending only on \(P\). In particular \(K\) in (1) still records the originally specified polynomial \(P\) at stride \(r\), even when that relation has several rational factors.

Every irreducible factor of \(P(T^r)\) is \(Q(T^g)\), irreducible as displayed, where \(g\mid r\), \(r/g\ll_P1\), and \(Q\) belongs to a fixed finite list of monic integer polynomials of positive logarithmic Mahler measure. Indeed for a root \(\beta\) of \(P\) and \(\gamma^r=\beta\), the degree \(g\) of \(\gamma\) over \(\mathbb Q(\beta,\zeta_r)\) satisfies \(g\gg_P r\) by the rank-one Kummer bound for a nontorsion algebraic number. The Galois action over that field is through \(\mu_g\), so \(\eta=\gamma^g\) belongs to it. There are finitely many possible \(\eta\) since \(\eta^{r/g}=\beta\); their minimal polynomials are the \(Q\). The degree of \(\gamma\) over \(\mathbb Q(\eta)\) is both at least \(g\) by the tower and at most \(g\) by its binomial. These steps apply to algebraic integers with any nonzero constant term. Monicity ensures a prime root \(x\) belongs to at least one reduced branch at every prime, including ramified primes. [Full factor lemma, (6)](where-radicals-of-one-unit-first-hit-the-prescribed-half.md) · [Perucca and Sgobba, uniform Kummer degree bound](https://orbilu.uni.lu/handle/10993/35969)

Choose one such branch and factor \(P(T^{r/g})=Q(T)B(T)\) in \(\mathbb Z[T]\); monic division is exact, as is seen by substituting \(T^g\) in the remainder. Put \(a=\deg Q\), \(b=\deg B\), so \(g(a+b)=dr\). Truncate to \(N_0=r\lfloor N/r\rfloor\). Let \(D_i=\sum_j Q_j\theta_{i+gj}\) on this truncated word, so the \(D_i\) are integers. For \(i<N_0-dr\), \(K_i=\sum_j B_jD_{i+gj}\). Given \(K\), the \(gb\) integers \(D_i\) at \(i<gb\) now determine all \(D_i\) up to \(i<N_0-ga\) by the monic recurrence for \(B\). The initial group uses only phases with indices below \(dr\), and its sum of expected squares is at most \(\|Q\|_1^2\sum_{i<dr}\mathbb E\theta_i^2\). Its entropy is at most this last quantity times \(\lambda\) plus \(O_P(r e^{-\lambda})\), by comparison in each integer coordinate with weights \(e^{-\lambda j^2}\).

The chain rule bounds \(\operatorname{Ent}(h\mid K)\) by this initial-group entropy plus \(\operatorname{Ent}(h\mid (D_i)_{i<N_0-ga})\). Apply the irreducible case to \(Q(T^g)\) at \(N_0\), increasing \(C_P\) to handle all finitely many branches. Because \(g\mid r\), the branch's boundary phases occupy only the first and last \(ga\) sites of \([0,N_0)\), included in the two groups defining \(E_\partial\). This proves the middle bound of (1) for the given \(P\)-carry record. The other conclusions follow as before.
