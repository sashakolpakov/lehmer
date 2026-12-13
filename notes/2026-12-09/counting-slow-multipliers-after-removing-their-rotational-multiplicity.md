# Counting slow multipliers after removing their rotational multiplicity

At the designated split prime for binary width \(n\), let \(E_n(\delta)\) consist of the multipliers \(y\) of order greater than \(2n^2\) at which the binary subset sums on the first \(n\) powers have size at most \(2^{\delta n}\), with \(0<\delta<1\). Every such \(y\) is a root of a nonzero signed word. Divide out its initial power of \(T\) and factor it over the rationals. Exactly one monic irreducible factor \(P_y\) vanishes at \(y\) modulo the designated prime. This factor is independent of the chosen collision because distinct factors in the defining catalogue have disjoint reductions. The constant coefficient is a unit. Let \(g_y\) be the gcd of its positive exponents with nonzero coefficient. This is the size of the group of rotations by complex roots of unity preserving the full root set of \(P_y\). Write

\[
                 Z_n(\delta)=\sum_{y\in E_n(\delta)}g_y^{-2}.
\]

Lehmer's conjecture is equivalent to the existence of a fixed \(0<\delta<1\) for which

\[
                  \liminf_{n\to\infty} Z_n(\delta)/\ln n<\infty.       \tag{1}
\]

Moreover, at any fixed \(\delta<1\), the contribution from the full division hull of any fixed finitely generated group of algebraic units is \(O(\ln n)\), even with all root-of-unity twists, rational powers and products allowed. The corresponding unweighted count in such a hull is \(O(n^2)\). These estimates apply to reductions of the *native slow roots* in the hull at a fixed place over the split prime. An unrestricted power equation imposed only after reduction would instead admit every element of the finite multiplicative group. [Designated finite group and the unweighted quadratic test](a-quadratic-count-of-slow-multipliers-in-one-split-cyclic-group.md)

## Why an unbounded coefficient would be forced

If Lehmer holds, the uniform native binary entropy lower bound and the exact splitting construction make \(E_n(\delta)\) empty for a sufficiently small absolute \(\delta>0\). In the converse direction choose an algebraic unit of arbitrarily small positive logarithmic Mahler measure. In its rational multiplicative line modulo torsion there is a unit \(\eta\) primitive modulo torsion in the units of \(K=\mathbb Q(\eta)\), whose every positive power generates \(K\) and whose measure is no larger. To recall the descent, take the power of the given unit that identifies precisely its conjugates with torsion quotients. Its field is unchanged by further powers. Divide its exponent vector by its content in that field's unit lattice. The resulting \(\eta\) and each nonzero power generate the field, and the norm argument in the reference makes the original logarithmic measure a positive integral multiple of the new one. Northcott's theorem now gives such \(\eta\) of arbitrarily large degree \(d\) satisfying \(0<\ln M(\eta)<\delta\ln2\), at every fixed \(\delta>0\) under failure of Lehmer. [Primitive stable unit and norm identity](../../solved-conjectures/research/lehmer-mahler-measure/real-signs-and-mahler-measures-in-a-division-hull.md)

The minimal polynomial \(P\) of \(\eta\) has exponent gcd one. Otherwise \(\eta^g\) has smaller degree for some \(g>1\). For every \(b\), \(P(T^b)\) is irreducible. Indeed the relative norm of \(\beta^b=\eta\) shows that \(b\) divides \([K(\beta):K]\) by primitivity. All \(db\) conjugates of these roots have the label with \(g_y=b\). For some \(c=c(\eta,\delta)>0\), all are slow at every sufficiently large width \(n\) and every \(1\le b\le cn\), by splitting the word into \(b\) residue classes and using the fixed-unit bound \(\ln|S_j(\eta)|\le j\ln M(\eta)+O_\eta(\ln(2j))\) in each. They reduce distinctly at the designated prime and all have order greater than \(2n^2\). Thus

\[
          Z_n(\delta)\ \ge\ d\sum_{b\le cn}\frac1b
                        =d\ln n+O_{\eta,\delta}(1).
\]

The onset and the cutoff \(c\) depend on the individual unit. The coefficient \(d\) survives that dependence. Taking the width limit first and then allowing arbitrarily large fixed \(d\) proves that the normalized count tends to infinity under failure, which proves (1).

## Finitely many polynomials in a fixed division hull

Let \(\Gamma\) be generated modulo torsion by multiplicatively independent units \(\alpha_1,\ldots,\alpha_r\) in a number field \(K\) of degree \(d_K\). The rank-zero case contributes nothing. In the full division hull each nontorsion \(\beta\) has a presentation

\[
       \beta^b=\zeta\prod_i\alpha_i^{a_i},\qquad b\ge1,\quad
       \gcd(b,a_1,\ldots,a_r)=1,\quad \operatorname{ord}(\zeta)=m.
\]

Put \(L=K(\mu_{bm})\). The Kummer group obtained by taking the \(b\)-th roots of all generators over \(L\) has index at most a fixed \(C_\Gamma\) in \((\mathbb Z/b)^r\). The character defined by the exponent vector maps the latter group onto \(\mathbb Z/b\). Its restriction to the Kummer group therefore has image of size \(e\ge b/C_\Gamma\). Since \(L\) contains a \(b\)-th root of \(\zeta\), the conjugates of \(\beta\) over \(L\) form exactly \(\beta\mu_e\). Conjugating by every rational embedding shows that the entire rational conjugacy class is invariant under \(\mu_e\). Hence \(e\) divides the exponent gcd \(g\) of its minimal polynomial. [Perucca, Sgobba and Tronto, uniform Kummer degree bound](https://orbilu.uni.lu/bitstream/10993/42470/1/PST-Kummer-degree.pdf)

The field \(K(\beta)\) contains \(\zeta\). Over \(K(\zeta)\) its degree is at least \(e\), by extension to \(L\). Consequently

\[
    \frac{b\varphi(m)}{C_\Gamma d_K}
          \le [\mathbb Q(\beta):\mathbb Q]\le b d_K\varphi(m).
\]

The absolute logarithmic height satisfies \(b h(\beta)=h(\prod_i\alpha_i^{a_i})\gg_\Gamma\max_i|a_i|\). This follows from the logarithmic embedding of the unit group as a lattice and norm equivalence on the span of these independent lattice vectors. In particular

\[
                 \ln M(\beta)\gg_\Gamma\varphi(m)\max_i|a_i|.
\]

A bound on \(\ln M(\beta)\) bounds \(m\) because the exponent vector is nonzero. Writing its minimal polynomial as \(P_0(T^g)\), we obtain
\(\deg P_0\le C_\Gamma d_K\varphi(m)\) and \(M(P_0)=M(\beta)\). There are only finitely many monic integral \(P_0\) at those bounds. This proves the polynomial finiteness statement at every fixed measure ceiling, with unrestricted denominators and torsion orders.

For application to \(E_n(\delta)\), the support bound at even one width gives binary Shannon entropy rate at most \(\delta\ln2\) by subadditivity. This forces a bounded Mahler measure for every fixed \(\delta<1\). In the Gaussian inequality for the binary walk one has a lower bound by \(h_{\rm diff}(t M X+G)-h_{\rm diff}(t X+G)\), where \(X\) is a fair sign and \(G\) is standard Gaussian independent of it. Take \(t=M^{-1/2}\). As \(M\to\infty\) the first Gaussian observation distinguishes the two signs with probability tending to one, while the mutual information of the second tends to zero by the Gaussian variance bound. Their difference tends to \(\ln2\). This uses the inequality for arbitrary complex algebraic parameters. [Binary entropy bound, equation (2.8)](https://www.imo.universite-paris-saclay.fr/~emmanuel.breuillard/EntropyBernoulli.pdf)

For each possible \(P_0\) of degree \(d_0\), at most \(g d_0\) field points come from \(P_0(T^g)\), and \(g d_0<n\) since the polynomial divides a nonzero width-\(n\) word. Its total contribution is at most \(d_0\sum_{g<n/d_0}1/g\) to the weighted count and at most \(d_0\sum_{g<n/d_0}g\) to the unweighted count. Summing the finite list proves the claimed orders. The constants may grow with the generators of \(\Gamma\). Establishing (1) when all groups and all irreducible factors are admitted remains open.

## One radius of a finite permutation determinant

Choose a generator \(a\) of \(\mathbb F_{p_n}^\times\). On each slow label with exponent gcd \(g\), act by \(y\mapsto a^{(p_n-1)/g}y\), and let \(U_n\) be its permutation matrix on the union of the slow labels. All \(g\)-th roots of unity lie in the prime field since \(g<n\) and the order polynomials split there. All conjugates of a slow root have the same native binary partition and high order after reduction. Thus this permutation has \(d_0\) cycles of length \(g\) for each slow label \(P_0(T^g)\). Its characteristic polynomial is independent of the chosen generator. For \(0<s<1\) put \(D_n(s)=\det(I-sU_n)>0\). Each cycle contributes \(1-s^g\), whence

\[
   Z_n(\delta)=\frac{1}{\zeta(2)}\int_0^1 -\ln D_n(s)\,\frac{ds}{s}.
\]

For one cycle the integral equals \(\zeta(2)/g\) by expanding the logarithm. It converges as an ordinary improper integral at each finite width. The growth with width comes from cycles of increasing lengths.

In fact it suffices to bound the determinant at **one radius per width**. Fix any \(t_n\downarrow0\) such that \(nt_n\to\infty\), for example \(t_n=n^{-1/2}\). Lehmer is equivalent to the existence of a fixed \(\delta>0\), \(\delta<1\), such that

\[
        \liminf_{n\to\infty} -t_n\ln D_n(e^{-t_n})<\infty.            \tag{2}
\]

Indeed the stable primitive unit above contributes at least \(d\) cycles of each length through \(cn\). With \(f(x)=-\ln(1-e^{-x})\), decreasing and integrable, its contribution to (2) is at least
\[
             d\,t_n\sum_{b\le cn} f(t_n b)\ \longrightarrow d\int_0^\infty f(x)\,dx=d\zeta(2)
\]
in the sense of a lower limit. This remains true however small the cutoff \(c>0\) of that particular unit. A failure would give arbitrarily large \(d\). Under Lehmer the determinant equals one at a sufficiently small threshold. The operator in (2) acts on the slow multipliers themselves.

## The exact coefficient in a division hull

For each of the finitely many possible \(P_0\), choose one root \(z\) and let \(m_0\) be the number of its conjugates in the given hull. Put \(h_s(z)=\inf_{j\ge1}j^{-1}\ln|S_j(z)|\), the limit by subadditivity. Let \(a(P_0)\) be the natural density of the integers \(g\ge1\) for which \(P_0(T^g)\) is irreducible. This set is periodic with positive density. Indeed by the binomial irreducibility criterion over \(\mathbb Q(z)\) one excludes multiples of each prime \(\ell\) such that \(z\) is an \(\ell\)-th power in that field, and also multiples of four if \(z\in-4\mathbb Q(z)^4\). Only finitely many primes occur by the unit lattice. Irreducibility over \(\mathbb Q(z)\) of \(T^g-z\) is equivalent by degrees to the indicated composition being irreducible. [Binomial criterion, Chapter VI §9, Theorem 9.1](https://doi.org/10.1007/978-1-4613-0041-0)

If \(h_s(z)<\delta\ln2\), every admissible \(g\le c_{P_0}n\) contributes all \(m_0\) cycles in the hull for some fixed positive \(c_{P_0}\). If \(h_s(z)\ge\delta\ln2\) there are no cycles. For strict inequality in this latter direction this follows from the independent lanes. At equality, every finite \(j\) satisfies \(\ln|S_j(z)|>j h_s(z)\) when \(h_s(z)<\ln2\). Otherwise subadditivity makes the \(j\)-block concatenation injective on tuples of block endpoints at every number of blocks. A signed return exists since \(h_s(z)<\ln2\). Normalize its first nonzero coefficient to position zero, then shift it to position \(j-1\). Its first block has a nonzero signed endpoint, contradicting injectivity. For \(g>n\) the full binary list is independent. Therefore, putting \(L=\sum_{P_0:\ h_s(z)<\delta\ln2}m_0 a(P_0)\), we have

\[
            Z_{n,\Gamma}=L\ln n+O_{\Gamma,\delta}(1),\qquad
            -t_n\ln D_{n,\Gamma}(e^{-t_n})\longrightarrow L\zeta(2).
\]

Here the restriction retains the native roots in the hull, which are closed under multiplication by roots of unity. For the first formula the harmonic sum on a periodic set through \(cn\) is \(a(P_0)\ln n+O(1)\), and the portion between \(cn\) and \(n\) contributes \(O(1)\). For the second, the corresponding Riemann sum on each allowed residue class tends to its share of \(\int f\), and the tail beyond \(cn\) tends to zero since \(nt_n\to\infty\). This gives the entire finite-hull contribution to the determinant in (2).

The same finite-core results apply to the full division hull of the units of **any field with the Bogomolov property**, including fields of infinite multiplicative rank. Such a field \(F\) has \(h(z)\ge c_F>0\) for its nontorsion elements. If \(\beta^a\in F\) is nontorsion, the stable primitive representative \(\eta\) above belongs to \(\mathbb Q(\beta^{aN})\subseteq F\) for a suitable \(N\), and \(\ln M(\eta)\le\ln M(\beta)\). At the fixed measure ceiling \(H\) from the binary entropy bound this gives \([\mathbb Q(\eta):\mathbb Q]\le H/c_F\). Northcott supplies a finite list of possible \(\eta\). Every relevant \(\beta\) lies on the division line of its \(\eta\), and the entire lines belong to the original division hull. Take the finitely generated group generated by this list and apply the preceding argument. For a concrete example one may take the compositum of all number fields of degree at most a fixed \(D\). It is Galois and at a fixed rational prime embeds into the finite compositum of all local extensions of degree at most \(D\), so the finite-local-degree height theorem applies. [Bombieri and Zannier on heights in infinite extensions](https://www.bdim.eu/item?id=RLIN_2001_9_12_1_5_0)

## The unrestricted limits and a single cycle length

For fixed \(\delta\), take \(\mathcal C_\delta\) to be all monic irreducible polynomials of nontorsion units with exponent gcd one and \(h_s(P)<\delta\ln2\). The strict finite-width inequality and independent-lane calculation above show that every observed cycle comes from this list. Define \(L_\delta=\sum_{P\in\mathcal C_\delta}(\deg P)a(P)\), allowing infinity. Without a field restriction,

\[
      \lim_{n\to\infty}\frac{Z_n(\delta)}{\ln n}=L_\delta,\qquad
      \lim_{n\to\infty}-t_n\ln D_n(e^{-t_n})=\zeta(2)L_\delta.          \tag{3}
\]

A finite list gives the preceding asymptotics, with \(m_0=\deg P\). An infinite list gives divergence. To see why its weights cannot be summable, the entropy bound puts \(\ln M(P)\le H_\delta\) on the list. Write a root \(z\) as a primitive unit \(w\) to the power \(I\) times torsion in its own field, of degree \(d\). Dimitrov's house bound gives \(h(w)\ge(\ln2)/(4d^2)\) by applying it to \(w\) in degree at most \(d\). Hence \(I\le4H_\delta d/\ln2\). All exponents coprime to \(2I\) are admissible, so \(a(P)\ge1/(2I)\). Thus \(d\,a(P)\) is bounded below by a positive constant depending only on \(\delta\). Positivity gives divergence in (3) by applying the finite-list lower bound before increasing the list. [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545)

One can instead read the number of cycles at a single length. Let \(q_n\) be primes tending to infinity with \(q_n=o(n)\). The number of cycles of length exactly \(q_n\) converges in the extended nonnegative integers to
\[
                        \sum_{P\in\mathcal C_\delta}\deg P .            \tag{4}
\]
For each fixed member every sufficiently large \(q_n\) is admissible and below its fixed multiple of \(n\). It then contributes exactly \(\deg P\) such cycles. No polynomial outside the list contributes. If the list is finite, the count is eventually exactly constant. If the list is infinite, use an arbitrary finite sublist and take \(n\) large enough for every one of its members. The same conclusion holds for the number of fixed points of \(U_n\), by taking the length identically one, which is always admissible. Thus bounding the number of slow field points with trivial rotational stabilizer along an unbounded sequence of widths would already prove Lehmer. A family of five-term polynomials gives \(\gg_\delta n^3\) such fixed points when \(\delta\ln2>\pi^{-1}\int_0^{\pi/3}\operatorname{arcosh}(1/2+\cos t)\,dt\). Each selected irreducible factor has a unique conjugate of maximum modulus, forcing exponent gcd one. [Five-term construction and count](a-logarithmic-gain-in-the-split-prime-count-from-several-degrees.md)

## Reading the rotations using only the cyclic group

The partition and rotation test used here can be computed by addition and multiplication in the designated finite field, without factoring a lifting polynomial. For each slow \(y\) record the integer coefficient lists in \([-3^n,3^n]^n\) whose linear combination of \(1,y,\ldots,y^{n-1}\) vanishes in the additive group. Partition the slow multipliers by equality of these records. For all sufficiently large \(n\) the parts are precisely the individual rational conjugacy classes after reduction.

Indeed the minimal polynomial \(P\) of a native root \(\beta\) above \(y\) divides a signed word. Thus \(d=\deg P<n\), \(M(P)\le\sqrt n\) by the circle \(L^2\) bound, and every coefficient of \(P\) is at most \(2^d\sqrt n<3^n\) in absolute value. For each tested coefficient list \(A\), if \(A(\beta)\ne0\) its absolute norm has logarithm at most
\[
               d\ln(n3^n)+n\ln M(P)\le(\ln3+o(1))n^2 .
\]
The designated prime is one modulo \(\operatorname{lcm}(1,\ldots,2n^2)\), hence \(\ln p_n\ge(2-o(1))n^2\). Such a norm therefore cannot vanish modulo \(p_n\). This proves that every recorded relation holds natively, and that all conjugates have the same record. The record includes \(P\) itself, so it cannot contain any field point from another conjugacy class.

For a part \(A\), compute its multiplicative stabilizer \(\{v:vA=A\}\) in the prime field. Its size is exactly \(g\). The monic polynomial with roots \(A\) is \(P\bmod p_n\), with all coefficients of the same zero pattern as over the integers. Invariance under \(v\) forces \(v^d=1\) by the nonzero constant term, then \(v^j=1\) at every nonzero coefficient; conversely these conditions suffice. Every \(g\)-th root of unity is in the field. This proves the claim. In particular, (4) at length one asks only for the number of slow points whose part has no multiplicative symmetry beyond the identity. The finite procedure may require exponentially large coefficient ranges. No computational efficiency is assumed.
