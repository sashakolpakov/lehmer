# A single radius from the original binary partitions

At width \(n\) use the designated split prime \(p_n\). Let \(E_n(\delta)\) be all \(y\in\mathbb F_{p_n}^\times\) of multiplicative order greater than \(2n^2\) for which the first \(n\) powers give at most \(2^{\delta n}\) distinct binary subset sums. Fix \(0<\delta<1\). Partition \(E_n(\delta)\) according to which pairs of **labeled binary words** have equal sums. For each part \(A\) put \(G_A=\{v\in\mathbb F_{p_n}^\times:vA=A\}\). Count the field points in parts with trivial stabilizer by \(B_n(\delta)\).

Lehmer's conjecture is equivalent to a uniform bound on \(B_n(\delta)\) along an unbounded sequence of widths, for some fixed \(\delta>0\). One can also use a determinant. Let \(V_n\) act on each part by a generator of \(G_A\). For every sequence \(t_n\to0\) with \(nt_n\to\infty\), define

\[
 \mathcal D_n(\delta)=-t_n\ln\det(I-e^{-t_n}V_n),\qquad
 \mathcal I_n(\delta)=\frac1{\ln n}\sum_A\frac{|A|}{|G_A|^2}.
\]

Bounded lower limit of **either** statistic at some fixed positive threshold is equivalent to Lehmer. These tests on the designated group use the original binary sums and the multiplicative action on their partition classes. The separate calculation using wider integer coefficients resolves the individual irreducible polynomials and gives their exact spectral weights. [Designated group and its binary lifting property](a-quadratic-count-of-slow-multipliers-in-one-split-cyclic-group.md) · [Full polynomial labels and exact weights](counting-slow-multipliers-after-removing-their-rotational-multiplicity.md)

## What a rotation forces on a binary collision

A signed return is a difference of two binary words with the same endpoint. Call a nonempty return indecomposable when no nonempty proper subset of its signed terms sums to zero. Its spacing is the gcd of all differences of occupied indices. For a fixed infinite geometric list admitting a return, let \(k\) be the gcd of the spacings of all its indecomposable returns. Finitely many such returns suffice to certify this integer. Every signed relation is a disjoint union of indecomposable ones. Consequently every equality splits separately on the residue classes modulo \(k\). The binary list at the \(k\)-th power has gcd one, by dividing exponents in the original indecomposable relations by \(k\) after translating. At widths \(kj\), the original support is the product of \(k\) copies of the length-\(j\) support at the \(k\)-th power. The two lists have the same asymptotic logarithmic support per site. [Earlier finite-width stride decomposition](../../solved-conjectures/research/lehmer-mahler-measure/multiplicative-relations-between-multipliers-with-the-same-binary-partition.md#a-primitive-multiplier-at-the-same-prime)

At a prime, write \(g=|G_A|\). Every return at \(y\in A\) vanishes at \(v y\) for **all** \(v\in G_A\). Taking the \(g\)-point finite Fourier transform over this subgroup shows that the sum in each index residue class modulo \(g\) vanishes separately at \(y\). An indecomposable return must therefore have spacing divisible by \(g\).

Consider a fixed nontorsion unit \(z\) of degree \(d\) whose intrinsic spacing gcd is one and whose binary support has limiting logarithmic growth strictly below \(\delta\ln2\). There is \(c_z>0\) such that, for every \(b\le c_z n\), all \(db\) native points with \(\beta^b\) a conjugate of \(z\) are slow. Split the sites into \(b\) lanes of growing or sufficiently large fixed length. Reduce \(c_z\) so that the fixed finite returns witnessing gcd one, dilated by \(b\), all fit. Each dilated indecomposable return stays indecomposable because it uses only indices in a single lane. The split-prime construction preserves that entire binary partition and sends these points to distinct high-order multipliers. Hence \(g\mid b\) in every binary part containing any one of these roots, even if some other irreducible polynomial has the same binary partition. In particular at \(b=1\) every one of the \(d\) field points is counted by \(B_n(\delta)\). The sets from different \(b\)'s are disjoint because their positive absolute logarithmic heights are \(h(z)/b\).

Each point lying on a cycle of length \(g\) contributes \(t_n f(t_n g)/g\) to \(\mathcal D_n\), where \(f(s)=-\ln(1-e^{-s})\). This decreases with \(g\), so the above points give
\[
 \liminf B_n\ge d,\qquad
 \liminf\mathcal I_n\ge d,\qquad
 \liminf\mathcal D_n\ge d\int_0^\infty f(s)\,ds=d\zeta(2).
\]
The latter two inequalities use \(\sum_{b\le c_z n}1/b=\ln n+O_z(1)\) and the Riemann sum at mesh \(t_n\). The determinant is a real positive finite product; the choice of generator in each part has no effect.

If Lehmer fails, take units of arbitrarily small positive logarithmic measure, and pass to a stable primitive unit \(\eta\) on each division line with no larger measure, as in the [stable-unit descent](../../solved-conjectures/research/lehmer-mahler-measure/real-signs-and-mahler-measures-in-a-division-hull.md). Each \(\eta\) has binary support exponent at most \(\ln M(\eta)\). Pass to its \(k\)-th power as above. The resulting binary-primitive \(z\) has the same support exponent and still has degree \(\deg\eta\), since every positive power of \(\eta\) generates its field. These degrees are unbounded by Northcott. Conversely under Lehmer the exact native binary growth bound makes \(E_n(\delta)\) empty for a sufficiently small positive \(\delta\). This proves all three equivalences.

## An explicit gap from a bound on any of the three counts

Set \(s=\min(\delta\ln2,\tfrac12\ln3)\). Fix a stable unit \(\eta\) of degree \(d\), put \(H=\ln M(\eta)>0\), and let \(J=\lceil s/H\rceil-1\). For every \(1\le j\le J\), the intrinsic binary gcd of \(\eta^j\) is already one. In fact if \(k\ge2\) split every return, its support exponent would equal that of \(\eta^{jk}\). The native binary atom bound gives the latter exponent at least \(I(jkH)\), since this power has the same degree and logarithmic measure \(jkH\). The explicit increasing function \(I(v)=u\operatorname{arctanh}(u)-v\), \(u=\sqrt{1-e^{-2v}}\), satisfies \(I(2v)>v\) for \(0<v\le\tfrac12\ln3\). This contradicts the upper bound \(jH\) at \(\eta^j\). Here a stable unit means that every positive power generates the same field. [Atom inequality and the inequality at twice the measure](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For these \(j\), only use denominators coprime to \(j\). Different reduced fractions \(j/b\) give roots of different absolute heights, and the \(d\) conjugates at a fixed \(j\) are distinct. Use a fixed sufficiently small cutoff for this finite list before letting \(n\) tend to infinity. Harmonic summation and Riemann summation on reduced residue classes give the simultaneous lower bounds
\[
 \liminf B_n\ge dJ,\qquad
 \liminf\mathcal I_n\ge d\sum_{j=1}^J\frac{\varphi(j)}j,\qquad
 \liminf\mathcal D_n\ge \zeta(2)d\sum_{j=1}^J\frac{\varphi(j)}j .
\]
The last two retain the leading density \(6/\pi^2\) of coprime pairs as \(J\to\infty\). Each sum is at least \(J/2\): use \(\varphi(j)/j\ge1-\sum_{\ell\mid j,\ \ell\ {\rm prime}}1/\ell\) and \(\sum_{\ell\ {\rm prime}}1/\ell^2\le1/4+\sum_{k\ge3,\ k\ {\rm odd}}1/k^2<1/2\).

For example, if \(B=\liminf_n B_n(\delta)<\infty\), **every** nontorsion algebraic unit has logarithmic measure at least
\[
                 \min\!\left(s,\sqrt{\frac{s\ln2}{8B}}\right)
\]
with the value \(s\) when \(B=0\). Indeed descend to a stable unit of no larger positive measure. For \(H<s\), \(J\ge s/(2H)\), while the house bound gives \(dH\ge(\ln2)/4\). The displayed estimate follows. Replacing \(B\) by \(2\liminf\mathcal I_n\) or \(2\liminf\mathcal D_n/\zeta(2)\) gives valid analogous lower bounds. None of these global bounds on the counts is currently proved.

## A count using only the positions of the minimal collisions

There is a smaller test. Count just the slow points for which the gcd of the spacings of all indecomposable binary returns at width \(n\) equals one. Denote that count by \(J_n(\delta)\). Every one is counted by \(B_n\), by the Fourier argument. The lower bound \(dJ\) and the explicit gap above hold for \(\liminf J_n\) as well, since the witnesses at \(b=1\) have spacing gcd one.

In fact \(J_n(\delta)\) always has an extended integer limit. Let \(\mathcal P_\delta\) be the native conjugacy classes of nontorsion units whose infinite binary spacing gcd is one and whose limiting logarithmic support per site is strictly below \(\delta\ln2\). Then
\[
                  \lim_{n\to\infty} J_n(\delta)
                       =\sum_{P\in\mathcal P_\delta}\deg P .
\]
Each observed mark has a unique native label at this prime. Its global spacing gcd divides its finite-width gcd. Its intrinsic support exponent is strictly below the threshold: if a finite width attained the limiting exponent below \(\ln2\), all concatenations of blocks of that width would be injective on their endpoint tuples, contradicted by shifting a signed return so its first block contains a single nonzero term. Conversely, fix \(P\) in the displayed list. Finitely many returns witness gcd one, and all sufficiently long widths at this unit meet the support bound. All its conjugates then appear in \(J_n\). With a finite list the count is eventually exactly constant. With an infinite list take finite sublists before passing to the width limit.

Thus it would suffice to bound the number of slow multipliers whose minimal returns collectively have relatively prime spacings. This condition and its quantitative implication use just the original binary words. It is possible to test whether a stride \(k\) splits all returns without enumerating minimal ones: compare the full support size with the product of the support sizes of the \(k\) individual lanes. The natural summation map from that Cartesian product onto the full support is bijective exactly at equality. The maximal splitting stride is the spacing gcd. It suffices to test prime strides below \(n\), as any divisor of a splitting stride also splits.

## The binary determinant has an exact limit at small thresholds

Suppose \(\delta\ln2\le\tfrac12\ln3\). With the finite or infinite constants \(L_\delta=\sum_{P\in\mathcal C_\delta}(\deg P)a(P)\) and \(D_\delta=\sum_{P\in\mathcal C_\delta}\deg P\) from the [irreducible polynomial count](counting-slow-multipliers-after-removing-their-rotational-multiplicity.md#the-unrestricted-limits-and-a-single-cycle-length), the binary-record tests themselves satisfy
\[
      B_n(\delta)\longrightarrow D_\delta,\qquad
      \mathcal I_n(\delta)\longrightarrow L_\delta,\qquad
      \mathcal D_n(\delta)\longrightarrow \zeta(2)L_\delta .
\]
In the finite case the first count eventually equals its limit. Here \(\mathcal C_\delta\) consists of the nontorsion irreducible unit polynomials with coefficient exponent gcd one and intrinsic binary support exponent strictly below \(\delta\ln2\). The set \(\mathcal P_\delta\) above uses a gcd of signed-return spacings instead.

First, a fixed nontorsion algebraic unit with intrinsic binary support exponent \(h\le\tfrac12\ln3\) can be distinguished from every nonconjugate nontorsion algebraic unit by its binary partition at a single sufficiently long width depending on the source. Suppose two distinct irreducibles \(P,Q\) had identical infinite records. A signed difference vanishes modulo \(PQ\) exactly when it vanishes at either one. The support exponent modulo \(PQ\) is therefore also \(h\). Put \(m=\min(\ln M(P),\ln M(Q))>0\). Native packing gives \(h\le m\); the binary atom inequality, which applies to the reducible polynomial \(PQ\), gives \(h\ge I(\ln M(P)+\ln M(Q))\ge I(2m)\). For \(m\le\tfrac12\ln3\) this exceeds \(m\); otherwise it exceeds \(\tfrac12\ln3\). This is impossible. To obtain a finite distinguishing width, choose any one nonzero signed return at \(P\). Only its finitely many irreducible factors can share the record. For each nonconjugate nontorsion competitor one binary pair distinguishes them in one of the two directions. Take a width covering all these pairs.

Fix \(P\in\mathcal C_\delta\), let \(d=\deg P\), and take \(g\) with \(P(T^g)\) irreducible. For a sufficiently small \(c_P>0\), it supplies a slow label at every \(g\le c_Pn\); exactly \(dg\) roots form **one** binary part. Indeed all conjugates have the same partition. At any other point with that record, restrict to indices \(0,g,2g,\ldots\). Its native lift raised to the \(g\)-th power is nontorsion and has the same fixed distinguishing record as \(P\). Hence it is conjugate to a root of \(P\). All these lifts are roots of \(P(T^g)\). The stabilizer of this one conjugacy class has order \(g\), from the coefficient exponents modulo \(p_n\). This holds for each fixed core across its full linear range, even when infinitely many other cores are present. Accordingly arbitrary finite sublists give the lower limits stated above, including divergence for an infinite list.

It remains to control large \(g\) when the list is finite. For each core \(P\) choose one shortest signed return and one indecomposable subsum of it; write \(s_P\) for the spacing of that subsum. A slow label \(P(T^g)\) has full independent lanes over a root of \(P\). Its longest lane must fit the shortest return because a binary collision occurs. Every indecomposable return of this label lies in a single \(g\)-lane. The chosen subsum also occurs on such a lane. Thus the finite spacing gcd \(K_A\) shared by its entire binary part \(A\) satisfies
\[
                         g\mid K_A,\qquad K_A/g\mid s_P.
\]
Each part is a union of whole conjugacy classes. Put \(L=\operatorname{lcm}_{P\in\mathcal C_\delta}s_P\). The rotational stabilizers of all its constituent classes have intersection of order at least \(K_A/L\), since each has order \(K_A/j\) with \(j\mid L\). Their intersection preserves the whole part. Consequently \(g/L\le |G_A|\le K_A\) for each constituent of exponent \(g\). An empty core list gives empty counts directly. The total over \(g>c_Pn\), for the finitely many \(P\), contributes \(O(1/\ln n)\) to \(\mathcal I_n\), contributes \(o(1)\) to \(\mathcal D_n\) by the tail of the integral of \(f\) beyond \(c_P nt_n/L\), and supplies no fixed points once \(c_P n>L\). The remaining cycles are the exact classes above. Summing admissible \(g\) on their periodic residue classes gives the claimed limits.

## A range where even the smallest count diverges

Let \(H_\triangle\) be the logarithmic Mahler measure of
\[
           (1+X)Y+(1+X^{-1})Y^{-1}-(1+X+X^{-1}).
\]
Its exponential is the classical two-variable measure \(1.255433866\ldots\). Multiplication by \(XY\) and changing the sign of \(Y\) give the usual seven-term polynomial up to a Laurent change of variable and sign. For every fixed \(\delta>H_\triangle/\ln2=0.3281860323\ldots\), at every sufficiently large designated prime,
\[
                         B_n(\delta)\ \ge\ J_n(\delta)\ \gg_\delta n^3 .
\]
Indeed every selected nontorsion root in the two-parameter construction has an indecomposable signed return with exponent differences including \(k,D\), where \(\gcd(k,D)=1\). Its width is at most \(2(D+k)+1\le n\) after fixing the small constant in the construction. This single return certifies spacing gcd one, a property preserved by the split prime. In particular the lower bound for the integral is \(\gg_\delta n^3/\ln n\), and that for the determinant is \(\gg_\delta n^3 t_n[-\ln(1-e^{-t_n})]\). These conclusions use only the original binary alphabet. [Two-parameter cubic count, equation (3)](a-logarithmic-gain-in-the-split-prime-count-from-several-degrees.md) · [Boyd and Mossinghoff, Small Limit Points of Mahler's Measure](https://doi.org/10.1080/10586458.2005.10128936)

There is an individual contribution at a smaller threshold. Let \(\lambda=1.176280818\ldots\) be Lehmer's Salem number, with minimal polynomial \(P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1\). In the exact limit formula, the two cores \(P(T)\) and \(P(-T)\) contribute precisely \(20\) in total to \(L_\delta\) for \(\delta>\log_2\lambda\), and zero for \(\delta\le\log_2\lambda\). This is their individual contribution even when other cores occur. Indeed \(h_s(\lambda)=\ln\lambda\). The consecutive gaps of \(S_j(\lambda)\) are at most one by induction, since the two translated copies have interval hulls separated by at most one for \(1<\lambda<2\). Its support is therefore at least \(1+(\lambda^j-1)/(\lambda-1)\), and the Salem-unit packing bound gives the matching exponential upper rate. At \(-\lambda\), complementing the bits in odd positions gives a translate of the positive support. Each polynomial has a unique root of greatest modulus, hence exponent gcd one and degree stable under powers.

Both units are primitive in their field modulo torsion. For a short check, if \(\lambda=\pm w^I\) for \(I>1\), choose \(w>0\) at the distinguished real embedding to get \(\lambda=w^I\). The house bound for \(w\) gives \(I\le40\ln\lambda/\ln2<10\). For \(\ell=2,3,5,7\), take respectively the degree-one reductions \((p,z)=(23,17),(67,16),(71,8),(71,8)\). Direct substitution gives \(P(z)=0\bmod p\) and \(z^{(p-1)/\ell}=22,37,57,20\bmod p\), respectively. These roots are simple since \(\operatorname{disc}P=36497^2\). They rule out every possible prime divisor of \(I\) by lifting to \(\mathbb Q_p\). The relative norm then proves irreducibility for all denominator exponents at either unit, so both admissible-exponent densities equal one. [Lehmer field and earlier primitivity check](../../solved-conjectures/research/lehmer-mahler-measure/a-mahler-lower-bound-from-pooled-signed-residue-orders.md)

## Removing every relation with a bounded number of terms

Fix an integer \(K\ge2\). Discard every point at which some nonzero signed return uses at most \(K\) positions. This is a condition on the binary partition, so it discards entire parts. All three equivalences, as well as the criterion using \(J_n\), survive this deletion. In particular one can discard the whole explicit seven-term family and still have a sufficient test for the Mahler gap.

There is a quantitative reason. Descend to a stable unit \(\eta\) primitive in its field modulo torsion, let \(H=\ln M(\eta)\), and retain the preceding \(s,J\). For fixed \(K,\delta\) and any \(\epsilon>0\), all but \(O_{K,\delta,\epsilon}(H^{-\epsilon})\) of the \(1\le j\le J\) lack a signed relation through \(K\) terms at \(\eta^j\), **at every width** as \(H\to0\). Indeed the bounded-rank unit-equation theorem bounds the number of normalized indecomposable signed relations at \(\eta\) through \(K\) terms by \(A_K\), uniformly in \(\eta\). If such a relation has spacing \(m\), division of its exponents by \(m\) gives a signed polynomial vanishing at \(\eta^m\) with Mahler measure at most \(\sqrt K\). Stability gives \(mH\le\tfrac12\ln K\). Every excluded \(j\) must divide one of these finitely many \(m\), by taking a minimal subsum at \(\eta^j\). The elementary divisor bound gives the claimed error. [Uniform unit-equation estimate and spacing bound](slow-binary-multipliers-without-sparse-relations-of-any-native-width.md#choosing-powers-that-avoid-every-sparse-relation)

For each remaining \(j\) and \((b,j)=1\), every root of \(\beta^b=\eta^j\) has relative degree \(b\) over \(\mathbb Q(\eta)=\mathbb Q(\eta^j)\), by taking a relative norm against the primitive exponent vector of \(\eta\). Every signed return at \(\beta\) therefore splits into its \(b\) lanes. A return using at most \(K\) sites would give one at \(\eta^j\). The split prime preserves this exclusion at width \(n\). Consequently the lower bounds \(dJ\), \(d\sum_{j\le J}\varphi(j)/j\) and \(\zeta(2)d\sum_{j\le J}\varphi(j)/j\) survive after subtracting at most \(O_{K,\delta,\epsilon}(dH^{-\epsilon})\) in each case. Let \(n\) tend to infinity at each fixed \(H\) first. Since \(J\sim s/H\), this loss is of strictly lower order for any fixed \(0<\epsilon<1\). A uniform bound on even the surviving gcd-one count along a subsequence would thus prove Lehmer. For any fixed positive threshold, the same implication holds if one first chooses any fixed arity cutoff; the proof does not take a cutoff growing with the observation width. The seven-term lower bound by itself supplies no surviving points when \(K\ge7\).
