# What one long tape reveals after two affine walks meet twice

Take a prime uniformly from \((2^{n-1},2^n)\) and a multiplier \(x\) uniformly from its nonzero residues. In the first stage two ordinary fair binary walks must meet at an independent geometric time \(J\) with distinct tapes. Either discard multipliers of order at most \(n^2\), or run the same first tapes also at a generator \(y\) of \(\langle x\rangle\) and require disagreement at \(y\). For the latter test one can use a uniform generator or \(y=x^a\) with \(a\) the least prime not dividing \(p-1\). One may require a literal first positive-time reunion at \(x\). Start the second stage at the meeting and use \(m\) independent fair bits per step in each path, for \(n\) steps. Let \(S\) denote success at both stages. Put \(h=\inf\ln M(P)\) over nontorsion algebraic units, and let \(e\) be the infimum of the ordinary native fair collision rates. We use the established two-meeting probability \(2^{n-1}\Pr(S)=\exp[-ns+o(n)]\), with \(s=h\) for \(m\to\infty,\ \ln m=o(n)\), and \(s=e\) for \(m=1\). [Geometric clock and widened fair steps](two-meetings-of-affine-walks-at-a-geometric-time-and-at-the-original-width.md) · [Deterministic companion at every order](recovering-the-full-mahler-infimum-from-the-first-binary-repeat-in-a-prime-cycle.md)

## The unseen path given its partner

Let \(F\) include the prime, multiplier, companion if used, and the entire first-stage record. Write \(A,B\) for the two long tapes of \(mn\) individual bits, and \(Z\) for their common second displacement on \(S\). If \(\mu\) is the endpoint law at this \(p,x,n,m\), write \(C=\sum_z\mu(z)^2\). Conditional on \(F,S\), the distribution of \(Z\) is \(\mu(z)^2/C\). Conditional also on the entire opposite tape \(A\), the unseen tape \(B\) is uniform on exactly \(2^{mn}\mu(Z)\) binary strings.

For every prescribed \(m\to\infty\) with \(\ln m=o(n)\), in either experiment,
\[
 -n^{-1}\ln\mu(Z)\longrightarrow h,\qquad
 -n^{-1}\ln C\longrightarrow h
         \quad\text{in conditional probability and in }L^1\text{ given } S.      \tag{1}
\]
For each fixed \(\delta>0\) the probability of a deviation exceeding \(\delta\) is at most \(\exp[-\delta n+o(n)]+\exp[-(\ln2-h)n+o(n)]\). In particular the conditional Shannon entropies, in nats, satisfy
\[
 H(B\mid A,F,S)=mn\ln2-nh+o(n),\qquad
 H(B\mid F,S)=mn\ln2-o(n),\qquad I(A;B\mid F,S)=nh+o(n).              \tag{2}
\]
Here conditioning on \(S\) means working throughout on its success event. Thus a list chosen after seeing the other tape can contain the unseen tape with probability tending to one using \(\exp[mn\ln2-n(h-\delta)]\) candidates, while \(\exp[mn\ln2-n(h+\delta)]\) candidates succeed with exponentially small probability. For the first bound use at most the allowed number of strings from the computed fiber. For the second, conditional uniformity costs \(e^{-\delta n/2}\) on the event \(-\ln\mu(Z)\le n(h+\delta/2)\), and (1) bounds its complement.

To verify (1), Fourier inversion gives \(\|\mu\|_\infty\le c_{n,u}(x)\) for \(u=\lfloor m/2\rfloor\), because the modulus of the fair digit transform is at most one and \(c_{n,u}\) integrates its \(2u\)-th power over all sites. At every order-screened mark, the pointwise widened estimate gives \(c_{n,u}(x)\le\exp[-nh+O(n/u)]\). For the order-free test freeze the nonzero signed first difference \(W\) and select an irreducible marked factor \(P\) for each passing \(x\). It is nontorsion because every cyclotomic factor vanishing at \(x\) also vanishes at \(y\). Let \(\Delta=c_{n,u}(x)-c_{n,u}(P)\ge0\). The first-word norm charge bounds the normalized first-stage expectation \(2^{n-1}\mathbb E[\mathbf 1_F^{\rm pass}\Delta]\) by \(\exp[-n\ln2+o(n)]\), with no second-stage condition in this expectation. Indeed a frozen non-native difference charges a nonzero norm, and summing its log over distinct factors costs at most \(J\ln(2un)+(n/2)\ln J\); the clock has finite moments. The native Gaussian estimate gives \(c_{n,u}(P)\le\exp[-nh+O(n/u)]\). On a mark with \(\|\mu\|_\infty>\exp[-n(h-\delta)]\) we therefore have \(C\le c_{n,u}(x)\le2\Delta\) for large \(n\). Dividing the resulting probability by \(\Pr(S)\) gives the second error in (1).

For the other direction, the total normalized first-gate mass is at most \(O(\mathbb E J)\) by the root count for \(W\). At any mark \(\sum_{\mu(z)<t}\mu(z)^2\le t\), and marks with \(C<t\) also contribute at most \(t\) each. Take \(t=\exp[-n(h+\delta)]\) and divide by the success probability. Since \(C\le\|\mu\|_\infty\), this proves both tails for both readings. The bound \(-\ln\mu(Z)\le mn\ln2\), together with \(\ln m=o(n)\), upgrades convergence to \(L^1\); also \(C\ge1/p\). Finally the full pair is uniform on \(2^{2mn}C\) ordered tape pairs given \(F,S\). This gives the joint entropy. Subtracting the single conditional fiber entropy gives (2).

For the ordinary fair law, the second convergence of (1) holds with \(e\) in place of \(h\), by exactly the norm-charge argument using \(u=1\), the uniform native bound \(c_{n,1}(P)\le e^{-ne}\), and \(C=c_{n,1}(x)\). For the unseen tape the deterministic inequality \(\mu(Z)\le\sqrt C\) gives, with exponentially small exceptions for every fixed tolerance, the interval
\[
            e/2-o(1)\ \le\ -n^{-1}\ln\mu(Z)\ \le\ e+o(1)                \tag{3}
\]
in the sense of convergence in probability to this closed interval. The upper tail uses the same \(\sum_{\mu(z)<t}\mu(z)^2\) estimate. In particular, if Lehmer fails then a list of at most \(2^n e^{-\delta n}\) unseen tapes chosen using the entire opposite tape and the entire stopped record has exponentially small conditional success probability for every fixed \(\delta>0\).

## Every prime after the companion test

There is a pointwise bound for the order-free experiment before averaging over primes. Fix \(A_0<\infty\) and suppose the original first-stage word \(W\) of width \(j\le A_0n\) vanishes at \(x\) but does not vanish at its companion. For \(m\to\infty\) put \(m_0=\min(m,n)\). Uniformly in all these data,
\[
  -\ln\|\mu\|_\infty\ \ge\
     \min\!\left(nh,\,\ln p\,
       \frac{\ln m_0-O(\ln\ln(3m_0))}{\ln n+O_{A_0}(\ln\ln(3n))}\right)
                   -O(n/m_0).                                          \tag{4}
\]
In particular the full \(nh-o(n)\) lower bound holds at every passing mark if \(\liminf (\ln m)/(\ln n)\ge h/\ln2\). One unconditional choice is \(m=\lceil n^{1/4}\rceil\), since the known degree-ten Lehmer unit has log measure below \((\ln2)/4\).

Here are details of the extra cyclotomic case. Use the Gaussian stable-filtration proof on \(u=\lfloor m_0/2\rfloor\) fair layers. Monotonicity of the Fourier modulus gives \(\|\mu\|_\infty\le c_{n,u}(x)\). The Gaussian scale is \(g^2=\pi(u+1/2)\). At level \(w=\tfrac12\ln m_0-\ln\ln(3m_0)-O(1)\) the relative dual Gaussian error in log mass is \(O(n e^{-c g^2 e^{-2w}})=O(n/m_0)\). The central binomial normalization costs \(O(n/u)\). Consequently at each prefix the negative log collision is at least \(\ln d_0+(w-\ln K)k-O(n/m_0)\), where \(d_0\) is the determinant of the low sublattice, \(k\) its codimension and \(K=(1-e^{-1/(2e)})^{-1}\). The variable level is permitted because the prefix argument requires only \(w>2\ln p/n\). If \(k=0\) at some prefix this gives \(\ln p-O(n/m_0)\). Otherwise the stationary prefix provides a marked integer polynomial of degree at most \(k<n/2\), with \(\ln d_0\ge(n-2k)\ln M(P_0)\). If this polynomial has a marked nontorsion factor other than the variable, \(\ln M(P_0)\ge h\); nonunits have measure at least two. Since eventually \(w-\ln K>2h\), this gives the first entry of the minimum. [Stable filtration, level and stationary-prefix determinant](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber)

In the remaining case a cyclotomic factor \(\Phi_t\) of degree \(d=\varphi(t)\le k\) vanishes at \(x\). Since \(t\le2d^2<p\) for large primes, \(t\) is its order. We have \(\Phi_t\nmid W\) as \(W(y)\ne0\), whereas \(p\mid\operatorname{Res}(\Phi_t,W)\). In particular \(\ln p\le d\ln j\), so \(d\gg_{A_0}n/\ln n\). Sum squared values of \(W\) over all \(t\)-th roots. Parseval on the residues modulo \(t\) and Cauchy–Schwarz within each residue class give a sum at most \(t\lceil j/t\rceil j\). Hence
\[
 \ln p\le \ln|\operatorname{Res}(\Phi_t,W)|
    \le\tfrac d2\ln\big[(t/d)\lceil j/t\rceil j\big]
    \le\tfrac d2\big[\ln n+O_{A_0}(\ln\ln(3n))\big].
\]
Indeed \(t/d\le1+\log_2t\): if \(t\) has \(u'\) distinct primes, their totient ratios have product at most \(\prod_{i=1}^{u'}(i+1)/i\). Also \(t\ge d\gg n/\ln n\). Keeping just \((w-\ln K)k\) and using \(d_0\ge1\) proves (4). The estimate depends only on a discrepancy recorded by the two first tapes; no multiplicative order is required as input.

## Several independently continued paths

After the first two paths meet, start \(k\ge2\) independent long paths at their common location and ask for a single common endpoint at time \(n\). At each mark the probability of this second test is \(\sum_z\mu(z)^k\). For every fixed \(k\), the success probability including the choices of prime and multiplier is
\[
                2^{-n}\exp[-(k-1)nh+o(n)].                             \tag{5}
\]
With the order screen (5) holds whenever \(m\to\infty,\ \ln m=o(n)\). With the companion test it holds at every \(m\) in that range satisfying the growth condition following (4). The normalized upper bound before averaging holds at each individual prime in both ranges.

Indeed \(\sum_z\mu(z)^k\le\|\mu\|_\infty^{k-1}\). Apply respectively the screened pointwise estimate or (4) up to \(J\le A_0n\), and choose fixed \(A_0\) so that the geometric tail \(\sum_{j>A_0n}j\Pr(J=j)\) decays faster than \(e^{-(k-1)nh}\). The surviving first weights sum to at most \(\mathbb E J\) at every field. For the lower bound take one fixed near-minimizing unit of degree \(d\) and log measure \(H<\ln2\). Its native widened support at time \(n\) has at most \((1+2mn)^d e^{(n-1)H}\) elements. Jensen's inequality gives \(\sum_z\mu(z)^k\ge |\operatorname{supp}\mu|^{1-k}\), and reduction only merges endpoints. The first gate passes with fixed positive probability at one root of that unit on a positive proportion of each dyad, by the shortest-tape construction in the two-meeting theorem and its companion variant. Taking the prime limit before the infimum establishes (5).

In the original fair law let \(e_k\) be the infimum over nontorsion algebraic units of \(\lim_n-[(k-1)n]^{-1}\ln\sum_z\mu_{\alpha,n}(z)^k\). The limit exists by supermultiplicativity of the common-endpoint masses, and all finite-width exponents dominate it. In either first-stage experiment (5) holds with \(e_k\) in place of \(h\) whenever \((k-1)e_k\le\ln2\), in particular for every \(2\le k\le5\). Indeed freeze the \(k-1\) differences from the first long tape. When the modular endpoints coincide but the native ones do not, at least one of these differences is caught by the same nonzero norm charge. A union bound loses only \(k-1\), so the normalized prime-mean error is \(\exp[-n\ln2+o(n)]\). At a fixed source of rate below \(\ln2\) there is a binary collision, since injective binary words would give rate \(\ln2\). The fixed-source lower bound then uses the actual native common-endpoint probability. All \(e_k\le h\) by the same fixed-unit support bound and Jensen.

For the order-free **prime mean**, fewer layers suffice at each fixed \(k\). Let \(b=\liminf (\ln m)/(\ln n)\) for \(m\to\infty\) with \(\ln m=o(n)\), and put \(v=\min(h,b\ln2)\). The normalized negative log rate of this experiment has lower limit at least
\[
        \min\big((k-1)h,\ \ln2+(k-2)v\big).                            \tag{6}
\]
In particular (5) holds even for arbitrarily slowly diverging \(m\) whenever \((k-1)h\le\ln2\), unconditionally including \(2\le k\le5\). More generally it holds if \((k-1)h\le\ln2+(k-2)v\). To see the extra factor, freeze a first word of width at most \(A_0n\), choose a marked irreducible factor \(P\), and compare the modular and native common-endpoint events. The native maximum endpoint atom is at most \(c_{n,\lfloor m/2\rfloor}(P)\le e^{-nh+O(n/m)}\), by the same Fourier argument on the compact dual of the additive order and the native Gaussian estimate. If all \(k\) endpoints coincide in the field but not natively at \(P\), one of the other \(k-1\) paths agrees in the field with the first while disagreeing natively. Condition on that pair. Each of the remaining \(k-2\) paths must independently hit its modular endpoint, costing at most \(\|\mu\|_\infty^{k-2}\le e^{-n(k-2)v+o(n)}\) by (4). Summing the one-pair discrepancies by the first-word norm charge costs \(e^{-n\ln2+o(n)}\) in the normalized mean. Taking \(A_0\) sufficiently large removes the omitted geometric tail. This proves (6), and the previous fixed-source lower bound still applies.
