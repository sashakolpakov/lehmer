# What complete primitive partition counts force at one multiplier

Take \(n\) consecutive geometric powers at a nontorsion complex number, or at \(x\in\mathbb F_p^\times\) with \(p\) odd, \(\operatorname{ord}_p(x)\ge n\) and \(n\le C_0\ln p\). For a nonzero signed zero word \(W\), let \(\Pi(W)\) count its unordered partitions into minimal zero subsums using its actual signs. Define \(K_n=\max(1,\max_W \Pi(W)^{1/|\mathrm{supp}\,W|})\), taking \(K_n=1\) if there are no such words. Write \(h=E_n/n\) for the negative log fair binary collision probability per site. Then as \(h\to0\),
\[
        \ln K_n\ \ge\ L-O\!\left(L^{3/4}[\ln(2+L)]^{1/4}\right),
                         \qquad L=\ln(1/h).                              \tag{1}
\]
In particular, with \(K=\sup_n K_n\) at an algebraic unit of infinite multiplicative order, its fair collision entropy rate is at least
\[
     c K^{-1}\exp[-C(\ln(2K))^{3/4}(\ln\ln(4K))^{1/4}].
\]
The constants are absolute in characteristic zero and depend at most on \(C_0\) at primes. The optimal exponential constant for *all* prescribed nonzero target representations gives \(K\le 2\mathcal C\): choose the sequence of part sizes as a composition of the weight, and determine each part by its remaining prescribed-sum representation starting from the least unused site. This alone, even with the known polynomial degree/measure upper bound on \(\mathcal C\), gives a weaker \(d,H\) estimate than the direct fair bound \(h\ge H-113H^3/2940+O(H^4)\) at small logarithmic Mahler measure \(H\). Estimate (1) measures a different statistic which counts only decompositions of the same word. [All-arity target bound and full radical capacity](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md#the-optimal-exponential-constant-and-full-degree-radicals) and [finite-width fair estimate](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md).

## Keeping colorings with few short monochromatic parts

In the difference of two independent fair words the occupied set is a Bernoulli half-mask and the signs on it are independent and uniform. Condition on its being a return and put \(m=|\mathrm{supp}\,W|\). The unconditioned chance of \(m<n/3\) is at most \(e^{-c_0n}\), so the conditional chance is at most \(e^{E_n-c_0n}\). The [binary splitting proof before (2)](how-many-primitive-decompositions-one-sparse-signed-return-must-have.md#splitting-one-observed-return-repeatedly) gives the following for any \(u\ge1\) and any power of two \(k\), which may depend on \(m\). Except on conditional probability \(5e^{-u}\), the fraction of the \(k^m\) colorings of the signed sites whose color classes all have zero sum is at least \(\tfrac12\exp[-(k-1)(E_n+3u)]\). Take \(u=5\), and the largest power of two at most \(m/(E_n+3u)\) when this ratio is at least two. When \(h\to0\) there exists a return with \(m\ge n/3\) for which this lower fraction is at least \(\tfrac12e^{-m}\). Since \(E_n\ge\ln2\) for a nonempty list, \(\ln k=L+O(1)\). Taking instead \(u\to\infty\) with \(u=O(E_n)\) gives the same conclusion with probability tending to one when \(E_n\to\infty\). The lower bound \(E_n\ge\ln2\) follows by retaining just one site.

Fix such a signed word. Put \(g=\lfloor c(\ln k/\ln\ln k)^{1/4}\rfloor\). There are at most \(m\exp(A s^5\ln(2s))\le m k^{(s-1)/4}\) primitive signed parts of any size \(2\le s\le g\), by the [prescribed-sum completion estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers) with one occupied site fixed. A uniformly random \(k\)-coloring makes an \(s\)-set monochromatic with probability \(k^{1-s}\), independently on disjoint sets. For all disjoint collections of short monochromatic primitives, sum \(y^a\) with \(y=k^{1/4}\) and \(a\) the number of covered sites. The mean is at most
\[
 \exp\!\left[m\sum_{s=2}^g k^{(s-1)/4}k^{1-s}y^s\right]
                   \le \exp[O(m k^{-1/4})].
\]
This first uses independence on each disjoint collection, and then bounds the resulting nonnegative sum by the product over all possible parts. The fraction of colorings admitting such a collection with \(a\ge24m/\ln k\) is at most \(\exp[-6m+O(mk^{-1/4})]\). Removing them leaves at least \(\tfrac14 k^m e^{-m}\) valid colorings for large \(k\).

Choose one primitive decomposition of each color. Every resulting full decomposition has at most \(12m/\ln k+m/g\) parts: the short parts form a disjoint monochromatic collection and the remaining parts each use more than \(g\) sites. Since a partition into \(b\) parts generates at most \(k^b\) colorings, this proves \(\ln\Pi(W)\ge m[\ln k-O(1+\ln k/g)]\), hence (1). Inverting the inequality gives the stated rate, since \(L-O(L^{3/4}[\ln(2+L)]^{1/4})\ge L/2\) eventually.

## Which fields permit only finitely many native collision patterns

There is an arithmetic restriction on the same statistic which remains uniform through arbitrary pure radicals. Write \(F_0=\mathbb Q^{\rm ab}\) and define the least degree of a power over this field by
\[
             B(\gamma)=\min_{j\ge1}[F_0(\gamma^j):F_0].
\]
For every \(B\ge1\) there is a single finite set of nontorsion algebraic units \(\mathcal T_B\) such that for every nontorsion unit \(\gamma\) with \(B(\gamma)\le B\), one of the following holds.

* All its finite binary subset sums on distinct consecutive sites are different.
* For some \(e\ge1\), the unit \(\beta=\gamma^e\) is in \(\mathcal T_B\), its degree \(d=[\mathbb Q(\beta):\mathbb Q]\) satisfies \(d\ll B\ln^5(2B)/(\ln\ln(5B))^4\), and the minimal polynomial of \(\gamma\) is \(P_\beta(T^e)\). At every width the complete binary endpoint partition is the product of the endpoint partitions at \(\beta\) in the \(e\) residue classes of sites.

In particular the possible limiting fair entropy rates, arity-by-arity counts of primitive zero templates normalized by their first site and sign, and supremal complete-partition constants \(K\) all come from finite lists. All these statements are native. There is a uniform positive fair-entropy rate for this family. Quantitatively its rate is \(\gg(\ln\ln(5B)/\ln(2B))^3\). The earlier estimate by bounded least-power fields assumed a separate upper bound on the Mahler measure to put the seed in a finite catalogue. Here a single signed return suffices. For radicals of totally real or CM units the earlier complete golden-ratio classification is sharper. [Earlier finite-source reduction](../../solved-conjectures/research/lehmer-mahler-measure/the-prime-mean-of-nonsplit-trace-parameters-from-one-source.md#what-a-logarithmic-mean-controls) and [the golden-ratio classification](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-fibonacci-minimum-for-radicals-of-totally-real-and-cm-units.md).

Choose \(j\) attaining the minimum and put \(F=F_0(\gamma^j)\). The field \(F\) contains all roots of unity, and \(F(\gamma)\) is the splitting field of \(T^j-\gamma^j\) over \(F\). Its automorphisms multiply \(\gamma\) by a subgroup of the \(j\)-th roots of unity. If the subgroup has size \(e\), it is precisely \(\mu_e\), and \(\beta=\gamma^e\in F\). Thus \(1,\gamma,\ldots,\gamma^{e-1}\) are independent over \(F\). The relative degree over \(\mathbb Q(\beta)\) is at least \(e\) by extension of scalars and at most \(e\) by \(T^e-\beta\). In particular, summing a signed word in residue classes modulo \(e\) shows it vanishes exactly when its words on all occupied classes vanish at \(\beta\). A primitive zero word therefore lies in a single class. On any actual return its number of complete primitive partitions is the product of these counts on the nonempty classes. Putting all sites in one class realizes the converse for the supremum \(K\).

If there is a return, let \(W(\beta)=0\) be a nonzero signed polynomial, trimming its initial power and fixing its leading coefficient to \(+1\). For \(0<t<1\), Jensen's formula applied to the reciprocal polynomial \(W^*\) at radius \(t\) and the coefficient-square bound give
\[
 \sum_{\sigma:\mathbb Q(\beta)\hookrightarrow\mathbb C}
      \ln^+(t|\sigma\beta|)
       \le \int_0^1\ln|W^*(te^{2\pi i u})|\,du
       \le -\tfrac12\ln(1-t^2).
\]
The constant term of \(W^*\) is one, and its zeros include the reciprocal of every conjugate of \(\beta\). With \(t^2=d/(d+1)\) and \(h_{\rm W}\) the absolute logarithmic height, this implies
\[
 d\,h_{\rm W}(\beta)\ \le\
       \tfrac12[(d+1)\ln(d+1)-d\ln d]\le\tfrac12[1+\ln(d+1)].          \tag{2}
\]
The abelian degree \([F_0(\beta):F_0]\) is at most \(B\). The relative height bound gives \(h_{\rm W}(\beta)\gg(\ln\ln(5B))^4/[B(\ln(2B))^4]\); the implied constant is absolute. Inserting it in (2) yields the claimed degree bound, since \(x\le A[1+\ln(x+1)]\) implies \(x\ll A\ln(2+A)\). The height is bounded above by \(\ln2\) as every conjugate of a signed root has modulus strictly below two. Northcott finiteness therefore gives a single finite set for all these choices. Here the power four uses Rovera's December 2026 preprint. The older relative Dobrowolski estimate, with an absolute implied constant, suffices for finiteness, and its power three gives the same fair-entropy consequence. [Rovera, Theorem 1.2](https://arxiv.org/html/2612.08848v1#S1.Thmtheorem2) and [Amoroso and Delsinne, Theorem 1.3](https://www.esi.ac.at/preprints/esi1848.pdf#page=4).

The ordinary degree-dependent lower bound on \(d h_{\rm W}(\beta)\), combined with the polynomial bound just proved on \(d\), gives \(\ln M(\beta)\gg(\ln\ln(5B)/\ln(2B))^3\), using a constant for bounded degrees. At each finite width the ordinary fair collision exponent per site is \(\gg\min(1,\ln M(\beta))\) by the native dissociation bound and its limit, or by the native Gaussian bound. The product on residue classes transfers the same estimate to \(\gamma\). More precisely, writing \(n=qe+t\), its fair collision exponent is \((e-t)E_q(\beta)+t E_{q+1}(\beta)\). Thus its limiting rate equals that of \(\beta\). Full-degree radicals of the same seed have exactly the same limiting rate and the same complete-partition supremum even as their degrees tend to infinity. The unrestricted uniform positive entropy gap would still have to handle \(B\to\infty\). [Periodic dissociated powers](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) and [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401).

The same finite-catalogue argument also applies when \(\gamma^j\in K^{\rm ab}\) for some number field \(K\) of bounded absolute degree \(b\), taking \(F=K^{\rm ab}\) at the outset. In that case use \(h_{\rm W}(\beta)>3^{-b^2-2b-6}\) in (2). This yields \(d\ll (1+b)^2 3^{b^2+2b+6}\), with no restriction on the discriminant of \(K\). [Amoroso and Zannier, Theorem 1.2](https://iris.unito.it/retrieve/5b05af7c-a919-4761-8619-e3353b682320/AbelianoLMS2.pdf#page=3)

