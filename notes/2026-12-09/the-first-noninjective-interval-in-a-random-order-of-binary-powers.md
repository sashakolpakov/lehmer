# The first noninjective interval in a random order of binary powers

Fix a nontorsion algebraic unit \(\alpha\). Place the first \(n\) powers \(1,\alpha,\ldots,\alpha^{n-1}\) in a uniformly random order in a line. An interval is injective if its binary subsets have distinct sums. Let \(W_n\) be the least length of a noninjective interval, with \(W_n=\infty\) if none exists. The two ends of the line are kept separate.

Suppose a nonzero signed return exists. Let \(r\) be its least possible number of occupied sites, allowing arbitrary finite spans. Then \(r\ge3\), since the powers are distinct up to sign. Write \(T\) for the number of \(r\)-site signed returns after identifying integer translations of the exponents and simultaneous reversal of all signs. Reflections of the exponent set are counted separately if they give different translates. Put \(a_n=n^{(r-2)/(r-1)}\). For every fixed \(u>0\),
\[
       \Pr(W_n>u a_n)\ \longrightarrow\ \exp(-rT u^{r-1}).          \tag{1}
\]
In fact, at \(L=\lfloor u a_n\rfloor\), the number of distinct shortest supports contained in at least one length-\(L\) interval converges to a Poisson variable of mean \(rT u^{r-1}\). A support fitting several windows is counted once. If no signed return exists, every permutation is injective on every interval.

With probability tending to one, every **noninjective** interval of the first failing length \(w=W_n\) has exactly
\[
        2^{w-r}\ \text{doubleton fibers},\qquad
        2^w-2^{w-r}\ \text{distinct binary sums}.                    \tag{2}
\]
Each doubleton has opposite first and last bits in its two tapes. These are precisely the endpoints that require a replacement of the full interval. [Definition of the opposite-corner endpoint count](which-shorter-binary-sums-must-require-a-replacement-of-the-entire-interval.md)

## Counting localized supports

A signed return is primitive when no nonempty proper subsum with its specified signs vanishes. Every failed window contains a primitive return. The [exponential bound for primitive signed sums at a fixed unit](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md) gives at most \(nC_\alpha^{s-1}\) positioned primitive returns of size \(s\), up to simultaneous sign reversal. In particular \(T<\infty\). On a support of minimum size \(r\) the signs are unique up to reversal. If two signings are neither equal nor opposite, their half-sum would give a nonempty proper zero subsum. There are therefore \(nT+O_\alpha(1)\) shortest supports, by translating the finitely many templates through the original exponent interval.

For \(2\le s\le L\), the probability that a specified \(s\)-site support fits in some length-\(L\) window is at most
\[
    s\,\frac{\binom{L-1}{s-1}}{\binom{n-1}{s-1}}
       \ \le\ s\left(\frac{L-1}{n-1}\right)^{s-1}.
\]
Choose which member goes first and require all others to occupy the following \(L-1\) slots. If \(s>L\) the probability is zero. At the scale in (1), the expected number of localized primitive returns of size greater than \(r\) is thus \(O_{\alpha,r}(n(L/n)^r)=o(1)\), by a geometric sum. For \(s=r\) fixed, omitting the final \(L-1\) possibilities for the first slot gives a matching asymptotic \(r(L/n)^{r-1}(1+o(1))\).

For the \(h\)-th factorial moment of the number of localized shortest supports, take ordered tuples of \(h\) distinct supports, with \(h\) fixed. Join two if their original exponent sets share a site. Tuples with \(h\) isolated vertices number \((nT)^h+O_{\alpha,h}(n^{h-1})\). Their localization probabilities multiply with relative error \(o(1)\). Indeed after revealing any earlier supports at most \(hr\) permutation slots are unavailable. There are order \(nL^{r-1}\) favorable ordered placements of the next support, and those containing a specified slot number \(O_r(L^{r-1})\). The total number of allowed ordered placements changes by relative \(O_{\alpha,h}(1/n)\) as well.

If the overlap graph has \(c<h\) connected components, there are \(O_{\alpha,h}(n^c)\) choices. Within a component each successive translation is fixed up to boundedly many choices by an intersection with a preceding support. A component with \(m\) distinct original sites has to fit in a reordered interval of length at most \(hL\), since the localized supports overlap along a connected graph. Anchoring one slot per component and then placing the rest shows that joint localization costs at most \(O_{\alpha,h}((L/n)^{m_{\rm tot}-c})\), where \(m_{\rm tot}\) is the total number of sites in the tuple. Every component has at least \(r\) sites and one has at least \(r+1\). Since \(n(L/n)^{r-1}=O(1)\), these tuples contribute \(O_{\alpha,h}(L/n)=o(1)\). The factorial moments therefore tend to \((rT u^{r-1})^h\). The Poisson factorial-moment criterion and the bound on larger supports prove (1).

To verify (2), fix a large constant \(u\). Through length \(L=\lfloor ua_n\rfloor\), with probability \(1-o(1)\) there is no localized primitive of size greater than \(r\) and no pair of localized shortest supports that share a site. The latter assertion is the overlapping-pair estimate just proved. On \(W_n\le L\), every primitive in a first failing interval has to occupy both boundary sites, by minimality of its length. Hence it has precisely one primitive support. Any nonzero difference of equal words is a disjoint union of signed primitive subsums, so the difference is exactly that unique return, up to global sign. Each of the \(2^{w-r}\) assignments outside the support gives one pair and distinct assignments give distinct endpoints. The remaining words are singletons. Finally \(\lim_{u\to\infty}\limsup_n\Pr(W_n>\lfloor ua_n\rfloor)=0\) by (1).

The same limit and first-failure counts hold for cyclic windows in the shuffled order. At the critical scale, a support seen only across the join must lie among the \(2L\) positions nearest that join. The probability of this for any primitive support is at most \(\sum_{s\ge r}nC_\alpha^{s-1}(2L/n)^s=O_{\alpha,u}(n(L/n)^r)=o(1)\). Taking a fixed large \(u\) and then sending it to infinity transfers the first-failure statement as well.

## Transfer to the original prime and the golden example

For reductions \(\alpha\mapsto x\in\mathbb F_p\) the same conclusions hold along every sequence on which \(n\to\infty\) and all signed returns through width \(n\) lift to \(\alpha\). One sufficient condition is
\[
          n^{\deg\alpha} M(\alpha)^{n-1}<p.                          \tag{3}
\]
Indeed any nonzero native difference that vanishes modulo \(p\) has nonzero integral norm divisible by \(p\). The left side of (3) bounds its absolute norm. In particular, at the original width \(n=\lceil\log_2p\rceil\), every fixed source with \(M(\alpha)<2\) satisfies (3) at every sufficiently large prime admitting a root. The probability in (1) is over the order of the original sites, with the prime and its root held fixed.

For the golden ratio \(\phi\), the minimum signed arity is three and \(T=1\). Positivity forces a normalized triple to have the form \(\phi^b=\phi^a+1\) with \(b>a>0\). Thus \(\phi^{b-a}=1+\phi^{-a}<2\), forcing \(b=a+1\), and then \(\phi^{a-1}=1\) forces \(a=1\). Consequently at either golden root of every sufficiently large split prime the probability that all windows of length \(\lfloor u\sqrt n\rfloor\) are injective tends to \(e^{-3u^2}\). At the first failing interval, with probability tending to one exactly \(2^{w-3}\) distinct endpoints require a full replacement. Both statements use the actual prime-field binary sums.
