# How much additive structure must a nearly minimal distance cover have?

Let \(D\) be a set of \(k\ge1\) positive integer distances. Join two of the \(n\) sites \(0,\ldots,n-1\) when the absolute difference of their indices is in \(D\). Write \(i(D,n)\) for the number of independent sets in this graph, including the empty set. Suppose each signed binary return has a pair of equal nonzero signs at a distance in \(D\). The independent sets then have distinct binary endpoints, since a collision between two of them would have both sign supports independent. If each return, oriented with highest coefficient positive, has such a pair specifically in the negative support, the words with zeros on these independent sets are also lexicographically least at their endpoints. Either covering property implies \(i(D,n)\le Y_n\), the number of ordinary native endpoints. [Distance covers and the exact minimum for Salem sources](which-distances-must-occur-within-one-sign-of-an-ordinary-binary-return.md)

## Additive triples at all loss scales

Let \(T=\#\{(a,b)\in D^2:a+b\in D\}\). With an absolute constant \(c>0\),
\[
       \frac1n\ln i(D,n)\ \ge\
          \frac{c}{k}\ln^2\!\left(2+\frac{k}{\sqrt{T+1}}\right).       \tag{1}
\]
This holds at every finite width and allows distances longer than the width. Indeed each ordered triangle \(x<y<z\) of sites supplies \((y-x,z-y)\) counted by \(T\) and a choice of \(x\), so there are at most \(nT\) triangles. Retain sites independently with probability \(s=1/(2\sqrt{T+1})\). The expected number of surviving triangles is at most \(nTs^3\le ns/4\). Given that a site survives, its expected degree after sampling is at most \(2ks\). By Markov at most \(ns/4\) sampled vertices in expectation have degree greater than \(8ks\). Remove those vertices and one vertex from each remaining triangle. Some sample leaves at least \(ns/2\) vertices with no triangle and maximum degree at most \(\lceil8ks\rceil\).

The independent-set count of a triangle-free graph on \(N\) vertices with maximum degree at most \(\Delta\ge2\) is at least \(\exp(c_0N\ln^2(2+\Delta)/\Delta)\) for an absolute \(c_0>0\). The large-degree statement follows from the triangle-free counting theorem, and bounded degrees follow by taking subsets of a greedy independent set of size at least \(N/(\Delta+1)\). Apply it to the retained induced subgraph, whose independent sets remain independent in the original graph. Since \(T\le k^2\), \(ks\) is bounded below by a positive absolute constant, proving (1). [Davies, Jenssen, Perkins and Roberts, Theorem 2](https://arxiv.org/abs/1606.01043)

For an explicit finite check, one may replace \(T\) in the definition of \(s\) by \(T_n=n^{-1}\sum_{a,b\in D:\ a+b\in D}(n-a-b)_+\), the exact triangle count per site. Put \(\Delta=\max(2,\lceil8ks\rceil)\) and let \(w\ge0\) solve \(we^w=\Delta\ln2\). The same sampling argument gives
\[
                     \ln i(D,n)/n\ \ge\ s(w^2+2w)/(4\Delta).
\]
This uses the explicit triangle-free partition-function inequality at fugacity one. Its factor \((w^2+2w)/\Delta\) decreases with \(\Delta\), allowing the displayed upper degree bound. [Davies, Jenssen, Perkins and Roberts, Theorem 4](https://arxiv.org/pdf/1606.01043#page=4)

In particular suppose \(k\to\infty\) and \(\ln Y_n/n\le A\ln(2k)/k\) for a fixed \(A\). Any full distance cover of size \(k\) satisfies
\[
 T\ge k^2 e^{-O_A(\sqrt{\ln k})},\qquad
 \#\{(a,b,c,d)\in D^4:a+b=c+d\}\ge k^3 e^{-O_A(\sqrt{\ln k})}.       \tag{2}
\]
The first claim follows by solving (1) for \(T+1\). For the second use Cauchy–Schwarz on the numbers of representations of each \(z\in D\) by \(z=a+b\). The quantitative Balog–Szemerédi–Gowers theorem therefore gives a subset \(D'\) of cardinality \(k e^{-O_A(\sqrt{\ln k})}\) or larger, with \(|D'-D'|\le e^{O_A(\sqrt{\ln k})}|D'|\). Thus almost the full exponent of the cover size is retained in a set of small relative difference-set size. For a hypothetical shrinking Salem source, (2) applies at sufficiently large widths to any cover within a fixed factor of minimum cardinality, since its minimum is asymptotic to \(\ln(1/H)/H\) and the native upper rate is \(H\). [Quantitative theorem of Reiher and Schoen](https://arxiv.org/abs/2308.10245)

## Entropy stability at a fixed number of distances

Write \(\rho>1\) for the root of \(\rho^k(\rho-1)=1\), \(L=\ln\rho\), and \(q=1-\rho^{-1}\). In the graph with vertex set \(D\) and edges the unordered pairs \(a,b\) with \(|a-b|\notin D\), take any matching \(M\). There is a simultaneous finite bound
\[
 \frac{\ln i(D,n)}L\ \ge\ n+
 q(1-q)^k\sum_{d\in D}\min(d,n)
 +q^2(1-q)^{2k}\sum_{\{a,b\}\in M}(n-\max(a,b))_+.                  \tag{3}
\]

Independently propose each site with probability \(q\), reading from smallest to largest. Accept a proposal when no earlier neighbor is occupied. Write \(f_i\) for the probability that site \(i\) is eligible and \(t_i=qf_i\) for its occupation probability. Its conditional entropy given the earlier output, averaged over that output, is \(f_i h(q)\), where \(h(q)=-q\ln q-(1-q)\ln(1-q)\). If \(C_i\) is the number of occupied predecessors, the exact equality
\[
       \sum_i f_i=n-\sum_i\mathbb E C_i+\sum_i\mathbb E(C_i-1)_+
\]
follows site by site. In the middle sum each occupation is counted \(k\) times except for the missing outgoing edges near the right boundary. Each such edge contributes a correction of at least \(q(1-q)^k\), by requiring a proposal at its source and no proposals at its predecessors. In the last sum each matched pair with both predecessors present and occupied contributes one: with \(s\) occupied predecessors there are at most \(\lfloor s/2\rfloor\le(s-1)_+\) such pairs. For a pair of distances \(a,b\) independent of each other in the distance graph, force the two proposals and suppress at most \(2k\) other proposals at their predecessors. The probability is at least \(q^2(1-q)^{2k}\) at every site admitting both predecessors. Substituting both estimates and using \(h(q)=(1+kq)L\) gives (3) by the Shannon chain rule.

For fixed \(k\) the limiting entropy per site is \(L\) precisely at the distance sets \(D=\{a,2a,\ldots,ka\}\). In fact, any other \(D\) has a missing positive difference between two of its elements. Otherwise, subtracting \(\min D\) repeatedly shows that \(D\) is a full initial segment of its multiples. At the dilated segments the \(a\) independent residue classes each obey the one-dimensional recurrence \(u_j=u_{j-1}+u_{j-k-1}\) with initial values \(u_j=1\) for \(j\le0\). Thus \(u_j\) is between \(\rho^j\) and \(\rho^{j+k}\), and the total log count lies between \(nL\) and \((n+ak)L\).

The finite version also classifies moving sets of a fixed cardinality. If \(\ln i(D_n,n)=nL+o(n)\), the boundary correction first gives \(\max D_n=o(n)\). A missing difference would then exceed the entropy budget by a positive multiple of \(n\) in (3). Hence eventually \(D_n=a_n\{1,\ldots,k\}\) with \(a_n=o(n)\). Conversely every such sequence has the stated entropy asymptotic by counting along its residue classes. For growing \(k\), (1)–(2) give a structural restriction throughout a fixed factor of the minimal Salem covering number without requiring this finer entropy margin.

For a quantitative version let \(m\) be the size of a maximum matching of missing differences. If \(6m\le k-2\), some positive integer \(a\) satisfies
\[
    a\{1,\ldots,k-6m\}\subseteq D,\qquad
    |D\cap a\{1,\ldots,k\}|\ge k-4m.                                  \tag{4}
\]
Remove the \(2m\) matched endpoints from \(D\) and adjoin zero, forming a set \(B\) of size \(k+1-2m\). Each positive difference of its elements belongs to \(D\) by maximality of the matching. Thus \(|B-B|\le 2k+1\le3|B|-4\). The difference-set version of the \(3k-4\) theorem puts \(B\) in a progression of at most \(|B-B|-|B|+1\le k+2m+1\) terms; trim it to start at zero and let \(a\) be its positive step. For \(1\le j\le k-6m\), the sets \(B/a\) and \(j+B/a\) lie together in at most \(k+2m+j+1<2|B|\) consecutive integer sites, forcing an intersection. This gives the first inclusion. At most \(2m\) positive elements of \(B\) can lie beyond \(ka\), giving the second assertion. At large widths with \(\max D=o(n)\), (3) bounds \(m\) by \((1+o(1))(\ln i(D,n)/(nL)-1)/(q^2(1-q)^{2k})\). [Lev–Smeliansky's difference-set bound in Lemma 2.5](https://arxiv.org/pdf/1705.02584#page=6)

## Divisibility and the graph on each residue quotient

Fix \(q\ge1\). Let \(k_q\) count the members of \(D\) divisible by \(q\), and let \(a_q\) be the maximum size of a subset of \(\mathbb Z/q\mathbb Z\) in which no distinct residues differ by any element of \(\pm D\bmod q\). In any \(a_q\) such residue classes, there are no edges between different classes. Within each class the forbidden list is \(\{d/q:d\in D,\ q\mid d\}\) on at least \(\lfloor n/q\rfloor\) sites. Consequently
\[
       \ln i(D,n)\ge a_q\lfloor n/q\rfloor\ln\rho_{k_q},
       \qquad \rho_0=2. 
\]
This puts a joint constraint on the differences present modulo \(q\) and those vanishing there. For a fixed Salem source \(\beta=e^H\), taking widths to infinity implies \(a_q\ln\rho_{k_q}\le qH\) for any fixed covering list valid along an unbounded sequence. Even for covering lists varying with the width, after a sufficiently large width \(k_q\) must be at least \(\max(0,\lceil-\ln(e^{qH}-1)/(qH)\rceil)\) for every integer \(q\) with \(qH<\ln2\), simultaneously. Indeed the single residue class alone gives the claim using the native support bound and the strict gap for every smaller integer \(k_q\). This is also the exact minimum-cover formula on the restricted source \(\beta^q\).
