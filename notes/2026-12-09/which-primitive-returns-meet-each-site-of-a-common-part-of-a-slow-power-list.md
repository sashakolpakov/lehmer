# Which primitive returns meet each site of a common part of a slow power list?

Let \(n=\lceil\log_2p\rceil\) at an odd prime, let \(\operatorname{ord}_p(x)>\sqrt p\), and let \(E\) be minus the logarithm of the fair binary collision probability at \(x\). Put \(h=E/n\). A primitive signed return is a zero sum at distinct physical sites with no proper nonempty zero subsum using its given signs. Identify simultaneous sign reversal. On a primitive support the orientation is unique up to this reversal, since the half-sum of two genuinely different signings would give a proper zero subsum.

Along any sequence with \(h\to0\), fix \(0\le\omega<1\). There is a common set \(J\) of \(m\ge(\omega-o(1))n\) original sites such that **every** \(i\in J\) lies on at least
\[
    \left(\frac{2(1-\omega)-o(1)}{h}\right)^{s_i-1}
\]
different primitive supports inside \(J\) of one size \(s_i\), where
\[
  c\left(\frac{\ln(1/h)}{\ln\ln(1/h)}\right)^{1/4}
     \le s_i \le (1+o(1))\,\frac{m h}{1-\omega}.                    \tag{1}
\]
The proof below gives \(m\ge[\omega+(1-\omega)\delta]n\) with an explicit \(\delta\to0\), including at \(\omega=0\). At that endpoint there is also a single arity \(s\) at which the number \(P_s\) of positioned primitive supports on the original list satisfies
\[
        (P_s/n)^{1/(s-1)}\ge(2-o(1))/h,\qquad
        c(\ln(1/h)/\ln\ln(1/h))^{1/4}\le s\le(1+o(1))E .           \tag{2}
\]
The [earlier whole-spectrum estimate](the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md) gives upper arity \((e/2+o(1))E\) for this base. Here the upper cutoff is the change count under an actual conditioned return law. A positive lower bound for \(h\) at every high-order mark remains open.

## Removing sites according to their actual collision probabilities

Write \(Z_J(t)=\sum_W t^{|\mathrm{supp}\,W|}\) over all signed returns, including zero and both signs. For \(0<t\le1/2\), let \(\nu_J\) be the endpoint law from independent digits \(0,1,-1\) with probabilities \((1,t,t)/(1+2t)\). Its Fourier factors \((1+2t\cos\theta)/(1+2t)\) are nonnegative. Thus its peak is at zero, and its zero probability decreases as sites are added or as \(t\) increases. In particular \(E_t(J)=-\ln\nu_J(0)\le E\). For every \(i\in J\) put
\[
 R_i=\nu_{J\setminus i}(x^i)/\nu_{J\setminus i}(0),\qquad 0\le R_i\le1.
\]
Convolution at this single site gives the exact increase
\[
 E_t(J)-E_t(J\setminus i)=\ln\frac{1+2t}{1+2tR_i}.
\]
Starting from any mask, remove a site whenever its current ratio is at most \(a<1\). The total number of removals is at most \(E/\ln[(1+2t)/(1+2ta)]\). At every remaining site the conditioned digit law given zero endpoint has occupation probability \(2tR_i/(1+2tR_i)>2ta/(1+2ta)\).

Under that same law, any prescribed signs on a set of \(l\) sites have joint probability at most \(t^l\). Indeed their weight is \(t^l\) times the remaining signed partition sum at a prescribed target, divided by \(Z_J(t)\). The remaining sum is maximized at zero and \(Z_{J\setminus I}(t)\le Z_J(t)\). Thus for the total number \(K\) of occupied sites and \(u\ge0\),
\[
  \mathbb E(e^{uK}\mid\text{return})
       \le (1+2t(e^u-1))^m .                                       \tag{3}
\]
Partition the actual signed tape into primitive parts by any rule. A specified family of disjoint oriented parts of total size \(l\) has probability at most \(t^l\) of occurring simultaneously. Each remaining site belongs to one of the selected parts with the lower probability just proved.

## Locating the arity at the prime

Let \(g=\lfloor c(\ln(1/h)/\ln\ln(1/h))^{1/4}\rfloor\) for a sufficiently small absolute \(c>0\). Take \(\delta=g^{-1/4}\), \(a=\delta^2\) and \(2t=(1+3\delta)h/(1-\omega)\). The deletion budget is at most \((1-\omega)(1-\delta)n\) for all sufficiently large \(n\). In particular every site in the final mask belongs to an observed part with probability at least \(ta\).

There are at most \(\exp(C s^5\ln(2s))\) possible primitive supports of size \(s\) incident to a given original site. Fix the sign there and apply the [nondegenerate prescribed-sum bound](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers) at the other \(s-1\) sites with their signs. For \(2\le s<g\) this is at most \(t^{-(s-1)/2}\). These arities contribute \(O(t^{3/2})=o(ta)\) to the probability for that site. By (3), the conditional probability that \(K>(1+\delta)2tm\) is at most \(\exp(-c'\delta^2tm)=o(ta)\). For the last comparison \(tm\gg_\omega\delta E\) and the [all-prime mask estimate](counting-subset-sums-by-the-number-of-sites-and-distinct-residues.md) gives \(E\gg\sqrt n\ln n\). Therefore at each site the total probability of medium-sized parts is at least \(ta/2\).

Write \(A_{i,s}\) for the number of such primitive supports at \(i\), allowing either orientation and counting its support once. If \(A_{i,s}<((1-\delta)/t)^{s-1}\) for every \(g\le s\le(1+\delta)2tm\), their incidence probabilities sum to at most \(2t(1-\delta)^{g-1}/\delta=o(ta)\). This proves (1). For the global bound, sum the incidence probabilities over all sites of \(J\) before taking an arity. If \(P_s/n<((1-2\delta)/t)^{s-1}\) throughout the same range, the sum is at most \(2tn\sum_{s\ge g}s(1-2\delta)^{s-1}=o(mta)\) since \(m/n\ge\delta\) at \(\omega=0\). This proves (2).

The leading arity in (2) is necessary over the wider logarithmic windows in the [generic prime example, equation (4)](the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md#sharpness-for-logarithmic-width-power-lists). There \(n=\lceil\ln p/h_0\rceil\) for fixed \(0<h_0<\ln2\), and all but \(o(p)\) multipliers have \(E/n\to h_0\). The proof there bounds \(P_s/n\le n^3 2^{s-1}\binom ns/(p-1)\) at every arity, with all present arities at least \(c_{h_0}n\). Put \(b=1-e^{-h_0}\). The binomial point-probability bound gives
\[
 \frac{\binom ns(e^{h_0}-1)^s}{(1+e^{h_0}-1)^n}
       \le e^{-nD_{\rm KL}({\rm Bern}(s/n)\|{\rm Bern}(b))}.
\]
The capacity in that example tends to \(2/(e^{h_0}-1)\). To attain that value asymptotically at fixed \(h_0\) one must have \(s/n\to b\). Sending \(h_0\downarrow0\) afterwards gives \(s/E\to1\). The width in this calibration depends on the fixed rate.

## The true support on a Bernoulli mask at a fixed source

Fix a nontorsion algebraic unit with finite minimum signed arity \(r\) and \(T\) shortest templates up to translation and simultaneous sign reversal. Independently retain each of the \(n\) sites with probability \(\theta\to0\) to get \(J\). Write \(S_J\) for its actual binary endpoint set. Then
\[
 \mathbb E\big[|J|\ln2-\ln|S_J|\big]
   =-\ln(1-2^{-r})\,T n\theta^r+O_\alpha(n\theta^{r+1}+\theta^r).
                                                                    \tag{4}
\]
If \(n\theta^r\to\lambda<\infty\), with probability tending to one the *entire* return polynomial is \(Z_J(z)=(1+2z^r)^{X_r}\), where \(X_r\) is the number of retained shortest supports and \(X_r\Rightarrow{\rm Pois}(T\lambda)\). On the same event the zeros all have modulus \(2^{-1/r}\) and satisfy \(z^r=-1/2\), each with multiplicity \(X_r\). When \(X_r=0\) the polynomial is constant. For \(n\theta^r\to\infty\), the support deficit in (4) divided by \(T n\theta^r\) tends in probability to \(-\ln(1-2^{-r})\).

Indeed the [fixed-source arity bound](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md) gives at most \(nC_\alpha^{s-1}\) primitive supports of size \(s\). Shortest supports number \(nT+O_\alpha(1)\) and have bounded overlap degree since their translation classes are finite. The expected count of retained longer supports plus intersecting pairs of retained shortest supports is \(O_\alpha(n\theta^{r+1})\). Delete a site from each such longer support and from the union of each intersecting pair to remove at least one member of the pair. If there were \(D\) obstructions this uses at most \(D\) deletions and destroys at most \(O_\alpha(D)\) retained shortest supports. Each deletion changes the support deficit by at most \(\ln2\).

In the remaining mask the only primitive supports are mutually disjoint shortest supports. Their endpoint tuples and all remaining digits combine injectively, since every colliding tape difference is a disjoint union of those primitive returns. Each shortest support has one doubleton and \(2^r-1\) distinct endpoints. This proves (4) and the polynomial identity when \(D=0\). The Poisson law follows by factorial moments. For \(k\) disjoint templates there are \((nT)^k+O_{\alpha,k}(n^{k-1})\) ordered choices and their joint retention probability is \(\theta^{kr}\). If there are \(c<k\) connected overlap components, there are \(O_{\alpha,k}(n^c)\) choices and at least \(cr+1\) distinct sites. Their contribution vanishes at bounded \(n\theta^r\). For \(n\theta^r\to\infty\), the same pair count gives \(\operatorname{Var}X_r=O_\alpha(n\theta^r)\). The deletion error is \(o(n\theta^r)\) in probability by Markov's inequality. These fixed-source limits apply at every prime reduction faithful through width \(n\), in particular all sufficiently large prime roots at \(n=\lceil\log_2p\rceil\) when \(M(\alpha)<2\). The [shuffled-interval threshold](the-first-noninjective-interval-in-a-random-order-of-binary-powers.md) uses a different sampling law and a different critical scale.
## Every fixed order of the thinned free energy

For the same fixed unit define \(D(A)=|A|\ln2-\ln|S_A|\) on finite sets of integer sites. For each fixed \(K\ge r\) there are constants \(d_j\), independent of \(K\), such that
\[
 \mathbb E D(J)=n\sum_{j=r}^K d_j\theta^j+
                 O_{\alpha,K}(n\theta^{K+1}+\theta^r).              \tag{5}
\]
The coefficients use only true endpoint partitions on finite sets. Join two integer sites in a graph when they occur together on a primitive support of size at most \(K\). This translation-invariant graph has finite degree and bounded edge length, because there are finitely many primitive shapes of these sizes. For a nonempty set \(A\) of size \(j\le K\) put
\[
 c(A)=\sum_{B\subseteq A}(-1)^{j-|B|}D(B).
\]
Then \(d_j\) is the sum of \(c(A)\) over the connected \(j\)-site sets with minimum zero. A disconnected \(A\) has \(c(A)=0\), since every primitive contained in \(A\) lies in one component, and the resulting endpoint partitions factor on every \(B\subseteq A\). This also explains why enlarging \(K\) preserves each earlier coefficient.

For a retained mask \(J\) let \(F_K(J)\) sum \(c(A)\) over its nonempty subsets with at most \(K\) sites. Deleting one site changes \(F_K\) by \(O_{\alpha,K}(1)\), since a site belongs to boundedly many connected sets of size at most \(K\). Remove all vertices in retained graph components of size greater than \(K\). Each such vertex belongs to a connected retained set of exactly \(K+1\) sites in the graph, so the expected cost is \(O_{\alpha,K}(n\theta^{K+1})\). Remove one site from every remaining primitive support of larger arity. This has the same expected cost by the all-arity bound. In the cleaned mask every primitive is confined to a component of at most \(K\) sites. Additivity on components and finite Möbius inversion give \(F_K=D\) there. The two deletion bounds show that \(\mathbb E|D(J)-F_K(J)|=O_{\alpha,K}(n\theta^{K+1})\). Direct averaging of \(F_K\) gives (5), with \(O_{\alpha,K}(\theta^r)\) for the bounded spans at the ends.

For example \(d_r=-T\ln(1-2^{-r})\), and \(d_{r+1}\ge0\) has an explicit formula. On \(r+1\) sites write \(u\) for the number of shortest supports present and \(v\) for the number of primitive supports of size \(r+1\). Every two different binary words with the same endpoint differ at at least \(r\) sites. Three such words would have total pairwise distance at least \(3r>2(r+1)\), whereas each binary coordinate contributes at most two. Each endpoint fiber thus has at most two words. Counting doubletons gives
\[
  c(A)=-\ln(1-u\,2^{-r}-v\,2^{-(r+1)})+u\ln(1-2^{-r})
       \ \ge\ 0 .
\]
Each \(r\)-site return supplies two doubletons on \(r+1\) sites and each full return supplies one. Both assertions use \(r\ge3\), which holds at a nontorsion unit. Summing this formula over the connected translation classes gives \(d_{r+1}\).

The same proof applies simultaneously to \(D_t(A)=\ln Z_A(t)\) for all real \(0\le t\le1/2\). Its change upon adding a site is \(\ln(1+2tR_i)\in[0,\ln2]\), and its partition function multiplies on the cleaned components. The remainder in (5) is uniform in \(t\), with first coefficient \(T\ln(1+2t^r)\). Both functions have a thermodynamic mean per site for every fixed \(\theta\), by superadditivity of their expectations on consecutive intervals and a linear upper bound. Therefore (5) supplies their expansions to every fixed order as \(\theta\downarrow0\).
