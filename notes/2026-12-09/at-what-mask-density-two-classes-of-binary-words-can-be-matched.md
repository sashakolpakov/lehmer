# At what mask density two classes of binary words can be matched

Fix \(x\ne0\) in any field, a width \(n\ge1\), and let \(r\) be the largest number of the original \(n\) powers whose binary subset sums are distinct. Put \(\delta=r/n\). Retain the positions \(0,\ldots,n-2\) independently with probability \(\theta\), reveal their set \(A\), and write \(\mu_A\) for the endpoint law of independent fair bits on \(A\). Test the final step \(v=x^{n-1}\). Define
\[
 T_A=\|\mu_A-\mu_A(\cdot-v)\|_{\rm TV},\qquad M_A=1-T_A,\qquad
 \overline M_\theta=\mathbb E M_A .
\]
At a fixed revealed mask, \(M_A\) is the largest fraction of the tapes that can be matched one-to-one to tapes in the opposite final-bit class with the same endpoint. The bipartite graph splits into complete bipartite graphs on the two fibers of each endpoint. Their smaller sizes sum to \(2^{|A|}M_A\); the same quantity is the minimum number of vertices covering all the edges. The earlier first-bit test is the same observable after reversing the word and replacing \(x\) by \(x^{-1}\). Its (7) proves \(\overline M_\theta\le 2\theta/\delta\). [Random deletion and first-bit prediction](../../solved-conjectures/research/lehmer-mahler-measure/how-often-a-random-deletion-leaves-the-first-binary-power-distinguishable.md#how-often-a-sparse-mask-can-match-the-bit)

There are absolute \(c,C>0\) such that
\[
 \mathbb E T_A\le C\sqrt{\delta/\theta},\qquad
 \Pr\{T_A>C\sqrt{\delta/\theta}\}\le \exp(-c\theta/\delta)
       \quad(\theta\ge100\delta).                                        \tag{1}
\]
Consequently the first density where \(\overline M_\theta\ge1/2\), defined as \(1\) if there is no such density, lies between \(\delta/4\) and \(100\delta\). Also
\[
                  1+\sup_{0<\theta\le1}\overline M_\theta/\theta
                                  \asymp n/r .                            \tag{2}
\]
These are finite estimates for each list of powers. Their constants are independent of arity, field, order and width. The earlier supremum test characterized the divergence of \(n/r\) along a sequence. The finite comparison determines its size at the given multiplier.

## A first match at density of order \(r/n\)

For each width \(i\) let \(a_i(t)\) be the mean entropy, in nats, of its fair endpoint conditional on a revealed Bernoulli \(t\)-mask. Let \(I_i(t)\) be the conditional mutual information of a final fair bit after \(i\) earlier randomly retained sites, averaging over their mask. Then \(a_{i+1}-a_i=t I_i\): given retention at the final site, the entropy difference is precisely its information. After dividing by the final power, each added earlier site contributes an independent noise term when retained. Thus \(I_i\) is nonincreasing in \(i\).

On an \(m\)-site mask inside the \(n\) sites, the support has at most \(\sum_{j\le r}\binom mj\) points. Indeed the lexicographically least tape for each endpoint cannot shatter more than \(r\) coordinates, since every restriction of a least representative is itself least on that restriction. Sauer–Shelah gives the bound. With \(z=r/(r+m)\), the sum is at most \(z^{-r}(1+z)^m\le[e(1+m/r)]^r\). Jensen's inequality in \(m\) now gives
\[
 I_{n-1}(t)\le\frac{a_n(t)}{nt}
       \le\frac{\delta}{t}\bigl(1+\ln(1+t/\delta)\bigr).
\]
Pinsker's inequality for the posterior of the final bit gives \(\mathbb E T_A\le\sqrt{2I_{n-1}(t)}\). Indeed its mean absolute posterior bias is \(T_A\) when the bias is written as \(2\Pr(1\mid{\rm endpoint},A)-1\) inside the absolute value. At \(t\ge100\delta\) this proves \(\overline M_t\ge1/2\). Adding sites can only increase \(M_A\) by convolution. The archived upper bound then gives the asserted threshold and (2), using \(1/\delta<100\) in the regime \(100\delta>1\). [Finite support and fractional coloring](a-weighted-coloring-test-for-the-original-binary-positions.md)

## Many disjoint submasks inside one revealed mask

Assume \(\theta\ge100\delta\) and put \(s=\lfloor\theta/(100\delta)\rfloor\). Independently at each of the preceding positions, assign it to each one of \(s\) bins with probability \(\theta/s\), leaving it unused with probability \(1-\theta\). Their union has exactly the requested law. Each bin \(A_i\) has \(\mathbb E M_{A_i}\ge1/2\); the score is an increasing function of its site indicators. For \(S=\sum_i M_{A_i}\) one has \(\Pr(S<s/4)\le e^{-c_0s}\).

Here is the dependence detail. The zero-or-one bin membership vector at one site is negatively associated: for two increasing functions on disjoint coordinate groups the covariance is the negative product of their mean increments from the all-zero configuration. Independent site vectors preserve this property by conditioning successively, since averaging preserves monotonicity. The same inequality holds for decreasing functions on disjoint groups. Applying it successively to the nonnegative factors \(e^{-M_{A_i}}\), and using \(e^{-u}\le1-(1-e^{-1})u\) on \([0,1]\), gives \(\mathbb E e^{-S}\le\exp[-(1-e^{-1})s/2]\). Markov gives the claimed bound.

For fixed disjoint bins, the information about the final bit is at most \(3/(2S)\) when \(S>0\). To verify this, at bin \(i\) orient a maximum matching between two copies as edges of shift \(v\) on a single copy of the word set. Each tape has indegree and outdegree at most one. Picking alternate edges on paths and cycles produces disjoint pairs involving at least \(2M_{A_i}/3\) of the tapes. There are no loops since \(v\ne0\); the same fraction works for 2-cycles. Reveal the pair or singleton containing the sampled fair tape, independently in every bin. Each pair contributes a fresh fair bit of step \(v\). With \(J\) such pairs, the information about the last bit in the integer sum of \(J+1\) fair bits is at most \(1/(J+1)\), by the binomial posterior and the chi-squared upper bound for binary relative entropy. Reduction to actual field values cannot increase information. Integrating the generating function of the independent pair indicators gives \(\mathbb E[(J+1)^{-1}]\le(\sum_i\Pr(i\text{ paired}))^{-1}\le3/(2S)\). [Disjoint matching information bound](../../solved-conjectures/research/lehmer-mahler-measure/when-disjoint-repairs-force-slow-growth-of-binary-sums.md#extracting-independent-copies-of-the-same-jump)

For the union mask this gives \(T_A\le\sqrt{3/S}\) by Pinsker. Since \(T_A\) depends only on the union, any random refinement with \(S\ge s/4\) certifies its bound. The exponential tail and its integral prove (1); for \(\theta<100\delta\) the mean bound follows by enlarging \(C\). The square-root power in (1) is attained for the unrestricted class: at \(x=1\) in characteristic zero, \(r=1\), and conditional on \(|A|=k\) the variation is the central binomial atom, of order \(1/\sqrt{1+k}\). Thus the mean has that order with \(k\) replaced by \(n\theta\).

One common Bernoulli \(\theta\)-mask on the full word can be used to test multiple targets, removing the target itself for each test. For any chosen site, one of its two sides, including the site, has length at least \(n/2\) and rank at most \(r\); reverse and rescale if needed. Adding the selected sites from the other side cannot increase variation. For any \(k\) prescribed sites the failure probability for a simultaneous bound \(C'\sqrt{\delta/\theta}\) is therefore at most \(k e^{-c'\theta/\delta}\) when \(\theta\ge200\delta\).

## Covers by shared pieces of signed relations

Normalize the final step to one. An oriented primitive representation of one by earlier powers is a signed sum with that value having no nonempty vanishing subsum with the same signs. If any signed representation is present, removing cancelling subsums supplies a primitive one. A signed core is a prescribed set of earlier positions with specified signs. Give cores nonnegative weights \(w_C\) such that the weights of the cores contained, signs included, in each oriented primitive representation sum to at least one. For each fixed \(0<\theta\le1\) there is the sufficient test
\[
 \sum_C w_C(\theta/2)^{|C|}\le 1-\epsilon
      \quad\Longrightarrow\quad
          r/n\ge c\,\theta\epsilon^2 .                                  \tag{3}
\]
In particular the original weighted extraction covers a fixed fraction of the weight for *every* weight vector if \(\theta,\epsilon\) have fixed positive lower bounds. Translate a maximum dissociated set across the window to get fractional coloring number at most \((2n-1)/r\).

Indeed choose a maximum one-to-one matching on each revealed mask, and sample a uniform tape on its source side. Its probability of belonging to the matching is \(\overline M_\theta\). On a matched tape, orient the difference toward its partner to represent one. A signed core in that difference requires every prescribed position to be retained and every source bit to have the prescribed orientation. Before conditioning on a match this event has probability \((\theta/2)^{|C|}\). The fractional covering inequality shows \(\overline M_\theta\le\sum_Cw_C(\theta/2)^{|C|}\), and (1) gives (3). Equivalently in the slow regime one can select one compatible primitive from each matching edge to obtain a subprobability on primitives of mass at least \(1-C\sqrt{\delta/\theta}\), giving every prescribed signed core mass at most \((\theta/2)^{|C|}\). There is no cost depending on the maximal arity. A core can cover arbitrarily many returns at once. [Earlier bounds by counts and private erasures](../../solved-conjectures/research/lehmer-mahler-measure/how-many-minimal-signed-relations-small-dissociation-forces.md)

There is a sharper bound for unsigned support-minimal circuits. Put the sites in chronological order and, in a Bernoulli \(\theta\)-mask, keep every occupied site that completes no circuit whose other sites are earlier and occupied. The kept sites are dissociated, since the latest vertex of any contained circuit would have been rejected. The chance \(q_j\) of completing no such circuit given an occupied site with \(j\) predecessors decreases in \(j\) by geometric translation. Thus \(\theta n q_{n-1}\le r\). If a fractional cover of the last site's circuit links by unsigned cores has cost \(\sum_C w_C\theta^{|C|}\le1-\epsilon\), then \(q_{n-1}\ge\epsilon\) and \(r/n\ge\theta\epsilon\). Conversely one can select a circuit whenever its link is present to get mass at least \(1-\delta/\theta\) and codegrees at most \(\theta^{|C|}\) simultaneously for all unsigned cores.

## Exact matching at a golden radical

Let the positive real unit \(x\) satisfy \(x^b=\phi=(1+\sqrt5)/2\), or let \(x\) be a prime-field reduction at which all width-\(n\) binary equalities lift. For \(k=\lfloor(n-1)/(2b)\rfloor\),
\[
                \overline M_\theta=\frac{\theta^2}{4}
                    \sum_{j=0}^{k-1}
                         \left(\frac{\theta(1-\theta)}2\right)^j .        \tag{4}
\]
The empty sum is zero. The native powers in the \(b\) residue lanes are independent over \(\mathbb Q(\phi)\). Other lanes therefore contribute identical independent factors to the two endpoint laws, leaving their overlap unchanged. The same statement at a faithful reduction follows from the equality of the two-class endpoint partition. [Golden radical degree and faithful reduction](the-least-period-of-a-proper-palette-at-high-order-golden-radicals.md)

Normalize the target to one. In its lane the earlier positions have sizes \(\phi^{-1},\phi^{-2},\ldots\), ending at a finite index. The total of the available terms beyond the first is strictly below \(\sum_{j\ge2}\phi^{-j}=1\). Hence any pair realizing a difference of one must use the first position in a fixed orientation. An absent position gives zero overlap. If present, its forced fair orientation gives exactly one half times the overlap of the remaining law under translation by \(v=1-\phi^{-1}=\phi^{-2}\): in any pair of fibers with a common output *all* compatible tapes have the forced first orientation. Suppose the second position is also present. Its contribution makes the remaining law \((\tau+\tau(\cdot-v))/2\), whose overlap with its \(v\)-shift is \(1/2\) plus half the overlap of \(\tau\) with its \(2v\)-shift, by taking the common middle term out of each minimum. This latter overlap is zero, since all subsequent terms together have sum at most \(\phi^{-1}<2\phi^{-2}\). Thus a present pair gives exactly \(1/4\). If only the first is present, scaling by \(\phi^2\) gives one half times the same test two positions later. With fewer than two sites overlap is zero. Averaging over the two independent retentions and iterating proves (4).

At full retention and \(n\ge2b+1\), an unsigned circuit certainly reaches the last site, whereas the one-to-one matching covers only \(1/4\) of either tape class. The example includes the known high-order prime reductions. The criterion (3) still requires a uniform bound on the cost of cores at the original high-order multipliers; (1)–(4) do not establish that bound.
