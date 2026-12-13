# Which random signed words detect a quadratic packet of slow roots?

Fix a nontorsion algebraic unit \(\alpha\) with logarithmic Mahler measure \(H<\delta\ln2\), where \(0<\delta<1\). Write \(P\) for its monic minimal polynomial, \(d=\deg P\), and \(r\) for the least number of nonzero terms in a signed polynomial vanishing at \(\alpha\). Here a signed polynomial has coefficients in \(\{0,1,-1\}\). The support estimate \(\ln|S_j(\alpha)|\le jH+O_\alpha(\ln(2j))\) on the binary subset sums gives existence of such a polynomial, and nontorsion gives \(r\ge3\). Fix a least-arity word \(F\), shift off its initial zeros and put \(s=\deg F\).

There is a fixed \(a>0\) sufficiently small in terms of \(\alpha,\delta,F\) with the following property. Use the integers
\[
 \mathcal B_n=\{b:an\le b\le2an,\ (b,I)=1\},
\]
where \(I\) is the content of the vector of \(\alpha\) in the free unit group of \(\mathbb Q(\alpha)\) modulo torsion. For each \(b\) the polynomial \(P(T^b)\) is irreducible: the relative norm of a root of \(T^b-\alpha\), tested on a primitive coordinate of the unit group, gives \(b\mid I[\mathbb Q(\alpha,\alpha^{1/b}):\mathbb Q(\alpha)]\). There are \(\asymp n\) distinct polynomials, of \(bd\) distinct conjugate roots each. Each root \(\beta\) has \(|S_n(\beta)|\le2^{\delta n}\) since there are \(b\) residue lanes, each long enough for the fixed support estimate. Distinct \(b\) give different irreducibles. All \(\asymp n^2\) roots remain distinct slow multipliers of order \(>2n^2\) at the designated split prime of width \(n\), and their entire binary partitions are preserved. [Split-prime correspondence and the native quadratic packet](a-quadratic-count-of-slow-multipliers-in-one-split-cyclic-group.md)

An exchangeable signed word \(W\) is a random word of width \(n\) whose distribution is invariant under permutations of its sites. Allow any mixture of prescribed numbers of zeros, plus signs and minus signs. Define a hit by \(W\ne0\) and \(P(T^b)\mid W\). For every such law, uniformly in \(b\in\mathcal B_n\),
\[
 \Pr(\text{hit at }b)\ll n^{1-r},\qquad
 \Pr(\text{any hit in }\mathcal B_n)\ll n^{2-r}.                         \tag{1}
\]
There is one exchangeable law giving matching lower bounds in both assertions, for every large \(n\). Constants can depend on the fixed source and band. These upper bounds apply to any one fixed generator from each factor at the split prime as well as to simultaneous tests of all the roots.

## Sparse and dense compositions

For a fixed composition let \(j\) be the number of occupied sites. Their support is a uniform \(j\)-subset. The first \(b\) powers of \(\beta\) are independent over its \(b\)-th power field. Thus every occupied lane of a vanishing word must itself be a nonzero signed return at a conjugate of \(\alpha\), and must have at least \(r\) sites. Each lane has length at most a fixed \(L\).

If \(1\le j<r\), the probability is zero. For \(r\le j\le c n\) write \(h=\lfloor j/r\rfloor\), and take \(c>0\) sufficiently small depending only on \(a,L,r\). A successful support uses at most \(h\) lanes, so the number of possible supports is at most \(\binom bh 2^{Lh}\) by padding to exactly \(h\) lanes. Since \(h\le b\), the binomial upper bound and \(\binom nj\ge(n/j)^j\) give
\[
 \Pr(\text{hit at }b)\ \le\ [C(j/n)^{1-1/r}]^j .                       \tag{2}
\]
Indeed \(h\ge j/(2r)\) and \(h\le j/r\). For \(r\le j\le 3r\) the right side is \(O(n^{1-r})\). For \(3r<j\le\sqrt n\) it is at most \([C n^{-(1-1/r)/2}]^j=O(n^{1-r})\). For \(\sqrt n<j\le cn\), shrink \(c\) so the base is at most \(1/2\).

For \(j>cn\), take independent digits with the empirical probabilities of this fixed composition. Conditioning on the exact composition costs at most \((n+1)^3\): its counts are a mode of this multinomial law and there are at most \((n+1)^3\) count vectors. Some nonzero symbol has probability at least \(c/2\). Any lane constant at that symbol has nonzero value, since the geometric sum at \(\alpha\) is nonzero. Under the independent law the lanes therefore all vanish with probability at most \([1-(c/2)^L]^b\). The polynomial conditioning cost still leaves exponential decay. These bounds include every sign imbalance and establish (1) by mixing and the union bound.

For the reverse inequalities, permute the signs of \(F\) together with enough zeros to fill the word. There are \(\asymp_F n^r\) possible signed words, equally likely. Choose \(a\) above with \(2as<1/2\). For each indicated \(b\), the translates \(T^vF(T^b)\), \(0\le v<n-bs\), give \(\gg n\) different words, all hits. Words from different \(b\)'s are distinct since their support diameter is \(bs\). This proves the sharp lower bounds, also for every subfamily of \(\gg n\) denominators.

## A correlated family of tests with optimal linear size

For this packet the \(O(n)\) tests \(F(T^b)\), one per \(b\), capture all \(\asymp n^2\) roots. At least a constant times \(n\) nonzero tests are necessary by the degree bound. A uniformly selected eligible dilation already hits the packet with probability one.

The test list can also be made independent of the source. Take any \(l(n)\to\infty\) and include every nonzero signed \(D(T^b)\) of width at most \(n\) with \(D\) of width at most \(l(n)\), omitting repeats and initial monomial shifts. There are \(O(n3^{l(n)})\) tests. For each *fixed* seed that has a signed relation, this list eventually detects every full-degree radical of that seed having a collision at width \(n\). Indeed if \(w\) is the shortest signed width at the seed, the shortest width at any full \(b\)-th radical is exactly \(b(w-1)+1\): every nonempty returning lane must span at least \(w\) seed positions, and a dilation of a shortest seed relation attains equality. This holds at the designated split prime for those native labels. Choosing \(l(n)=o(\ln n)\) gives \(n^{1+o(1)}\) tests. The onset depends on the seed.

## The obstruction at primes of natural binary width

Put \(n=\lceil\log_2 p\rceil\) and fix the seed and band as above. On every prime dyad \(X<p\le2X\), apart from \(O_\alpha(X^{1/2}(\ln X)^C)\) primes, modular reduction adds at most \(X^{-1/2}\) to the probability in either part of (1), simultaneously for every exchangeable law and every choice of residue roots in the entire band. To see this, for each of the at most two widths and every exact sign composition draw one uniform word of that composition. For each \(b\) discard the native hits and the zero word. Every prime on which a remaining tape hits some residue root of \(P(T^b)\) divides its nonzero resultant. Its logarithm is at most \(bd\ln n+nH\), so it has \(O_\alpha(\ln n+1)\) dyadic prime divisors. Average before summing over the \(O(n)\) denominators and the \(O(n^2)\) compositions. Markov now bounds the proportion of extra hits of *any* factor under every composition, including after selecting the slow roots at the prime. Mixing gives the stated assertion.

For \(\alpha=(1+\sqrt5)/2\), \(r=3\). At every \(\delta>\log_2\alpha\), on a fixed positive lower proportion of prime dyads there are \(\gg n\) slow generators of one order \(>\sqrt p\) from the indicated band, but the optimal exchangeable probability of detecting any of them is only \(\asymp1/n\). Indeed on a positive lower proportion one can select a seed reduction \(z\) of order \(>\sqrt p\) and \(\gg n\) denominators in the fixed interval coprime to \((p-1)I\). Each gives the same-order generator \(z^{b^{-1}\bmod\operatorname{ord}(z)}\); these are distinct since their denominators are less than the order. The high-order statement follows from the fixed-seed prime-ideal and near-square-root divisor exclusions; the coprime count in a fixed band follows by a fixed wheel and the small reciprocal sum of the remaining prime factors of \(p-1\). The matching lower proof in that band uses the same \(\gg n\) translates per surviving denominator. [High orders of fixed-seed reductions](how-many-radicals-can-stay-near-the-limiting-dissociated-rank.md#exact-contribution-from-one-fixed-seed) · [Coprime denominators in a fixed interval](when-fractional-powers-can-both-have-small-binary-entropy.md)

Under failure of Lehmer, at any fixed \(0<\delta<1\) one may choose sources of \(H<\delta\ln 2\) with \(r\) exceeding any prescribed constant. The cited sparse-relation exclusion also supplies a fixed finite list of such seeds giving a positive lower dyadic prime proportion with eligible high-order reductions, so the preceding transfer applies there using common constants and a sufficiently narrow fixed band. In particular for any fixed \(A\) one can take \(r>A+2\). Then \(n^A\) exchangeable tests have probability \(o(1)\) of hitting even one member of the selected packet, both at the split prime and on the indicated natural-width primes. The same union bound permits dependence between tests, or adaptive choices whose conditional laws remain exchangeable. This obstruction concerns these word laws and the selected packet. It leaves the total count of unrelated slow native factors open. [Small units without any prescribed bounded-arity relation](slow-binary-multipliers-without-sparse-relations-of-any-native-width.md)

## The exact information cost of selecting the positions

For any law \(\nu\) on signed words, let \(\nu^{\rm sym}\) be its law after an independent uniform site permutation. Relative entropy \(D(\nu\Vert\nu^{\rm sym})\) measures the departure from a uniform choice within the observed sign composition. For a hit event \(A\), put \(Q_*=\max_{\mathcal C}\Pr_{\mathcal C}(A)\) over uniform laws on individual sign compositions. For any \(0<Q_*<1\) and \(Q_*\le s_0\le1\) there is the finite identity
\[
 \inf_{\nu:\nu(A)\ge s_0}D(\nu\Vert\nu^{\rm sym})
 =s_0\ln\frac{s_0}{Q_*}+(1-s_0)\ln\frac{1-s_0}{1-Q_*}.              \tag{3}
\]
Below that range the infimum is zero. Indeed binary data processing bounds the divergence below by the Bernoulli divergence of \(\nu(A)\) against \(\nu^{\rm sym}(A)\le Q_*\). This is minimized at \(s_0,Q_*\) under the indicated inequalities. For equality, stay in any maximizing composition and put masses \(s_0,1-s_0\) uniformly on its success and failure sets respectively. Symmetrization recovers the original uniform composition, proving the identity including \(s_0=1\).

Consequently a test succeeding with certainty on the whole-packet hit event requires exactly \((r-2)\ln n+O(1)\) nats of position information, while a specified factor costs \((r-1)\ln n+O(1)\). These are the optima over all signed-word laws. The matching counts above give both constants also at the selected natural-width primes and their packets of at least a constant times \(n\) distinct denominators. For a fixed positive success probability \(s_0<1\), the respective logarithmic coefficients are multiplied by \(s_0\).
