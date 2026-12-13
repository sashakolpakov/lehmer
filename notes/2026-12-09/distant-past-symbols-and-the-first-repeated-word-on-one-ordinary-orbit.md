# Distant past symbols and the first repeated word on one ordinary orbit

Write \(n=\lfloor\log_2p\rfloor\), \(y\in\mathbb F_p^\times\), and let \(E=-\ln c_n(y)\), in nats, for the ordinary fair binary collision. Assume \(\operatorname{ord}_p(y)>p^{1/3}\). A symbol at site \(i\) is the bin containing \(u y^i/p\bmod1\) in a partition into \(L\ge2\) equal half-open arcs. In the prediction bounds the partition may be rotated separately at each known site. The frequency \(u\) can be uniform in the field, uniform on a coset of \(\langle y\rangle\), or equal to \(a\theta^s\) with \(a\ne0\) and \(s\) uniform on a prescribed interval of length between \(p^\kappa\) and \(\operatorname{ord}_p(\theta)\), for fixed \(\kappa>0\). The predictor knows the sampling law, the multiplier, the target index and all partitions. Its independent randomization is allowed.

## How much distant history remains useless

Fix a target site in a window of at most \(n\) consecutive sites. A rule adaptively queries up to \(k\) past symbols, all at least \(g\) sites earlier than the target. Put \(s_0=g/E\). There are positive constants such that for \(s_0\) sufficiently large and \(k\le c_L s_0\) **every** such rule has success probability at most
\[
                  \frac1L+O_L(e^{-a s_0})+O_{\kappa,L}(p^{-a_\kappa}).       \tag{1}
\]
The orbit term is unnecessary on the full field. Thus on a slow sequence with \(E=o(n)\), looking anywhere in the older half of the ordinary tape, even \(\asymp n/E\) adaptively chosen queries give vanishing advantage. A consecutive recent suffix of \(o(n)\) symbols does allow prediction with vanishing error on the full field and on whole high-order cosets.

Here are the native inputs used to prove (1). At \(t=n/E\) sufficiently large the observed-atom theorem supplies a nontorsion unit \(\alpha\) of degree \(d\le C E\) such that every modular integer relation of width \(n\) and coefficient two-norm at most \(\exp(c_0 t)\) vanishes at \(\alpha\). The negative log largest atom in that result lies between \(E/2\) and \(E\). It also gives \(\ln M(\alpha)\ll 1/t\), so Dobrowolski's degree estimate and \(d\le Cn\) imply \(t\ll(\ln(2n))^3\). There is an embedding with \(R=|\sigma\alpha|\) satisfying \(\ln R\ge c_1/d\), by Dimitrov. If a polynomial relation has nonzero coefficient on the target and coefficients of magnitude at most \(K\) on at most \(k\) earlier sites, its leading conjugate term strictly dominates all the others when \(kK R^{-g}<1\). [Observed-atom lift and its norm cutoff](../../solved-conjectures/research/lehmer-mahler-measure/how-much-history-a-predictor-of-prime-cycle-signs-needs.md#a-short-block-has-no-bounded-fourier-relation) · [House bound, Theorem 1](https://arxiv.org/abs/1912.12545)

Choose \(K=\lfloor e^{b s_0}\rfloor\) for a sufficiently small absolute \(b>0\). For large \(s_0\), the norm \(K\sqrt{k+1}\le e^{c_0 t}\) fits the lift and \(kK R^{-g}<1\). Translation of the window preserves modular vanishing; use its earliest site as degree zero in the lift. Thus no bounded Fourier relation on a query branch can involve the target. Relations confined to the queried inputs are allowed.

Independently shift the phase at each potentially queried site and at the target by a Fejér-kernel random variable of degree \(K\). The resulting symbol indicators, averaged over their shifts, are trigonometric polynomials of degree \(K\), mean \(1/L\), and Fourier one-norm \(O(\ln(2K))\). For one fixed site the probability of changing its true symbol is \(O_L(\ln(2K)/K+p^{-1}+\Delta\ln p)\), using the Fejér sine formula and the grid discrepancy of a boundary interval. Here \(\Delta=0\) for the full field and \(\Delta\ll_\kappa p^{-\gamma}\) on the sampling windows. The latter follows from Bourgain's incomplete geometric sum bound. A decision tree with \(L\) outcomes per query tests at most \(1+L+\cdots+L^{k-1}\) distinct sites. Repeated queries may be cached. Hence the true and the smoothed predictions can be coupled with error \(O_L(L^{k+1}(\ln(2K)/K+p^{-1}+\Delta\ln p))\). [Orbit exponential sum estimate, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

For any one leaf, multiply its smoothed input pattern indicator by the smoothed target indicator minus \(1/L\). The additive constant mode vanishes by the preceding relation test. Therefore its expectation vanishes on the full field and is at most \(\Delta(C\ln(2K))^{k+1}\) in modulus on the orbit window. Summing over the at most \(L^k\) leaves compares smoothed success to \(1/L\), including a leaf-specific predicted bin. Choose \(c_L\) small compared with \(b/\ln L\). The smoothing error is \(O_L(e^{-b s_0/2})\) apart from terms of size \(p^{-a_\kappa}\), since \(k\ln(2s_0)=O(t\ln(2t))=o(\ln p)\). This proves (1). If \(\ln R\) or the native degree is known, the same proof permits an absolute multiple of \(\min(t,g\ln R)\) in place of \(s_0\).

For the recent-suffix assertion use a common fixed partition and take \(E\le s<n\). With stationarity (uniform field or full coset), conditional entropy of the next symbol given the preceding \(s\) is at most \(H(X_0,\ldots,X_{s-1})/s\), by monotonicity and averaging the first \(s\) entropy increments. This applies up to \(o(1)\) also on every prescribed orbit window with \(\theta=y\): moving the initial exponent by at most \(s\) gives total variation at most \(s/|I|\). The entropy of a word of at most \(s+1\) symbols then changes by \(O(s^2\ln L/|I|+h_2(s/|I|))=o(1)\), by coupling. This bounds the error in comparing the terminal conditional entropy with each of the preceding entropy increments.

The binned-entropy covering proof applies at width \(s\) itself. With \(E_s=-\ln c_s(y)\le E\) it gives \(H(X_0,\ldots,X_{s-1})\ll_{\kappa,L} E_s\ln(2+s/E_s)+o(1)\): choose net precision \(E_s/(20Ls)\) there. The smoothing discrepancy is \(o(n^{-2})\) so these errors are uniform over \(s\le n\). The function \(x\ln(2+s/x)\) is increasing. MAP error is at most conditional entropy because \(-\ln\max_a P(a)\ge1-\max_a P(a)\) for each conditional law. Consequently the recent-suffix predictor has error
\[
        O_{\kappa,L}\bigl((E/s)\ln(2+s/E)\bigr)+o(1).                    \tag{1a}
\]
For fixed desired error a sufficiently large fixed multiple of \(E\) past symbols suffices on a slow sequence. Every \(s/E\to\infty\) suffices for vanishing error. A bounded suffix fails along a genuinely slow sequence since fixed consecutive tuples tend to independent uniform bins by the low-coefficient lift and \(d\to\infty\). [Binned entropy, (6)](occupation-of-an-additive-arc-on-one-stride-inside-the-original-powers.md#information-shared-by-the-classes-at-typical-frequencies) · [Earlier short-block and two-query bounds](../../solved-conjectures/research/lehmer-mahler-measure/how-much-history-a-predictor-of-prime-cycle-signs-needs.md)

## Three arbitrary semicircle queries

There is a separate restriction without any gap before the target. On every eligible sequence with \(E=o(n)\), three adaptive binary queries at arbitrary earlier sites of the \(n\)-window predict the target semicircle sign with success at most
\[
                             \frac12+\frac1{54}+o(1).                        \tag{2}
\]
Every query branch with an advantage bounded away from zero must use three previous lags \(a,b,a+b\) for some distinct positive \(a,b\). In particular, if all permitted lag triples avoid this form, the success is at most \(1/2+o(1)\).

Use \(\pm1\) signs and fix any four distinct sites including the target. At the native unit of (1), all triples of distinct powers are linearly independent over \(\mathbb Q\) for sufficiently slow inputs. Indeed a unit of small positive log measure is reciprocal, and a three-term rational relation at such a unit and its inverse forces a nonzero power into a quadratic field. Taking the norm of \(\alpha\) to the power field then gives a nontorsion unit of degree at most two and measure at most \(M(\alpha)\), which contradicts \(M(\alpha)\to1\). The same argument excludes binomials. The bound for triples and finite Fourier truncation show that their joint signs are uniform up to \(o(1)\), uniformly over all these masks. [Three-term calculation](../../solved-conjectures/research/lehmer-mahler-measure/how-much-history-a-predictor-of-prime-cycle-signs-needs.md#a-short-block-has-no-bounded-fourier-relation)

For any fixed coefficient height \(K\), every four-term native relation of height at most \(K\) must be reciprocal up to sign for sufficiently slow inputs. Otherwise the primitive width after removing the gcd \(\ell\) of exponent differences is bounded in terms of \(K\). The degree of \(\alpha^\ell\) is bounded, and the relative norm of \(\alpha\) to that field leads to the same contradiction by finite degree and Northcott. Thus a contributing four-coordinate mask must be a parallelogram, and its primitive relation has coefficient moduli \((|A|,|B|,|B|,|A|)\) in increasing exponent order. The rational relation space has rank one since every triple is independent. The coprime magnitudes \(|A|,|B|\) are unequal, since if they agreed the reciprocal or antireciprocal quadrinomial would factor into signed binomials and have only torsion roots. [Bound for nonreciprocal four-term hosts](../../solved-conjectures/research/lehmer-mahler-measure/a-degree-bound-in-the-coefficient-height-for-reciprocal-factors-of-quadrinomials.md)

Smooth at a fixed Fejér degree \(K\). The nonzero Fourier coefficients of a shifted semicircle sign vanish on even frequencies and have magnitude at most \(2/(\pi|h|)\) at odd frequencies, including after smoothing. Only integer multiples of the primitive relation can contribute a constant mode. A relation with either modulus even gives zero contribution. With both odd, the magnitude of the four-sign moment is at most
\[
 \left(\frac2\pi\right)^4
      \frac{\sum_{s\in\mathbb Z\ {\rm odd}}s^{-4}}{|A|^2|B|^2}
        =\frac1{3|A|^2|B|^2}\le\frac1{27}.                              \tag{3}
\]
If the chosen Fourier box contains no relation the moment is zero. For sufficiently large \(p\) every modular relation in the box lifts to the native field; it suffices that contributing modes are a subset of the displayed multiples. The orbit law adds \(o_K(1)\) from nonconstant modes. Removing the smoothing costs \(O(\ln(2K)/K)+o_K(1)\). First let \(p\to\infty\), then \(K\to\infty\).

On each adaptive leaf query positions and prescribed answers are fixed. Their joint probability is \(1/8+o(1)\) for three distinct positions. Fourier expansion of their indicator shows the posterior mean of the target sign has absolute value at most the bound (3) plus \(o(1)\), because all target-containing lower moments vanish. For fewer distinct positions it is \(o(1)\). Predicting a sign from a conditional mean of absolute value \(b\) succeeds at most \((1+b)/2\). This proves (2) and its lag restriction.

For the canonical common sign \(+1\) on \([0,1/2)\), the four-sign moment has all subsequential limits in
\[
     \{0\}\ \cup\ \{1/(3A^2B^2):\ A,B\ \text{distinct positive coprime odd integers}\}.
\]
Indeed a nonzero limit supplies a bounded modular Fourier relation along a subsequence by fixed-degree smoothing. Divide by its content modulo \(p\) and stabilize the primitive ordered coefficient vector on a further subsequence. All its multiples vanish modulo \(p\); for each fixed new smoothing cutoff the lifted relations still lie on its rational line. The Fourier coefficients of this sign are \(2/(i\pi h)\) at nonzero odd \(h\). Their fourfold products on that line are positive because the paired entries give positive product. First take the prime limit at fixed Fejér cutoff, then let the cutoff increase, using summability of \(h^{-4}\). This gives zero if one primitive coefficient is even and the stated value otherwise.

## Arbitrary adaptive probes after deleting a sparse set of lags

There is a stronger separation of full-history prediction from a small number of queries. Along a sequence with \(t=n/E\to\infty\), choose
\[
       k=\left\lfloor c_L(\ln t/\ln\ln(3t))^{1/5}\right\rfloor.
\]
At each mark there is a set of at most \(t^{1/3}\) forbidden lags, all among the most recent \(O_L(kE)\) positions, with both following properties. Every adaptive \(k\)-query predictor using only the permitted lags in the entire width-\(n\) history succeeds with probability at most \(1/L+o(1)\). On the stationary field, whole cosets, or long windows of the \(y\)-orbit, the most recent \(O(\sqrt{nE})\) symbols with those same lags deleted still predict the target with error \(o(1)\), for a common fixed bin partition. Both statements concern the same target and the same observations. The forbidden set is independent of the sampled frequency.

Take \(K=\lceil\exp(C_L k)\rceil\) with \(C_L\) sufficiently large. Every bounded modular relation on at most \(k\) past lags and the target lifts, since \(K\sqrt{k+1}\le \exp(c_0t)\) eventually. Partition its terms into minimal vanishing native subsums, and take the part containing the target. For \(s\le k\) past sites in this part, divide its equation by the target term. It is a nondegenerate equation
\[
               \sum_{i=1}^s a_i \alpha^{-\ell_i}=1
\]
with rational nonzero coefficients \(a_i\) coming from ratios of nonzero integers of magnitudes at most \(K\). For each coefficient tuple the group \(\langle\alpha\rangle^s\) has rank at most \(s\). The number of nondegenerate solutions is at most \((8s)^{4s^4(2s+1)}\). Different lag tuples give different group points because \(\alpha\) is nontorsion. Thus the number of all such tuples for all \(s\le k\), limiting the original integer coefficient tuples by \((2K)^{s+1}\), is at most \(\exp(C'_L k^5\ln(2k))\). The case \(s=1\) has at most one solution per tuple. [Amoroso–Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

From each tuple exclude its most recent lag \(\ell_{\min}\). At a largest conjugate the displayed equation implies \(R^{\ell_{\min}}\le sK\), hence \(\ell_{\min}\le C d\ln(sK)=O_L(kE)\). Choose \(c_L\) small enough that the total number of exclusions is at most \(t^{1/3}\). No bounded modular Fourier tuple from the allowed queries can now involve the target. The decision-tree smoothing proof of (1) gives the first assertion with error tending to zero: the smoothing error is \(O_L(L^{k+1}\ln(2K)/K)\), and the orbital Fourier error is \(p^{-\gamma+o(1)}\).

For the second assertion set \(m=\lceil\sqrt{nE}\rceil\). The omitted lags all occur within the most recent \(O_L(kE)=o(m)\) sites. In chronological order fill each missing symbol, and last the target, using (1a) with \(m\) preceding symbols. Before the first such update, a full contiguous \(m\)-symbol history is available within the most recent \(2m\) sites. On the event that earlier updates were correct, a given erroneous update is included in the error event of its predictor supplied with the true history. Each such oracle error has probability \(O_{\kappa,L}(\ln(2t)/\sqrt t)+o(n^{-1})\); the negligible term here follows from the orbit discrepancy and the \(O(n^2/|I|)\) shift comparison in (1a). The union bound over at most \(1+t^{1/3}\) updates tends to zero. The algorithm needs only the actually retained symbols.

For fixed \(k,L\) and allowed advantage \(\eta>0\), the same argument with a sufficiently large fixed \(K=K(k,L,\eta)\) bounds the number of forbidden lags by a constant depending only on these parameters. When \(k=3\) any detectable four-coordinate tuple uses the whole three-lag set by triple independence, so at most a bounded number of lag triples at each mark can have four-sign moment of magnitude greater than \(\eta\).

## How soon the actual word can repeat

Now use a common fixed partition with \(L\ge5\), and let \(r=r_n(y)\) be the binary dissociated rank. At a start \(u\ne0\) write \(X(u)\) for its \(n\)-symbol word and let \(T_\delta(u)\) be the first \(\ell\ge1\) for which \(X(y^\ell u)\) and \(X(u)\) differ at at most \(\delta n\) positions. This time is at most the multiplicative order. Put \(c_L'=\cos(2\pi/L)>0\). For any fixed \(0\le\delta<c_L'/(1+c_L')\) and any allowed multiplicative sampling window,
\[
 \Pr(T_\delta\le M)\le 2M e^{-b r}\quad(1\le M<\operatorname{ord}_p(y)),
 \qquad b=b(\kappa,L,\delta)>0.                                         \tag{4}
\]
On each whole coset of \(\langle y\rangle\) one has
\[
       b' r-O(1)\le\mathbb E\ln T_\delta
          \le\mathbb E\ln T_0\le H(X)\le C_{\kappa,L}E\ln(2n/E)+o(1).    \tag{5}
\]
The constants in (5) apply to cosets of order \(>p^{1/3}\). Thus typical first repeat time is \(\exp(o(n))\) on each such orbit precisely along sequences of subexponential ordinary support, while times below \(\exp(c r)\) capture a vanishing proportion when \(r\to\infty\).

For a specified nonperiod lag \(\ell\), equality of the symbols at site \(j\) implies \(\|(y^\ell-1)uy^j/p\|\le1/L\). Choose a dissociated set of \(r\) exponents in the \(n\)-window and use its \(2n-1\) translates which can meet the window, clipping each to the window. Every site occurs \(r\) times among these masks. Put \(h=(y^\ell-1)u\) and on each clipped mask \(D\) consider the nonnegative product
\[
                   R_D(h)=\prod_{j\in D}(1+t\cos(2\pi h y^j/p)).
\]
Each product has full-field expectation one by dissociation and expectation \(1+o(1)\) on the specified window by choosing \(t>0\) sufficiently small in terms of \(\kappa\), as in (5) of the occupation note. This is uniform in the lag because scaling the orbit by \(y^\ell-1\ne0\) preserves the exponential-sum bound. If the mismatch count is at most \(\delta n\), the average of \(\ln R_D\) over the masks is at least
\[
 \frac{nr}{2n-1}\big[(1-\delta)\ln(1+t c_L')+\delta\ln(1-t)\big]\ge b r.
\]
The derivative of the bracket at zero is positive by the assumed cutoff; choose \(t\) small accordingly. Arithmetic-geometric mean then puts the average of \(R_D\) above \(e^{b r}\). Its expected value is at most two, proving the single-lag bound and (4) by a union bound. In particular, on whole cosets choose \(M=\lfloor e^{b r/2}\rfloor\) reducing \(b\) in advance so \(M<\operatorname{ord}_p(y)\). This gives the lower mean bound in (5).

For the exact return, condition on a symbol word of positive coset probability \(\pi\). On that finite orbit the successive gaps between occurrences of the word sum to the orbit length. Thus \(\mathbb E[T_0\mid X]=1/\pi\), and Jensen gives \(\mathbb E[\ln T_0\mid X]\le-\ln\pi\). Average and apply the binned entropy bound to prove (5). If \(\log |S_n(y)|=o(n)\), Markov gives \((\ln T_\delta)/n\to0\) in probability. Conversely, if \(r/n\) is bounded below on a subsequence, (4) gives \(\ln T_\delta\gg n\) with probability tending to one there. The binary Sauer bound converts \(r=o(n)\) to \(\log |S_n(y)|=o(n)\). The lower and upper time scales in (5) still depend on the multiplier; a fixed uniform exponential growth statement remains open.

## Removing the logarithmic loss for approximate repetitions

For every fixed \(\delta>0\), on every long sampling window \(I\) of the actual \(y\)-orbit (including the whole orbit), the stronger upper bound is
\[
 \Pr(T_\delta>M)\ll_{\kappa,L,\delta}\exp(-c\ln M/E)+p^{-c_\kappa}
          \quad(1\le M\le |I|),\qquad
                   \mathbb E\ln T_\delta\ll_{\kappa,L,\delta} E.         \tag{6}
\]
This also holds for a window of a coset, by changing the initial scalar. The lower bound (4) remains valid through the stated fixed Hamming tolerances.

For \(0<\epsilon<1/4\), a maximal disjoint packing of translates of \(B(\epsilon/2)\) covers the field by the same centers with radius \(\epsilon\) in the metric \(\max_{j<n}\|(u-u')y^j/p\|\). The fixed-arc estimate bounds the number of centers by \(N\le\exp(C E\ln(4/\epsilon))\). Assign each frequency one covering center. Points with the same center are within \(2\epsilon\) coordinatewise. A starting frequency has more than \(\delta n\) phases within \(2\epsilon\) of a boundary with probability at most \(O_{\kappa,L,\delta}(\epsilon+p^{-c_\kappa})\), by averaging the grid discrepancy on the boundary arcs and Markov. At every other start, the recurrence of its center label gives a \(\delta n\)-Hamming repeat of its actual word.

For each center label, the starts in \(I\) whose next occurrence of that label is farther than \(M\) are separated by more than \(M\) exponent steps. There are at most \(1+|I|/M\) such starts per label. When \(M\le |I|\) this contributes probability at most \(2N/M\). Take \(\epsilon=4M^{-1/(2CE)}\) when this is below \(1/4\); otherwise the probability bound in (6) is trivial after adjusting the constant. This proves the tail bound (decreasing \(c\) using \(E\ge\ln2\)). To integrate beyond \(M=|I|\), use its tail bound there, \(|I|\ge p^\kappa\) and the deterministic return \(T_\delta\le p\). The term \((\ln p)\exp(-c\kappa\ln(p)/E)\) is \(O_\kappa(E)\). Integration of the displayed bound up to \(\ln |I|\) costs \(O(E)\) as well, proving the mean estimate.
