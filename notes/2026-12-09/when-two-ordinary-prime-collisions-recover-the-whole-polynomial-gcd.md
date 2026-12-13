# When two ordinary prime collisions recover the whole polynomial gcd

Let \(x\ne0\) belong to a field, and let \(W(T)=\sum_{j<n}(X_j-Y_j)T^j\) for two independent fair binary tapes. Sample \(W\) conditional on \(A=\{W(x)=0\}\). Normalize a nonzero word by removing its initial power of \(T\) and making it monic. Suppose every return at this width is divisible by a fixed monic \(D\in\mathbb Z[T]\) with \(D(0)\ne0\), and some nonzero signed returns of span at most \(\ell\) and weight at most \(w\) have normalized gcd exactly \(D\). All gcds and divisibilities of words are over \(\mathbb Q[T]\). A signed return has coefficients in \(\{-1,0,1\}\). The short returns in the assumption need only exist.

For each fixed \(k\ge2\), sample \(k\) independent collisions. The probability that a sample is zero or that their normalized gcd differs from \(D\) is
\[
       O_{\ell,w,k}(n^{-k/2}).                                             \tag{1}
\]
If \(D(1)\ne0\), it is also at least \(c^k n^{-k/2}\) for an absolute \(c>0\). The estimate is uniform in the field, in \(x\), and in the particular short returns with these parameters. In particular, two samples recover every irreducible factor with its correct multiplicity, with error of order \(1/n\) when \(D(1)\ne0\).

There is a sparse sampling law as well. Take two independent Bernoulli-\(u\) tapes, where \(0<u\le1/2\), \(u\to0\) and \(\ln(1/u)=o(\ln n)\), and again condition on their equality at \(x\). For fixed \(\ell,w,k\), with probability \(1-O(n^{-k/2+o(1)})\) their \(k\) sampled differences are all nonzero, have at most \(Cnu=o(n)\) terms apiece, and have normalized gcd \(D\). Each difference also has the law obtained by independently flipping the bits of a shared fair center with probability \(u\) on each of two tapes before imposing equality. Those two tapes have fair marginals and are correlated.

## A local change of a return

Write \(\lambda=u(1-u)\), the unconditional probability of each nonzero difference digit. This includes fair tapes at \(u=1/2\). Fix an irreducible monic factor \(Q\ne T\) of a normalized signed word, put \(F=Q^a\) with \(a=1+v_Q(D)\), and choose a short witness \(U\) with \(F\nmid U\). Trim and shift it to \([0,\ell)\). Such a shift preserves return since \(x\ne0\). Put \(J=A\cap\{F\mid W\}\). On any set of sites the difference of two independent identically distributed endpoints has its largest atom at zero, by Cauchy–Schwarz. This holds jointly in the additive group of the field and of \(\mathbb Q[T]/F\). Consequently deleting sites can only increase the joint zero probability.

Choose \(K\) shifts with disjoint translated supports of \(U\), whose powers of \(T\) are dissociated modulo \(Q\), meaning that all their binary sums are distinct. For each subset of these shifts, prescribe the difference \(+U\) on just its selected translates and require a joint return on all remaining sites. Its probability is at least \(\lambda^{w|I|}\Pr(J)\). It returns at \(x\) and has secondary endpoint \(U\sum_{i\in I}T^i\bmod F\). The endpoints are distinct since \(v_Q(U)<a\). Summing gives
\[
     \Pr_A(F\mid W)\le(1+\lambda^w)^{-K},\qquad
     K\ge\frac{b_{n-\ell+1}(Q)}{1+w(w-1)},                               \tag{2}
\]
where \(\Pr_A\) denotes the law conditioned on \(A\) and \(b_N(Q)\) is the largest dissociated set among the first \(N\) powers modulo \(Q\). Indeed at most \(w(w-1)\) other shifts can intersect a particular translated support. The same selection on all shifts gives \(K_0\ge(n-\ell+1)/(1+w(w-1))\) disjoint supports without dissociation. Allowing \(0,+U,-U\) independently on these copies and zero elsewhere shows
\[
    \Pr(W=0\mid A)\le
       \left(1+2\left(\frac{\lambda}{1-2\lambda}\right)^w\right)^{-K_0}.  \tag{3}
\]

## Torsion factors of small degree

Write \(Q=\Phi_q\). In each of the chosen disjoint copies, call the first tape active if its occupied pattern on the witness support is its positive-site indicator or its negative-site indicator. Switching these two patterns preserves the primary endpoint. Reveal the second tape, the inactive patterns, the active flags, and all other first-tape bits. Under \(A\), the two orientations on active copies are independent with the same success probability \(b\). Their odds lie between \((u/(1-u))^w\) and its inverse. In particular \(b(1-b)\ge c u^w\). For any \(s\) designated copies, the probability that all are active under \(J\) is at least \(\theta^s\), with \(\theta=2u^{2w}\). On each designated copy put both tapes at either of the two matching patterns, and use the deletion bound for the joint zero probability on the rest.

Place \(K_1\) disjoint copies in one residue class modulo \(q\). Write \(N_1\) for their active count. Conditional on the revealed data, if \(N_1>0\) the probability of secondary zero is at most \(C[u^w N_1]^{-1/2}\). In fact changing an orientation adds \(T^iU\bmod F\). Looking at the layer \(Q^g/Q^{g+1}\), \(g=v_Q(U)<a\), gives the same nonzero direction on the whole class. A specified value requires a specified binomial count, whose largest atom is bounded by \(C/\sqrt{b(1-b)N_1}\). Any fixed endpoint outside the relevant coset gives probability zero. Since \(\mathbb E[N_1\mid J]\ge\theta K_1\), weighting by \(N_1\) gives
\[
        \Pr_A(F\mid W)\le C\theta^{-1}u^{-w/2}/\sqrt{K_1}.           \tag{4}
\]
For \(q\ge3\), put a second group in a separate half of the physical word, using class 0 for one group and class 1 for the other. In the same layer the two directions are proportional to \(1,\zeta_q\) with the same nonzero scalar, hence independent over \(\mathbb Q\). The two binomial counts are independent after revealing the other data and both are prescribed. Now \(\mathbb E[N_1N_2\mid J]\ge\theta^2 K_1K_2\). Weighting by \(N_1N_2\) gives
\[
       \Pr_A(F\mid W)\le C\theta^{-2}u^{-w}/\sqrt{K_1K_2}.           \tag{5}
\]
For \(q=o(n)\) and fixed \(\ell,w\), each group permits \(K_i\gg_w n/q\) copies, by the same support conflict bound within its half. For \(q=1,2\) use (4) alone.

## Counting all possible extra factors

The normalized first nonzero sample has at most \(n\) irreducible factors. They are monic integer units since both end coefficients are signs. For nontorsion \(Q\) of degree at most \(n\), Dobrowolski's bound and the native finite-width rank lower bound give
\[
 b_N(Q)\gg N\min(1,\ln M(Q))\gg N
                  \left(\frac{\ln\ln(3n)}{\ln(3n)}\right)^3 .
\]
For all \(Q\), \(b_N(Q)\ge\min(N,\deg Q)\) by linear independence. [Native rank and factor estimates](../../solved-conjectures/research/lehmer-mahler-measure/how-two-original-binary-returns-isolate-their-common-algebraic-factor.md)

Condition on the first sample. By (2), the probability of any nontorsion excess in all remaining \(k-1\) independent samples is at most \(n\exp[-c_w (k-1)\lambda^w(n-\ell+1)(\ln\ln(3n)/\ln(3n))^3]\). Cyclotomic factors with \(\varphi(q)>C_{w,k}\lambda^{-w}\ln n\) similarly cost at most \(n^{-k/2-2}\) in total for a sufficiently large constant. For the other cyclotomics we can test each fixed \(q\) on all \(k\) samples before observing the first. The bound \(\varphi(q)\ge\sqrt{q/2}\) follows prime power by prime power. At fair activity the remaining \(q\) are \(O_{w,k}(\ln^2 n)\), so (5) costs \(O_{w,k}(n^{-k}\ln^{2k+2}n)\) in total at \(q\ge3\). The two orders \(q=1,2\) cost \(O_w(n^{-1/2})\) per sample by (4). Together with (3) this proves the upper bound in (1).

For the sparse activity, \(\lambda^w=n^{-o(1)}\), the cutoff leaves \(q=n^{o(1)}\), and the costs involving \(u^{-w}\) and \(\theta^{-1}\) in (4)–(5) are \(n^{o(1)}\). The same calculation gives the stated sparse error. The support size without conditioning has distribution \({\rm Bin}(n,2\lambda)\) and \(\Pr(A)\ge(1-2\lambda)^n\). A binomial tail above \(Cnu\), for a sufficiently large absolute \(C\), still costs \(\exp(-cnu)\) after conditioning. The common-center construction has the same independent symmetric difference digit law.

For sharpness at fair activity, the charge \(W(1)\) under \(A\) has variance at most \(n\) by the conditional exponential-moment bound for a linear statistic of the difference, with all weights one. The largest atom is zero by the joint two-tape Cauchy–Schwarz bound applied to \((W(x),W(1))\). At least \(3/4\) of its mass lies on \(O(\sqrt n)\) integers. Thus the probability of charge zero is at least \(c/\sqrt n\). If all \(k\) charges are zero then every sample has a factor \(T-1\) or is zero. This proves the lower bound when \(D(1)\ne0\). [Conditional exponential moments for a binary collision](../../solved-conjectures/research/lehmer-mahler-measure/what-binary-collision-covariances-measure-at-one-multiplier.md)

## Every large reduction of a fixed small Salem number

Fix a Salem number \(1<\beta<\sqrt2\) with minimal polynomial \(P\). Signed representations of order elements away from a finite interval give a fixed finite family of ternary returns whose Laurent gcd is precisely \(P\). The two end coefficients of \(P\) are units, so trimming each word gives the certificate used above. At every sufficiently large prime \(p\), every root \(x\in\mathbb F_p\) of \(P\bmod p\) has the native equality partition at the original width \(n=\lceil\log_2 p\rceil\). Indeed a signed word not vanishing at \(\beta\) has nonzero absolute norm at most \(n^{\deg P}\beta^{n-1}<p\). Consequently (1) applies with \(D=P\) at every such root, including order greater than \(\sqrt p\). Such high-order roots occur on a positive lower proportion of every sufficiently large prime dyad. To see this, the prime ideal theorem gives \((1+o(1))X/\ln X\) degree-one root pairs in \([X,2X]\), and the norm product for \(\beta^j-1\), \(j\le\sqrt{2X}\), costs at most \(X\ln\beta+O_\beta(\sqrt X)\) in log. Each discarded pair contributes at least \(\ln X\), counted by its own prime ideal; each rational prime supplies at most \(\deg P\) pairs. [Fixed finite signed witnesses](exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#isolating-the-fixed-salem-polynomial)

The same sampling argument works at moving marks whenever their true width-\(n\) divisibility and their short distinguishing witnesses are supplied. Bounds (2)–(5) show which constants depend on witness complexity. Arbitrary slowness alone does not supply this input. [Sparse families with extra common factors](the-integral-rank-and-common-factors-of-a-family-of-sparse-prime-returns.md)

## Uniformity up to linear radical degree

Both sampling conclusions hold with constants depending only on \(w,k\) when the witnesses and their gcd may vary with \(n\), provided their maximum span is at most \(n/4\) and their weight is at most \(w\). In each half of the word the permissible initial positions then contain an interval of length at least \(n/4-O(1)\). Thus (4)–(5) still use \(K_i\gg n/[q(1+w^2)]\) when \(q=o(n)\), while (2)–(3) retain \(n-\ell+1\ge3n/4\). These are the only span costs in the proof.

For the fixed Salem seed, write \(L_\beta,w_\beta\) for the largest span and weight of its fixed witnesses \(U_i\). Fix \(\ln\beta<\lambda_0<\ln2\). There is \(c_{\beta,\lambda_0}>0\) such that, outside at most \(X^{\lambda_0/\ln2+o(1)}\) primes in \((X,2X]\), the two sampling conclusions apply **simultaneously as bounds on the individual laws** at every root \(P(x^m)=0\) with \(m\le c_{\beta,\lambda_0} n\) and \(P(T^m)\) irreducible. Their target is \(D=P(T^m)\) and their constants are uniform in \(m\). Indeed the signed words \(U_i(T^m)\) have weight at most \(w_\beta\), span at most \(mL_\beta\), and normalized gcd \(P(T^m)\) by substitution in a polynomial Bézout identity. Take \(c_{\beta,\lambda_0}\le1/(4L_\beta)\). On each residue class modulo \(m\) the number of signed seed values at length \(j\) is at most \(e^{\lambda_0 j}\) for \(j\) sufficiently large. Reducing \(c_{\beta,\lambda_0}\) further therefore bounds the total number of native signed values by \(e^{\lambda_0 n}\). Each nonzero value has norm bounded by \(n^{m\deg P}e^{(n-1)\ln\beta}\), so can vanish over only \(O_\beta(1+m\ln n/n)\) primes of the dyad. Sum over \(O(n)\) radical degrees and the two possible widths. The same norm bound requires no exceptional primes whenever \(m(\deg P)\ln n+(n-1)\ln\beta<\ln p\).

To see that linear degrees occur at high order, fix a sufficiently large integer \(K>1/c_{\beta,\lambda_0}\) and take the largest prime \(m\le\lfloor\log_2X\rfloor/K\). Then \(m\sim n/K\) and \(P(T^m)\) is irreducible for all these sufficiently large prime exponents. Removing \(p=1\bmod m\) costs \(o(X/\ln X)\). Every remaining high-order seed reduction has a unique \(m\)-th root of the same order. Hence a positive lower proportion of each large dyad supplies a degree-linear example with the sharp fair error in (1). This uses \(D(1)=P(1)\ne0\). [Simultaneous native transfer and existence of the high-order radicals](the-omission-fraction-at-the-growth-rate-of-a-salem-unit.md#simultaneous-control-over-the-radical-degrees)

## An inverse statement at every multiplier

There is a conclusion without any native factor or finite-field sieve. Let \(G_{\rm full}\) be the monic normalized gcd of all nonzero width-\(n\) returns at the actual multiplier \(x\), and let \(G_w\) use only those of span at most \(n/4\) and weight at most \(w\). Assume this latter family is nonempty. Let \(\widehat G\) be the normalized gcd of \(k\ge2\) independent samples of the fair collision, with a zero sample counted as failure. Uniformly over all multipliers, at the given width,
\[
    G_{\rm full}\mid\widehat G\mid G_w
       \quad\text{except with probability }n^{-k/2+o(1)}
       \qquad (k\text{ fixed},\ w=o(\ln n)).                              \tag{6}
\]
In particular \(G_{\rm full}=G_w\) is a sufficient test for recovering the exact gcd in this moving regime. More generally take any fixed \(0<\epsilon<1\). If \(w\le(1-\epsilon)\log_4 n\), the analogous divisibilities of the **noncyclotomic parts with their multiplicities** hold with error at most \(\exp[-n^{\epsilon+o(1)}]\).

Indeed the first divisibility is deterministic on nonzero samples. For the second one, test \(Q^{1+v_Q(G_w)}\), choosing a witnessing short word from the definition of \(G_w\). This uses (2), (4) and (5) without requiring \(G_w\) to divide the sampled words beforehand. At fair activity (2) gives exponential loss with exponent at least \(c n4^{-w}(1+w^2)^{-1}(\ln\ln(3n)/\ln(3n))^3\) for every nontorsion \(Q\), before the union over the first sample's at most \(n\) factors. For the full statement take the cyclotomic degree cutoff \(C_k4^w(1+w^2)\ln n\). When \(w=o(\ln n)\) the remaining orders \(q\), all activity losses and the conflict degrees are \(n^{o(1)}\). Equations (3)–(5) give (6). The same full statement holds for the sparse law when \(u\to0\) and \(w\ln(1/u)=o(\ln n)\).
