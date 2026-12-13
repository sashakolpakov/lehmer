# Which power-field drops amplify a common cyclic doubling test?

Let \(S_J(z)\) be the binary subset sums on exponent sites \(J\), and write
\(a_J(z)=\ln(|2S_J(z)|/|S_J(z)|)\). At the single prime \(p_N\) chosen by the finite splitting test, the marks of order \(>2N^2\) realize precisely the labeled binary and ternary partitions of all nonzero nontorsion algebraic numbers at width \(N\). Thus \(\ln K_N=\max_J\min_z a_J(z)\) can be evaluated on either list. A generic partition is realized at \(z=3\). All the marks below are evaluated at the original prime \(p_N\) for the indicated width. [Single-prime partition test and definition (10)](reading-the-logarithmic-measure-from-subset-sums-on-half-the-sites.md#an-equivalent-question-in-one-finite-cyclic-group-per-width)

## One mask for full radicals, partial degree drops and separated rows

Let \(U\ge2\), let \(t\ge3\) be odd, put \(w=\lfloor t/2\rfloor\), and take maximizers \(T\subset[0,U)\), \(R\subset[0,w)\) for \(K_U,K_w\). At width \(N=tU\) use the single mask
\[
                         J=tT+R.
\]
For a native label \(\beta\) write \(\gamma=\beta^t\), \(e=[\mathbb Q(\beta):\mathbb Q(\gamma)]\), \(d=[\mathbb Q(\beta):\mathbb Q]\), \(H=\ln M(\beta)\). Put \(f(U)=(\ln\ln(9U)/\ln(3U))^3\), and let \(P^-(t)\) be the least prime factor of \(t\). For every fixed \(0<\kappa\le1\),
\[
       a_J(\beta)\ \ge\ c_\kappa(\ln K_U)(\ln K_w)                     \tag{1}
\]
whenever **any** of the following holds:

* \(e=t\);
* \((t-w)H>d\ln(2et)\), where the \(e\) inside this logarithm is Euler's number;
* \(e\ge\kappa t\) and \(P^-(t)f(U)>C(\ln(2U)+1/\kappa)\), with absolute \(C\).

In particular (1) applies eventually at every fixed native label as \(t\) grows, with arbitrary \(U\), and at every full-degree radical uniformly. At a prime mark it suffices that one of its matching native labels satisfies a condition. The estimate concerns one common mask, including when the two shorter maximizing masks differ.

In the first case the vectors \(1,\beta,\ldots,\beta^{t-1}\) are independent over \(\mathbb Q(\gamma)\). Each of the \(|R|\) active lanes has the same mask \(T\), so \(a_J(\beta)=|R|a_T(\gamma)\). In the second case the endpoint counts multiply across the \(|T|\) rows, giving \(a_J(\beta)=|T|a_R(\beta)\). Indeed, take the last differing row and normalize its nonzero difference \(W(\beta)\) to the beginning of the row. Put \(g=t-w\). At an expanding conjugate of modulus \(\exp y\), comparison with earlier rows gives \(e^{gy}|W|\le2/(e^y-1)\), while the row itself gives \(e^{gy}|W|\le2w e^{(g+w)y}\). Splitting at \(y=1/t\) bounds the minimum by \(2\exp(1)t\). At other archimedean places use \(2w\). At a finite place with \(|\beta|>1\) the earlier rows give \(|W|\le|\beta|^{-g}\), and at the remaining finite places \(|W|\le1\). Multiplication in the product formula therefore gives \(1\le(2\exp(1)t)^d e^{-gH}\), a contradiction. The finite-place inequalities cover nonintegral labels too. For either exact product, use \(a_I\le |I|\ln3\).

For the third case suppose \(e<t\). By Capelli's binomial irreducibility criterion for odd \(t\), \(\gamma=\eta^\ell\) for a prime \(\ell\mid t\) and \(\eta\in\mathbb Q(\gamma)\). Then \(\mathbb Q(\eta)=\mathbb Q(\gamma)\). If its degree is below \(U\), Dobrowolski's bound, including bounded degrees, gives
\[
             \ln M(\gamma)=\ell\ln M(\eta)\ge c P^-(t) f(U).
\]
For a nonunit the lower bound \(\ln M(\eta)\ge\ln2\) also suffices. Any nonzero integer word of width \(U\) with coefficients of absolute value at most \(M\) has Mahler measure at most \(M\sqrt U\), by Jensen and Parseval. Consequently every individual lane is injective for digits \(0,\ldots,M\) when \(\ln(M\sqrt U)<cP^-(t)f(U)\). At degree at least \(U\), rational independence proves the same for every \(M\). [Binomial irreducibility criterion](../../solved-conjectures/research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

Partition \([0,t)\) into \(\lceil t/e\rceil\) consecutive intervals of length at most \(e\). Every one gives independent powers of \(\beta\) over \(\mathbb Q(\gamma)\). The most occupied contains at least \(|R|/\lceil t/e\rceil\) chosen lanes. With \(A=S_J(\beta)\), these lanes give \(|MA|\ge (M+1)^{|T||R|/\lceil t/e\rceil}\), whereas \(|A|\le2^{|T||R|}\). Plünnecke's inequality \(|MA|\le |A|(|2A|/|A|)^M\) yields
\[
 \frac{a_J(\beta)}{|T||R|}
 \ \ge\ \frac1M\left(\frac{\ln(M+1)}{\lceil t/e\rceil}-\ln2\right).  \tag{2}
\]
Take \(M=4^{\lceil1/\kappa\rceil}\) to prove (1). This argument computes a wider sumset only at the native label. The conclusion transfers because the left side uses only two digit alphabets.

At a large **prime** stride there is a sharper restriction on a failed test. If \(t>C_0(\ln(3N))^{14}\) and (1) fails for \(\kappa=1\) with a sufficiently small absolute \(c_1\), the finite mark has a nontorsion lift satisfying
\[
      \mathbb Q(\beta)=\mathbb Q(\beta^t),\qquad
      d\ln(2\exp(1)t)\ge(t-w)H,\qquad d<N.                           \tag{3}
\]
Indeed a generic partition has \(a_J=|J|\ln(3/2)\) and cannot fail. Every nongeneric native label is a factor of a height-two word, giving \(d<N\) and \(H\le\ln(2\sqrt N)\). Full degree is covered by the first case. If \(1<e<t\), the preceding Capelli step gives \(\beta^t=\eta^t\) with \(\eta\in\mathbb Q(\gamma)\). Then \(\beta/\eta\) is a primitive \(t\)-th root of unity in \(\mathbb Q(\beta)\). The relative Dobrowolski theorem over the abelian base implies \(t-1\le CH(\ln(2d))^{13}\): the relative degree over \(\mathbb Q^{\rm ab}\) is at most \(d/(t-1)\), and the absolute logarithmic height is \(H/d\). This contradicts the threshold on \(t\). The second case of (1) gives the remaining inequality. [Relative height bound and the cyclotomic field degree, (2)](which-prime-directions-preserve-the-degree-of-a-small-rank-source.md#choosing-primes-outside-the-roots-of-unity-of-the-field)

Retaining every residue lane would lose the fixed-source conclusion. At the golden ratio \(\phi\), each full consecutive run has doubling ratio \(O_\phi(1)\). The gaps between runs of \(tT+[0,t)\) have length at least \(t\), so the hyperbolic gap estimate gives exact products for both alphabets at all sufficiently large \(t\). The total gain is therefore \(O_\phi(|T|)\), independently of \(t\), also at the mark realizing that partition at \(p_{tU}\). [Bounded consecutive doubling and the exact gap proof](when-random-erasures-force-exponential-doubling-of-binary-power-sums.md#fixed-sources-without-unit-circle-conjugates)

## The exact repeated game on actual radical marks

Allow a probability law \(\mu\) on width-\(U\) masks and define \(V_U=\max_\mu\min_z\mathbb E_\mu a_J(z)\), using the same finite list of native labels. Let \(V_{U,t}\) be its restriction to laws with all probabilities in \(t^{-1}\mathbb Z\). There is an absolute \(C\) such that if \(P^-(t)>Q(U)=\max(2,C\ln(3U)/f(U))\), then the following hold:

* A subset of the actual marks at \(p_{tU}\) has deterministic common-mask value exactly \(t V_{U,t}\) in logarithms, and randomized value exactly \(tV_U\).
* \(V_{tU}\le tV_U\), and \(\displaystyle \lim_{N\to\infty}V_N/N=\inf_{U\ge1}V_U/U\).
* \(0\le V_U-V_{U,t}\le C U\sqrt{U/t}\). In particular separate choices in the lanes can attain the full randomized value per lane at fixed \(U\) as \(t\to\infty\).

Choose one seed \(\gamma\) for each partition at width \(U\), including the generic seed \(3\). A nongeneric seed has degree \(<U\) and \(\ln M(\gamma)\le \ln(2\sqrt U)\). The previous Capelli–Dobrowolski argument shows that \(Z^t-\gamma\) is irreducible over \(\mathbb Q(\gamma)\), simultaneously for every such seed; for \(3\) this follows also by Eisenstein. Choose one radical \(\beta\) per seed. All their width-\(tU\) binary and ternary partitions occur at admissible marks of \(p_{tU}\). For **every** mask \(S\) there, let \(S_r=\{j:tj+r\in S\}\) be its lane masks. At the radical label of \(\gamma\), the logarithmic gain is exactly \(\sum_{r<t} a_{S_r}(\gamma)\), by independence over the seed field. Conversely any list of \(t\) masks can be specified on those lanes. Taking its empirical distribution proves the deterministic equality. For a randomized mask, averaging the \(t\) lane marginals gives an unrestricted law, and every law occurs, giving the second equality. Distinct seeds with the same binary and ternary partitions may be discarded throughout.

The restricted randomized game bounds \(V_{tU}\) above. Moreover \(V_N\) is nondecreasing in \(N\), by padding tester masks and using the common native label space. For fixed \(U\), take \(t\ge N/U\) congruent to one modulo the product of the primes through \(Q(U)\), with \(t=N/U+O_U(1)\). This gives \(\limsup_N V_N/N\le V_U/U\), proving the limit. To estimate the empirical error sample \(t\) independent lanes from an optimal mixed law. There are at most \(1+U5^U\) labels to check, and \(0\le a_J\le U\ln3\). Hoeffding's inequality and a union bound give a realization whose loss per lane at every seed is at most \(C U\sqrt{U/t}\).

This identifies an upper bound on what any common-mask certificate can gain at these wider widths. The lower bound (1) applies to the stated classes. An absolute positive normalized lower bound for \(K_N\) at all admissible marks remains open.

## The exact worst nonunit on every mask

For \(J\subset[0,N)\), let \(\mathcal R_s(J)\) be its maximal runs at step \(s\), taken separately in each residue class. Then
\[
 \min_{\substack{\beta\ne0\ {\rm algebraic}\\\beta\ {\rm not\ an\ algebraic\ unit}}}
       a_J(\beta)
 =\min_{1\le s\le N}
       \sum_{I\in\mathcal R_s(J)} \ln(2-2^{-|I|}).                    \tag{4}
\]
In fact **one stride works simultaneously on every mask** for the lower bound at a given nonunit. Thus (4) is an exact finite part of the \(p_N\) test. Strides \(s<N\) are realized by the split factors \(Z^s-2\); \(s=N\) gives the generic partition, also represented at \(p_N\). The explicit half-size mask based on quadratic residues therefore has worst native exponential doubling rate \(0.12630406\ldots\) over all nonunits. [Simultaneous all-stride computation (1)](one-half-size-mask-for-all-radicals-of-two.md#an-explicit-mask-and-its-simultaneous-finite-prime-estimate)

Choose a finite place at which \(v(\beta)\ne0\), with additive valuation \(v\). All binary sums are distinct, since coefficients \(\pm1\) have valuation zero and different powers have different valuations. At an odd place the same holds for ternary sums, as \(2\) is a local unit. At a dyadic place normalize \(v(2)=1\). A nontrivial ternary collision requires equal least valuations on two different terms of its difference. Those valuations have the form \(i v(\beta)+\epsilon_i\), \(\epsilon_i\in\{0,1\}\), so \(|v(\beta)|=1/s\) for a positive integer \(s\). Otherwise the generic gain \(|J|\ln(3/2)\) holds. Strides \(s\ge N\) also give this value.

Take such a stride \(s<N\). Read each run \(I\) in order of increasing power valuation, reversing its physical order when \(v(\beta)<0\). On its \(l=|I|\) sites allow ternary strings consisting of an initial run of ones followed by arbitrary even digits \(0,2\), with the all-one string also allowed. There are \(1+\sum_{k=1}^l2^k=2^{l+1}-1\) choices. In a difference of two distinct allowed strings, consider the first differing site \(i\). If the difference there is odd, it has uniquely least valuation. If it is even, both strings have reached their even suffixes, so again that site has uniquely least valuation. The valuation of the run difference is therefore \(i v(\beta)\) or \(i v(\beta)+1\). These are the valuations assigned to the sites in the run or to the first vacant site following it in the chosen direction. Different runs have disjoint sets of such valuations, including when the following vacant site is outside \([0,N)\). In a sum of nonzero run differences the least valuation is unique. The independent choices from all runs thus give at least \(\prod_I(2^{|I|+1}-1)\) ternary endpoints. Dividing by the exact binary count \(2^{|J|}\) proves the lower bound.

At \(\beta=2^{1/s}\), Eisenstein gives independent lanes over \(\mathbb Q\), and the ordinary base-two ternary digits on a run of length \(l\) give exactly \(2^{l+1}-1\) values. Within a lane the intervening vacant site makes these ranges independent across runs. This attains each stride expression and proves (4). [Exact run formula at radicals of two](which-erased-power-intervals-amplify-doubling-at-radicals-of-two.md#counting-the-actual-masked-sums)
