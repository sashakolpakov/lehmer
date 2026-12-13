# The crossover in binary doubling on a rare random mask

Take \(J\subset[0,n)\) by retaining sites independently with probability \(\theta\). For an integer alphabet size \(q\ge2\), let \(Y_q(J,\alpha)\) be the number of distinct sums with digits \(0,\ldots,q-1\) on \(J\). Write \(E_q(J,\alpha)\) for minus the natural logarithm of the conditional collision probability of two independent uniform digit tapes on this *same* mask. Put \(H=\ln M(\alpha)\) for an algebraic unit of degree \(d\), and \(h=\max_\sigma |\ln|\sigma\alpha||\). Suppose that \(H\downarrow0\) along a sequence with \(h/H\to1\). In particular the statement applies to any sequence of Salem or Pisot numbers tending to one, if available. For every fixed \(0<\lambda<\infty\), with \(\theta=\lambda H\),
\[
 \frac{\mathbb E E_q(J,\alpha)}{nH},\quad
 \frac{\mathbb E\ln Y_q(J,\alpha)}{nH}
                  \ \longrightarrow\ \min(1,\lambda\ln q).             \tag{1}
\]
The intermediate conditional Rényi entropies of orders from zero through two have the same limit. One may first take \(n\to\infty\) at each fixed unit and then \(H\downarrow0\), or take a simultaneous limit with \(d\ln(2n)=o(nH)\).

Write \(u=\ln2,\ v=\ln3,\ a=v-u\). The normalized expected logarithm \(D_n(\theta)=n^{-1}\mathbb E\ln(Y_3/Y_2)\) at this density, divided by \(H\), tends to \(\min(1,\lambda v)-\min(1,\lambda u)\). For the regularized sum the finite part is
\[
 \mathcal B_n(\alpha)=\int_0^1\frac{a\theta-D_n(\theta)}{\theta^2}\,d\theta
       =a\ln(1/H)+v\ln v-u\ln u-a+o(1).                               \tag{2}
\]
The additive constant is \(-0.0480956114\ldots\). The two orders of limits for (1) apply also to (2). At the natural width \(n=\lceil\log_2p\rceil\) the same results hold at every marked prime under the simultaneous hypothesis, or in the iterated limit over growing reductions of each fixed unit. [Harmonic sum on uniform fixed-size masks and the signature-independent estimate](reading-the-dissociated-rank-from-a-regularized-sum-of-doubling-deficits.md) · [Fixed-source Bernoulli support rates](when-random-erasures-force-exponential-doubling-of-binary-power-sums.md)

## Independent positions within logarithmic bins

Here is the lower bound used in (1). For every physical site \(i\) take an arbitrary vector \(z_i\) of norm \(e^{hi}\) in a normed vector space. Define the same conditional collision entropy for vector sums on a Bernoulli \(\theta\) mask. If \(h\downarrow0,\ nh\to\infty,\ \theta/h\to\lambda\), then
\[
                  \liminf\frac{\mathbb E E_q(J,z)}{nh}
                          \ge\min(1,\lambda\ln q).                     \tag{3}
\]
No separation between directions or smooth variation of the directions is required.

Fix a large integer \(K\), set \(\Delta=K,\ b=\lceil\Delta/h\rceil,\ \Delta_h=bh\), and partition the tape into successive blocks of \(Kb\) sites. Omit the final incomplete block. Within each complete block there are \(K\) bins of \(b\) consecutive positions. Set \(k=\lfloor(1-\Delta^{-1/4})\lambda\Delta\rfloor\). A block is good if each bin has at least \(k\) retained sites. At fixed \(K\), its probability as \(h\downarrow0\) is at least \(1-K\exp(-c_\lambda\sqrt\Delta)\) in the liminf, by the binomial lower tail. Keep no digits in bad blocks. In each good bin draw \(k\) of the retained positions uniformly in an independently random order. Conditional on the block being good, these are independent uniform ordered samples without replacement from the physical bins, by permutation symmetry and independence across bins. Putting fair digits on this submask bounds the original collision entropy below, since convolution with additional independent digits cannot increase a zero-difference probability.

In a block starting at site \(s\), let \(Y\) be its fair vector sum divided by \(e^{sh}\). For all earlier selected digits the norm of any difference is at most \(R e^{sh}\), where \(R=(q-1)k/(1-e^{-\Delta_h})\). This follows by summing at most \(k\) digits per earlier bin in the backward geometric series. Write \(X\) for the full earlier sum. For each fixed realization of the positions and two independent tapes, conditioning on \(Y,Y'\) gives
\[
 \Pr(X+e^{sh}Y=X'+e^{sh}Y')
    \le\Pr(X=X')\,\Pr(\|Y-Y'\|\le R).
\]
Indeed Cauchy–Schwarz bounds every translated difference atom of \(X\) by its zero atom. Consequently the negative logarithms of the block close-pair probabilities add as lower bounds for the original entropy. This also gives a separated-support version: from any finite probability law some set of mutually more than \(R\)-separated support points has cardinality at least \(1/\Pr(\|Y-Y'\|\le R)\). Use the usual random-priority independent set bound, or first sample many independent points and apply the elementary edge-density bound for independent sets. Such choices combine across blocks by the earlier-difference estimate.

To bound the mean close-pair probability on a good block, first reveal both sets of digit labels. The probability they are identical is \(q^{-kK}\). If bin \(j\), numbered from zero, is the last with a difference, the later labels agree with probability \(q^{-k(K-1-j)}\). Select the first differing label of bin \(j\) in the random labeling order, before revealing its position. Conditional on the other positions, this site is uniform on the \(b-k+1\) unassigned physical indices of the bin. If its nonzero coefficient is \(c\), a successful position \(i\) must satisfy
\[
                   \big||c|e^{(i-s)h}-\|w\|\big|\le R
\]
for a fixed vector \(w\) determined by everything else. In this bin the successive radii differ by at least \((e^h-1)e^{j\Delta_h}\). The conditional probability is therefore at most \(C(h/\Delta+(R/\Delta)e^{-j\Delta_h})\) for sufficiently small \(h\) at fixed \(K,\lambda\). This only uses the reverse triangle inequality and bounds the true small-ball event even for complex directions.

Let \(P_{\rm near}\) denote the close-pair probability for the realized positions. Averaging over the positions and digit labels gives
\[
 \mathbb E(P_{\rm near}\mid{\rm good})\le q^{-kK}+
 C\sum_{j=0}^{K-1}q^{-k(K-1-j)}
       (h/\Delta+(R/\Delta)e^{-j\Delta_h}).
\]
Take \(h\downarrow0\) at fixed \(K\). The limsup is at most \(q^{-kK}+C_{q,\lambda}K\exp(-(K-1)\min(\Delta,k\ln q))\). Jensen's inequality gives the same logarithmic lower bound for \(\mathbb E[-\ln P_{\rm near}\mid{\rm good}]\) as minus the log of the mean. Multiply by the good-block probability and by \(\lfloor n/(Kb)\rfloor/(nh)\), which tends to \(1/(K\Delta)\). Finally let \(K=\Delta\to\infty\). The lost block fraction tends to zero and \(k/\Delta\to\lambda\), proving (3).

## From radial packing to algebraic and prime endpoints

Apply (3) to a conjugate of maximal expansion, or reverse the tape and scale by its last power when the selected conjugate is contracting. The Bernoulli mask law is invariant under reversal. For the upper bound use \(\mathbb E\ln Y_q\le n\theta\ln q\), and, independently,
\[
                 \ln Y_q(J,\alpha)\le nH+d\ln(Cqn).
\]
Indeed every archimedean coordinate lies in a disk or interval of radius \(qn\max(1,|\sigma\alpha|)^n\). Partition each real coordinate, including the real and imaginary parts at complex places, into intervals of length \(1/3\). Two distinct algebraic-integer endpoints in one box would have nonzero integer difference norm of absolute value less than one. Multiplying the box counts gives the bound, with the complex embeddings counted twice. These upper bounds and (3) prove (1). At fixed \(\alpha,\theta\), the expected log support is subadditive by splitting the physical interval. So is the expected collision entropy: two independent block differences that both vanish give a vanishing full difference. The limits in the iterated formulation therefore exist. The two bounds alone suffice for the intermediate Rényi orders, interpreted with inner limsup and liminf.

For finite reductions, a nonzero digit difference at the native unit has absolute norm at most \(((q-1)n)^d e^{(n-1)H}\). If this is less than \(p\), the equality partition on every mask agrees with its native one. For fixed \(H<\ln2\) this holds at all sufficiently large marked primes at natural width. In the simultaneous case the logarithm of the bound is \(o(n)\).

To justify integrating the crossover, at small \(\theta\) remove retained sites until consecutive survivors are at least \(s_0=\lceil(\ln3)/h\rceil\) apart. The number removed costs at most the number of retained pairs at smaller spacing, of mean at most \(ns_0\theta^2\). On the survivors the ternary sums are all distinct by geometric domination in the selected embedding, also for arbitrary directions and after reversal. Adding or removing one site changes each log count by at most \(\ln q\). Thus \(|a\theta-D_n(\theta)|\le C\theta^2/h\) uniformly in the width for \(h\le1\). For large density use \(0\le D_n(\theta)\le H+d\ln(Cn)/n\). At each fixed source the former bound justifies the limit in \(n\) in the defining integral. After the change \(\theta=H\lambda\), the centered integral equals
\[
 \int_0^1\frac{a\lambda-D_n(H\lambda)/H}{\lambda^2}\,d\lambda
       -\int_1^{1/H}\frac{D_n(H\lambda)/H}{\lambda^2}\,d\lambda .
\]
Its two integrands in the simultaneous limit are bounded in absolute value by \(C\) and \(C/\lambda^2\), respectively, extending the second by zero. The same bounds apply after the inner limit in the iterated version. Inserting the profile from (1) and integrating gives (2).

## Full-degree radicals at moving width

If \(\gamma^b=\alpha\) and \([\mathbb Q(\gamma):\mathbb Q(\alpha)]=b\), every native Bernoulli count factors on the residue classes modulo \(b\), for each realized mask. Conditional fair collision probabilities factor as well. Writing \(n=bL+r,\ 0\le r<b\), the regularized statistic satisfies the finite identity
\[
        \mathcal B_n(\gamma)=
        \frac{(b-r)L}{n}\mathcal B_L(\alpha)
            +\frac{r(L+1)}{n}\mathcal B_{L+1}(\alpha),                   \tag{4}
\]
with zero-weight terms omitted. The same length-weighted identity holds for normalized log counts and normalized collision entropies. Thus changing the radical degree costs precisely the shorter observation lengths in (4). For a moving sequence of seeds as in (1), \(d\ln(2L)=o(LH)\), \(L\to\infty\), suffices for both exact limits throughout the full radical family, with no restriction on \(b\). At a modular root of such a radical, the native assertion transfers whenever \(bd\ln((q-1)n)+(n-1)H<\ln p\), using \(\ln M(\gamma)=H\) at full relative degree. For the regularized statistic use \(q=3\).

The finite identity (4) also follows by summing the hypergeometric probabilities of each lane occupancy directly. [Harmonic coefficients and power-field stabilization, (1)](where-the-harmonic-deficit-of-a-power-list-can-diverge.md)

## Proper power-field drops and moving torsion twists

More generally, let \(\gamma^b=\beta\) for any \(b\ge1\), and let \(e=[\mathbb Q(\gamma):\mathbb Q(\beta)]\), allowing \(1\le e\le b\). Suppose the seed unit has \(H_\beta=\ln M(\beta)\downarrow0\) with \(h_\beta/H_\beta\to1\), where \(h_\beta=\max_\sigma|\ln|\sigma\beta||\). Whenever
\[
                         b\ln(2b)=o(\ln(1/H_\beta)),                   \tag{5}
\]
both (1) and (2) hold at \(\gamma\), with \(H\) there replaced by \(H_\gamma=(e/b)H_\beta\). In particular take \(\gamma=\zeta_b\alpha\) for a dominant seed \(\alpha\) with \(h_\alpha/H_\alpha\to1\) and \(b\ln(2b)=o(\ln(1/H_\alpha))\). Then \(\beta=\alpha^b\) has \(H_\beta=bH_\alpha\) eventually. A relative degree drop \(t>1\) would give \(h_{\alpha^b}/H_{\alpha^b}=t h_\alpha/H_\alpha>1\), impossible for a unit. Thus (5) applies even to these moving torsion twists. The joint width hypothesis is \(d_\gamma\ln(2n)=o(nH_\gamma)\); the fixed-source width limit is also allowed. The prime transfer uses \(d_\gamma\ln((q-1)n)+(n-1)H_\gamma<\ln p\). For full radicals (4) continues to have no restriction (5).

To prove this, invert both labels if needed and select an embedding of the seed at which \(|\beta|=e^{h_\beta}\). In the \(e\) extensions of this embedding the values of \(\gamma\) are \(\omega\xi_1,\ldots,\omega\xi_e\), with \(\xi_j\) distinct \(b\)-th roots of unity and \(|\omega|=e^{h_\beta/b}\). The \(e\) observations of a site \(i\equiv r\bmod b\) have the form \(\omega^i v_r\), \(v_r=(\xi_j^r)_{j=1}^e\). The columns of every \(e\) consecutive residues in cyclic order form a basis. In the maximum norm each row of the inverse basis matrix has functional norm at most \((Cb)^e\): factor out the initial column exponent as unit diagonal multipliers and use the Lagrange coefficient formula, bounding the numerators by \(2^{e-1}\), the root separation by \(4/b\) for \(b\ge2\), and summing over at most \(e\) entries. For \(e=1\) use the trivial bound. The identity for \(H_\gamma\) follows by summing the \(e\) extensions above every archimedean embedding of the seed.

Set \(S=\ln(1/h_\beta)\), and choose \(T\to\infty\) with \(b\ln(2b)=o(T)\) and \(T=o(S)\). Take integers \(K\to\infty\) sufficiently slowly that, with \(\Delta=T/K\), \(b\ln(2bK)=o(\Delta)\). One bin now consists of \(bL\) consecutive sites, \(L=\lceil\Delta/h_\beta\rceil\) in each of the \(b\) lanes. Put \(\Delta'=L h_\beta\). At \(\theta=\lambda H_\gamma\) choose an integer \(k=(1-o(1))\theta L\) just below the mean so the probability any one of the \(bK\) bins-by-lane fails to provide \(k\) sites is \(o(1)\). This is possible by the binomial lower tail since \(\theta L\sim\lambda e\Delta/b\gg\ln(2bK)\). Keep \(k\) uniformly labeled positions in every lane and bin of a good block, and none in a bad block. The deterministic norm of all preceding differences, divided by the initial modulus of the new block, is at most \(R=(q-1)bk/(1-e^{-\Delta'})\) in the maximum norm. The product estimate with \(X,Y\) still applies in the simultaneous \(e\) observations.

Let \(j_r\) be the last bin containing a differing digit in lane \(r\), taking \(j_r=-1\) if that lane agrees throughout. Prescribing these indices costs probability at most \(q^{-k\sum_r(K-1-j_r)}\). Among the \(b\) cyclic intervals of \(e\) consecutive lanes choose one maximizing \(\sum (j_r)_+\). This guarantees at least \((e/b)\sum_r(j_r)_+\). In each chosen differing lane leave one differing position of that last bin hidden, determined from the digit labels. Reveal all other positions and apply the dual coordinates of the chosen basis. Each dual row isolates its own hidden position from all other hidden positions. The unknown scalar has modulus \(|c||\omega|^i\) with \(1\le |c|<q\), advancing by the ratio \(e^{h_\beta}\) between consecutive sites in that lane. For a successful position its radius must fall in an interval of length at most \(2R(Cb)^e\), after block normalization. The unknown positions are independent across the selected lanes. The resulting product of success bounds is at most
\[
   \prod_{r\ {\rm chosen},\ j_r\ge0}
       C\left(\frac{h_\beta}{\Delta}
            +\frac{R(Cb)^e}{\Delta}e^{-j_r\Delta'}\right)
   \le \exp\!\left(o(eT)-\frac eb\Delta'\sum_r(j_r)_+\right).
\]
Indeed \(K\Delta'=T+o(1)=o(S)\), \(R/\Delta=O_{q,\lambda}(e)\), and each of at most \(e\) prefactors has logarithm \(O_{q,\lambda}(e\ln(2b))=o(T)\). The last-bin indices have at most \((K+1)^b=\exp(o(eT))\) configurations. For each one, the digit agreement and radial costs together have exponent at least \((K-1)\min(bk\ln q,e\Delta')\). After division by \(eT\) this tends to \(\min(1,\lambda\ln q)\). The entire block has length \(KbL\) and archimedean cost \(KbL H_\gamma\sim eT\). There are indefinitely many complete blocks in the joint width limit since \(d_\gamma=e d_\beta\) and the width condition gives \(nh_\beta/b\gg T\) with ratio tending to infinity: indeed \(nh_\beta/b\gg\ln n\), whence \(S=O(\ln n)\). This proves the collision lower and (1).

For (2) the integrable bound at zero can be made independent of \(e\). In \(e\) consecutive lanes choose every \(\lceil(\ln2)/h_\beta\rceil\)-th power of the seed. Each lane is binary injective by geometric domination at the chosen embedding, and the \(e\) lanes are independent over the seed field. The resulting native rank \(b_n\gg nH_\gamma\) holds in both width regimes above. Apply the uniform sparse-mask estimate \(0\le a\theta-D_n(\theta)\le Cn\theta^2/b_n\), followed by the same dominated-convergence argument. The upper capacity estimate uses the actual degree \(d_\gamma\). [Sparse-mask estimate and its binomial average](reading-the-dissociated-rank-from-a-regularized-sum-of-doubling-deficits.md#the-harmonic-weights-and-the-transition-at-the-rank)

## An effective error for the finite part

The radial argument admits an explicit error, independent of the directions and of algebraic degree. For fixed \(q\) and \(\Lambda<\infty\), whenever \(0\le\theta/h\le\Lambda\), \(h\) is small and \(nh\) is large,
\[
 \frac{\mathbb E E_q(J,z)}{nh}
 \ge \min(1,\theta\ln q/h)
 -C_{q,\Lambda}\big((\ln(1/h))^{-1/2}+(nh)^{-1/3}\big).                \tag{6}
\]
Consequently, for an algebraic unit with \(H/2\le h\le H\) and sufficiently small \(H\), put
\[
 \eta=1-h/H+(\ln(1/h))^{-1/2}+(nh)^{-1/3}
                       +\frac{d\ln(Cn)}{nH}.
\]
If \(\eta\le1\), the error in (2) is at most \(C\sqrt\eta\), with absolute constants. At a fixed Salem unit the inner limit in \(n\) therefore gives an error \(O((\ln(1/H))^{-1/4})\) as \(H\downarrow0\). This quantitative form transfers under the same exact modular norm condition.

To prove (6), use bins of length \(b=\lceil1/h\rceil\), put \(\Delta'=bh\), and group \(K=\lfloor\min(\tfrac12\ln(1/h),(nh)^{2/3})\rfloor\) bins per block. Keep all retained sites of a block if its total is at most \(C_\Lambda K\), and none otherwise. The binomial upper tail bounds the probability of discarding a block by \(O_\Lambda(e^{-c_\Lambda K})\). Condition on the vector of occupancies \(k_j\), and label the sites within each bin by an independent uniformly random ordering. In a kept block the earlier-difference radius can now be taken \(R=C_{q,\Lambda}K/(1-e^{-\Delta'})\): this upper bound applies to every preceding bin even across discarded blocks. In any nonidentical last bin \(j\), the one hidden position is uniform on at least \(b-C_\Lambda K+1\ge b/2\) sites. Its close-pair probability is at most \(C_{q,\Lambda}(h+K e^{-j\Delta'})\le C_{q,\Lambda}(K+1)e^{-j\Delta'}\).

Put \(\mu=\theta b\) and \(M=\max_{0\le t\le K}|\sum_{j=t}^{K-1}(k_j-\mu)|\). Before conditioning on the occupancy vector, these centered suffix sums are partial sums of independent mean-zero variables, of total variance at most \(K\mu\). The \(L^2\) maximal inequality gives \(\mathbb E M\le2\sqrt{K\mu}=O_\Lambda(\sqrt K)\). Given the occupancies, the probability all digits after bin \(j\) agree is at most \(q^{M-\mu(K-1-j)}\), with the analogous \(q^{M-\mu K}\) for complete agreement. Averaging over the positions at these occupancies and using Jensen as before, the expected close-pair entropy of each kept block is at least
\[
                 (K-1)\min(\mu\ln q,\Delta')-M\ln q-O_{q,\Lambda}(\ln(2K)).
\]
Taking expectations loses \(O_{q,\Lambda}(\sqrt K)\) from the ideal block cost, including the discarded blocks. The incomplete block costs \(O_{q,\Lambda}(K/(nh))\) after normalization. Thus the error is \(O_{q,\Lambda}(K^{-1/2}+K/(nh))\), proving (6).

For \(0\le\lambda\le2\) the free count, native capacity bound and (6) imply that the difference between \(D_n(\lambda H)/H\) and its profile in (1) is \(O(\eta)\), uniformly. For \(0\le\lambda\le1/v\) it is also \(O(\lambda^2)\) by the gap deletion proof. For \(2\le\lambda\le1/H\) the limiting profile is zero and \(0\le D_n(\lambda H)/H\le C\eta\): monotonicity gives the binary lower bound already at \(2H\), and the full ternary capacity is the upper bound throughout. Integrating the error at zero costs \(O(\int_0^{1/v}\min(1,\eta/\lambda^2)\,d\lambda)=O(\sqrt\eta)\). The integral over the remaining densities costs \(O(\eta)\), proving the assertion.
