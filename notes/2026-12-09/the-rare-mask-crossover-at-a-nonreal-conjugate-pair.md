# The rare-mask crossover at a nonreal conjugate pair

Let algebraic units \(\alpha\) have \(H=\ln M(\alpha)\downarrow0\). Suppose each has a nonreal conjugate \(z\) for which \(|\ln|z||/H\to c>0\). Then \(2c\le1\). Retain each of the first \(n\) power sites independently with probability \(\theta\), where \(\theta/H\to\lambda\in(0,\infty)\) and \(nH\to\infty\). Give each retained site an independent uniform digit \(0,\ldots,q-1\), for any fixed \(q\ge2\). For the collision entropy \(E_q(J)\) conditional on the realized mask,
\[
             \liminf\frac{\mathbb E E_q(J)}{nH}
                    \ \ge\ \min(2c,\lambda\ln q).                       \tag{1}
\]
There is no condition on the angle of \(z\) or on how rapidly it approaches a real or rational direction. If \(2c=1\), the normalized expected collision entropy, support entropy and Rényi entropies of orders between zero and two all converge to \(\min(1,\lambda\ln q)\) when \(d\ln(2n)=o(nH)\), with \(d=\deg\alpha\). One may instead take the width limit at each fixed source before letting \(H\downarrow0\), using inner upper and lower limits if necessary. The matching upper bound is the lesser of the free digit count and \(\ln Y_q(J)\le nH+d\ln(Cqn)\). The same statements hold at natural-width prime reductions whenever \(((q-1)n)^d e^{(n-1)H}<p\). [Native support and finite-prime comparison](the-crossover-in-binary-doubling-on-a-rare-random-mask.md#from-radial-packing-to-algebraic-and-prime-endpoints)

## Common block estimate

Reverse the physical tape, multiplying all sums by a nonzero scalar, if \(z\) is contracting. Write \(z=\exp(c_H H+i\omega_H)\) with \(c_H\to c>0\); thus elapsed time for one site is \(H\). In each of \(K=\lceil\Delta\rceil\) bins of \(\lceil\Delta/H\rceil\) consecutive sites, keep \(k=\lfloor(1-\varepsilon)\lambda\Delta\rfloor\) uniformly selected retained positions in a uniformly random order. Discard the whole block if any bin has too few positions. Here \(0<\varepsilon<1/4\), \(\Delta\) is large and fixed before \(H\to0\), and \(\Delta_H=H\lceil\Delta/H\rceil\). The limiting probability of a discarded block is at most \(K e^{-c_{\varepsilon,\lambda}\Delta}\). Given success, each bin gives an independent uniform ordered sample of distinct physical positions. Additional tests depending only on coarse positions will be specified below. Discarding further blocks or positions gives a lower bound on collision entropy by convolution. The final partial block costs a vanishing fraction at fixed parameters.

Normalize observation at block start \(s\) by dividing by \(z^s\). All earlier differences have modulus at most \(R=C_q k/(1-e^{-c_H\Delta_H})\), by summing at most \(k\) selected sites per earlier bin; a fixed constant multiple is harmless. If the old endpoint is \(X\) and the normalized new one \(Y\), fixed positions give
\[
 \Pr(X+z^sY=X'+z^sY')
 \le \Pr(X=X')\,\Pr(|Y-Y'|\le R).
\]
Indeed the earlier difference cannot cancel a larger vector and its largest atom is at zero by Cauchy–Schwarz. The same argument applies after an invertible real change of coordinates in the normalized plane, with \(R\) bounding transformed earlier differences. Consequently one can add the minus logs of the block close-pair probabilities. Jensen bounds their conditional means below by minus the log of the mean close-pair probability. These steps concern the fair digits on each realized mask, including when positions on that mask are chosen using additional randomness. [One-variable block estimate](the-crossover-in-binary-doubling-on-a-rare-random-mask.md#independent-positions-within-logarithmic-bins)

Pass to subsequences to treat the following exhaustive angular limits.

## Equidistribution within a bin

Suppose \(|1-e^{ih\omega_H}|/H\to\infty\) for every fixed positive integer \(h\). On a complete bin the empirical law of its rescaled time relative to the bin start and its angular coordinate converges to uniform Lebesgue measure on \([0,\Delta]\) times uniform circle measure. For each nonzero angular Fourier harmonic and each subinterval the normalized geometric sum is \(O_\Delta(H/|1-e^{ih\omega_H}|)\). Rotating the starting phase makes no change to the limiting law.

Condition on both digit tapes. If bin \(j\), numbered \(0,\ldots,K-1\), is the last having any difference, leave the position of one differing label in it hidden. Given all other positions it is uniform on the bin apart from at most \(k-1\) excluded indices. For its nonzero coefficient \(b\), the limiting plane density of \(b z^{i-s}\) is at most \(1/(2\pi c\Delta |b|^2 e^{2cj\Delta})\), by polar coordinates. Its probability to meet any disc of radius \(R\) is therefore at most \(C R^2 e^{-2cj\Delta}/\Delta+o_H(1)\). Uniformity in the center follows by compactness at fixed \(K,\Delta\), or by first enlarging each disc slightly on a finite net. The all-equal tapes cost \(q^{-kK}\); each later bin contributes \(q^{-k}\) to the probability of being inactive. Thus the mean close-pair probability in the limit superior is at most
\[
 q^{-kK}+\operatorname{poly}_{c,q,\lambda}(\Delta)
        \sum_{j=0}^{K-1}q^{-k(K-1-j)}e^{-2cj\Delta}.                   \tag{2}
\]
After its negative logarithm is divided by \(K\Delta\), the lower bound tends to at least \(\min(2c,(1-\varepsilon)\lambda\ln q)\).

## A rational angle with nonzero limiting drift

The other subsequences have \(\omega_H=2\pi a/m+H\kappa_H\) modulo \(2\pi\), with \((a,m)=1\), fixed \(m\ge1\) and \(\kappa_H\to\kappa\in\mathbb R\). Indeed failure of the preceding condition supplies a bounded \(H^{-1}|1-e^{ih\omega_H}|\) on a further subsequence. First take \(\kappa\ne0\). In normalized block coordinates a position of elapsed time \(t\) is represented by \(\zeta e^{(c_H+i\kappa_H)t}\), where the \(m\)-th root \(\zeta\) is specified by its relative residue.

Fix \(0<\nu<1/4\). Subdivide each bin in time into intervals of length \(\delta\) (take \(\Delta\) a multiple of \(\delta\) up to negligible grid rounding). Record for each sampled label its subinterval and its residue modulo \(m\). Choose an angular width \(\sigma\ll\nu\) in the circle of directions modulo \(\pi\), then \(\delta>0\) so small that \((1+|\kappa|)\delta\ll\sigma\). Use the midpoint direction of the limiting tangent \(\zeta(c+i\kappa)e^{(c+i\kappa)t}\) at each recorded subinterval. With probability tending to one as \(\Delta\to\infty\) after \(H\to0\), simultaneously in all \(K\) bins, no arc of width \(4\sigma\) contains \(\nu k\) or more sampled midpoint directions. To see this, cover by \(O(1/\sigma)\) fixed arcs of width \(8\sigma\). At fixed parameters the limiting \(k\) sampled time-residue pairs are independent uniform times and independent uniform residues. Successive full turns of \(t\mapsto \kappa t\bmod\pi\) bound the probability in each enlarged arc by \(O(\sigma+|\kappa|\delta+1/(|\kappa|\Delta))<\nu/2\) at large \(\Delta\). A binomial tail and a union bound, also over \(K\), prove the assertion. Discard a block failing this test.

Call a bin active if more than \(\nu k\) digit labels differ between the two tapes. An inactive bin costs probability
\(\rho\le \exp[-k(\ln q-O_q(\nu\ln(e/\nu)))]\). In the last active bin \(j\) choose two differing labels whose recorded tangent directions are separated modulo \(\pi\) by at least \(2\sigma\). The choices depend only on the records and digit labels. Reveal all other positions. The two hidden positions have different subinterval-residue categories; each is uniform in its category minus at most \(k\) excluded grid sites, independently given the records. At fixed parameters its limiting time density is bounded by \(C/\delta\) there.

For the two hidden coefficients \(b_1,b_2\ne0\), the sum of their two plane columns has Jacobian determinant of absolute value at least \(c_{\kappa,c,\sigma}e^{2cj\Delta}\) throughout the limiting rectangle of the two times. The factor is the product of the norms of the two tangent vectors times the sine of their angle; the whole rectangle retains their separation and a constant determinant sign. The sum map is one-to-one on the rectangle: in comparing two points, average each variable's derivative on the interval between its two proposed values. The determinant of these two averaged columns is the average of the original determinants over the product of the interpolation intervals, hence nonzero. Change of variables bounds any radius-\(R\) hit probability by \(C_{\kappa,c,\sigma,\delta}R^2e^{-2cj\Delta}\). Discrete grids converge to the uniform times; exclusions of finitely many positions vanish and an arbitrarily small enlargement of the disc absorbs the limiting displacement, uniformly in its center at fixed parameters. Later digit-agreement events are independent of the position records. This proves (2) with \(q^{-k}\) replaced by \(\rho\) and a constant depending also on the fixed angular parameters in front of the sum. Let first \(\Delta\to\infty\), then \(\nu,\varepsilon\downarrow0\).

## A rational angle with vanishing limiting drift

Now \(\kappa_H\to0\). For \(m\ge3\) there are \(Q=m/\gcd(m,2)\ge2\) distinct projective lines of the \(m\)-th roots. In each bin keep \(k'=\lfloor(1-\varepsilon)\lambda\Delta/Q\rfloor\) positions in each line class, discarding the block if any class is too small. With fixed \(Q\), the same binomial tails apply and \(R=O_{q,c}(Qk')\). Within a block the columns converge, at fixed parameters, to the indicated signed line vectors times \(e^{ct}\), uniformly in local time. Their replacement changes the block difference by \(o_H(1)\). All earlier differences are still bounded using their actual norms.

For line \(r\) let \(j_r\) be its last bin with a differing digit, or \(-1\) if none. Fixing those indices costs at most \(q^{-k'\sum_r(K-1-j_r)}\). Select the two lines with largest \((j_r)_+\); their sum is at least \((2/Q)\sum_r(j_r)_+\). Leave one differing position hidden in each selected line having \(j_r\ge0\). After its residue is revealed the sign is fixed, and its limiting radius is log-uniform in that bin. The two lines form a real basis, with bounded dual coordinate norms depending only on \(m\). Applying the two dual coordinates isolates the hidden radii separately. An interval of length \(O_m(R+1)\) has probability at most \(C_{c,m}(R+1)e^{-cj_r\Delta}/\Delta\) for each such radius, independently; omit the factor for a silent line. The \(o_H(1)\) displacement is taken before increasing \(\Delta\). Summing over at most \((K+1)^Q\) index vectors costs \(o(K\Delta)\) in the negative logarithm. The combined agreement and radial exponents for each vector are at least \((K-1)\min(Qk'\ln q,2c\Delta)\), by \((j_r)_++K-1-j_r\ge K-1\). This gives (1).

If \(m=1\) or \(2\), all limiting directions are real. Since \(z\) is nonreal, \(\kappa_H\ne0\) eventually. Apply to the normalized block observations the invertible real map \((\Re v,\Im v)\mapsto(\Re v,\Im v/\kappa_H)\). After conditioning on parity for \(m=2\), the columns up to known signs are
\[
 e^{c_H t}\left(\cos(\kappa_H t),\frac{\sin(\kappa_H t)}{\kappa_H}\right)
                      \longrightarrow v(t)=e^{ct}(1,t).
\]
At earlier times \(t<0\) their transformed norms are \(O((1+|t|)e^{c_H t})\), so the old difference bound \(R=O_{c,q}(k)\) still holds at \(\Delta\ge1\), uniformly in the drift.

Record coarse time subintervals of unit length in each bin, taking integer \(\Delta\). Discard the block if any four consecutive subintervals in a bin contain at least \(\nu k\) labels. At fixed parameters the limiting sample times are uniform in their bin. Each group of four intervals has probability at most \(4/\Delta\); a binomial tail over \(O(K\Delta)\) groups shows the additional discarded fraction tends to zero. In a bin with more than \(\nu k\) differing digits one can now choose two differing labels in subintervals separated by at least one full unit. Condition on their subintervals and residues. For times \(t_1<t_2\) in their limiting rectangle,
\[
       \det(v'(t_1),v'(t_2))
           =c^2(t_2-t_1)e^{c(t_1+t_2)}\ \ge\ c^2 e^{2cj\Delta}.
\]
The known nonzero digit coefficients multiply the determinant by a fixed nonzero scalar. The same injectivity, area and grid argument as for nonzero drift gives (2) with inactive probability \(\rho\). Letting \(\nu,\varepsilon\downarrow0\) proves the last case. Magnifying the imaginary coordinate here is valid even when the angle approaches the real axis arbitrarily fast. [Divided differences in real conjugate coordinates](when-several-real-conjugates-share-the-subset-sum-growth.md#independent-perturbations-at-several-real-places)

When \(2c=1\), the harmonic deficit consequently satisfies
\[
 B_n-(\ln3-\ln2)\ln(1/H)\ \longrightarrow\
       (\ln3)\ln\ln3-(\ln2)\ln\ln2-(\ln3-\ln2)
\]
in the same width regimes as the two-sided entropy convergence. Indeed a single embedding with radial rate \(c_HH\) bounds the sparse-mask free-digit loss per site by \(C\theta^2/H\) after deleting close pairs. For \(\theta/H\ge1\), the full support upper bounds normalized log doubling by \(1+o(1)\) in the two-sided regimes. These are the integrable majorants for the centered harmonic transform, so insertion of (1) gives the stated constant. [Integral and its evaluation](the-crossover-in-binary-doubling-on-a-rare-random-mask.md#from-radial-packing-to-algebraic-and-prime-endpoints)
