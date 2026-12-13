# A positive regularized return from the punctured affine walk

At any odd prime, fix \(x\ne0\) and a width \(n\ge1\). Write \(b_n(x)\) for the maximum number of the first \(n\) powers of \(x\) on which all binary sums are distinct. For \(q=2,3\), at a retention probability \(\tau\) run the affine transition
\[
     v\longmapsto xv+J(B-B'),\qquad
      J\sim{\rm Bernoulli}(\tau),\quad
      B,B'\sim{\rm Unif}\{0,\ldots,q-1\}
\]
with independent samples at each step. Write \(D_{q,x}^\tau\) for its transition matrix, \(K_{q,x}^\tau\) for the principal submatrix deleting zero. At \(0\le\theta\le1\) set
\[
 \tau_q(\theta)=\frac{1-q^{-\theta}}{1-1/q},\qquad
 U_q(\theta)=[z^n]\frac{\det(I-zK_{q,x}^{\tau_q(\theta)})}
                             {\det(I-zD_{q,x}^{\tau_q(\theta)})},
 \qquad F_q(\theta)=-\frac{\ln U_q(\theta)}n .
\]
By the resolvent cofactor \(U_q\) is exactly the time-\(n\) return probability to zero. At \(\theta=1\) the binary walk is the ordinary affine fair difference walk. The reparameterization makes the probability that all digit differences are individually zero exactly \(q^{-n\theta}\).

The positive regularized integral satisfies, with an absolute error for \(q=2,3\),
\[
 \boxed{\qquad \mathcal R_{n,q}(x)
   =\int_0^1\left(\ln q-\frac{F_q(\theta)}{\theta}\right)
                  \frac{d\theta}{\theta}
    =(\ln q)\ln\!\left(\frac{n}{b_n(x)}\right)+O(1).\qquad}            \tag{1}
\]
Every integrand in (1) is nonnegative, because the probability of any return includes the all-zero difference. The binary statistic alone therefore suffices. Lehmer is equivalent to boundedness of \(\mathcal R_{n,2}(x)\) uniformly at the designated split prime at each width and every mark there of order greater than \(2n^2\). All the required determinants in (1) come from the physical affine walks at that mark. [Exact correspondence of ranks at the split primes](reading-the-logarithmic-measure-from-subset-sums-on-half-the-sites.md#an-equivalent-question-in-one-finite-cyclic-group-per-width)

Equivalently one can keep the natural width \(n=\lceil\log_2p\rceil\) throughout. There must exist \(C<\infty\) and a density-one set of primes such that **every** \(x\) of order at least \(\sqrt{p/\log_2p}\) there satisfies \(\mathcal R_{n,2}(x)\le C\). Indeed (1) makes this uniform bound equivalent to \(b_n(x)\ge c n\) on precisely those marks. The [natural-width prime quantifiers and both implications](how-additive-doubling-in-one-shuffled-power-list-measures-its-dissociated-rank.md#the-quantifiers-for-the-prime-field-problem) give the equivalence with Lehmer. This is stronger than bounding the number of exceptions at each prime.

## Bounds at a single mark

In a signed difference the probability of digit \(k\ne0\) is \(\tau_q(q-|k|)/q^2\) for \(0<|k|<q\). Its probability relative to that of zero is a nonnegative constant depending only on \(q,|k|\) times \(q^\theta-1\). Thus \(U_q q^{n\theta}\) is a polynomial with nonnegative coefficients in \(q^\theta-1\), with constant term one. In the binary case it is exactly
\[
    \sum_{\substack{w\in\{-1,0,1\}^n\\\sum_iw_ix^i=0}}
                    \left(\frac{2^\theta-1}{2}\right)^{|\operatorname{supp} w|}.
\]
There are no one-site returns. By the [weighted return enumerator (3)](how-additive-doubling-in-one-shuffled-power-list-measures-its-dissociated-rank.md#preserving-wider-digits-on-a-random-set-of-original-sites), for sufficiently small absolute \(\theta\) we have \(\ln(U_q q^{n\theta})\le C n^2\theta^2/b_n(x)\). This makes (1) integrable and its contribution from \(0\le\theta\le b_n/n\) at most \(O(1)\): above the small absolute cutoff, if that part occurs, use the bound \(\theta\ln q-F_q(\theta)\le\theta\ln q\).

For the remaining interval put \(b=b_n(x)\). On a mask of size \(m\) the binary support has size at most \(\sum_{j\le b}\binom mj\) by the shattering bound. Its logarithm is at most \(C b\ln(1+m/b)\), by the binomial estimate for \(m\ge b\) and the free count for \(m<b\). The ternary logarithm is at most \(\ln3/\ln2\) times the binary logarithm, by the digit-alphabet inequality. Conditional collision entropy is at most log support. Jensen over the mask, first for the negative log collision probability and then for \(\ln(1+m/b)\), gives
\[
 0\le F_q(\theta)\le \frac{C b}{n}\ln(1+n\tau_q(\theta)/b)
        \le \frac{C' b}{n}\ln(1+n\theta/b).
\]
It follows that \(\int_{b/n}^1 F_q(\theta)\,d\theta/\theta^2=O(1)\) by integration of \(\ln(1+t)/t^2\) from one to infinity. The remaining reference term is exactly \((\ln q)\ln(n/b)\), proving (1).

## The value on the bulk of each actual prime

Now set \(n=\lceil\log_2p\rceil\), \(u=\ln2,\ v=\ln3\). For every \(A>0\), outside \(O_A(p/n^A)\) marks at each prime,
\[
       0\le\mathcal R_{n,2}(x)\le C_A\frac{\ln n}{n},\qquad
       \mathcal R_{n,3}(x)=v\ln(v/u)-(v-u)+O_A((\ln n)/n).             \tag{2}
\]
Indeed use the uniform size-slice return estimate from the [elementary root count](which-regularized-zeros-are-already-present-at-most-multipliers-in-every-prime.md#a-root-count-for-the-exceptional-multipliers) with \(T=n^{A+3}\). Averaging over the binomial size at \(\tau_q(\theta)\) gives simultaneously at every density
\[
 \max(q^{-n\theta},p^{-1})\ \le\ U_q(\theta)\
                     \le q^{-n\theta}+T/p .
\]
The \(p^{-1}\) lower bound follows by Cauchy–Schwarz on each conditional endpoint law. Thus \(F_q\) differs from \(\min(\theta\ln q,u)\) by \(O_A((\ln n)/n)\) uniformly. For small \(\theta\) the same root count gives exact agreement with the free digit partitions on masks of at most \(n/10\) sites. In the positive-coefficient return polynomial, all nonconstant terms therefore have degree greater than \(n/10\). Their sum at small \(\theta\) is bounded by \(\sum_{m>n/10}\binom nm(C_q\theta)^m\le 2(C'_q\theta)^{n/10}\) for a sufficiently small absolute cutoff. This gives exponentially small weighted error at zero. Integrating elsewhere proves (2).

For comparison, at every odd reducing prime of Lehmer's number and every width \(n\ge1024\), one has \(\mathcal R_{n,2}>0.30\). In fact \(F_2\) is bounded by the full ternary log support per site \(v_n<0.22750\) by the [explicit degree-ten norm bound](reading-the-dissociated-rank-from-a-regularized-sum-of-doubling-deficits.md#a-finite-separation-between-all-nonunits-and-lehmers-number), and \(F_2\le u\theta\). Integrate over \(\theta\ge v_n/u\) to get \(u[\ln(u/v_n)-1+v_n/u]>0.30\). These outliers persist at high order on a positive lower proportion of primes.

## A Mellin zero count using the punctured determinant data

Consider the difference \(F_3-F_2\) and its Mellin integral \(G_x(s)=\int_0^1\theta^{s-2}(F_3(\theta)-F_2(\theta))\,d\theta\). This integral is computed from the two time-\(n\) coefficients of actual punctured-to-full determinant ratios at the indicated densities. On the same set of marks as (2), in \(|\operatorname{Re}s-1|\le 1/4\) and on a slightly enlarged strip, its bulk approximation satisfies
\[
  \left|G_x(s)-\frac{u^s}{s}\int_u^v t^{-s}\,dt\right|
              \le \frac{C_A\ln n}{n(1+|\operatorname{Im}s|)} .          \tag{3}
\]
To see the gain in imaginary frequency, \(0\le F_q'(\theta)\le\ln q\). For the upper bound use monotonicity of \(U_q q^{n\theta}\) from its polynomial. For the lower bound write \(U_q\) as the mean over \(\xi\in\mathbb F_p\) of the product over all powers of \(1-\tau_q(1-|\widehat\nu_q(\xi x^i)|^2)\), where \(\nu_q\) is the uniform single digit. Each factor is nonnegative and decreasing. Thus \(\min(\theta\ln q,(\ln p)/n)-F_q\) increases up to the corner and decreases afterwards, and its total variation is at most twice its \(O_A((\ln n)/n)\) supremum. Replacing \((\ln p)/n\) by \(u\) costs \(O(1/n)\) also in total variation. Near zero the exponentially small bound just proved applies to each increasing deficit. Integration by parts with the real weight \(\theta^{-1/3}\) shows that the corresponding weighted variation near zero remains exponentially small. Integrating by parts with the complex weight elsewhere yields (3) for \(|\operatorname{Im}s|\ge1\), and direct integration handles bounded frequencies.

Put \(t_j=2\pi j/\ln(v/u)\). For \(1\le |j|\le c_A n/\ln n\) there is exactly one zero of \(G_x\) in a fixed small disk about \(1+it_j\), with displacement \(O_A(|j|\ln n/n)\). At heights at most \(c_A' n/\ln n\), the strip contains no other zeros, after reducing the constants. This follows from (3) by the same circle and complement lower bounds for the explicit model as in [the annular count (5)](which-regularized-zeros-are-already-present-at-most-multipliers-in-every-prime.md#a-growing-annulus-count-and-its-abel-limit). For \(R\to\infty,\ R\le c_A'' n/\ln n\), the number of strip zeros with \(R<|s-1|\le2R\), divided by \(R\), consequently tends to \(\ln(v/u)/\pi\). These zeros belong to the Mellin transform of the measured determinant coefficients. The individual eigenvalues of any one fixed-retention walk enter that measurement via its own determinant.

The positive binary quantity (1) has a vanishing bulk value and still measures rank at every mark. Uniformly bounding it on the exceptional high-order marks in the equivalent split-prime formulation remains open.

In fact with \(\rho=n^{-1/4}\) the Abel sum over **all** zeros in that strip converges,
\[
 \rho\!\!\sum_{G_x(s)=0,\ |\operatorname{Re}s-1|\le1/4}
       e^{-\rho|\operatorname{Im}s|}\longrightarrow \frac{\ln(v/u)}{\pi}.
\]
Here the transform need not be rational. On \(\operatorname{Re}s\ge1/2\) it is bounded in modulus by \(2(u+v)\), since \(0\le F_q\le\theta\ln q\); and \(|G_x(1)|\) is bounded below by (3). Map this half-plane to the disk by \(w=(s-1)/s\). Jensen's formula and passage to the disk boundary give \(\sum(1-|w|)\le C\) uniformly for its zeros. In the indicated strip \(1-|w|\gg(1+|\operatorname{Im}s|^2)^{-1}\). Beyond height \(R=c_A'n/(2\ln n)\) this bounds the Abel tail by \(C\rho(1+R^2)e^{-\rho R}=o(1)\). On the remaining strip sum the boundedly displaced arithmetic sequence, as in the reachability count.

## Which returns distinguish a small real source

At any split-prime mark representing a native algebraic nonunit, \(\mathcal R_{n,2}=0\) exactly. All native binary sums are distinct: the first and last nonzero coefficients of a signed collision would both be units in \(\mathbb Z\), making every nonzero root an algebraic unit. The same vanishing holds at a native unit of full binary rank, for example whenever a conjugate has modulus at least two or at most one half. In general \(\mathcal R_{n,2}=0\) if and only if \(b_n=n\), by positivity of the binary polynomial.

There is an exact small-measure calibration even though the mask is averaged *before* taking the logarithm of the physical return probability. Suppose \(H=\ln M(\alpha)\to0\) is carried up to \(o(H)\) by a bounded number of real conjugates on one side of the circle, allowing either sign. At \(\theta/H\to\lambda>0\) one has
\[
 \frac{F_q(\theta)}{H}\longrightarrow \min(1,\lambda\ln q),\qquad
 \mathcal R_{n,q}=(\ln q)\ln(1/H)+(\ln q)\ln(\ln q)-\ln q+o(1).        \tag{4}
\]
Take \(n\to\infty\) at each source first or assume \(d\ln(2n)=o(nH)\). At natural width the results transfer to all its reducing primes in these regimes by the norm bound. This includes the Salem case. Defining the native walk on the additive group generated by the powers gives the same return probabilities there. At fixed source their negative logs are subadditive since zero returns from both blocks give a zero full return. For \(F_q\le\min(\theta\ln q,H+o(H))\) use the diagonal word and the full embedding support respectively.

For the lower bound adapt the [separated-cell argument and the mixed-sign Jacobians](when-several-real-conjugates-share-the-subset-sum-growth.md#independent-perturbations-at-several-real-places). Use its rescaled cells of length \(\delta\), its separated interiors of relative length \(1-2\varepsilon\), and blocks of \(K\) bins of length \(\Delta\), \(K=\lceil\Delta\rceil\). Keep one uniformly chosen retained position in each occupied interior, independently for each parity. There is no lower quota and no conditioning on a block being good. The earlier-difference bound after taking divided differences is \(R=O_{r,c,q}(1+\Delta/\delta)\), since each parity has at most \(\Delta/\delta\) chosen positions in each bin. At fixed mask, dropping the other digits can only increase its return probability by Cauchy–Schwarz or Fourier positivity.

Independently in each cell of each parity, there is a nonzero digit difference with limiting probability
\[
 P=(1-1/q)
       \left(1-\exp\left[-\frac{\lambda(\ln q)(1-2\varepsilon)\delta}
                                      {2(1-1/q)}\right]\right),
\]
because \(\tau_q(\theta)/H\to\lambda(\ln q)/(1-1/q)\). Conditional on occupation, a chosen position is uniform on the corresponding cell interior in that parity. Its digit labels are independent of that position. The probability \(\rho\) that fewer than \(L\) labels differ in a bin on one parity has
\[
  -\ln\rho=-(\Delta/\delta)\ln(1-P)+O_{L,P}(\ln(2\Delta/\delta))
\]
in the small-\(H\) limit at fixed cell and bin parameters. Here \(L\) is the fixed number of independent rows used for the later active parity in the mixed-sign proof. Condition on all the occupancies and digit differences before applying its determinant estimate on the last active bins. It gives the same volume cost, with exponent at least half the sum of the two nonnegative last-bin indices times the total radial rate per bin. Later inactive bins of each parity cost the indicated powers of \(\rho\). Summing over last bins, the negative log of the **mean** close-pair probability per block is at least \((K-1)\min(S\Delta,-2\ln\rho)-O(\ln(2K))\) in the limit in \(H\), with constants depending on the fixed cell parameters, where \(S\) is the fraction of \(H\) at the selected places. The earlier Cauchy–Schwarz bound for each fixed mask multiplies block close-pair probabilities. The masks on distinct blocks are independent, so their expectations multiply as well. This last step yields a bound on the logarithm of the averaged return. Let \(\Delta\to\infty\), then \(\delta,\varepsilon\downarrow0\). Now \(-2\ln(1-P)/\delta\to\lambda\ln q\) in these limits. Taking \(S=1\) proves the first assertion. Parities and time reversal treat the signs and the contracting case exactly as in the real-place estimate.

For integration at zero use the native estimate \(b_n\gg nH\) and the quadratic bound in (1), giving \(\theta\ln q-F_q(\theta)\le C\theta^2/H\) near zero. On \(\theta\ge H\) the full embedding cap gives \(F_q/H\le1+o(1)\) under the width hypothesis. Dominated convergence after rescaling yields the same constant as the model \(F_q(\theta)=\min(\theta\ln q,H)\), for which the integral equals \((\ln q)\ln((\ln q)/H)-\ln q+H\). This proves (4).
