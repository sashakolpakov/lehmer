# A certified collision bound at the fourth power of Lehmer's Salem number

Let \(\tau=1.176280818\ldots\) be the real Salem root of \(T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1\). For every \(h\), the probability that two independent fair binary sums on the first \(h\) powers of \(b=\tau^4\) coincide satisfies
\[
                              c_h(b)\le (328/625)^h .                    \tag{1}
\]
The exponent \(\ln(625/328)>0.6447380\) is uniform in the length. [Exact integer verifier](verify_fourth_power_salems_binary_collision_bound.py)

This makes five the **exact** number of width-\(n\) columns needed to mix pointwise in the unconditional logarithmic family at stride five, with independent fair bits, even when the four additional coefficients must be short powers of the original generator and each must preserve its exact order. Here \(n=5\lfloor(\log_2p)/5\rfloor\). On a positive proportion of primes in every large dyad the construction works at \(\gg\ln p\) different generators of one order. We give the single-generator mixing deduction below.

## A positive test function for the real difference process

Read a pair of words from the highest degree down. Their real residual evolves as \(r\mapsto b r+d\), where \(d=-1,0,1\) with probabilities \(1/4,1/2,1/4\). If the final residual vanishes, every intermediate residual has modulus at most \(1/(b-1)\), by summing the possible size of the remaining tail after dividing by its leading place. Put \(x=(b-1)|r|\). By symmetry the transitions from \(x\) are
\[
                   x\longmapsto |b x+d(b-1)| .
\]
A transition above 1 cannot occur on a path that returns to zero.

Partition \([0,1]\) into \(M=200000\) cells of length \(1/M\), using the index \(i=\min(\lfloor Mx\rfloor,M-1)\). For nonnegative cell values let \(U\) add the three branch maxima over the surviving image cells, with integer weights \(1,2,1\). An empty image contributes zero. The image bounds in the verifier are outward rational enclosures using
\[
           1914450139/10^9 < b < 1914450140/10^9 .
\]
For example, on the closed \(i\)-th cell an unreflected scaled branch value belongs to the range from \(b(i+dM)-dM\) through \(b(i+1+dM)-dM\). Each endpoint is enclosed at both extremes of the rational range for \(b\) before taking absolute values and intersecting with the surviving state interval. Thus for every actual state the one-step expectation with killing is at most \(Uv/4\) on its cell.

Starting with the all-ones vector, take \(v=U^{50}\mathbf 1\). Every entry of \(v\) is positive. The exact maximum over the cells is
\[
                 \max_i\frac{(Uv)_i}{4v_i}
                   =\frac{49129672031}{93633836324}
                   <\frac{328}{625},
\]
attained at \(i=199997\). The verifier checks every cell by integer cross multiplication. Since \(v\) is a positive test function, the killed expectation of its final value from zero is at most \((328/625)^h v_0\) at **every** length. Every path that actually returns to zero survives and contributes exactly \(v_0\). This proves (1). The finite iteration constructs the test function. Applying the verified inequality at each step supplies the unlimited time horizon.

## Mixing a single ordinary binary list at linear radical degree

Use the same-order prime family with \(y\) reducing \(\beta_k^k=\tau\), where \(k\asymp\ln p\) and \(k/\ln p\) is chosen sufficiently small. All selected \(k\)'s are odd. Fix \(a=1024\) and \(Q=4a=4096\). Within one period use the mask \(\{0,4,\ldots,4(a-2)\}\) and all its cyclic translates. Each physical position belongs to \(a-1\) of the \(Q\) translates.

At one translate of the full stride-four list before deletion, partition positions modulo \(k\). Each coordinate of the radical basis then sees a single consecutive segment in powers of \(\tau^4\), times a nonzero scalar, since \(k\) is odd. Distinct values in different coordinates combine injectively. Thus before deleting positions in a prefix of length \(L\) the native collision probability is at most \((328/625)^{L/4+O(1)}\), by (1). Deleting one in every \(a\) stride-four sites increases the bound by at most \(2^{L/Q+O(1)}\). Indeed the two words can agree independently on every removed site, an event of probability \(2^{-\#\mathrm{removed}}\). Consequently the thinned prefix has native log inverse collision probability at least
\[
                   L\left(\ln(625/328)-\frac{\ln2}{1024}\right)/4-O(1).
\]

The associated length in units of \(\log_2p\) is
\[
    \frac{4\ln2}{\ln(625/328)-(\ln2)/1024}
              =4.30485329865\ldots < 4.305 < 5-\ln2.                  \tag{2}
\]
Take a fixed constant strictly between the left side and \(4.305\) and round its product with \(\log_2(2X)\) upwards for the prefix length \(L\) on the dyad. The native collision probability is at most \(1/p\) eventually. For distinct native endpoints the nonzero norms of their differences have log absolute value \(O_\tau((\ln X)\ln\ln X)\). There are \(O(\ln X)\) indices and fixed \(Q\) masks, hence the total extra collision probability summed over dyadic primes, all indices and masks is \(O_\tau((\ln X)\ln\ln X)\), by dividing the norm log bound by \(\ln X\) for each possible prime divisor. Fix \(\delta=1/2048\). Markov's inequality shows that only \(o(X)\) pairs of prime and index have extra collision greater than \((\ln X)^{1+\delta}/X\) on any of the masks. Before deletion a positive proportion of primes have \(\gg\ln X\) eligible indices. After deletion this still holds on a positive proportion, simultaneously with the earlier density-zero prime exclusions. Thus each retained prefix law at each mask has \(p\sum\mu(v)^2\ll(\ln p)^{1+\delta}\). [Same-prime family and norm averaging](a-logarithmic-family-of-generators-at-one-order-would-witness-failure-of-lehmer.md#how-many-directions-suffice-for-independent-fair-bits)

At full width \(T=\lceil 4.305\log_2p\rceil\), every full translated mask admits copies of its measured prefix shifted by any of \(0,Q,\ldots,(k-1)Q\), since \(Qk<T-L\) by taking the fixed ratio \(k/\ln p\) small. The powers \(1,y^Q,\ldots,y^{(k-1)Q}\) are dissociated: they are independent over the source field before reduction because \(\gcd(k,Q)=1\), and \(Qk\) can be taken below the width of faithful binary reduction. Write \(\psi_c\) for the fair full-width walk on translated mask \(c\). For each nonzero Fourier frequency \(\xi\), apply Chang's inequality to the \(k\) frequencies \(\xi y^{eQ}\) and the measured law \(\mu\). Some admissible shift has magnitude \(O(\sqrt{\ln\ln p/\ln p})\). Its bits appear independently in \(\psi_c\). Also \(\sum_\xi|\widehat\psi_c(\xi)|^2\ll(\ln p)^{1+\delta}\) since the unshifted prefix is contained in the full mask. [Dissociated Fourier inequality and window selection](short-power-shifts-and-the-covering-time-of-one-marked-generator.md#five-independent-residue-classes-in-a-single-word)

For the independent fair law \(\sigma_T\) on all \(T\) positions, the exact identity \(|\widehat\sigma_T|=\prod_{c=0}^{Q-1}|\widehat\psi_c|^{1/(a-1)}\) holds frequency by frequency. Apply Hölder with all \(Q\) exponents equal to \(Q\). Each resulting \(Q/(a-1)\)-power sum on nonzero frequencies is at most
\[
 O\!\left((\ln p)^{1+\delta}
       \left(\frac{\ln\ln p}{\ln p}\right)^{(Q/(a-1)-2)/2}\right)
 = o(1),
\]
since \(\delta<2/(a-1)\). Fourier inversion gives \(\max_v|p\sigma_T(v)-1|=o(1)\) for this genuine single-generator walk. Any longer independent tape has the same guarantee.

Finally the consecutive intervals supplied by the greedy prime-exponent lemma for five columns have total union width at least \((5-\ln2-o(1))n > T\). In each physical position choose one of its containing columns and use its bit. These chosen bits are independent and form a full ordinary tape on the contiguous union. All other bits, including the overlapping sites from different columns, are independent of the chosen ones and add a further convolution. Thus the **original** five-column fair law has the same pointwise mixing conclusion. Four arbitrary scalar directions give at most \(|S_n(y)|^4<p^{1-\eta}\) residues by the fixed slack \(4\log_2\tau<1\) and a sufficiently small fixed \(k/\ln p\). [Prime exponents and the four-column obstruction](short-power-shifts-and-the-covering-time-of-one-marked-generator.md#choosing-short-powers-that-preserve-the-exact-order)
