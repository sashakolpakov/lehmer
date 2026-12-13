# How unit-circle conjugates limit the support retained by any mask

For an algebraic number \(\alpha\), let \(S_I\) consist of the distinct subset sums of \(\alpha^i\), \(i\in I\), and write \(S_n=S_{[0,n)}\). Let \(Z\) be any nonempty conjugation-closed set of distinct conjugates on the unit circle and put \(u=|Z|\), counting both members of a complex pair. Set
\[
 C_Z=\max_{z\in Z}\sum_{w\in Z\setminus\{z\}}\frac{2}{|z-w|},
 \qquad A=n+C_Z.
\]
For **every** mask \(I\subset[0,n)\) of size \(m\),
\[
 \ln\frac{|S_n|}{|S_I|}
 \ \ge\ G_n(m):=\sum_{h=m}^{n-1}
 \ln\!\left(1+
  \left[1+\frac{3hA^2}{u^2(n-h)}\right]^{-1/2}\right).                \tag{1}
\]
For fixed \(0<\delta<1\), put
\[
 D(\delta)=\int_\delta^1\sqrt{\frac{1-a}{a}}\,da
           =\arccos\sqrt\delta-\sqrt{\delta(1-\delta)}.
\]
At a fixed source this gives
\[
 \limsup_{n\to\infty}\ \max_{|I|\le\delta n}\frac{|S_I|}{|S_n|}
                \ \le\ \exp[-uD(\delta)/\sqrt3].                        \tag{2}
\]
Thus a positive density of deleted sites costs an exponential factor in the number of unit-circle conjugates. The denominator measures distinct occupied endpoints, with no weighting by their number of representations.

## The gain from one of the omitted sites

Write \(v_i=(z^i)_{z\in Z}\in\mathbb C^u\). The positive matrix \(V V^*=\sum_{i<n}v_i v_i^*\) has diagonal \(n\). Each off-diagonal entry is a geometric sum of magnitude at most \(2/|z-w|\). The row-sum bound gives \(\|VV^*\|\le A\), hence \(\|V\|^2\le A\) for both synthesis and analysis.

At an intermediate mask \(J\) of size \(h\), translate its subset sums by minus half their total generator sum. Let \(Y\) be uniform on these distinct centered points, and let \(y\in\mathbb C^u\) be the vector of its selected embeddings. For every realization of \(Y\), choose one binary word representing the corresponding uncentered point. Its centered coefficients are \(1/2\) or \(-1/2\) on \(J\) and zero elsewhere, giving \(\|y\|^2\le Ah/4\).

For an omitted site \(j\) the real linear functional
\[
                         F_j(Y)=v_j^* y/u
\]
is real because \(Z\) is closed under complex conjugation. Its increment in direction \(\alpha^j\) is one. Partition the \(M=|S_J|\) points into the \(N_j\) occupied cosets of the infinite cyclic subgroup \(\mathbb Z\alpha^j\). From every coset at least one new point is created by adjoining the site \(j\). On a coset of size \(k\), the values of \(F_j\) differ by distinct integers. The pairwise difference formula bounds their variance, and therefore their mean square, below by the variance \((k^2-1)/12\) of \(k\) consecutive integers. Summing over cosets and using \(\sum k^3\ge M^3/N_j^2\) gives
\[
 b_j:=\frac{|S_{J\cup\{j\}}|}{M}-1
              \ \ge\ \frac{N_j}{M}
              \ \ge\ (1+12\,\mathbb E F_j(Y)^2)^{-1/2}.
\]
On the other hand, \(\sum_{j<n}|F_j(Y)|^2\le A\|y\|^2/u^2\). Some omitted \(j\) therefore has \(\mathbb E F_j(Y)^2\le hA^2/[4u^2(n-h)]\). Adjoin this site and repeat until every site is present. The gains telescope to (1).

## Width dependence and independent copies

For \(h\ge\lfloor\delta n\rfloor\), \(h<n\), set \(t_h=(u/\sqrt3 A)\sqrt{(n-h)/h}\). The summand in (1) is \(\ln(1+t_h/\sqrt{1+t_h^2})=t_h(1+O(t_h))\). When \(u=o(n)\), \(\max t_h=O_\delta(u/n)\). The decreasing integrand gives a lower Riemann-sum bound from \(h=\lfloor\delta n\rfloor\). In particular, uniformly over all masks of size at most \(\delta n\),
\[
 \ln\frac{|S_n|}{|S_I|}
 \ \ge\ \frac{u}{\sqrt3}\frac{n}{n+C_Z}
                       (1-O_\delta(u/n))D(\delta).                       \tag{3}
\]
This proves (2) and permits moving sources. The implicit constant is uniform for \(1/2\le\delta<1\). Since \(D(\delta)\ge (2/3)(1-\delta)^{3/2}\), if \(C_Z=o(n)\), \(u\to\infty\), \(u=o(n)\), retaining a fixed fraction \(c>0\) requires at least \(n(1-O_c(u^{-2/3}))\) sites.

The bound also respects allocations across independent copies of an \(n\)-site list. With \(r\) such copies and a total budget \(s\), the exact best log fraction is the maximum of \(\sum_{i=1}^r\ln f_n(h_i)\) over integer \(0\le h_i\le n\), \(\sum_i h_i=s\), where \(f_n(h)=\max_{|I|=h}|S_I|/|S_n|\). For \(n\) fixed and \(s/r\to a\), this maximum divided by \(r\) tends to the upper concave envelope of the list \(\ln f_n(h)\) at \(a\). The upper bound is Jensen's inequality. For the lower, use the two supporting integer sizes on the relevant linear segment, round their numbers of copies, and assign the remaining sites by changing the size of at most one copy. Each change has bounded cost at fixed \(n\). Already at finite \(r\) the best fraction is at most \(\exp[-rG_n(s/r)]\), with linear interpolation. Indeed \(G_n\) is convex because its summands decrease in \(h\).

## Reduction to actual primes and a sequence of Salem sources

For a monic irreducible integral minimal polynomial of degree \(d\) and log Mahler measure \(H\), any nonzero native signed word at width \(n\) has nonzero integer norm of absolute value at most \(n^d e^{(n-1)H}\). If this is less than \(p\), reduction at **every** root modulo \(p\) preserves the full binary partition, hence the support ratio for all masks simultaneously. For fixed \(H<\ln2\) this holds eventually at \(n=\lceil\log_2 p\rceil\) for each fixed source.

There is an elementary degree-only estimate on the onset of (3). Form the Vandermonde determinant on all conjugates, whose absolute value is at least one by the nonzero integral discriminant. For two unit-circle conjugates \(z,w\), subtract their columns. The resulting difference column has norm at most \(d^{3/2}|z-w|\), since \(|z^i-w^i|\le i|z-w|\). Every other column for a conjugate \(v\) has norm at most \(\sqrt d\max(1,|v|)^{d-1}\). Hadamard therefore gives \(C_Z\le 2u\,d^{(d+2)/2}e^{(d-1)H}\). In particular for \(H\le\ln2-\epsilon\), \(d\ln(2d)=o(\ln n)\) and \(u\to\infty\), (3) gives the exponential loss in \(u\) at every reducing root of natural width.

For an unconditional example, take distinct Salem numbers tending to the plastic number \(\rho\), the real root of \(T^3-T-1\). Salem's construction applies since \(\rho\) is Pisot. Their degrees are unbounded, since bounded degree and bounded Mahler measure allow only finitely many integral minimal polynomials. Pass to a subsequence with degrees tending to infinity and measures bounded strictly below \(2\). Here \(u=d-2\). Every positive power generates the same field because all embeddings over the real expanding power must map the original Salem number to its unique conjugate of that modulus. Thus the growing obstruction already occurs without passing to radicals. [Salem's construction, reviewed by Smyth in §3](https://arxiv.org/abs/1408.0195) · [Local construction from the plastic polynomial](the-entropy-lost-where-two-binary-blocks-overlap-in-a-salem-relation.md)

For each such fixed Salem source, a positive fraction of primes in every sufficiently large dyad admit a reducing root of order \(>\sqrt p\). Choose successively large dyads for successive sources, so that the width satisfies the preceding inequalities. At their selected high-order marks the best support fraction for any fixed density \(\delta<1\) tends to zero. The dyad threshold and the prime fraction here can depend on the source. Moreover for each fixed source \(\beta<2\), its positive real embedding gives \(|S_n|\ge\beta^{n-1}\) because the real binary sums have gaps at most one. Lattice counting in its embedding space gives \(|S_n|\le O_\beta(\beta^n(1+n)^{d-2})\). The dyads may thus also be chosen so the observed support exponent \(\ln|S_n|/\ln p\) tends to \(\log_2\rho\). The example constrains uniform compression while leaving the unrestricted positive-exponent problem open. [Prime order estimate](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root) · [Fixed-source mask lower](how-few-sites-reach-a-positive-fraction-of-the-sums-at-a-salem-prime.md)
