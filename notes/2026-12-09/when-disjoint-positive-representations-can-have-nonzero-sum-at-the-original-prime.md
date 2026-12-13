# Disjoint positive representations of a nonzero residue at the original prime

Fix a list of \(N\) nonzero elements of \(\mathbb F_p\), and even \(4\le r<p\). A representation uses each selected site once. Let \(E\) bound the negative logarithm of the collision probability of its fair binary sum and put \(\Xi=2E+\ln(N+1)\). When an original list is given, its fair exponent works on every prescribed signing and sublist: a sign change translates the fair sum, and adding independent sites decreases collision probability.

Let \(B_r\ge2\) be an exponential base for fixed-petal sunflowers: more than \(B_r^k\) distinct \(k\)-sets contain an \(r\)-sunflower. It can be chosen with \(\ln B_r=O((\ln r)^4(\ln\ln(2r))^{5/2})\). [Fixed-petal theorem, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/An-exponential-bound-for-sunflowers-November-24-2026/README.md)

## Removing all zero subsums

Suppose there are no \(r\) nonempty pairwise disjoint subsets with the same size and the same **nonzero** sum. Call a nonempty subset primitive if it sums to zero but every proper nonempty subset has nonzero sum. For each site \(i\), at most \(B_r^{j-1}\) primitive \(j\)-sets contain \(i\). Otherwise their links at \(i\) give a sunflower. Reinserting \(i\) in the core \(C\) gives a nonempty proper subset of each of the distinct primitive sets. The petals therefore give \(r\) nonempty disjoint sets with the same size and the same nonzero sum \(-\sum_{i\in C}a_i\). In particular the total number of primitive \(j\)-sets is at most \(NB_r^{j-1}/j\).

Keep sites independently with probability \(t=1/(4B_r)\). The expected number of surviving primitives is at most \(Nt\sum_{j\ge2}(tB_r)^{j-1}=Nt/3\), since single sites are nonzero. Some outcome allows deletion of one site from each surviving primitive and retains at least \(2Nt/3\) sites. This sublist has no nonempty zero subsum, since each would contain a primitive. It still has no \(r\) disjoint representations of a common nonzero sum. The ordinary cyclic-shift rank bound, applied just once on that sublist, gives
\[
       \frac{N}{6B_r}\ln\frac r{r-1}\le(r-1)\Xi.                         \tag{1}
\]
In particular, on every prescribed signed mask with \(N/(E+\ln(N+1))\to\infty\), disjoint equal-size representations of a nonzero field element exist with multiplicity tending to infinity. This requires no exclusion of primes: for any fixed target multiplicity, at the finitely many characteristics too small for (1), some nonzero value itself occurs at least \(N/(p-1)\) times. For odd multiplicity one may use the next even multiplicity and discard a set. [Cyclic-shift rank bound (7)](how-many-disjoint-positive-representations-can-share-one-value.md#a-cyclic-shift-matrix-for-genuinely-disjoint-representations)

## Counting how many forward moves can represent zero

If every primitive has cardinality at least \(\ell\ge2\), put
\[
    t=\min\{1,r^{1-1/(\ell-1)}/(4B_r)\}.
\]
Under the same absence hypothesis one has
\[
       \frac{2Nt}{3r}\le(r-1)\Xi.                                       \tag{2}
\]
If there are no primitives, any \(\ell\ge2\) can be used. The bound also applies to the additive group of a characteristic-zero field using the characteristic-zero cyclic-shift comparison.

Keep each site independently with probability \(t\) and give retained sites independent uniform colors in \(\mathbb Z/r\). A forward move lets each site stay or advance one color and preserves all color-class sums and cardinalities. Conditional on a sublist of size \(s\), the mean number of such moves, including the unchanged word, is at least \((r/(r-1))^s e^{-(r-1)\Xi}\). Indeed the matrix \((I-S)^{\otimes s}\) for the cyclic shift \(S\) has rank \((r-1)^s\); its principal submatrix on a record fiber of size \(b\) has trace \(b\) and hence at least \(b^2/(r-1)^s\) nonzero entries by the Frobenius norm inequality. Summing and using the record entropy bound \((r-1)\Xi\) gives the assertion. Averaging over the retained sites gives log mean at least \(N\ln(1+t/(r-1))-(r-1)\Xi\ge Nt/r-(r-1)\Xi\).

In every nontrivial preserving move the outgoing sets from all colors have equal positive size and equal sum. Under the absence hypothesis this sum is zero. Partition each outgoing set into disjoint primitives. Any given collection of disjoint, color-assigned primitives determines at most one move from a coloring and is usable with probability \(\prod_P(t/r)^{|P|}\). Sum these nonnegative weights, then discard the restriction that distinct primitives have disjoint supports. The resulting upper bound on the mean is \(\prod_P(1+r(t/r)^{|P|})\), including the empty move. Writing \(q=B_rt/r\le r^{-1/(\ell-1)}/4\), its logarithm is at most
\[
    Nt\sum_{j\ge\ell}\frac{q^{j-1}}j
       \le Nt\,\frac{q^{\ell-1}}{1-q}\le \frac{Nt}{3r}.
\]
Comparison proves (2). In particular a sufficient scale for nonzero packing is \(N>C(r^2+B_r r^{1+1/(\ell-1)})(E+\ln(N+1))\) for an absolute \(C\).

## Excluding short zero subsums at a slow high-order multiplier

Take \(n=\lceil\log_2p\rceil\), \(\mathrm{ord}_p(x)>\sqrt p\), and let \(h=E/n\to0\) for the full fair word at \(x\). Fix an arbitrary \(N\)-site mask, \(N\asymp n\), and arbitrary signs \(\sigma_i\). There is a marked nontorsion algebraic unit \(\alpha\) reducing to \(x\) with \(H=\ln M(\alpha)\ll h\) and native fair exponent \(E'=E+o(E)\). Its degree satisfies \(d\ll E/(L\ln L)\), \(L=\ln(1/h)\): first \(E'\ge\min(d,n)\ln 2\) by the initial independent sites, then apply the native common-precision bound with \(\ln(n/d)\ge L-O(1)\). Also \(\ln n=o(E)\) in this range. [Every-prime marked comparison](two-collisions-below-the-entropy-scale-in-a-prime-cycle.md#keeping-a-marked-nontorsion-factor-at-every-prime) · [Native degree bound (1)](common-precision-layers-of-congruent-power-relations.md) · [Small Mahler measure of the marked unit](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md)

Choose a line through zero avoiding all the signed native sites \(\sigma_i\alpha^i\) in one complex embedding. At least \(N/2\) lie in one open half-plane; retain those \(N'\) sites. Every nonempty subsum has nonzero native value \(s\). If its reduction is zero and it uses \(j\) sites, the nonzero integer norm is divisible by \(p\), while its conjugate factors give
\[
       p\le |N_{\mathbb Q(\alpha)/\mathbb Q}(s)|\le j^d e^{(n-1)H}.       \tag{3}
\]
Consequently (2) applies there with \(\ell=\lceil\exp((\ln p-(n-1)H)/d)\rceil\), which is at least \(\exp(c L\ln L/h)\) for all sufficiently small \(h\). For \(r=O(h^{-1/2})\), the factor \(r^{1/(\ell-1)}=1+o(1)\). Thus every signed mask as above admits nonzero packing whenever \((r^2+B_r r)(E+\ln n)=o(N)\). In particular it admits multiplicity at least
\[
       \exp\!\left(\frac{c L^{1/4}}{(\ln(2+L))^{5/8}}\right)
\]
for an absolute sufficiently small \(c>0\) and large enough \(n\), by choosing an even integer and decreasing \(c\) to absorb rounding. These bounds guarantee a common value in the original prime field.

There is a separate range in which the full square-root number of representations has a common native value and reduces to a nonzero field element. On the half-plane list the characteristic-zero rank bound forces a native packing for any even \(r\) with
\[
      N'\ln\frac r{r-1}>(r-1)(2E'+\ln(N'+1)).
\]
Each representation uses at most \(N'/r\) sites. Thus (3) proves that their common reduction is nonzero as soon as \(d\ln(N'/r)+(n-1)H<\ln p\). In particular \(h\ln n=o(L\ln L)\) suffices uniformly, and the largest even integer at most \(\sqrt{N'/(2E'+\ln(N'+1))}\) gives at least \((1/2-o(1))\sqrt{N/E}\) disjoint representations. The unrestricted square-root rank estimate permits zero. Its extension to a nonzero endpoint at this multiplicity for every rate \(h\to0\) on an arbitrary dense signed mask remains open.
