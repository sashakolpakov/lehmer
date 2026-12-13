# How many fair-bit values a sparse mask of powers must separate

Fix C>0, a prime p, N≤C ln p, and x of multiplicative order at least N in the prime field. Let J be any m sites in [0,N). With independent fair bits B_j, put E₁(J)=−ln max_y Pr(Σ_{j∈J} B_j x^j=y). Uniformly as m grows,

    E₁(J) ≥ c_C (ln m)^(5/4)/(ln ln m)^(1/4).                         (1)

The same conclusion holds with an absolute constant over the complex numbers for arbitrary distinct integer powers of any nontorsion nonzero x, with no restriction on their span. Collision entropy and logarithmic support size are at least E₁. In the prime field this is a cardinality bound on top of the previous all-mask bound c_C m(ln ln N/ln N)^3. In particular it applies when m grows arbitrarily slowly compared with the ambient logarithmic width. It gives no absolute positive rate per site. [Earlier all-mask bound](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#heat-return-at-every-time-after-erasures)

Fix a binary word v and toggle a uniformly chosen t-subset of its m sites, with 1≤t≤m/2. Conditional on v, the change in endpoint is a sum of t of the distinct labeled sites with previously fixed signs 1−2v_j. For every prescribed value y the number of t-subsets yielding y is at most

    exp(C_C t^5 ln(2t)) m^floor(t/2).                                   (2)

To see this, first count ordered t-tuples. For y different from zero, remove inclusion-minimal nonempty zero subsums until the remaining terms form a nonempty sum y with no vanishing subsum. For y=0 partition everything into minimal vanishing subsums. The choice of a partition of the t labels and, when necessary, the distinguished residual part costs at most (t+1)^(t+1). The prescribed nonzero sum on a residual part of size u admits at most exp(C_C u^5 ln(2u)) assignments of sites and signs, by the prescribed-sum estimate linked below. In a zero part of size u≥2, fix its first site in at most m ways and use its assigned sign. The other u−1 terms have prescribed nonzero sum and have no vanishing subsum. Their assignments cost at most exp(C_C (u−1)^5 ln(2u)). There are at most floor(t/2) zero parts, and the sum of the fifth powers of all part sizes is at most t^5. This proves (2), even if assignments reusing sites are counted for the upper bound. Actual toggles use distinct sites. The prescribed-sum estimate is uniform in the target and in the positions of the sites. [Prescribed sums, (3)–(4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers) · [Amoroso–Viada, Theorem 6.2](https://doi.org/10.1215/00127094-2009-056)

The conditional maximum probability on the Hamming sphere about any v is therefore at most (2) divided by binom(m,t). If v itself is uniform on the binary cube and independent of the selected t-subset, its toggled word is also uniform. Averaging the conditional bound gives

    E₁(J) ≥ ceil(t/2) ln m − t ln t − C_C t^5 ln(2t),                  (3)

using binom(m,t)≥(m/t)^t. Set t=floor(c(ln m/ln ln m)^(1/4)) with sufficiently small c depending only on C. Then the last two terms cost at most one quarter of t ln m for m sufficiently large, proving (1).

The earlier sparse-subset theorem uses the same arithmetic count to prove that most small fixed-weight subsets in a complete window have unique representations. Here the estimate is on the mass of each prescribed endpoint under the original fair law, for every chosen mask. The Hamming-sphere bound is uniform even in the center word. [Fixed-weight uniqueness on the original interval](../../solved-conjectures/research/lehmer-mahler-measure/sparse-subsets-in-the-original-prime-cycle-window.md)
