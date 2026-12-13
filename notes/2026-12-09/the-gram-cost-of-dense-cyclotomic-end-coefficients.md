# The Gram determinant cost of dense cyclotomic end coefficients

Let U be monic and squarefree of degree a≥1 with all roots on the unit circle. Form G_n(H) from the full coefficient vectors of H,T H,…,T^{n−1}H with Euclidean inner product. For r,n≥1,

    ln det G_n(U^r) ≤ r² [a ln(n+ra)−ln|disc U|].                     (1)

Take N=n+ra. The ra-by-N evaluation matrix E has entries binom(j,b) ζ^{j−b}, one row per root ζ and derivative order 0≤b<r, and columns 0≤j<N (zero entries for j<b). The coefficient matrix X of the n translates spans its kernel, since those polynomials are precisely the multiples of U^r of degree below N. The first ra columns E₀ form a confluent Vandermonde with |det E₀|²=|disc U|^{r²} by the divided-derivative convention. The complementary last n rows of X have triangular determinant one. The absolute maximal minors of X therefore equal the complementary minors of E divided by |det E₀|, by writing both spaces as graphs over these coordinates. Cauchy–Binet gives det G_n(U^r)=det(EE*)/|disc U|^{r²}. Each order-b row has squared norm at most N^{2b+1}. Hadamard and ∑_{b<r}(2b+1)=r² give (1).

In the reciprocal three-block theorem the number of terms of the cyclotomic end U enters only in bounding ln det G_n(U^{2r}) in (5). One may instead assume U squarefree up to sign with

    ln a − (ln |disc U|)/a ≤ K.

The same positive gap follows when W≤c_K D, with arbitrary middle coefficients and arbitrarily many terms in U. At fixed r the cost is at most 4r² a [K+ln(2r+n/a)], bounded by C_{r,K} W[1+ln(2+n/W)] for a≤W. Its ratio to D tends uniformly to zero with W/D, as required. For a product of b factors, Heine's formula and Hölder bound ln det G_n(∏ U_i^r) by the mean of the bounds for G_n(U_i^{rb}). Two different end coefficients can therefore be tested separately after symmetrization. [Three-block determinant inequality (5)](a-constant-fraction-gap-for-reciprocal-three-packet-polynomials.md)

## Squarefreeness alone admits a large determinant

Let U_R=∏_{k≤R} Φ_k and a=∑_{k≤R}φ(k), comparable to R² by counting coprime pairs. Its distinct root angles have separation at least R^{−2} in ℝ/ℤ. For n=⌈K R²⌉ with a sufficiently large fixed K,

    ln det G_n(U_R) ≥ a ln R−O(a).                                     (2)

At r=1 the exact minor formula has numerator det(EE*)≥(c n)^a. Indeed take a shifted Fejér kernel of order M=⌊(n+a)/2⌋ with all frequencies in [0,n+a). Its triangular coefficients lie in [0,1], so its evaluation Gram matrix is bounded above by EE*. The diagonal is M. Off-diagonal entries at separation t have magnitude at most 1/(4M‖t‖²). In either angular direction successive separations up to half a circle are at least j/R². The off-diagonal absolute row sum is at most C R⁴/M. For K large, Gershgorin proves the lower bound. The frequency shift conjugates the Fejér matrix by a diagonal unitary.

Also ln|disc U_R|≤a ln R+O(a). Factor T^k−1 and evaluate its derivative at the primitive k-th roots to see |disc Φ_k|≤k^{φ(k)}. The additional logs from pairwise resultants are twice ∑_{p^e≤R} ln p ∑_{k≤R/p^e} φ(k), by the cyclotomic resultant formula. This is O(R²) since ∑_{p,e} ln p/p^{2e}<∞. Substitution in the minor formula proves (2). [Cyclotomic resultant formula](https://doi.org/10.5486/pmd.1997.1721)

Here n/a is bounded and the logarithmic cost per coefficient tends to infinity. This rules out a universal O(a) cost in this volume estimate even for squarefree cyclotomic ends and an arbitrarily large fixed ratio n/a. A general gap for those ends would require additional input.

For any fixed Y-degree q the [two-end proof](a-fixed-number-of-linear-width-packets-with-two-cyclotomic-ends.md) gives the same conclusion for two squarefree cyclotomic ends with bounded deficits. Omit its binomial padding, take V=U₀U_q with normalized constant coefficients, and use Heine–Hölder on these two factors with (1) at exponent 2(k+1). This supplies exactly the o(D) error in its inequality (4) as W/D→0, uniformly at fixed q,K. The remaining steps already allow that V, including any shared roots.
