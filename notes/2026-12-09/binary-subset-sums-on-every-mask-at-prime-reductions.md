# Binary subset sums on every mask at prime reductions

Let P be a monic irreducible integer polynomial with unit constant term, α a root, d its degree and s=ln M(P). Fix X≥2 and an integer N≥1. For J⊂{0,…,N−1} write Q_z(J) for the collision probability of two independent fair binary words on those powers of z. Set the excess to zero at primes where P has no root. For 0≤u≤ln 2,

    ∑_{X≤p≤2X} ∑_{x root of P mod p} max_J e^{u|J|} [Q_x(J)−Q_α(J)]
        ≤ [(d ln(2N)+Ns)/ln X] (1+e^u/2)^N.                           (1)

The inner sum counts distinct roots. The positions may be chosen after seeing both the prime and the root.

## Weighing a signed difference

A signed polynomial W with k nonzero coefficients occurs as the difference of two binary words on J with probability 2^(−|J|−k) if its support lies in J, and zero otherwise. Equalities at α persist at each root x. If W(α)≠0, multiplication by W on ℤ[T]/P has nonzero determinant Norm W(α). Its cokernel modulo p has dimension deg gcd(P mod p,W mod p), at least the number of common distinct roots. By Smith normal form each such dimension costs that many factors p in the determinant. Its log absolute value is at most d ln(2N)+Ns since |W(λ)|≤N max(1,|λ|)^(N−1) at every conjugate λ. Consequently the number of prime-root pairs at which W detects an extra equality is at most [d ln(2N)+Ns]/ln X. At each one, W's normalized weight is at most (e^u/4)^k since u≤ln 2 and |J|≥k. Summing over the binom(N,k)2^k signed polynomials of weight k proves (1). If d ln(2N)+Ns<ln X then every mask has exactly its native collision probability at every such reduction.

## An absolute binary rate from a measure gap

For every δ>0 there is γ=γ(δ)>0 such that s≥δ implies Q_α(J)≤exp(−γ|J|) for all masks. For completeness take an integral triangular basis of the relation lattice on J by eliminating the last nonzero coordinate, with positive pivots in successively increasing positions. Every Gram–Schmidt residual remains divisible over the reals by P and keeps its highest coefficient, the integral pivot. Jensen and Parseval therefore bound its coefficient norm below by M(P).

Stack r independent copies of the words. A single-site difference has mass p_r(h)=4^(−r) binom(2r,r+h)≤p_r(0) exp(−h²/(2σ²)), where σ²=(r+1/2)/2. Summing this Gaussian along the triangular basis bounds the stacked collision by [p_r(0) θ(σ exp(−δ))]^|J|, where θ(v)=∑_{h∈Z} exp(−h²/(2v²)). By Stirling and Poisson summation the bracket tends to exp(−δ). Fix r large enough that it is at most exp(−δ/2). All r individual collisions suffice for a stacked collision, so Q_α(J)^r is bounded by the latter probability. This proves the assertion with γ=δ/(2r). [Gaussian summation proof](the-full-mahler-measure-of-moving-intermediate-packets.md)

## Simultaneous growth at the original length

Take N=⌈log₂(2X)⌉ and fix 0<u<min(γ,ln 2). Except for at most

    [(d ln(2N)+Ns)/((1−exp(u−γ)) ln X)] (1+e^u/2)^N                   (2)

prime-root pairs in the interval, Q_x(J)≤exp(−u|J|) simultaneously for every mask. Indeed any violation on a nonempty J has normalized excess greater than 1−exp[(u−γ)|J|]≥1−exp(u−γ). Apply (1). Cauchy–Schwarz gives at least exp(u|J|) distinct sums on J. The actual word of length ⌈log₂ p⌉ is among the masks.

Here κ=log₂(1+e^u/2)<1. For d+s=X^{o(1)} the exception in (2) is at most X^{κ+o(1)}. This still holds for a prescribed library with a common δ when the sum of all its degrees and log measures is X^{o(1)}, by adding (2) over the library. No multiplicative order restriction is needed. In particular the [two-packet estimate](a-linear-relative-mahler-measure-error-for-reciprocal-packets.md) supplies δ when P itself is irreducible of that form, its seed has a nonreciprocal factor, and its spacing is a sufficiently large multiple of the seed degree.

Any prescribed exponent in the exceptional count is also possible at a correspondingly smaller positive growth rate. For a fixed integer b≥1 apply (1) at length n=⌈N/b⌉. Translation of a mask multiplies its sum by a nonzero scalar and preserves collision probability. Partition the original word into b intervals of length at most n. On one interval the mask has ≥|J|/b sites. Its collision probability is at most exp(−u|J|/b) away from the same exceptional set. Adding independent sites only decreases collision probability. Thus the whole mask obeys the latter bound while the exception in (2) is now X^{κ/b+o(1)} under the same library budget. Every fixed ε>0 therefore admits a common positive exponential rate on all masks outside at most X^ε prime-root pairs for large X. Under d ln(2n)+ns<ln X every prime obeys the corresponding window estimate.

For arbitrary prime-dependent multipliers, the requisite source or a controlled library with a common gap has yet to be found. The exceptional count is absolute and gives no lower bound for the number of primes admitting a root of a prescribed moving P.

## What holds for every high-order multiplier

Fix 0<ε<1 and take n=⌊ε ln X/(2 ln 10)⌋. For sufficiently large X, apart from at most X^ε rational primes in [X,2X], every nonzero multiplier x obeys one of two alternatives at length n. All binary words have distinct endpoints, or their partition into equal endpoints is exactly the partition at a root α of a unique monic irreducible factor P of a signed polynomial of degree <n. This is the exceptional-prime lifting argument. Distinct such factors have no common root outside the primes dividing their pairwise nonzero resultants. There are at most n 3^n factors, each of degree <n and log measure at most ln n. Each log resultant is O(n²), by the product over root differences bounded by twice the product of their moduli truncated below at one. Thus n^{O(1)}9^n primes suffice to remove all coincidences. At each remaining prime the common factor test is equivalent to native equality for every signed difference. Restricting to masks preserves this equality. [Published partition lemma, Section 2, Claims 1–2](https://arxiv.org/pdf/1810.13363#page=5)

Suppose ord_p(x)>2n². Every marked P is then noncyclotomic. Indeed P=Φ_m would give φ(m)<n, whereas φ(m)≥√(m/2) by prime factorization and ord_p(x) divides m. Also P is a unit polynomial since x≠0 and we can remove powers of T from the signed relation. There is a constant c_ε>0 such that for all these primes, all such x and every mask in the original N positions,

    −ln Q_x(J) ≥ c_ε |J| (ln ln(5N)/ln(2N))³.                         (3)

Indeed the native maximum atom on any mask of j positions is bounded by exp[−j I(s)] where v=√(1−exp(−2s)), I(s)=v arctanh(v)−s. The function is increasing, and I(s)/s→1 as s↓0. Dobrowolski gives s≥c (ln ln(5n)/ln(2n))³ for noncyclotomic P of degree <n, including bounded degrees after decreasing c. The injective alternative gives exponent ln 2. Partition N sites into ⌈N/n⌉ intervals and apply the estimate on the densest intersection with J, then use collision monotonicity. This proves (3). Cauchy–Schwarz gives the same lower bound for the log of the number of distinct sums. [Finite-mask maximum-atom proof](../../solved-conjectures/research/lehmer-mahler-measure/independent-alphabets-in-consecutive-binary-blocks.md) · [Dobrowolski](https://doi.org/10.4064/aa-34-4-391-401)

For any fixed δ>0 the same argument gives a constant rate on every mask if the marked polynomial has s≥δ. In particular the exceptional count is uniform over all multipliers whose marked polynomial itself satisfies the two-packet gap or a bounded-number-of-packets gap with the required spacing. Small measure of an arbitrary marked irreducible factor is the obstruction to replacing the decreasing factor in (3) by a constant with this argument.
