# When two square-root-sized frequency sets detect the same number field

Let q=ln p, m=⌊√q⌋, t=⌈q/8⌉. Retain z of multiplicative order above √p with at most exp(m/2) binary subset sums in its first m powers. Put B_z={h : ‖h z^i/p‖≤r_z, 0≤i<t}, using the least radius r_z for which |B_z|≥√p. Write P_z for a marked monic irreducible factor of one signed prefix return, α_z for its root, K_z=ℚ(α_z), d_z=[K_z:ℚ], and H_z=ln M(P_z)<ln 2. The map α_z↦z specifies a degree-one prime of K_z since |disc P_z|<p. Call two such fields compatible if a field isomorphism identifies their specified primes. Reduction under this isomorphism is the identity on the common residue field 𝔽_p. Write

    N(x,y) = max_{a≠0,c∈𝔽_p} |B_x ∩ (a B_y+c)|.

For compatible fields, at every sufficiently large prime, the untranslated sets already satisfy

    ln |B_x∩B_y| ≥ q/2−t max(H_x,H_y)−O(m ln(2m)).                         (1)

For incompatible fields, uniformly over all retained pairs, one has

    N(x,y) ≤ p^(1/3+o(1))                      at every large prime,
    N(x,y) ≤ p^(1/4) exp(O_A(m ln(2q)))        outside O_A(X/(ln X)^A)
                                              primes per X<p≤2X.           (2)

Here A>1 is fixed. The second exponent is attained up to a constant in the lower bound on a positive proportion of primes by a quadratic radical of the golden ratio. In particular any fixed exponent strictly between 1/3 and 1/2−(ln 2)/8 gives an all-prime test for compatibility, using only intersections in 𝔽_p. On a density-one prime set the lower endpoint improves to 1/4. These are cross-overlap bounds. The overlap of B_x with x^(−t)B_x is a same-field case.

## Transferring a multiplicative translate across an affine intersection

Put n=√p and C_z(v)=|B_z∩v B_z|. The [measured-radius estimates](the-overlap-of-a-square-root-sized-set-and-its-multiplicative-translate.md) give |B_z|=n+O(t), |B_z+B_z|≤n exp(O(m ln(2m))), and ln C_y(y^j)=ln n−jH_y+O(m ln(2m)) for 0≤j≤t. In K_x let M_x(v) be the minimum of d_x h(θ) over elements reducing to v at the specified prime, with h the absolute logarithmic Weil height. The [height formula for dilations](the-number-field-height-of-every-rich-dilation-of-a-measured-power-interval.md) gives ln C_x(v)=(ln n−M_x(v))₊+O(m ln(2m)).

Write A₀=B_x, D=a B_y, N=N(x,y), taking a,c attaining the maximum. The Ruzsa triangle inequality through S=A₀∩(D+c) gives |A₀−D|≤|A₀−S| |S−D|/|S|≤n² exp(O(m ln(2m)))/N. The same inequality through D∩vD bounds |D−vD|≤|D+D|²/C_y(v). Passing from A₀ to D, then to vD, then to vA₀, yields

    |A₀−vA₀| ≤ |A₀−D|² |D−vD| / |D|².

Some affine fibre A₀∩(vA₀+c′) has cardinality at least |A₀|²/|A₀−vA₀|. To pass to a fibre through zero, cover A₀ by exp(O(m ln(2m))) translates of B_(t,x)(r_x/2), where B_(t,x)(r) imposes the same t inequalities at radius r. Indeed take a maximal collection of disjoint translates of B_(t,x)(r_x/4) centered in A₀. They fit in B_(t,x)(5r_x/4), and the ratio of the two sizes has the stated bound by the uniform radius count. Maximality gives the covering. Select one cell for the points of the affine fibre and one for their preimages, losing at most the square of the covering number. Subtract one matched pair. All resulting differences lie in A₀∩vA₀. In combination, for 1≤j≤t,

    ln C_x(y^j) ≥ ln n − 2 ln(n/N) − jH_y − O(m ln(2m)).                  (3)

When the right side exceeds the error in the height formula this gives M_x(y^j)≤2 ln(n/N)+jH_y+O(m ln(2m)). These estimates are symmetric in x,y since affine maps are invertible.

## Recovering the field at every prime

Fix 0<η<1/6. If N≥p^(1/3+η), put δ=1/6−η. Choose a fixed b>0 with b<1/8 and 6δ+2b ln 2<1. For j≤J=⌊bq⌋ choose a minimizing lift θ_j of y^j in K_x. Equation (3) gives d_x h(θ_j)≤2δq+jH_y+O(m ln(2m)), since the overlap is above the error floor. Two distinct elements of K_x that are equal and nonzero modulo the specified prime have the sum of their degree-normalized heights at least q−d_x ln 2. This follows by applying the product formula to their difference. Thus θ_(j+1)=θ_j θ_1 for 1≤j<J: the sum of the three height bounds is at most 6δq+2J H_y+O(m ln(2m))<q−d_x ln 2. It follows from the height at J that d_x h(θ_1)=O_η(1).

Since P_y(θ_1) vanishes modulo the prime, it is zero in K_x. Otherwise its degree-normalized height is at least q, whereas evaluation bounds that height by d_x ln‖P_y‖₁ + d_y d_x h(θ_1). The elementary coefficient bound ‖P_y‖₁≤2^(d_y)exp(H_y) and d_x d_y≤m²≤q make this at most (ln 2)q+O_η(m)<q. Hence K_y embeds into K_x respecting the prime. The same argument in the other direction forces equality of degrees and gives compatibility. This proves the first bound in (2).

## A sieve for the one required shift

On X<p≤2X put Q=ln X and m₀=⌈√ln(2X)⌉. There are exp(O(m₀)) possible irreducible signed-prefix factors from words of width at most m₀. Fix an ordered pair P_x,P_y from this finite list with logarithmic measures less than ln 2, and a root for the first polynomial, allowing all its degree-one places. For w≤Q the number of θ∈K_x with d_x h(θ)≤w is at most exp(2w+O((m₀+1)ln(2Q))). [Counting elements of bounded height](the-number-field-height-of-every-rich-dilation-of-a-measured-power-interval.md#counting-the-rich-multipliers)

If P_y(θ)≠0, the number of prime characteristics in the dyad at which θ is integral at some place and P_y(θ) reduces to zero there is at most (d_x ln‖P_y‖₁+d_y w)/Q=O(m₀+1). Indeed their contributions to the numerator of the principal fractional ideal of P_y(θ) each cost at least Q, and their sum is bounded by d_x h(P_y(θ)). Choose w=Q/2−C_A(m₀+1)ln(2Q). Summing over all θ and all polynomial pairs deletes O_A(X/Q^A) primes for sufficiently large C_A. On the remaining primes, M_x(y)≤w implies an embedding of K_y into K_x respecting the prime. If N>p^(1/4) exp(C′_A(m₀+1)ln(2Q)), (3) at j=1 ensures M_x(y)≤w, and likewise for M_y(x). Thus the fields are compatible. This proves the second bound in (2).

## The lower bound and a sharp example

In compatible fields identify both roots with elements of K at the same place. On the trace character torus of ℤ[α_x,α_y] take the box with each embedding coordinate bounded in modulus by

    (1/(4d)) min(r_x min(1,|σα_x|^(−(t−1))), r_y min(1,|σα_y|^(−(t−1)))),

where d=d_x=d_y. Its differences respect both radii, and the first d traces on the α_x power basis prove injectivity. The trace-dual covolume of the order is at most one. By averaging a translate over the reduction characters and subtracting an occupant, the number of common frequencies is at least p times the box volume in Haar probability. This gives a lower bound of p(min(r_x,r_y)/(4d))^d exp(−t(H_x+H_y)). Substitution of d ln r_z=−q/2+tH_z+O(d ln(2d)) gives (1).

For the example let φ=(1+√5)/2 and γ=√φ. The polynomial of γ is T⁴−T²−1: φ cannot be a square in its real quadratic field, since its other conjugate is negative. Both polynomials have Mahler measure φ<exp(1/2). At sufficiently large primes split completely in the normal closure and outside a density-zero set, choose x=φ mod p and y=γ mod p at the same place. Both pass the support test by the fixed-source box count, and x has order above √p, hence so does y. These primes have positive density. [Fixed-source order bound](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

The additive lattice ℤ[γ] is ℤ[φ]⊕γℤ[φ]. In its product character torus impose the trace box at radius r_x on the first lane for t steps of φ. On the second lane impose the trace box at radius r_y for ⌊t/2⌋ steps of φ. Since r_x≤r_y eventually, these conditions include the even sites of the y-word and cover every odd site in its second lane. Averaging translates against the p simultaneous residue characters gives, writing H=ln φ,

    |B_x∩B_y| ≫ p r_x² exp(−tH) r_y² exp(−⌊t/2⌋H) ≫ p^(1/4).

Indeed 2 ln r_x=−q/2+tH+O(1) and 4 ln r_y=−q/2+tH+O(1). The degrees differ, so (2) applies as well. This proves optimality of its density-one exponent.

## Reading compatibility from low Laplacian modes

The same exponents apply to the sets of additive characters with the lowest normalized Laplacian eigenvalues in the two power Cayley graphs. At width t, for each z let v_z be the smallest eigenvalue threshold that includes √p modes, and call its sublevel set F_z. It lies between the boxes at radii √(v_z/(2π²)) and √(tv_z/8). By the [spectral quantile estimate](the-overlap-of-a-square-root-sized-set-and-its-multiplicative-translate.md#the-same-measurement-from-two-graph-spectra), both radii satisfy d_z ln r=−q/2+tH_z+O(d_z ln(2q)). Thus (1) for the F sets holds with error O(m ln(2q)) using the inner boxes. For (2) apply the proof to the outer boxes: interval sizes, additive doubling and radius covers change only by exp(O(m ln(2q))). Alternatively, an affine fibre in the two outer boxes can be restricted to translates of the two original radius-half boxes, then differenced, losing this factor. The golden radical lower bound for the eigenmode sets is p^(1/4−o(1)). Fourier labels identify the characters in the two graphs.

## Size of one compatible family and the diagonal obstruction

Fix a retained x. There are O((ln(3d_x))^5) retained y compatible with x. In a compatible field K of degree d both roots are units with d h<ln 2. For sufficiently large d every such nontorsion unit is multiplicatively dependent with α_x. In fact the height-product lower bound for two independent elements in K is at least 1/[C d (ln(3d))^C] for an absolute C, whereas the two heights here have product ≤(ln 2/d)². Thus all the candidate units belong, modulo torsion, to the one primitive line in the unit lattice containing α_x. Bounded degrees can be absorbed in an absolute constant by Northcott's theorem. [Amoroso and Viada, Corollary 1.6](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf)

Let η generate that line modulo roots of unity and w be the number of roots of unity in K. With D=[ℚ(μ_w,η):ℚ(μ_w)]≤d/φ(w), the relative height inequality gives D h(η)≫(ln(2D))^(−4). Hence d h(η)≫φ(w)/(ln(2d))⁴. Each candidate is ζ η^k, with k≠0 and |k|<(ln 2)/(d h(η)). The total is O((w/φ(w))(ln(2d))⁴)=O((ln(3d))⁵), since φ(w)≤d, w≤2d², and w/φ(w)≪ln(2w). Reducing at the fixed place cannot increase the count. [Amoroso and Delsinne, Theorem 1.3](https://www.esi.ac.at/preprints/esi1848.pdf#page=4)

Under failure of Lehmer, a single exact multiplicative order can nevertheless support c m different, pairwise incompatible fields at which the desired diagonal saving fails. More precisely, fix 0<δ<1/2 and 0<η₀<1. On a positive lower proportion of primes in each sufficiently large dyadic interval, there are at least c m retained y at one order above max(√p,p^(1−η₀)) such that

    |B_y∩y^(−t)B_y| > p^(1/2−δ) for every selected y,
    max_{a≠0,c}|B_y∩(aB_z+c)| ≤ p^(1/4) exp(O(m ln(2q))) for y≠z.

Use the finite-list high-order reduction under failure with source units α of logarithmic measure H<min(1/4,4δ). If α reduces to z of the indicated order Q₀, choose y_b=z^(b⁻¹ mod Q₀) for 1≤b≤a m coprime to Q₀, with a a sufficiently small positive constant. The [same-order construction](how-many-generators-of-one-order-can-violate-the-punctured-spectral-bound.md#many-generators-at-one-exact-order) supplies the prefix filter, a signed return W(T^b) of degree below m, and the positive lower proportion with c m allowable b. Impose also gcd(b,2g)=1, where g is the divisibility of α in the free group of units of its source field modulo torsion. This costs only a fixed factor in the same sieve: include the prime divisors of the finitely many 2g in its finite exclusion list. For β^b=α put e=[ℚ(α,β):ℚ(α)]. Taking the relative norm of β gives a unit whose bth power is α^e. In the free unit lattice this implies b divides eg. Hence e=b, since (b,g)=1 and e≤b. Therefore P_α(T^b) is irreducible of degree b deg(P_α), vanishes at y_b modulo p, divides W(T^b), and has logarithmic Mahler measure exactly H. The degrees are distinct for distinct b. The diagonal overlap formula gives the strict lower bound, while (2) on the common density-one set gives the cross upper bound.

Consequently it suffices, for some δ>0, to exclude a family of size proportional to m at a single eligible order in which every diagonal overlap exceeds p^(1/2−δ) and distinct members have the indicated small cross-overlaps. The bound (2) proves the separation within such a hypothetical family. Bounding the size of the family with both properties is open.
