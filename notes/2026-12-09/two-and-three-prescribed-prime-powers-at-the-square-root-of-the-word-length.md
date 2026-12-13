# Two and three prescribed prime powers at the square root of the word length

Let n=⌈log₂p⌉, let u<v<w be the first three primes strictly above √n, and let Sₙ(x) be the binary subset sums of 1,x,…,xⁿ⁻¹ modulo p. Call x slow at cutoff δ if |Sₙ(x)|≤p^δ. Fix 0<δ<1/2.

* On a density-one set of primes p, for every g of order greater than √p/ln p at least one of gᵘ,gᵛ,gʷ has more than p^δ sums.
* If a nontorsion unit β has |Sⱼ(β)|<2^{δj} at one finite width j, on a positive lower proportion of primes in every sufficiently large dyad there is a g of order above √p/ln p for which both gᵘ and gᵛ are slow. One may prescribe any of the three pairs. The degree-ten Lehmer unit supplies this example unconditionally at δ=1/4.
* Consequently Lehmer is equivalent to the existence of a fixed 0<δ<1/3 such that on density-one primes, for every such g, at least one of the first two prescribed powers has more than p^δ sums.

The three-power assertion uses no assumption on Lehmer. The pair assertion needed to prove the conjecture remains open. [Explicit source at δ=1/4](the-multiplication-table-constant-for-slow-powers.md)

## A common unit and the exact degrees of its radicals

More generally let r₁,…,rₖ be distinct primes above C ln⁴(3n) and below a prescribed p^{o(1)} bound. Assume the order of each g to the power rᵢ is at least (log₂p)². On density-one primes every slow member has a nontorsion algebraic unit label αᵢ at a common reduction place, of degree <n and logarithmic Mahler measure H(αᵢ)≤(ln n)/2. For two selected indices one has αᵢ raised to rⱼ equal to αⱼ raised to rᵢ. These facts follow from frequent signed factors and the dyadic norm exclusion in the [multiplication-table proof](the-multiplication-table-constant-for-slow-powers.md#how-often-can-one-integer-occur-in-the-multiplication-table).

Suppose all members are slow. Write P for the product of the rᵢ and bᵢ=P/rᵢ. The pair equalities give a single γ=αᵢ to the power bᵢ, reducing to g to the power P. Let dᵢ=[ℚ(αᵢ):ℚ(γ)]≤bᵢ. The norm νᵢ of αᵢ down to ℚ(γ) satisfies

    νᵢ raised to bᵢ = γ raised to dᵢ = αⱼ raised to bⱼ dᵢ.

In the free unit group of ℚ(αⱼ) modulo torsion, write the class of αⱼ as tⱼ times a primitive class. Ordinary Dobrowolski gives tⱼ≪ln⁴(3n). Indeed a representative of the primitive class has degree <n and logarithmic Mahler measure at most H(αⱼ)/tⱼ, whereas its measure is bounded below in logarithms by c/ln³(3n). In the displayed equation, rⱼ divides bᵢ when i≠j. Taking the coordinate of the primitive class gives rⱼ dividing bⱼ dᵢ tⱼ. Since rⱼ divides neither bⱼ nor tⱼ, it divides dᵢ. This holds for every j≠i. Hence

    dᵢ = bᵢ,      deg(αᵢ) = bᵢ deg(γ) < n,      H(αᵢ) = H(γ).

The last equality follows from the power rule for absolute height. For three indices above √n each bᵢ exceeds n, proving the three-power assertion. The chosen g makes every index eligible because these three primes are (1+o(1))√n.

## What distinguishes two indices

For δ<1/3 also impose exact partition transfer at every selected label on the initial good-prime set. For b≥1, z in the prime field, and n=mb+h with 0≤h<b put

    L_b(z) = |S_m(z)|^(b−h) |S_{m+1}(z)|^h.

When all the indices are slow, at each i one has |Sₙ(g to the power rᵢ)|=L_{bᵢ}(g to the power P). Indeed the native degree equality makes 1,αᵢ,…,αᵢ to the power bᵢ−1 a basis over ℚ(γ). Every one of the bᵢ classes of sites modulo bᵢ contributes an independent sum in γ, and exact native partition transfer preserves all choices. Equivalently, modular interlacing gives an upper bound by L_{bᵢ}, which in turn is bounded by the native product. The native product equals the modular support by the transfer, so both inequalities are equalities. Conversely L_{bᵢ}≤p^δ for every i implies all are slow just by modular interlacing. Thus one may test both factors for u,v directly at the single residue z=g to the power uv, using two neighboring word lengths for each, of order √n. [Exact partition transfer at the full width](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#exact-partitions-and-a-disjoint-union-of-reduced-root-sets)

For the lower bound take a fixed unit β whose logarithmic support rate per digit is strictly below δ ln 2. On a positive proportion of split primes it has a reduction z of order q>√p/ln p. Across each dyad n takes at most two values, so Brun–Titchmarsh excludes the primes for which u or v divides p−1 at a cost O(1/u+1/v) in relative density. Then P=uv is invertible modulo q. Put g=z to the power P⁻¹ modulo q. Both gᵘ and gᵛ have order q. The corresponding v- and u-class interlacings have class lengths tending to infinity, so their binary supports have logs at most hn<δ ln p for some fixed h<δ ln 2. Any finite witness in the opening statement gives this rate by concatenation. Under failure of Lehmer, fixed units of arbitrarily small logarithmic Mahler measure supply such witnesses at every δ by the archimedean support estimate. Under Lehmer the native measure cap excludes all eligible slow residues for sufficiently small δ. This proves the equivalence.

## Isolating the two slow prime powers

For the g supplied by a fixed source β, throughout any prescribed subpower range 1≤t≤V=p^{o(1)}, every t coprime to uv has

    |Sₙ(gᵗ)| ≥ p^{1−o(1)}

simultaneously outside a density-zero set of primes. In particular the generator itself has this bound, as does the third prescribed power. When V includes the three prescribed primes, precisely u and v among the prime indices ≤V are slow.

To prove this, for large n the primes u,v exceed the fixed divisibility tβ of β in the units of ℚ(β) modulo torsion. For any root θ of Tᴾ−βᵗ with gcd(t,P)=1, take the norm from ℚ(β,θ) to ℚ(β). It gives P dividing [ℚ(β,θ):ℚ(β)]t tβ, so the extension degree is P and deg(θ)≥P>n. The same holds for roots with any conjugate of β in this binomial. Form the product F of the binomials Tᴾ−σ(β)ᵗ over all conjugates. Its degree is O_β(n) and its logarithmic Mahler measure is tH(β). Every nonzero difference W of two binary n-site words has nonzero resultant with F, of log absolute value ≤deg(F) ln n+n tH(β). Thus each W can produce an extra collision at a reduced root of F in at most O_β(ln n+t) dyadic prime characteristics.

Average over differences of independent uniform binary words, counting zero contributions from W=0. Sum over t up to the dyadic maximum V and the possible n. The sum over primes of the maximum extra collision probability over these t and their reduced roots is O_β(V²+V ln n). Markov's inequality gives, except at O_β(X/(ln X)²) dyadic primes, a collision probability at every tested root bounded by

    2^(−n) + O_β((ln X)²(V²+V ln n)/X) = p^(−1+o(1)).

Since gᵗ is one of the reduced roots and the reciprocal collision probability bounds support size from below, the claim follows. This last bound uses the fixed source in the lower construction.

## An explicit example with exactly three slow exponents

For the classical Lehmer unit τ, let u,v and P=uv be as above. On a positive lower proportion of primes in every sufficiently large dyad, the same g of order greater than √p/ln p satisfies the following uniformly for all integers 1≤t≤V in any prescribed range V=p^{o(1)}:

    logₚ |Sₙ(gᵗ)| = j log₂ τ + o(1)     if t is ju, jv or jP for 1≤j≤4,
    logₚ |Sₙ(gᵗ)| = 1 + o(1)            at all remaining t.

At cutoff δ=1/4, the only slow exponents throughout that range are precisely its members of {u,v,uv}. In particular there are exactly three if V≥uv.

Put h=gcd(t,P), a=t/h, b=P/h. Then gcd(a,b)=1 and (gᵗ)ᵇ=zᵃ. For a root θ of Tᵇ−τᵃ the norm argument above, with (b,tτ)=1 for large n, gives degree b after adjoining θ to ℚ(τ). Consequently θ also has degree b over ℚ(τᵃ), by extension of scalars and the binomial upper bound. The same holds for conjugates. The native binary support factors into b independent residue classes with base τᵃ.

For h=1 one has b=P>n and the native word is injective. For a≥5 the real embedding τᵃ>2 makes the binary sums at that base injective at every length, by domination of the lower powers by the last differing digit. Independence of the b classes then gives full native support. The preceding random-word resultant proof applies to these t by using the binomials Tᵇ−σ(τ)ᵃ. Their product has degree O(P) and logarithmic Mahler measure a ln τ. Every native word in this case is injective at every root, so the resultants are nonzero. This gives the second line uniformly.

The remaining t are ju, jv, jP with 1≤j≤4. These families are disjoint for large n. Their b are v,u,1 respectively. For s=τʲ one has 1<s<2. At width k the native support has logarithmic size k ln s+Oⱼ(ln(2k)). The upper bound is the archimedean box bound, since τʲ has total logarithmic measure j ln τ. Indeed the unique exterior conjugate of τ implies ℚ(τʲ)=ℚ(τ). For the lower bound the interval [0,1/(s−1)] is covered by its images under x↦x/s and x↦(x+1)/s. Iterating k times yields a cover by |Sₖ(s)| intervals scaled by s^(−k), hence |Sₖ(s)|≥sᵏ. Since n/b tends to infinity, multiplying over the b classes shows that the native support size Hₙ satisfies ln Hₙ=n j ln τ+o(n).

For these exceptional families choose one binary word representing each distinct native value at θ, and draw two representatives independently and uniformly. Distinct representatives have nonzero resultant with the minimal polynomial of θ, which is the product of the binomials Tᵇ−σ(τ)ʲ just considered. Its irreducibility follows from the relative degree b and ℚ(τʲ)=ℚ(τ). The log resultant bound is O(b ln n+n j), costing O(ln n+1) dyadic prime characteristics per pair. Averaging over the representatives and over the bounded number of families and widths, and applying Markov, shows that on density-one primes the modular collision probability of this distribution at any of the relevant roots is at most 1/Hₙ+p^(−1+o(1)). Its reciprocal bounds the modular support from below and Hₙ is an upper bound. This proves the first line. Since log₂ τ<1/4<2 log₂ τ, the three stated indices are exactly the slow ones for large primes in the constructed set.

## Moving the two test primes nearer to n

Let F(n)→∞ be any prescribed function with F(n)≤√n, and use instead the first two primes above n/F(n). The same two-power criterion remains equivalent to Lehmer. In the lower construction the interlaced classes still have lengths asymptotic to F(n), eventually exceeding any fixed source's finite threshold. In the common-unit argument the degree of γ is now strictly less than F(n), since its product with either of the two primes is below n.

In this formulation one can get a quantitative lower bound with the entire loss depending on F(n) rather than n. There is an absolute c>0 such that on density-one primes, for every g of order above √p/ln p and these two indices u,v,

    max(|Sₙ(gᵘ)|, |Sₙ(gᵛ)|) ≥ p^{c/ln³(3F(n))}.

To see this, fix a sufficiently small support cutoff δ₀<1/3 in advance. If either mark exceeds it the assertion follows upon decreasing c. Otherwise impose exact partition transfer at this fixed cutoff and use the degree identity. The finite binary support estimate gives ln |Sₙ(αᵢ)|/n ≥ c₁ H(αᵢ) for the small-measure labels. In detail the monotone atom estimate gives the lower bound I(H) at every length, where I(H)/H→1 as H→0, and the initial fixed cutoff bounds H. Since H(αᵢ)=H(γ), ordinary Dobrowolski at degree <F(n) gives H(γ)≫ln⁻³(3F(n)), as claimed. [Finite binary support and measure, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#bounding-the-degree-and-counting-its-polynomials)

For fixed F>1 the lower bound is a positive power of p. To infer Lehmer from the converse construction, F must tend to infinity so that arbitrarily large finite witness lengths are eventually tested. The bound still tends to zero in its exponent for every such F.
