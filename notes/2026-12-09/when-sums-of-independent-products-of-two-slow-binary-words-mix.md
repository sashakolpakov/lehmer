# When sums of independent products of two slow binary words mix

Fix 0<δ<1/2. Let n=⌈log₂p⌉, let u<v be the first two primes above √n, and consider g of order greater than √p/ln p in the prime field. Suppose A=Sₙ(x), B=Sₙ(y), with x=gᵘ and y=gᵛ, both have size at most p^δ. All statements below hold on one density-one set of primes, simultaneously for these g. Write Q=ln p. There are two choices of input law.

* Let X and Y each be the difference of two independent fair n-site binary words at x and at y, respectively. Write a=−ln Pr(X=0), b=−ln Pr(Y=0). These are exactly the fair collision entropies of the two original words.
* Alternatively sample X uniformly from A and Y uniformly from B. Then a=ln|A| and b=ln|B|.

Write m=min(a,b), take all samples independently, and put Zᵣ=Σᵢ₌₁ʳ XᵢYᵢ. Its prime-field collision entropy obeys, uniformly for all integers r≥1,

    min(Q,2rm) − O(√n ln³(3n)) ≤ −ln Pr(Zᵣ=Zᵣ′) ≤ min(Q,2rm).       (1)

The upper bound comes from zero on the smaller side of every product. At r₀=1+⌈Q/(2m)⌉ the prime-field collision probability is at most exp(C√n)/p. An additional actual fair word turns this estimate into pointwise mixing. Let D be an independent fair word at x of length kv, where k is a sufficiently large absolute integer. Take four independent Zᵣ₀ with the selected law and define

    T = Z₁ + Z₂ + D(Z₃ + Z₄),      Zᵢ of law Zᵣ₀.
    max_z |p Pr(T=z)−1| ≤ exp(−c√n).                                  (2)

For all but exp(−c√n) of the probability of D, the same bound holds conditionally on D, after decreasing c. One may exchange x,v for y,u. All four sums in (2) use independent copies of the genuine n-site endpoint inputs. Products and the final dilation are prime-field operations on those inputs. In particular (2) gives an exact cover of the field with the displayed number of products for each good fixed value of D. The conclusion is conditional on simultaneous slowness of the two multipliers and gives no positive absolute rate for either input by itself.

## Independent coordinates in the product

Use the [common unit, exact binary partitions, and short catalogue](additive-sums-at-every-pair-of-slow-prescribed-powers.md#the-catalogue-for-the-pair). At a common reduction there are α=θᵘ, β=θᵛ, with θ reducing to g, γ=θᵘᵛ nontorsion, K=ℚ(γ), and [K(θ):K]=uv. Here the notation θᵘᵛ means θ raised to uv. The uv elements αⁱβʲ (0≤i<v, 0≤j<u) form a K-basis, since their exponents are distinct modulo uv. Thus the product of one native X and one native Y has coordinate matrix equal to the outer product of their coordinate vectors in the α and β power bases.

Native X has v independent coordinates, the two possible lane lengths being ⌊n/v⌋ and ⌈n/v⌉, and similarly Y has u. In the uniform-support case this follows from the Cartesian product of lane alphabets, with the full binary partition preserved under reduction. In the signed fair case it is independence of the bits. Each coordinate has maximal mass at zero. For signed fair words this is Cauchy–Schwarz applied to the difference of two identically distributed endpoints. If the negative logs of the coordinate peaks are aᵢ and bⱼ then Σ aᵢ=a and Σ bⱼ=b. In the signed case this last equality requires just the original binary partition, because zero difference is precisely equality of binary endpoints. With A*=max aᵢ and B*=max bⱼ, one has

    A* ≤ a/v+ln 2,             B* ≤ b/u+ln 2.

One further site increases an alphabet by a factor at most two. For signed words its new zero-difference probability is at least half the old one by the zero digit, and at most the old one by convolution.

Consider the coordinate matrix of the difference of two independent native Zᵣ. It is Xmat Ymatᵀ, with 2r independent X columns and 2r independently sampled Y columns, the latter signed on the second group of r. If Xmat has rank l over K, choose l independent columns. Holding those fixed, membership of any other column in their span costs at most exp(−a+l A*). Indeed some l coordinates determine a vector in that span. After conditioning on these coordinates the remaining independent ones must take prescribed values. Conditional on Xmat, the vanishing of the product matrix requires every Y row to belong to the kernel of Xmat. Any l independent columns give l pivot positions of that row; the sign of the input does not change its maximum atom. Multiplying the resulting peak bounds over the u rows costs exp(−lb). The same reasoning with the two factors exchanged yields

    Uᵣ,native ≤ 4ʳ exp(−2rm+r² min(A*,B*)).                           (3)

Indeed for a given basis choice the exponent is at most −(2r−l)a−lb+l(2r−l)A*, and there are binom(2r,l) choices. The true upper bound (3) follows by summing over ranks, including zero. Conversely Uᵣ≥exp(−2rm) even after reduction, since all the 2r inputs on the smaller side can equal zero.

## Reduction and the number of products

At both input multipliers we have m≫n/ln³(3n). In fact for the signed fair law each lane at γ has entropy at least c times its length divided by ln³(3n): deg γ≤n and ordinary Dobrowolski gives ln M(γ)≫ln⁻³(3n), while the original maximum-atom inequality gives at least a constant times min(1,ln M(γ)) per site. For the uniform-support law log size dominates the collision entropy. These bounds apply separately to both inputs. [Native entropy inequality and two-lane transfer](when-two-prime-powers-can-both-have-large-scattering-intensity.md#a-lower-bound-for-the-collision-entropy-at-finite-width)

For r≤r₀=O(ln³(3n)), the last two costs in (3) are O(√n ln³(3n)): on the smaller side min(A*,B*)≤m/√n+ln 2, and r=O(Q/m). Since m≫n/ln³(3n), this error is o(m). At r₀ the native probability is therefore at most exp(−Q) for large n.

For both input laws, uniformly in r≤n, the excess prime-field collision probability over the native one is at most exp(C√n)/p after a further density-zero deletion. Here are the size details in the [uniform norm argument](additive-sums-at-every-pair-of-slow-prescribed-powers.md#the-catalogue-for-the-pair). Over a dyad there are at most two widths and exp(O(√n)) labels θ. Each difference of two sampled sums is represented by a polynomial in θ of degree O(n(u+v)) and coefficient ℓ¹ norm at most 2rn². Representatives of signed words are their actual signed digits; for uniform endpoints use one binary representative of each native value. For a native nonzero difference its absolute norm has log polynomially bounded in n, since deg θ=O(n^{3/2}) and ln M(θ)=O(ln n). Hence only polynomially many dyadic prime characteristics can create a collision at any reduction of this difference. Average with the native sampling law and sum over labels, r and the two laws. Across a dyad (P,2P] the total of the maximum extra probability is at most exp(C₀√n). Markov at threshold exp(C√n)/P with C>C₀+2 discards o(P/ln P) primes. The initial exact partition ensures that the two reduced output laws here really have the prescribed sampling on A and B. Summing the native and extra bounds proves (1) through r₀ and the stated stronger bound there. Convolution with another independent product only decreases collision probability, giving the rest of (1).

## A damping multiplier in the first kv sites

Let ν denote the prime-field law of Zᵣ₀ and use the unnormalized characteristic function, so ν̂(0)=1 and Σₜ|ν̂(t)|²=p Pr(Zᵣ₀=Zᵣ₀′)≤exp(C₁√n). The new fair multiplier D has maximal atom at most exp(−K₀√n) for any fixed K₀, on taking k sufficiently large depending on K₀. Indeed its native first kv sites are exactly v independent k-site fair lanes. In any lane with k nonzero powers of γ the collision probability is at most cₖ=4⁻ᵏ binom(2k,k): write the signed return as an integral of a product of k squared cosines over the character torus and apply Hölder with k equal exponents. Each individual nonzero coordinate maps Haar measure to the uniform circle. The maximum atom is at most √cₖ, so the full product has maximal mass ≤cₖ^(v/2), with cₖ→0. For large n the genuine kv-site prefix is contained in the original n sites, and its native partition is exact by padding with zeros. This proves the claimed finite-field peak bound.

For each t≠0 multiplication by t permutes all possible values of D in the field. Consequently

    E_D Σ_{t≠0} |ν̂(t)|² |ν̂(Dt)|²
          ≤ (max_z Pr(D=z)) (Σₜ |ν̂(t)|²)² ≤ exp(−2c√n)

once K₀>2C₁+1. Fourier inversion conditional on D bounds the pointwise relative error in (2) by the quantity inside the expectation, since the four independent copies have transform ν̂(t)²ν̂(Dt)². Taking expectation or Markov proves the two assertions of (2), including possible D=0 in the averaged law.

For comparison, [products at one fixed native source](../../solved-conjectures/research/lehmer-mahler-measure/multiplicative-products-of-binary-power-sums.md) concern products of a fixed number of support points. Here the collision law uses sums of products at two distinct prescribed prime powers, allows r to grow, and counts the cost of a shared binary multiplier for pointwise mixing.

## One fair tape at each multiplier

A different blocking uses just one independent ordinary fair n-site word at each input. Set t=⌊n/v⌋. In the x-word let Aᵢ be the actual contribution of the sites iv,…,iv+v−1; in the y-word let Bᵢ be the contribution of iu,…,iu+u−1. Write Jₛ=Σ_{i<s} AᵢBᵢ for 1≤s≤t, and let U,V be the two full original endpoints, including every unused digit. Then on the same type of simultaneous density-one set of primes,

    −ln Pr(Jₛ=Jₛ′) ≥ min(Q,(ln 2) min_l [(v−l)(2s−l)+ul])−C√n,
    −ln Pr(Jₜ=Jₜ′) ≥ Q−C√n,                                            (4)

where the minimum ranges over integers 0≤l≤min(2s,v). For s/√n→z∈[0,1] the first line gives at least (2z−z²−o(1))Q. In particular

    H(Jₜ | U,V) ≥ Q−ln|A|−ln|B|−C√n.
    Pr(Jₜ belongs to an L-element list chosen from U,V)
        ≤ √(L |A| |B| exp(C√n)/p).                                     (5)

Here H is Shannon entropy with natural logarithms. Thus simultaneously slow endpoints leave at least (1−2δ)Q−C√n of conditional Shannon entropy in a statistic made from their own disjoint blocks. The statistic uses the digits of the two original tapes; observing their endpoint values alone need not reveal the block contributions.

Indeed every native Aᵢ is γⁱ times an independent uniform Boolean vector of dimension v in the α power basis, and Bᵢ is γⁱ times such a vector of dimension u in the β basis. The two factors γⁱ are the genuine shifts of the blocks in their respective physical tapes. The comparison of two Jₛ therefore tests the vanishing of Xmat diag(cᵢ) Ymatᵀ in K, with 2s independent Boolean columns on each side and nonzero diagonal entries ±γ²ⁱ (meaning ±γ raised to 2i). For each choice of l basis columns in Xmat, all other columns lie in their span with probability at most 2^{−(v−l)(2s−l)}. Given Xmat of rank l, each of the u Boolean rows of Ymat must satisfy l independent equations, of joint probability at most 2^{−l}. The diagonal coefficients are invertible, including when s exceeds the degree of γ. Summing over basis choices costs at most 2^{2s}. The same norm test as before adds at most exp(C√n)/p simultaneously for all s≤t. Each difference is represented using degrees at most n(u+v), ℓ¹ norm at most 2sn², and the same short catalogue. This proves the first estimate. The minimizing quadratic, after division by n, tends to 2z−z² since u/√n,v/√n→1.

For s=t, set d₀=√n and Δ=v−d₀>0. Substituting l=v−j gives the quadratic uv+(2t−v−u)j+j², bounded below by uv−(u+v−2t)₊²/4. We have uv−n≥d₀Δ. Also t≥d₀−Δ−1, u≤v, so u+v−2t≤4Δ+2. The first two primes above d₀ are both asymptotic to d₀, and their gap is at least two for large n, giving 2≤Δ=o(d₀). Thus (4Δ+2)²=o(d₀Δ), uniformly as n→∞. The quadratic is at least n for large n, which gives the second line of (4). Shannon entropy dominates collision entropy, and conditioning on (U,V) costs at most ln(|A||B|). Finally list success involves at most L|A||B| triples of values of (U,V,Jₜ); the sum of squares of their joint masses is at most the unconditional collision probability of Jₜ. Cauchy–Schwarz gives (5).

## Chronological sums, signed area, and block rank

More generally fix, before the prime reduction, a family of exp(o(n)) integer t-by-t matrices C, allowed to depend on n and with log(2+max|cᵢⱼ|)=exp(o(n)). One may take a single matrix. Let h be its rational rank and put J(C)=Σ cᵢⱼ AᵢBⱼ on the two disjoint original block partitions above. Uniformly on density-one primes, if h/√n→z, then

    −ln Pr(J(C)=J(C)′) ≥ (2z−z²−o(1)) ln p.                           (6)

In particular a fixed routing with rank at least (1−√(1−2δ)+ε)√n has exponentially small success probability for any single predictor from the two full slow endpoints, for every fixed ε>0 in the nonempty range. Apply the list bound proof in (5). This tests the field value of the specified bilinear expression.

Indeed the two-copy collision matrix is Xmat M Ymatᵀ, where M=diag(DCD,−DCD) and D=diag(γⁱ) on i<t. It has rank R=2h in the native field. Each of the v independent rows of Xmat is Boolean of length 2t. Its image under M has probability at most 2^{-j} in any linear subspace of codimension j inside the row image of M. The inverse image has that same codimension, so j pivots are prescribed by the other bits. If the images of the v rows span dimension l≤min(v,R), choose l of them as basis. Every remaining row has probability at most 2^{−(R−l)} to join that span. Independently all u rows of Ymat must solve l independent equations. Thus the native collision probability is at most

    Σ_l binom(v,l) 2^{−(v−l)(2h−l)−ul}.

The previous quadratic computation gives (6). The extra norm tests from the family of matrices cost exp(o(n)) in total per dyad, since the degree remains O(n(u+v)) and the coefficient log-norm is exp(o(n)). For a bounded number of matrices with coefficients of polynomial size the earlier exp(C√n)/p transfer bound is retained.

For concrete examples let J₊=Σ_{i≤j}AᵢBⱼ and J₋=Σ_{i>j}AᵢBⱼ. Both have collision at most exp(C√n)/p since their rational ranks are t and t−1. Replacing t by t−1 in the completed-square estimate loses only a constant inside 4Δ+2. But J₊+J₋ is the product of the two partial endpoints, supported on at most |A||B| values. Hence their mutual information is at least Q−ln|A|−ln|B|−C√n, using H(J₊|J₋)≤H(J₊+J₋). The usual signed area Σ_{i<j}(AᵢBⱼ−AⱼBᵢ) also has collision at most exp(C√n)/p. Its coefficient matrix has ones above and minus ones below the diagonal, so subtracting consecutive rows forces any kernel vector to alternate. The first row then leaves a zero-dimensional kernel for even t and a one-dimensional kernel for odd t. This is a seed-free nonlinear observable at the original two-word width.
