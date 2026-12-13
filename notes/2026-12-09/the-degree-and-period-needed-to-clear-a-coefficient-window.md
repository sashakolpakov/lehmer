# The degree and period needed to clear a coefficient window

Let P,A∈ℤ[T] have constant term one. Divide out their common factors and normalize their constants again. Write

    A(T)/P(T) = ∏_{i=1}^t (1−z_i T)^{e_i},

where the nonzero z_i are distinct, each e_i is a nonzero integer, and R=max_i |z_i|. To leave the initial block A and clear the following coefficients through site L≥deg A, a multiplier C must satisfy PC≡A modulo T^{L+1}. We allow a product of cyclotomic polynomials normalized to constant term one. Let B(L) be the least possible degree, B_sf(L) the least degree among the squarefree products, and M(L) the smallest positive integer M for which a product dividing T^M−1 up to sign works.

For fixed P,A with R>1, as L→∞,

    B(L) ≍_{P,A} R^L,                     ln B_sf(L)/L → 2 ln R,
    ln M(L)/(L ln L) → (ln R)/(ln 2).                                (1)

The last two optimizations are separate. Somu proved that arbitrary finite coefficient lists occur among divisors of T^M−1; here the specified lists come from one rational power series, and one can quantify both costs. A fixed irreducible reciprocal nontorsion unit polynomial has R>1 whenever it does not divide the fixed A. For example A=1 gives a genuinely crossed initial gap of any prescribed absolute length. Its length is logarithmic in the minimum degree, and the other coefficients need not form narrow packets. [Somu, *On the coefficients of divisors of xⁿ−1*, Theorem 2.4](https://arxiv.org/pdf/1511.03226#page=4)

## What the power sums force

Put t_j=Σ_i e_i z_i^j and T_L=max_{1≤j≤L}|t_j|. The logarithmic derivative of the prefix fixes the reciprocal-root power sums of C to be t_j for every j≤L. In particular T_L≤deg C. For L≥t the t consecutive sums ending at t_L are the Vandermonde matrix (z_i^k)_{0≤k<t,1≤i≤t} applied to the vector (e_i z_i^{L−t+1})_i. Its fixed inverse and the trivial upper bound give

    c(P,A)R^L ≤ T_L ≤ (Σ_i |e_i|)R^L.                                  (2)

For a product of K distinct cyclotomic polynomials, the sum at j is a sum of K Ramanujan sums c_n(j). Each satisfies |c_n(j)|≤gcd(n,j)≤L: indeed c_n(j)=μ(n/g)φ(n)/φ(n/g) for g=gcd(n,j), and the totient ratio is at most g, prime by prime. Therefore K≥T_L/L. For every 0<η<1, φ(n)≥c_η n^{1−η}; this follows from the totient product by using 1−1/p≥p^{−η} away from a fixed finite set. The K distinct indices in increasing order are at least 1,…,K, so their total degree is at least c′_η K^{2−η}. This establishes the lower squarefree exponent in (1) on sending η to zero.

If C divides T^M−1, the divisor count τ(M) is also at least K. For completeness, write Y=ln M. Primes at most Y^{1−η} contribute O(Y^{1−η} ln(2+Y))=o(Y/ln Y) to ln τ(M). For larger primes, a factor p^a contributes ln(a+1)≤a ln 2≤a ln p·ln 2/[(1−η)ln Y]. Thus ln τ(M)≤(ln 2+o(1))Y/ln Y as M→∞. By (2), ln τ(M)≥L ln R−O_{P,A}(ln L), which implies ln M≥[(ln R)/(ln 2)−o(1)]L ln L. This gives the period lower bound.

## Realizing the prefix

There are unique integers a_n with

    A/P ≡ ∏_{n=1}^L (1−T^n)^{a_n}  mod T^{L+1},
    n a_n = Σ_{j|n} μ(n/j)t_j.                                         (3)

At step n the lower coefficients have already been matched, and the integer exponent a_n adjusts coefficient n by −a_n. This proves existence and integrality. Taking the logarithmic derivative and applying Möbius inversion proves the formula. The contribution of proper divisors of n is at most (Σ_i|e_i|) n R^{n/2}, so |a_n|≤C(P,A)R^n/n when R>1. For a_n<0, replace each inverse factor by (1−T^{n(⌊L/n⌋+1)})/(1−T^n), of degree at most L. It is a cyclotomic product and its prefix agrees with the inverse. A positive factor costs n≤L. Since Σ_{n≤L}R^n/n=O_R(R^L/L), the resulting degree is O_{P,A}(R^L), proving the first upper bound.

Write ψ_m=Φ_m/Φ_m(0), including ψ₁=1−T. Factoring each 1−T^n in (3) gives signed exponents γ_m=Σ_{n≤L:m|n}a_n, supported on m≤L. They obey

    S=Σ_{m≤L}φ(m)|γ_m| ≤ Σ_{n≤L}n|a_n| = O_{P,A}(R^L).                (4)

If b>L is prime, then ψ_{mb}(T)=ψ_m(T^b)/ψ_m(T)≡ψ_m(T)^{−1} modulo T^{L+1}. For any squarefree product u of primes exceeding L, iteration gives ψ_{mu}≡ψ_m^{(−1)^{ω(u)}} through L. This includes u=1; all congruences are between units of the truncated integer power series ring.

For the degree bound, choose one prime p₀∈(L,2L] for L≥2 and assign one further distinct prime b>p₀ to each of the Σ_m|γ_m| occurrences. Realize negative exponents with ψ_{mb} and positive exponents with ψ_{mp₀b}. All indices are distinct because b is their largest prime factor and is used only once. By the usual bound on the j-th prime, all b can be chosen ≤C(L+S)ln(2L+2S). The final degree is at most 2L·max(b)·S, which gives ln B_sf(L)≤2L ln R+O_{P,A}(ln L).

To minimize the period instead, choose k=1+⌈log₂ max(1,max_m|γ_m|)⌉ distinct primes greater than L. For each m use |γ_m| distinct subsets of those primes of the parity prescribing the sign of γ_m. Exactly 2^{k−1} subsets have each parity. The resulting ψ_{mu} are distinct: the part of their index supported on primes at most L is precisely m. The same subsets may therefore be reused for different m. All factors divide T^M−1 up to sign for

    M = lcm(1,…,L) ∏_{i=1}^k p_i.

By (4), k≤L ln R/ln 2+O_{P,A}(1). The primes can be chosen O_{P,A}(L ln(2L)), and the elementary Chebyshev estimate gives ln lcm(1,…,L)=O(L). This proves the upper period constant in (1).

For inputs varying with L one can use their actual traces. Without fixed-input constants, (3) gives |a_n|≤τ(n)T_L/n, whence B(L)≤L T_L(1+ln L)² and S≤L(1+ln L)T_L by summing over divisors. The lower bounds T_L≤B(L), K≥T_L/L and B_sf(L)≥c_η K^{2−η} remain valid. In particular if ln T_L/ln(2L)→∞, then ln B(L)∼ln T_L and ln B_sf(L)∼2 ln T_L, even for these moving inputs. A small-measure family need not satisfy this trace condition.

## A bound for an internal gap

Let P now be monic irreducible, of degree d and positive log Mahler measure s. Suppose F=PC with C a cyclotomic product has k nonzero terms. At any gap write F=U+T^j V, h=deg U<j, and suppose P does not divide U. Then P does not divide V either, provided P(0)≠0. At expanding conjugates λ of P, |V(λ)|≤‖U‖₁|λ|^{h−j}; at the others |V(λ)|≤‖V‖₁. The product is the absolute value of a nonzero integral norm. Hence

    (j−h)s ≤ d ln ‖F‖₁ ≤ d[s+(k−1)ln 2].                               (5)

The last inequality sums the Akhtari–Vaaler coefficient bounds in support order and uses m(F)=s. Thus, even if the edge packet A varies, at fixed P and fixed number of blocks no sequence of genuinely crossed gaps can have W=o(D), where W bounds their individual degrees and D is their common spacing. If P fails to divide some block then at least one partial sum across a block boundary is not divisible by P, its gap is at least D−W, and k≤(number of blocks)(W+1). This is the norm argument for the classical lacunary gap principle with a coefficient bound in terms of the actual support. The factor d/s prevents (5) alone from giving a uniform gap across moving irreducibles. [Akhtari and Vaaler, Theorem 1.1](https://arxiv.org/pdf/1810.12413#page=2)
