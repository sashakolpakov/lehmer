# Binary growth after affine replacements in mean

Internal. Let p be prime and x nonzero in F_p. For N≥4, let S_N be the binary subset sums of the first N powers of x and Y_N=|S_N|. Take L=ceil(N/4), m=N−L+1, A=S_m, Y=|A|, and H(z)=L⁻¹Σ_{u=0}^{L−1}|A∩(A+x^(−u)z)|/Y. A k-site input is any sum of at most k signed powers from [L−1,m−1], with repetitions allowed. The original affine overlap and power-Cayley conductance estimates imply

    0≤H≤1, H(0)=1,   1−H(z)≤ε₀=k ln Y/(2L ln 2) on k-site inputs.       (1)

They also give a circle Fourier interpolant of norm at most √5 for (H(x^j s−t))_{j∈J} on any original-width exponent interval |J|≤N, uniformly in s,t. The Fourier transform of the additive correlation gives an independent normalization useful below: H(z)=E_{ξ uniform} ρ(ξ) exp(2πiξ z/p) with ρ≥0, Eρ=1 and ρ≤Y. Indeed the unsmoothed density is |Σ_{v∈A} exp(2πiξv/p)|²/Y, and H averages its dilations. Thus its relative entropy D(ρ)=Eρ ln ρ is at most ln Y.

## An affine replacement and its iteration

Let M be the largest power of two at most N/2. Take the ordinary Rudin–Shapiro polynomial P_M with coefficients ±1 and maximum on the circle at most √(2M). The elementary recursion from P₁=Q₁=1 is P_{2M}=P_M+z^M Q_M, Q_{2M}=P_M−z^M Q_M; on the circle the sum of their squared moduli is 2M at degree below M. The coefficients of (1−z^M)P_M split [0,2M−1] into two sets T_+,T_- of M sites. For any probability law of (s,t,a)∈F_p²×ℤ, use the same parameters on both sides and choose j independently and uniformly from T_±. The two output laws ν_± of x^(a+j)s−t obey

    |E_{ν_+} H − E_{ν_-} H| ≤ 2√(10/M) ≤ 4√(10/N).                   (2)

For fixed parameters this follows by integrating the displayed polynomial against the circle interpolant, dividing by M; then average. Either direction of replacement is permitted. A route of depth R is a sequence of R such operations, with the output law of each being the input law of the next. The affine parameters may change at every step and may be randomized. The first input may have any distribution on k-site inputs. The last output Z satisfies E(1−H(Z))≤ε₀+4√10 R/√N, without multiplying the previous error by a constant. Random mixtures and different routes for different output slots preserve the same bound.

One concrete class of routes is furnished by any polynomial Φ in R variables over F_p of degree at most one in each variable. For each variable use independent x^(a+j), j uniform on its T_+ initially and T_- finally. Replacing one variable at a time conditional on the others gives (2), even with arbitrary interactions among the variables in Φ. This assertion requires its all-positive input distribution to satisfy the initial deficit bound; for instance its values may all be k-site inputs. This condition must be verified for any proposed incidence construction.

## A collective estimate at the same width

Let Z₁,…,Z_N have any joint law. They may follow different routes. Put δ=N⁻¹Σ_i E(1−H(Z_i)), and let b(Z) be the largest number of their positions having all binary subset sums distinct. Write h₂(v)=−v ln v−(1−v)ln(1−v), with the endpoint convention. Then

    (ln2) E b(Z) ≤ ln Y + N h₂(δ/2).                                  (3)

To prove this first fix the labels and their dissociated sublist D. For 0≤a_z<1 the density candidate R(ξ)=∏_{z∈D}(1+a_z cos(2πξz/p)) has uniform mean one: dissociativity excludes every nontrivial signed zero in its expansion. Nonnegativity of the relative entropy of ρ against R gives D(ρ)≥Eρ ln R. The chord minorant of log(1+a_z t) on [−1,1] gives each expectation at least (1+H(z))ln(1+a_z)/2+(1−H(z))ln(1−a_z)/2. Choose a_z=H(z) by a limit at one. Hence Σ_{z∈D}[ln2−h₂((1−H(z))/2)]≤ln Y. Extend the nonnegative entropy sum to all N labels and apply concavity over both slots and outcomes to obtain (3). This is the entropy form of the large-spectrum dissociation estimate; the input ρ here comes from the original support at this prime.

In particular, letting η=(ln Y_N)/N and k fixed, after at most R replacements per slot,

    (ln2) E b(Z)/N ≤ η + h₂(min(1/2, kη/ln2 + 2√10 R/√N)).             (4)

The original width and prime are used throughout. A positive lower bound on the expected rank fraction of the terminal labels with R=o(√N) forces a positive lower bound on η. No independence across terminal slots is needed. One may use the expected log number of binary sums of the N terminal labels instead: for every deterministic list, the lex-first representatives for its sums shatter only dissociated sets of sites, so the number of sums is at most Σ_{j≤b} binom(N,j)≤exp(N h₂(min(1/2,b/N))). (For b≥N/2 the last bound is 2^N.) The function of b/N on the right after taking logs is concave, and (4) applies.

There is also a direct collision estimate for arbitrary terminal laws ν_i without a peak or a rank assumption. Independently in each slot choose zero with probability 3/4 and a fresh sample from ν_i with probability 1/4. Denote the law of the sum by μ and u(μ)=Σ_y μ(y)^2. Then

    −ln u(μ) ≤ ln Y + N δ .                                            (5)

Indeed for |z|≤1, |(3+z)/4|≥1−(1−Re z)/4≥1/2, whence −ln |(3+z)/4|² ≤1−Re z by −ln(1−t)≤2t on [0,1/2]. Apply this pointwise to the individual transforms of ν_i, add and integrate against ρ. The integrated linear terms equal Nδ. Jensen's inequality and ρ≤Y give e^(−Nδ)≤Eρ |μ̂|²≤Y u(μ). For routes above, (5) pays at most (1+2k/ln2)ln Y_N+4√10 R√N. Neither an exponentially small single-site deficit nor an exponentially long exponent record is needed.

The missing arithmetic input is now explicit: collectively, can the negative ends of genuine replacement routes seeded at k signed original powers produce N labels of positive expected dissociated rank fraction at every eligible slow candidate (or, in the density-one formulation, at all eligible marks on a common set of primes)? A construction satisfying that condition or the corresponding exponential collision bound in (5) would give original exponential growth. The argument does not produce that construction. One affine exponent interval by itself has only O(N) outputs, while (3)–(5) test the arithmetic independence of sums of many outputs. Known single-generator samples correspond to depth zero and provide no such new independence.
