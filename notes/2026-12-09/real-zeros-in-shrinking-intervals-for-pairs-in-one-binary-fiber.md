# Counting exterior real zeros in a single binary fiber

Let F be a family of binary polynomials on the powers from 0 through n−1 and put t=(ln |F|)/n. If the prime endpoint has at most exp(hn) distinct sums, its largest fiber gives t ≥ ln 2−h. Every difference in this fiber vanishes at the specified multiplier modulo the prime.

## A partition using integrals

Take intervals Iᵢ=[bᵢ,cᵢ] with disjoint interiors, 1 ≤ bᵢ < cᵢ ≤ 3 and widths δᵢ ≤ 1. There is a subfamily G in which every pair difference between distinct members changes sign in the interior of every Iᵢ. With an absolute C its size satisfies

    ln |G| ≥ tn − n Σᵢ ln cᵢ − C Σᵢ [1/δᵢ + ln(2n)].                 (1)

For a nonzero difference W of degree j, write W(y)=yʲ f(1/y) with f(0)=±1 and all coefficients of modulus at most one. For I=[b,c] of width δ, the polynomial f(z/b) has constant coefficient of modulus one and is bounded by 1/(1−|z|) in the disk. The short-interval inequality of Borwein, Erdélyi and Kós on [b/c,1] gives a maximum of at least exp(−C/δ) there, since 1−b/c=δ/c. Equivalently this bounds the maximum of |f(1/y)| on I below. The derivative with respect to y is bounded by n² on I by summing coefficient bounds. On a subinterval of length at least min(δ,exp(−C/δ)/(2n²)), the modulus is at least half that lower bound. Since yʲ ≥ 1, the integral of |W| over I is at least exp(−C′/δ−C′ ln(2n)). [Borwein, Erdélyi and Kós, Littlewood-Type Problems on the unit interval](https://www.cecm.sfu.ca/~pborwein/PAPERS/P122.pdf#page=2)

For each polynomial record its integrals over the intervals. In coordinate i the range lies in [0,n cᵢⁿ]. Bin the range into cells of length half the preceding lower bound. The logarithm of the number of joint cells is at most the two costs subtracted in (1). Take the most populated cell. On every interval the integral of each nonzero difference is strictly smaller in modulus than the integral of its modulus. The difference takes both signs in the interior. Disjoint interiors give distinct roots.

## Sharp exponential rate on one interval

For 1 < b < 2 and c ≥ b + 1/√n, the largest possible size of an n-site binary family all of whose pair differences have constant weak sign throughout (b,c) lies between bⁿ and bⁿ exp(C√n). For the upper bound use the bins for [b,b+1/√n]. A constant-sign family occupies distinct bins, and n ln(b+1/√n) ≤ n ln b+√n.

For the lower bound take the first n digits of greedy base-b expansions of points in [0,1). The digits are 0 and 1. The cylinder for each prefix has length at most b⁻ⁿ because the remaining normalized tail is in [0,1). Hence there are at least bⁿ prefixes. Regard the first digit as the coefficient of the highest power. For a pair, orient the difference so the digit at the highest differing position j is +1. The sum of the lower digits of the smaller word in units of bʲ is strictly less than one, since it is bounded by the normalized greedy remainder immediately after that position. At each y ≥ b this lower sum in units of yʲ can only decrease. The difference is strictly positive throughout.

## A nonzero limiting sum from individually vanishing terms

Let t have positive lower limit, fix 0 < m < liminf t, and take integers k → ∞ with k³=o(n). There exist k disjoint open intervals, all in the single annulus with logarithmic radii between m/k and (m+η)/k, such that every nonzero difference of members of one large subfamily of F has a root in every interval. Here η → 0 can be chosen with k³/(η n) → 0. Divide the indicated log-radius interval into k equal intervals. Their ordinary widths are at least η/k², and their upper endpoints satisfy Σ ln cᵢ ≤ m+η. Substitution in (1) gives

    ln |G| ≥ (t−m−o(1))n.

Selecting one root ρᵢ in each interval of a difference gives m ≤ Σ ln ρᵢ ≤ m+η, while max ln ρᵢ → 0. Every root counted here is real and greater than one. For example k=floor(n^(1/4)) and η=n^(−1/8) suffice. At a slow modular endpoint h → 0 this works for every fixed m < ln 2. The same intervals and subfamily work for all its pair differences.

For any monic integral factor P dividing such a difference W, the selected logarithmic mass contributed by roots of P is at most its logarithmic Mahler measure H. Thus the cofactor W/P accounts for at least m−H of that mass if H<m. For the minimal polynomial of a Salem number, at most one of the selected roots can belong to P, so its contribution is at most (m+η)/k. For a large fiber of a complex algebraic unit reducing to the prime multiplier, every pair difference is divisible by that unit's minimal polynomial. This isolates the remaining attribution question even when the constructed limiting sum is strictly positive.
