# The integral rank and common factors of a family of sparse returns at one prime

Let n=ceil(log₂ p), ord_p(x)>√p, and let E be the negative log of the fair binary collision probability of the first n powers of x. Suppose v=E/n→0, and put L=ln(1/v), r=ceil(E/L). The marked irreducible nontorsion unit polynomial P with P(x)=0 modulo p can be taken so that its native fair collision exponent E′ is between E and E+o(r). Also E≫n(ln ln n/ln n)³. These are the prime inputs from the [two-return theorem](two-collisions-below-the-entropy-scale-in-a-prime-cycle.md#keeping-a-marked-nontorsion-factor-at-every-prime).

Fix constants γ,κ>0, τ≥0 with γ+κ+τ<1. Prescribe any partition of the n actual sites into K≤r L^τ classes. At every such sequence there is a family of at least

    exp[(1−γ−τ−o(1))r ln L]                                                 (1)

distinct normalized signed returns of weight at most 2r, with the following properties.

* Every return is divisible over the integers by P. Every pair's entire gcd G has log Mahler measure ≤L^(−γ), degree O(n/L^γ), and largest dissociated subset of its first n power sites O(n/L^γ). Constant gcds use degree and rank zero.
* Among the returns as placed on the original n sites, n−O(n/L^κ) have a triangular minor with entries ±1 on the diagonal. Their integral span is a direct summand of this rank in ℤⁿ. Each of these rows may be required to avoid any previously selected pivot sites. The minor concerns the actually placed coefficients, before individually trimming or reversing the signs of the rows.
* On every prescribed class, each placed return has equal numbers of positive and negative coefficients. Every row is therefore the difference of two words obtained by flipping exactly r bits from any prescribed class-constant binary center. This holds simultaneously for all 2^K such centers, including the all-zero word. Different pairs of words may have different endpoint values.

For classes modulo K, the common gcd consequently contains T^K−1. At K=floor(r L^τ) its cyclotomic degree is at least that large, while the rank and every pairwise upper bound in (1) still hold.

## Restricting the next return to any remaining mask

For a set J of m≥ceil(n/L^κ) remaining sites, choose two independent uniform r-subsets M,M′ of J and flip them about a uniform fair center B on J. The native binary collision exponent on J is at most E′ by independent convolution. The mean over B of the conditional probability that the two P-endpoints agree is at least exp(−E′), by convexity of squared masses and fairness of each flipped word.

At every fixed center the vector of changes of class counts has integer ℓ¹ norm at most r. It has at most Z=binom(2K+r,r) values: record the unordered multiset of the signed class labels and pad with zero to size r. For each fixed center and native endpoint, further grouping by this vector reduces the sum of squared masses by at most a factor Z by Cauchy–Schwarz. Hence some center on J gives joint collision probability at least exp(−E′)/Z, where

    ln Z ≤ (τ+o(1))r ln L.                                                   (2)

Additional endpoint labels can be prescribed with the same proof by multiplying Z by their uniform conditional support bound. These auxiliary centers may change as J shrinks; the class equalities of the resulting signed rows give the simultaneous prescribed centers in (1).

For any nonconstant monic unit polynomial G let b be the largest number of dissociated sites among all n powers modulo G. Write σ_i=1−2B_i. At each fixed center on each such J,

    Pr(G divides the difference of the two flipped words | B)
       ≤ exp(2r²/m) [C r n/(b m)]^r.                                         (3)

Indeed on the character torus of ℤ[T]/G the L^{2r} norm of the sum of the signed characters on any translate of a dissociated mask, intersected with J, is at most C√(r·size) by the exponential chord bound. Translates of a maximum mask give at most 2n−1 subsets covering each site of J exactly b times, of total size bm. The triangle inequality and Cauchy–Schwarz bound the L^{2r} norm of the normalized sum on J by C√(rn/(bm)). Two independent lists of r sites sampled with replacement have collision probability equal to the integral of the 2rth absolute power. Conditioning both lists to have distinct positions costs at most exp(2r²/m), since r≤m/2 eventually. This gives (3). [Translated dissociated-mask calculation](two-collisions-below-the-entropy-scale-in-a-prime-cycle.md#the-finite-estimate)

For a fixed earlier normalized host U, the number of its monic divisors is exp(o(r)) uniformly in the hosts: the [uniform log divisor-count bound](../../solved-conjectures/research/lehmer-mahler-measure/how-two-original-binary-returns-isolate-their-common-algebraic-factor.md#two-observed-words-at-fair-activity) is O(n^(2/3) ln(2n)+ln⁵(2n)). Exclude every divisor with b≥c₀n/L^γ for a small absolute c₀>0. With m≥n/L^κ, (2) and (3) bound the union probability after conditioning on the joint collision by

    exp[−(1−γ−τ−κ−o(1))r ln L].                                              (4)

Here E′/r=L+o(1), r/n=(1+o(1))v/L, and r²/m=o(r). The same probability on the full mask has κ replaced by zero. Every gcd with b below this bound has degree at most b since its first power-basis coordinates are independent (its degree is <n). Also b≥c n min(1,ln M(G)) by the [full-polynomial dissociation bound](../../solved-conjectures/research/lehmer-mahler-measure/how-two-original-binary-returns-isolate-their-common-algebraic-factor.md#from-sparse-activity-to-the-full-fair-bridge); choose c₀ below its absolute constant. Finally a zero word or a signed translate of a prescribed host has unconditional probability at most (2n+1)/binom(m,r), since given B and M each such difference prescribes M′. After the same conditioning this is at most exp[−(1−τ−κ−o(1))r ln L].

Start on all n sites. Choose a nonzero allowed return, pick an occupied coordinate as its pivot and delete just this coordinate from the mask. Repeat until fewer than ceil(n/L^κ) sites remain. At each selection there are at most n earlier hosts to test; ln n=o(r ln L), so (4) and the translate bounds leave positive mass. Each subsequent row vanishes at all preceding pivots. The resulting integral triangular minor has determinant ±1. Its right or left inverse over the integers proves the direct-summand claim. Now return to the full mask and continue adding distinct hosts. The failure probability per previous host there is at most exp[−(1−γ−τ−o(1))r ln L], so the union bound permits (1). For a chosen placed W, its positive and negative footprints in each class have the same size. Reversing both sign conventions on any union of classes preserves equality of the total positive and negative counts. For a corresponding class-constant center these transformed footprints, of sizes j≤r, give the two flip masks after padding both by the same r−j off-footprint sites. There is room because 2r≤n.

## What many small pairwise gcds can still have in common

The sparse price in (2) has the correct leading exponent for the class information alone when K/r→∞. Take nearly equal classes and the all-zero center. An r-subset with prescribed counts (t_j) has probability ∏binom(n_j,t_j)/binom(n,r), with n_j≤2n/K if K≤n. This is at most (2r/K)^r by binom(n,r)≥(n/r)^r. Its count vector therefore has support at least (K/(2r))^r. Equivalently, in this example requiring two independent r-subsets to have equal class counts by itself has probability at most (2r/K)^r. This comparison makes no assumption on interactions between the class labels and the actual native endpoint.

There is also a conditional obstruction involving unrelated positive-measure factors. If Lehmer's conjecture fails, the same family conclusions can hold with arbitrarily many multiplicatively independent nontorsion algebraic numbers among the common roots of all the placed polynomials, while x has order above √p. To specify the limits, take a sequence of nontorsion monic units α with h=ln M(α)→0, and any finite number j=j(h) prescribed for each seed. Choose j further nontorsion units β₁,…,βⱼ independent modulo torsion together with α, with

    Σ_i ln M(β_i) = o(h ln ln(1/h)/ln(1/h)).

Such choices follow from failure of Lehmer. In the divisible hull of any fixed finite group of algebraic numbers, the log measures of nontorsion units have a positive lower bound. In fact for a fixed number field F containing the generators, any such unit y has y^m∈F for some m (kill any torsion). Its relative norm η to F is nontorsion since η^m=(y^m)^[F(y):F]. The absolute logarithmic height obeys h_abs(η)≤[F(y):F]h_abs(y)≤ln M(y). Northcott gives a positive lower bound for h_abs(η) in the fixed field. This permits successive choices as small as needed.

For each fixed list take arbitrarily large completely split primes with a reduction x of α of order above √p, using the [fixed-source order result](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees). The binary equality partition at natural width is then exactly native for large p, since (deg α)ln n+(n−1)h<ln p. The fixed-source box bound and the binary atom bound give h+O(h²)≤v≤h+o_p(1), in the sense v≥I(h)=h+O(h²), so primes can be taken with v/h→1 on the diagonal. In the preceding construction use the native α target. Impose in addition equality of the endpoints at every β_i. For fixed F_i the minimal polynomial of β_i the full native binary support satisfies ln|S_n(β_i)|≤n ln M(β_i)+O_{F_i}(ln(2n)), by the embedding box bound. The same upper bound applies on every mask. Thus the logarithm of the additional joint-label count is o(r ln L) when primes have been taken sufficiently large for each list, and the proof and coefficients in (1)–(4) are unchanged. Every resulting host is divisible by all F_i as well as the minimal polynomial of α. No requirement that these extra factors vanish at the original x enters the construction. The pairwise small Mahler and degree bounds, the large number of hosts and their nearly full integral rank do not, by themselves, bound the number of common positive-measure factors by an absolute constant.

