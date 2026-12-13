# An Abel sum over the whole shrinking annulus at one

Let K be the transition matrix of v↦xv+B−B′ on the prime field, with independent fair bits, after deleting zero. Count eigenvalues with algebraic multiplicity. Remove the Perron eigenvalue. For 0<r<1 put L_r=r^(−1/8), and sum over the annulus e^(−2r)<|λ|<1. Its positive, regularized contribution is

    A_p(x,r) = 1/(ln p · ln L_r)  ∑ exp(−s/L_r)/max(1,s),
    s=|1−λ|/r.                                                            (1)

This is a sum over physical distances from one in the complex plane. The exponential is the Abel factor aˢ at a=exp(−1/L_r). The cap at s=1 bounds the weight of any pole arbitrarily close to one.

Along eligible reductions of nontorsion algebraic units with H=ln M→0, write L=H^(−1/8). Then

    (ln L) A_p(x,H) = [ln(2L)−γ_E]/π + o(1).                            (2)

In particular the normalized mass tends to 1/π although each normalized summand tends to zero. At the larger radius r=H^(15/16), the same normalization gives

    A_p(x,H^(15/16)) ≥ (1/π−o(1)) H^(−1/16).                           (3)

The eligible pairs are the signed-polynomial hosts of the moving angular estimate, with degree bound D=⌈√(2 ln X)⌉ at primes X<p≤2X on its common set. The constants in (2)–(3) describe the spectrum that a sequence violating Lehmer must produce. [Moving angular count, equations (6)–(8)](how-narrow-an-angular-sector-resolves-the-punctured-affine-resonances.md#angular-windows-wider-than-the-mahler-scale)

## All angles in the annulus

Write Q=ln X, η=(D+1)ln(2Q)/Q, b=H ln(2/H), R=H^(−1/4), and w=−Log λ/H with principal argument. In the annulus write t=Im w, y=|t|, and a=Re w∈(0,2). Uniformly for every interval I⊂[−R,R], the number with t∈I differs from Q|I|/(2π) by o(Q). Indeed the moving-window error is O(Q(ε+(1+R²)(η+(1+R)b)/ε)) for 0<ε≤1/4. Take ε to be the square root of (1+R²)(η+(1+R)b), which tends to zero: bR³→0 and ηR²→0 by D=O(√Q) and 1/H≪(ln(2+D))³. Deleting the Perron root costs at most one.

The entire annulus contains O(Q/H) eigenvalues. Use the cofactor J(z)=det(I−zK)/det(I−zD₀), where D₀ is the closed operator on its nonconstant modes. The good-set Fourier contraction with slope larger than three makes the denominator zero-free out to |z|=exp(3H). On that circle the absolute-value majorant for the return series gives ln|J(z)|≤C Q uniformly: it depends only on |z|, even when a logarithm of z has large imaginary part. Jensen's formula at this radius, with J(0)=1, bounds the number of zeros in |z|<exp(2H) by C Q/H. These zeros are reciprocals of punctured eigenvalues. For every y≤π/H one has s≥2e^(−H)y/π by the sine inequality and a<2. Hence all terms with y>R have total unnormalized weight O((Q/H)exp(−c R/L))=o(Q). [Cofactor identity and majorant](how-narrow-an-angular-sector-resolves-the-punctured-affine-resonances.md#a-finite-cofactor-bound-from-the-return-estimates)

## The finite part of the Abel integral

Put f_L(s)=exp(−s/L)/max(1,s). For 0≤y≤R, one has s=|w|+O(H(1+y²)) by expanding exp(−Hw). Both s and |w| are bounded below by a fixed multiple of y. On the interval between them, the absolute slopes of f_L are bounded by C/(1+y²), including on either side of its corner. This follows from (1+z)exp(−z)≤1 for z≥0. Replacing s by |w| thus costs O(H) per point and O(H Q(R+1))=o(Q) in total.

Next replace |w| by √(1+y²), moving a to one. The change of distance is at most |a−1|. With the same slope bound the total error is at most C∑ |a−1|/(1+y²)=O(Q(η+(1+R)b))=o(Q), by the radial first-moment estimate (7). The interval discrepancy above permits integration of the resulting decreasing function on each half of [−R,R] with error o(Q), since its total variation is bounded. Extending the continuum integral beyond R costs o(1) after dividing by Q. Consequently the full sum divided by Q equals

    (1/π) ∫₀^∞ exp(−√(1+y²)/L) dy/√(1+y²) + o(1)
      = [ln(2L)−γ_E]/π + o(1).

For the last equality substitute z=√(1+y²). Subtract the integral of exp(−z/L)/z on [1,∞), which equals ln L−γ_E+o(1) by the exponential integral expansion. The difference tends by dominated convergence to the integral of 1/√(z²−1)−1/z, equal to ln 2 by evaluating arcosh(z)−ln z at infinity. Since ln p=Q+O(1) and ln L=o(Q), this proves (2). The discrepancy also shows that each dyadic range t≤y≤2t inside [1,R] costs O(Q) in the unnormalized sum. The finite inner range costs O(Q) and the full outer tail costs o(Q). [Exponential integral expansion, equation 6.6.2](https://dlmf.nist.gov/6.6#E2)

## A larger measurement radius

For (3) put k=H^(−1/16), r=kH, and L′=r^(−1/8). The new radial annulus contains the original one. In the original annulus retain only 2k≤y≤kL′. This interval lies below R since kL′=H^(−23/128). There s/y=1+o(1) uniformly: |w|/y=1+O(k⁻²) and the expansion of exp(−Hw) has relative error O(HR). The new distance coordinate is s/k. Thus for ε=o(1) positive and uniform the new weight is bounded below by

    k exp(−(1+ε)y/(kL′))/((1+ε)y).

This decreasing weight has bounded variation and is at most one on the retained interval. The interval discrepancy on the two sides of zero gives an integration error o(Q). Its integral against the density Q/π for absolute y is at least (1−o(1))(Qk/π)(ln L′+O(1)), by substituting y/(kL′). Dividing by ln p · ln L′ proves (3). This lower bound uses only eigenvalues already in the narrower radial annulus.

## A boundedness criterion in the finite groups

In the prime-field prefix test retain multipliers x of order >√p with at most exp(m/2) subset sums on their first m=⌊√(ln p)⌋ powers. Lehmer is equivalent to the existence of constants C<∞ and r₀∈(0,1) and a density-one set of primes such that A_p(x,r)≤C for every retained x and every 0<r<r₀ at sufficiently large primes of this set.

Under Lehmer the prefix theorem gives a fixed non-Perron gap at these multipliers on a density-one set. Choosing r₀ small enough leaves no terms in (1). Conversely, if Lehmer fails, take nontorsion units of logarithmic measure H_i→0. Each fixed unit eventually passes the prefix test at its reductions by the native support bound, divides a signed relation of fixed width, and has prime-field reductions of order >√p on a positive proportion of primes in every sufficiently large dyad. For each successive unit choose a sufficiently large dyad meeting both the common good set and any proposed density-one set. Formula (3) gives unbounded values at r_i=H_i^(15/16)→0. The outstanding assertion is the uniform upper bound for (1). [Prime-field prefix criterion and positive-density choice of reductions](../../solved-conjectures/research/lehmer-mahler-measure/the-scaled-punctured-spectrum-in-the-small-measure-limit.md#a-test-using-one-angular-sector)

In fact one fixed r∈(0,1) and one finite upper bound suffice. On the same sequence in the converse, take Y=H^(−1/8). The number of non-Perron eigenvalues with e^(−2H)<|λ|<1 and |arg λ|≤HY is asymptotic to QY/π. They all satisfy |1−λ|≤H(Y+2)→0. For every fixed r they eventually enter the radial annulus in (1), and their unnormalized weights tend uniformly to one. Thus A_p(x,r) grows without bound at every fixed r along this sequence. Equivalently, it would suffice to prove that, for some fixed ε>0, the number of punctured eigenvalues in |1−λ|<ε is O(ln p) uniformly over the retained x on density-one primes. The implied constant may be arbitrarily large but must be independent of p and x.
