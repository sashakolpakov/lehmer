# Uniform critical width across moving unit polynomials

Put \(Q=\ln X\), \(q=\ln p\) for \(X<p<2X\), and \(h_0=\ln(1.3)\). For an absolute constant \(A_0\), use the same digit cap \(K_p=\lceil A_0\sqrt{\ln(2q)}\rceil\) throughout. Fix any \(a\ge1\). Outside a fraction at most \(X^{-0.48}\) of the primes in every sufficiently large dyad, the following holds simultaneously for **all** monic irreducible unit polynomials \(P\) of degree \(d\) and log Mahler measure \(H\) satisfying
\[
                       0<H\le h_0,\qquad dH\le Q.                      \tag{1}
\]
For every \(r\le Q^a\) for which \(P(T^r)\) is irreducible, every root \(y\) of \(P(T^r)\) in the prime field, and \(J_p=\lceil q/H\rceil\),
\[
                        K_p S_{J_p}(y)=\mathbb F_p.                     \tag{2}
\]
The symbol \(S_j(y)\) denotes ordinary subset sums on the first \(j\) powers. There is no order cutoff. Both the polynomial and its degree can vary with the prime and the dyad. The digit prefactor is independent of \(P,r,a\); the size from which the prime estimate holds may depend on \(a\). For reducible compositions (2) holds at the critical time of each irreducible factor, with its own log measure in place of \(H\).

## How many other polynomials could cause a miss?

Write \(F=P(T^r)\). Its log measure is \(H\). First assume it is irreducible. Suppose full coverage fails. The [finite cube inverse (4)](the-digit-alphabet-needed-to-cover-every-multiplier-above-an-order-cutoff.md#a-cube-covering-bound-in-the-finite-inverse) gives an integer \(1\le c\le q/4\) and a nonzero polynomial \(D\) vanishing at \(y\), with nonzero endpoints, \(\deg D\le c\), and
\[
                 (J_p-2c-1)\ln M(D)+4c\le q .                          \tag{3}
\]
The use of the inverse is uniform. By Dobrowolski's bound \(1/H\ll (\ln(3d))^3\) for nontorsion units, treating small degrees by finiteness. Condition (1) therefore implies \(d\ll Q(\ln(2Q))^3\) and \(J_p\ll Q(\ln(2Q))^3\). Thus \(J_p\ge4\lfloor q/4\rfloor+6\) eventually, and \(K_p\ge 6e^4\sqrt{\ln(2J_p)}\) for a single absolute \(A_0\). Since \(4c>(2c+1)h_0\), (3) implies \(\ln M(D)<H\). Hence its leading and constant coefficients are units. Let \(G\mid D\) be a monic irreducible marked factor at \(y\), of degree \(s\) and log measure \(h\). Cyclotomic factors are allowed. Then \(h<H\), in particular \(G\ne F\), and
\[
             (4-2h_0)s \le q(1-h/h_0)+h_0,\qquad
             sh\le \frac{h_0 q}{4(4-2h_0)}+O(1).                       \tag{4}
\]
This follows by using \(J_p\ge q/h_0\), \(s\le c\), and maximizing \(h(1-h/h_0)\) for \(0\le h\le h_0\).

We use the Dubickas–Konyagin count of all normalized degree-\(d\) integer polynomials of bounded measure. Uniformly for a cap \(T\le e^{h_0}\), the log count, when nonempty, is at most
\[
          (\tfrac12+o_d(1))d\ln T+O(\sqrt d) .
\]
Indeed \(e^{h_0}\) is below the plastic number, so the small positive measure range is covered by their theorem (ii), and in their still smaller range (i) the polynomials are products of cyclotomics with log count \(O(\sqrt d)\). In particular this also counts all cyclotomic possibilities for \(G\). [Dubickas and Konyagin, theorem (i)–(ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

Applied at each possible degree with log cap \(\min(h_0,Q/d)\), this bounds the number of possible seeds \(P\) in (1) by \(\exp[(1/2+o(1))Q]\). The \(O(\sqrt d)\) error is \(o(Q)\) by the degree bound. Similarly (4), with \(s\le(Q+1)/4\), gives a single dyadic list of all possible obstruction factors of cardinality at most
\[
         \exp[(\kappa+o(1))Q],\qquad
                \kappa=\frac{h_0}{8(4-2h_0)}<0.01 .                    \tag{5}
\]
The sum over polynomially many degrees costs only \(O(\ln Q)\) in these logarithms. The estimates are uniform by separating off bounded degrees before using the displayed degreewise bounds.

## Separating all the different reductions

For any listed \(P,r,G\) with \(G\nmid F\), the resultant \(\operatorname{Res}(F,G)\) is a nonzero integer. Its log absolute value is bounded by a polynomial in \(Q\), uniformly for the fixed \(a\). For instance evaluating \(F\) at the conjugates of a root of \(G\) bounds it by \(s\ln\|P\|_1+drh\), and \(\|P\|_1\le2^d e^H\). A common residue root can therefore occur at only polynomially many primes in the dyad per triple. This conclusion needs no estimate for the density of primes at which a single listed polynomial has a root. The union of triples and the dyadic prime count now give an exceptional prime proportion at most
\[
                    X^{-1+1/2+\kappa+o(1)}\le X^{-0.48}.
\]
Outside that set every reduced common root of the two lists comes from actual polynomial divisibility. In the irreducible case this contradicts \(h<H\) and proves (2).

If \(F\) is reducible, take a monic irreducible factor \(F_0\) with a given root \(y\bmod p\). Its positive log measure \(H_0\) is at most \(H\); a torsion root of \(F_0\) would yield one of \(P\). Its degree is at most \(dr\), hence \(1/H_0\ll(\ln(3dr))^3\) by Dobrowolski and \(J=\lceil q/H_0\rceil\ll_a Q(\ln(2Q))^3\). The absolute digit prefactor still works eventually. Each \(F\) has only polynomially many factors, with \(\ln\|F_0\|_1\le dr\ln 2+H\). Include their resultants with all \(G\ne F_0\) in the same union bound. Applying (3) at \(J\) forces \(h<H_0\), which proves the factorwise assertion.

More generally the cost of the first catalogue in this proof is its log cardinality divided by \(Q\). One can replace (1) by any prescribed dyadic list of at most \(X^{\theta+o(1)}\) irreducible unit polynomials of polynomial degree and log measure in \((0,h_0]\). Then the exceptional fraction is at most \(X^{-1+\theta+\kappa+o(1)}\) when \(\theta+\kappa<1\), still simultaneously over their polynomially many radicals and factors. The list may include measures tending to one. The critical time in (2) grows as \(1/H\), which is the missing uniform quantity in Lehmer's problem.

## Exponents up to a power of the prime

For every fixed \(0<\gamma<(1/2-\kappa)/2\), (2) and its factorwise extension hold simultaneously at all \(r\le X^\gamma\) outside a fraction
\[
                         X^{-1/2+\kappa+2\gamma+o(1)}                  \tag{6}
\]
of primes. This includes all \(r\le X^{0.24}\) on a proportion tending to one. For a general catalogue of exponent \(\theta\), the exponent in (6) is \(-1+\theta+\kappa+2\gamma\). To keep the same absolute digit constant for this extension, take \(A_0\) sufficiently large that the inverse applies through \(J\le Q^5\). Dobrowolski gives \(J\ll Q^4\) even at a factor of degree \(dX^\gamma\).

In the prime-divisor union, sum log norms over the distinct factors \(F_0\) of one \(P(T^r)\) that are different from the current \(G\). The bound for each resultant is \(s\ln\|F_0\|_1+\deg(F_0)h\), where \(\ln\|F_0\|_1\le\deg(F_0)\ln2+\ln M(F_0)\). The degrees sum to at most \(dr\), and the log measures sum to at most \(H\). Thus the total for this pair \((P,G)\) is \(O((s+h)dr+sH)\) at exponent \(r\). Summing through \(X^\gamma\) costs \(X^{2\gamma+o(1)}\) in place of the earlier polynomial cost. In particular exponents bounded by any prescribed \(X^{o(1)}\) retain the original exceptional fraction \(X^{-0.48}\).

## A matching time for growing degrees

For \(P\) as in (1), let \(\Delta(P)\) denote the absolute value of its polynomial discriminant. Fix any \(\eta(Q)\to0\) and impose
\[
    d\ln\ln(3Q)+\max(0,d\ln d-\ln\Delta(P))\le\eta(Q) Q .             \tag{7}
\]
At \(r=1\), on a proportion of dyadic primes tending to one, simultaneously for every such \(P\) and every root \(y\) its first half-hitting time and first full-covering time are both \((1+o(1))q/H\), uniformly. All degrees \(d=o(Q/\ln Q)\) qualify without a discriminant hypothesis, since \(\Delta(P)\ge1\). For \(\Delta(P)\ge(c d)^d\) with fixed \(c>0\) the comparison holds throughout \(d=o(Q/\ln\ln Q)\).

Here are the lower-time details. Test the largest width \(n=\lceil(1-\epsilon)\ln(2X)/H\rceil\) at a fixed \(0<\epsilon<1\), with the largest cap in the dyad. In the power basis of \(\mathbb Z[T]/P\) the number of integral endpoints is at most the volume of the real digit zonotope plus the fundamental basis cube (Minkowski sum). This sum contains disjoint unit cubes around the distinct integral endpoints. Its generator minors give the volume bound
\[
       \binom{n+d}{d} K_{\max}^d\,
        \frac{d^{d/2}}{\sqrt{\Delta(P)}} e^{(n-1)H}.
\]
Indeed \(n\ge d\) eventually here, so the basis columns also represent powers of exponents below \(n\). Evaluation at all conjugates multiplies the determinant modulus by \(\sqrt{\Delta(P)}\), and each row of a chosen unweighted minor has Euclidean norm at most \(\sqrt d\max(1,|z|)^{n-1}\). The segment weights in each minor contribute at most \(K_{\max}^d\). [Power-basis zonotopes and the discriminant, in the Coxeter special case](../../solved-conjectures/research/lehmer-mahler-measure/when-the-mean-number-of-small-binary-supports-exceeds-log-p.md#a-uniform-binary-count-for-the-coxeter-polynomials)

Taking logs gives at most \((1-\epsilon)Q+o(Q)\) uniformly by (7). In particular \(n\ll Q(\ln Q)^3\) and, with \(x=d/Q\), the log binomial divided by \(Q\) is \(O(x[1+\ln(1/x)+\ln\ln Q])=o(1)\). The number of eligible seeds is \(\exp(o(Q))\) by their degree and the same catalogue estimate as above. At each distinct native endpoint one word representative suffices. Its nonzero half-target resultant has polynomial logarithmic size, so all these words across the catalogue can hit the half at only an \(X^{-\epsilon+o(1)}\) fraction of dyadic primes. This proves the lower-time comparison for every fixed \(\epsilon\). A diagonal choice tending slowly to zero and (2) give the claimed uniform asymptotic. The same argument works simultaneously for any fixed finite list of nonintegral rational targets by clearing denominators.
