# Which integer shifts of a slow resolvent multiplier can also be slow

Let \(n=\lceil\log_2p\rceil\) for an odd prime \(p\). Write \(u_n(x)=-\ln(Z_n(x)/Z_{n-1}(x))\) for the last increment of the positive resolvent with kernel \(f(t)=(1+2\sin^2\pi t)^{-1}\), at \(x\in\mathbb F_p^\times\). Take \(B_p(\eta)=\{x:u_n(x)\le\eta\}\), including all multiplicative orders. [Finite-cycle counts and the algebraic inverse](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md)

There are absolute constants \(C,\eta_0>0\) with the following property. For \(0<\eta\le\eta_0\), \(X\) sufficiently large, \(N=\lceil\log_2(2X)\rceil\), and \(1\le L\le X/2\), remove at most
\[
                       C L N^C\exp(C N\eta^2)                         \tag{1}
\]
primes from \(X<p\le2X\). At every remaining prime the only pairs \(x,x+c\) both in \(B_p(\eta)\), for integers \(0<|c|\le L\), have the following forms.

- If \(|c|=1\), then \(x^2+cx+1=0\bmod p\). For \(c=1\) the two orders are \(3,6\), respectively. Negative \(c\) reverses these pairs.
- If \(|c|=2\), then \(x=-c/2\) and \(x+c=c/2\).

For fixed \(\eta>0\), the exceptional configurations on this list actually belong to \(B_p(\eta)^2\) whenever they exist for sufficiently large \(p\). This follows from the fixed-order limit \(n u_n(z)\to\varphi(t)/2\) at order \(t\). In particular a fixed positive gap for the larger of the two adjacent increments holds at almost every prime away from the displayed quadratic pair. At \(\eta=\eta_X\to0\) and \(L=1\), (1) discards at most \(X^{o(1)}\) primes. [Fixed-order limit](the-last-resolvent-increment-at-a-cyclotomic-factor.md)

There is also an **every-prime bound at a prescribed algebraic source**. Let \(P\) be a monic irreducible integer polynomial of degree \(d\), with constant term \(\pm1\), and put \(H(P)=\ln M(P)\). Assume \(H(P)/d\le1/32\). For any nonzero integer \(c\) such that \(P\nmid T^2+cT+1\), and every sufficiently large prime and root \(P(x)=0\bmod p\) with \(x+c\ne0\bmod p\),
\[
                   u_n(x+c)\gg\frac1{d\ln(2+|c|)+H(P)}.             \tag{2}
\]
The constants and the lower cutoff on \(p\) are absolute, so \(P\) and \(c\) may vary. For example \(u_n(x+1)\gg1/\varphi(t)\) at every order-\(t\) mark with \(t\ne3\) and \(x+1\ne0\).

## What happens in characteristic zero

Suppose \(a\) and \(b=a+c\) are algebraic units, with \(c\) a nonzero integer and \(h(a),h(b)\le1/32\) for absolute logarithmic Weil height \(h\). Then \(ab=-1\). To see this, in each embedding write \(z\) for the image of \(a\), \(w=z+c\), and \(D=|\ln|z||+|\ln|w||\). The identities
\[
 z^2+cz+1=(|w|^2-|z|^2)z/c+1-|z|^2,\qquad
 \big||z|^2-1\big|\le 2|\ln|z||\,e^{2D}
\]
give \(|z^2+cz+1|\le4D e^{3D}\). The average \(\bar D\) over embeddings of \(\mathbb Q(a)=\mathbb Q(b)\) is \(2h(a)+2h(b)\le1/8\) by the unit norm identities. If \(a^2+ca+1\ne0\), its nonzero integral norm has absolute value at least one. Taking geometric means and using the arithmetic mean bound on the factors \(D\) gives \(1\le4\bar D e^{3\bar D}<1\). This proves the claim, including the case where some \(D\) is zero. For \(|c|\ge3\), a root of \(T^2+cT+1\) has absolute height at least \(\tfrac12\ln((3+\sqrt5)/2)>1/32\).

## Passing to the prime cycle

The full-quotient proof of the resolvent inverse supplies a monic irreducible marked unit factor \(R\), with
\[
            \deg R\le C n u_n(x),\qquad H(R)\le C u_n(x),
\]
uniformly for \(u_n(x)\) sufficiently small. The order hypothesis in its nontorsion conclusion is used only after the full quotient has been recovered, to exclude a cyclotomic marked factor. We keep those factors here. The number of eligible nontorsion polynomials through degree \(C N\eta\) is at most \(N^C\exp(C N\eta^2)\). Indeed the Dubickas–Konyagin bound in degree \(d\) is \(\exp(O(d\eta+\sqrt d))\), and Dobrowolski's bound implies \(\sqrt d\ll d\eta\) at each contributing nontorsion degree. For the torsion polynomials \(\Phi_t\), \(\varphi(t)\le C N\eta\) implies \(t\le2(CN\eta)^2\), by the Euler product \(t/\varphi(t)^2\le2\). Thus one list of the stated size works on the whole dyad. Decrease \(\eta_0\) so every listed root has height at most \(1/32\). [Degree and measure of the full quotient](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md#transferring-the-resolvent-increment) · [Polynomial counting and degree summation](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md#why-the-same-increment-pays-for-every-dimension)

For listed polynomials \(P,R\) of degrees \(d,e\), respectively, and integer \(c\), take the integer resultant \(\operatorname{Res}_T(P(T),R(T+c))\). If it vanishes, irreducibility gives \(P(T)=R(T+c)\). The preceding unit argument then shows \(P\mid T^2+cT+1\). This transfers to every modular root of \(P\). Otherwise its absolute logarithm is bounded by
\[
                    de\ln(2+|c|)+eH(P)+dH(R),                         \tag{3}
\]
by multiplying \(|a+c-b|\le(2+|c|)\max(1,|a|)\max(1,|b|)\) over conjugate pairs. Each dyadic prime at which the two polynomials have a shifted common root divides this integer and costs at least \(\ln X\) in (3). Summing over the squared catalogue and the \(2L\) possible shifts proves (1). This uses the same resultant sieve as the earlier spacing theorem for small ordinary supports. Keeping the torsion factors accounts for the actual exceptions here. [Affine spacing for small ordinary binary supports](../../solved-conjectures/research/lehmer-mahler-measure/additive-sidon-and-affine-spacing-for-small-binary-support-multipliers.md)

For (2), if the increment at \(x+c\) is below a sufficiently small absolute constant, apply the inverse there to find \(R\) with \(e\ll n u_n(x+c)\) and \(H(R)\ll u_n(x+c)\). The hypothesis on \(P\) makes the resultant nonzero by the same unit argument. Substituting in (3) and using \(\ln p\asymp n\) proves (2). Larger increments satisfy (2) by reducing the absolute implied constant.
