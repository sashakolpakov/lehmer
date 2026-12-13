# How often several small-house sources miss the same rational target

Let \(p\) be uniform on primes in \((X,2X)\), set \(Q=\ln X\), and suppose the integer cap \(K\to\infty\) satisfies \(\ln K=Q^{o(1)}\). For fixed \(C>0\) let \(Z_p\) count the multipliers of order greater than \(\sqrt p\) for which \(1/2\bmod p\) is missing from the digit sums with cap \(K\) on the first \(\lceil C\ln p\rceil\) powers. Put \(H_\triangle=\ln M((1+X)Y+(1+X^{-1})Y^{-1}-(1+X+X^{-1}))\), using the two-variable Mahler measure. If \(C<1/H_\triangle\), then
\[
 \begin{split}
   L &= \frac{Q\ln Q}{(\ln K+\ln\ln Q)\ln\ln Q},\\
   \mathbb E Z_p &\gg_C L,\qquad
   \Pr(Z_p\ge c_C L)\gg_C (\ln\ln Q)^{-36} .                         \tag{1}
 \end{split}
\]
In particular the natural cap \(K\asymp\sqrt{\ln Q}\) gives mean at least a constant times \(Q\ln Q/(\ln\ln Q)^2\). Every member of any fixed finite list of nonintegral rational targets can be missing at all the counted multipliers simultaneously. The two estimates below control the number of prime roots and the supply of exponents at those same primes.

## Root fields and cyclotomic congruences

Take the \(N\asymp m^2\) distinct seed polynomials in the [growing two-parameter family proof of (9)](the-prime-count-of-radicals-that-miss-one-prescribed-residue.md#an-unconditional-lower-bound-using-varying-sources). Set \(m=\lfloor c\ln Q/\ln\ln Q\rfloor\) with a sufficiently small positive constant, and \(S=\lfloor c'Q/[m(\ln K+\ln(2m))]\rfloor\). Each seed root \(\beta_i\) has degree \(d_i\asymp m\), house at most \(6^{1/k_i}\) with \(k_i\asymp m\), and is a nontorsion unit. Write \(E_i=\mathbb Q(\beta_i)\). There is an absolute constant \(b\) such that
\[
                     [E_i\cap\mathbb Q^{\rm ab}:\mathbb Q]\le b .       \tag{2}
\]

Indeed put \(F=\mathbb Q^{\rm ab}\mathbb Q^{\rm t.2}\), where the second field is the compositum of the finite Galois extensions in which 2 splits completely. Let \(n=[F(\beta_i):F]\). For \(n=1\) the height bound of Dimitrov's Theorem 9 is bounded below by a positive absolute constant, incompatible with the house bound for large \(m\). For \(n>1\) apply his Theorem 2 at 2 to the minimal polynomial over \(F\), which is monic and has integral coefficients. Its leading-coefficient term vanishes. For each embedding of a finite field of coefficients the maximum positive log modulus of a root is at most \((\ln 6)/k_i\), as these are conjugates of \(\beta_i\). Thus \((\ln 2)/n\le 8(\ln 6)/k_i\). On the other hand \(n\le [E_i:E_i\cap\mathbb Q^{\rm ab}]\). This gives (2). [Dimitrov, Theorems 2 and 9](https://arxiv.org/pdf/1912.12545#page=2)

Let \(W_p\) count all roots of the selected seeds at \(p\), and take \(V=\ln Q\). Uniformly at rational primes \(\ell\le V\), the Haar mean of the number of fixed roots of seed \(i\) multiplied by the indicator that the action fixes \(\mu_\ell\) pointwise is
\[
       \frac{1}{[E_i(\mu_\ell):E_i]}
             \le \frac{b}{\ell-1}.
\]
Sum the point-stabilizer probabilities over the \(d_i\) conjugates to get the identity. The cyclotomic field is Galois, so (2) gives the inequality. Effective normal Chebotarev in the splitting field of the seed with \(\mu_\ell\) adjoined transfers this mean to the prime dyad with relative error \(o(1)\) uniform in \(i,\ell\). The same argument transfers a two-seed fixed-point count below: a compositum of two seed splitting fields has degree at most \(((O(m))!)^2\), and the only rational ramification divides their polynomial discriminants. Adjoining \(\mu_\ell\) for a single \(\ell\le V\) multiplies the degree by at most \(V\) and adds at most that prime to the ramification set. The estimates for the field discriminant, quadratic conductor and uniform Chebotarev error in the [dyadic prime comparison (6) and (9)](the-prime-count-of-radicals-that-miss-one-prescribed-residue.md) therefore persist on decreasing \(c\). In particular \(\mathbb E W_p=(1+o(1))N\).

Choose a sufficiently large fixed \(U\) exceeding the bounded primes of inadmissibility of the seeds. From that comparison, the deterministic \(W_p\ll m^3\) and ordinary Brun–Titchmarsh beyond \(V\) give
\[
  \frac1N\mathbb E\!\left[W_p
    \sum_{\substack{U<\ell\le S,\ \ell\mid p-1\\ \ell\ {\rm prime}}}\frac1\ell\right]
       \ll \frac bU+\frac mV .
\]
By Mertens and periodicity, a proportion \(\gg1/\ln U\) of the exponents through \(S\) avoids primes up to \(U\). Discarding multiples of primes dividing \(p-1\) above \(U\) removes at most \(S\) times the displayed harmonic sum. Choose \(U\) so large that the weighted Markov bound leaves expected root count at least \(N/2\) on primes having \(\gg S\) admissible exponents coprime to \(p-1\). Here \(m/V\to0\). Discarding primes with a low-order root, a target hit, or two merged root lists costs \(o(N)\) expected roots by the estimates in (9) and \(W_p\ll m^3\). Call the remaining prime event \(G\). Every seed root there contributes one distinct missing multiplier per retained exponent through \(S\), since each of those power maps is bijective. Thus \(Z_p\gg_C S W_p\) on \(G\), while \(\mathbb E[W_p\mathbf1_G]\gg N\). This gives the first bound in (1) since \(NS\asymp_C L\). For several prescribed rational targets one uses the union of their exceptional sets in the numerator-cleared resultant test.

## Distinct root pairs at one prime

Let \(\mathcal R\) be the set of all complex roots in the seed list, of size \(O(m^3)\). For multiplicatively independent \(\alpha,\beta\in\mathcal R\), put \(D=[\mathbb Q(\alpha,\beta):\mathbb Q]\). Both absolute heights are \(O(1/m)\) and \(D\ll m^2\). The two-coordinate product bound gives \(h(\alpha)h(\beta)\gg D^{-1}(\ln(3D))^{-36}\), hence every such ordered pair has a Galois orbit of size \(\gg m^2/(\ln m)^{36}\). [Amoroso and Viada, Corollary 1.6](https://ems.press/content/serial-article-files/43285#page=5)

For fixed \(\alpha\in\mathcal R\), all roots multiplicatively dependent with it lie in its division group with torsion, of rank one. Every retained root \(\beta\) satisfies the nondegenerate equation
\[
 \beta^D+\beta^{D+k}+\beta^{-D}+\beta^{-D-k}-1-\beta^k-\beta^{-k}=0
\]
at coprime positive parameters \(k,D\). Here \(D\) denotes the host exponent. With the term \(-1\) on the right, the remaining six coordinates belong to the sixth Cartesian power of that same division group, of rank six. The uniform bound on nondegenerate solutions gives only boundedly many ordered tuples. Each tuple supplies \(\beta^k,\beta^D\), and their nonzero absolute heights give the reduced ratio \(k/D\). Bézout then recovers \(\beta\) itself. Thus there are only \(O(m^3)\) ordered dependent pairs altogether. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/abs/math/0409604)

Burnside's lemma now bounds the Haar mean of the squared fixed-root count by the number of orbits on \(\mathcal R^2\), which is \(O(m^4(\ln m)^{36})\). This count transfers term by term over pairs of seed polynomials via their two-field composita, giving \(\mathbb E W_p^2\ll N^2(\ln m)^{36}\). Since \(\mathbb E[W_p\mathbf1_G]\gg N\), Cauchy–Schwarz gives \(\Pr(G\cap\{W_p\gg N\})\gg(\ln m)^{-36}\) for a sufficiently small constant in the event. This proves the second claim. The strict threshold \(CH_\triangle<1\) leaves the uniform upper bound at some larger fixed width open.
