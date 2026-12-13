# What the first fast stride determines about the original number field

Let \(K_n(z)\) count ordinary binary sums on \(1,z,\ldots,z^{n-1}\) in the field containing \(z\). Suppose \(n=\lfloor\log_2p\rfloor\) and \(y\in\mathbb F_p^\times\) has order greater than \(p^{1/3}\). Fix \(\eta>0\). On a relative-density-one prime set, every such \(y\) with \(K_n(y)^2\le p^{1-\eta}\) admits a nontorsion unit \(\alpha\) reducing to \(y\) such that, for *all* positive integers \(q\) at once,
$$
 \ln K_n(y)+o(1)
    \ \ge\ \frac{[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]}{q}\,
                          \ln K_n(y^q).                                \tag{1}
$$
The additive error tends to zero uniformly under the stated margin. There is no cutoff on \(q\). In particular if a stride of rate \(\tau=n^{-1}\ln K_n(y^q)\) first crosses a given threshold at \(q\) and \(q\ln K_n(y)/n<(2-\epsilon)\tau\), it preserves the full field of this lift for all sufficiently large primes (provided \(\ln K_n(y)\to\infty\)). More generally the observed ratio gives an integer upper bound on the relative degree at that same stride.

## Interleaving the independent initial lanes

For every algebraic \(\alpha\ne0\), all \(n,q\ge1\), and \(e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]\), one has
$$
                    K_n(\alpha)\ge K_n(\alpha^q)^{e/q}.                \tag{2}
$$
Indeed \(e\le q\) and \(1,\alpha,\ldots,\alpha^{e-1}\) are linearly independent over \(\mathbb Q(\alpha^q)\). Write \(n=kq+r\), \(0\le r<q\), and put \(A_i=K_i(\alpha^q)\), \(A_0=1\). The first \(r\) residue classes of positions modulo \(q\) have \(k+1\) sites, the other ones \(k\). Take arbitrary binary words on the first \(e\) classes and zeros elsewhere. Linear independence makes their joint sum injective as a function of the \(e\) lane values. This gives
$$
 K_n(\alpha)\ge A_{k+1}^{\min(e,r)}A_k^{e-\min(e,r)}
       \ge (A_{k+1}^{r}A_k^{q-r})^{e/q}.
$$
The second inequality uses \(A_{k+1}\ge A_k\). Splitting the consecutive word at \(\alpha^q\) into \(r\) blocks of length \(k+1\) and \(q-r\) of length \(k\) bounds its support by the product in parentheses. This proves (2), including \(q>n\).

For (1), use the canonical representative transfer at exponent one. One can arrange \(K_n(\alpha)\le(1+n^{-1})K_n(y)\) under the fixed margin. In the transfer proof, when a native support exceeds this upper bound the additional probability of a modular collision is at least \(1/((n+1)K_n(y))\). The initial nonzero return has probability at least \(1/(2K_n(y))\). Their product dominates the dyadic charge bound \(n^{O(1)}/p\) since \(K_n(y)^2\le p^{1-\eta}\). Marking an irreducible factor at the original residue supplies the required reduction. Now \(K_n(y^q)\le K_n(\alpha^q)\) for every integer \(q\) without further prime exclusions. Combine this with (2). [Canonical representative transfer](a-product-bound-for-ordinary-binary-sums-at-two-strides.md#transferring-actual-support-sizes-through-a-common-marked-factor)

## Exact growth profiles at radicals of Lehmer's Salem number

Write \(\lambda=1.1762808\ldots\) for Lehmer's degree-ten Salem unit. Fix \(C\ge1\) and \(f(n)\to\infty\). Outside a density-zero set of primes, for *every* \(r\le n/f(n)\), every root \(y\) of \(P_\lambda(X^r)\) in the prime field, and every \(1\le q\le n^C\), the following holds. Write \(g=\gcd(q,r)\), \(s=q/g\), \(u=r/g\). Uniformly,
$$
                 \frac{\ln K_n(y^q)}n
                    =\min(\ln2,s\ln\lambda)+o(1).                    \tag{3}
$$
In fact when \(s\le4\) the modular binary equality partition is exactly the native one. Its cardinality is the product over \(u\) lanes of the native counts at \(\lambda^s\), with lane lengths \(\lfloor n/u\rfloor\) and \(\lceil n/u\rceil\) summing to \(n\). At \(s\ge5\) the count is at least \(p/n^{O_C(1)}\). Every fixed \(r\) occurs for high-order roots on a positive-density set of primes. Thus (1) is an equality in exponential rates throughout the four deficient branches at these marks.

To verify the field degree, put \(K=\mathbb Q(\lambda)\). Every \(\lambda^s\) generates \(K\). A collision of two powered conjugates would give the conjugate \(\lambda^s\) more than one preimage, although \(\lambda\) is the unique conjugate of modulus greater than one. Also \(\lambda\) represents a primitive vector in \(\mathcal O_K^\times/\mu(K)\). If \(\lambda=\xi\gamma^m\) for torsion \(\xi\) and \(m\ge2\), then \(\ln M(\gamma)\le(\ln\lambda)/2\), since \(\gamma\in K\). This contradicts the exhaustive small-measure table in degrees up to ten. [Mossinghoff, Rhin and Wu, small-degree minima](https://doi.org/10.1080/10586458.2008.10128872)

Let \(\alpha=\lambda^{1/r}>0\). For \(E=K(\alpha^q)\) we have \((\alpha^q)^u=\lambda^s\). Thus \(K\subset\mathbb Q(\alpha^q)\) and \([E:K]\le u\). Taking relative norms in the preceding identity shows that \(u\) divides \(s[E:K]\), by primitivity in the free abelian unit group. Since \((u,s)=1\), \([E:K]=u\). In particular \(P_\lambda(X^r)\) is irreducible and \([\mathbb Q(\alpha):\mathbb Q(\alpha^q)]=g\). Grouping the \(n\) positions at \(\alpha^q\) into their \(u\) classes now gives a product of independent lanes, each read at \(\lambda^s\).

When \(s\le4\), the positive real base \(\lambda^s\) lies strictly between one and two. Its ordered length-\(m\) ordinary sums have consecutive gaps at most one: joining the old sums and their translate by the next power preserves this property since that power is at most one plus the sum of earlier powers. Hence their number is \(\gg_\lambda (\lambda^s)^m\). The number of all signed sums on those sites is at most \((C_\lambda(1+m))^{10}(\lambda^s)^m\) by the conjugate box and integral-norm separation. The product over the lanes gives logarithmic ordinary rate \(s\ln\lambda+O_\lambda((u/n)\ln(2+n/u))\). The number of signed values over all lanes has logarithm at most \(ns\ln\lambda+O_\lambda(u\ln(2+n/u))\). At \(s\ge5\) each lane is fully binary injective because \(\lambda^5>2\).

For a nonzero native signed reading at \(\alpha^q\), choose one representative \(G\) of its value. All representatives give the same modular value at every root of \(P_\lambda(X^r)\), since this monic polynomial divides their substituted difference. The resultant with \(G(X^q)\) has logarithmic absolute value at most \(10r\ln(2n)+nq\ln\lambda\), by the root product and \(M(P_\lambda(X^r))=\lambda\). Sum the number of dyadic prime divisors over the polynomial menu \(r,q\) and the representatives in the four deficient branches. There are at most \(2^{n(4\log_2\lambda+o(1))}\) such prime divisors counting repetitions, including the polynomial factors because \(r\le n/f(n)\). Since \(4\log_2\lambda<1\), they form a set of relative density zero. This proves the exact partition assertion.

For the remaining branches sample a fair independent pair of full words. Every nonidentical pair gives a nonzero native difference. The expected total number of dyadic prime divisors over \(r,q\) is polynomial in \(n\) by the same norm bound. A dyadic Markov estimate gives an exceptional set of \(O(2^n/n^3)\) primes outside which the additional collision probability is \(n^{O_C(1)}/p\) simultaneously at all the marked roots. Cauchy–Schwarz proves the fast-branch bound. For each fixed \(r\) take primes splitting in the normal closure of \(\alpha\); discarding the divisors of the norms of \(\alpha^j-1\) for \(j\le 2^{(n+1)/3}\) removes a density-zero set and gives order above \(p^{1/3}\).

For example, for any fixed \(B\), take \(r=\mathrm{lcm}(1,\ldots,B)\). At positive-density primes the original logarithmic rate is \(\ln\lambda+o(1)\), and the first \(B\) ordinary powered readings all have that same rate. In the complete measured profile, the strides whose rate is within a sufficiently small fixed tolerance of the original rate are precisely the divisors of \(r\), for any \(r\) in the stated uniform range. Both effects occur on the original logarithmic width.
