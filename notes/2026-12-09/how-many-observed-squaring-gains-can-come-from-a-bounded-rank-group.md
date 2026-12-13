# How many observed squaring gains can come from a bounded-rank group

Fix \(j\ge1\) and \(H_0>0\). Let \(\Gamma\subset\overline{\mathbb Q}^{\times}\) have rank at most \(j\) modulo roots of unity. Its division hull consists of the elements with some positive power in \(\Gamma\); all torsion and rational powers are allowed. Take the nontorsion algebraic units \(\alpha\) in that hull for which
\[
    H=\ln M(\alpha)\le H_0,\qquad [\mathbb Q(\alpha):\mathbb Q]H\le t.
\]
Include all Galois conjugates of all selected units. The resulting set of actual complex numbers has cardinality
\[
                         O_{j,H_0}((1+t)^2).                              \tag{1}
\]
Thus the same bound holds for the union over all multiplicative orders of their reductions at any prime, even if \(\Gamma\) is chosen at that prime. Fix one place of \(\overline{\mathbb Q}\) above \(p\) for all reductions. Since the full conjugate set is included, this counts every root of every selected minimal polynomial over \(\mathbb F_p\), and also bounds the count in the full residue algebraic closure. No condition on the ranks of the *additional conjugates* is needed. The earlier one-order theorem bounds the number of reductions in one cyclic order in terms of a degree cutoff. We use its count of characteristic-zero classes before imposing an order. [Stable norms, Kummer phases and their degreewise count, (3)–(5)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md)

For prime-field reductions the following averaged bounds are stronger. Let \(T=1+t\), \(A=j^2(j+1)^2+12\). For \(X<p\le2X\) let \(M_p\) count the distinct reductions in \(\mathbb F_p^\times\) of all the preceding conjugates, while \(M_p^0\) counts the reductions of the selected units themselves at the fixed place. Uniformly for \(T\le X^{1/3}\), with \(\Gamma\) and the place allowed to depend arbitrarily on \(p\),
\[
      \mathbb E_{X<p\le2X}M_p^0\ll_{j,H_0}T\ln(2T),\qquad
      \mathbb E_{X<p\le2X}M_p\ll_{j,H_0}T[\ln(2T)]^{A+5}.               \tag{2}
\]
In particular the second bound is \(o(\ln X)\) for \(T\le(\ln X)^{1-\epsilon}\) with any fixed \(\epsilon>0\).

## Counting the phases before taking roots

For a selected \(\alpha\) let \(K=\mathbb Q(\alpha^m)\) be the field of least power degree \(s\), taking \(m\) divisible by the orders of all torsion quotients of conjugates. Write \(e=[\mathbb Q(\alpha):K]\) and \(\nu=N_{\mathbb Q(\alpha)/K}\alpha\). Then \(\alpha^e/\nu\) is torsion, \(\nu\) and all its positive powers generate \(K\), and \(\ln M(\nu)=H\). In particular \(\nu\) remains in the rational span of \(\Gamma\) modulo torsion. In a dyadic range \(v\le s<2v\) the cited rank theorem gives at most \(O_{j,H_0}([\ln(2v)]^{j^2(j+1)^2})\) different classes \(\nu\bmod\mu_\infty\). Its proof uses the product height bound in the compositum of a maximal independent frame in that range. For a chosen representative \(\nu_0\) of each class, the same theorem gives \(\alpha^e=\nu_0\zeta\), where \(\zeta\) is a root of unity of order \(b\) satisfying \(\varphi(b)\ll_{H_0}[\ln(2v)]^4\). The degree parameter here is the stable degree. The theorem first takes the maximal Kummer extension over \(K(\mu_\infty)\), then applies the relative height inequality after dividing out that extension. This is why the phase bound is uniform in \(e\).

There are at most \(2B^3\) roots of unity of orders with \(\varphi(b)\le B\) for \(B\ge1\), since \(b\le 2\varphi(b)^2\). Their union is Galois invariant. Each \(\nu_0\) has fewer than \(2v\) conjugates, so all possible \(\alpha^e\) and their conjugates lie among \(O_{j,H_0}(v[\ln(2v)]^A)\) numbers. For the original collection alone the \(v\) factor can be omitted. [Abelian height bound used for the phase](https://www.esi.ac.at/preprints/esi1848.pdf#page=4)

Dobrowolski at the nontorsion unit \(\nu\) gives \(H\gg[\ln(2v)]^{-3}\), including small degrees by finiteness. The measured product is \(seH\), hence \(e\le U_v=C T[\ln(2v)]^3/v\), with an absolute constant. For each possible value of \(\alpha^e\), the union of all its complex \(k\)-th roots for \(1\le k\le U_v\) has at most \(\sum_{k\le U_v}k\le U_v^2\) members when \(U_v\ge1\); empty bins contribute zero. The dyadic bin thus costs \(O_{j,H_0}(T^2[\ln(2v)]^{A+6}/v)\). Its sum over powers of two \(v\ge1\) converges, proving (1). [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

For (2) a prescribed nonzero residue \(z\), even when initially viewed in the residue algebraic closure, has at most \(\gcd(k,p-1)\) solutions of \(y^k=z\) in \(\mathbb F_p^\times\). The count is zero if \(z\notin\mathbb F_p^\times\). All \(U_v\le C'T\), and
\[
 \sum_{k\le U_v}\gcd(k,p-1)
 =\sum_{a\mid p-1}\varphi(a)\lfloor U_v/a\rfloor
 \le U_v L_p,\qquad L_p=\sum_{a\mid p-1,\ a\le C'T}\frac{\varphi(a)}a.
\]
With all conjugates the resulting per-bin bound is \(O_{j,H_0}(T L_p[\ln(2v)]^{A+3})\). Every occupied bin has \(v\le CT[\ln(2v)]^3\), so \(\ln(2v)\ll\ln(2T)\) and there are \(O(\ln(2T))\) bins. For \(M_p^0\) the summable factor \(1/v\) remains, giving \(O_{j,H_0}(TL_p)\) after summing. Finally Brun–Titchmarsh on \(p\equiv1\pmod a\) gives \(\mathbb E L_p\ll\sum_{a\le C'T}1/a\ll\ln(2T)\) in the stated range. All dependence on the selected groups and reduction places has already disappeared before this prime average. [Brun–Titchmarsh inequality](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2)

## Application to the observed squaring deficit

Let \(q=\ln p\), \(n=2\lceil(\log_2p)/2\rceil\), \(u=q^{-1}\ln|S_n(x)|\) and \(D=2\ln|S_n(x)|-\ln|S_n(x^2)|\). At a strict increase, \(D^2<uDq\). For \(uD\le t\le(\ln X)^{1-\epsilon}\), the exact all-prime inverse gives a unique small-degree marked nontorsion unit label with degree \(O(D)\), \(H<\ln2\), and the original binary partition. The native support bound gives \(H\ll u\), hence its degree times \(H\) is \(O(t)\). Equations (1)–(2) apply to all such marks whose recovered polynomial has a conjugate in the chosen hull. In particular no bounded-rank group, even one chosen anew at each prime and then closed under Galois conjugation, accounts for a positive multiple of \(\ln p\) such marks on a positive proportion of dyadic primes in this range. A relation postulated only among finite-field residues does not identify their recovered native labels. [All-prime two-cardinality inverse and count](counting-all-strict-squaring-gains-by-the-two-observed-support-sizes.md)

The quadratic order in the native bound holds already for a single line. Fix any nontorsion unit \(\beta\) of degree \(d\) and log measure \(H_\beta\le H_0\). For every \(k\le t/(dH_\beta)\) every complex root \(\gamma^k=\beta\) has degree at most \(dk\) and height \(H_\beta/(dk)\), hence \(\ln M(\gamma)\le H_\beta\) and \(\deg(\gamma)\ln M(\gamma)\le dkH_\beta\). Different exponents have disjoint root sets because \(\beta\) is nontorsion. This gives \(\gg_\beta t^2\) different native numbers as \(t\to\infty\). For each fixed \(t\), all of these remain distinct in the prime field at all sufficiently large primes splitting in their fixed normal closure. This sharpness concerns the degree–measure condition itself.
