# Two projections of the same binary square in the prime field

For an odd prime \(p\), put \(q=\ln p\) and \(n=2\lceil(\log_2 p)/2\rceil\). Write \(S_l(x)=\{\sum_{i<l}b_i x^i:b_i\in\{0,1\}\}\). At each \(x\in\mathbb F_p^\times\), take the **same** set \(A=S_{n/2}(x^2)\) and form the two projections of \(A\times A\)
\[
                  U=A+xA,\qquad V=A+x^n A.
\]
The first uses the even and odd sites of \(S_n(x)\). The second uses consecutive halves of \(S_n(x^2)\). Thus always \(U=S_n(x)\), \(V=S_n(x^2)\), and \(|V|\le |A|^2\le |U|^2\). All bits are used once.

Fix \(0<\kappa<1\) and \(0<\eta<1/8\). Let \(k\ge1\) satisfy \((1-\kappa/2)^k<0.4\), and put \(c_\kappa=2^{-k}/10\). Count the \(x\) satisfying
\[
       p^{c_\kappa\eta}\le |U|\le p^\eta,\qquad |V|\ge |U|^{2-\kappa}. \tag{1}
\]
If Lehmer's conjecture fails, then for **every** fixed \(B>0\), a positive proportion of the primes in every sufficiently large dyad has more than \(B\ln p\) such \(x\). The proportion may depend on \(\kappa,\eta,B\). The counted examples can have both \(x\) and \(x^2\) of order greater than \(\sqrt p\).

Conversely, if Lehmer's conjecture holds, then for some \(\eta>0\) in this range, on a density-one set of primes there are zero such \(x\), for every fixed \(0<\kappa<1\). Consequently a bound of \(B\ln p\) on the count in (1), outside a vanishing fraction of primes, for **one** fixed \(\kappa,\eta,B\) in the stated ranges would prove the conjecture. No order test is required. Condition (1) forces \(|A+xA|\le |A|^{2/(2-\kappa)}\) and \(|A+x^n A|\ge|A|^{2-\kappa}\). Thus it asks about one specified pair of directions on a polynomial-sized grid.

## Keeping the measure under powers

Assume there are nontorsion units of arbitrarily small positive log measure. Start with one such unit \(\alpha\) and take \(F\) to be the eventual constant field in the nested sequence \(\mathbb Q(\alpha^{2^j})\). The index \(m=[\mathbb Q(\alpha):F]\) is a power of two. For \(\nu=N_{\mathbb Q(\alpha)/F}\alpha\), the quotient \(\nu/\alpha^m\) is a root of unity of two-power order, since all relative conjugates have an equal sufficiently high dyadic power. Hence for large \(j\), \(\nu^{2^j}=\alpha^{m2^j}\) generates \(F\). Since \(\nu\in F\), **every** dyadic power of \(\nu\) generates \(F\). Its absolute logarithmic Weil height is \(m\) times that of \(\alpha\), giving \(\ln M(\nu)=\ln M(\alpha)\) exactly. All successive squares of \(\nu\) now double their logarithmic Mahler measures.

Choose the initial measure sufficiently small. By squaring \(\nu\) obtain a fixed \(\beta\) such that \(t=\ln M(\beta)/\ln2\) satisfies
\[
                  2^{-k-2}\eta\le t<2^{-k-1}\eta .
\]
Set \(h=2^k\), and let \(P\) be the minimal polynomial of \(\beta\), of degree \(d\). The fixed target \(\beta^h\) has log measure \(ht\ln2\). For all positive odd \(r\) coprime to a fixed integer \(m_0\), the minimal polynomial of \(\beta^h\) composed with \(T^r\) is irreducible. This is the binomial irreducibility criterion applied in \(\mathbb Q(\beta^h)\), omitting the finitely many prime divisors of the coordinates of the nontorsion unit in a unit-group basis. Its log measure is \(ht\ln2<\ln2\).

## Two bounds on an actual path in the prime field

In \(X<p<2X\), write \(Q=\ln X\). At a reduction \(z\) of \(\beta\), take any solution \(y^r=z\), with \(r\le aQ\) coprime to \(m_0\). The constant \(a>0\) can be chosen sufficiently small depending on \(\beta,t\). Uniformly in these reductions, put
\[
                   v_i=\log_p |S_n(y^{2^i})|,\qquad 0\le i\le k .
\]
Then \(v_0\le 1.01t\) at every sufficiently large prime. Indeed split the word into \(r\) lanes of lengths \(\lfloor n/r\rfloor,\lceil n/r\rceil\). In a lane of length \(l\), the native endpoint count at \(\beta\) is at most \((1+2l)^d e^{lt\ln2}\), by packing the conjugate vectors, whose nonzero differences have nonzero integral norms. The product bounds the field count. The overhead per site is arbitrarily small uniformly for \(r\le aQ\) by taking \(a\) small, since \(r\ln(3+2n/r)/n\) then tends uniformly to zero as \(a\downarrow0\).

Outside a vanishing fraction of dyadic primes, at all these roots simultaneously we have \(v_k\ge0.43ht\). The native binary support theorem bounds the log cardinality of every length-\(n\) word at a nontorsion algebraic \(\gamma\) below by \(0.44 n\min(\ln M(\gamma),\ln2)\). The finite-length inequality follows from submultiplicativity and the asymptotic bound. Use it at a root of the irreducible composition just constructed. There are enough native endpoints to select \(\lceil X^{0.435ht}\rceil\) distinct representatives for each \(r,n\). For each pair, the nonzero integral resultant of their difference with the composition has logarithmic absolute value at most \(dr\ln(2n)+nht\ln2\). A collision at any reduced root forces the prime to divide that integer. Across every \(r\le aQ\) and the bounded number of possible \(n\) in the dyad, at most \(X^{0.87ht+o(1)}\) primes can cause any such collision. This is negligible since \(ht<\eta/2\). All selected values remain distinct at \(y^h\), which is a root of the composition. [Native binary support theorem, Theorem 1](https://arxiv.org/html/1810.13363v2#Thmtheorem1)

For the shorter range \(r\le q/(2d\ln q)\) the target bound holds at every sufficiently large prime with the specified roots. Indeed *every* nonzero native binary difference has log resultant at most \(dr\ln(2n)+nht\ln2\le(1/2+ht+o(1))q<q\), so the whole native partition survives reduction.

The two projections at the start of the note give \(v_{i+1}\le2v_i\). In particular every \(v_i\) lies between \(0.43\,2^i t\) and \(1.01\,2^i t\) using the bounds at the ends. For \(i<k\) these imply \(c_\kappa\eta\le v_i<\eta\). If \(v_{i+1}<(2-\kappa)v_i\) throughout, then \(v_k<(2-\kappa)^k 1.01t<0.404ht\). This contradicts the target lower bound. Every such path thus contains a single step satisfying (1).

## Counting different steps and the converse

For any fixed multiplicative constant, a positive fraction of primes in each large dyad admits more than that constant times \(Q\) different starting points \(y\) of the indicated kind. Use the fixed splitting-field and divisor count for small odd radicals with \(R=aQ\), enlarging \(m_0\) to include 2. In detail, choose a fixed squarefree \(D\) supported away from \(m_0\) and split completely in the normal field for \(D\)-th roots of the seed and \(\mu_D\). There is a reduction \(z\) with \(D\) dividing its residual index. At exponents \(r=e v\le R\) with \(e\mid D\) and \((v,m_0(p-1))=1\), there are exactly \(e\) roots; a common start for distinct exponents would force \(\operatorname{ord}_p(z)\le R\). On a positive fraction of dyadic primes, the divisor sieve gives \(\gg_{\beta,m_0}R\tau(D)/\ln(2D)\) different starts. The quotient \(\tau(D)/\ln(2D)\) is unbounded as \(D\) varies. One may discard reductions with order at most \(h\sqrt p\) at a density-zero cost for this fixed seed and \(h\), ensuring the order assertions along the entire path. Each counted step can come from at most \(\sum_{i<k}2^i=h-1\) different starts, since the step's source is \(y^{2^i}\). The density-one target estimate persists on each fixed positive-density family. [Fixed splitting fields, the divisor count and the order sieve](the-directed-squaring-boundary-at-the-natural-digit-cap.md#crossing-the-threshold-with-a-single-square)

Under a gap, the finite-field counting theorem excludes all high-order sources with \(|S_n(x)|\le p^\eta\) on a density-one set for sufficiently small fixed \(\eta\). On the small orders, the native cyclotomic support is nonincreasing under squaring, and the truncated cyclotomic resultant sieve preserves the native cardinality of every source with support at most \(p^\eta\). One may perform this sieve at a slightly larger exponent to include equality at \(p^\eta\). The same proof applies to the even-rounded width here, since only a bounded number of widths occur per dyad. Thus \(|V|\le |U|\) at all the remaining small sources on those primes. Since \(|U|\ge2\), this excludes (1). [High-order counting and the order-free cyclotomic sieve](when-one-square-increases-the-original-binary-support-past-a-fixed-power-of-the-prime.md)

The estimate can also be tested on a run of any fixed number \(l\) of **consecutive** steps. Indeed each \(2v_i/v_{i+1}\ge1\), and their product along the whole path is at most \(1.01/0.43\). Thus at most
\[
        \left\lfloor\frac{\ln(1.01/0.43)}{\ln(2/(2-\kappa))}\right\rfloor
\]
steps can fail the gain in (1). Choosing \(k\) larger than \(l\) times one plus this bound guarantees a consecutive run of length \(l\), throughout the same size window with the resulting \(c_\kappa=2^{-k}/10\). Distinct starts of runs have the same bounded preimage loss in the divisor count. A bound \(B\ln p\) outside a vanishing fraction of primes for just these runs, at one fixed \(l,\kappa,\eta\) and this size window, would therefore also suffice.

## An unconditional upper bound for the runs

Let \(R_l(p)\) count starts of \(l\) consecutive steps with \(|S_n(x^{2^i})|\le p^\eta\) and the gain in (1) at each step, omitting even the lower size cutoff. Put
\[
 \theta=\eta(2-\kappa)^{1-l},\qquad
 \Psi(v)=\frac{[\ln(e+v)]^{3/2}}{\sqrt{\ln(e+\ln(e+v))}} .
\]
On a density-one set of primes depending only on the fixed \(\eta<1/8\), simultaneously in \(l\ge1\) and \(0<\kappa<1\),
\[
                  \ln(1+R_l(p))\ll 1+
                     \frac{\theta^2\ln p}{\Psi(1/\theta)}.            \tag{2}
\]
In particular, at fixed \(\kappa\), a nonempty run on this set of primes has length at most
\[
           \frac{3\ln\ln q-3\ln\ln\ln q+O(1)}{\ln(2-\kappa)}+1,
           \qquad q=\ln p.                                             \tag{3}
\]
The current length bound thus grows triply logarithmically in \(p\).

Indeed the first source of a run has \(|S_n(x)|\le p^\theta\), by comparing it to the last source. The cyclotomic sieve above at a slightly larger fixed threshold excludes every low-order start with any increase, uniformly in \(\kappa,l\). Use the exact small-support classification at \(n_0=\lceil\log_2p\rceil\le n\) and at the fixed threshold \(\eta\) for all remaining sources. Outside a density-zero set it gives a monic irreducible nontorsion unit polynomial \(P\), marked at \(x\), whose native support at \(n_0\) has the true cardinality there, at most \(p^\theta\). All exclusions made here depend only on \(\eta\). [Exact support classification, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#exact-partitions-and-a-disjoint-union-of-reduced-root-sets)

Write \(d=\deg P\), \(H=\ln M(P)\). The independent first powers give \(d\le\theta q/\ln2\). The native support theorem gives \(H\le\theta\ln2/0.44\), since \(\theta<1/8\) first excludes \(M(P)\ge2\). The fair collision entropy is at most the log support. Its lower bound at \(n_0\) is \(\gg d\Psi(n_0/d)\) for \(n_0/d\) large; bounded ratios follow from the first \(d\) independent powers by conditioning on the remaining bits. Since \(n_0/d\ge1/\theta\), this gives \(d\ll\theta q/\Psi(1/\theta)\). At every occupied degree the Dubickas–Konyagin count bounds the number of candidate polynomials by \(\exp(O(d\theta+\sqrt d))\). Dobrowolski implies \(\sqrt d\ll dH\) at every such degree, including bounded degrees by finiteness. Counting the at most \(d\) roots per label and summing over degrees costs a polynomial factor in the largest occupied degree, absorbed by the same estimate. This proves (2). Finally \(d\le q\) and Dobrowolski give \(\theta\gg (\ln\ln q/\ln q)^3\) whenever the count is nonzero. Inverting the definition of \(\theta\) gives (3). [Fair entropy at the original sites](fair-binary-growth-from-several-prime-directions-at-common-precision.md) · [Degreewise polynomial count](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

In fact the length bound (3) holds at **every** sufficiently large prime, at every order. The following companion to (2) also holds there:
\[
         \ln(1+R_l(p))\ll 1+
             \frac{\theta^2 q}{\sqrt{\ln(e/\theta)}} .                  \tag{4}
\]
To see this write \(b\) for the maximum size of a subset of the first \(n_0\) powers whose binary sums are all distinct. A run start has \(b\le B=\lfloor\theta q/\ln2\rfloor\). If \(B=0\) there are no starts. For \(1\le B\le c n_0\), the all-prime rank theorem counts the starts of order greater than \(K_0 b\) by \(\exp(O(1+B^2/[n_0\sqrt{\ln(n_0/B)}]))\), for fixed absolute constants at this width. Each such start has a marked nontorsion unit with log measure \(O(B/n_0)\) and degree \(O(B)\). Dobrowolski again forces \(\theta\gg(\ln\ln q/\ln q)^3\). For \(B>c n_0\) the field size itself suffices in (4), and the same lower bound for \(\theta\) is immediate. [All-prime rank count and source theorem, equation (6)](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad)

It remains to treat sources of order \(r\le K_0 b\). If \(r\le q/(2\ln(2n))\), every binary collision lifts from \(x\) to a primitive complex \(r\)-th root: the absolute value of each nonzero difference norm is at most \(n^{\varphi(r)}<p\). The native cyclotomic inequality under squaring thus rules out even the first increase. The remaining orders can occur only if \(K_0 B>q/(2\ln(2n))\), whence \(\theta\gg1/\ln q\). This is stronger than the lower bound for \(\theta\) needed in (3). The number of marks of all these small orders is at most \(\sum_{r\le K_0 B}\varphi(r)=O(B^2)\), absorbed in (4) in this range. This proves the all-prime conclusions without an order screen.

The missing estimate is \(R_l(p)=O(\ln p)\) for some fixed parameters on a density-one set of primes; even the count with the lower size cutoff in (1) would suffice. Equations (2) and (4) still permit a positive exponent of \(p\) at every fixed \(l,\kappa,\eta\).
