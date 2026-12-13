# Which multipliers can miss a residue with polynomially large digits?

For \(x\in\mathbb F_p^\times\), let \(V_J(K,x)\) be the residues of all integer polynomials of degree at most \(J\) and coefficient height at most \(K\) evaluated at \(x\). Fix \(0<\delta<1\) and \(\epsilon>0\). Put \(J=\lfloor(\log_2p)/\delta\rfloor\), \(K=\lfloor 2^{\epsilon J}\rfloor\). Form the finite list of monic irreducible unit polynomials
\[
       \mathcal L_{\delta,\epsilon}
       =\{P:\ \log_2 M(P)+\epsilon\deg P<\delta^2\}.
\]
Include cyclotomic polynomials if all orders are being tested. At **every sufficiently large prime**, for **every** multiplier,
\[
    |V_J(K,x)|\le p^\delta
        \quad\Longleftrightarrow\quad
    P(x)=0\bmod p\quad\hbox{for some }P\in\mathcal L_{\delta,\epsilon}.
    \tag{1}
\]
Impose the multiplicative-order threshold from the definition of a very bad prime on \(x\) to classify its witnesses. With this threshold only the nontorsion entries can occur at large primes. The largest allowed \((J,K)\) tests all the smaller degrees and heights by zero padding. The previous prime-density formula identified witnesses after discarding \(O_{\delta,\epsilon}(X^{2\delta}\ln X)\) pairs at \(0<\delta<1/2\). Formula (1) removes the exceptional pairs and also holds for \(1/2\le\delta<1\). The lower threshold on \(p\) depends on both fixed parameters. [Earlier density formula and fixed-source estimates](../../solved-conjectures/research/lehmer-mahler-measure/the-density-of-very-bad-primes-at-fixed-parameters.md) · [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363)

## Rounding two shifted returns

Suppose \(F,G\in\mathbb Z[T]\) are nonzero relations at \(x\), of degrees \(f,g\). Normalize their rational gcd to a primitive integer polynomial \(D\), of degree \(d\). When \(D(x)\ne0\bmod p\), the polynomials
\[
        T^i F\quad(0\le i<g-d),\qquad
        T^i G\quad(0\le i<f-d)
\]
span the multiples of \(D\) of degree less than \(w=f+g-d\) over \(\mathbb R\). Here one needs \(w>d\), as is automatic if at least one primitive part is not proportional to \(D\). Indeed after dividing by \(D\) the map \((U,V)\mapsto UF/D+VG/D\) on these coefficient spaces is injective by coprimality, and its domain and range have the same dimension. In the applications below at least one original polynomial is primitive and if both are proportional to \(D\) then \(D(x)=0\).

Express any integer multiple \(bD\) as a real linear combination of these shifts. Subtract the integer combination obtained by rounding each coefficient to its nearest integer. The residual has integer coefficients, degree \(<w\), and value \(bD(x)\) modulo \(p\). Each coordinate \(j\) is bounded in absolute value by half the sum \(L_j\) of the absolute entries in row \(j\) of the shift matrix. Thus every residue is represented by such a word and
\[
    \max_j L_j
       \le \min\!\left\{\|F\|_1+\|G\|_1,\
                    (g-d)\|F\|_\infty+(f-d)\|G\|_\infty\right\}.       \tag{2}
\]
No coefficient bound for \(D\) and no lower bound on a resultant are needed. When the admissible digits are symmetric integers one can use \(\lfloor L_j/2\rfloor\) at each position. The method applies also when the height or degree changes with the prime. [Related covering bounds from rounding geometric return rows](../../solved-conjectures/research/lehmer-mahler-measure/digit-height-for-covering-geometric-powers-and-their-local-quotients.md)

## Extracting a bounded-degree factor at the actual prime

If \(\epsilon\ge\delta^2\), the constants alone give \(|V_J(K,x)|>p^\delta\) for large \(p\), since \(2K+1\ge (2^{1-\delta^2}-o(1))p^\delta\) at the endpoint. The list is then empty. Assume \(\epsilon<\delta^2\) and that the left side of (1) holds. Put
\[
      f_0=\lfloor\delta\log_2 p\rfloor,\qquad
      g_0=\lfloor\delta^2/\epsilon\rfloor,\qquad
      B=\lfloor K/(4J)\rfloor.
\]
There are \(2^{f_0+1}>p^\delta\) binary words of degree at most \(f_0\), so two have the same value. Their difference is a nonzero signed \(F\). Strip its initial power of \(T\) and fix its leading sign; the result is monic with constant term \(\pm1\), and is still a relation. There are also \((B+1)^{g_0+1}>p^\delta\) words of degree at most \(g_0\) on \(0,\ldots,B\) for large \(p\). Indeed \((g_0+1)\epsilon/\delta>\delta\) strictly, even when \(\delta^2/\epsilon\) is an integer. All these words are allowed at the same pair \((J,K)\). Two collide to give a nonzero \(G\) of coefficient height at most \(B\). For large \(p\), \(B<p\) because \(\epsilon/\delta<\delta<1\), so a nonzero constant alone cannot be this relation.

If the gcd is unmarked, (2) represents the entire field at degree at most \(f_0+g_0-1\le J\) and at coefficient height at most \((g_0+f_0B)/2<K\). This contradicts \(|V_J(K,x)|\le p^\delta\). Consequently some monic irreducible factor \(P\) of \(F\) and \(G\) vanishes at \(x\) and has degree at most \(g_0\). Each complex root of \(F\) has modulus at most two by comparison with the leading term, and \(P(0)=\pm1\). These bounds give a single finite candidate list independent of \(p\), without removing any primes.

For completeness let \(a=\deg P\), \(h=\log_2 M(P)+\epsilon a\) on that candidate list. For a native root \(\alpha\), the signed integer words of degree \(j\) and height \(L\) have at most \(O_P(((j+1)L+1)^a M(P)^j)\) distinct values, by counting boxes in the embeddings. At \(j\ge2a-1\) and large \(L\) the lower count is \((2L-O_P(1))^a M(P)^{j+1-a}\). To recall the lower bound, in the integral power basis let \(Z\) be the zonotope obtained from the \([-1,1]\)-coefficient cube. A lattice point of \((L-\|P\|_1/2)Z\) has an integer representative at height \(L\) by rounding the coefficient vector of a real multiple of \(P\). Unit cubes around attained points cover \((L-\|P\|_1/2-1/2)Z\), since the first \(a\) columns form the identity. The minor formula for zonotope volume gives \({\rm vol}\, Z\ge 2^a M(P)^{j+1-a}\): the first and last \(a\) columns contain all minors of the multiplication matrix to power \(j+1-a\), whose expanding exterior power has spectral radius \(M(P)^{j+1-a}\). These arguments also apply to roots of unity. [Detailed native count, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/the-density-of-very-bad-primes-at-fixed-parameters.md#testing-the-candidate-at-every-allowed-degree)

If \(h<\delta^2\), the upper count at \((J,K)\) is \(p^{h/\delta+o(1)}<p^\delta\). If \(h>\delta^2\), choose \(0<c\le1\) with \(\delta^2<ch<\delta\), and use \(j=\lfloor c(\log_2p)/\delta\rfloor\), \(L=\lfloor2^{\epsilon j}\rfloor\). The native values inject at any reducing root since \((2L(j+1))^a M(P)^j=p^{ch/\delta+o(1)}<p\) bounds every nonzero difference norm. The lower count exceeds \(p^\delta\). For \(h=\delta^2\) use \(c=1\), still in the injective range. The lower count divided by \(p^\delta\) is at least \((1-o(1))2^{a-\delta^2} M(P)^{1-a}>1\), since \(M(P)\le2^{\delta^2}\) and \(\delta<1\). This proves strict exclusion of the boundary and finishes (1). All fixed-source estimates are uniform over the finite candidate list.

## When the digit exponent decreases with the prime

Fix \(0<\delta<1\), write \(q=\log_2p\), and let \(\epsilon=\epsilon(p)\downarrow0\) satisfy
\[
                       \frac{\epsilon^{3/2}q}{\ln(2q)}\longrightarrow\infty .
                       \tag{3}
\]
For every sufficiently large prime on this sequence, every \(x\) with \(|V_J(K,x)|\le p^\delta\) is still a root of a monic irreducible unit polynomial satisfying the **strict** inequality \(\log_2 M(P)+\epsilon\deg P<\delta^2\). For example this includes \(\epsilon=q^{-a}\) for any fixed \(0<a<2/3\). This is the necessary direction of (1) with moving parameters.

In the second pigeonhole now use \(g_0=\lceil \delta q/(\epsilon J-\log_2(8J))\rceil\), so \(g_0=O_\delta(1/\epsilon)=o(q)\) and \((B+1)^{g_0+1}>p^\delta\). Both return degrees still fit \(J\). The resulting factor \(P\) has \(a\le g_0\) and \(h_0=\log_2 M(P)=O(\ln q)\), since \(M(P)\le M(F)\le\|F\|_2\le\sqrt{f_0+1}\). Mignotte's coefficient bound for an irreducible integer polynomial gives
\[
             \log_2(2+\|P\|_1)=O_\delta(\sqrt{a+1}\,\ln(2q))
                              =o(\epsilon q).
\]
Indeed its bound on the unit-circle maximum is \(e^{\sqrt a}(a+2\sqrt a+2)^{1+\sqrt a}M(P)^{1+\sqrt a}\), and the coefficient sum costs an additional factor at most \(a+1\). Thus \(K/\|P\|_1\to\infty\) uniformly. [Amoroso and Mignotte, introduction, one-variable coefficient estimate](https://www.impan.pl/shop/en/publication/transaction/download/product/83613#page=2)

The explicit constant in the zonotope lower bound above can be taken as \(\|P\|_1+1\), by the same rounding and unit-cube argument. Consider the budget \(W=jh_0+a\log_2 L\). Start at \(j=2a\), \(L\) the smallest power of two exceeding \(2\|P\|_1+4\). Here \(W=o(q)\) by (3), since \(a^{3/2}\ln(2q)=o(q)\). Increase \(j\) to \(J\) and \(L\) in powers of two up to \(K\), allowing \(K\) itself as a final step. Every intermediate word belongs to the terminal rectangle \((J,K)\) by padding. No increment in \(W\) exceeds \(\max(a,h_0)=o(q)\). At every step the log native count is at least \(W-(a-1)h_0=W-o(q)\), and the nonzero difference norms have base-two log at most \(W+a\log_2(2(J+1))=W+o(q)\). All error terms here are uniform. If \(W\) at \((J,K)\) exceeded \((\delta+c)q\) along a subsequence for some fixed \(c>0\), a step at a fixed intermediate fraction strictly between \(\delta\) and \(\min(\delta+c,1)\) would inject more than \(p^\delta\) native values. Hence \(h=h_0+\epsilon a\le\delta^2+o(1)\), and the **full** word at \((J,K)\) now injects since its difference norms have logarithm at most \((\delta+o(1))q<q\).

If \(h\ge\delta^2\), the base-two log of the full lower bound minus \(\delta q\) is at least
\[
           a(1-o(1))-(a-1)h_0-h
              \ \ge\ a(1-\delta^2-o(1))>0.
\]
Here \(Jh\ge\delta q-h\), the floors in \(K\) cost \(o(a)\), and \(K/\|P\|_1\to\infty\) controls the coefficient rounding uniformly. This contradiction proves the strict necessary inequality. A sufficient condition in the other direction, also uniform, is \(h\le\delta^2-C_\delta(a+1)\ln(2q)/q\) with sufficiently large \(C_\delta\): the embedding boxes bound the count by \((C(J+1)K)^a M(P)^J\) with absolute \(C\). The resulting narrow boundary interval is not classified here when the parameters move.

## Exact coverage away from a finite list

There is a related saturation statement. Fix \(c>1\), \(\gamma>0\), \(j=\lfloor c\log_2p\rfloor\), \(L=\lfloor p^\gamma\rfloor\). For all sufficiently large primes, every \(x\in\mathbb F_p^\times\) with \(V_j(L,x)\ne\mathbb F_p\) is a root of a monic irreducible unit polynomial of degree at most \(\lfloor1/\gamma\rfloor\), all of whose conjugates have modulus at most two. Indeed for \(0<\gamma<1\) repeat the two pigeonholes with \(p\) in place of \(p^\delta\), degrees \(\lfloor\log_2p\rfloor\) and \(\lfloor1/\gamma\rfloor\), and small digits up to \(\lfloor L/(4j)\rfloor\). The two degrees fit because \(c>1\). The gcd must be marked by (2). For \(\gamma\ge1\) the constants cover outright. In particular the number of possible noncovering multipliers at each prime is bounded independently of the prime. This applies to missing even one residue.

For arbitrary fixed \(c>0\) and \(0<\gamma<1\), choose an integer \(a\ge1\) satisfying \(c\log_2(a+1)+\gamma>1\). Then the same finite-catalogue conclusion holds with primitive irreducible factors of degree \(\le\lfloor1/\gamma\rfloor\), leading and constant coefficients of absolute value at most \(a\), and all conjugates of modulus at most \(1+a\). In particular the monic-unit statement holds throughout \(c+\gamma>1\). To see this, put \(g_0=\lfloor1/\gamma\rfloor\), \(f=j-g_0\), and use digits \(0,\ldots,a\) on the first \(f+1\) sites to form a set \(A\). If there is no collision, then \(|A|=(a+1)^{f+1}\). The set \(V_j(L,x)\) contains a translate of \(h A\), where \(h=\lfloor2L/a\rfloor\). The Cauchy–Davenport inequality gives \(|hA|\ge\min(p,1+h(|A|-1))=p\) for large \(p\). Thus a noncovering multiplier gives a nonzero height-\(a\) return. Strip its initial power and its content, which is prime to \(p\). Use the same low-degree \(G\) and (2); \(ag_0+f\lfloor L/(4j)\rfloor<2L\) for large \(p\). The marked common factor has the asserted bounds by integer factorization and the root bound for the first relation. The restriction on the unit conclusion is substantive: for \(c+\gamma<1\) the multiplier 2 misses residues because its signed sums lie in an interval of size \(O(p^{c+\gamma})\). No fixed monic irreducible unit polynomial vanishes at 2 over the integers, so no finite list of them can account for this multiplier at arbitrarily large primes.

For the original binary problem the quantifier still at issue is a single \(\delta>0\) that works for *every* \(\epsilon>0\). The degree cutoff \(\lfloor\delta^2/\epsilon\rfloor\) in (1) diverges as \(\epsilon\downarrow0\). A uniform positive lower bound on the measures of the nontorsion entries across those degrees remains open.

The monic-unit conclusion includes the boundary \(c+\gamma=1\). To check it, first apply the preceding finite catalogue with any sufficiently large fixed digit \(a\). Write \(P\) for one fixed primitive irreducible label of degree \(d\), positive leading coefficient \(b\), and root \(\alpha\). In the initial power basis let \(\Lambda_t=\sum_{i=0}^t\mathbb Z\alpha^i\), with zonotope \(Z_t=\sum_{i=0}^t[-\alpha^i,\alpha^i]\). For \(t\ge d-1\) its lattice covolume is \(b^{-(t+1-d)}\): every integral relation of degree \(t\ge d\) has leading coefficient in \(b\mathbb Z\), and \(T^{t-d}P\) realizes \(b\). The first and last power blocks give \({\rm vol}(Z_t)\ge 2^d(M(P)/b)^{t+1-d}\) by the same minors as above. At any large prime and any reducing root, evaluation maps \(\Lambda_t\) onto \(\mathbb F_p\), since every rational polynomial identity with integer coefficients is an integral multiple of \(P\).

Put \(t=j-d+1\). If \(d\gamma+c\log_2 M(P)>1\), Minkowski's convex body theorem in the index-\(p\) kernel supplies a nonzero \(v\in(L/d)Z_t\) with zero reduction: the volume-to-covolume ratio for that body is \(\gg_P L^d M(P)^j/p\to\infty\). Its first \(d\) shifts \(\alpha^iv\) lie in \((L/d)Z_j\), all vanish at the marked root, and they are real-linearly independent in the real embedding space because multiplication by \(v\ne0\) is invertible. Subtract rounded linear combinations of these vectors from an integral representative of each residue. The resulting representative belongs to \(\Lambda_j\cap(L/2)Z_j\). Rounding its real \(P\)-cofactor, as in the native zonotope argument, gives integral digits of height \(\le L/2+\|P\|_1/2\le L\). Thus this source covers the field. Every nonunit label has \(M(P)\ge2\); at \(c+\gamma=1\) the only nonunits left by this strict test have \(d=1,M(P)=2\). Their roots are \(\pm2,\pm1/2\). Up to dilation their signed words fill an integer interval of length \(2L(2^{j+1}-1)+1>p\). This settles the boundary. The finite catalogue depends on \(c,\gamma\) throughout.

## A direct test on the ordinary binary support

Let \(S_n(x)\) use the original digits zero and one. Take any nonempty family of nonzero primitive integer returns at \(x\), of degrees at most \(w\ge1\) with \(2w\le n\), each with sum of absolute coefficients at most \(B\). Write \(D\) for their primitive rational gcd. At every prime,
\[
       D(x)\ne0\bmod p\quad\Longrightarrow\quad
       |S_n(x)|\ \ge\ p^{\,1/\log_2(2B+1)}.                            \tag{4}
\]
The bound is independent of the number of returns and permits growing \(B\). In particular, if \(|S_n(x)|\le p^\rho\) and \(2B+1<2^{1/\rho}\), *all* the observed returns in this range share an irreducible factor vanishing at the actual multiplier. The assertion about factors presumes that the family is nonempty.

Indeed let \(F_0\) be a member of maximum degree \(f\). There is no constant primitive return. The shifts of the family to degree \(<2f\) span \(D\): start with a polynomial Bézout expression, reduce each coefficient of \(F_i\), \(i\ne0\), modulo \(F_0\) to degree \(<f\), then subtract from \(D\). The result is a multiple of \(F_0\) of degree \(<2f\). If every member is proportional to \(F_0\), the assertion holds with its zeroth shift. Let \(M\) be the matrix of all fitting shift columns; each column has coefficient one-norm at most \(B\).

Any real combination of the columns can be rounded to an integer combination with every output coordinate error at most \(B\). Subtract the floor of each input coefficient. With \(a\) fractional coordinates remaining, freeze the sums in rows whose total absolute coefficients on those coordinates exceed \(B\). There are fewer than \(a\) such rows by the column bound. Move in a nonzero null direction on the fractional coordinates until one reaches zero or one. Once a row is unfrozen it stays unfrozen, and all its remaining possible change is at most \(B\). Iteration proves the rounding bound. Apply it to \(bD\) for all integers \(b\). If \(D(x)\ne0\), the digits \([-B,B]\) cover the field on at most \(n\) sites. Shifting every digit makes this an alphabet of size \(2B+1\). For a power list, or any additive list, the cardinality obtained from an alphabet of size \(Q\) is at most \(|S_n|^{\log_2 Q}\); the elementary cube-compression proof applies to this same list. The two bounds give (4). Using just binary planes gives the slightly weaker exponent \(1/\lceil\log_2(2B+1)\rceil\) without compression. [Cardinality comparison for the original binary cube](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md)
