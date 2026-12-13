# How long a slow prime power list can avoid fixed Laurent equations

Let \(\mathcal F\) be a finite list of nonzero Laurent polynomials over \(\overline{\mathbb Q}\), possibly in different numbers of variables. For \(F=\sum_{u\in S}c_u X^u\), let \(r(F)\) be the rank of the difference lattice of \(S\). For integral \(a\), the specialization \(F(T^a)=\sum c_u T^{u\cdot a}\) is tested only when nonzero as a Laurent polynomial in characteristic zero. Its span is its largest surviving exponent minus its smallest, after combining coefficients. A test at a prime uses any reduction of the coefficients. Finitely many denominator primes can be omitted.

Suppose Lehmer's conjecture fails. Fix \(0<\delta,\eta<1\). There are constants \(c,\rho>0\) such that, in every sufficiently large dyad \((X,2X]\), at least a fraction \(\rho\) of its primes have the following property. For \(n=\lceil\log_2p\rceil\) there are at least \(cn\) distinct generators \(y\) of one exact order \(q>p^{1-\eta}\), each with at most \(p^\delta\) binary endpoints in its original \(n\) sites. For every one of these generators, every \(F\in\mathcal F\) and every nonzero specialization,
\[
  \operatorname{span} F(T^a)\le c\,p^{1/(r(F)+1)}
       \quad\Longrightarrow\quad F(y^a)\ne0
                       \quad\text{at every coefficient reduction}.       \tag{1}
\]
The exponent is governed by the number of independent exponent differences. In particular every signed return on at most \(k\) sites can be excluded through span \(c_kp^{1/k}\), for fixed \(k\), while the original binary support stays below \(p^\delta\). The constants in (1) can depend on the list and on \(\delta,\eta\). The critical span uses a linear subset of the original packet. At spans \(o((X/\ln X)^{1/(r(F)+1)})\) the entire packet survives at all but a vanishing fraction of dyadic primes.

## Counting tests by the dimension of their exponents

For any \(M\ge1\), the number of distinct nonzero specializations of \(F\) of span at most \(M\), normalized by translation of the least exponent to zero, is
\[
                          O_F((1+M)^{r(F)}).                              \tag{2}
\]
Indeed stratify by which values \(u\cdot a\) coincide. There are finitely many partitions of \(S\). On each stratum the combined coefficients are fixed, so discard the classes whose sum is zero. Fix a surviving exponent as anchor. The exponent differences of the surviving classes belong to a rational space of linear forms in \(a\) of rank at most \(r(F)\). Choose an independent sublist spanning this space. Each of its values is an integer in \([-M,M]\), and together they determine every surviving difference. This includes strata with cancellations far outside the surviving span. For a monomial the specialization is always nonzero at nonzero residues outside a finite set of primes.

Multiply the coefficients of \(F\) by one fixed common integral denominator and take the product of the conjugate Laurent polynomials over all embeddings of a coefficient field. Denote the resulting integer Laurent polynomial by \(G\). Its specialization is nonzero exactly when the original specialization is nonzero, since conjugation preserves the coefficient sums on each stratum. Normalized univariate specializations of \(G\) arising from (2) still number \(O_F((1+M)^{r(F)})\). Their one-norm is bounded in terms of \(F\), and their spans are at most \([K_F:\mathbb Q]M\), where \(K_F\) is the chosen coefficient field. Any hit at any coefficient reduction implies a hit of \(G\).

## From native avoidance to the critical prime-field span

Use the [native sparse-relation exclusion and same-order construction](slow-binary-multipliers-without-sparse-relations-of-any-native-width.md). Choose the arity and coefficient bound to dominate every \(G\) above, including coefficients combined on specialization. That result supplies a fixed finite list of nontorsion units \(\beta\) avoiding all these nonzero integer relations at every native span. Their measures may be prescribed sufficiently small for \(\delta\). There are fixed \(a,\rho_0,\kappa>0\) such that at least \(\rho_0\) of the dyadic primes have a listed reduction \(z\) of order \(q>p^{1-\eta}\), with at least \(\kappa n\) different integers \(b\le an\) giving distinct same-order roots \(y\) of \(y^b=z\) with at most \(p^\delta\) original endpoints. These \(b\) give full-degree radicals of \(\beta\). In detail, they can be restricted to \((b,(p-1)I)=1\), where \(I\) includes the finitely many unit-lattice contents. Then the relative norm forces \(T^b-\beta\) irreducible over \(\mathbb Q(\beta)\). The first \(b\) powers of a radical are a basis over that field. Separating any tested polynomial into its exponent classes modulo \(b\) preserves the arity and coefficient bounds on each nonempty lane. Consequently no native radical of this full degree is a zero of any nonzero specialization. This is the point where sparse-free native powers are used.

Write \(P_\beta\) for the minimal polynomial of the seed, \(d_\beta=\deg P_\beta\) and \(H_\beta=\ln M(\beta)\). For each allowed \(b\), a normalized specialization \(W\) from the coefficient norm has nonzero integer resultant with \(P_\beta(T^b)\), with
\[
  \ln |\operatorname{Res}(P_\beta(T^b),W)|
     \le b\,d_\beta\ln\|W\|_1+\deg(W) H_\beta \ll_{\beta,F} n+M.
\]
Each dyadic prime at which any such radical hits \(W\) divides this integer. The number of **pairs** \((p,b)\) at which there is at least one extra hit, summed over the fixed list of seeds and all \(O(\ln X)\) eligible candidate denominators, is therefore
\[
             O_{\mathcal F,\beta}\!\left(
              \sum_{F\in\mathcal F,\ r(F)\ge1}
                   [M_F^{r(F)+1}+M_F^{r(F)}\ln X]\right),               \tag{3}
\]
where \(M_F\ge1\) is the span assigned to each template. The prime count is taken after normalization of each test, so a shift of its entire support costs nothing. No factor counting the \(b d_\beta\) conjugates is needed.

Set \(M_F=c_0 X^{1/(r(F)+1)}\). A positive lower fraction of the dyadic primes has at least \(\kappa n\) initial denominators. A prime losing half that many must contribute \(\gg\ln X\) bad pairs. By (3) the relative frequency of these primes is at most \(C\sum_F c_0^{r(F)+1}+o(1)\). Choose \(c_0\) after fixing the list of seeds so this is less than \(\rho_0/2\), and reduce the final constant to replace \(X\) by \(p\). This proves (1). Taking the smaller stated little-oh spans makes (3) \(o(X/\ln X)\), so that even one lost denominator then costs a vanishing fraction of primes. To cover every \(k\)-term signed word use all the finitely many signs at each arity \(1\le j\le k\), normalizing at one occupied site. Each template has \(j-1\) independent differences.

At the [designated split prime \(p_n\)](reading-the-logarithmic-measure-from-subset-sums-on-half-the-sites.md#an-equivalent-question-in-one-finite-cyclic-group-per-width), there is a different conclusion without deletions. For one fixed listed seed and \(b\le an\) coprime to its content, all the slow \(b d_\beta\) native roots reduce to distinct elements of order \(>2n^2\), also distinctly across \(b\). The prime splits every \(T^e-1\), \(e\le2n^2\), so \(\ln p_n\ge\ln\operatorname{lcm}(1,\ldots,2n^2)=(2+o(1))n^2\). For each \(F\), the same resultant is smaller than \(p_n\) whenever
\[
       [K_F:\mathbb Q]\,\operatorname{span} F(T^a)\,H_\beta
                           \le\ln p_n-C_{\beta,\mathcal F} n.
\]
Thus the designated prime permits all these tests on all \(\gg n^2\) roots at once. The power-of-\(p\) estimate (1) concerns ordinary natural-width primes.

## Why the full multiplicative orbit cannot be excluded

The three-term template \(F(X,Y)=X+Y-1\) gives a restriction even without formal identities. For a subgroup \(H\subset\mathbb F_p^\times\) of order \(q\),
\[
    \#\{(u,v)\in H^2:u+v=1\}=\frac{q^2}{p}+O(\sqrt p).
\]
Write its indicator as the average of the characters trivial on \(H\), extending also the trivial character by zero at the origin. The trivial pair contributes \((p-2)/[(p-1)/q]^2\); every other Jacobi sum has modulus at most \(\sqrt p\). For example, the bound follows from the quotient of Gauss sums when both characters and their product are nontrivial, and otherwise the absolute value is at most one. Hence for \(q/p^{3/4}\to\infty\) there are many hits with distinct \(u,v\); neither can equal 1. Every generator of \(H\) realizes them by two distinct nonzero exponents below \(q\). The long intervals in (1) are genuine finite-prime avoidance, and the entire orbit would impose a false condition.

## An unconditional packet with a fourteen-site witness at its original width

Put \(H_\triangle=\ln(1.255433866\ldots)\), the two-variable Boyd–Mossinghoff logarithmic measure. For every \(2H_\triangle<\delta\ln2<\ln2\) there are \(c,\epsilon,\rho>0\) such that at least a fraction \(\rho\) of the primes in every sufficiently large dyad have a set of at least \(cn\) distinct generators of one order \(q>p^{1/2+\epsilon}\) with all three properties below.

* Each generator has at most \(p^\delta\) endpoints at \(n=\lceil\log_2p\rceil\).
* For each \(2\le j\le9\), none has a signed return with \(j\) distinct occupied sites of span at most \(cp^{1/j}\).
* Every generator has an indecomposable fourteen-site return inside its first \(n\) sites. For one generator the gcd of the occupied exponent differences is one.

Fix a nontorsion unit \(\beta\) in the [squared Boyd–Mossinghoff construction](which-squares-of-the-boyd-mossinghoff-roots-survive-deleting-sparse-returns.md) with \(H_\beta<\delta\ln2\). Such a fixed choice exists because the primitive hosts on those parity slopes have log measure tending to \(H_\triangle\), and squaring increases the log measure of any factor root by at most twofold. The construction excludes every signed return with at most nine distinct sites at every native span and gives a fixed fourteen-site return \(V\) of spacing one. Write \(w\) for its span.

Let \(d=[\mathbb Q(\beta):\mathbb Q]\). The prime ideal theorem supplies \((1+o(1))X/\ln X\) degree-one pairs \((p,z)\) in the dyad, away from the fixed discriminant. Those of order at most \(\sqrt{2X}\) number at most
\[
  \frac{1}{\ln X}\sum_{j\le\sqrt{2X}}\ln |N(\beta^j-1)|
       \le (H_\beta+o(1))X/\ln X .
\]
Each distinct root at a given prime contributes a separate degree-one prime ideal. Since \(H_\beta<1\) and there are at most \(d\) roots per prime, a positive lower fraction has a root of order \(>\sqrt{2X}\). For sufficiently small fixed \(\epsilon>0\), removing primes with a divisor of \(p-1\) in \((\sqrt{2X},(2X)^{1/2+\epsilon}]\) costs less than half this fraction. Indeed Ford's shifted-prime bound with \(x=3X\), \(y=\sqrt{2X}\), \(z=(2X)^{1/2+\epsilon}\), and his integer divisor estimate with \(\ln(z/y)/\ln y=2\epsilon\), give an upper relative frequency tending to zero as \(\epsilon\downarrow0\) after taking the dyadic limsup. [Ford, Theorems 6 and 1(v)](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf)

Choose \(a>0\) small with \(aw<1\). For a fixed unit, the archimedean embedding box gives \(\ln |S_t(\beta)|\le tH_\beta+O_\beta(\ln(2t))\) at every width \(t\). Splitting the original word into \(b\le an\) lanes therefore bounds its log support at every root of \(T^b-z\) by \(nH_\beta+O_\beta(b\ln(2+n/b))<\delta\ln p\), on taking \(a\) smaller. The fixed small-prime sieve used above retains a positive fraction of the high-order primes with \(\gg n\) integers \(b\le an\) coprime to \((p-1)I\). Their unique \(b\)-th roots of \(z\) have the same order as \(z\), and are distinct since \(an<q\). The full native basis on each such \(b\) preserves the absence of signed words with at most nine sites, by examining a nonempty lane.

Apply (3) only to signed words on distinct sites. There are \(O_j(M_j^{j-1})\) normalized tests at span \(M_j=c_0X^{1/j}\). To retain \(z\) itself as well, charge separately the tests at \(b=1\). Their bad primes number \(O_\beta(\sum_{j=2}^9 (1+M_j)^{j}/\ln X)\) by the same resultant bound at this one denominator. Taking \(c_0\) small pays both this deletion and the earlier loss of half the packet. On the resulting primes \(V(T^b)\), shifted to start at zero, occupies fourteen sites of span \(bw<n\) at each retained mark. A proper zero subsum would split it into two returns, one with at most seven sites, contrary to the exclusion already proved. For \(b=1\) the spacing of \(V\) stays one. This construction uses an individual fixed source after choosing \(\delta\). The gain \(\epsilon\) in the common order can depend on that choice.

At the original width the gcd of the spacings of **all** indecomposable returns equals \(b\) at each retained generator. Indeed the same fixed-source embedding box bounds the number of ternary endpoints on the \(b\) independent lanes by \(\exp(nH_\beta+O_\beta(b\ln(2+n/b)))\). Choose \(a\) small enough for this to be at most \(2^{\delta n}\). For each nonzero native ternary endpoint choose one representative word. Its norm has logarithm \(O_\beta(n\ln n)\), so across both possible widths and all \(b\le an\) the number of additional bad dyadic primes is at most \(X^{\delta+o(1)}\). At every remaining mark all signed zeros therefore agree with their characteristic-zero counterparts, and every indecomposable return is on one lane. Its spacing is divisible by \(b\), while the fourteen-site witness has spacing exactly \(b\). This proves simultaneous realization of \(\gg n\) distinct splitting strides at a single exact order. [Definition of the finite splitting stride](the-prime-mean-at-one-prescribed-binary-splitting-stride.md)

For an example below the threshold \(\delta=1/2\), let \(\lambda=1.1762808\ldots\) be Lehmer's Salem number and take any \(\ln\lambda<\delta\ln2<\ln2\). The same conclusions hold with least arity **exactly five** and all five-site shapes classified through span \(cp^{1/5}\). More generally, the sieve (3) can skip words which vanish natively, as such identities already hold at all reductions. Sieve through \(cp^{1/j}\) at each \(2\le j\le5\), retaining \(b=1\) separately as above. The resulting marks have every native signed return in that range and no others. At \(\lambda\) the five-term catalogue has exactly six words up to overall sign and translation, including \(1-T^5-T^6-T^7+T^{12}\), and there are no shorter returns. At a full-degree \(b\)-th root every five-site return is contained in one lane since each occupied lane would itself need at least five sites. Hence the entire prime-field five-site list through \(cp^{1/5}\) consists exactly of the translates, overall signs and \(b\)-fold dilations of those six words that fit the span. Taking \(a\) small enough fits all six inside the original word. The displayed word has spacing one before dilation, so the preceding argument again gives the exact finite splitting stride \(b\) simultaneously across the packet. [Enumeration of the six normalized five-term returns](the-first-zeros-of-the-even-return-polynomial-at-high-order-multipliers.md)
