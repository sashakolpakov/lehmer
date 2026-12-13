# How evenly the short powers of a slow multiplier sample boxes

Let \(n=\lceil\log_2p\rceil\) and let \(Y\) be the number of binary subset sums of \(1,y,\ldots,y^{n-1}\) in \(\mathbb F_p\). Suppose \(\operatorname{ord}_p(y)>p^{1/3}\). On a single density-one set of primes, every sequence of such marks with \(\ln Y=o(\ln p)\) satisfies the following.

* For every fixed dimension \(k\), simultaneously for all strides \(1\le a\le p^{o(1)}\), the \(p\) points
  \[
        t\longmapsto \big([t]_p,[ty^a]_p,\ldots,[ty^{(k-1)a}]_p\big)/p,
               \qquad t\in\mathbb F_p,
  \]
  count every axis-parallel box in the unit cube with absolute error \(p^{o(1)}\) from \(p\) times its volume. Here \([\cdot]_p\) is the representative from zero to \(p-1\). This includes simultaneous interval tests on \(ty^{ja}\) imposed only for \(t\) in a prescribed interval.
* Every nonzero integer vector satisfying \(\sum_{j<k}h_jy^{aj}=0\bmod p\) obeys \(\prod_{j<k}\max(1,|h_j|)\ge p^{1-o(1)}\). The vector \((p,0,\ldots,0)\) gives upper bound \(p\). Thus this tests denominators and numerators of very different sizes, as well as relations with roughly equal coefficients.
* A dimension \(d_*(p,y)\to\infty\) is available for the product bound, simultaneously at every \(k\le d_*\) and every such stride. The box bound holds whenever also \(k\ln\ln p=o(\ln p)\). No empty box at these strides has volume above \(p^{-1+o(1)}\) in any dimension up to \(d_*\), and each box of volume at most \(1/p\) contains at most \(p^{o(1)}\) points. One can take \(d_*\) to be the least degree of a positive power of a single marked native unit.

The statements with a subpower upper bound apply along any sequence of parameters meeting it, on the same prime set. For example, if a fixed dimension gives normalized box discrepancy \(\ge p^{-1+\epsilon}\) at a subpower stride, the support at the original multiplier has size at least \(p^{\delta(k,\epsilon)}\) on these primes. Unlike an estimate averaged over multipliers, this tests the same mark whose subset sums are small. The size of the guaranteed dimension relative to the full logarithmic word remains an obstacle.

## A direct two-coordinate obstruction from the returning words

There is a separate estimate using just the measured fair collision probability \(u=\Pr(W(y)=0)\), where \(W\) is the difference of two independent fair binary words. Put \(E=-\ln u\le\ln Y\), and write \(|v|_p\) for the absolute least residue. At a density-one set of primes, simultaneously for every nonzero \(y\), every \(1\le a\le p\) with \(y^a\ne\pm1\), and \(1\le b<p\),
\[
                   b|b y^a|_p\ \gg\ \frac{p e^{-E}}{(1+a)^2(\ln p)^{C}}
                                                                  \tag{1}
\]
with absolute constants. In particular each partial quotient of the finite continued fraction of \([y^a]_p/p\) is \(O(e^E(1+a)^2(\ln p)^C)\). If \(b=q_i<p\) is a convergent denominator with successor \(q_{i+1}\), the convergent inequality gives \(b|b y^a|_p\le p q_i/q_{i+1}\); the corresponding partial quotient is at most \(q_{i+1}/q_i\). For subpower support and stride every partial quotient is subpower.

Here is the weighted prime count for (1). Work on \(X<p\le2X\), \(L=\ln X\), with each of the at most two possible widths fixed in turn. Trim both ends of a nonzero signed tape \(W\) and normalize its leading sign. The resulting monic polynomial \(P\) has unit constant coefficient and \(\ln M(P)\le\frac12\ln n\), by Parseval and Jensen. If \(h,b\) are nonzero integers with \(|h|\ne |b|\), then \(b\alpha^j+h\ne0\) at every root \(\alpha\) of \(P\), since \(\alpha^j\) is an algebraic unit and \(-h/b\) is not a rational unit. Thus the nonzero integer resultant of \(P\) and \(bT^j+h\) has logarithmic absolute value at most \(n\ln(|h|+|b|)+j(\ln n)/2\). A hit \(b y^j+h=0\bmod p\) together with \(W(y)=0\) makes \(p\) divide this resultant. Monomial tapes have no nonzero root.

For \(1\le j\le K\) and \(1\le |hb|\le R\), there are \(O(KR\ln(2R))\) tests. For \(K,R\le4X\), summing their dyadic prime-divisor counts for one tape costs \(O(RK^2(1+L)^3)\). Average over the tape. At each dyadic prime with any eligible pair, select a pair \((y,j)\) with maximal \(u\) among those admitting a test. Its nonidentical-word collision contributes \(u-2^{-n}\) to this prime count. Markov's inequality gives \(u-2^{-n}\ll RK^2 L^{12}/X\) at all but \(O(X/L^9)\) primes for each pair of dyadic bounds. Sum over \(O(L^2)\) choices and restore \(2^{-n}\le1/p\). Taking bounds just above \(a\) and \(b|b y^a|_p\) proves (1); products greater than \(2X\) already satisfy it. The argument requires no algebraic label for \(y\). [Fixed rational pair resultant](../../solved-conjectures/research/lehmer-mahler-measure/weighted-binary-collisions-at-two-rationally-related-multipliers.md)

## All dimensions at once

Write \(e=-\ln\max_z\Pr(\sum_{j<n}\epsilon_jy^j=z)\le E\) and \(r=\max(1,\lceil e\rceil)\). The inverse theorem at the original word width gives a nontorsion unit \(\alpha\) reducing to \(y\), with degree \(d\ll r/\ln(2+L/r)\) and \(H=\ln M(\alpha)\ll r/L\), whenever \(r/L\) is sufficiently small. For each dyadic \(r\)-value (or each integer \(r\)) the possible minimal polynomials are on a common list of size at most \(\exp(CB_r)\), where
\[
               B_r=1+\frac{r^2}{L\ln(2+L/r)}.
\]
Increasing \(C\) handles both possible word widths. These are the source and the counting bound already used for relations with coefficients of bounded maximum size. [Inverse theorem and catalogue at the measured energy](../../solved-conjectures/research/lehmer-mahler-measure/the-least-coefficient-height-of-a-relation-at-a-slow-binary-multiplier.md#all-shorter-coefficient-lists-at-once)

For \(k\le[\mathbb Q(\alpha^a):\mathbb Q]\), a nonzero integer vector \(\mathbf h\) defines a nonzero integer norm for \(\sum_{i<k}h_i\alpha^{ai}\). Its log absolute value is at most
\[
     d\ln(k\|\mathbf h\|_\infty)+a(k-1)H.
\]
This norm detects a modular relation at any reducing root of the minimal polynomial, including at primes dividing its discriminant. For \(k,d=O(L)\) and \(\|\mathbf h\|_\infty\le 2X\), one nonzero norm has \(O((1+L)^2(1+a))\) dyadic prime divisors. All bounds below will hold simultaneously for every index \(k\le[\mathbb Q(\alpha^a):\mathbb Q]\) and every chosen possible source.

Put \(R(\mathbf h)=\prod_{i<k}\max(1,|h_i|)\). The number of integer vectors with \(R(\mathbf h)\le U\le 2X\) is at most \(U\exp[Ck\ln(2+L/k)]\). Indeed use \(\mathbf1_{R\le U}\le(U/R)^{1+k/L}\), then \(\sum_{z\in\mathbb Z}\max(1,|z|)^{-1-k/L}\le3+2L/k\) and \(U^{k/L}\le e^{2k}\). Over all list members and \(a\le K\), summing the prime-divisor counts therefore costs at most
\[
       U\exp[CB_r+Ck\ln(2+L/k)]K^2(1+L)^C.
\]
Apply this with \(\ln U=L-C'B_r-C'k\ln(2+L/k)-2\ln K-C'\ln(2L)\), taking \(C'\) sufficiently large. If \(U<1\) there are no tests. Otherwise the number of primes hit is \(O(X/L^6)\). Summing over integer \(r,k=O(L)\) and dyadic \(K\le4X\) removes \(O(X/L^3)\) primes and proves the stated product bound. It is the Zaremba index of the model point set. [Definition of the Zaremba index](https://www.math.unipd.it/~alvise/PHD_2024/LEZIONI/MONTECARLO/PDF_MONTECARLO/DICK_Lattice%20Rules.pdf#page=58)

For the box bound, expand each interval indicator on the grid \(\mathbb F_p/p\) in its discrete Fourier series, normalized to use the probability measure on the grid. Its coefficients have magnitude at most \(1/\max(1,|h|)\) for \(-p/2<h<p/2\), by the finite geometric sum. Its zero coefficient differs from the real interval length by at most \(1/p\). Orthogonality in \(t\) therefore bounds the normalized discrepancy by \(k/p\) plus
\[
    \sum_{\substack{\mathbf h\ne0,\ \|\mathbf h\|_\infty<p/2\\
                      \sum h_i y^{ai}=0\bmod p}}rac{1}{R(\mathbf h)} .
\]
Unlike the product threshold, this sum counts relations of every height on the grid. For each list member and each \(a\le K\) of suitable degree, majorize the indicator by divisibility of the nonzero norm above. Summing norms' prime-divisor counts with these weights costs at most \(\exp(CB_r) K^2(1+L)^C(C L)^k\) over dyadic primes, as \(\sum_{|h|\le X}\max(1,|h|)^{-1}\le C L\). At a prime this majorant dominates every reducing root at once. Markov and the same union over \(r,k,K\) give
\[
   \left|\#\{t:z(t)\in I\}-p\operatorname{vol}(I)\right|
           \le \exp(CB_r)(1+a)^2(1+L)^C(C L)^k
\]
outside \(O(X/L^2)\) primes. All intervals may be chosen after the prime, stride and multiplier are known.

Finally \(d_*=\min_{m\ge1}[\mathbb Q(\alpha^m):\mathbb Q]\) tends to infinity if \(r=o(L)\). For a minimizing \(m\), put \(F=\mathbb Q(\alpha^m)\). The relative norm of \(\alpha\) over \(F\) is a nontorsion unit of degree at most \(d_*\) and log Mahler measure at most \(H\): its \(m\)-th power is \((\alpha^m)^{d/d_*}\), and the absolute logarithmic height bound for the norm gives this measure comparison. Bounded degree and \(H\to0\) would contradict Northcott finiteness. Now \(B_r=o(L)\), \(d_*\le d=o(L)\), and \(k\ln(2+L/k)=o(L)\) uniformly for \(k\le d_*\). Substitution proves all three assertions. The projections can be sharply equidistributed while full-length binary sums remain small; an estimate at dimension comparable to the word length would be needed to force an absolute positive growth rate by this route. [Least-power-degree argument](how-many-sparse-prime-sums-can-lie-in-one-short-progression.md)

## Occupying boxes up to the least power degree

The preceding interval Fourier bound paid a factor \(CL\) per coordinate. For an occupancy test, let \(f_s(u)=(1-\|u\|/s)_+\) on the circle with \(0<s\le1/2\). Its mean is \(s\); its Fourier coefficients are nonnegative, sum to one and obey \(\widehat f_s(h)\le1/(\pi^2 s h^2)\) for \(h\ne0\). Translations preserve their magnitudes. Thus any product of such translated tents, with constant factors one also allowed, has total Fourier coefficient magnitude one. [Fourier coefficients of the circle tent](common-dilations-of-logarithmic-power-segments-into-shrinking-intervals.md#a-compactly-supported-test-for-the-entire-segment)

Take a box of volume at least \(1/p\) with side lengths \(\ell_i\). Below each side choose a concentric tent of dyadic radius in \((\ell_i/4,\ell_i/2]\). Its product is supported in the box, with integral at least \(4^{-k}\operatorname{vol}(I)\). Above each side of length at most \(1/4\) choose twice a concentric tent with dyadic radius in \([\ell_i,2\ell_i)\), and above larger sides use the constant one. Their product majorizes the indicator, has integral at most \(4^k\operatorname{vol}(I)\) and Fourier norm at most \(2^k\).

For the underlying unmultiplied tents all radii exceed \(1/(8X)\), so the Fourier weight beyond \(\|\mathbf h\|_\infty>X^5\) is \(O(kX^{-4})\). The negative base-two logarithms of the nonconstant radii have sum at most \(L/\ln2+O(k+1)\). Allowing a constant in each coordinate multiplies the shape count by at most \(2^k\). Stars and bars therefore bounds the number of dyadic radius lists by \(\exp[Ck\ln(2+L/k)]\). For each shape the total Fourier weight is one. Apply the preceding nonzero norm bound to \(\|\mathbf h\|_\infty\le X^5\), with the same \(O((1+L)^2(1+a))\) bound on dyadic prime divisors. Summation over shapes, primes, labels and strides, followed by the same Markov bound, gives absolute normalized integration error at most
\[
      X^{-1}\exp\{CB_r+Ck\ln(2+L/k)\}(1+a)^2(1+L)^C
\]
for every untranslated or translated product of the chosen shapes at these primes. For \(k=o(L)\), \(r=o(L)\), and \(a=p^{o(1)}\), the point count thus lies between \(4^{-k}p\operatorname{vol}(I)-p^{o(1)}\) and \(4^kp\operatorname{vol}(I)+p^{o(1)}\). Every box of volume greater than \(p^{-1+\epsilon}\) is occupied, for each fixed \(\epsilon>0\). A box smaller than \(1/p\) can be enlarged to this volume and hence contains at most \(p^{o(1)}\) points. The test does not depend on its center.

The dimension range itself has a bound in terms of the measured energy. Dobrowolski applied to the nontorsion relative norm of log Mahler measure at most \(H\ll r/L\) gives \(d_*\ge\exp[c(L/r)^{1/3}\ln(2+L/r)]\) for sufficiently small \(r/L\), after decreasing \(c>0\). This holds independently of the original degree and stride. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

## A proof using two independent returning polynomials

The fixed-dimension result and an explicit growing dimension range also follow without the inverse theorem or any source catalogue. Let \(\eta_k=c[\ln\ln(5k)/\ln(2k)]^3\) for \(k\ge2\), with \(c>0\) small enough for Dobrowolski's bound in degrees below \(k\). Write \(I(s)=\tfrac12[(1+v)\ln(1+v)+(1-v)\ln(1-v)]\) with \(v=\sqrt{1-e^{-2s}}\). This function increases from zero to \(\ln2\), with \(I(s)\sim s\) at zero. For every \(k=O(L)\) such that
\[
                        2E\le n I(\eta_k)-C_0\ln(2L),
\]
the preceding product, box and tent bounds hold with the catalogue cost \(CB_r\) replaced by \(2E\). Here \(C_0\) is sufficiently large and absolute. In particular one can use all \(k\le n\) through \(\exp[c'(n/(E+\ln(2n)))^{1/3}\ln(2+n/(E+\ln(2n)))]\) in the slow regime after decreasing \(c'\). The finite-width native input is that the fair word evaluated at a unit of positive log Mahler measure \(s\) has largest atom at most \(e^{-n I(s)}\); this also bounds its collision probability. [Native binary word bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Sample two independent fair difference words. Ignore pairs with an identically zero word, which cost at most \(2\cdot2^{-n}\) in probability. Normalize the nonzero words as above, call them \(U,V\), and take their monic gcd \(G\) over the rationals. If \(U(y)=V(y)=0\bmod p\) but \(G(y)\ne0\bmod p\), then \(p\) divides the nonzero resultant of \(U/G\) and \(V/G\). All their complex roots have modulus below two by leading-term dominance for signed words, so the resultant has log absolute value at most \(n^2\ln4\). The sum over dyadic primes of the probabilities of this divisibility is therefore \(O(n^2/L)\). Markov makes the probability at most \(L^{10}/p\) at all but \(O(X/L^8)\) primes, simultaneously for all candidate marks and both widths.

Conditional on a nonzero first word, each of its at most \(n\) roots \(\alpha\) that is nontorsion and has least power degree below \(k\) has \(\ln M(\alpha)\ge\eta_k\): use the relative norm to a least power field as above. The unconditional probability in the second word that it vanishes at any of these roots is at most \(n e^{-n I(\eta_k)}\). At the primes and energies specified, at least \(u^2/2\) of the original pair probability thus consists of simultaneous returns for which \(G(y)=0\bmod p\) and all its nontorsion roots have least power degree at least \(k\). A cyclotomic factor of degree below \(n\) cannot account for this modular root: its order \(s\) satisfies \(s\le2\varphi(s)^2<2n^2\) while \(\operatorname{ord}_p(y)>p^{1/3}\). Thus the marked gcd has at least one usable irreducible factor.

To repeat each weighted norm count, for one selected pair use its at most \(n\) gcd factors whose roots have least power degree at least \(k\). They have degree at most \(n\) and log Mahler measure at most \((\ln n)/2\). For a nonzero dual vector in the respective test family the sum of the prime-divisor majorants for these factors is at least one whenever the selected mark and its stride give a relation and the above good pair event holds. This applies term by term also to the nonnegative Fourier magnitudes. Averaging the factor majorants over the pair therefore bounds the observed test weight times \(u^2/2\). Their total over dyadic primes obeys exactly the earlier estimates with a polynomial cost in \(L\) for the degrees, factors and measures, independent of the marked generator. Markov, then division by \(u^2/2\), gives the claimed \(e^{2E}\) cost. For the product bound sort the possible values of \(R(\mathbf h)\le2X\) into dyadic bins before applying Markov, so that this operation also holds at the observed \(E\). There are only \(O(L)\) extra bins. All exceptional sets can again be taken of size \(O(X/L^2)\) by increasing the absolute power of \(1+L\).

## Where the projections become sparse

The converse uses only the finite binary fibers and holds at every prime. Keep the measured exponent \(e=-\ln\max_z\Pr(\sum_{j<n}\epsilon_j y^j=z)\). Choose any \(m\) distinct sites in the original word, and let \(z(t)\) record the corresponding \(m\) coordinates \([ty^j]_p/p\) on the real torus. For integers \(1\le M\le m\) and \(1\le w\le M\) satisfying
\[
                         \sum_{j=0}^{w}{M\choose j}>\exp(e),
\]
all these points lie on one **connected** subtorus of dimension \(M-1\). It is cut out by \(m-M+1\) independent integral characters with coefficients in \(\{-1,0,1\}\), at most \(2w\) nonzero in each.

Indeed dropping coordinates from the full binary word can only increase the largest atom, by convolution with independent bits. On any surviving mask of \(l\ge M\) sites a largest fiber is then a binary code of size at least \(2^l\exp(-e)\). If its minimum Hamming distance exceeded \(2w\), the radius-\(w\) balls around its words would be disjoint and would occupy more than \(2^l\) strings. The difference of two close distinct words is a signed character annihilating the selected rank-one orbit. Select one of its nonzero sites as pivot, erase that site alone, and repeat until \(M-1\) sites remain. The pivot minor is upper triangular with diagonal entries \(\pm1\); the freely chosen remaining torus coordinates determine the pivots uniquely by back substitution. This proves the dimension and connectivity assertions. If \(M/(1+e)\to\infty\), one can take \(w\ll1+e/\ln(M/(1+e))\) by \({M\choose w}\ge(M/w)^w\).

Even one such character of support \(s\) gives ordinary normalized box discrepancy at least \((1+2\pi)^{-s}\). Its complex exponential has orbit mean one and Haar mean zero. Write each active one-variable factor as its value at zero plus the integral of its derivative against \(\mathbf1_{[v,1)}\). Expanding the product bounds its integration error by \((1+2\pi)^s\) times box discrepancy. In particular let \(m=\lfloor e/\ln2\rfloor+1\). At every stride \(a\) with \((m-1)a<n\), the first \(m\) powers of \(y^a\) have a signed relation, since \(2^m>e^e\). Their Zaremba index is exactly one. Their normalized discrepancy is at least \((1+2\pi)^{-m}\), which is \(p^{-o(1)}\) in the slow regime. The near-optimal equidistribution of the low-dimensional projections and the sharp deterioration at a sublinear dimension occur at the same original mark.
