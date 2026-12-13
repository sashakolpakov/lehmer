# How many near-unit conjugates a nearly squared binary support can have

At an odd prime \(p\) put \(q=\ln p\), \(n=2\lceil(\log_2p)/2\rceil\), \(U=S_n(x)\) and \(V=S_n(x^2)\), where \(S_n\) uses each of the first \(n\) powers once with a bit in \(\{0,1\}\). Write
\[
                  D=\ln(|U|^2/|V|).
\]
Fix \(B>0,\ 0<\rho\le1\). Consider any strict increase \(|V|>|U|\) with \(D\le B\ln m\) for some \(2\le m\le n\). At every sufficiently large prime the original binary partition lifts exactly to a unique monic irreducible nontorsion unit polynomial \(P\) in the degree and height range specified below. Let \(d=\deg P\), \(r_i=|z_i|\) at the \(d\) conjugate roots \(z_i\), and \(H=\ln M(P)\). If
\[
                \#\{i:|\ln r_i|\le 1/m\}\ \ge\ \rho d ,
\]
then, with an absolute implied constant,
\[
            d\ll (1+B/\rho)^2\,\ln^2(2+B/\rho).                       \tag{1}
\]
Consequently there are only \(O_{B,\rho}(1)\) such multipliers at each prime. Also \(|U|\ge p^{c(B,\rho)}\) for a positive constant independent of \(p,x,m\). This includes every recovered Salem polynomial, with a single absolute \(\rho\), since \(d-2\) of its roots lie on the unit circle. For example, in the Salem class the condition \(|V|\ge |U|^2/n^B\) suffices for the count among strict increases. An arbitrarily chosen polynomial that merely vanishes at the residue need not be its recovered label.

## Passing from the original bits to an integral volume

The exact binary lift holds in the wider range \(D\le c_0q/\ln(2q)\) for a sufficiently small absolute \(c_0>0\). In the two projections of the same square, the first is \(U=A+xA\), the second \(V=A+x^nA\), with \(A=S_{n/2}(x^2)\). In particular \(D\ge 2\ln(|U|/|A|)\ge 2\ln(3/2)>0\) by Cauchy–Davenport, since a strict increase implies \(U\ne\mathbb F_p\). The mixed-doubling bound for these two summands and polynomial growth for images of a binary cube give an absolute \(C\) with \(R=\lceil CD\rceil\) such that
\[
                  |kU|\le k^R|U|\qquad(k\in\mathbb Z_{\ge1}) .         \tag{2}
\]
This finite-group inequality holds at any support size. Take \(w=q/(16R)\), \(L=\lceil6e^w\sqrt{\ln(2n)}\rceil\). Since \(|V|\le p\), we have \(\ln|U|\le(q+D)/2\). By (2),
\[
           \ln |LU|\le(q+D)/2+q/16+O(R\ln\ln(3n))<q
\]
for all sufficiently large \(p\). The digit cube inverse therefore gives an integer \(j\le16R\) and a primitive polynomial \(G\) marked at \(x\), with nonzero endpoints, \(1\le\deg G\le j\), and
\[
            (n-2j-1)\ln M(G)+wj\le q .
\]
Indeed \(n\ge4\lfloor q/w\rfloor+6\) and \(w\ge4\) in this range. Since \(n\ln2\ge q\) and \(wj>(2j+1)\ln2\), we obtain \(M(G)<2\), so both endpoint coefficients are units. Take a monic irreducible marked factor \(P\). For a binary difference \(W\) with nonzero native value at \(z_1\), the log of its absolute norm is at most
\[
       (n-1)H+d\ln n\le q-wj+2j\ln2+d\ln n<q .
\]
Here \(d\le j\) and \(c_0\) ensures \(w>2\ln2+\ln n\). Agreement in the field at \(x\) thus gives native agreement, and the reverse implication is monic division. If \(P\) were cyclotomic, native support could only decrease under squaring, contradicting the strict increase. The same reasoning precludes a quadratic field degree drop, since independent even and odd lanes would then give \(Y_n(z_1)=Y_{n/2}(z_1^2)^2\ge Y_n(z_1^2)\), with \(Y_j=|S_j|\) in characteristic zero.

Two distinct such labels of degrees at most \(16R\) and measures below two cannot share \(x\). For their product of degree \(b\le32R\), the discriminant has absolute value at most \(b^b4^{2(b-1)}\) by the Vandermonde row bound, and it contains the square of their resultant. Choosing \(c_0\) small gives resultant modulus below \(p\). This proves uniqueness and exact lifting at all primes throughout the stated wider range. [Finite-group growth at all digit caps](how-the-first-projection-controls-the-degree-at-every-prime.md#polynomial-growth-of-the-observed-binary-set) · [Digit cube inverse, equation (4)](the-digit-alphabet-needed-to-cover-every-multiplier-above-an-order-cutoff.md#a-cube-covering-bound-in-the-finite-inverse) · [Cyclotomic squaring comparison](when-one-square-increases-the-original-binary-support-past-a-fixed-power-of-the-prime.md)

Let \(F=\|P\|_1\) be the sum of the absolute values of its coefficients and take \(K=2\lceil2+F/2\rceil\). Write \(U_*=S_n(z_1)\) and \(V_*=S_n(z_1^2)\). We now know \(|U_*|=|U|\) and \(|V_*|\ge |V|\). Hence the native defect is at most \(D\), and the same mixed-doubling and polynomial growth argument gives \(|KU_*|\le K^{O(D)}|U|\) in the power order.

In the integral power basis of \(\mathbb Z[z_1]\), let \(Z\) be the image of the real box \([-1,1]^n\) under evaluation. Then \(|KU_*|\ge\operatorname{vol} Z\), with volume normalized by the power-basis lattice. Take a translate of \(Z\) containing at least \(\operatorname{vol}Z\) integral points, by averaging its translates over the basis unit cube. The translating vector can have all basis coordinates in \([0,1]\). Each such point is therefore represented by a real word of coefficient bound two. Subtract its integer remainder in the power basis, divide the difference by the monic \(P\), and round the cofactor coefficients to integers. Replacing the cofactor by its rounding changes each coefficient of the word by at most \(F/2\). The resulting words have integer coefficients of absolute value at most \(K/2\) and the same respective lattice endpoints. A common translation of the digits yields the positive cap \(K\). The native growth bound gives
\[
         \ln|U|\ \ge\ \ln\operatorname{vol}Z-O(D\ln(2+F)).             \tag{3}
\]

## What changing \(x\) to \(x^2\) costs in each embedding

Write \(s_n(r)=\sum_{j=0}^{n-1}r^j\). In embedding coordinates the first \(d\) generators of \(Z\) contain a product of real intervals and complex discs of radii \(|P'(z_i)|/(dF)\), taking one disc per complex pair. Indeed the coefficients of \(P(T)/(T-z_i)\) have absolute value at most \(F\). For \(r_i\le1\) divide from the leading end; for \(r_i\ge1\) start at the constant end. Lagrange interpolation with these radii gives coefficients of absolute value at most one, real when the input values have conjugate symmetry. Adding the \(\lfloor n/d\rfloor\) disjoint blocks of \(d\) powers multiplies the radii by \(\sum_{j<\lfloor n/d\rfloor}r_i^{dj}\). This sum is at least \(s_n(r_i)/(2d\max(1,r_i)^{2d})\), including when the last block is incomplete.

The product of all \(|P'(z_i)|\) is \(|\operatorname{disc}P|\). The embedding covolume is \(2^{-r_2}\sqrt{|\operatorname{disc}P|}\), where \(r_2\) counts conjugate pairs. Therefore a factor of \(\sqrt{|\operatorname{disc}P|}\ge1\) remains in the lower volume bound. Combining (3) with the radii above gives
\[
      \ln |U|\ \ge\ \sum_i\ln s_n(r_i)
                 -O\big(d\ln(2d)+(d+D)\ln(2+F)+dH\big).               \tag{4}
\]
For \(V\), every binary endpoint at \(z_1^2\) has \(i\)-th embedding of modulus at most \(s_n(r_i^2)\). Distinct endpoints are separated by at least one in the maximum embedding norm, since their difference has nonzero integral norm. Packing disjoint product balls of radius \(1/2\) and reducing at \(x\) gives \(|V|\le3^d\prod_i s_n(r_i^2)\). By (4), \(d\ll D\) and \(H=O(1)\), we obtain the radial estimate
\[
       \sum_{i=1}^d\ln\frac{s_n(r_i)^2}{s_n(r_i^2)}
                  \ll d\ln(2d)+D\ln(2+F).                             \tag{5}
\]
For \(b=|\ln r|\) the quotient is \(\coth(b/2)\tanh(nb/2)\), with limiting value \(n\) at \(b=0\). It is comparable, with absolute constants, to \(1+\min(n,1/b)\). This follows from the elementary bounds for \(\tanh\) near zero and away from zero. Every quotient is at least one. In particular the annular hypothesis contributes at least \(\rho d\ln m-O(d)\) on the left of (5).

## A uniform bound on the coefficients

For monic irreducible \(P\) with \(H=O(1)\), we have \(\ln(2+F)\ll\sqrt d\,\ln(2d)\), with absolute constants for the height bound above. Here is a finite proof. Reflect each \(z_i\) into the closed unit disc by \(w_i=z_i/\max(1,r_i)^2\), and put \(t=1-1/(d+1)\), \(a_j=\sum_i w_i^j\). The reflected-root discriminant estimate gives
\[
       \sum_{j\ge1}\frac{t^j}{j}|a_j|^2
        \le 2(d-1)H+d(d-1)(1-t)+d\ln(1/(1-t))
        \ll d\ln(2d).
\]
It follows by expanding the logarithm, using the nonzero integral discriminant off the diagonal and \(|w_i|\le1\) on the diagonal. For \(|v|=1\) one has \(|P(v)|=e^H\prod_i|1-\bar v w_i|\). Use \(|1-z|\le2|1-tz|/(1+t)\) on the closed disc and expand the regularized logarithm. Cauchy–Schwarz bounds the resulting mixed series \(\sum t^j|a_j|/j\) by the square root of the displayed energy times \(\sqrt{\ln(1/(1-t))}\). Thus \(\ln\max_{|v|=1}|P(v)|\le H+O(1+\sqrt d\,\ln(2d))\). The coefficient formula on the unit circle bounds \(F\) by \(d+1\) times that maximum. [Reflected roots and the discriminant inequality](../../solved-conjectures/research/lehmer-mahler-measure/separating-the-factors-of-a-short-signed-recurrence-at-a-prime.md#a-mixed-resultant-from-two-root-sets)

Dividing (5) by \(\ln m\), use \(d\ll D\le B\ln m\) to absorb \(d\ln(2d)/\ln m\) into \(O(B\ln(2d))\), including the \(O(d)\) loss from the annulus. This gives \(\rho d\ll B\sqrt d\,\ln(2d)\), which implies (1). With \(H=O(1)\), only finitely many monic integer polynomials have these bounded degrees and measures. Each has at most \(d\) field roots. Among the nontorsion members the least log measure is positive. In fact (4) and the embedding upper bound yield throughout the exact-lift range
\[
        \big|\ln|U|-(n-1)H\big|
            \ll d\ln(2n)+D\sqrt d\,\ln(2d).
\]
Use \(s_n(r)\ge\max(1,r)^{n-1}\) for the lower bound and \(s_n(r)\le n\max(1,r)^{n-1}\) for the upper. Thus the measured support determines \(H\) up to \(o(1)\) whenever \(D=o((q/\ln q)^{2/3})\), and in particular gives the uniform positive exponent in the bounded catalogue above.

## The possible loss rates for a fixed unit

Fix a nontorsion algebraic unit \(\alpha\). For any algebraic base \(z\), put \(Y_j(z)=|S_j(z)|\) in characteristic zero and \(s(z)=\lim_j j^{-1}\ln Y_j(z)\), which exists by submultiplicativity. Put \(h=\ln M(\alpha)\), let \(v\) be the number of its conjugates on the unit circle and consider even \(n\). The native defect \(D_n=2\ln Y_n(\alpha)-\ln Y_n(\alpha^2)\) satisfies the following alternatives.

* When \(s(\alpha^2)<2s(\alpha)\), the limit of \(D_n/n\) is the positive difference \(2s(\alpha)-s(\alpha^2)\).
* At equality one necessarily has \(s(\alpha)=h\) and \(s(\alpha^2)=2h\). If \(v=0\), then \(D_n=O_\alpha(1)\). If \(v>0\), then \(D_n\asymp_\alpha\ln n\).

Indeed the projection identities give \(s(\alpha^2)\le2s(\alpha)\). The volume argument in (2)–(4) applies directly to the native sets, at every even width large enough for the fixed degree. The polynomial box growth proof uses only addition, the two centrally symmetric summands and a binary cube image. In characteristic zero \(|A+\alpha A|\ge2|A|-1\), by ordering the finitely generated torsion-free additive group. There is no finite-field lifting step to perform. For fixed \(\alpha\), (4) implies
\[
           \ln Y_n(\alpha)\ge nh+v\ln n-O_\alpha(1+D_n).
\]
Packing in the embeddings also gives \(\ln Y_n(\alpha)\le nh+v\ln n+O_\alpha(1)\). The two estimates use \(\sum_i\ln s_n(r_i)=nh+v\ln n+O_\alpha(1)\), by the geometric series at each fixed radius. If \(D_n=o(n)\), division by \(n\) proves \(s(\alpha)=h\). Submultiplicativity now gives \(\ln Y_n(\alpha^2)\ge2nh\) for all \(n\), and hence \(D_n\le2v\ln n+O_\alpha(1)\). The native packing upper at the square gives \(\ln Y_n(\alpha^2)\le2nh+v\ln n+O_\alpha(1)\), using the embeddings of the original field. Comparing with the native lower at \(\alpha\) gives \(D_n\gg_\alpha v\ln n-O_\alpha(1)\). This proves the alternatives, including the bounded case.

For the **Salem labels recovered in (1)** there is a sharper integer coefficient when \(|U|\le p^{1/4}\). At \(m=n\), for fixed \(B>0\) and all sufficiently large primes in this regime,
\[
                         D=(d-2)\ln n+O_B(1),\qquad d-2\le B .         \tag{6}
\]
In fact (1) first leaves a fixed finite set, taking \(\rho=1/2\). If \(\beta\) is its expanding positive Salem conjugate then \(\beta<2\) by the height bound above. The two binary digit maps of ratio \(\beta^{-1}\) cover their common invariant interval, so at length \(n\) at least \(\beta^n\) endpoints are needed to cover it by copies of ratio \(\beta^{-n}\). Thus exact lifting and \(|U|\le p^{1/4}\) give \(\beta\le2^{1/4}\); equality is impossible for a unit. Both \(\beta\) and \(\beta^2\) are below \(\sqrt2\) and have the same degree. At both bases the native Salem binary interior estimate gives \(\ln Y_n(\gamma)=n\ln\gamma+(d-2)\ln n+O_\gamma(1)\). Both partitions lift at every sufficiently large prime here by the norm bound, also at the square since \(2nH\le q/2+O(1)\). The finite set makes the error uniform. Degrees with \(d-2>B\) are then excluded by \(D\le B\ln n\). At \(B=d-2\) the bounded error still matters to the membership test. Conversely, every root of every fixed Salem polynomial with \(\beta<2^{1/4}\) and \(d-2<B\) satisfies the test at every sufficiently large prime at which it occurs. The same two native estimates give the size and loss bounds, and the small resultant comparison identifies the recovered label. For \(B\) outside the positive even integers this describes the entire recovered Salem class exactly. [Native Salem window and the binary count](when-binary-sums-at-growing-radicals-cover-every-residue.md)

## A test that singles out Lehmer's polynomial in the Salem class

For \(8<B<10\), at every sufficiently large prime the multipliers with a recovered Salem label satisfying \(|U|<|V|\), \(|U|\le p^{1/4}\) and \(D\le B\ln n\) are **exactly** the roots in \(\mathbb F_p\) of
\[
         X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1 .
\]
In particular the count lies between zero and ten; its mean over primes tends to one by Chebotarev and the transitive action on the ten roots. For \(0<B<8\) the same test has no Salem labels at any sufficiently large prime. Indeed (6) gives \(d\le B+2\), the Salem degree is even, and the only Salem number of degree at most ten below \(2^{1/4}\) is Lehmer's number. Its degree is ten and the strict inequality \(B>8\) suffices for the converse of (6). The degree-ten classification can also be read off from the complete table in the appendix of Matsumoto, Ohashi and Rams. [Published low-degree catalogue, Appendix 4](https://arxiv.org/abs/1707.02563) · [Direct native binary count, (1)](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)

Here is an independent exhaustive calculation of the small catalogue. Write the reciprocal polynomial as \(X^e Q(X+X^{-1})\) with \(2\le e\le5\). Set \(C_0=2,C_1=T,C_j=T C_{j-1}-C_{j-2}\); the integral traces \(b_j=\sum_{Q(z)=0}C_j(z)\) lie in \([5-2e,2e]\) for \(1\le j\le e\). Indeed the expanding pair contributes strictly between two and three since \(2^{5/4}+2^{-5/4}<3\), and each other pair contributes between minus two and two. Enumerate the integers in this interval successively for \(b_1,\ldots,b_e\). Since \(C_j\) is monic, the preceding power sums and \(b_j\) uniquely give the next power sum. Newton's identity then uniquely gives the next coefficient of \(Q\); discard it if nonintegral. This leaves \(8,88,864,8960\) candidates, respectively. Use exact Sturm counts to require \(e-1\) roots in \((-2,2)\) and one in \((2,2031/1000)\), then require irreducibility of the reciprocal polynomial. The rational upper endpoint exceeds \(2^{1/4}+2^{-1/4}\), so the screen includes all candidates of interest. The only survivor is \(Q(T)=T^5+T^4-5T^3-5T^2+4T+3\); its expanding root in the reciprocal variable is less than \(19/16<2^{1/4}\), by the signs at 1 and \(19/16\).

The argument uses the absolute loss \(D\). The currently known implication from failure of the full conjecture gives many starts at each fixed *relative* loss, \(D\le\kappa\ln |U|\), which can be much larger than \(B\ln n\). The finite catalogue above settles only the stated range and conjugate distribution.
