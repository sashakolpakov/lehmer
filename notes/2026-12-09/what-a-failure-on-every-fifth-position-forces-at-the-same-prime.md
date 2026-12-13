# What a failure on every fifth position forces at the same prime

Put \(m=\lfloor(\log_2 p)/5\rfloor\), \(n=5m\), \(A=S_m(x^5)\), \(a=|A|\), and \(v=\ln(|A+xA|/a)\) for \(0\ne x\in\mathbb F_p\). Here \(S_j(y)\) consists of ordinary binary sums of its first \(j\) powers. Assume
\[
             v\le (\ln a)/5000,\qquad w=\frac{m}{100v},\qquad
             \Delta=20wm e^{-2w}.
\]
At **every** sufficiently large prime there is an algebraic unit \(\alpha\) reducing to this \(x\). We can take the same \(\alpha\) in all of the following conclusions:
\[
 \begin{split}
 \mathbb Q(\alpha)&=\mathbb Q(\alpha^5),\qquad
 [\mathbb Q(\alpha):\mathbb Q]\ln(3/2)\le v+\Delta,\\
                    M(\alpha)&<23/20,\qquad \Delta<10^{-6}v.              \tag{1}
 \end{split}
\]
The unit is nontorsion if \(\varphi(\operatorname{ord}_p x)>(v+\Delta)/\ln(3/2)\), in particular at all orders \(>p^{1/3}\). For every binary mask of at most \(2m\) sites anywhere in the original \(n\)-site word, each occupied prime residue has at most \(e^\Delta\) distinct native endpoints above it on that mask. If \(e^w\ge\sqrt{2m}\), every signed two-lane equality lifts exactly. The estimate in (1) applies without this extra condition.

## Controlling larger digits on consecutive powers

Let \(B=S_n(x)=\sum_{j=0}^4 x^jA\). For every positive integer \(\ell\),
\[
                  |(2^\ell-1)B|\le a\exp[(20\ell-7)v].                   \tag{2}
\]
The digit planes on the left are the sum of the \(5\ell\) sets \(2^h x^j A\), \(0\le j<5,\ 0\le h<\ell\). Traverse each row in consecutive \(j\), reversing the direction at the next row. The first two sets have sum of size \(ae^v\). For a current last set \(U\), appending \(V\) multiplies the size by at most \(|U-U+V|/a\) by the Ruzsa triangle inequality. At horizontal edges this is at most \(e^{4v}\) in either direction by symmetry and Plünnecke–Ruzsa. Indeed \(|2A-A|\le a e^{3v}\) using base \(xA\), and \(|A-A+x^{\pm1}A|\le |2A-A||A+x^{\pm1}A|/a\). At a vertical edge \(V=2\cdot U\), pointwise dilation. Since \(-U\) is a translate of \(U\), \(|U-U+2\cdot U|\le|4U|\le a e^{4v}\) by the same base estimate. This proves (2) and works without change in characteristic zero. [Consecutive-dilate estimate](a-two-dilate-expansion-test-on-the-original-prime-cycle.md#from-growth-of-the-full-list-to-two-dilates)

Choose \(\ell=\lceil(w+5)/\ln2\rceil\) and \(L=2^\ell-1\), so that \(\ln(L+1)\le w+6\). At these widths \(2a\le p\), so Cauchy–Davenport gives \(v\ge\ln(2-1/a)\ge\ln(3/2)\). Hence \(72<w\le m/(100\ln(3/2))\). Equation (2) yields
\[
            n^{-1}\ln|LB|\le(\ln2)/5+
                    \frac{4}{100\ln2}(1+6/w)<0.202 .                    \tag{3}
\]

## Finding a common factor after the end of the observed word

At each prefix \(t\), use the Euclidean coefficient lattice \(\Lambda_t\) of integer polynomials of degree \(<t\) vanishing at \(x\) modulo \(p\). Its determinant is \(p\). Let \(V_t\) be its low-slope subspace at level \(w\): in the filtration by the lower convex hull of log determinant versus rank, take all slopes \(\le w\). Write \(k_t=t-\dim V_t\), \(D_t=\det(\Lambda_t\cap V_t)\), and \(\Gamma_t\) for the lattice projected perpendicular to \(V_t\). Every rank-\(j\) sublattice of \(\Gamma_t\) has determinant \(>e^{wj}\) for \(j>0\); the scaled dual \(e^w(\Lambda_t\cap V_t)^*\) is weakly stable, meaning every sublattice has determinant at least one. [Filtration and the two padding maps](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows)

We use the following finite estimate with the same \(L,w\), uniformly in \(t\):
\[
             \ln |L S_t(x)|\ge\ln D_t+(w-2)k_t-10^{-8}t .                \tag{4}
\]
For the constants, give each integer digit mass proportional to \(e^{-\pi a^2/g^2}\), with \(g^2=e^w L\). In the Gaussian-mass proof, Poisson summation on the low lattice costs at most \(\exp[2t\exp(-g^2/(2e^{1+2w}))]\). On the high lattice compare \(g^{-k_t}\rho_g(\Gamma_t)\) to its value at \(g=e^w\) by dual Poisson summation; it is decreasing. The multiplier after removing \(e^{-wk_t}\) is at most \((1-e^{-1/(2e)})^{-k_t}<e^{2k_t}\), by the weakly stable Gaussian estimate. Restricting all digits to \([-L/2,L/2]\) costs a further factor at most \(\exp[6t\exp(-\pi L^2/(8g^2))]\) in the reciprocal probability, by splitting each Gaussian summand at half strength in the tail. The sum of the two per-site errors is at most \(8\exp[-L/(2e^{1+w})]<10^{-8}\), since \(L\ge e^{w+5}-1\). Translating those digits into \([0,L]\) gives (4). This is the finite digit estimate with an adjustable Gaussian width. [Digit estimate, proof of (3)](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#bounding-the-maximum-mass-of-a-modular-fiber) · [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

Since \(D_n\ge1\), (3)–(4) give \(k_n\le .203n/(w-2)\). Above width \(n\) add at most \(k_n+1\) more sites. The logarithmic cost in the large-digit support is at most \((k_n+1)(w+6)\). Consequently, for \(n\le t\le n+k_n+1\),
\[
    \ln|L S_t(x)|\le .202n+.203n(w+6)/(w-2)+w+6<.5n
\]
at all sufficiently large \(p\), uniformly in \(w\). Here \(w/n\le1/(500\ln(3/2))\). If \(k_t=0\), then \(D_t=p\) and (4) contradicts this bound, since \(t<1.01n\) and \(\ln p\ge n\ln2\). Also \(V_n\ne0\). Both padding maps, adjoining an upper zero and multiplying by \(T\), take \(V_t\) into \(V_{t+1}\). As \(\dim(V_t+TV_t)\ge1+\dim V_t\), the positive integers \(k_t\) are nonincreasing in this interval. At some \(n\le t<n+k_n+1\) two successive values agree.

At this equal pair \(V_t\) consists of the first \(\dim V_t\) rational shifts and combinations of one primitive polynomial \(P\), with \(\deg P\le k_t\) and \(P(x)=0\bmod p\). Briefly, \(\dim(V_t+TV_t)=1+\dim V_t\), and induction on dimension applied to \(\{f\in V_t:Tf\in V_t\}\) gives the shift description. The low lattice contains every integral point in \(V_t\), since an index \(p\) there together with the nontrivial high determinant would exceed \(\det\Lambda_t=p\). Choose any irreducible factor of \(P\) vanishing at \(x\) and take a root \(\alpha\); \(T\) itself is unmarked. [Equal-pair factor and saturation](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

## Fiber size on the original lanes

Embed the original word in this width \(t\) by zeros at the end. For any mask of \(s\le2m\) sites, all projected endpoints in one prime fiber lie in a translate of \(\Gamma_t\) and in a ball of radius \(\sqrt{s}/2\) about a fixed center, by centering the bits. Equal projections imply equal evaluations at \(\alpha\). With the Gaussian scale \(\sigma^2=e^{2w}/(4e w)\), the number of distinct native endpoints in the fiber is thus at most
\[
 \exp\!\left(\frac{\pi s}{4\sigma^2}\right)
  (1-\exp[-e^{2w}/(2e\sigma^2)])^{-k_t}
 \le \exp[(\pi e w s+2k_t)e^{-2w}]\le e^\Delta .
\]
The shifted Gaussian sum is largest at zero by Poisson summation. Here \(k_t\le n=5m\), and \(w>72\) gives the last inequality and \(\Delta/v=2000w^2e^{-2w}<10^{-6}\). Further, a signed return on at most \(2m\) sites projects to a lattice vector of length at most \(\sqrt{2m}\); any nonzero projected vector has length \(>e^w\). This proves the exact agreement assertion. [Projected fiber count](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Write \(A_*=S_m(\alpha^5)\), \(a_*=|A_*|\) and \(v_*=\ln(|A_*+\alpha A_*|/a_*)\). Reduction and the fiber bounds give
\[
         0\le\ln(a_*/a)\le\Delta,\qquad v_*\le v+\Delta .
\]
These statements use polynomial evaluation modulo the marked primitive factor, and hold prior to establishing that the root is a unit. Since \(v+\Delta<\ln a\), two different native endpoint pairs have the same sum. Their signed polynomial difference has leading and trailing nonzero coefficients \(\pm1\), so after stripping an initial power of \(T\) it proves \(\alpha\) is an algebraic unit. The same collision expresses \(\alpha\) as a quotient of two values at \(\alpha^5\) with nonzero denominator, giving the field equality. The binary cube bound over the now common field gives \(\min(d,m)\ln(3/2)\le v_*\), where \(d\) is its degree. Since \(v_*<m\ln(3/2)\), this yields the degree assertion. If \(\alpha\) is a root of unity of order \(j\), the observed order divides \(j\) and \(\varphi(\operatorname{ord}_p x)\le\varphi(j)=d\). [Cube and height bounds, (6)](a-two-dilate-expansion-test-on-the-original-prime-cycle.md#degree-and-measure-of-the-individual-lift)

For the Mahler bound put \(H=\ln M(\alpha)\). The case \(H=0\) is immediate. First the native one-plane estimate gives \(5m I(H)\le\ln a+13v+14\Delta\), with \(I(h)\) the increasing binary peak exponent. Since \(v\le(\ln a)/5000\) and \(\Delta<10^{-6}v\), the rational margin \(I(\ln(7/6))>674210069/4842432840\) shows \(H<\ln(7/6)\). Now the collision estimate for the sum of three independent fair binary words gives, with \(\Theta(t)=\sum_{j\in\mathbb Z} e^{-2\pi^2t j^2}\),
\[
          \ln |3 S_n(\alpha)| \ge n\big[H-\ln\Theta(3e^{-2H}/2)\big].
\]
Indeed the inverse collision probability bounds the size of the support from below. Here \(3\pi^2 e^{-2H}>21\), so the logarithm of the theta sum is at most \(2e^{-21}/(1-e^{-21})<10^{-8}\). Applying (2) with two digit planes at the native source gives \(\ln|3 S_n(\alpha)|\le\ln a+33v+34\Delta\). Thus \(H<(\ln2/5)(1+33.001/5000)+10^{-8}<0.1396<\ln(23/20)\). [Discrete Gaussian collision bound, (6)](../../solved-conjectures/research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

It follows that for \(V\to\infty\), at every sufficiently large prime, there are at most \(\exp[(0.173+o(1))V]\) such high-order marks with \(v\le V\), still assuming \(v\le(\ln a)/5000\). Indeed the degree cap is \((1+10^{-6})V/\ln(3/2)\). For fixed \(T=23/20\) below the plastic number, the count of normalized monic irreducibles of degree \(d\) and measure at most \(T\) is at most \(\exp[(\frac12\ln T+o(1))d]\). Sum the noncyclotomic counts over these degrees and allow at most \(d\) roots of each polynomial at a given prime. Here \((1+10^{-6})\ln(23/20)/(2\ln(3/2))<0.173\). [Dubickas and Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

## A growing stride and the measured lane count

More generally put \(r\ge5\), \(m=\lfloor(\log_2p)/r\rfloor\), \(n=rm\), \(a=|S_m(x^r)|\) and \(v=\ln(|S_m(x^r)+xS_m(x^r)|/a)\). Suppose \(m\ge1\), \(v\le(\ln a)/5000\), and \(r\le w=m/(100v)\). The same conclusions on individual mask fibers, degree and power-field equality hold with \(r\) in place of five. The bound on the rectangle in (2) has exponent \(4r\ell-7\). In (3) the first term becomes \((\ln2)/r\) and the second stays unchanged. The estimates on the final prefix remain uniform since \(n\ge5m\), and \(k_t\le n=rm\le wm\) suffices in the projection bound. Thus for the same marked source in all these statements, putting \(\kappa=v/\ln a\) gives
\[
 \ln M(\alpha) \ \le\
 \frac{\ln a}{rm}\left[1+C r\kappa\ln\ln(10/\kappa)\right]               \tag{5}
\]
with an absolute constant \(C\).

To verify the relative estimate including small \((\ln a)/m\), first the one-plane bound gives
\[
 I(H)\le\frac{\ln a+\Delta+(4r-7)(v+\Delta)}{rm}
       \le\frac{\ln2}{5}+4.01\frac{v}{m}<0.14 .
\]
Since \(I(\ln2)>0.14\), this gives \(H<\ln2\). For \(H>0\) and bounded by \(\ln2\), the native finite-alphabet support rate on digits \(0,\ldots,L\) is at least \(H(1-C_1 e^{-c_1 L})\) for absolute constants and sufficiently large \(L\). Indeed the Gaussian routing estimate has additive loss at most \(C_2(1+\sqrt{L/H})\exp[-\pi L/(2(e^H-1))]\); uniformly here it is at most \(C_1H e^{-c_1L}\). Submultiplicativity bounds every finite-width rate below by the limiting rate. Choose \(L=2^\ell-1\) at least \(c_1^{-1}\ln(C_1/\kappa)\) with \(\ell=O(\ln\ln(10/\kappa))\). The native rectangle then yields
\[
   rm H(1-\kappa)\le \ln a+\Delta+(4r\ell-7)(v+\Delta),
\]
which proves (5). In particular, along \(r\kappa\ln\ln(10/\kappa)\to0\) it gives \(H\le(1+o(1))(\ln a)/(rm)\) at the original prime even when the stride and source both vary. [Finite-alphabet Gaussian routing bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#several-consecutive-digits)

There is a lower bound in which \(r\) and \(p\) may grow together. For all sufficiently large \(r,p\), \(m\ge1\) and \(\operatorname{ord}_p x>p^{1/3}\), an absolute \(c>0\) gives
\[
                 v\ge\min\!\left\{\frac{\ln a}{1000r},
                               \exp(c r^{1/3}\ln r)\right\}.              \tag{5a}
\]
Indeed if \(v\le(\ln a)/(1000r)\), then \(w>14r\) and all the hypotheses for the lift hold. The one-plane inequality above gives \(I(H)\le (1.01\ln2)/r\), hence \(0<H\le C_3/r\) since \(I(h)/h\to1\) at zero. Dobrowolski's bound forces \(\ln d\ge c_4 r^{1/3}\ln r\). The degree inequality \(d\ln(3/2)\le (1+10^{-6})v\) proves the second lower bound after decreasing \(c\). [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

## An unconditional expansion factor

Fix \(r\ge5\). Let \(L_r\) be the lower limit as \(p\to\infty\) of the minimum of \(|A+xA|/|A|\) over all \(x\) of order \(>p^{1/3}\), with \(A=S_m(x^r)\) as above. Put
\[
 \mathcal U_r=\{\alpha\text{ nontorsion algebraic unit}:
           M(\alpha)\le2^{1/r},\quad \mathbb Q(\alpha)=\mathbb Q(\alpha^r)\}.
\]
With empty infimum \(+\infty\), one has
\[
 L_r=
 \inf_{\alpha\in\mathcal U_r}\ \liminf_{m\to\infty}
 \frac{|S_m(\alpha^r)+\alpha S_m(\alpha^r)|}{|S_m(\alpha^r)|}.            \tag{6}
\]
If finite, the infimum is attained. For the lower bound take an approaching sequence with \(v\) bounded. The prime lane has \(a\ge m+1\) by Cauchy–Davenport, so \(\kappa\to0\), \(w\gg m\), and the preceding theorem applies with exact two-lane agreement. Its degree bound is uniform on this sequence. Using (5) and \(a\le2^m\), the source measures are uniformly bounded as well. Bounded degrees and measures leave a finite list of polynomials by the elementary symmetric function bounds. On a subsequence the source is fixed, has \(M(\alpha)\le2^{1/r}\) by (5), and gives the observed ratios. Conversely, for each fixed \(\alpha\in\mathcal U_r\) and every sufficiently large \(m\), take a prime splitting completely in its normal closure in \([2^{rm},2^{rm+1})\) and a reducing root of order \(>p^{1/3}\). Existence follows from Chebotarev in these dyadic intervals and the bound on \(\prod_{j\le (2X)^{1/3}}|N(\alpha^j-1)|\) used in the two-dilate test. A nonzero binary word difference at the native source has absolute norm at most \((rm)^d M(\alpha)^{rm-1}<2^{rm}\) for large \(m\). This realizes the two native counts exactly at the prescribed prime width and proves (6). [Splitting and order estimate](a-two-dilate-expansion-test-on-the-original-prime-cycle.md#what-a-sequence-of-small-units-forces-at-actual-primes)

For a fixed minimizing source of degree \(d\), Conlon and Lim's algebraic dilate theorem gives
\[
                 L_r\ge \prod_\sigma(1+|\sigma\alpha|)>2^d .             \tag{7}
\]
To see the strict last inequality, multiply \(1+t\ge2\sqrt t\) over the conjugate moduli. The unit has absolute norm one, and at least one modulus differs from one by Kronecker's theorem. Conlon and Lim's error is taken only along this fixed source and its growing sets \(S_m(\alpha^r)\). [Conlon and Lim, Theorem 1.2](https://arxiv.org/pdf/2508.18586#page=2)

In particular \(L_5>2^{56}\). A nontorsion unit of measure \(\le2^{1/5}\) must be reciprocal by Smyth and hence of even degree. Mossinghoff, Rhin and Wu determined the minima through even degree 54 for primitive irreducible noncyclotomic inputs, all larger than \(2^{1/5}\). If the polynomial is a proper substitution \(Q(T^k)\), passing to \(Q\) preserves irreducibility, nontorsion and Mahler measure, decreases the degree, and can be repeated to reach a substitution-primitive input. Thus \(d\ge56\) in (7), and the inequality also holds when \(L_5=+\infty\). For general large \(r\), (5a) gives \(L_r\ge\exp(\exp(c r^{1/3}\ln r))\), since \(a\ge m+1\) grows with \(p\) at each fixed stride. It leaves open the fixed superlinear power of \(|A|\) required by the two-dilate criterion. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Mossinghoff, Rhin and Wu, degree minima](https://doi.org/10.1080/10586458.2008.10128872)
