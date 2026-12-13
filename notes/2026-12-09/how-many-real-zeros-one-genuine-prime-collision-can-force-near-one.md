# How many real zeros one genuine prime collision can force near one

Let \(\mathcal F\) be any family of binary polynomials on \(1,T,\ldots,T^{n-1}\), with \(n\ge2\). It can be a fiber at a prescribed prime multiplier, or a simultaneous fiber at several multipliers and primes. Fix \(I=[b,c]\), where \(1\le b<c\le3\) and \(a=c-b\le1\), and \(1\le k\le n\). There is a subfamily \(\mathcal G\) such that **every difference between distinct members changes sign at least \(k\) times in the interior of \(I\)**, and
\[
 \ln|\mathcal G|\ \ge\ \ln|\mathcal F|-
          nk\ln c-C\big[k/a+k^2\ln(2n)\big].                             \tag{1}
\]
The absolute constant is independent of the endpoints and the observations. Consequently, if all nonzero signed returns at a prime \(x\) have fewer than \(k\) sign changes there, its original binary support has size at least \(2^n\exp[-nk\ln c-C(k/a+k^2\ln(2n))]\). The same lower bound holds for the joint support under any simultaneous observations with this property.

The earlier partition used one integral per prescribed subinterval, guaranteeing one sign change in **each** subinterval. Here several sign changes may fall in the same subinterval. This permits the near-square-root count in (2) while preserving the positive total logarithmic mass of the older construction. [Exterior real roots in one binary fiber](real-zeros-in-shrinking-intervals-for-pairs-in-one-binary-fiber.md)

## Separating pairs with few changes of sign

Use the coordinate \(u=(y-b)/a\) on \(I\). For any nonzero binary difference \(W\) we have \(\sup_{0\le u\le1}|W(b+au)|\ge\exp(-C/a)\). Indeed, if \(j=\deg W\), apply the short-interval theorem of Borwein, Erdélyi and Kós to the reciprocal polynomial \(b^{-l}\)-scaled in each coefficient of degree \(l\), namely to \(f(z/b)\) with \(f(z)=z^jW(1/z)\). Its constant coefficient has modulus one and its coefficients have modulus at most one. On \([b/c,1]\) it reads \(f(1/y)\) and the original multiplier \(y^j\) is at least one. [Borwein, Erdélyi and Kós, Theorem 5.1](https://people.tamu.edu/~terdelyi/papers-online/PLMS.pdf)

Markov's polynomial derivative inequality on \([0,1]\) now gives a subinterval of length \(\ell\ge c_0/n^2\) on which \(|W(b+au)|\) stays above half its supremum. If \(j_0<k\) is the number of interior sign changes, let \(Q(u)\) be the product of \(u-r\) over their locations. Then \(\|Q\|_1\le2^{j_0}\) in the monomial basis and \(Q(u)W(b+au)\) has constant weak sign. Removing intervals of radius \(\ell/(4k)\) around those locations leaves at least half the short interval. There \(|Q|\ge(\ell/(4k))^{j_0}\). Comparing the integral of this signed product to its expansion shows that at least one of the first \(k\) moments \(\int_0^1 u^i W(b+au)\,du\) has absolute value at least \(\exp[-C/a-Ck\ln(2n)]\).

For each \(U\in\mathcal F\) record the same \(k\) moments of \(U\). Each lies in \([0,nc^n]\). Subdivide each coordinate into bins half as wide as the last lower bound. The logarithm of the number of joint bins is at most the cost in (1). Differences in the largest bin must have the asserted sign changes. The same construction on several prescribed intervals adds their individual costs.

This partition also controls the original fair pair law. Let \(C_n\) be the probability that two independent fair words have the same observation, and let \(D\) be the cost in (1), or the sum of such costs for several intervals. Conditional on this equality, the probability of a nonzero difference meeting all the prescribed root counts is at least \(e^{-D}-2^{-n}/C_n\). Indeed subdividing each observed fiber into at most \(e^D\) bins retains at least \(e^{-D}\) of its squared size. Identical tapes account for the subtracted mass.

## Many roots carrying a prescribed logarithmic mass

Suppose \(n^{-1}\ln|\mathcal F|\ge t>0\). Fix \(0<m<t\). For any \(k\to\infty\) with
\[
                     k=o\big(\sqrt n/(\ln n)^{1/4}\big),                \tag{2}
\]
there are \(\eta\downarrow0\) and \(\mathcal G\subset\mathcal F\) of log size at least \((t-m-o(1))n\) such that every nonzero difference has \(k\) distinct real roots with log radii in \([m/k,(m+\eta)/k]\). Their logarithms sum to \([m,m+\eta]\).

Choose \(\eta\) tending to zero sufficiently slowly that \(\eta\ln n\to\infty\) and \(k^2\sqrt{\ln n/\eta}=o(n)\). Divide the log-radius interval into \(J=\min(k,\lceil \sqrt{\eta\ln n}\rceil)\) equal intervals. Distribute \(k\) required roots among them as evenly as possible. Each ordinary width is at least \(\eta/(kJ)\), and together the leading terms in (1) cost at most \(n(m+\eta)\). The errors cost
\[
 O\!\left(k^2J/\eta+(k^2/J+k)\ln(2n)\right)=o(n).
\]
When \(J=k\) the first term is no larger than \(O(k^2\sqrt{\ln n/\eta})\), and both terms containing \(\ln n\) are \(O(k\ln n)\). This proves the claim. The earlier fully prescribed \(k\)-interval version pays order \(k^3/\eta\) at the same radii. Its conclusion retains the location of every root individually. For (2) only the counts in the \(J\) specified intervals are prescribed.

## Distinct nontorsion factors and the original marked prime

In every fiber of size at least \(e^{tn}\), with \(t>0\) fixed, a subfamily of size at least \(e^{tn/2}\) has the following property for all sufficiently large \(n\). For every nonzero pair difference \(W\), the squarefree product of the irreducible factors with a real conjugate in \((1,1+n^{-1/2})\) has degree
\[
                         d\ \gg_t\ \frac{n\ln\ln n}{(\ln n)^2}.         \tag{3}
\]
Indeed, take \(a=n^{-1/2}, b=1\) and \(k=\lfloor c_t\sqrt{n/\ln n}\rfloor\) in (1), with \(c_t>0\) sufficiently small. For the degree estimate reverse the nonmonomial factors so their \(k\) selected conjugates are now in an interval of length at most \(a\) inside \((0,1)\). Let \(F\) be their monic squarefree product. They are units because the extreme nonzero coefficients of \(W\) have modulus one. Jensen's inequality and the coefficient two-norm give \(M(F)\le M(W)\le\sqrt n\).

The Vandermonde determinant of \(F\) has absolute value at least one, by its nonzero integral discriminant. For the \(k\) rows belonging to the close conjugates take successive Newton divided differences in place of the original evaluations. Restoring the original determinant costs the product of all their pairwise distances, at most \(a^{k(k-1)/2}\). In the divided-difference row of order \(j\), the entry for the monomial of degree \(i\ge j\) is the complete homogeneous polynomial of degree \(i-j\) in \(j+1\) numbers in \((0,1)\), hence at most \(\binom{i}{j}\); the entries for \(i<j\) vanish. The other root rows have Euclidean norm at most \(\sqrt d\max(1,|\alpha|)^{d-1}\). Hadamard's inequality gives
\[
  1\le d^{d/2}M(F)^{d-1}\prod_{j=1}^{k-1}(ead/j)^j
      \le (dn)^{d/2}(e^2ad/k)^{k(k-1)/2}.
\]
For the last step use \(\sum_{j<k}j\ln(k/j)\le\sum_{j<k}(k-j)\). If \(d\le c'_t n\ln\ln n/(\ln n)^2\), then \(\ln(k/(e^2ad))\ge\ln\ln n\) for all sufficiently large \(n\). The last product contradicts the first inequality when \(c'_t\) is sufficiently small. This proves (3).

At the golden multiplier **none of these factors need vanish at the original mark**. Let \(P(T)=T^2-T-1\), \(\beta=(1+\sqrt5)/2\), \(P(x)=0\bmod p\) and \(n=\lceil\log_2p\rceil\). The two real embeddings give \(O(\beta^n)\) distinct native words by lattice counting, so every such prime has a fiber of size \(\gg(2/\beta)^n\). For all sufficiently large reducing primes, every actual signed return \(W\ne0\) at this width is a native return, because a nonzero \(W(\beta)\) has absolute norm at most \(n^2\beta^n<p\). If \(r\) is its native multiplicity at \(\beta\), then \(r\le\ln n/(2\ln\beta)\) by the Mahler bound. Its nonzero \(r\)-th Hasse derivative value has log absolute norm at most \(n\ln\beta+2\ln(n\binom nr)<\ln p\). Thus its reduction at \(x\) is nonzero, and the modular multiplicity equals \(r\). Every factor of \(W/P^r\) is nonzero at this \(x\). Since neither conjugate of \(P\) lies in the shrinking interval, the entire degree in (3) occurs in that cofactor.

This obstruction holds with both golden marks of order \(>\sqrt p\) on a positive proportion of each sufficiently large prime dyad. Half the primes split in \(\mathbb Q(\sqrt5)\) in the limit. Those with a golden mark of smaller order, including equality, divide \(\prod_{j\le\sqrt{2X}}|N(\beta^j-1)|\) on \(X<p\le2X\). The logarithm of the product is at most \((\ln\beta+o(1))X\), while \(\ln\beta<1/2\). A sieve attributing all the nontorsion roots of one collision polynomial to its marked factor would therefore charge nearly linear cofactor degree even on these high-order primes. [Golden order and native collision calculation](the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md)
