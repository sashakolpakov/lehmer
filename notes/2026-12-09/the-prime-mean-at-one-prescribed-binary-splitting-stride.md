# The prime mean at one prescribed binary splitting stride

Fix \(0<\delta<1/2\) and an integer \(K\ge0\). At width \(m\), form a finite list \(\mathcal C_m\) of distinct monic irreducible polynomials over \(\mathbb Q\). Include a nontorsion unit polynomial if, at one of its roots \(z\), the first \(m\) powers have all three properties below.

* The binary support has size at most \(2^{\delta m}\).
* There is no signed return on at most \(K\) sites.
* The gcd of the spacings of all indecomposable signed returns is one. A spacing is the gcd of the differences of the occupied indices.

These are finite tests. Each label divides a nonzero signed word of width \(m\), after removing initial zero coefficients. Write \(A_m=|\mathcal C_m|\), with each irreducible counted once regardless of degree.

Take a prime \(b\), put \(n=bm\), and use primes \(2^{n-1}<p<2^n\), at which \(n=\lceil\log_2 p\rceil\). Count the multipliers \(y\) in the prime field with order greater than \(\sqrt p\), binary support of size at most \(2^{\delta n}\), no signed return on at most \(K\) positions, and spacing gcd **exactly \(b\)**. Count distinct \(y^b\) in this set, calling the result \(N_p\). At primes \(p\not\equiv1\bmod b\) this is the ordinary number of such multipliers. Let \(\mathbb E_n\) be the uniform mean over the indicated primes.

For \(m\ln(2m)=o(\ln n)\) as \(n\to\infty\), including moving \(m\),
\[
                           \mathbb E_n N_p=A_m+o(1).                    \tag{1}
\]
The error is absolute, even if the integer \(A_m\) grows. The same formula holds for the ordinary multiplier count on primes \(p\not\equiv1\bmod b\), with either the full or restricted prime denominator. In particular the mean determines the exact integer \(A_m\) by rounding at sufficiently large \(n\). This is an identity for the original binary supports in groups of prime order at their natural width. The designated split-prime count at width \(m\) instead gives a weight equal to the degree of each member of \(\mathcal C_m\). [Spacing criterion at the split prime](a-single-radius-from-the-original-binary-partitions.md#a-count-using-only-the-positions-of-the-minimal-collisions)

## Recovering all the field points from the shorter word

Write \(r_p(P)\) for the number of roots of \(P\) in \(\mathbb F_p\). Outside a set of relative prime frequency \(O(n^{-c})\), for some absolute \(c>0\) and all sufficiently large \(n\) depending on \(\delta\), one has the pointwise identity
\[
                          N_p=\sum_{P\in\mathcal C_m}r_p(P).            \tag{2}
\]
The number of native roots among all possible width-\(m\) signed-word labels, including cyclotomic ones, is bounded by \(D=m3^m=n^{o(1)}\). Every label \(P\) has degree at most \(m\) and \(M(P)\le\sqrt m\) by the circle \(L^2\) estimate. The discriminant bound \(|\operatorname{disc} F|\le (\deg F)^{\deg F}M(F)^{2\deg F-2}\) applied to a single irreducible or the product of two distinct labels shows that no two of these native roots merge under reduction at a common place above \(p\). Indeed the logarithm of each such bound is \(O(m\ln(2m))\). For a signed word \(W\) of width \(m\), any nonzero value \(W(z)\) has absolute norm at most \(m^{\deg P}M(P)^m<p\). Thus every root of each label has its exact native binary partition at width \(m\), at every prime in the interval. These assertions only refer to roots that occur in the prime field.

If an observed \(y\) has spacing \(b\), all its returns split in the residue lanes modulo \(b\). The \(b\) lanes each have \(m\) sites. With \(z_p=y^b\) their product support is \(|S_m(z_p)|^b=|S_n(y)|\); in particular the shorter list has a collision. Dividing all the indecomposable returns on individual lanes by this stride shows the shorter spacing gcd is one. A short signed return at \(z_p\) would persist at \(y\). The preceding exact lift makes \(z_p\) a root of some \(P\in\mathcal C_m\). A cyclotomic label has order at most \(2m^2\) since \(\varphi(a)\ge\sqrt{a/2}\), hence \(y\) would have order at most \(2bm^2<\sqrt p\). This proves the upper inequality in (2) at **every** prime, including \(p\equiv1\bmod b\).

Conversely, when \(p\not\equiv1\bmod b\), each prime-field root \(z_p\) gives a unique \(y\) with \(y^b=z_p\), of the same order. For all candidate \(P\), \(P(T^b)\) is irreducible at the large prime exponent \(b=n/m\). In fact if \(z=w^b\) in \(\mathbb Q(z)\), then \(w\) is a unit of degree at most \(m\) and Dimitrov's house bound gives \(h(w)\ge(\ln2)/(4m^2)\) for its absolute logarithmic height. This contradicts \(b h(w)=h(z)\le(\ln m)/2\). The prime-exponent binomial criterion now gives irreducibility, with \(b>2\). At \(\beta^b=z\) the \(b\) lanes are rationally independent over the seed field. All native returns split on these lanes, and they have spacing gcd exactly \(b\); the native support is \(|S_m(z)|^b\). [Dimitrov's house bound](https://arxiv.org/abs/1912.12545)

It remains to prevent extra modular collisions among the lanes. For a given \(P\in\mathcal C_m\) there are at most \(|S_m(z)|^{2b}\le 2^{2\delta n}\) distinct native signed endpoints at \(\beta\). Choose one signed representative of each nonzero endpoint. Its absolute norm has logarithm bounded by \(b\deg(P)\ln n+n\ln M(P)=O(n\ln n)\), and thus has \(O(\ln n)\) prime divisors in the indicated interval. A representative controls all words at that endpoint at every prime over \(p\). Sum over the at most \(D\) labels. The relative frequency lost is \(2^{-(1-2\delta)n+o(n)}\). On all other primes the exact labeled partitions, spacing and arity filter transfer to \(y\).

To impose the high-order condition uniformly in the list, let \(X=2^{n-1}\). Test the nonzero norms of \(z^j-1\) at every nontorsion label through \(j\le u=\sqrt X/n^3\). Their log sizes are at most \(\deg(P)\ln2+j\ln M(P)\). The sum over \(j\) and labels shows that the relative prime frequency with even one such small-order reduction is \(O(n^{-6+o(1)})\). An order between \(u\) and \(\sqrt{2X}\) would be a divisor of \(p-1\). Cover this interval by \(O(\ln n)\) intervals \((v,2v]\) with \(v\le\sqrt{2X}\) and \(\ln v\asymp n\). Ford's divisor-in-an-interval bound and its shifted-prime upper bound give total relative frequency \(O(n^{-c})\), for example for \(c=1/40\). The additional frequency of \(p\equiv1\bmod b\) is \(O(1/b)\) by Brun–Titchmarsh. This proves (2). [Ford, Theorems 1 and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf)

## Evaluating the prime mean

Both sides of (2) are at most \(D=n^{o(1)}\) even on the exceptional primes, by the unconditional upper inequality. For each \(P\), its prime-field root count equals the number of degree-one prime ideals above \(p\) in \(F=\mathbb Q(z)\), since \(p\) exceeds the polynomial discriminant. Uniformly in the entire list,
\[
                             \mathbb E_n r_p(P)=1+O(n^{-2}).
\]
Indeed \(d_F\le m\) for the field degree and \(\ln|\operatorname{disc}F|\ll m\ln(2m)=o(\ln n)\). Apply the prime ideal theorem in the form of Thorner–Zaman's Corollary 1.3 to the trivial extension \(F/F\), at both ends of the dyad with error exponent three. Theorem 3.3 there bounds a possible exceptional zero by \(1-\beta_1\ge\exp(-O(m\ln(2m)))=n^{-o(1)}\); its prime-count contribution is negligible. Prime ideals of higher residue degree contribute \(O(m\sqrt{2X})\). The ordinary prime number theorem with the same error normalizes the dyad. Summing over \(D\) candidates proves (1), also after retaining only the primes with invertible powering. [Thorner and Zaman, Corollary 1.3 and Theorem 3.3](https://arxiv.org/pdf/1803.02823)

The same first-moment estimate holds if \(m\ln(2m)\le c_0\ln n\) for a sufficiently small absolute \(c_0>0\). In that case the exceptional-zero separation is at least \(n^{-1/2}\) on reducing \(c_0\); the prime-ideal theorem's size condition still holds. The total number of candidate roots remains \(n^{o(1)}\).

## Moments of the count

For any fixed integer \(s\ge1\), suppose \(m^s\ln(2m)=o(\ln n)\). Let \(\Omega\) be all complex roots of all the distinct members of \(\mathcal C_m\). Write \(a_s\) for the number of Galois orbits on ordered \(s\)-tuples from \(\Omega\), including repetitions. Then
\[
                            \mathbb E_n N_p^s=a_s+o(1).
\]
This holds for any chosen sublist with the same uniform absolute error. To see this, fix one tuple per orbit, with root field \(L=\mathbb Q(z_1,\ldots,z_s)\). The number of tuples in the orbit fixed by Frobenius equals the number of degree-one primes of \(L\) above \(p\). All primes of the dyad are unramified in the common splitting field since they exceed the discriminants of the seed polynomials. The degree of \(L\) is at most \(m^s\). Its log root discriminant is \(O_s(\ln(2m))\). Indeed at each step \(E\subset E(z)\), the relative different divides the element \(P'(z)\), where \(P\) is the monic seed polynomial. This follows first for the derivative of the minimal polynomial over \(E\) by the different formula, and then for \(P'\) by monic factorization. Consequently the increment in log root discriminant is at most \(\ln|\operatorname{disc}P|/\deg P\), also when the fields intersect. The same prime-ideal estimate now gives one per orbit with error \(O_s(n^{-2})\). There are at most \(D^s=n^{o(1)}\) tuples. The primes excluded in (2) cost \(O(n^{-c}D^s)=o(1)\).

In particular the variance is \(\sum_{P,Q}(t_{PQ}-1)+o(1)\), where \(t_{PQ}\) is the number of irreducible factors of \(Q\) over the field of one root of \(P\). Here one assumes \(m^2\ln(2m)=o(\ln n)\). The quantitative errors above are \(n^{-c+o(1)}\), so multiplying a first-moment error by \(A_m\) still gives \(o(1)\).

## The remaining upper bound

For any fixed \(K\), Lehmer is equivalent to the existence of some \(0<\delta<1/2\) and a bounded lower limit of the mean in (1) along \(m\to\infty\). One may fix in advance one prime \(b_m\ge \exp(C m\ln(2m))\) for every \(m\), with sufficiently large absolute \(C\). Under Lehmer, the native binary entropy bound gives \(A_m=0\) at all sufficiently small fixed thresholds. Under failure, there are infinitely many distinct power-stable units of arbitrarily small measure avoiding every \(K\)-site return at every width. At sufficiently small measure each is binary-primitive and remains slow at all large widths. Any fixed finite sublist therefore contributes its full number of nonconjugate labels to \(A_m\) for all sufficiently large \(m\). [Sparse-free units and the primitive binary witnesses](a-single-radius-from-the-original-binary-partitions.md#removing-every-relation-with-a-bounded-number-of-terms)

The calculation identifies the ordinary prime mean with a finite catalogue count. It does not bound \(A_m\) uniformly in \(m\).
