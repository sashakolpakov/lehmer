# A two-width binary subset test on the whole prime cycle

Let \(Q=\ln X\), \(X<p<2X\), \(q=\ln p\), and fix a rational \(b\) with \(1<b<2\). Take an integer \(m=m(X)\to\infty\) with
\[
              m\le(1-\epsilon)\log_2\ln Q
\]
for a fixed \(0<\epsilon<1\). Set \(L=m+1/2\), \(k=\lfloor q/(L\ln2)\rfloor\), and \(J=\lceil q/\ln b\rceil\). For each nonzero multiplier \(y\), form the binary subset sums \(A_n(y)\) of the indexed list
\[
        2^s y^i\pmod p,\qquad 0\le s<k,\quad 0\le i<n .
\]
Each site can be selected once, also when two sites have the same residue. Equivalently \(A_n(y)\) uses independent digits from \(0\) through \(K=2^k-1\) on the consecutive powers of \(y\). Thus \(\ln K=q/L+O(1)\). This rectangle uses a larger digit range than the square-root-logarithmic alphabet for a single row of powers.

For \(j=1,2\), let \(\mathcal F_j\) be the finite set of monic irreducible unit polynomials over the integers satisfying
\[
                \frac{\deg P}{L}+\frac{j\ln M(P)}{\ln b}<1.             \tag{1}
\]
A unit polynomial here has constant term \(\pm1\), and cyclotomic polynomials are included. At **every sufficiently large prime** in the dyad the following statements hold simultaneously for every \(y\ne0\).

- If \(y\) is a root of a polynomial in \(\mathcal F_j\), that polynomial is unique. The binary subset sums at width \(jJ\) have exactly the same collisions as at a complex root of \(P\), and they miss \(1/2\bmod p\).
- All other multipliers have \(A_{jJ}(y)=\mathbb F_p\).

There is a constant \(c_b>0\) for which the same classification holds at every integer width within \(q\exp(-c_b L2^m)\) of \(jJ\), with no change in the polynomial list. In the first case the number of distinct subset sums at any such width is at most \(p\exp[-q\exp(-c_b L2^m)]\), on enlarging \(c_b\). For every fixed \(\eta>0\), this gives a time interval of radius at least \(q^{1-\eta}\) and a support bound of at most \(p\exp(-q^{1-\eta})\) eventually. The time is measured in columns of the displayed rectangle.

## Detecting all collisions at every prime

A failure of full coverage at width \(n=jJ+o(q)\) gives a primitive integral polynomial \(D\) vanishing at \(y\) and an integer \(c\) satisfying
\[
 \deg D\le c\le q/w,\qquad (n-2c-1)\ln M(D)+wc\le q,\qquad
             w=\ln K-\tfrac12\ln\ln(2n)-\ln 6 .
\]
This is the coefficient-lattice inverse with the cube-covering constant six. For all large \(X\) we have \(w\ge4\), \(n\ge4\lfloor q/w\rfloor+6\) and \(q/w=L+o(1)\), hence \(c\le m\). Also \(\ln M(D)\le (\ln b)/j+o(1)<\ln2\); its endpoint coefficients are units. There is therefore a monic irreducible unit factor \(P\) vanishing at \(y\). With \(d=\deg P\) and \(H=\ln M(P)\), the inverse implies
\[
   q\left(\frac dL+\frac{jH}{\ln b}-1\right)
           \le O_b\bigl(m\ln(2q)+|n-jJ|\bigr).                        \tag{2}
\]
[Cyclic coefficient-lattice inverse, equation (4)](the-digit-alphabet-needed-to-cover-every-multiplier-above-an-order-cutoff.md#a-cube-covering-bound-in-the-finite-inverse)

In the other direction fix a monic irreducible unit \(P\) of degree \(d\le m\) and \(H\le\ln2\). For any nonzero difference of two digit words that has a nonzero value at a root of \(P\), its resultant with \(P\) is a nonzero integer of magnitude at most \((1+2Kn)^d e^{nH}\). This follows from the conjugate-wise bound \(2Kn\max(1,|z|)^n\). The same bound works for \(2U-1\), whose native value cannot vanish because \(U(z)\) is integral. When the bound is below \(p\), reduction at a root \(y\) therefore preserves all collisions and misses the target. Conversely each equality modulo \(P\) reduces to an equality at \(y\), by monic division. There are at most \((1+2Kn)^d e^{nH}\) native endpoints: at each embedding the modulus of a word is at most \(Kn\max(1,|z|)^n\). Distinct lattice points are separated by at least one in the largest of the real absolute values and complex moduli because their nonzero difference has integral norm. Pack disjoint open product balls of radius \(1/2\) into the enlarged coordinate box, with each complex disc contributing twice. This proves the support bound with the stated product.

It remains to exclude the boundary of (1). Write \(b=a/t\) in lowest terms, \(t\ge2\), and \(v=2L-2d\ge1\). The positive number \(M(P)\) is an algebraic unit. Up to a sign it is the product of the roots outside the unit circle, including both members of each exterior complex pair. Its degree is at most \(2^d\), and each conjugate has modulus at most \(M(P)\le2\). The algebraic integer
\[
                 t^v M(P)^{2Lj}-a^v
\]
is nonzero, since a positive rational power of \(b\) with positive integer exponent cannot be a rational unit. Its nonzero integral norm bounds its absolute value below by \(\exp[-O_b(L2^d)]\), bounding each other conjugate by \(\exp(O_b(L))\). Taking logarithms of the two positive terms via the mean value theorem gives
\[
        \left|\frac dL+\frac{jH}{\ln b}-1\right|
                  \ge \exp(-C_b L2^m).                                \tag{3}
\]
In our range \(L2^m=o(\ln Q)\). Thus the right side times \(q\) exceeds \(m\ln(2q)\) by a factor tending to infinity. Using \(c_b>C_b\) sufficiently large pays both the perturbation of \(n\) and the constants in (2). That inequality forces every missed multiplier to come from the strict lower side of (1). On that side the log resultant and log support bound in the preceding paragraph are at most \(q-q\exp(-c_b L2^m)\), also at the perturbed widths. Distinct candidate polynomials have pairwise resultant of magnitude at most \(4^{m^2}<p\), since their roots have modulus at most two. The analogous bound on each discriminant gives simple reductions. This proves the assertions simultaneously.

## Pointwise mixing of the actual fair binary choices

Give each binary site an independent fair bit, and let \(\mu\) be the distribution of their sum. Each column is then exactly uniform on the integers \(0,\ldots,K\) before reduction. In the covered case, uniformly over all residues \(z\) and the entire stated interval of widths,
\[
                  |p\mu(z)-1|\le \exp[-q\exp(-c'_b L2^m)] .            \tag{4}
\]
In the other case the total variation distance to uniform is at least \(1-\exp[-q\exp(-c'_b L2^m)]\), by the support bound. In particular at every multiplier the fair walk is either pointwise mixed to this precision or concentrated on a vanishing fraction of residues.

For the covered case use \(g=\exp(-C_b L2^m)\) from (3). Shrink the cap to \(K'=\lfloor K\exp[-qg/(100L)]\rfloor\). With \(C_b\) enlarged if needed, the inverse still gives \(c\le m\), since \(q/w'=L+O(Lg+L^2\ln(2q)/q)=L+o(1)\). Each candidate's term \(d\ln K\) has decreased by at most \(qg/50\). Consequently (2), with this explicitly added error on its right, still forces membership in the original \(\mathcal F_j\) whenever the smaller cube fails to cover. Thus every covered multiplier already covers at this smaller cap.

Here is the finite-group counting step. For a homomorphism \(f:\mathbb Z^n\to G\) onto a finite abelian group, suppose the integer cube \([0,K']^n\) maps onto \(G\). Select a representative \(v_a\) of each group element from that cube. Fix \(z\in G\). The sets
\[
             x+\{v_a-v_z:a\in G\},\qquad f(x)=z ,
\]
partition \(\mathbb Z^n\). Each has \(|G|\) points within maximum distance \(K'\) of its center, and contains just one point mapping to \(z\). The sets centered in \([0,K]^n\) are disjoint inside \([-K',K+K']^n\), and their union contains \([K',K-K']^n\). Hence for the uniform integer cube, when \(2K'<K\),
\[
 \left(1-\frac{2K'}{K+1}\right)^n
 \le |G|\Pr[f(x)=z]\le
 \left(1+\frac{2K'}{K+1}\right)^n .
\]
Here \(n\asymp_b q\) and \(qg/L=q^{1-o(1)}\). The estimates give (4) upon increasing \(c'_b\).

## Counting arrivals between the two widths

Count all nonzero \(y\) for which \(A_J(y)\) misses the half and \(A_{2J}(y)\) contains the half, and call this integer \(N_p\). The second condition is equivalent to full coverage here. At every large prime, \(N_p\) equals the number of roots in the field of the distinct polynomials in \(\mathcal F_1\setminus\mathcal F_2\). Every cyclotomic polynomial belongs to both lists or neither, so this observable needs no order test. For any fixed \(B>0\),
\[
       \mathbb E_{X<p<2X} N_p
               =|\mathcal F_1\setminus\mathcal F_2|+O_{b,B}(Q^{-B}).    \tag{5}
\]
In particular rounding the prime mean gives exactly the number of irreducible polynomials in the indicated region, even as the allowed degree tends to infinity.

Indeed the number of candidate polynomials is \(\exp(O(m^2))=Q^{o(1)}\) by the elementary symmetric coefficient bounds. For each polynomial the normal closure has degree at most \(m!\), ramification confined to its polynomial discriminant with logarithm \(O(m^2)\), and log field discriminant at most \(O(m!(m^2+\ln(m!)))\) by the normal-extension different bound. Its quadratic subfield conductors are at most \(8\exp(O(m^2))\). The effective normal Chebotarev theorem gives the mean number of fixed roots equal to its Haar mean with error \(O_B(Q^{-B-2})\), uniformly in these fields. Here all three parameters are \(Q^{o(1)}\); the effective quadratic exceptional-zero bound and quadratic descent give the same error in the exceptional case. Subtract the counts at the dyadic endpoints. The Haar mean is one by transitivity. Summing gives (5). The same proof with the compositum of any fixed number of seed splitting fields transfers each fixed raw moment with error smaller than every inverse power of \(Q\), using Burnside on ordered tuples. [Uniform dyadic Chebotarev comparison and the exceptional-zero bound](the-prime-count-of-radicals-that-miss-one-prescribed-residue.md#detecting-the-neutral-conjugate-correction-in-the-prime-mean)

If there is a nontorsion unit \(\beta\) of degree \(d\) with \(0<H=\ln M(\beta)<\ln b\), then (5) is \(\gg_{\beta,b}m\) for all large \(X\). Indeed its minimal polynomial composed with \(T^r\) stays irreducible on an arithmetic progression of positive density. The binomial criterion permits all \(r\) coprime to a fixed integer containing 2 and the primes for which \(\beta\) is a prime power in its own field. There are finitely many such primes by the unit theorem. The composition has degree \(dr\) and log measure \(H\). Each admissible \(r\) in the interval
\[
   \max(0,1-2H/\ln b)\,L/d<r<(1-H/\ln b)\,L/d
\]
gives one distinct member of the difference. This interval has positive length proportional to \(m\). [Irreducible radicals and the periodic exponents](the-prime-count-of-radicals-that-miss-one-prescribed-residue.md)

It follows that Lehmer's conjecture is equivalent to \(\liminf_X\mathbb E N_p/m=0\) for some rational \(1<b<2\), using this one explicit prime-cycle experiment and any diverging \(m\) in the stated range. Under a gap choose \(b\) below the least possible nontorsion measure, giving \(N_p=0\) at every sufficiently large prime. Proving the sublinear upper bound for any such \(b\) remains open.

## The directed boundary under one squaring at a single width

Use only the width \(J\) and let \(E_p=\{y\ne0:1/2\notin A_J(y)\}\). Draw one directed edge from each \(y\) to \(y^2\) in \(\mathbb F_p^\times\). Let \(B_p=\#\{y\in E_p:y^2\notin E_p\}\) count the edges leaving this set. This can be read from one binary subset-sum experiment over the field. At every sufficiently large prime the edge sources are *exactly* the field roots of
\[
     \{P\in\mathcal F_1\setminus\mathcal F_2:P(T)\ne P(-T)\}.            \tag{6}
\]
Here the excluded even polynomials have only even powers of \(T\); this refers to their exponents, irrespective of whether their degree is even. The dyadic mean of \(B_p\) differs from the cardinality of (6) by \(O_{b,B}(Q^{-B})\) for every fixed \(B>0\).

In fact, take a root \(\alpha\) of the unique polynomial \(P\) for a missed \(y\), and denote the minimal polynomial of \(\alpha^2\) by \(R\). If \(y^2\) is missed, it has a label \(S\in\mathcal F_1\). Then \(p\) divides \(\operatorname{Res}(P,S(T^2))\). The conjugates of \(\alpha\) have modulus at most two, and the coefficient sum of \(S\) is at most \(2^{m+1}\), so this resultant has magnitude at most \(\exp(O(m^2))<p\). It vanishes, giving \(S=R\). Conversely, \(P\mid R(T^2)\) by definition, so \(R\in\mathcal F_1\) forces a miss at \(y^2\). If \(P(T)=P(-T)\), the conjugates pair off as \(\alpha',-\alpha'\) and \(R\) has half the degree and the same measure as \(P\). It still belongs to \(\mathcal F_1\). Otherwise there is no such pair, since a common root of \(P(T),P(-T)\) would force them to be proportional and the nonzero constant fixes that scalar as one. Then \(R\) has the same degree as \(P\) and log measure \(2\ln M(P)\). It belongs to \(\mathcal F_1\) exactly when \(P\in\mathcal F_2\). This proves (6).

Consequently Lehmer's conjecture is equivalent to the existence of a rational \(1<b<2\) with
\[
                        \liminf_{X\to\infty}\frac{\mathbb E B_p}{m}=0.  \tag{7}
\]
Under a gap, \(E_p\) is forward invariant for all sufficiently large primes for a suitable \(b\). For the converse, if a nontorsion monic irreducible unit polynomial has measure below \(b\), first write it as \(P_0(T^e)\) with \(P_0\) of exponent gcd one. The root of \(P_0\) remains a nontorsion unit, and the measure stays the same. Taking its odd admissible exponents in the interval after (5) produces \(\gg_{P_0,b} m\) distinct, non-even polynomials in (6). This proves (7). In particular simply showing an upper bound of smaller than linear order for this directed boundary at one fixed \(b\) would suffice. The exact edge classification does not yet yield that upper bound.
