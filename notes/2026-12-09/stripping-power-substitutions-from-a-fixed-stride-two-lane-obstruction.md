# Stripping power substitutions from a fixed-stride two-lane obstruction

For a nontorsion algebraic unit \(z\), stride \(r\ge2\), and width \(m\ge1\), put
\[
 A_r(z,m)=\left\{\sum_{i=0}^{m-1}e_i z^{ri}:e_i\in\{0,1\}\right\},\qquad
 a_r(z,m)=|A_r(z,m)|,
\]
\[
 v_r(z,m)=\ln\frac{|A_r(z,m)+zA_r(z,m)|}{a_r(z,m)},\qquad
 \kappa_r(z,m)=\frac{v_r(z,m)}{\ln a_r(z,m)} .
\]
A monic irreducible polynomial is *substitution-primitive* if it has no expression \(D(T^k)\) with \(k>1\) and \(D\in\mathbb Z[T]\). Every sequence of native sources with \(\mathbb Q(z)=\mathbb Q(z^r)\) and \(\kappa_r(z,m)\to0\) has a sequence of substitution-primitive sources with the same Mahler measures and vanishing normalized expansion. The result holds simultaneously for any fixed finite list of strides at which the hypotheses hold, even if the widths differ.

## Exact decomposition by exponents

Let \(\beta^k=\alpha\ne0\), with \([\mathbb Q(\beta):\mathbb Q(\alpha)]=k\) and \(\gcd(k,r)=1\). Set \(K=\mathbb Q(\alpha)\). The minimal polynomial of \(\beta\) is \(D(T^k)\), where \(D\) is the minimal polynomial of \(\alpha\), and \(M(\beta)=M(\alpha)\). The elements \(\beta^{rj}\) for \(0\le j<k\) form a \(K\)-basis. They are the ordinary power basis permuted and multiplied by nonzero powers of \(\alpha\).

Suppose \(k>1\), \(m=k\ell\) and \(\ell\ge1\). Write \(A=A_r(\alpha,\ell)\), \(a=|A|\), and
\[
                   v_b=\ln\bigl(|A+\alpha^b A|/a\bigr)
                   \qquad(b\in\mathbb Z).
\]
Choose \(0<h<k\) with \(rh\equiv1\pmod k\) and put \(q=(1-rh)/k\). Grouping exponents modulo \(k\) gives the exact formulas
\[
 \ln a_r(\beta,k\ell)=k\ln a,\qquad
 v_r(\beta,k\ell)=(k-h)v_q+h v_{q+r}.                               \tag{1}
\]
Indeed the first lane has independent coordinates \(A\) at \(\beta^{rj}\). Multiplication by \(\beta\) carries coordinate \(i\) to \(j\equiv i+h\pmod k\). The scalar in that coordinate is \(\alpha^{(1+ri-rj)/k}\), giving \(\alpha^q\) until \(i+h\ge k\) and \(\alpha^{q+r}\) thereafter. Each coordinate uses a disjoint pair of input tapes, so their cardinalities multiply.

For \(m=k\ell+t\) with \(0\le t<k\), \(\ell\ge1\), the extra \(t\) bits enlarge the first lane by a factor between one and \(2^t\), and the two-lane sum by a factor between one and \(4^t\). In particular
\[
 -t\ln2\le v_r(\beta,m)-v_r(\beta,k\ell)\le2t\ln2.                 \tag{2}
\]

## Comparing the two scalars

The cardinality of \(A+\alpha^bA\) equals that of \(A-\alpha^bA\), since the binary sumset \(A\) is centrally symmetric up to translation. Ruzsa's triangle inequality and scalar invariance thus give \(v_{-b}=v_b\) and \(v_{b+c}\le v_b+v_c\). Also
\[
                            |v_{b+r}-v_b|\le\ln2.                       \tag{3}
\]
Indeed the two intervals of \(\ell\) powers for \(A\) and \(\alpha^r A\) share \(\ell-1\) powers. Each mixed sumset contains the common shortened sumset and is covered by two of its translates. [Ruzsa's triangle inequality and the prime two-dilate criterion](a-two-dilate-expansion-test-on-the-original-prime-cycle.md)

If \(k\equiv1\pmod r\), (1) uses \(q=1-r\) and \(q+r=1\), with just \(c=(k-1)/r\) coordinates of the former kind. If \(k\equiv-1\pmod r\) and \(r>2\), it uses \(q=-1\) and \(q+r=r-1\), with \(c=(k+1)/r\) coordinates of the latter kind. Combining (1)–(3) yields the two-sided bounds
\[
  |v_r(\beta,k\ell)-k v_r(\alpha,\ell)|\le c\ln2,\qquad
  |\kappa_r(\beta,m)-\kappa_r(\alpha,\ell)|
                  \le\frac{(c+3t)\ln2}{k\ln a}.                      \tag{4}
\]
The second inequality uses \(0\le v_1\le\ln a\) and \(0\le\ln a_r(\beta,m)-k\ln a\le t\ln2\). In particular the normalized exponents agree asymptotically, uniformly in \(k\), as \(\ell\to\infty\).

For every other invertible residue \(k\bmod r\), take \(b,u\) of smallest absolute value with \(kb\equiv1\pmod r\) and \(ub\equiv1\pmod r\). The two exponents \(q,q+r\) in (1) are the representatives immediately below and above zero of this same nonzero class, so both are at distance at most \(r\) from \(b\). In particular
\[
 \left|k^{-1}v_r(\beta,k\ell)-v_b\right|\le\ln2,\quad
 v_b\le |b|v_1,\quad
 v_1\le |u|v_b+\frac{|ub-1|}{r}\ln2.                                  \tag{5}
\]
At stride five the two remaining residues use \(b=\pm2\), with \(v_b\le2v_1\) and \(v_1\le2v_b+\ln2\). For fixed \(r\), (2) and (5) show that \(\kappa_r(\beta,m)\to0\) if and only if \(\kappa_r(\alpha,\lfloor m/k\rfloor)\to0\) along any sequence with \(\lfloor m/k\rfloor\to\infty\).

At fixed \(k\), boundedness of the unnormalized ratios along matching widths is likewise equivalent in both directions. Their *values* need not agree. For example at \(k\equiv\pm1\pmod r\) and \(m=k\ell\) the ratio for \(\beta\) lies between \(2^{-c}\) and \(2^c\) times the \(k\)-th power of the ratio for \(\alpha\). This gives no uniform bounded-ratio transfer when \(k\) varies.

## Passing to primitive sources

Suppose the minimal polynomial of a nontorsion source \(\beta\) is \(D(T^k)\), where \(k\) is the greatest common divisor of the exponents of its nonzero nonconstant terms. Then \(D\) is irreducible and substitution-primitive, and \(\alpha=\beta^k\) has minimal polynomial \(D\). If \(\mathbb Q(\beta^r)=\mathbb Q(\beta)\), necessarily \(g=\gcd(k,r)=1\), since \(\beta^g\) satisfies \(D(T^{k/g})\) and \(\mathbb Q(\beta^r)\subseteq\mathbb Q(\beta^g)\). Also \([\mathbb Q(\beta^r):\mathbb Q(\alpha^r)]\le k\). The degree identity \([\mathbb Q(\beta):\mathbb Q]=k[K:\mathbb Q]\) now forces \(\mathbb Q(\alpha^r)=K\). Conversely, if \(\mathbb Q(\alpha^r)=K\) and \(\gcd(k,r)=1\), then \(\alpha\in\mathbb Q(\beta^r)\) and Bézout's identity gives \(\beta\in\mathbb Q(\beta^r)\).

One also has, at **every** width,
\[
                      v_r(\beta,m)\ge\min(m,k)\ln(3/2).                \tag{6}
\]
For \(m\ge k\), every coordinate of the first lane has cardinality \(a_i\ge2\). In a torsion-free abelian group the sum of sets of sizes \(a_i,a_j\) has at least \(a_i+a_j-1\) elements, at least \((3/2)\sqrt{a_i a_j}\) here. Multiply this bound over the coordinate permutation. For \(m<k\), each coordinate has one bit or none. If \(j\) coordinates contain two bits after the two lanes are combined, there are \(2m-2j\) coordinates containing a single bit. The mixed sum has at least \(3^j 2^{2m-2j}\) points and the first lane has \(2^m\). This proves (6) since \(j\le m\).

As \(\ln a_r(\beta,m)\le m\ln2\), vanishing \(\kappa_r(\beta,m)\) forces \(m/k\to\infty\) even when \(k\) varies. Then \(a_r(\alpha,\lfloor m/k\rfloor)\ge1+\lfloor m/k\rfloor\) by repeated addition of nonzero two-point sets, so (4)–(5) apply with a vanishing normalized boundary error. This proves the primitive-source reduction, simultaneously at each of finitely many fixed strides. It is a statement about characteristic-zero counts. The individual-prime lifting theorem supplies a native source under the stated prime failure hypotheses. Passing to its power changes the source, the width, and the marked multiplier. [Individual-prime fixed-stride lift](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md)

Conversely, for a given source \(\alpha\) and finite list \(r_1,\ldots,r_t\), choose arbitrarily large primes \(k\equiv1\pmod{\operatorname{lcm}(r_1,\ldots,r_t)}\). The unit group of the fixed number field \(K\) is finitely generated, so a nontorsion unit \(\alpha\) is a \(k\)-th power in \(K\) for only finitely many prime \(k\). For every remaining prime, a root \(\beta^k=\alpha\) must have degree \(k\) over \(K\). Otherwise its norm \(u\) to \(K\) would satisfy \(u^k=\alpha^j\) for some \(0<j<k\), and Bézout's identity would make \(\alpha\) a \(k\)-th power in \(K\). Formula (4) preserves all the indicated normalized expansions with the same Mahler measure, while the number of conjugates outside the unit circle multiplies by \(k\). Thus the number of expanding conjugates of an arbitrary presentation can grow without changing the limiting normalized expansion at any of the chosen fixed strides.

## The compressed lanes at the original prime

Take the individual-prime stride-five lift with \(m=\lfloor(\log_2 p)/5\rfloor\), \(a_p=|S_m(x^5)|\), \(v_p=\ln(|S_m(x^5)+xS_m(x^5)|/a_p)\), \(w=m/(100v_p)\), and assume \(v_p/\ln a_p\to0\) and \(\operatorname{ord}_p(x)>p^{1/3}\). Let \(\beta\) be its nontorsion marked source, \(k\) its maximal substitution index and \(\alpha=\beta^k\). At the **same prime**, putting \(\ell=\lfloor m/k\rfloor\), \(y=x^k\) and \(A'=S_\ell(y^5)\), one has
\[
             \ell\to\infty,\qquad
             \frac{\ln(|A'+yA'|/|A'|)}{\ln|A'|}\to0,\qquad
             \operatorname{ord}_p(y)>p^{1/3}/k .
\]
The new width is \(\lfloor m/k\rfloor\). When \(k\) grows, this can be a vanishing fraction of the original width.

For the transfer, on any specified mask \(J\) of \(s\le2m\) sites the log number of native endpoints above one prime endpoint is at most
\[
                       (\pi\mathrm e w+2)s e^{-2w}.                   \tag{7}
\]
In the original proof all projected differences in this fiber lie in the high lattice \(\Gamma\). They also belong to the orthogonal projection of the coordinate space on \(J\). Their lattice therefore lies in a sublattice of \(\Gamma\) of rank at most \(s\), retaining all of the lower bounds on sublattice determinants. Count its translate in the projected ball of radius \(\sqrt{s}/2\) with the same Gaussian scale \(e^{2w}/(4\mathrm e w)\). Rank at most \(s\) in the Gaussian factor gives (7). [Original fiber calculation](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md#fiber-size-on-the-original-lanes)

At the original width the lift gives \(\kappa_5(\beta,m)\to0\), so the primitive-source reduction gives \(\ell\to\infty\) and \(\kappa_5(\alpha,\ell)\to0\). The compressed pair of lanes uses the exponents \(5kj\) and \(k+5kj\), \(0\le j<\ell\), all less than \(5m\). Put \(a=a_5(\alpha,\ell)\). By (7) the compressed prime and native log cardinalities, for the first lane or the mixed sum, differ by at most \(\delta=2\ell(\pi\mathrm e w+2)e^{-2w}\). Moreover \(\ln a_p\le\ln a_5(\beta,m)\le k(\ln a+\ln2)\le2k\ln a\). Hence
\[
 \frac{\delta}{\ln a}
       \ll \frac{mw e^{-2w}}{\ln a_p}
       =100 w^2 e^{-2w}\frac{v_p}{\ln a_p}\to0 .
\]
The prime normalized expansion follows by comparing numerator and denominator. Finally \(\operatorname{ord}_p(x^k)\ge\operatorname{ord}_p(x)/k\) and \(k\le m=O(\ln p)\) eventually.
