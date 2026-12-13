# Coding successive dyadic digits with ordinary binary power sums

Let \(\alpha\) be a nontorsion algebraic unit of degree \(d\), \(O=\mathbb Z[\alpha]\), and let \(t\) be the order of \(\alpha\) in \((O/2O)^\times\). Write \(\beta=\alpha^t\). The power basis modulo two gives \(t\ge d\). At width \(n\) write \(A_n\) for the endpoints of binary words on \(1,\alpha,\ldots,\alpha^{n-1}\).

For \(n/t\) sufficiently large there are disjoint switches between pairs of ordinary binary patterns on the original sites such that **every setting gives a different endpoint**, with
\[
 \ln(\text{number of settings})\ge
 c d\,\frac{\ln^3(n/t)}{\ln(2+\ln(n/t))}.                    \tag{1}
\]
Here and below all construction constants are absolute. The settings are distinguishable in a finite quotient of the order. At each successive stage they realize all classes in a specified dyadic quotient after subtraction of the preceding choices and division by a specified nonzero algebraic integer.

## Why a single odd Taylor coefficient needs exponential width

If a signed polynomial is \(W(T)=(T-1)^h Q(T)\), with \(Q(1)\) odd, then \(Q(-1)\) is odd as well. Its Hamming weight is at least \(|W(-1)|\ge2^h\). Thus polynomial width is impossible under this oddness requirement. A related evaluation at the opposite endpoint is used in [Borwein, Erdélyi and Kós, proof of Theorem 2.9](https://www.cecm.sfu.ca/~pborwein/PAPERS/P122.pdf).

Dropping this parity restriction gives a nonzero polynomial \(G\) of degree \(D=O(m^2\ln(2m))\) with coefficients in \(\{-1,0,1\}\) and \((T-1)^m\mid G\). Indeed the first \(m\) Taylor coefficients at one of a length-\(K\) binary word each have at most \(1+K^{i+1}\) possibilities at order \(i\). For \(K=\lceil C m^2\ln(2m)\rceil\) their product is less than \(2^K\), so two distinct words agree in all those coefficients. This polynomial is used only to force the divisibility of *the following stage*. [Borwein, Erdélyi and Kós, proof of Theorem 2.7](https://www.cecm.sfu.ca/~pborwein/PAPERS/P122.pdf)

## Encoding the digits without a parity restriction on the moment match

Choose a power of two \(B=2^b\) with \(D(D+1)<B\le2(D(D+1)+1)\). At each index \(j\ge0\) choose \(1\le u_j\le D+1\) such that \(G(\beta^{u_jB^j})\ne0\). The \(D+1\) tested powers are distinct since \(\beta\) is nontorsion. Put
\[
 C_j(T)=\prod_{i<j}G(T^{u_iB^i}), \qquad
 z_j=(\beta^2-1)^m C_j(\beta), \qquad q_j=m(1+bj).
\]
With \(C_0=1\) all \(z_j\) are nonzero. Uniqueness of base-\(B\) expansions makes \(C_j(T)\) a signed word of degree less than \(B^j\). Repeated squaring of \(\beta\equiv1\pmod{2O}\) gives \(\beta^{u_jB^j}\equiv1\pmod{2^{1+bj}O}\). Thus
\[
 z_{j+1}O\subseteq 2^{q_j}z_jO.                                      \tag{2}
\]

For each \(0\le a<q_j\), distribute \(a=a_1+\cdots+a_m\) among nonnegative integers differing by at most one. Starting with \(R=B^j\), choose in turn \(M_i\) to be the smallest odd multiple of \(2^{1+a_i}\) strictly exceeding the current \(R\), and increase \(R\) by \(M_i\). Since \(a_i\le1+bj\), the increment \(M_i-R_{\rm old}\) is at most \(8B^j\). Consequently the signed polynomial
\[
 W_{j,a}(T)=C_j(T)\prod_{i=1}^m(T^{M_i}-1)
\]
has width at most \(10\cdot2^m B^j\). At every multiplication the two copies of the preceding word have disjoint supports.

For \(M_i=2^{1+a_i}l_i\), \(l_i\) odd, the quotient \((\beta^{M_i}-1)/(\beta^2-1)\) belongs to \(2^{a_i}(1+2O)\). To see this, \(v=\beta^2\equiv1\pmod{4O}\). In the geometric sum first divide \(v^{l_i}-1\) by \(v-1\), giving one modulo two, then use the factors \(1+v^{l_i 2^h}\) for \(0\le h<a_i\), each two times one modulo two. Therefore
\[
 W_{j,a}(\beta)/z_j\in 2^a(1+2O).                                \tag{3}
\]

Lay all the \(W_{j,a}\), for \(0\le j<J\) and \(a<q_j\), in disjoint intervals of the \(\beta\)-word by monomial shifts. The factor \(\beta^\text{shift}\) preserves (3). In each of the \(d\) lanes \(\alpha^l\), \(0\le l<d\le t\), independently choose either the positive or the negative support of each shifted word as binary ones. Changing the latter choice to the former adds precisely the signed word. The physical sites from separate lanes are disjoint modulo \(t\).

Here is the exact precision of the resulting code. Take the all-negative choices as reference, meaning that only bits in the negative supports are set there. The offset of a setting is a sum \(\sum_{j<J} z_j V_j\). After subtracting the contributions before level \(j\) and dividing by \(z_j\), all later terms vanish modulo \(2^{q_j}O\) by (2). The level-\(j\) choices run bijectively through \(O/2^{q_j}O\) for this normalized remainder. In fact, at the least binary plane \(a\) where two choices differ, divide their difference by \(2^a\) and reduce modulo two. Equation (3) leaves precisely the sum of the distinct changed power-basis vectors. This is nonzero. The number of choices \(2^{dq_j}\) is the size of the quotient, giving surjectivity as well. The normalized residues at successive levels can therefore be prescribed independently. In particular all endpoints are distinct modulo the single nonzero ideal \(z_J O\), by testing the first changed level. The ideals may contain additional factors beyond the specified dyadic digits.

The physical width is at most \(10t 2^m\sum_{j<J}q_jB^j\). Let \(L=\log_2(n/t)\), \(m=\lfloor L/4\rfloor\), and \(J=\lfloor(L-2m)/b\rfloor\). For large \(L\), \(b=O(\ln L)\), \(J\asymp L/b\), and this width is at most \(CtL^2 2^{L-m}\le n\). The number of independent switches is \(d\sum_{j<J}q_j\), bounded below by \(cdL^3/\ln L\). This proves (1).

## Native support and transfer to a prime

There is a stronger cardinality bound if only the number of native endpoints is required. With \(H=\ln M(\alpha)\), the nonzero integer norm of \(\beta^2-1\) is divisible by \(4^d\), since both \(\beta-1\) and \(\beta+1\) belong to \(2O\). On the other hand its absolute value is at most \(2^d\exp(2tH)\). Thus \(H\ge d\ln2/(2t)\). The binary support theorem and subadditivity of log cardinalities at each finite width give \(\ln |A_n|\ge 0.22(\ln 2)dn/t\), using \(d\le t\). The construction above also supplies the concrete disjoint switches and their residue classes. [Breuillard and Varjú, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1)

At any reducing root of the minimal polynomial modulo a prime \(p\), all these binary switches still yield different endpoints whenever \(d\ln n+(n-1)H<\ln p\). Every nonzero native difference has nonzero norm bounded by \(n^d e^{(n-1)H}\), while a modular collision would make the norm divisible by \(p\). The same criterion applies with the actual occupied width in place of \(n\).
