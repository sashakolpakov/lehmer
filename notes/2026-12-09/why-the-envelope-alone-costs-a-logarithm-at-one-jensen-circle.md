# Why the envelope alone costs a logarithm at one Jensen circle

The unweighted circle estimate for the even collision polynomial uses its two half-plane bounds. The following example tests the strength of this input. These are auxiliary real polynomials; they are **not** obtained from a prime-field power list. In particular their quadratic coefficients are positive, unlike those of a multiplier whose order exceeds twice the physical width. [The estimates for the actual polynomial](the-residue-classes-of-occupied-sites-in-a-fair-binary-collision.md).

There are even real polynomials \(P_N\) for even \(N\to\infty\) with \(P_N(0)=1\) and strictly positive coefficients in all the even degrees \(0,2,\ldots,N\), satisfying
\[
 P_N(z)=\sum_{k=0}^N b_{k,N}(1+2z)^{N-k}(1-2z)^k,\quad
 b_{k,N}=b_{N-k,N}\ge0,\quad \sum_k b_{k,N}=1,
\]
\[
 -\ln\bigl(2^{-N}P_N(1/2)\bigr)\asymp1,\qquad
 \int_0^{2\pi}\!
 \bigl[N\ln\max(|1+2e^{it}|,|1-2e^{it}|)-\ln|P_N(e^{it})|\bigr]dt
 \ \gg\ \ln N.                                                     \tag{1}
\]
Their real-point deficit and integral in (1) both multiply by \(m\) on replacing \(P_N\) by \(P_N^m\) of degree \(mN\). Hence a diverging real-point deficit of size \(o(mN)\) is also compatible with the logarithmic loss. The symmetric nonnegative coefficients in the first display automatically give the global complex envelope by the triangle inequality. An actual even collision polynomial has this representation: at any character, each \(1+2zc\) with \(-1\le c\le1\) is a convex combination of \(1+2z\) and \(1-2z\); evenization makes the weights symmetric.

## A positive probability generating function

Let \(\omega=(-3+4i)/5\), set \(Q(w)=\sum_{j\ge0}(1+j)^{-2}w^j\), and for \(|w|<1\) put
\[
 A_\varepsilon(w)=
 \prod_{\tau\in\{\omega,\bar\omega\}}(1-w/\tau)^8
           \exp\!\left[-\varepsilon\,\frac{\tau+w}{\tau-w}\right].
\]
The coefficients are real. For every sufficiently small fixed \(\varepsilon>0\), \(f=Q A_\varepsilon\) has positive coefficients \(a_j\asymp(1+j)^{-2}\). Indeed \(A_0(w)=(1-2\Re(\omega)w+w^2)^8\) has positive coefficients through degree 16 and constant one. On the unit circle \(A_\varepsilon\to A_0\) in \(C^3\) as \(\varepsilon\downarrow0\). To check the only exceptional locations, write \(w=\tau e^{it}\) near \(\tau\). The exponential for this factor has modulus one at \(t\ne0\); its derivative of order \(j\le3\) is \(O_j(|t|^{-2j})\) uniformly for \(0<\varepsilon\le1\). Derivatives of the eighth-order zero of order \(l\le3\) are \(O_l(|t|^{8-l})\). Thus the product and its first three derivatives extend across \(t=0\), and on an arc of radius \(a\) all are \(O(a^2)\) uniformly. The other factor is smooth there. Away from these two arcs convergence holds with all derivatives. The analytic functions extend continuously to the closed disk, since the exponentials have modulus at most one inside it.

Integration by parts gives \(|[w^j](A_\varepsilon-A_0)|\le o(1)(1+j)^{-3}\) uniformly in \(j\). Convolution with the coefficients of \(Q\) gives \(o(1)(1+j)^{-2}\), by splitting the sum at \(j/2\). As \([w^j]QA_0\ge(1+j)^{-2}\), the positivity and both size bounds follow. Also \(f(u)\) is real and uniformly positive on \([-1,1]\). The paired factors have positive product there and \(Q(u)>0\) there by the alternating-series bound for \(u<0\).

## Polynomial truncation and the physical circle

For even \(N\), use \(m_0=N/2-1\) and set
\[
 B_N(w)=\frac{\sum_{j=0}^{m_0}a_j(w^j+w^{N-j})}
                   {2\sum_{j=0}^{m_0}a_j},\qquad
 P_N(z)=(1+2z)^N B_N\!\left(\frac{1-2z}{1+2z}\right).
\]
The Bernstein coefficients above are those of \(B_N\). In particular \(P_N(0)=1\) and \(2^{-N}P_N(1/2)=B_N(0)\) tends to a number strictly between zero and one.

To verify positivity in the ordinary polynomial basis, divide the degree-\(s\) coefficient by \(2^s\binom Ns\). The contribution of the term with index \(j\) in \(B_N\) is its weight times the mean of \((-1)^X\), where \(X\) is the overlap size of a uniform \(s\)-subset with a fixed \(j\)-subset. For even \(s\), indices \(j,N-j\) give the same mean. For fixed \(j\) it differs from \((1-2s/N)^j\) uniformly in \(s\) by \(O(j^2/N)\), by sampling the \(j\) positions with and without replacement. The absolutely summable \(a_j\) allow a fixed large truncation independent of \(N\), so the normalized coefficient at each even \(s\) differs from \(f(1-2s/N)/f(1)\) by \(o(1)\) uniformly. Its positive minimum gives strict positivity for large \(N\). All odd coefficients vanish by symmetry.

On the right half of \(|z|=1\), the circle deficit is precisely \(-\ln|B_N(w)|\) at \(w=(1-2z)/(1+2z)\). As \(z\) approaches \(-i\) from within this half-circle, \(w\to\omega\). For \(\delta=1-|w|\) small one has \(|w-\omega|\asymp\delta\), and the physical arclength is comparable to \(d\delta\). Indeed \(1-|w|^2=8\Re z/|1+2z|^2\), with nonzero angular derivative at the endpoint. Therefore
\[
    \Re\frac{\omega+w}{\omega-w}
       =\frac{1-|w|^2}{|\omega-w|^2}\gg1/\delta ,
         \qquad |f(w)|\le C\exp(-c\varepsilon/\delta).
\]
The omitted tail and the reflected terms in the numerator of \(B_N\) together cost \(O(e^{-N\delta/2})\), by summability. For \(N^{-1/3}\le\delta\le\delta_0\) with small fixed \(\delta_0=\delta_0(\varepsilon)>0\), this gives \(-\ln|B_N(w)|\gg\varepsilon/\delta\). The integral over this arc gives (1), since the deficit is nonnegative everywhere. This isolates a limitation of the envelope and positivity inputs at a single fixed radius. It does not rule out a linear estimate for the arithmetic polynomial using further constraints on its coefficients.
