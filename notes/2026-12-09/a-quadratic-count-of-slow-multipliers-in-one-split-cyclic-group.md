# A quadratic count of slow multipliers in one split cyclic group

At width \(n\) use the designated prime \(p_n\): all irreducible factors of nonzero height-two words of width \(n\), and of \(T^e-1\) for \(1\le e\le2n^2\), split with distinct roots and preserve all their labeled binary and ternary relations there. Let
\[
 W_n(\delta)=\#\{y\in\mathbb F_{p_n}^\times:\operatorname{ord}(y)>2n^2,\
                                      |S_n(y)|\le 2^{\delta n}\}.
\]
For each fixed \(0<\delta<1\), a single nontorsion unit \(\alpha\) with \(\ln M(\alpha)<\delta\ln2\) gives \(W_n(\delta)\gg_{\alpha,\delta}n^2\) at **every** sufficiently large width. Consequently Lehmer is equivalent to the existence of a positive \(\delta\) for which \(\liminf_n W_n(\delta)/n^2=0\). The zero-count condition under Lehmer follows from the native linear rank bound and the splitting test. Conversely a failure supplies the stated unit at every positive threshold. This quadratic lower bound concerns the particular finite group chosen for each width, independently of any distributional claim over primes of natural width. [Split-prime construction](reading-the-logarithmic-measure-from-subset-sums-on-half-the-sites.md#an-equivalent-question-in-one-finite-cyclic-group-per-width)

Indeed choose \(m_0\) such that \(\ln|S_j(\alpha)|<\delta j\ln2\) for \(j\ge m_0\). For every \(b\le B=\lfloor n/(2m_0)\rfloor\), every one of the \(b\) complex roots of \(\beta^b=\alpha\) has slow support, by decomposing into lanes of length at least \(m_0\). It therefore has a binary collision and is a root of a width-\(n\) word. At a single place above the designated prime all these roots reduce into its prime field, and all remain distinct since the squarefree product in its definition is separable. Roots from different \(b\)'s are distinct already in characteristic zero, since the common power \(\alpha\) is nontorsion. Every image has order \(>2n^2\). Thus at least \(B(B+1)/2\) individual high-order multipliers obey the threshold. One may also count all conjugates of \(\alpha\) subject to identifications between the resulting power families.

## Finite-width certificates without an asymptotic unit estimate

Suppose that in the split group for width \(U\) a high-order mark has dissociated rank \(r<U\). Take its native witness \(\alpha\). For every \(n\) and every \(b\le n/(2rU)\), each of the \(b\) roots above \(\alpha\) has rank per site bounded above by
\[
              \frac12\left(\frac rU+\frac{r-1}{U-1}\right)<\frac rU .   \tag{1}
\]
This applies also to the high-order marks in the width-\(n\) split group and to all finite reductions of the radical there. To see it, write \(c=(r-1)/(U-1)\). For a geometric list on one scalar, the shared-site inequality is \(b_{v+w-1}\le b_v+b_w-1\). In a dissociated set on the joined interval the shared site, if missing, can be adjoined on at least one side: otherwise its two signed representations on disjoint sides would contradict dissociation. If present it is counted on both. Iteration and the trivial rank bound on the last partial interval give \(b_j(\alpha)\le cj+r(1-c)\) for \(j\ge1\). Indeed for \(j=1+a(U-1)+s,\ 0\le s<U-1\), the bound is \(a(r-1)+\min(r,s+1)\), and \(\min(r,s+1)-c(s+1)\le r(1-c)\). Summing over the \(b\) lanes gives \(b_n(\beta)\le cn+br(1-c)\); substitution proves (1) since \(r/U-c=(1-c)/U\). In particular the designated cyclic group has at least \(B(B+1)/2\) distinct marks meeting (1) for \(B=\lfloor n/(2rU)\rfloor\). This supplies a strictly improved finite rank threshold with an explicit quadratic count at every later width. [Shared-site bound and radical rank profiles](how-many-radicals-can-stay-near-the-limiting-dissociated-rank.md)

## The exact count from one primitive seed

The full count can be computed when \(\alpha\) is primitive modulo torsion in the unit group of \(\mathbb Q(\alpha)\). Fix \(u\ne0\) and \(b\ge1\) with \((|u|,b)=1\). At every root of \(\beta^b=\alpha^u\), the relative degree over \(\mathbb Q(\alpha^u)\) is \(b\). Indeed, over \(K=\mathbb Q(\alpha)\) take a relative norm and an integer homomorphism on its unit group that sends \(\alpha\) to one. It follows that \(b\mid u[K(\beta):K]\), hence \([K(\beta):K]=b\). The degree over the smaller field is at least this number and at most \(b\). Thus the lanes are independent. Write \(A_j(u)=\ln|S_j(\alpha^u)|\), and for \(0<t\le1,\ j=\lfloor1/t\rfloor\) set
\[
        F_u(t)=((j+1)t-1)A_j(u)+(1-jt)A_{j+1}(u).
\]
Then \(n^{-1}\ln|S_n(\beta)|=F_u(b/n)\) at \(b\le n\). For large enough \(|u|\), \(\alpha^u\) has an expanding conjugate of modulus at least two, by using an exterior or interior conjugate according to the sign. Such \(u\) give \(F_u(t)=\ln2\) at every \(t\). [Native independent-lane calculation](the-exact-slow-fraction-in-a-smooth-list-of-radicals-of-one-unit.md#exact-native-counts-at-the-threshold)

Suppose \(\ln M(\alpha)<\ln 2\). Fix any reduction \(z\) of \(\alpha\) at the split primes. For all large \(n\) these primes split the seed polynomial and \(\operatorname{ord}(z)>2n^2\), since the embedding cap forces a signed native return. Among **all** solutions of \(y^b=z^u\) with \(1\le|u|,b\le n\), \((|u|,b)=1\), the number with \(|S_n(y)|\le 2^{\delta n}\), \(0<\delta<1\), divided by \(n^2\), tends to
\[
             \sum_{u\ne0}\frac{\varphi(|u|)}{|u|}
                               \int_{\{\,F_u(t)\le\delta\ln2\,\}}t\,dt. \tag{2}
\]
Put \(\varphi(1)=1\). The sum has only finitely many nonzero terms. The same expression with ranks in place of logs uses \(A_j(u)=b_j(\alpha^u)\) and threshold \(\delta\). In both formulas all the slow roots being counted have order \(>2n^2\).

To verify the modular upper as well as the lower, the order polynomials in the split test force \(p_n\equiv1\bmod\operatorname{lcm}(1,\ldots,2n^2)\). Thus \(\ln p_n\ge(2-o(1))n^2\) by the prime number theorem. For a chosen place and a modular solution, lift \(y\) to some root of \(\beta^b=\alpha^u\) at that place; reduction of the factorization and separability give this since \(p_n>b\). The degree of \(\beta\) is at most \(b[K:\mathbb Q]\) and \(\ln M(\beta)\le |u|\ln M(\alpha)\), by conjugate heights. Each nonzero binary difference \(Q(\beta)\) has absolute norm at most \(n^{b[K:\mathbb Q]}\exp(n|u|\ln M(\alpha))<p_n\) uniformly in this range for large \(n\). Therefore its binary partition at the prime agrees exactly with the native one. Whenever \(F_u(b/n)\le\delta\ln2\), all \(b\) native roots are roots of width-\(n\) signed words, so all \(b\) images exist in the prime field and have high order. The same applies to a rank below \(n\). Distinct reduced fractions cannot share \(y\): their cross determinant would be a multiple of \(\operatorname{ord}(z)\) of absolute value at most \(2n^2\). The count is therefore the sum of \(b\) over the selected denominators. For each fixed \(u\) the coprime denominators have ordinary density \(\varphi(|u|)/|u|\), and \(F_u\) is piecewise linear with finitely many pieces on \([\epsilon,1]\). Its sublevel set there is a finite union of intervals and points even at a flat segment. The weighted Riemann sums converge, and the contribution from \(0<t<\epsilon\) is \(O(\epsilon^2)\) in normalized units. This proves (2).

## A quadratic onset at the golden unit

For the rank version of (2) at the golden unit \(\phi=(1+\sqrt5)/2\), the limit at threshold \(1/2+\epsilon\), divided by \(\epsilon^2\), tends to two as \(\epsilon\downarrow0\). Only the numerators \(u=1,-1\) contribute since a conjugate of every other power has modulus greater than two. Their ranks agree by reversing the list. For either sign the exact interpolated rank is \(1/2+t\psi(1/t)\), where \(\psi(v)=1-\operatorname{dist}(v,2\mathbb Z)/2\). In the weighted integral in (2) put \(t=\epsilon y\). Then \(0<y\le2\) and the limiting event is \(y\psi(v)\le1\), with the phase \(v=1/(\epsilon y)\bmod2\) equidistributed on each fixed subinterval away from zero by integration by parts. The boundary has zero product measure. The limit per sign is
\[
       \frac12\,\mathbb E_v[\psi(v)^{-2}]
          =\frac12\int_0^1(1-w/2)^{-2}\,dw=1.
\]
The split-width limit precedes the threshold limit. This example uses dissociated rank, with threshold \(1/2\); the support and rank tests have different thresholds. [Exact golden ranks and phase profile](how-many-radicals-can-stay-near-the-limiting-dissociated-rank.md#the-coefficient-at-the-golden-unit)
