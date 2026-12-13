# What a repeated zero of separated signed packets forces at one prime

Put \(n=\lceil C\ln p\rceil\), with \(C>0\) fixed. Let \(x\in\mathbb F_p^\times\) have order greater than \(2n\). Write \(E\) for minus the logarithm of the largest atom of the sum of the first \(n\) powers with independent fair binary coefficients. Define \(f(v)=(\ln\ln(8+v)/\ln(8+v))^3\). The implied constants below may depend on \(C\). All statements use the original \(n\) binary sites.

Suppose a signed polynomial of degree at most \(n\) has the form
\[
                    F(T)=A(T)+T^b B(T),\qquad
       0\le\deg A,\deg B\le w<b ,
\]
with nonzero signed packets (coefficients in \(\{-1,0,1\}\)). If \(F\bmod p\) has a **triple zero** at \(x\), then at every sufficiently large prime
\[
                              E/n\gg_C f(w).                           \tag{1}
\]
For a **double zero** the same bound holds outside at most
\(O_C(n_X^2\ln(2n_X)\,3^{2(w+1)})\) primes on \([X,2X]\), where \(n_X=\lceil C\ln(2X)\rceil\). This is a single exceptional set for all marks, spacings, and pairs of packets of degree at most \(w\). In particular its size is \(X^{o(1)}\) when \(w=o(\ln X)\). A double zero at every prime gives at least
\[
        E/n\gg_C \min\{f(w),\ \ln\ln(8+n)/\ln(8+n)\}.                \tag{2}
\]
Thus at polylogarithmic packet width the all-prime triple-zero obstruction is stronger than the usual degree-\(n\) lower bound. No restriction on the distance between the packets beyond the physical width is needed.

## Eliminating the spacing

Write \(D=T\,d/dT\), \(V=AB\), and \(N=B DA-A DB\). If \(A(x)B(x)=0\), both vanish and either supplies a short relation. Otherwise the identity
\[
             A/B=-T^b+O((T-x)^r)
\]
in the local ring at a root of multiplicity \(r\) gives
\(N/V=b+O((T-x)^{r-1})\). A double zero therefore gives the nonzero polynomial \(N-bV\) at \(x\), meaning that this polynomial vanishes there. It is nonzero over the rationals because a solution of \(D(A/B)=b(A/B)\) is a constant times \(T^b\), impossible with both packet degrees below \(b\). Its degree is at most \(2w\) and its coefficient one-norm is at most \((b+2w)(w+1)^2\).

For \(r\ge3\), differentiation gives instead the spacing-independent annihilator
\[
                         U=V DN-N DV.
\]
It has degree at most \(4w\), has one-norm at most \(8(w+1)^6\), and vanishes to order at least \(r-2\) at \(x\). If \(U\) vanishes identically over the rationals, the rational function \(D(A/B)/(A/B)\) is constant. A nonzero finite zero or pole of \(A/B\) would give a pole of this logarithmic derivative, so \(A/B=cT^u\). The signed coefficients give \(c=\pm1\), and \(0<b-u\le n\): indeed the exponents of corresponding nonzero terms in the two disjoint packets differ by \(b-u\). Thus \(x^{b-u}=\pm1\) is impossible at the required order. In this case a root must already annihilate an individual packet.

We use the following consequence of the archived marked-factor estimates. If a nonzero integral \(G\) vanishes at \(x\), write \(v=\deg G\), \(W=\max(2,\|G\|_1)\), and \(z=E/n\). Then
\[
 z\gg_C\min\left\{f(v),\ \frac n{1+v},\
             \frac{\ln(2+\ln W)}{\ln(2W)}\right\}.                    \tag{3}
\]
For sufficiently small \(z\), the archived proof gives a marked unit \(\alpha\), with minimal polynomial \(P\) reducing to zero at \(x\), degree \(d\ll_C nz/\ln(2+1/z)\), and log Mahler measure \(H\ll_C z\). The high-order cyclotomic prefix estimate in that proof excludes cyclotomic marks when \(z\) is small and \(\operatorname{ord}(x)>2n\). If \(P\mid G\), Dobrowolski gives \(z\gg_C f(v)\), with the absolute constant absorbing bounded degrees and the bounded initial range of \(f\). Otherwise \(\ln p\le d\ln W+vH\), giving one of the last two bounds in (3). This works even when \(G\bmod p\) is identically zero. Applying (3) to the two annihilators proves (1) and (2). [Marked-factor estimates (3)–(4) and the cyclotomic case](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

For the double-zero sieve, remove the initial monomial from each nonzero \(F\) and choose the sign making it monic. The product \(R\) of its distinct monic irreducible factors has degree at most \(n_X\) and \(M(R)\le M(F)\le\sqrt{n_X+1}\). The Vandermonde determinant and Hadamard give \(\ln|\operatorname{disc}R|=O(n_X\ln(2n_X))\), with discriminant one allowed. Discard the primes dividing these nonzero discriminants over at most \((n_X+1)3^{2(w+1)}\) hosts. The bound in the theorem follows, even without dividing by \(\ln X\). At each remaining prime the marked \(P\) divides \(F\) unless (3)'s separating norm already gives \(z\gg_C\ln(2+\ln(2+w))/\ln(3+w)\), which is at least a constant times \(f(w)\). Indeed \(\deg F\le n\) and \(\|F\|_1\le2(w+1)\). With \(P\mid F\), simplicity of \(R\bmod p\) makes \(P\) the unique native irreducible at \(x\) in this host and preserves its multiplicity. Hence \(P^2\mid F\). At \(\alpha\) either a packet vanishes or \(N-bV\) vanishes. This time only its degree \(2w\) matters, giving (1) from Dobrowolski. The case \(w=0\) is vacuous at the stipulated order.

## Any fixed number of equally spaced packets

Let \(G(T,Y)\) have signed coefficients and bidegree at most \((w,k)\), with \(k,w\ge1\). Suppose its nonconstant part is squarefree over \(\mathbb C\) in the Laurent polynomial ring and has no irreducible component in the torus given by a binomial. Remove initial monomial factors first. Suppose \(F(T)=G(T,T^b)\) is a nonzero signed word with \(b>w\) and degree at most \(n\). For fixed \(k\), the triple-zero assertion (1) holds with a constant depending on \(C,k\). With \(k\) allowed to grow, put \(V_0=k(w+1)\), \(J=k\ln(2k(w+1))\). A sufficient quantitative bound at every such triple zero is
\[
              E/n\gg_C\min\{f(6V_0),\ n/(1+6V_0),\
                                      \ln(2+J)/(1+J)\}.                \tag{4}
\]

Use the Euler operators \(D_1=T\partial_T\), \(D_2=Y\partial_Y\) and subscripts for their iterates. Define
\[
       K=G_2^2G_{11}-2G_1G_2G_{12}+G_1^2G_{22}.
\]
At a triple zero, \(G=G_1+bG_2=G_{11}+2bG_{12}+b^2G_{22}=0\) at \((x,x^b)\), and hence \(K=0\), including at singular points. The resultant \(Z(T)=\operatorname{Res}_Y(G,K)\) vanishes at \(x\). Its degree in \(T\) is at most \(6kw\). For coefficient one-norms \(\|G\|_1\le(w+1)(k+1)\) and \(\|K\|_1\le4w^2k^2\|G\|_1^3\). The Sylvester determinant of size at most \(4k\) gives \(\ln\max(2,\|Z\|_1)\ll k\ln(2k(w+1))\).

Here is why \(Z\ne0\) in characteristic zero. On any irreducible component \(g\) of \(G\), writing \(G=gH\) gives \(K(G)=H^3K(g)\bmod g\) by the product rule. The nonzero tangent derivation \(g_2D_1-g_1D_2\) on the function field of \(g=0\) takes \(g_1/g_2\) to \(K(g)/g_2^2\). A component with \(g_2=0\) in its function field is vertical and hence binomial. The constants of a nonzero derivation on a characteristic-zero complex curve are \(\mathbb C\): a nonconstant element would make the function field a finite separable extension of the rational function field it generates. Consequently if \(g\mid K(g)\), some constant \(c\) has \(g\mid D_1g-cD_2g\). The latter has Newton polygon contained in that of \(g\), so its quotient is a scalar whenever nonzero. All exponents of \(g\) must then lie on one affine line, also when \(D_1g-cD_2g=0\). An irreducible complex Laurent polynomial with collinear support is a binomial in a primitive monomial. This excludes every common factor; squarefreeness ensures \(H\) is nonzero on the component. Thus (3) applied to \(Z\) proves (4).

The curvature polynomial describes the classical logarithmic inflection condition for a torus curve. The finite-prime estimate above uses its integral elimination bounds together with the original fair-word atom. Multiple roots of sparse polynomials over characteristic zero also have structural results without equally spaced packets. [Mikhalkin and Renaudineau on logarithmic inflection points](https://www.mathnet.ru/php/getFT.phtml?jrnid=sm&option_lang=eng&paperid=8963&what=fullt) · [Amoroso, Sombra and Zannier on multiple roots of sparse polynomials](https://arxiv.org/abs/1412.8059)

## How far apart ordinary two-packet returns must lie

A lag \(b>w\) is represented if \(A_b(x)=x^bB_b(x)\) for two signed polynomials of degree at most \(w\) with **both constant terms nonzero**, and with both packets in the original word (degree at most \(n\)). This anchors the two left ends to actual occupied positions. There is no multiplicity assumption. At every prime under the hypotheses above, two distinct represented lags satisfy
\[
                E/n\gg_C f(2w+|b-c|).
                                                                        \tag{5}
\]
In particular \(J\ge2\) distinct represented lags force \(E/n\gg_C f(2w+n/(J-1))\). For \(c>b\), the nonzero constant coefficient of \(A_c B_b\) shows that \(T^{c-b}A_bB_c-A_cB_b\) is nonzero as an integer polynomial. It vanishes at \(x\) even if one of the packets vanishes there. Its degree is at most \(2w+c-b\le3n\) and its one-norm is at most \(2(w+1)^2\), giving (5) by (3).

More generally, take any signed integral combination of represented lags with nonzero value \(u\) and sum of absolute coefficient values \(j\). Interchange signs so that \(u>0\). Multiplying the given packet equations (interchanging the two roles for a negatively weighted lag) and clearing powers of \(x\) gives \(x^u B(x)=A(x)\). Both products have nonzero constant term, degrees at most \(jw\), and one-norm at most \((w+1)^j\). Thus (3) applies with \(v=jw+u\) and \(W=2(w+1)^j\). In particular one can apply this test to the least positive spacing among distinct \(k\)-fold sums of represented lags with \(j\le2k\). Excluding the value zero is essential because some exact additive relations among the lags can lift identically.

There is also an exact description of all packet pairs at one lag whenever \(E/n<c_C f(w)\), for a sufficiently small constant. In this range the marked factor used in (3) must have degree \(d>2w\) by Dobrowolski and must be reciprocal by Smyth. Every actual packet equation lifts at its root \(\alpha\): otherwise the separating norm in (3)'s proof, applied directly to the signed word of degree at most \(n\) and cost at most \(2(w+1)\), would imply \(E/n\gg_C\ln(2+\ln(2+w))/\ln(3+w)\). No individual packet vanishes at \(\alpha\) or at \(x\), by the same argument and its degree. For a represented lag fix one quotient \(R(T)=A_b(T)/B_b(T)\). Every other pair at that lag has the same rational quotient: their cross product of degree at most \(2w\) vanishes at \(\alpha\), hence identically. Conversely all eligible signed pairs with this same quotient represent the lag since their denominators are nonzero at \(x\). Reciprocity gives
\[
                            R(T)R(T^{-1})=1 .
\]
Indeed \(R(\alpha)=\alpha^b\) and \(R(\alpha^{-1})=\alpha^{-b}\). After clearing denominators and multiplying by \(T^w\), the identity has degree at most \(2w<d\). Equivalently, the two packets have identical signed autocorrelation coefficients at every lag. In particular their degrees coincide. The common quotient and autocorrelation restriction describe every actual pair at the mark, with no exception in the primes. [Smyth's nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169)
