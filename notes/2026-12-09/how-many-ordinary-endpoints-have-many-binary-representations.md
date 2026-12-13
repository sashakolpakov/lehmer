# How many ordinary endpoints have many binary representations?

At \(x\) in a prime field let \(Y_n\) be the size of the ordinary binary support on \(1,x,\ldots,x^{n-1}\). Write \(M_n(y)\) for the number of words with endpoint \(y\), \(c_n=4^{-n}\sum_y M_n(y)^2\), and \(E_n=-\ln c_n\). Assume \(x\ne0\). The first two conclusions also hold at nonzero algebraic numbers.

## Many distinct residues share the same local choices

Fix \(1\le m\le n\), and put \(k=\lfloor n/m\rfloor\). There is one contiguous interval of \(m\) physical sites and one collection of \(\max_y M_m(y)\) patterns on it such that at least
\[
                    Y_n^{1-1/k}
       \quad\text{distinct full endpoints each admit all those patterns}.       \tag{1}
\]
For each of these endpoints all other bits can be held fixed while the chosen pattern ranges freely through the collection. Its size is at least \(2^m c_m\ge2^m e^{-E_n}\). In particular, along any sequence with \(E_n=o(n)\), taking \(E_n\ll m=o(n)\) with \(m/E_n\to\infty\) yields \(Y_n^{1-o(1)}\) distinct residues each with \(\exp((\ln 2-o(1))m)\) representations. For \(m=\lfloor n/k\rfloor\) and fixed \(k\ge2\), the count in (1) is at least \(Y_n^{1-1/k}\) and the multiplicity is at least \(\exp[(\ln2/k-o(1))n]\).

Choose the lexicographically first word for each full endpoint, and sample uniformly from these \(Y_n\) words. The restriction to any mask \(J\) is lexicographically first for its restricted sum. Otherwise replacing it by a better representative gives a lexicographically earlier full word with the same endpoint. Consequently its entropy is at most \(\ln Y_J\), where \(Y_J\) is the restricted support size. Split off \(k\) disjoint consecutive \(m\)-blocks. Their complements cover each site at least \(k-1\) times. Summing the coordinate entropy chain rule over the complements and dropping conditioning on omitted sites shows that their total entropy is at least \((k-1)\ln Y_n\). Some complement therefore has support size at least \(Y_n^{1-1/k}\). Add to each of its distinct endpoints the same peak value on its missing block. The pattern multiplicity there is \(\max_y M_m(y)\) by dilation. A peak probability bounds collision probability from above, and convolution with further independent digits decreases the squared \(\ell^2\) norm. These observations prove (1).

## A finite prefix count and its limiting exponent

Let \(U_i\) count the singleton words at width \(i\), with \(U_0=1\). Read bits in geometric order and stop at the first prefix having another representation. The number of possible first stopped words of length \(i\) is \(a_i=2U_{i-1}-U_i\). A singleton has only singleton prefixes. After a stop restart on the remaining sites, using dilation to identify their word with an ordinary word starting at site zero. Put \(A(z)=\sum_{i\ge1}a_i z^i\), \(U(z)=\sum_{i\ge0}U_i z^i\). The number of width-\(n\) words with exactly \(j\) stops is
\[
                            [z^n] A(z)^j U(z).                              \tag{2}
\]
Indeed, concatenating the stopped words followed by a singleton gives the unique greedy parsing. Each stop permits an independent replacement within its own interval. Hence summing (2) for \(0\le j\le\lfloor\log_2 T\rfloor\) bounds from above the number of words, as well as the number of distinct occupied endpoints, of multiplicity at most \(T\). This finite statement applies with a different prime or multiplier at each width.

At any fixed nontorsion algebraic source, \(h_0=\lim_i i^{-1}\ln U_i\) exists. Every singleton has singleton restrictions to both sides of a cut, so \(U_{i+j}\le U_i U_j\). A real linear functional nonzero on all the powers exhibits a singleton by strict maximization. For every sequence \(1\le T_n=\exp(o(n))\), the logarithm of the number of distinct endpoints of multiplicity at most \(T_n\), divided by \(n\), tends to exactly \(h_0\). The lower bound comes from \(U_n\). For every \(0<z<e^{-h_0}\), both power series in (2) converge since \(a_i\le2U_{i-1}\). The upper bound from (2) is at most \(z^{-n}\exp(o(n))\) at each such \(z\).

There is also an exact formulation using a weight on each ordinary representation. For \(s\ge0\) put \(Z_n(s)=\sum_w M_n(w(x))^{-s}\), summing over all width-\(n\) words. The multiplicity of a concatenation is at least the product of the multiplicities of its two pieces. Thus \(P(s)=\lim_n n^{-1}\ln Z_n(s)=\inf_n n^{-1}\ln Z_n(s)\). At the fixed source, \(Z_n(s)\) decreases to \(U_n\) as \(s\to\infty\). Taking the two infima in either order gives \(\lim_{s\to\infty}P(s)=h_0\), whereas \(P(1)=\lim_n n^{-1}\ln Y_n\).

## Exact eventual linearity at the golden ratio

Write \(\phi=(1+\sqrt5)/2\). Let \(L_n(T)\) count the distinct golden endpoints with at most \(T\) representations, for real \(T\ge1\). Uniformly in \(n\ge1\) and \(T\),
\[
                       2n\le L_n(T)\le C n T^8.                            \tag{3}
\]
For each fixed \(T\), \(L_n(T)\) is exactly affine linear in \(n\) for \(n\ge\max(1,8(T-1))\). The same upper bound and eventual affine linearity hold for the number of words in these fibers. In particular for \(1\le T\le2^n\) the logarithm of \(L_n(T)\) has order \(\ln(2n)+\ln T\) with absolute comparison constants. This sharpens the disjoint-triple bound and includes the exact \(2n\) count when \(T=1\). [Earlier golden singleton and low-multiplicity estimates](how-many-ordinary-binary-words-are-isolated-at-a-slow-prime.md)

Read an input word from high to low powers. Against an alternative tape the carry evolves as \(C\mapsto\phi C+w-w'\); it starts and ends at zero. Every cut on such a pair has \(|C|<\phi\) from the remaining low digits and \(|C'|<\phi^2\) at the other embedding from the processed high digits, by geometric summation. Writing \(C=a+b\phi\) gives \(|b|<2\) and then exactly the five candidates \(0,\pm1,\pm(\phi-1)\). Every nontrivial segment between consecutive zero carries starting with positive difference has input pattern
\[
                         1\,0\,(*\,0)^j\,0,\qquad j\ge0.                 \tag{4}
\]
Indeed its successive nonzero states are \(1,\phi-1\), optionally followed by repeated pairs \(1,\phi-1\). At each star the difference is zero. At the final zero bit the carry closes. The negative excursions use the complementary pattern. Each occurrence of (4) or its complement permits one alternative confined to those bits.

In the string of adjacent-bit comparisons write zero for unequal and one for equal. Remove all initial ones and final zeros. A nonempty remaining string, called the core, has the form \(0^{a_1}1^{b_1}\cdots0^{a_k}1^{b_k}\), with positive run lengths. Its edge length is \(l=\sum_i(a_i+b_i)\). Every excursion (4) starts on an unequal pair and ends on an equal pair. Thus all possible excursions are wholly within the \(l+1\) core bits. Adding either removed part leaves the number of representatives unchanged. Complementing all bits preserves it as well. Denote this multiplicity by \(M(C)\) for the run list \(C\).

Within the physical bits of one run pair \(0^a1^b\) there are at least
\[
                        o(a,b)=\lceil a/2\rceil+\lceil b/2\rceil
\]
choices including the unchanged word. End an excursion at the first equal pair and slide its start two bits at a time through the alternating stretch. Alternatively start at the last unequal pair and slide the end two bits at a time through the constant stretch. These choices have one common shortest excursion. Their changed interval endpoints identify the alternatives. The physical bits of all odd-indexed run pairs are disjoint; the same holds for all even-indexed pairs. Consequently each of the two corresponding products of \(o(a_i,b_i)\) is at most \(M(C)\). Since \(a+b\le4(o(a,b)-1)\) and \(\sum_i(o_i-1)\le\prod_i o_i-1\), applying this last inequality separately to odd and even indices gives \(l\le8(M(C)-1)\).

The number of possible nonempty run lists with \(M(C)\le T\) is \(O(T^8)\). Their product of all the \(o_i\) is at most \(T^2\), and
\[
       \sum_{a,b\ge1}o(a,b)^{-4}
        =4\sum_{c\ge2}(c-1)c^{-4}
        =4(\zeta(3)-\zeta(4))<1.
\]
For example it is at most \(4\sum_{c\ge2}c^{-3}<1\) by the integral test. Thus the sum of \((\prod o_i)^{-4}\) over ordered run lists of all lengths converges.

An empty core supplies \(2n\) words, all singletons. For every nonempty run list the initial and final padding have \((n-l)_+\) choices of lengths and two choices of initial bit. Each word in a fiber of size \(M\) contributes \(1/M\) toward its endpoint. Therefore the exact count is
\[
              L_n(T)=2n+2\sum_{C:\,M(C)\le T}
                          \frac{(n-l(C))_+}{M(C)},                        \tag{5}
\]
where the sum runs over the nonempty lists. Omitting the denominator gives the word count. This proves (3) and the affine formula. For the uniform lower on logarithmic size, (5) makes \(L_n(T)/n\) nondecreasing. At \(j=\min(n,\max(1,\lfloor\log_2 T\rfloor))\) every endpoint has multiplicity at most \(T\), including when \(j=1\). The words using just every second site are all distinct since \(\phi^2>2\), so \(L_j(T)\ge2^{\lceil j/2\rceil}\). Combined with \(2n\), this gives the claimed logarithmic order. All these results hold unchanged at every sufficiently large reducing prime of \(\phi\) at \(n=\lceil\log_2 p\rceil\), since the norm of a nonzero signed difference is at most \(n^2\phi^{n-1}<p\) eventually.
## Finite negative moments and moving golden radicals

For each fixed \(s>8\), the exact word formula gives
\[
      \lim_{n\to\infty}\frac{Z_n(s)}n
          =2+2\sum_{C} M(C)^{-s}<\infty,                               \tag{6}
\]
with the sum over nonempty cores. Indeed \(Z_n(s)=2n+2\sum_C(n-l(C))_+M(C)^{-s}\). The core count \(O(T^8)\) gives convergence by dyadic summation. Thus the golden pressure \(P(s)\) equals zero at finite tilt. For \(s\ge1\), Jensen's inequality on a uniform occupied endpoint gives \(Z_n(s)\ge Y_n^s 2^{(1-s)n}\). Since \(Y_n\asymp\phi^n\), the onset \(s_*=\inf\{s:P(s)=0\}\) lies between \(\ln2/\ln(2/\phi)\) and \(8\). The same support count follows from the exact golden zonotope formula. [Golden support count](which-binary-power-zonotopes-contain-every-lattice-point.md)

At a root \(x\) modulo any prime of an irreducible polynomial \(T^{2r}\pm T^r-1\), every width and every \(T\ge1\) satisfy
\[
   \#\{y:1\le M_{n,x}(y)\le T\}
       \le T^s [C_s(1+n/r)]^r \qquad(s>8).                              \tag{7}
\]
The native order has \(r\) independent residue lanes over the golden quadratic order. On each lane, conjugation preserves all multiplicities, and a sign change of the golden generator complements the bits at odd exponents followed by translation. The native weighted word count is the product of \(Z_j(s)\) at the actual lane lengths. Equation (6) bounds each by \(C_s(1+j)\), including an empty lane; the arithmetic-geometric mean bounds their product by the right side of (7) without \(T^s\). Every reduction can only increase the multiplicity of the endpoint of a given word. Counting at least one word for each qualifying modular residue proves (7). In particular at natural width if \(r\ln(2r)=o(n)\), the all-prime support bound \(\ln Y_n(x)\ge n\ln\phi-O(r\ln(2r))\) implies that, for each fixed \(\eta<\ln\phi/8\), only an exponentially small fraction of the distinct occupied residues have multiplicity at most \(e^{\eta n}\). Choose \(s>8\) with \(s\eta<\ln\phi\) and note \(r\ln(1+n/r)=o(n)\). This comparison allows arbitrary mergers at the reducing prime. [Uniform support lower, equation (3)](which-binary-power-zonotopes-contain-every-lattice-point.md)
