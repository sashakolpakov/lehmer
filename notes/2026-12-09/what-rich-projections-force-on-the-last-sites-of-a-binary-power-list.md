# What rich projections force on the last sites of a binary power list

Let \(p\) be a sufficiently large prime, \(x\in\mathbb F_p^\times\) of order greater than \(p^{1/3}\), \(y=x^5\), and \(m=\lfloor(\log_2 p)/5\rfloor\). Let \(A_j=\{\sum_{i<j}e_i y^i:e_i\in\{0,1\}\}\), \(a_j=|A_j|\), \(K_j=|A_j+xA_j|/a_j\), and
\[
                f(v)=\left(\frac{\ln(e^e+v)}{\ln\ln(e^e+v)}\right)^3 .
\]
For every \(1\le h\le m/2\), writing \(K=K_m\) and \(R_h=a_m/a_{m-h}\), we have
\[
               0\le\ln\frac{a_h}{R_h}
                   \le C\big(1+\ln(2h)\ln K\big).                      \tag{1}
\]
In particular, the following bound counts the widths with small two-lane expansion at the same prime and mark, for every \(Q\ge1\):
\[
          \#\{1\le j\le m:K_j\le Q\}\le C f(\ln(2Q))\,\ln a_m.         \tag{2}
\]
The constants are absolute. If \(K_j\le Q\) throughout the interval, the ordinary binary support already satisfies \(\ln a_m\ge c m/f(\ln(2Q))\). If \(H_m=(\ln a_m)/m\) is small and \(0<\delta<1\) with \(\delta/H_m\) sufficiently large, at least \((1-\delta)m\) of the widths have
\[
             K_j>\exp\!\left(\exp\!\left[
                 c(\delta/H_m)^{1/3}\ln(2+\delta/H_m)\right]\right).
\]
This follows by substituting the displayed threshold for \(Q\) in (2) with \(c\) sufficiently small. The prescribed terminal factor also controls every shorter mixed factor. For \(1\le j<m\) and \(h=\min(j,m-j)\),
\[
             K_j\le C K_m^{C\ln(2h)},\qquad
 \ln a_m\ge \frac{c m}{f(C\ln(2m)\ln(2K_m))}.                         \tag{7}
\]

A sequence of injective maps on products of binary blocks gives a pointwise estimate throughout the entire interval:
\[
              \frac{\ln a_j}{j}\ge \frac{c}{f(\ln(2K_j))}
                   \qquad (1\le j\le m).                                \tag{8}
\]
In particular every width with \(K_j\le Q\) lies among the first \(C f(\ln(2Q))\ln a_m\) widths. For \(j\ge\delta m\) and \(\delta/H_m\) sufficiently large, the double-exponential lower bound above holds at every such \(j\), including the prescribed final width.

## Counting finite-field projections

Let \(B=A_{m-h}\) and \(b=|B|\). For \(D\) distinct nonzero slopes \(t\), the largest \(M=|B+tB|\) among them obeys

\[
                      M\ge \tfrac1{32}\min(p,b^2,b\sqrt D).           \tag{3}
\]

Use the \(b^2\) points of \(B^2\), and for each \(t\) take the lines \(v+tu=w\) for \(w\in B+tB\). This gives exactly \(D b^2\) incidences on at most \(DM\) lines. Lewko's prime-field incidence inequality then gives

\[
  1\le 3\left(\frac{M}{b\sqrt D}\right)^{2/3}+\frac1D+\frac{M}{b^2}+\frac Mp .
\]

For \(D\ge4\) a violation of (3) makes the right side less than one. For \(D<4\) use \(M\ge b\). [Lewko, Theorem 1](https://arxiv.org/abs/2609.27023)

## Directions from an entire binary prefix

Write \(A=A_m\). The set \(-A\) is a translate of \(A\), by complementing every bit. Plünnecke's inequality with base \(xA\) and summand \(A\) gives \(|jA|\le K^j a_m\), where \(jA\) denotes a repeated sumset. The digit structure gives a smaller cost for large \(j\):
\[
  |jA|\le a_m K^{4(\ell-1)},\qquad \ell=\lceil\log_2(j+1)\rceil.       \tag{4}
\]
Indeed \((2^\ell-1)A\) is exactly the sum of the pointwise dilates \(2^i\cdot A\) for \(0\le i<\ell\). Both sides realize every digit between zero and \(2^\ell-1\) at every original position. For finite sets \(Z,U,V\), Ruzsa's triangle inequality gives \(|Z+U+V|\le |Z+U|\,|U-U+V|/|U|\). With \(U=2^i\cdot A\), \(V=2\cdot U\), the second factor is at most \(|4A|/a_m\le K^4\), using symmetry. Start with one digit plane. This proves (4). [Digit-plane bounds on the full list](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md#controlling-larger-digits-on-consecutive-powers)

For \(E=A_h\), the direction theorem for \(E^2\) gives a family of \(D\ge a_h^2-a_h\) nonzero slopes
\[
             t=(s_1-s_2)/(s_3-s_4),\qquad s_i\in E .
\]
Here \(|E|^2<p\). Each difference has a signed polynomial representative on the first \(h\) sites. For each \(0\le i<h\) we have \(y^i B\subset A\). Hence \((s_j-s_{j+1})B\) lies in a translate of \(h A\), for each of the two chosen differences. Thus \(B+tB\), after multiplying by its denominator, lies in a translate of \(2h A\). Since \(\sqrt D\le b\) is available after choosing precisely \(a_h^2-a_h\) of the slopes and \(b^2\le p^{2/5}\), (3) gives \(|2h A|\gg b a_h\). Apply (4) with \(j=2h\). Subadditivity \(a_m\le a_h a_{m-h}\) gives the other side of (1). [Di Benedetto, Solymosi and White, Theorem 1](https://arxiv.org/abs/2001.06994)

The family also supplies \(D\) distinct multipliers \(xt\) for the full observed set. For \(C_0=A+xA\), the two signed differences give \(|B+xtB|\le |h C_0|\). One has \(|4C_0|\le a_m K^9\). To see this, choose nonempty \(A'\subset A\) of minimum expansion by \(xA\), so that \(|A'+4xA|\le K^4|A'|\). Ruzsa's triangle inequality gives \(|4A+4xA|\le |4A-A'|K^4\le |5A|K^4\). Applying the digit-plane argument to \(C_0\), which is itself a binary cube image of size \(a_m K\), now gives
\[
 \frac{|B+xtB|}{a_m}\le K^{1+8(\ell_h-1)},\qquad
 \frac{|A+xtA|}{a_m}\le R_h^2 K^{5+8(\ell_h-1)},
 \qquad \ell_h=\lceil\log_2(h+1)\rceil .                               \tag{5}
\]
For the second inequality, twice apply the triangle inequality to bound \(|A+xtA|\) by \((|A-B|/b)^2 |B+xtB|\), and use \(|A-B|\le|2A|\le a_m K^2\). For the monomials separately, \(|B+xy^{i-j}B|=|y^j B+xy^i B|\le a_m K\) for every \(0\le i,j\le h\). These \(2h+1\) distinct slopes yield \(K R_h\gg\sqrt h\) from (3).

The same direction argument can put a two-lane set on one side of the grid. Write \(C_j=A_j+xA_j\), fix \(1\le j<m\), and set \(h=\min(j,m-j)\). Take the smaller of \(C_j,A_{m-j}\) to generate the directions from its square and project the square of the larger set. Both have size at most \(2^{2m}\le p^{2/5}\), so (3) and the direction theorem give a projection of size at least \(c|C_j|a_{m-j}\).

On clearing its denominator, every projected value is a sum of two products. Each product multiplies a tape from one side by a difference of tapes from the other, with the choice of sides determined by their sizes. Treat the two lanes of \(C_j\) separately. At each power of \(y\) in each lane, the convolution of a length-\(j\) word with a length-\((m-j)\) word contains at most \(h\) terms. Each term has absolute value at most one. The sum of two products therefore has coefficient in \([-2h,2h]\) at each site, on each lane, through degree \(m-2\). Adding the same coefficient \(2h\) at all those positions puts the cleared projection in a translate of \(4h C_m\). Applying the digit-plane estimate for the binary cube image \(C_m\) gives
\[
       |C_j|a_{m-j}\ll |4h C_m|\le a_m K_m^{1+8(\lceil\log_2(4h+1)\rceil-1)} .
\]
Since \(a_m\le a_j a_{m-j}\), this proves the first bound of (7). With \(Q=C K_m^{C\ln(2m)}\), (2) now counts all \(m\) widths and gives its second bound.

## How many widths can have small expansion?

The same proofs hold with upper width \(j\le m\). The every-prime binary rank bound gives \(\ln a_h\ge c_0 h/f(h)\) for every \(h\le m\). Its hypotheses are \(h\le C_0'\ln p\) and \(\operatorname{ord}_p(y)\ge h\), both satisfied here. Only this step in the proof of (2) uses the Dobrowolski scale. [Every-prime rank bound at all logarithmic widths](../../solved-conjectures/research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

Put \(q=\ln(2Q)\), and choose \(h=\lceil C_1(1+q)\ln(2+q) f(q)\rceil\), with \(C_1\) a sufficiently large absolute constant. Then \(f(h)\ll f(q)\) and \(c_0 h/f(h)\ge 2C(1+q\ln(2h))\), with \(C\) as in (1). For large \(q\) this follows from \(\ln h\sim\ln q\); the bounds are uniform after increasing \(C_1\) on the bounded range, since the linear increase in \(C_1\) dominates powers of its logarithm. If \(2h\le j\le m\) and \(K_j\le Q\), (1) gives \(\ln(a_j/a_{j-h})\ge c_0 h/(2 f(h))\). Over all such widths the sum of these increments is at most \(h\ln a_m\), since every nonnegative one-site increment occurs at most \(h\) times. The number of these widths is therefore \(O(f(h)\ln a_m)\).

If \(m\ge2h\), then \(\ln a_m\ge\ln a_h\ge c_0 h/f(h)\) absorbs the first \(2h\) widths as well. If \(m<2h\), the rank bound at \(m\) gives \(m\ll f(m)\ln a_m\ll f(h)\ln a_m\). Together these prove (2).

## Injecting a product of binary blocks into one larger-alphabet word

For a partition \(m=h_1+\cdots+h_k\) into positive integers with a longest piece first, the original prime and terminal factor satisfy
\[
 0\le \sum_{i=1}^k\ln a_{h_i}-\ln a_m
   \le C\ln K_m\sum_{i=2}^k\ln(2h_i).                          \tag{9}
\]
In particular, writing \(H_m=(\ln a_m)/m\), one has
\[
 \left|\ln a_j-j H_m\right|\le C\big(1+\ln K_m\,\ln(2\min(j,m-j))\big)
                   \qquad (1\le j<m).                                 \tag{10}
\]
Both estimates follow from an elementary argument on the prime cycle and the digit structure at the given prime. The coefficient of the logarithmic error in (9) and (10) can also be taken to be \(C\ln(|4A_m|/a_m)\), by keeping the exact digit-plane factor in (4). The same substitution in the partition proof gives (8) with \(f(\ln(2|4A_j|/a_j))\) in its denominator. In fact (9) and (10) hold for every nonzero base \(y\) with \(2^{2m}<p\), and for \(K_m=|A_m+zA_m|/a_m\) with any nonzero scalar \(z\), including \(z=1\). Equation (11) additionally needs \(\operatorname{ord}_p(y)\ge m\). Under this order hypothesis the earlier rank bound also applies and gives (8) at any such \(z\).

To prove (9), start with \(F=A_{h_1}\) and choose one polynomial representative in \(y\) for each residue in \(F\). At a subsequent stage let \(s\) be the total width processed, so that the representatives have degree below \(s\). Let their coefficient absolute values be at most \(U\), initially one. For the next width \(h=h_i\), put \(E=A_h\); the order of the pieces ensures \(h\le s\). Consider the finite set of slopes
\[
 R=\{(f_1-f_2)/(e_1-e_2):f_i\in F,\ e_i\in E,\ e_1\ne e_2\}.
\]
It contains zero, since \(0,1\in E\). Inductively \(|F|\le2^s\), so \(|R|\le(|F||E|)^2\le2^{2m}<p\). Because translation by one generates the prime additive group, there is \(\xi\in R\) with \(\xi+1\notin R\). Thus \((f,e)\mapsto f+(\xi+1)e\) is injective. Pick representatives for one expression \(\xi=(f_1-f_2)/(e_1-e_2)\). After multiplication by the nonzero denominator, the resulting \(|F||E|\) distinct outputs have polynomial representatives
\[
               (e_1-e_2)f+(f_1-f_2)e+(e_1-e_2)e .
\]
The first two products have degree below \(s+h\); so does the third because \(h\le s\). In each product one factor has length at most \(h\). Thus the coefficient magnitudes in the resulting sum are at most \(hU+2hU+h\le 4hU\). Its cardinality is at most \(2^{s+h}\), as required for the next step. This use of a missing slope is the prime-field sum-product argument with the degrees and coefficients retained at each step. [Glibichuk and Konyagin, additive properties of product sets](https://arxiv.org/abs/math/0702729)

All \(\prod_i a_{h_i}\) input tuples have now been injected, with coefficients bounded in absolute value by \(U=\prod_{i=2}^k(4h_i)\). Translating by the fixed word with every digit equal to \(U\) puts the output set in \(2U A_m\). For \(k\ge2\), (4) gives the upper bound in (9). The case \(k=1\) is equality. Splitting a binary word into pieces gives the lower bound.

To obtain (8) by this route, write \(q=\ln(2K_m)\) and choose \(h=\lceil C_1(1+q)\ln(2+q) f(q)\rceil\) as in the width count, increasing its absolute constant if necessary. For \(m\ge 2h\), partition into \(\lfloor m/h\rfloor\) copies of \(h\) and a final positive remainder if one occurs. Equation (9) gives
\[
   \ln a_m\ge \lfloor m/h\rfloor\,[\ln a_h-C(1+q\ln(2h))].
\]
The rank bound \(\ln a_h\ge c_0h/f(h)\) gives \(H_m\gg1/f(h)\gg1/f(q)\). For \(m<2h\), apply the rank bound at \(m\) itself. The entire proof works with \(j\le m\) as the terminal width, establishing (8).

For (10), set \(\delta(t)=\ln a_t-t H_m\) with \(\delta(0)=0\). For \(1\le j\le m/2\), write \(m=k j+r\) with \(k\ge2\), \(0\le r<j\). Take \(k\) parts of length \(j\) and, if \(r>0\), a last part of length \(r\). Both inequalities of (9) now give
\[
     0\le \delta(j)+\frac{\delta(r)}{k}
             \le C(1+\ln K_m\,\ln(2j)).
\]
Induction on \(j\), using \(1/k\le1/2\), gives \(|\delta(j)|\le 2C(1+\ln K_m\ln(2j))\). For \(m/2<j<m\) use (9) on two parts, with \(h=m-j\) in second position, to bound \(\delta(j)+\delta(h)\), then use the bound already proved for \(\delta(h)\). This proves (10). Equations (7) and (10) also locate \(\ln|A_j+xA_j|\) to the same additive precision around \(jH_m\).

## A pointwise bound using only monomials in the prime field

Without any rank estimate, the block injection yields the explicit inequality
\[
                 H_m\ge \frac{1}{2\lceil\mathrm e K_m^8\rceil}.             \tag{11}
\]
For an integer \(2\le h\le m\), take \(k=\lfloor m/h\rfloor\) equal blocks with input set \(E=\{1,y,\ldots,y^{h-1}\}\). There are \(h\) distinct choices since the order of \(y\) exceeds \(m\). The pivot in (9) still produces an injection: \(|F||E|\le h^k\le 2^{kh}\le2^m\). This time multiplying by \(e_1-e_2\) gives a difference of two monomial translates, multiplying by \(e\) gives a single monomial translate, and \((e_1-e_2)e\) has coefficients of magnitude at most one. If the current coefficient bound is \(U\), the new bound is therefore \(4U+1\), independently of \(h\). Starting at one gives \(U_k=(4^k-1)/3\) for the final bound. In particular \(2U_k+1\le4^k\). All \(h^k\) outputs occupy at most the original \(m\) sites. Translating the signed coefficients and using (4) thus gives
\[
                \ln a_m\ge k\ln h-(8k-4)\ln K_m.
\]
Choose \(h=\lceil\mathrm e K_m^8\rceil\). If \(m\ge h\), then \(k\ge m/(2h)\) and the preceding inequality gives \(\ln a_m\ge k\). If \(m<h\), then \(\ln a_m\ge\ln2\ge m/(2h)\). This proves (11) throughout. Keeping the exact append factor \(D=|4A_m|/a_m\) from (4) sharpens the denominator of (11) to \(2\lceil\mathrm e D^2\rceil\), since \(h^k\le a_m D^{2k-1}\). Its only inputs are distinctness of the monomials, the missing-slope argument in the prime field, and the digit-plane doubling bound (4).

## A second proof of the pointwise estimate from the individual-prime lift

The quantitative lift holds for each shorter width \(j\) as well. To check this, read its proof with \(n=5j\): the Cauchy–Davenport step uses \(2a_j\le p\), the determinant contradiction uses \(\ln p\ge5j\ln2\), and the lattice and Gaussian estimates use the observed word only. The absolute lower threshold on word length suffices uniformly in \(p\). For a high-order mark, \(\operatorname{ord}_p x>p^{1/3}\) rules out a cyclotomic factor of degree \(O(j)\), since \(q\le 2\varphi(q)^2\). [Individual-prime lift, (1) and (5)](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md)

Write \(v_j=\ln K_j\). If \(v_j\le(\ln a_j)/5000\), the lifted nontorsion unit \(\alpha\) satisfies \(d=[\mathbb Q(\alpha):\mathbb Q]\le 3 v_j\). The relative measure estimate at stride five gives \(\ln M(\alpha)\le C(\ln a_j)/j\), since \(\kappa\ln\ln(10/\kappa)\) is bounded for \(0<\kappa=v_j/\ln a_j\le1/5000\). Dobrowolski's degree bound, with bounded degrees included by the elementary finiteness property of measure, gives \(\ln M(\alpha)\ge c/f(d)\ge c'/f(\ln(2K_j))\). [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

If \(v_j>(\ln a_j)/5000\), the every-prime rank estimate already used for (2) gives \(v_j\gg j/f(j)\). Also \(v_j\le\ln a_j\le j\ln2\). Hence \(\ln v_j\sim\ln j\) as \(j\to\infty\) in this case, giving \(f(j)\ll f(\ln(2K_j))\). Apply the rank bound once more to obtain (8). Decreasing the absolute constant covers bounded \(j\) in both cases. At \(K_j\le Q\), rearrange (8) using \(\ln a_j\le\ln a_m\) to get the asserted terminal interval. The last statement follows by inverting \(f\) as in (2).

## Ratios with several independently chosen exponents

Fix \(k\ge1\), put \(W=2(k+1)^2\), and let

\[
 N=\min\{h-1,\lfloor\ln p/(8\ln W)\rfloor\},\qquad
                        N\ge16(4^k+k^2).
\]

Use polynomials \(F_{\boldsymbol i}(T)=1+\sum_{j=1}^k T^{i_j}\) with pairwise distinct \(1\le i_j\le N\). Let \(\mathcal D\) consist of the nonzero quotients \(F_{\boldsymbol i}(y)/F_{\boldsymbol j}(y)\) with nonzero denominator. Then for an absolute \(C\),

\[
 \begin{split}
 |\mathcal D|&\ge N^{2k}\exp[-Ck^5\ln(2k)],\\
 |B+tB|&\le a_m K^{4\lceil\log_2(2k+3)\rceil},\qquad
 |B+xtB|\le a_m K^{8\lceil\log_2(k+2)\rceil}\qquad(t\in\mathcal D).                     \tag{6}
 \end{split}
\]

To transfer the ratio equalities, take the nonzero integer polynomials of degree at most \(2N\) and coefficient one-norm at most \(W\). If any such polynomial vanishes at \(y\) modulo \(p\), choose one, and take a primitive irreducible factor \(P\) vanishing there. This is possible since the coefficients are smaller than \(p\) and removing the content leaves a nonzero multiplier modulo \(p\). The Mahler measure of \(P\) is at most \(W\) by multiplicativity. For each test \(G\) in the same family not divisible by \(P\),

\[
             1\le|\operatorname{Res}(P,G)|
               \le M(P)^{\deg G}\|G\|_1^{\deg P}
               \le W^{4N}<p .
\]

It follows that every test vanishing at \(y\) is divisible by \(P\), and the converse follows by Gauss's lemma. A root \(\gamma\) of \(P\) is nonzero and nontorsion. Indeed if \(P\) were cyclotomic of order \(q\), then \(q\le2\varphi(q)^2\le8N^2\) and the order of \(y\) would divide \(q\), whereas it exceeds \(p^{1/3}/5\). If there is no vanishing test in the family, take \(\gamma=W+2\), at which no test vanishes by leading-term domination. In both cases zero values of the \(F\)'s and equality of all their defined quotients agree at \(y\) and \(\gamma\). Each cross product has degree at most \(2N\) and one-norm at most \(W\).

At \(\gamma\) the set \(H=\{\gamma^j:1\le j\le N\}\) has \(N\) elements. For ordered tuples \(X,Y\in H^k\) put \(F(X)=1+\sum_i X_i\) and \(t=F(X)/F(Y)\). Discard tuples with repeats within either list, a zero numerator or denominator, or \(t=1\). These conditions cost at most \((k(k-1)+3)N^{2k-1}\) by fixing all but one variable. The others satisfy

\[
                       \sum_i X_i-t\sum_j Y_j=t-1 .
\]

For a nonempty choice of terms on the left, a zero subsum implies

\[
    \left(\sum_{i\in I}X_i\right)\left(1+\sum_jY_j\right)
     -\left(1+\sum_i X_i\right)\left(\sum_{j\in J}Y_j\right)=0.
\]

This polynomial is nonzero because its linear part is \(\sum_{i\in I}X_i-\sum_{j\in J}Y_j\). The degree-two polynomial zero bound on the grid \(H^{2k}\) gives at most \(2N^{2k-1}\) tuples per choice, and there are fewer than \(4^k\) nonempty proper choices. At least half of the \(N^{2k}\) ordered tuples therefore give a nondegenerate solution with nonzero \(t,t-1\). For a fixed such \(t\), divide by \(t-1\) and apply the unit-equation bound in the group \(\langle\gamma\rangle^{2k}\) of rank \(2k\). There are at most \((16k)^{4(2k)^4(4k+1)}\) nondegenerate solutions. Every coordinate determines its exponent. Division proves the first part of (6) after transfer. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

Every \(F_{\boldsymbol i}(y)B\) lies in \((k+1)A\). After clearing the denominator apply (4) with \(j=2k+2\), or the digit-plane estimate for \(C_0\) with \(j=k+1\) for the \(x\)-weighted projection. This proves (6). Distinct exponents and \(N<h\le m-h\) also give \(F_{\boldsymbol i}(y)\in B\), so \(\sqrt{|\mathcal D|}\le b\). Combining (3) and (6) yields
\[
        \ln R_h+4\lceil\log_2(2k+3)\rceil\ln K
                      \ge k\ln N-C k^5\ln(2k).
\]
Thus one can produce many explicit slopes with prescribed sparse representatives even without using a rank estimate for the full prefix. For example take \(k\) of order \((\ln h/\ln\ln h)^{1/4}\) with a sufficiently small implied constant. Then \(N\gg h/\ln(2k)\) and the right side is at least \(c(\ln h)^{5/4}/(\ln\ln h)^{1/4}\) for all sufficiently large \(h\).
