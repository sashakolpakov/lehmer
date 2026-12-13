# Long runs in several power directions at the same binary endpoint

Write \(S_m(x)=\{\sum_{j<m}\epsilon_jx^j:\epsilon_j\in\{0,1\}\}\), \(Y_m=|S_m|\), \(g_m=\ln Y_m\), and \(\delta_m=Y_{m+1}/Y_m-1\). An interval of radius \(L\) in step \(v\) means all \(2L+1\) points with offsets \(jv\), \(-L\le j\le L\). A box is called proper when its coordinate tuples give distinct points.

There are two different conclusions at a slow prime-field word. At the exact supplied width one gets proper boxes of growing rank and side length, with at least \(Y_n^{1-o(1)}\) centers. At most nearby widths, a proportion \(1-o(1)\) of the *uniformly chosen attainable points* accommodate all binary sums of a common prefix and long arithmetic intervals in many directions. The latter statement also keeps the direction of the next digit.

## A proper box at the supplied prime and width

Let \(x\in\mathbb F_p^\times\) have order at least \(n\), and take positive integers \(s,L,M\) with \(2L<p,\ 2sM\le n/2\). Assume
\[
                  M\ge 32L g_n+4s(4L+1)^s .                            \tag{1}
\]
For at least half the integers \(M\le m<2M\), there is a placement \(0\le P\le n-sm\) for which
\[
 \#\{y\in S_n:\; y+\textstyle\sum_{j=1}^s[-L,L]_{\mathbb Z}
                                     x^{P+jm}\subseteq S_n\}
          \ \ge\ Y_n^{\,1-sm/(n-sm+1)} .                              \tag{2}
\]
The box has exactly \((2L+1)^s\) points. Its last direction is allowed to be \(x^n\), one beyond the input. More generally, for each such \(m\), all but an \(\epsilon\) fraction of placements give the bound with the subtracted exponent multiplied by \(1/\epsilon\).

Indeed \(\sum_{m<n}\delta_m\le g_n/\ln2\), since \(0\le\delta_m\le1\). At most \(4Lg_n/\ln2\) widths have \(\delta_m>1/(4L)\). At most \(s(4L+1)^s\) values of \(m\) in the interval admit a nonzero polynomial of degree less than \(s\) and coefficient magnitudes at most \(2L\) vanishing at \(x^m\). The powers are distinct by the order assumption, and each polynomial remains nonzero over \(\mathbb F_p\). This removes less than half the interval under (1). For every remaining \(m\), if \(S_m\) is proper its average run length in step \(x^m\) is \(1/\delta_m\ge4L\). If it is the full field an interval is available as well. In either case choose \(z\) with \(z+[-L,L]_{\mathbb Z}x^m\subseteq S_m\).

Place this same interval in the \(s\) disjoint \(m\)-blocks starting at \(P,P+m,\ldots,P+(s-1)m\), multiplying by the respective starting powers of \(x\). Their Minkowski sum contains the stated box about one center. Properness follows from the exclusion of bounded-coefficient relations at \(x^m\). Add any binary endpoint from the complement of the \(sm\) sites. Distinct complementary endpoints give distinct centers.

For the count, represent each endpoint of \(S_n\) by its lexicographically least tape and make these representatives equiprobable. Put \(h_i=\operatorname{Ent}(U_i\mid U_0,\ldots,U_{i-1})\), so \(\sum h_i=g_n\). For any deleted set \(J\), the remaining binary support has log cardinality at least \(g_n-\sum_{i\in J}h_i\). Indeed a projection of a chosen tape is a least representative for its own partial sum; entropy of the projection is at least the sum of the retained conditional entropies by the chain rule. A uniform \(P\in[0,n-sm]_{\mathbb Z}\) puts any one site in the deleted interval with probability at most \(sm/(n-sm+1)\). Averaging and Markov's inequality give (2) and the placement assertion. [Canonical projection estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-binary-support-itself-is-a-small-cut-in-the-power-cayley-graph.md#a-common-interior-for-many-jumps)

In particular write \(h=g_n/n\to0\). Any \(s,L\) with \(sLh=o(1)\) and \(s^2(4L+1)^s=o(n)\) allow a suitable \(M\) with \(sM=o(n)\) (and the digit bound \(2L<p\) holds in this range). Then (2) gives \(Y_n^{1-o(1)}\) centers even for a proportion \(1-o(1)\) of placements at each of the good strides. For example both \(s\) and \(L\) may be the integer part of \(\min(h^{-1/4},\sqrt{\ln n})\). The conclusion applies in particular at \(n=\lceil\log_2p\rceil,\ \operatorname{ord}_p x>\sqrt p\). It counts uniformly distinct centers, not disjoint boxes. The following result gives a relative proportion of centers as well, with a different shape and averaging over widths.

## Uniform centers with a common binary prefix and whole arithmetic intervals

For \(1\le i<m\), the smaller copy \(V=x^i S_{m-i}\) satisfies \(V+S_i=S_m\). In the cyclic order it has the same number \(b_0=Y_{m-i+1}-Y_{m-i}\) of runs in each of the steps \(x^{i-1}\) and \(x^m\), when proper. This follows from both recursions \(S_{j+1}=xS_j+\{0,1\}=S_j+\{0,x^j\}\). In a run at most \(2L\) sites lack the full centered interval of radius \(L\). On a full field none lack it. Consequently, except for a fraction at most
\[
      1-\frac{Y_{m-i}}{Y_m}+\frac{4L(Y_{m-i+1}-Y_{m-i})}{Y_m}          \tag{3}
\]
of \(y\in S_m\), one has, simultaneously for **both** \(w=x^{i-1},x^m\),
\[
                   y+S_i+[-L,L]_{\mathbb Z}w\ \subseteq\ S_m .
\]
There is no cost for the number of corners of \(S_i\) in (3).

Take \(2r\le m<n\) uniformly and independently choose \(i\) uniformly on \(r\le i<2r\), then draw \(y\) uniformly from the distinct \(S_m\). For \(2r<n\) the probability that either inclusion fails is at most
\[
              \frac{\bigl(2r+4L/\ln2\bigr)g_n}{n-2r}.                 \tag{4}
\]
Indeed \(1-Y_{m-i}/Y_m\le g_m-g_{m-i}\), whose sum over the widths is at most \(i g_n\); the increments in the second term contribute at most \(4L\sum_{m<n}\delta_m\). When \(r=o(n)\) and \((r+L)h\to0\), Markov's inequality, twice if desired, shows that at a proportion \(1-o(1)\) of widths, a proportion \(1-o(1)\) of all their endpoints enjoy the two inclusions for all but \(o(r)\) choices of \(i\). All of these intervals at the same point then carry the very same freely varying binary prefix \(S_{r-1}\). Here the possibly exceptional directions are allowed to depend on the endpoint. For \(r,L\) small constant multiples of \(1/h\), (4) gives the corresponding explicit fixed-error statement. This differs from the [fair-word matching result using independent reserves](a-whole-ball-of-signed-power-sums-inside-one-original-binary-reserve.md), whose sampling weights are on tapes and which provides a full signed ball on its successful sites.

## Long scalar translations and the size of an affine cut

There is a separate consequence at one individual increment. Given a nonempty finite set \(A\) and a permutation \(g\) of its ambient space, put \(e_A(g)=|gA\setminus A|/|A|\). Let the ambient space be a field, \(x,v\ne0\), and assume
\[
          e_A(z\mapsto xz)\le\delta,\qquad e_A(z\mapsto z+v)\le\delta .
\]
For \(r,q\ge2\), take \(r\) consecutive indices \(i\) centered at zero (either choice if \(r\) is even), and independent uniform digits \(J_i\) on \(q\) consecutive integers centered at zero. Then
\[
 \ln |A|\ \ge\
   \operatorname{Ent}\!\left(\sum_i J_i x^i v\right)
      -r\delta\,(r/2+q/4)(1+\ln q).                                  \tag{5}
\]
For \(A=S_m,\ v=x^{-1}\) both defects are at most \(\delta_m\) by the two binary recursions. This applies to each individual step. For general affine cuts the size estimate is independent of their shape.

The half symmetric difference satisfies \(e_A(gh)\le e_A(g)+e_A(h)\) and \(e_A(g^{-1})=e_A(g)\). Conjugating the translation by the scalar \(x^i\) therefore bounds the relative loss for the shift by \(j x^i v\) by \((2|i|+|j|)\delta\). In particular reaching the \(j\)-th multiple pays for moving to the direction just once. For \(U\) uniform on \(A\), let \(Z=U+J_i x^iv\), and write \(e=\Pr(Z\notin A)\). The number \(k_z\) of digit values compatible with \(Z=z\) gives \(\Pr(Z=z)=k_z/(q|A|)\) and a uniform posterior on those digits. On the original \(A\), \(\sum k_z=q|A|(1-e)\); Jensen applied to \(t\ln t\), dropping the nonnegative contributions from integer \(k_z\) elsewhere, gives
\[
 \operatorname{Ent}(J_i\mid Z)\ge(1-e)\ln(q(1-e)).
\]
Thus the entropy gained by adding the digit to \(U\) is at most \(e(1+\ln q)\), including \(e=1\) by continuity. Adding any prior independent noise only decreases this gain by data processing. The final entropy is at least the entropy of the sum of all digits by conditioning on \(U\). Finally \(\mathbb E|J_i|\le q/4\) and \(r^{-1}\sum_i2|i|\le r/2\), proving (5). [Earlier single-increment comparison by binary affine words](../../solved-conjectures/research/lehmer-mahler-measure/what-one-increment-of-binary-power-sums-forces.md#a-finite-estimate-from-two-affine-maps)

If the \(q\)-ary box on these powers is injective, the entropy on the right is \(r\ln q\). For example at an algebraic multiplier of degree \(d\), when \(\delta_m\to0\) take \(r=\min(d,\lfloor1/\delta_m\rfloor)\), \(q=\lfloor1/(\delta_m\ln(1/\delta_m))\rfloor\). The same proof permits \(r=1\). Ordinary power-basis independence yields
\[
 \ln Y_m\ \ge\ r\ln(1/\delta_m)\bigl(1-r\delta_m/2-o(1)\bigr).         \tag{6}
\]
In particular, for \(d\delta_m=o(1)\) the coefficient in front of \(d\ln(1/\delta_m)\) tends to one.

At each prime, at most \(r(2q-1)^r\) nonzero multipliers fail the same injectivity test when \(q\le p\), by the polynomial root count after clearing the initial monomial. The exceptional set is independent of \(A\) and of \(m\). Thus outside \(p^{o(1)}\) multipliers for \(R\to\infty,\ R\ln R=o(\ln p)\), *every* nonempty \(A\) with both defects at most \(1/R\) has \(\ln|A|\ge(1/2-o(1))R\ln R\), using \(r=\lfloor R\rfloor,\ q=\lfloor R/\ln R\rfloor\). The matching construction on arbitrary multipliers gives some sets of size \(\exp(O(R\ln R))\) with both defects at most \(1/R\). It need not give such a set among the actual binary supports. [Affine-cut construction after (4)](../../solved-conjectures/research/lehmer-mahler-measure/which-graph-measures-growth-of-binary-sums-in-a-prime-cycle.md)

More explicitly, fix \(0<\eta<\gamma<1\), put \(Q=\ln p\), \(r=\lfloor\gamma Q/\ln Q\rfloor\), \(q=\lfloor Q/(\ln Q)^2\rfloor\). Outside at most \(p^{\gamma+o(1)}\) multipliers at each prime, every \(A\) with \(|A|\le p^\eta\) and \(v\ne0\) has
\[
     \max\{e_A(z\mapsto xz),e_A(z\mapsto z+v)\}
          \ \ge\ \left(\frac{2(\gamma-\eta)}{\gamma^2}-o(1)\right)
                          \frac{\ln\ln p}{\ln p}.                      \tag{7}
\]
Indeed \(r\ln q=(\gamma+o(1))Q\), and \(\tfrac12r^2(1+\ln q)=(\gamma^2/2+o(1))Q^2/\ln Q\). At \(S_m\) this is a lower bound for the relative increment at every width with \(Y_m\le p^\eta\). The exceptional multipliers could include the high-order marks with subexponential binary support that are central to the uniform growth question.

## A proper mixed box through almost every attainable point at the original width

A smaller proper box admits a proportion \(1-o(1)\) of all the distinct \(S_n\) as centers at the exact width, with no averaging over initial word lengths. It can carry an additional, independently varied set of \(k\) binary digits. Let \(h=g_n/n\), \(K=(2L+1)^s\), and suppose that \(\operatorname{ord}_p(x)\ge n,\ 2L<p\). Sufficient asymptotic conditions are
\[
    (k+K)h=o(1),\qquad k^2 3^k+s^2(4L+1)^s+3^k(4L+1)^s=o(n) .         \tag{8}
\]
Take integers \(k,s,L\ge1\). Then there are \(k\) power positions forming an arithmetic progression \(J\), and \(s\) other positions \(a,a+b,\ldots,a+(s-1)b\), for which
\[
 \begin{gathered}
     \mathcal B=S_J+\sum_{i=0}^{s-1}[-L,L]_{\mathbb Z}x^{a+ib},
     \qquad |\mathcal B|=2^k(2L+1)^s,\\
     \frac{|\{y\in S_n:\ y+\mathcal B\subseteq S_n\}|}{Y_n}=1-o(1).
                                                                         \tag{9}
 \end{gathered}
\]
Both component progressions use actual original sites; their two strides may differ. For example when \(h\to0\), one may take \(k=\lfloor\min(h^{-1/2},\ln n/(8\ln3))\rfloor\) and \(s=L=\lfloor(\ln(1/h))^{1/3}\rfloor\). For this choice all three parameters diverge, and \(\ln(1/h)\le \ln n+O(1)\) already follows from \(Y_n\ge2\). The typical-center conclusion of (9) is stronger than (2); the larger side lengths and ranks in (2) need only the conditions stated there.

Here are the counting details. Among candidate strides \(1\le c\le\lfloor n/(16k)\rfloor\) at most \(k3^k\) admit a nonzero signed relation of degree less than \(k\) at \(x^c\), by the root count. Pick any remaining \(c\). For \(0\le P<\lfloor n/4\rfloor\), the positions \(J=P+c[0,k)\) lie in the first half. Averaging over \(P\), the expected deleted conditional-entropy sum used in (2) is at most \(k g_n/\lfloor n/4\rfloor\). There is such a \(J\) with
\[
          |B|\ge Y_n\exp[-(4+o(1))kh],\qquad B=S_{J^c},\quad |S_J|=2^k.
\]
Use the unnormalized directional escape \(e_i=|(B+x^i)\setminus B|/|B|\) at each \(i\notin J\) (a fraction of endpoints, without averaging over directions). The binary-support cut bound gives \(\sum_{i\notin J}e_i\le\ln|B|/(2\ln2)\le g_n/(2\ln2)\). For this inequality take the lexically first representatives at \(B\). The number of internal binary-cube edges of the chosen family in direction \(i\) is at least \(|B|-|S_{J^c\setminus\{i\}}|\ge |B|e_i\), by projection onto the other bits. A binary family of size \(b'\) has at most \(b'\log_2(b')/2\) internal edges, by slicing and the binary entropy bound \(H_2(u)\ge2u\) in bits for \(0\le u\le1/2\). [Binary-support cut theorem](../../solved-conjectures/research/lehmer-mahler-measure/the-binary-support-itself-is-a-small-cut-in-the-power-cayley-graph.md#counting-internal-edges-in-the-binary-cube)

Now take any \(1\le b\le\lfloor n/(8s)\rfloor\) avoiding the at most \(s(4L+1)^s\) exceptional strides for the wide box. For the start choose \(a\) uniformly among integers in \([n/2,3n/4)\), so that every wide-box position stays outside \(J\). Even at this fixed \(b\), at most \(3^k(4L+1)^s\) starts give a collision between different pairs of guard and wide-box values. In fact all guard differences belong to a list with at most \(3^k\) entries, and every nonzero difference within the wide box at start zero has nonzero value by the choice of \(b\). Equating one such difference times \(x^a\) to a guard difference determines at most one \(a\) since the tested powers are distinct. By (8) the excluded origins and strides have vanishing fractions in their ranges.

Root any spanning tree of the integer grid \([-L,L]^s\) at zero, using coordinate-unit edges. If a translated grid fails to lie in \(B\) for some \(y\in B\), some tree edge crosses from \(B\) to its exterior along the path to an absent vertex. For an edge in coordinate \(i\), the fraction of \(y\in B\) yielding this directed crossing is at most \(e_{a+ib}\). Indeed translation to the parent vertex is injective, and the negative one-step direction has the same escape count as the positive direction. For each \(i\) the mean over starts of \(e_{a+ib}\) is at most \((2/\ln2+o(1))h\) by the preceding sum over all the remaining sites. The tree has just \(K-1\) edges. Hence the missed-center fraction averaged over the starts is \(O(Kh)\). For a proportion \(1-o(1)\) of starts the wide box lies in \(B\) about a proportion \(1-o(1)\) of its centers, and these starts may also be required to pass the collision test. Every such centered box admits every additional translate in \(S_J\) because \(B+S_J=S_n\). Since \(|B|/Y_n=1-o(1)\), this proves (9).
