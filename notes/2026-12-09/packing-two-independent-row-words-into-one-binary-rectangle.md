# Packing two independent row words into one binary rectangle

Write \(S_j(y)=\{\sum_{i<j}e_i y^i:e_i\in\{0,1\}\}\) and \(Y_j(y)=|S_j(y)|\). At an odd prime \(p\), take \(x\in\mathbb F_p^\times\), \(b\ge1\), \(l\ge2\), \(A=S_b(x)\), \(a=|A|\), and \(z=x^b\). The following alternative uses the single interval of \(bl\) binary sites. Either
\[
                  Y_{bl}(x)\gg \min(a^2,5^l),                            \tag{1}
\]
or \(z\) is a root of a nonzero integer determinant
\[
    P Q'-P'Q,\qquad \deg(PQ'-P'Q)\le2l-2,\qquad
    \|PQ'-P'Q\|_\infty\le2l.                                             \tag{2}
\]
Here \(P,Q\) are relatively prime signed polynomials on the first \(l\) sites with disjoint supports, and so are \(P',Q'\). In fact each pair can be chosen relatively prime modulo 2. The alternatives can overlap. There is no excluded set of primes. A row with weights \(1,x,\ldots,x^{b-1}\) can be replaced by any prescribed list of field entries if its \(l\) column copies are multiplied by \(1,z,\ldots,z^{l-1}\).

The gain in \(1\) concerns the two row words themselves. In particular, when \(a=2^b\) and \(1<b/l<\log_2(5/2)\) stays in a compact subinterval, the first alternative exceeds \(aY_l(z)\) by an exponential factor in \(l\). This compares with the [product lower bound for one pinned rectangle](pinned-products-of-a-prefix-and-its-decimation-in-one-binary-rectangle.md). At natural width, the alternative \(2\) remains relevant for a slow algebraic source.

## An implementable set of projective directions

Let \(\mathcal D_l(z)\) be the set of slopes \(P(z)/Q(z)\in\mathbb F_p^\times\) over all choices with disjoint signed supports and both values nonzero. For **any** one such choice, the \(bl\) sites realize a translate of \(P(z)A+Q(z)A\) with independent inputs. At column \(j\) copy the first input row if the \(j\)-th coefficient of \(P\) is positive and complement that row if it is negative. Do the same with the second input when \(Q\) occupies the column. The other columns are zero. Each complement contributes a fixed translation. In particular for any endpoint law on \(A\) with collision probability \(U\), if \(D=|\mathcal D_l(z)|>0\) some choice produces a law with collision probability at most
\[
                         U^2+(1-U)^2/D .                                  \tag{3}
\]
Indeed, a double sample agreeing on both inputs contributes \(U^2\) at every slope. Pairs differing on both inputs collide at at most one slope, and pairs differing on just one input never collide. For uniform inputs this gives
\[
                  Y_{bl}(x)\ \ge\ \frac{a^2D}{D+(a-1)^2}.
\]
If \(D>|(A-A)^\times/(A-A)^\times|\), one choice is injective on the entire Cartesian square. Here \(B^\times=B\setminus\{0\}\).

The following count gives the base five in \(1\). Sample the two signed polynomials by choosing each coefficient pair independently from \(0,\pm e_1,\pm e_2\), uniformly. Modulo 2 the three possible columns have probabilities \(1/5,2/5,2/5\). An absolute positive proportion of all \(5^l\) pairs are relatively prime modulo 2. To see this, divisibility of both by \(T\) costs probability \(1/5\). Fix any other irreducible \(G\in\mathbb F_2[T]\) of degree \(r\). In \(V=(\mathbb F_2[T]/G)^2\) a length-\(r\) block has product coordinates in the power basis. Further blocks are its invertible linear images. For \(6r\le l\), Fourier inversion, Hölder on six disjoint blocks and the triangle inequality give probability of a simultaneous zero residue at most
\[
                \kappa^r,\qquad \kappa=(1+2(1/5)^6+(3/5)^6)/4<.262 .
\]
The four single-coordinate Fourier values are \(1,1/5,1/5,-3/5\). For all \(r\le l\), conditioning on the tail beyond the first \(r\) columns gives the alternative bound \((2/5)^r\). There is just one other linear irreducible and at most \(2^r/r\) irreducibles of degree \(r\). Thus the total probability of a common factor is bounded by
\[
  1/5+\kappa+\sum_{r\ge2}(2\kappa)^r/r
         +\sum_{r>l/6}(4/5)^r/r < 0.7+o(1).
\]
The zero pair is already covered by divisibility by \(T\). Each nonzero signed polynomial is monic up to sign, so any common nonconstant factor over the rationals would retain positive degree modulo 2. Apart from the four coprime pairs on the axes, each rational projective direction has at most two such representatives, related by global sign. Hence there are \(\gg5^l\) distinct directions over \(\mathbb Q(T)\). Reducing the absolute constant handles all \(l\ge2\), since the pairs \((T,1),(1,T)\) have different formal directions.

If \(2\) fails at \(z\), these formal directions remain distinct in \(\mathbb P^1(\mathbb F_p)\). A pair cannot specialize to the origin since its determinant against a distinct direction would then vanish. Removing the two axes therefore leaves \(\gg5^l\) nonzero slopes for all sufficiently large \(l\), giving \(1\) by \(3\). Bounded \(l\) is absorbed in \(1\) by its absolute constant. The same proof applies natively whenever every determinant under consideration remains nonzero, in particular if the degree of the native \(z\) exceeds \(2l-2\). At any given prime with \(p>2l\), at most \(O(bl\,25^l)\) values of \(x\) violate this determinant condition, by counting roots in \(2\) after substituting \(T^b\). This exceptional-count estimate can exceed \(p\).

## The full rank of a binary bilinear encoding

There is also a direction family that uses all moving pins of the earlier single rectangle. Put \(A'=2A-\sum_{i<b}x^i\) and \(B'=2S_l(z)-\sum_{j<l}z^j\). For independently varying \(a_1,a_2\in A'\) and \(c_1,c_2\in B'\), one fixed nonzero scaling and translation of
\[
                   a_1(c_1+c_2)+a_2(c_1-c_2)                            \tag{4}
\]
belongs to \(S_{bl}(x)\). At each cell the expression in the independent sign bits takes values \(\pm2\), so dividing by four and adding \(1/2\) converts it to a bit. In particular the Cayley transform of all ratios \(c_1/c_2\), including the available projective axes, gives the slopes of these projections. Formula \(3\) applies to its distinct non-axis slopes as well. Every column in \(4\) routes to exactly one of the two rows with a sign. Allowing an unused column gives the larger projective family above.

The rank two in \(4\) is sharp for bi-affine encodings of independent input words at each cell. In fact suppose a bi-affine form
\[
          c+u^Ts+v^Tt+s^TMt,\qquad s\in\{\pm1\}^r,\quad t\in\{\pm1\}^k
\]
on these independent sign cubes takes at most \(h+1<p\) values in \(\mathbb F_p\). Its mixed matrix \(M\) has at most \(2h\) nonzero rows and at most \(2h\) nonzero columns. For fixed \(t\), every nonzero coordinate of \(u+Mt\) contributes a two-element summand to the value set as \(s\) varies. Cauchy–Davenport gives at most \(h\) such coordinates. Under uniform \(t\), each row of \(M\) containing a nonzero entry gives a nonzero coordinate with probability at least one half, by conditioning on the other signs. Averaging proves the row bound and transposition proves the column bound. The sum of \(h\) Hadamard forms \(4\) on disjoint pairs of input signs has rank \(2h\) and precisely \(h+1\) values, so the resulting rank bound is sharp. This restriction concerns a bi-affine local rule on genuinely independent sign inputs.

For \(h=1\) every rank-two instance reduces to \(4\) up to input signs, permutations, scaling and translation. Precisely two row coefficients are then active with probability \(1/2\) each, with disjoint active sets. For a nonconstant affine row to vanish on half the sign inputs, conditioning on an active coordinate shows that the partial sums from the other coordinates have at most two possible values. Cauchy–Davenport leaves at most one further mixed coordinate. If only one coordinate occurs, its zero set fixes that sign and the other row must vanish on the opposite half cube. The latter can then involve only the same coordinate, contrary to rank two. Thus the first row has two coordinates. Their two possible partial sums must be the two opposite values of the chosen coefficient, forcing zero constant term and equal coefficients up to sign. The second row, vanishing on the complementary half, has the opposite two-coordinate pattern. The two possible nonzero magnitudes agree up to sign since the full output has just two fixed values. For each fixed \(t\), varying its one active row attains both output values, forcing their midpoint to be the same for all \(t\). This removes any remaining column-only affine term, and a row-only term outside the two active rows is likewise impossible.

## Exact decoding for random column assignments at the binary width

Let \(H=\ln M(\alpha)<(\ln 2)/2\) for a fixed nontorsion algebraic unit. For \(n=\lceil\log_2p\rceil\), fix \(C>0\), \(b=\lfloor\sqrt{Cn}\rfloor\), and \(l=\lfloor n/b\rfloor\). At every sufficiently large prime and every reduction \(x\) of \(\alpha\), distinct formal selector directions remain distinct at \(x^b\), even if the pairs have common factors. Indeed any nonzero selector determinant \(R=PQ'-P'Q\) satisfies
\[
 M(R)\le\int_0^1|R(e^{2\pi it})|\,dt\le l.
\]
The pointwise determinant is bounded by the product of the two Euclidean column lengths. Cauchy–Schwarz in the integral and Parseval give the last bound since each signed pair has at most \(l\) occupied sites in total. The log measure of \(\alpha^b\) is at least \(bH/[\mathbb Q(\alpha):\mathbb Q]>\ln l\) eventually. Thus \(R(\alpha^b)\ne0\). Its nonzero integral norm in \(\mathbb Q(\alpha)\) has log magnitude at most
\[
                (2l-2)bH+[\mathbb Q(\alpha):\mathbb Q]\ln(2l^2)<\ln p.
\]
This preserves all the nonzero determinants at the given prime. The constant coordinate pairs are also admissible selectors, so nonzero individual components stay nonzero. For any fixed \(H>0\) the same conclusion holds outside \(\exp(O_{\alpha,C}(\sqrt{\ln X}))\) primes in \(X<p\le2X\), since each determinant costs \(O_{\alpha,C}(1)\) prime divisors in that dyad, with at most two relevant widths and \(25^l\) pairs at each.

Here is a quantitative consequence for the uniform random assignment from the five column symbols. Suppose all the nonzero formal determinants remain nonzero after evaluating at \(z\). Put \(D_A=(A-A)\setminus\{0\}\). For any integer \(t\ge1\), the probability that the two resulting inputs fail to pack injectively is at most
\[
  5^{-l}+5(4/5)^t+(2+|D_A|^2)3^{t+1}/5^l.                             \tag{5}
\]
In fact the probability of a nonzero pair with rational polynomial gcd of degree at least \(t\) is at most \(\sum_{r=t}^l 2^r(2/5)^r\). The monic gcd retains its degree modulo 2 since the signed polynomials are monic up to sign. For any prescribed monic divisor of degree \(r\), conditioning on the tail uniquely prescribes the first \(r\) parity columns in the power basis. This argument also handles divisors with zero constant coefficient. Among pairs with rational gcd degree below \(t\), a fixed formal direction has at most \(3^{t+1}\) representatives. All are polynomial multiples of the same relatively prime pair by a multiplier of degree at most \(t\). This is a rational vector space of dimension at most \(t+1\) in coefficient coordinates, hence some \(t+1\) or fewer individual ternary coefficients determine the whole pair. The two projective axes and at most \(|D_A|^2\) non-axis slopes can fail injectivity. No further formal direction maps to one of those exceptional directions since distinct directions survive evaluation. Including the all-zero pair proves (5).

For instance, take any fixed real Pisot or Salem unit \(1<\alpha<\sqrt2\). Such units include the real root of \(T^3-T-1\). They have \(H=\ln\alpha\). Choose \(C\) so that
\[
                      \ln2 < CH < \tfrac12\ln5 .
\]
At every sufficiently large prime reduction, with probability \(1-\exp(-c_{\alpha,C}l)\) over the uniform five-state column choices, the encoded value determines **every** ordered pair of the independent row endpoints, simultaneously. Its support then has exactly \(a^2\) elements. In fact the number of signed row endpoints, and hence \(|D_A|\), is at most \(\exp(bH+O_\alpha(\ln(2b)))\), by the conjugate box and integral norm. The binary row support satisfies \(\ln a=bH+O_\alpha(\ln(2b))\): the real subset sums have gaps at most one by successive overlapping ranges, and the upper bound follows from the signed count. The original row partition survives reduction since each nonzero difference has norm at most \(b^{[\mathbb Q(\alpha):\mathbb Q]}e^{bH}<p\). Also \(Y_l(z)=2^l\): the conjugate \(\alpha^b>2\) separates all column words natively, and the degree-\((l-1)b\) signed differences have norm at most \(l^{[\mathbb Q(\alpha):\mathbb Q]}e^{blH}<p\). In (5) choose \(t=\lfloor c_0l\rfloor\) with \(c_0>0\) small enough that \(2CH+c_0\ln3<\ln5\). All errors decay exponentially in \(l\). The support \(a^2\) of a successful encoding exceeds \(aY_l(z)\) by the factor \(\exp((CH-\ln2+o(1))l)\). The statement concerns the abundance of two-input encodings on this prescribed rectangle. The total binary support at a fixed source can already grow exponentially in \(n\).

## Several independent rows at the coupon-collector threshold

For a fixed \(q\in(0,1)\) and \(r\) row inputs in \(A=S_b(x)\), independently leave each of the \(l\) columns vacant with probability \(q\); otherwise assign it one uniformly random label from \(1,\ldots,r\). Copy that input row or its complement. The signs can be prescribed arbitrarily after the column assignments and before the row words are sampled. Use one fixed binary representative per endpoint of \(A\). This construction defines an affine map from \(A^r\) into the original binary support \(S_{bl}(x)\). It is a different local rule from (4), since each column routes to exactly one chosen row after the assignments are fixed.

Suppose every signed return of width at most \(bl\) at \(x\) splits into two returns across every run of \(b\) consecutive zero sites. For \(r\to\infty\), assume
\[
                (1-q)l/r=\ln r+c+o(1),\qquad c\in\mathbb R .
\]
With probability \(1-o(1)\) two inputs have identical outputs exactly when they agree on all labels used by the assignment. In particular the probability of injectivity tends to
\[
                                \exp(-e^{-c}).                            \tag{6}
\]
The only sampling is that of the column assignments. The exceptional probability for the partition assertion is \(O_{q,c}(\sqrt{\ln r/r})\). An absent input label always prevents full recovery since \(A\) has at least two endpoints.

To see the deterministic obstruction to a collision, suppose two inputs differ on a nonempty set \(S\) of used labels, ignoring absent ones. In every column assigned outside \(S\) use the identical representative on both sides. A column assigned to \(S\) and isolated between two inactive columns cannot occur: splitting at the vacant difference blocks on its sides forces the isolated row difference to vanish at \(x\), contrary to the choice of \(S\). This also applies to an isolated active column at the start or end, where only the existing neighbor is needed. Therefore the positions assigned to \(S\) form a union of disjoint intervals all of length at least two. There are at least \(|S|\) such positions since these labels are used.

For a fixed set of size \(s\) the active positions are independent Bernoulli with parameter \(\theta=(1-q)s/r\). Put \(v=\theta/(1-\theta)\). For \(u\ge1\) with \(uv<1\), the probability that there are at least \(s\) active positions and no singleton component is at most
\[
       (1-\theta)^l u^{-s}
          \exp\!\left(\frac{l(uv)^2}{1-uv}\right).
\]
In fact the sum of \((uv)^{\#\mathrm{active}}\) over unions of maximal intervals of length at least two is at most the product of \(1+(uv)^j\) over all intervals of lengths \(j\ge2\). For \(s\le r^{1-\epsilon}\) and fixed \(\epsilon>0\) use \(uv=\sqrt{s/l}\). Then \(u\ge1\) uniformly for large \(r\). Multiplying the bound by \(\binom rs\le(er/s)^s\) and using \((1-\theta)^l\le r^{-s}\exp(O_c(s))\) gives at most
\[
                      \big(C_{q,c}\sqrt{\ln r/(rs)}\big)^s .
\]
For \(s\ge r^{1-\epsilon}\), disjoint triples independently show an inactive–active–inactive pattern with probability \(\theta(1-\theta)^2\ge q^2\theta\) per triple. No singleton thus costs at most \(\exp[-(q^2/4)s\ln r]\) for all large \(r\). Choose \(\epsilon<q^2/8\); this last bound absorbs \(\binom rs\) and the sum over these \(s\) is negligible. The small-\(s\) bounds sum to \(O_{q,c}(\sqrt{\ln r/r})\), proving the partition assertion. If \(U\) counts the absent labels, then for every fixed \(j\) its falling factorial moment is \((r)_j(1-(1-q)j/r)^l\to e^{-cj}\). Consequently \(U\) tends in law to \(\mathrm{Poisson}(e^{-c})\), giving (6). On the same event of probability \(1-o(1)\) the exact encoded cardinality is \(a^{r-U}\) and any prescribed independent endpoint laws retain their full joint entropy on the used rows.

For an actual prime instance fix any nontorsion algebraic unit \(\alpha\) of degree \(d\), log measure \(H<\ln 2\), and \(u_0\) conjugates on the unit circle. At every sufficiently large prime reduction \(x\), take \(bl\le n=\lceil\log_2p\rceil\). At such widths \(n^d e^{(n-1)H}<p\) ensures that each equality between binary words lifts to \(\alpha\). Put
\[
          K_\alpha=\prod_{|\lambda|\ne1}
                  \max\!\left(1,\frac1{\big||\lambda|-1\big|}\right)
\]
over its conjugates. The required splitting holds as soon as \(K_\alpha n^{u_0}e^{-bH}<1\). Indeed if \(W=W_1+T^gW_2\) is a native signed return with \(\deg W_1<g-b\), the identity at each expanding conjugate gives
\[
           |W_2(\lambda)|\le |\lambda|^{-b}/(|\lambda|-1).
\]
At a contracting conjugate its value is at most \(1/(1-|\lambda|)\), and at a neutral one it is at most \(n\). Thus the integral norm of \(W_2(\alpha)\) has modulus below one. Both parts vanish separately. A zero part needs no argument. The two displayed strict bounds also suffice for moving units at any given prime reduction. [Related gap estimate for primitive signed returns](when-two-typical-colliding-binary-words-can-be-joined-by-short-moves.md)

This gives (6) at the binary width with \(b\) a sufficiently large constant multiple of \(\ln n\) and \(l=\lfloor n/b\rfloor\), allowing \(r\) of order \(n/(\ln n)^2\); when \(u_0=0\) a sufficiently large fixed \(b\) suffices and \(r\) can have order \(n/\ln n\). The coupon-collector scale depends on the uniform random label model. A prescribed list of labels can include every input with fewer columns.
