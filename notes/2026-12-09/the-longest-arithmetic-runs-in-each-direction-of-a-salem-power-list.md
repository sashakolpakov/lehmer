# The longest arithmetic runs in each direction of a Salem power list

Let \(S_n(x)\) be the subset sums of \(1,x,\ldots,x^{n-1}\), and let \(L_{n,j}(x)\) be the maximum number of successive sites in a progression of step \(x^j\) contained in \(S_n(x)\). At a prime count distinct sites. There are two different ranges for the longest run. At a fixed small Salem source, moving the direction inward from one end of the power list initially multiplies the maximum length asymptotically by the Salem number at each step. Farther inside, the unit-circle embeddings impose a bound proportional to \(n\). Both ranges are measured on the original prime-field sums at every sufficiently large reducing prime.

## The scale in all directions

Fix a Salem number \(\beta\), an integer \(k\ge2\) with \(\beta^k<\sqrt2\), and write \(d=2+2s\) for its degree. Define
\[
 I=\frac{\beta}{\beta-1},\qquad
 w_s=\frac{1}{s}\mathbb E\left|\sum_{a=1}^s\cos\Theta_a\right|,\qquad
 t=\min(j,n-1-j),
\]
where the angles are independent uniform variables on the circle. Uniformly over \(0\le j<n\), for any fixed \(\varepsilon>0\) and all sufficiently large \(n\) at this source,
\[
 \begin{split}
 L_{n,j}-1 &\le
       \min\{I(1-\beta^{-n})\beta^t,\ (1+\varepsilon)w_s n\},\\
 L_{n,j}-1 &\ge
 \left\lfloor(1-\varepsilon)
       \min\{I\beta^t,\ (1-1/k)w_s n\}\right\rfloor
                                  \qquad(0<\varepsilon<1).             \tag{1}
 \end{split}
\]
In particular, if \(t\to\infty\) and \(I\beta^t\le(1-1/k)w_s n\), then \(L_{n,j}\sim I\beta^t\). For each fixed nonnegative \(t\), both end directions have eventually exactly
\[
                              L_{n,j}=\lceil I\beta^t\rceil .           \tag{2}
\]
For directions with \(I\beta^t\ge w_s n\), the lower and upper asymptotic coefficients of \(n\) differ by at most the factor \(1-1/k\) in (1). Along any sequence of small Salem numbers with \(h=\ln\beta\to0\), one can take \(k=\lceil(\ln2)/(2h)\rceil-1\). The relative loss is then \(O(h)\), independent of the degree, with the width limit first at each source. Finally \(w_s\sim1/\sqrt{\pi s}\) as \(s\to\infty\) by the central limit theorem and uniform integrability from the second moment. Thus the large-degree interior scale is \(n/\sqrt{\pi s}\).

To prove (1), center the exponents on \([-l,r]\), where \(l=\lfloor n/2\rfloor,\ r=n-1-l\). Divide the expanding, contracting and neutral coordinates by \(\beta^r,\beta^l,n\), respectively. The order \(\mathbb Z[\beta]\) is a full lattice before rescaling. Its rescaled fundamental cells have diameter tending to zero. The convex hull of the scaled binary sums converges to \([0,I]^2\times Z\). Here \(Z\subset\mathbb C^s\) is origin-symmetric and has support function \(h_Z(v)=\tfrac12\mathbb E|\langle v,U\rangle|\), with real inner product and independent uniform circle coordinates \(U_a\). The inner coverage theorem says that every rescaled order point in a fixed compact subset of \((0,I)^2\times\mathrm{int}((1-1/k)Z)\) is represented for all sufficiently large widths. This full inclusion allows a whole progression to be placed simultaneously. [Native inner coverage theorem, (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-order-points-inside-the-salem-binary-zonotope-are-represented.md) · [Limiting convex hull](../../solved-conjectures/research/lehmer-mahler-measure/how-much-of-the-salem-binary-zonotope-remains-unoccupied.md)

In these coordinates a single step is
\[
     v_{n,j}=(\beta^{j-(n-1)},\ \beta^{-j},\ U_{j-l}/n),
\]
where each coordinate of \(U_{j-l}\) has modulus one. The longest chord of \(Z\) parallel to any vector \(U_0\) of this form has length \(w_s\) in units of \(U_0\). Indeed rotate all phases to one. Averaging a maximizer for the support functional in the all-ones direction over permutations and complex conjugation gives a point with all coordinates equal to \(h_Z(\mathbf1)/s=w_s/2\). Symmetry supplies its negative, and projection on \(\mathbf1\) bounds every parallel chord by their separation. The convex hull convergence bounds the neutral displacement in any progression by \((w_s+o(1))n\) steps, uniformly in \(j\). The two real coordinate intervals have exact scaled lengths \(I(1-\beta^{-n})\), giving the first upper bound.

For the lower bound put the midpoint of a line segment at \((I/2,I/2,0)\), with displacement equal to the integer on the right of (1) times \(v_{n,j}\). Both endpoints have a fixed margin inside the displayed inner body, uniformly in the direction. In the neutral factor this follows from origin symmetry, the radial chord calculation and the positive inradius of \(Z\). Round the initial endpoint to the rescaled order lattice, translating both ends by the same \(o(1)\). Each successive point is a lattice point and the entire segment lies in one fixed compact inner body. The inclusion theorem now supplies independent binary representations for every point on it. At fixed \(t\) the integer \(\lceil I\beta^t\rceil-1\) is strictly less than \(I\beta^t\). Choose \(\varepsilon\) sufficiently small in the placement argument to fit exactly that many steps, including when \(I\beta^t\) is an integer. This proves (2).

At \(n=\lceil\log_2p\rceil\), suppose \(x\) is any root of the fixed minimal polynomial modulo \(p\). Equality of two endpoints and adjacency in any step \(x^j\), \(0\le j\le n\), are tested by word differences, with at most one extra monomial. All corresponding nonzero native values have absolute norm at most \((n+1)^d\beta^n<p\) for sufficiently large \(p\), since \(\beta<2\). A modular zero would make that norm divisible by \(p\). Thus the entire adjacency relation and every one of the longest runs agree at the prime and the source simultaneously. This argument does not require an order assumption and in particular applies at high-order reductions. The width threshold in (1) can depend on the source.

## An exact extremum at the next power without a degree restriction

There is an elementary result for the direction of the next bit. At any algebraic multiplier write \(M_m=L_{m,m}\). The sequence \(M_m\) is nondecreasing since \(S_{m+1}\) contains \(x S_m\). In characteristic zero, or at a prime while the support is proper, \(r_m=|S_{m+1}|-|S_m|\) equals the number of runs, so \(r_m/|S_m|\ge 1/M_m\). In particular a slow prime word of rate \(g_n=\ln|S_n|/n\) at \(n=\lceil\log_2p\rceil\) already has \(M_n\ge1/(e^{g_n}-1)\) if \(S_n\) is proper. Take \(M_0=1\).

For every Salem number \(1<\beta<2\), without assuming \(\beta^k<\sqrt2\), put \(Q=1/(\beta-1)\), \(M=\lceil Q\rceil\). The real diameter of \(\beta^{-m}S_m\) is \(Q(1-\beta^{-m})<Q\), so \(M_m\le M\). If \(M_m\le M-1\) at every width, then \(\ln|S_n|/n\ge\ln(1+1/(M-1))>\ln\beta\). This contradicts the upper bound \(|S_n|\le(6n)^d\beta^n\). Indeed all embeddings of every binary endpoint are bounded by \(n\max(1,|z|)^{n-1}\) at a corresponding conjugate \(z\). Boxes of coordinate side \(1/2\) contain at most one endpoint by the nonzero integer norm of a difference. Counting the boxes gives the stated bound, including complex coordinates. Thus \(M_m=M\) at all sufficiently large widths. The same argument works when \(\beta\) is a Pisot number in this interval. More explicitly \(M_n=M\) as soon as
\[
        n\big[\ln(1+1/(M-1))-\ln\beta\big]>d\ln(6n).
\]
Every integer from zero to \(M-1\) therefore occurs in a single translated pattern of binary fractional expansions. At the two extreme endpoints choose words and subtract their digits, so that \(M-1=\sum_{j=1}^m a_j\beta^{-j}\), \(a_j\in\{-1,0,1\}\). The equality
\[
       Q-(M-1)=Q\beta^{-m}+\sum_{j=1}^m(1-a_j)\beta^{-j}
\]
forces \(a_j=1\) wherever \(\beta^{-j}\ge Q-(M-1)\). Thus the amount by which \(Q\) exceeds the number of steps in its maximal run forces a prescribed initial coefficient block in an actual finite signed expansion.

The maximum occurs with positive frequency at every fixed such source. Choose a width uniformly in \(0\le m<n\), then a run uniformly among those at that width. Its conditional mean length is \(1/\delta_m\), where \(\delta_m=r_m/Y_m\). Convexity and monotonic decrease of \(v\mapsto\ln(1+1/v)\) give
\[
     \mathbb E\,\ell\ge \frac{1}{\exp(\ln Y_n/n)-1}.
\]
Since \(\ell\le M\) is integral and \(\limsup \ln Y_n/n\le\ln\beta\), the lower limiting probability of \(\ell=M\) is at least \(Q-(M-1)>0\). For the ordinary incoming step on \(xS_m\) at a Salem source the same conclusion holds by conjugation and reversal. This probability samples a run uniformly at the selected width; sampling an endpoint would weight runs by their lengths.

At Lehmer's number the maximum is six sites and it first occurs at width 30. With bit \(i\) of a mask selecting \(\beta^i\), the first three masks are \(100661,4176689,33423344\). The next three are their 30-bit complements in reverse order. In the power basis their common difference is \(\beta^{30}\). At width 29, two endpoints separated by \(5\beta^{29}\) would give two nonnegative binary words adding to \(\sum_{i<29}\beta^i-5\beta^{29}\), by complementing the larger endpoint. An exact enumeration bounded by this real slack excludes every such pair. Monotonicity excludes all smaller widths as well. [Certificate and exact exclusion](verify_first_maximal_lehmer_run.py)

At the 30-bit prime \(536871001\), the polynomial has the root \(465031133\) of order \(178957000\). The same six masks give a progression there. An exhaustive cyclic bitset computation gives \(51{,}308{,}436\) distinct endpoints at width 30 and exactly two progressions of maximal length 13 in the next-bit direction. Thus at this particular prime additional adjacent pairs occur after reduction. The prime transfer above has a genuine sufficiently-large-prime hypothesis even at this fixed source. The optional \(\texttt{--prime}\) check in the certificate computes the whole support and tests the order by modular exponentiation.

## A positive contribution from a shrinking spectral window at an actual high-order mark

In (1) put \(T=\min(I\beta^t,w_s n)\) and take any directions with \(t\to\infty\), so \(T\to\infty\). There are constants \(a_\beta,b_\beta>0\) such that at least \(b_\beta Y_n/T\) distinct runs have at least \(a_\beta T\) sites. Indeed choose the lattice center of a segment of length \(\lfloor a_\beta T\rfloor\) in a small fixed box about \((I/2,I/2,0)\), using the initial point in a translate of that box to keep all points on the lattice. For small fixed \(a_\beta\) and small enough box all segments stay inside the covered body. The box contains at least \(c_\beta\beta^{n-1}n^{d-2}\) lattice points by fundamental-cell counting, and the outer hull bounds \(Y_n\) by a constant times this quantity. Each run supplies at most \(2T+1\) starts by (1) for large widths. The same count holds after deleting zero and the one edge to zero, apart from at most two affected ordinary runs.

For precision, from \(A=S_n\setminus\{0\}\) take the transition with weights \(1/2\) at \(v\) and \(v+x^j\), dropping the edge if its output is zero. Write \(G\) for its Gram matrix in counting measure. This probes the measured support in direction \(x^j\); by rescaling the inputs and outputs it is also the punctured affine transition restricted to \(x^{-j-1}A\). For every fixed \(a>0\) put \(z=1-a^2/T^2\). At the original logarithmic width for the prime reductions above,
\[
 0<c_{\beta,a}\ \le\ \liminf \frac{T}{Y_n}
            \ln\frac{\det(I-zG)}{\det(I-G)}
       \ \le\ \limsup \frac{T}{Y_n}
            \ln\frac{\det(I-zG)}{\det(I-G)}
       \ \le\ 2a .                                                      \tag{3}
\]
The lower bound follows directly from the first singular value on each of the indicated long ordinary runs. Its square is \(\lambda=\cos^2(\pi/[2(\ell+1)])\). For \(\ell\ge a_\beta T\), the term \(\ln(1+a^2\lambda/[T^2(1-\lambda)])\) is bounded below by a positive constant. The loss of two runs is negligible since \(Y_n/T\to\infty\), as follows from the same lattice box count. For the upper bound use the domination of each normalized trace by \(c_q=4^{-q}\binom{2q}{q}\), the return probability of the lazy walk on the line. Consequently the normalized log ratio before multiplying by \(T\) is at most \(\sum_{q\ge1}(1-z^q)c_q/q=2\ln(1+a/T)\). For each fixed \(q\) the contribution after multiplying by \(T\) is at most \(a^2/T\), so tends to zero. Equation (3) gives a nonzero sum from orders tending to infinity. [Path determinant and trace domination](what-the-fourth-singular-moment-counts-on-punctured-affine-balls.md)

This application includes the actual degree-ten Lehmer number, which is below \(2^{1/4}\), and \(j=\lfloor n/2\rfloor\). A positive proportion of primes in sufficiently large dyadic intervals have a reduction of this fixed source of order greater than \(\sqrt p\). One proof counts degree-one prime ideals and bounds the low-order pairs using the norms of \(\beta^m-1\). Thus (3) already occurs with high multiplicative order and a fixed positive growth rate. [Lehmer source and high-order prime count](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md)

## The singular angles at the next bit for a near-minimal longest run

There is also a criterion stated entirely in the prime field. At \(n=\lceil\log_2p\rceil\) let \(x\) have order at least \(n\), put \(g=\ln Y_n/n\), and let \(M\) be the longest run in step one on \(xS_{n-1}\). Suppose along a sequence
\[
                               g\to0,\qquad Mg\to1.                     \tag{4}
\]
Use the ordinary one-step affine map on each \(S_m\) and delete its zero input and output. Denote the resulting map by \(P_m\), its Gram matrix by \(G_m\), and the angular coordinate of a singular value by \(\phi(\sigma)=(2/\pi)\arccos\sigma\). Then for every positive noninteger \(v\),
\[
 \frac1{ng}\sum_{m<n}\frac1{Y_m}\#\{\sigma(P_m):\phi(\sigma)\le vg\}
          \ \longrightarrow\ \lfloor v\rfloor.                         \tag{5}
\]
Equivalently, the angular counting measures under this scaling converge vaguely to a unit mass at every positive integer. At \(z=1-a^2 g^2\), \(a>0\) fixed, one also has
\[
 \frac1{ng}\sum_{m<n}\frac1{Y_m}
               \ln\frac{\det(I-zG_m)}{\det(I-G_m)}
             \ \longrightarrow\ \ln\frac{\sinh(2a)}{2a}.                \tag{6}
\]

Indeed the sets \(xS_m\) are nested, so their run lengths in direction one are all at most \(M\). Write \(\delta_m=(Y_{m+1}-Y_m)/Y_m\ge1/M\). The derivative of \(\ln(1+u)\) on \([0,1]\) is at least \(1/2\). Thus their mean \(\bar\delta\) satisfies \(0\le\bar\delta-1/M\le2[g-\ln(1+1/M)]=o(g)\). Give each ordinary run at width \(m\) mass \(1/(ngY_m)\). Their total mass is \(\bar\delta/g\to1\), and their integral of \(1-\ell/M\) is \((\bar\delta-1/M)/g\to0\). Thus \(g\ell\to1\) in this run measure. On a run the singular angles are exactly \(j/(\ell+1)\), \(1\le j\le\ell\), which proves (5) before deleting zero.

The total normalized effect of changing a bounded number of runs per width is \(o(1)\) here. In fact \(Y_m\gg 1+m^2\) for all \(m\le n\), by the restricted-sum theorem applied to subsets of \(\lfloor m/2\rfloor\) among the \(m\) distinct powers (and \(p\gg n^2\)). Thus \(\sum_{m<n}Y_m^{-1}=O(1)\) and \(ng=\ln Y_n\to\infty\). Each affected run contributes only \(O_v(1)\) angles to (5). [Dias da Silva and Hamidoune, restricted-sum theorem](https://doi.org/10.1112/blms/26.2.140)

For (6) an ordinary run of length \(\ell\) contributes exactly
\[
 2\ell\ln(1+ag)
  +\ln\frac{1-w^{2(\ell+1)}}{(\ell+1)(1-w^2)},\qquad
                                  w=\frac{1-ag}{1+ag}.
\]
This is the tridiagonal determinant at \(z\) divided by its value at one. The contribution is between zero and \(2\ell\ln(1+ag)=O_a(1)\), and as \(g\ell\to1\) it tends to the right side of (6). Deleting the hole modifies a bounded number of ordinary runs; each modified run also costs \(O_a(1)\) by the same line domination. Integrate over the run measure to obtain (6). Again, every fixed term in the trace expansion tends to zero after the displayed normalization. [Exact punctured path factors, (7)–(9)](what-the-fourth-singular-moment-counts-on-punctured-affine-balls.md)

Any hypothetical sequence of Salem numbers with \(h=\ln\beta\to0\) exhibits (5)–(6) on sufficiently long reducing-prime windows. It suffices that \(d\ln(6n)=o(nh)\) and that the order is at least \(n\). The norm bound transfers all adjacent pairs simultaneously. The contracting embedding gives \(M\le\lceil1/(\beta-1)\rceil\) on \(xS_m\), whereas \(g\ge\ln(1+1/M)\) and the embedding boxes give \(g\le h+o(h)\). Hence \(g/h\to1\) and \(Mg\to1\). These conclusions impose a necessary local spectrum in that case. A uniform positive growth rate remains open.
