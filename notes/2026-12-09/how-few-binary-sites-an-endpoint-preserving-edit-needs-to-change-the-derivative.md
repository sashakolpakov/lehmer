# How few binary sites an endpoint-preserving edit needs to change the derivative

Let \(\alpha\) be a nontorsion algebraic unit of degree \(d\), minimal polynomial \(P\), and positive log Mahler measure \(H\). For an ordinary fair binary tape \(A(T)=\sum_{i<n}A_iT^i\), use the derivative coordinate \(D_\alpha A=\alpha A'(\alpha)\). If two tapes with the same endpoint at \(\alpha\) have different derivative coordinates, their signed difference is divisible by \(P\) exactly once.

Write \(I(t)=z\operatorname{arctanh}z-t\), \(z=(1-e^{-2t})^{1/2}\). The native atom bound for a polynomial of log measure \(t\) is \(\exp[-nI(t)]\), including repeated factors. We use \(I(t)=t-\tfrac23t^2+O(t^3)\) and \(I(2t)>t\) through \(0<t\le\ln\sqrt3\). This already gives existence of a simple signed multiple without sparsity. [Native atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Earlier simple signed multiple](../../solved-conjectures/research/lehmer-mahler-measure/three-subsets-with-one-prime-sum-and-no-common-prime-power-lift.md)

## Editing a typical binary tape while keeping its endpoint

For each dyadic integer \(q\ge1\) there are dyadic \(b\le qd\) and \(s=[\mathbb Q(\alpha):\mathbb Q(\alpha^b)]\) with \(b/s=q\). Indeed at each squaring this degree index either doubles or stays put, so the ratio holds or doubles. It starts at one and tends to infinity. Put \(\beta=\alpha^b\), \(D=d/s\) and \(h=\ln M(\beta)=qH\), by the absolute-height identity. Only the \(s\) residue classes \(0,\ldots,s-1\bmod b\) will be edited, and the endpoint in each such lane will be kept fixed separately. This is a deterministic mask of density \(1/q\). For exact finite bounds use width \(n=bN\), so each selected lane has \(N\) sites.

Split each selected lane into consecutive pieces of positive lengths \(L_1,\ldots,L_k\) summing to \(N\). Reveal every unselected bit and the endpoint at \(\beta\) of each selected piece, with its exponents restarted at zero. Write \(\mathcal E\) for this record. Replacing the original selected pieces by independent uniform words in the same fibers preserves the original endpoint exactly. If \(H_\infty(D_\alpha A\mid\mathbf e)=-\ln\max_x\Pr(D_\alpha A=x\mid\mathcal E=\mathbf e)\), then
\[
 \mathbb E_{\mathcal E}\exp[-H_\infty(D_\alpha A\mid\mathcal E)]
 \le \exp\left\{-\frac n q [I(2h)-h]
                  +d\sum_{j=1}^k\ln(1+4L_j)\right\}.             \tag{1}
\]

To see this first work in one selected lane. For any fixed record of the piece endpoints the entire lane endpoint is fixed. Therefore fixing its derivative as well fixes the entire residue of its binary polynomial modulo \(P_\beta^2\), by separability in characteristic zero. The probability of a particular record and derivative under the original iid bits is at most \(\exp[-N I(2h)]\). Summing the most likely such pair over all possible records bounds the expected maximum conditional atom.

A binary endpoint of length \(L\) has at most \((1+4L)^D e^{(L-1)h}\) possible values. In each conjugate coordinate divide by \(\max(1,|\beta_i|)^{L-1}\). The resulting coordinates are bounded in modulus by \(L\), and the norm of a nonzero difference shows that some normalized coordinate has modulus at least \(e^{-(L-1)h/D}\). Passing from complex modulus to real and imaginary parts loses at most \(\sqrt2\). Cube packing gives the stated estimate. Thus the logarithm of the total number of lane records is at most \(Nh+D\sum_j\ln(1+4L_j)\).

For the original derivative, the term from the \(r\)th selected lane \(\alpha^r A_r(\alpha^b)\) is \(\alpha^r[r A_r(\beta)+b D_\beta A_r]\). The first summand is fixed. The elements \(1,\alpha,\ldots,\alpha^{s-1}\) are linearly independent over \(\mathbb Q(\beta)\), and the selected lane laws remain independent given the record. Hence the maximum conditional atom for the whole derivative is exactly the product of the maxima for these lanes. Averaging and using \(sN=n/q\) proves (1).

For fixed \(\alpha,q\), the cost per original site of piece endpoints tends to zero with their common length \(L\), by taking \(N\) a multiple of \(L\). Any rate strictly below \([I(2qH)-qH]/q\) and above zero is then a lower bound for the conditional minentropy per site outside an exponentially small set of original tapes, by Markov's inequality. The same limiting assertion holds at every large width by freezing the final \(<bL\) bits. Piece edits lie in intervals of at most \(bL\) original sites. For each such typical original tape, conditional resampling gives a signed difference of multiplicity exactly one except with probability bounded by the maximum conditional atom, because the conditioned derivative need only avoid its original value.

In particular along any units with \(H\to0\), first allowing the physical width to tend to infinity for each unit, choose dyadic \(q\asymp H^{-1/2}\). A fraction \(O(\sqrt H)\) of the sites then carries conditional derivative minentropy of at least \((1-O(\sqrt H))nH\) on typical tapes. The derivative of any original tape has at most \((1+4n^2)^d e^{(n-1)H}\) possible values by the same packing argument, so \(H\) is the largest possible limiting rate up to the stated relative error. For a fixed sufficiently small \(\epsilon>0\) one can instead choose \(qH\asymp\epsilon\), at density \(O(H/\epsilon)\) and rate \((1-O(\epsilon))H\). A mask delivering rate \(cH\) needs density at least \(cH/\ln2\), by counting its binary choices.

## One short simple first return with original spacing one

Uniformly for all sufficiently small \(H>0\), there exists a signed polynomial \(W\) of original width
\[
       O\!\left(\frac{d\ln(2d)}{H}\right)
\]
and at most \(O(d\ln(2d))\) occupied sites. Its occupied proportion is \(O(H)\), its constant coefficient is nonzero, the gcd of its occupied exponents is one, and \(\alpha\) is a simple root. No nonempty proper chronological prefix is zero at \(\alpha\).

Choose dyadic \(q\) so \(1/10\le h=qH\le1/5\). At \(\beta=\alpha^b\) the binary collision probability at \(L\) sites is at least \((1+4L)^{-D}e^{-Lh}\) by support counting. Coincidence modulo \(P_\beta^2\) has probability at most \(e^{-LI(2h)}\). On this compact interval \(I(2h)-h\) is bounded below by a positive absolute constant. Thus for \(L=\lceil C D\ln(2D)\rceil\) an absolute \(C\) gives a signed difference with a simple root. Cut it at all zero chronological prefix values, shifting each resulting excursion down to start at exponent zero. A simple root of the whole requires a simple root in at least one nontrivial excursion, by the product rule for its shifted pieces. Call that piece \(U\), normalizing its constant coefficient to \(1\).

Put \(F(T)=U(T^b)\) and \(l=\deg F\). It is a simple first return at \(\alpha\) with \(l\ge b\), leading sign \(\varepsilon\), and zero coefficients at \(1,l-1\), since \(b\ge2\) for small \(H\). To force spacing one take
\[
                    W(T)=(1+T^{l-1})F(T).
\]
The overlapped coefficients at \(l-1,l\) are \(1,\varepsilon\), so \(W\) is signed and has gcd one. Up to just before this overlap the proper prefixes are those of \(F\). At site \(l-1\) the new partial value is \(\alpha^{l-1}(1-\varepsilon\alpha)\ne0\). From site \(l\) onward it is the shifted partial value of the second copy. The additional factor does not vanish at the nontorsion unit \(\alpha\). Thus this is still a simple first return. It occupies only two classes modulo \(b\), has width at most \(2bL\), and has weight at most \(2L\). Using \(bD=qd\) and \(b\ge q\asymp1/H\) gives every asserted bound.

For a fixed such unit this witness remains a simple first return at all but finitely many of its prime reductions. Quantitatively, if \(n=\lceil\log_2p\rceil\) and the displayed width bound is \(o(n)\), then \(d\ln(2d)=o(nH)\); to state a uniform sufficient condition directly, assume \(d\ln(2n)=o(nH)\) and \(H=O(1)\). The constructed width is then \(o(n)\). The norms of all nonzero prefixes and of the derivative at \(\alpha\) are at most \(N^{2d}e^{NH}\) for actual width \(N\), using the embedding box. This is \(e^{o(n)}<p\), proving transfer at every reducing mark under this condition.
