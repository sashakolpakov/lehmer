# Which projections control simultaneous binary mixing at several generators?

Fix distinct nonzero bases \(y_1,\ldots,y_d\) in \(\mathbb F_p\). A single fair binary polynomial \(F\) on sites \(0,\ldots,n-1\) gives the law \(\mu\) of \(V=(F(y_1),\ldots,F(y_d))\). Each additional copy uses a new independent polynomial, shared by the same bases. There are two exact thresholds for mixing these joint observations. The dimension \(d\) is fixed while all bases and the law may vary with the prime.

* With shared scalar directions, add \(z_j V_j\) for independent \(z_j\) from the same direction pool. For a proper linear subspace \(K\) of \(\mathbb F_p^d\), put \(h_K=-\ln\max_x\mu(x+K)\). The threshold is
  \[
  T=\max_K \frac{\operatorname{codim}(K)\ln p}{h_K}.                    \tag{1}
  \]
  At a common exact order \(N>p^\lambda\) one may use the set of generators of that order.
* With shared exponent shifts, add \(\operatorname{diag}(y_1^{j},\ldots,y_d^{j})V_j\) for each chosen shift \(j\). Put \(h_I=-\ln\max_v\Pr(V_I=v)\) for each nonempty set of coordinates \(I\). Here the threshold is
  \[
  T=\max_{I\ne\varnothing}\frac{|I|\ln p}{h_I}.                       \tag{2}
  \]
  Suppose every base and every pairwise ratio has order exceeding \(p^\lambda\). Each shared shift may be chosen uniformly among the exponents coprime to \(p-1\) in a prescribed interval of length \(\lceil p^\lambda\rceil\). The interval can be anywhere.

Precisely, suppose \(T\to\infty\) and \(T=O(\ln p)\). For fixed \(0<\varepsilon<1\), with probability \(1-o(1)\) over \(s=\lceil(1+\varepsilon)T\rceil\) independent choices, their conditional endpoint law satisfies
\[
             \max_x|p^d\nu_s(x)-1|\le p^{-\delta},
     \qquad \delta=\frac{\varepsilon^2}{10000(d+1)}.                     \tag{3}
\]
Every choice of at most \((1-\varepsilon)T\) directions leaves a density spike of at least \(p^{\varepsilon r}\) on the maximizing rank-\(r\) quotient. Indeed, taking the maximal input atom on that quotient in each block has probability at least \(\exp(-s h_K)\) or \(\exp(-s h_I)\). Each multiplier acts on the quotient, so this event gives one specific projected endpoint. All directions are distinct with high probability in the stated pools. For shifted lists of width \(O(\ln p)\) their physical sites can also be disjoint with high probability.

For the natural width \(n\asymp\ln p\) there is a stronger description of what divergence of (1) or (2) means. In a packet of fixed size it occurs precisely when the smallest individual support exponent \(\min_i n^{-1}\ln|S_n(y_i)|\) tends to zero. Here \(S_n(y_i)\) denotes the distinct endpoints of the single binary word. Thus a divergent threshold cannot arise solely from an unexpected relation among several individually fast bases. The argument below also gives a bound on the support at every base appearing in a concentrated linear functional.

## Character cancellation in the direction pools

In the scalar case the argument needs only a direction law with every nontrivial additive Fourier coefficient bounded by \(p^{-\eta}\), for fixed \(\eta>0\). The exact-order pool satisfies this by the multiplicative subgroup exponential-sum estimate and Möbius inversion. In the shared-shift case exactly the same bias is required for the vector \((y_1^j,\ldots,y_d^j)\). Bourgain's incomplete multidimensional progression theorem gives it before restricting to coprime shifts. For the restriction apply Möbius inversion over divisors \(a\mid p-1\). When \(a\le p^{\lambda/3}\), the length along multiples of \(a\) and the orders of the new bases and their pairwise ratios all exceed \(p^{\lambda/2}\) for large \(p\). Starting the interval at another index merely changes the coefficients. Apply the theorem to those coordinates with nonzero coefficient. Larger divisors contribute at most \(L/a+1\) each, where \(L\) is the interval length. There are \(p^{o(1)}\) divisors and the number of eligible indices is \(L\varphi(p-1)/(p-1)+O(\tau(p-1))=L p^{-o(1)}\). These bounds give a fixed \(\eta=\eta(d,\lambda)>0\). Independent choices in such an interval have probability \(o(1)\) of a pair within \(O(\ln p)\) indices when \(s=O(\ln p)\). [Scalar exact-order estimate](a-logarithmic-family-of-generators-at-one-order-would-witness-failure-of-lehmer.md#the-uniform-covering-question-on-one-cyclic-subgroup) · [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

When \(T\) stays bounded, a bounded number of directions suffices for pointwise uniformity as well. For a nonzero frequency \(\xi\), expanding the directional average of \(|\widehat\mu(D(z)\xi)|^2\) gives at most \(p^{-1/T}+p^{-\eta}\). The pairs with constant direction phase satisfy the same rank-one projected value in the scalar model, or the same values on the support of \(\xi\) in the diagonal model. Their probability is at most the largest atom on that projection. All other pairs use the Fourier bias. Independence and Cauchy–Schwarz bound the expected sum of the nonconstant Fourier moduli by \(p^d(p^{-1/T}+p^{-\eta})^{s/2}\), which tends to zero for any fixed \(s>2d/\min(\eta,1/\sup T)\). Fourier inversion then yields pointwise relative error \(o(1)\) with probability \(1-o(1)\).

## A moment bound for the individual endpoint probabilities

Write \(D(z)\) for scalar or diagonal multiplication. The proof of (3) applies to every input law on \(\mathbb F_p^d\) with the stated range of \(T\). For \(q\) fixed and \(t=\lceil(1+\varepsilon/2)T\rceil\), it gives
\[
    p^{dq}\,\mathbb E_z\sum_x\nu_t(x)^{q+1}
                     \le 1+O_{d,q,\varepsilon,\eta}(p^{-\varepsilon/3}). \tag{4}
\]
Take \(q+1\) independent rows of inputs, and denote their entries at site \(j\) by \(V_{0j},\ldots,V_{qj}\). The coincidence probability averaged over directions is the moment on the left before scaling. Put \(M_j=(V_{1j}-V_{0j},\ldots,V_{qj}-V_{0j})\). For \(\xi\in(\mathbb F_p^d)^q\), call site \(j\) active if \(\xi\cdot M_j\ne0\) for scalar multiplication. For diagonal multiplication it is active if at least one of the \(d\) coordinatewise dot products of length \(q\) is nonzero. A frequency with at least \(D\) active sites contributes at most \(p^{-\eta D}\) in absolute value to the Fourier expansion. Take a fixed \(D>(dq+2)/\eta\).

For the remaining frequencies, delete fewer than \(D\) sites. In the scalar model the other columns span a subspace of codimension \(R\) in \((\mathbb F_p^d)^q\). Choose at most \(dq\) of the remaining sites as a basis of that span. In the diagonal model choose bases of the column spans in each \(\mathbb F_p^q\) separately and let \(R\) be the sum of their codimensions. The number of frequencies vanishing on these spans is \(p^R\), including zero. A nonzero such frequency requires \(R\ge1\).

Condition on the chosen basis columns. In either model each fresh column has probability at most \(p^{-R/T}\) of fitting the required span. To see this for scalar multiplication one may condition also on \(V_{0j}\). The remaining rows are independent copies of \(\mu\) in an affine subspace of codimension \(R\). Project that subspace successively onto its first \(k\) rows. For each viable previous prefix the next block satisfies an affine constraint of some codimension \(r_k\), independent of the prefix, with \(\sum_k r_k=R\). Bound each conditional probability by \(p^{-r_k/T}\) using (1). For diagonal multiplication the subspace is a product by coordinates. At each row it fixes the values on a particular set of coordinates \(I_k\) as functions of previous rows. Now \(\sum_k |I_k|=R\), and (2) bounds its probability. Both arguments also work for the columns of undifferenced independent rows.

There are \(t^{O_{q,d,D}(1)}\) possible choices of deletions and basis sites. Their conditioned values determine the spans, so there is no additional factor for enumerating subspaces. For the exceptional nonzero frequencies the expected total absolute contribution is at most
\[
 t^{O_{q,d,D}(1)}\sum_{R=1}^{dq}p^{R-(t-O_{q,d,D}(1))R/T}
                  \le p^{-\varepsilon/2+o(1)}.
\]
The total from the other nonzero frequencies is at most \(p^{dq-\eta D}\). The zero frequency contributes one. This proves (4) by Fourier inversion.

Give the field vector space uniform measure \(U\) and set \(f=p^d\nu_t\). Formula (4) at \(q=1\) gives \(\|f-1\|_{L^2(U)}^2\le p^{-\varepsilon/4}\) with probability \(1-o(1)\). Taking \(q_0=\lceil3d/\delta\rceil\) and noting that a single atom of density greater than \(p^\delta\) costs at least \(p^{-d+(q_0+1)\delta}\) in the normalized moment proves \(\|f\|_\infty\le p^\delta\) with probability \(1-o(1)\).

## Uniformity at every target

Condition on the two preceding bounds. Let \(g=|f-1|\), so \(\|g\|_\infty\le p^\delta\) and \(\mathbb E_U g\le p^{-\varepsilon/8}\). Take \(q=\lceil20(d+1)/\varepsilon\rceil\) and \(D>(dq+2)/\eta\). Draw \(q\) independent rows of length \(l=s-t\) from \(\mu\). Call this undifferenced matrix good if every nonzero frequency is active at \(D\) or more sites. The same pivot argument bounds its probability of failure by
\[
       l^{O_{d,q,D}(1)}p^{-(l-O_{d,q,D}(1))/T}
                              \le p^{-\varepsilon/2+o(1)}.
\]
Here it suffices that some proper span occurs, so there is no factor \(p^R\) for counting its frequencies. For any fixed good matrix, the \(q\) outputs under independent direction choices have pointwise density at most two relative to uniform product measure, by Fourier inversion.

For a fixed target \(x\) and fixed last directions write \(u=\mathbb E g(x-\sum_j D(z_j)V_j)\). The expectation is over one row. If \(u>p^{-\delta}\), the expected product of the \(q\) translated \(g\) values restricted to good matrices is at least
\[
 u^q-p^{q\delta}\Pr(\text{failure})\ge\tfrac12p^{-q\delta}.
\]
This uses \(2q\delta<\varepsilon/2\). Averaging this same restricted product over the directions gives at most \(2(\mathbb E_Ug)^q\). Markov's inequality and a union bound over the \(p^d\) targets give failure probability \(O(p^{d+q\delta-q\varepsilon/8})=o(1)\). As \(|p^d\nu_s(x)-1|\le u\), this proves (3).

## A slow linear combination forces slow individual bases

Take a nonzero form with exactly \(a\) active coordinates, say \(B(F)=\sum_{i\le a}c_iF(y_i)\), with peak \(e^{-h}\) and support size \(b\). The elementary cube inequality gives
\[
  \ln b\le k h+n\ln(1+2^{-k})\quad(k\ge1),\qquad
  \ln b\ll(h+1)\ln(2+n/(h+1)).                                         \tag{5}
\]
Indeed choose one representative for each endpoint and \(k\) additional binary words in the heaviest fiber. The integer vector equal to the representative plus the weighted sum of the other words with weights \(1,2,\ldots,2^{k-1}\) determines the representative by its image under \(B\), then determines every other word by binary decoding. Its entries lie between zero and \(2^k\). Counting gives (5) and choosing \(k=\max(1,\lceil\log_2(n/(h+1))\rceil)\) gives its last inequality.

For any binary word \(F\) of width \(n-a+1\), all forms \(B(T^j F)\), \(0\le j<a\), lie in the original support. By the invertible Vandermonde matrix these \(a\) values determine all active \(F(y_i)\). Extending by the last \(a-1\) independent bits therefore gives the joint support bound
\[
 \left|\{(F(y_i))_{1\le i\le a}:F\text{ has width }n\}\right|
                            \le 2^{a-1} b^a.                             \tag{6}
\]
The same argument handles all rows of a rank-\(r\) projection together and gives a smaller exponent. Let \(W=K^\perp\) be its row space, \(J\) the union of its coordinate supports and \(D_y=\operatorname{diag}(y_1,\ldots,y_d)\). Start with \(W\), then adjoin \(D_y W,D_y^2W,\ldots\). If adjoining one shift makes no change, the current span is \(D_y\)-invariant. Such a span containing \(W\) contains all of \(\mathbb F_p^J\), since the individual coordinate projectors there are polynomials in \(D_y\) by interpolation. Thus at most \(a=|J|-r+1\) shifts, counting shift zero, recover every active coordinate. With \(b=|\operatorname{supp}(V\bmod K)|\), the joint support of the active full-width endpoints is at most \(2^{a-1}b^a\). Formula (5) applies to this vector-valued output with \(h=h_K\), by exactly the same packing proof.

Each active individual support obeys the same upper bound. For the natural width and fixed \(d\), if (1) diverges, take a maximizing \(K\) and any nonzero functional vanishing on \(K\). Its peak is at least \(e^{-h_K}\), and \(h_K=o(n)\), so (5) and (6) imply small support exponent at every active base. In (2) divergence directly forces small individual peak entropy on every base of the maximizing set, whereupon (5) applies. Conversely, small individual support exponent gives small peak entropy in that coordinate and forces both thresholds to diverge. These statements allow the minimizing coordinate to change with the prime. With \(n\ge d\), one Vandermonde block already gives \(h_K\ge\operatorname{codim}(K)\ln 2\) by fixing all but a suitable independent set of bits, so the upper assumption \(T=O(\ln p)\) holds for both models. Neither (5) nor (6) gives a positive uniform support exponent for one high-order base.
