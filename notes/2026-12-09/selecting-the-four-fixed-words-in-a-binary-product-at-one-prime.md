# Selecting the four fixed words in a binary product at one prime

Let \(x\in\mathbb F_p^\times\) for an odd prime \(p\). Let \(I_b\) be the collision entropy of the sum of \(b\) independent fair bits times \(1,x,\ldots,x^{b-1}\). Thus the probability that two independent sums agree is \(u=e^{-I_b}\). The fair sign sum has the same collision probability. Write \(A_N\) for the set of sums on the first \(N\) sites with integral digits in \([-M,M]\).

Suppose \(G\in\mathbb Z[T]\) has degree \(w\ge1\), \(G(x)=0\), \(B=\|G\|_1\), and \(M=B+1\). Take \(w\le s\le b\). Suppose \(Q\in\mathbb Z[T]\) of degree below \(w\) has \(Q(x)\ne0\), and a real polynomial \(E\) of degree below \(s\) satisfies \(Q-E=GU\) over \(\mathbb R[T]\). Use normalized Haar measure for the circle two-norm and set \(\sigma=\sqrt b\,\|E\|_2\). There are absolute positive constants \(c,C\) such that
\[
 \ln|A_{2b+s-2}|
 \ \ge\ \min\{\ln p,2I_b\}-C-Cb\exp(-c/\sigma^2)
 \qquad(0<\sigma\le c).                                               \tag{1}
\]
If \(E=0\) the exponential error is zero. For a loss of at most \(\epsilon b+C\), it is enough that \(\|E\|_2\le c/\sqrt{b\ln(2/\epsilon)}\), \(0<\epsilon\le1\). The constants do not depend on the curvature, degree or coefficient distribution of the supplied relation. The input entropy in (1) comes from the original binary law at \(x\).

The four words representing a multiplier can be chosen before drawing the remaining two words. This order of choices yields a two-norm criterion. The [one-norm criterion (6)](the-marked-degree-cost-of-a-common-scalar-for-dense-binary-products.md#a-positive-fraction-of-fair-words-has-a-smaller-interpolation-cost) gives a single family on which every pair of words works.

## Choosing the multiplier

For a random fair sign polynomial \(J\) on \(b\) sites, \(\mathbb E\|EJ\|_2^2=b\|E\|_2^2\). Let \(\mathcal P\) be the words with \(\|EJ\|_2\le10\sigma\) and write \(S\) for their endpoint set. Their probability is at least \(0.99\). If \(|S|=1\), then \(u\ge0.99^2\) and (1) follows. Otherwise form the ratio set
\[
          R=\{(g-h)/(v-w_0):g,h,v,w_0\in S,\ v\ne w_0\}.
\]
If \(R\ne\mathbb F_p\), select \(r\in R\) with \(r+1\notin R\). The map \((a,b')\mapsto a+(r+1)b'\) is injective on \(S^2\). If \(R=\mathbb F_p\), take a nonzero \(r\) for which the collision probability of the fair endpoint \(X+rY\), with \(X,Y\) independent, is at most
\[
                      u^2+(1-u)^2/(p-1).
\]
Indeed this is the average over nonzero \(r\), by classifying the two independent endpoint differences according to whether each is zero.

In either case fix four polynomial representatives \(D_1,\ldots,D_4\in\mathcal P\) for \(g,h,v,w_0\) with \(r=(g-h)/(v-w_0)\). Use two independent fair sign polynomials \(J,L\) for the variables. The polynomial
\[
  F=(D_3-D_4)J+(D_1-D_2+\mathbf1_{\{R\ne\mathbb F_p\}}(D_3-D_4))L
\]
evaluates to the chosen sum multiplied by the nonzero denominator. In the missing-slope case restrict to \(J,L\in\mathcal P\); this event has probability at least \(0.98\). Its unnormalized endpoint law for \(Q(x)F(x)\) has sum of squared atoms at most \(u^2\): the map on the two selected endpoints is injective, and restricting each input only decreases its atom masses. In the full-slope case keep the full law. Its sum of squared atoms is at most \(u^2+1/(p-1)\). These bounds continue to hold under any further restriction on the original tapes, including one depending jointly on \(J,L\).

## Counting the exceptional coefficients

With the four representatives fixed, each coefficient \((EF)_i\) is a linear combination of the \(2b\) independent signs in \(J,L\). Its squared coefficient norm is at most \(2000\sigma^2\). In fact the two coefficient vectors are restrictions of translates and reversals of \(E(D_3-D_4)\) and of \(E(D_1-D_2+\mathbf1_{\{R\ne\mathbb F_p\}}(D_3-D_4))\), with respective two-norms at most \(20\sigma,40\sigma\). Consequently
\[
                  \Pr(|(EF)_i|\ge t)\le 2\exp(-t^2/(4000\sigma^2))
                  \qquad(t>0).
\]
This probability uses the two fresh unrestricted fair words.

Round all coefficients of \(UF\) to nearest integers. The integer tape \(D=QF-G\,\mathrm{round}(UF)\) has width at most \(2b+s-2\), endpoint \(Q(x)F(x)\), and \(|D_i|\le |(EF)_i|+B/2\). Clip \(D_i\) to the interval \([-M,M]\), and let \(V_i\) be its signed excess. For each integer \(j\ge1\), \(|V_i|\ge j\) requires \(|(EF)_i|\ge j\). Hence \(H(V_i)\le C\exp(-c/\sigma^2)\) for \(\sigma\) below an absolute constant, where \(H\) denotes Shannon entropy in nats. To verify this bound compare its law on \(\mathbb Z\) with probabilities proportional to \(\exp[-|j|/(8000\sigma^2)]\). The logarithm of the normalizer and \((8000\sigma^2)^{-1}\mathbb E|V_i|\) both satisfy the bound, by the tail estimate. Entropy subadditivity gives \(H(V)\le Cb\exp(-c/\sigma^2)\) since there are at most \(3b\) sites.

By Markov's inequality applied to \(-\ln\Pr(V)\), at least \(0.9\) of the input mass uses at most \(\exp(10H(V))\) records. Each record \(v\) puts \(D(x)\) in the single translate \(v(x)+A_{2b+s-2}\). Intersect with the preceding input restriction if needed; the mass is still at least \(0.88\). Cauchy–Schwarz and the preceding squared-atom bounds give at least \(c\min(p,u^{-2})\) distinct endpoints in this union. Dividing by the number of records proves (1).

## Width at an actual algebraic factor

Take \(G=P C_0\) with \(P\) monic irreducible, the minimal polynomial of a nontorsion algebraic unit. Put \(d=\deg P\), \(h=\ln M(P)>0\), and \(\Delta=|\operatorname{disc}P|\). Suppose \(P(x)=0\), \(C_0(x)\ne0\), and \(p>2\sqrt\Delta\). For any \(0<\sigma\le c\), (1) holds at that value of \(\sigma\) if \(w\le s\le b\) and
\[
 (s-w+1)h+\tfrac12\sum_{P(\lambda)=0}\ln K_{s-w+1}(q_\lambda)
 \ \ge\ d\ln\!\left(\frac{dwB\sqrt b}{\sigma}\right)
                 -\tfrac12\ln\Delta+\ln2,                             \tag{2}
\]
where \(q_\lambda=\min(|\lambda|,|\lambda|^{-1})\) and \(K_m(q)=\sum_{j=0}^{m-1}q^{2j}\). All these algebraic data concern the supplied relation and its selected factor.

Here is the interpolation step. Set \(m=s-w+1\) and use the kernel
\[
   A_\lambda(T)=\frac{\sum_{j<m}\bar\lambda^j T^j}
                          {\sum_{j<m}|\lambda|^{2j}},
   \qquad \|A_\lambda\|_2=
          [\max(1,|\lambda|)^{s-w}\sqrt{K_m(q_\lambda)}]^{-1}.
\]
It takes the value one at \(\lambda\). Choose embedding radii
\[
   R_\lambda=\frac{\sigma |P'(\lambda)|\max(1,|\lambda|)^m
                                  \sqrt{K_m(q_\lambda)}}{dwB\sqrt b}.
\]
Their product is at least \(2\sqrt\Delta\) by (2). Scale them down to reach equality. The order lattice gives a nonzero integral element \(R(\alpha)\) with polynomial representative \(\deg R<d\) and \(|R(\lambda)|\le R_\lambda\) at every conjugate. Its norm is nonzero and at most \(2\sqrt\Delta<p\), so \(R(x)\ne0\). For the volume argument and the synthetic-division bound used below, see the [order interpolation proof](the-marked-degree-cost-of-a-common-scalar-for-dense-binary-products.md#interpolation-at-the-marked-factor-only).

Put \(Q=C_0 R\) and
\[
       E(T)=\sum_{\lambda}
             R(\lambda)\frac{G(T)}{(T-\lambda)P'(\lambda)}A_\lambda(T).
\]
Conjugate symmetry gives real coefficients. Dividing \(Q-E\) by \(C_0\) gives a polynomial vanishing at all the roots of \(P\), hence \(G\mid Q-E\), including cofactor multiplicities. Each summand has two-norm at most \(\sigma/(d\sqrt b)\), by the displayed kernel norm and \(\|G/(T-\lambda)\|_{\mathrm{coeff},1}\le wB/\max(1,|\lambda|)\). This proves (2).

At a fixed \(P,G\) with \(a\) unit-circle roots of \(P\), for each fixed \(\epsilon>0\) the width guaranteeing (1) with loss \(\epsilon b+O(1)\) by this construction is
\[
                s=\frac d{2h}\ln b-\frac a{2h}\ln\ln b
                     +O_{P,G,\epsilon}(1).                            \tag{3}
\]
The rounding to integer \(s\) is absorbed in the error. This is sharp for the stated two-norm criterion. Indeed any nonzero marked integer scalar \(Q(x)\) and congruent residual \(E\) have \(Q(\lambda)=E(\lambda)\) at each marked conjugate. Cauchy–Schwarz on its coefficients gives
\[
  1\le |N(Q(\alpha))|
     \le \|E\|_2^d \exp((s-1)h)\prod_\lambda\sqrt{K_s(q_\lambda)} .
\]
At fixed \(P\) the log product is \((a/2)\ln s+O_P(1)\). This matches (2) for \(\sqrt b\|E\|_2\) bounded above by a fixed positive threshold. For an absolute additive error in (1), taking \(\sigma=c'/\sqrt{\ln(2b)}\) gives the sufficient width \(s=(d/(2h))\ln b+((d-a)/(2h))\ln\ln b+O_{P,G}(1)\). These are auxiliary widths for the stated comparison of measured support. They do not give a positive uniform lower bound on \(I_b/b\).

There is also a necessary leading cost for the requirement that, for two independent fair sign tapes, at least \(0.99\) of all pairs satisfy \(\|EJL\|_{\mathrm{coeff},\infty}\le1\). At \(i=b-1+\lfloor(s-1)/2\rfloor\) and \(s\le b\), each site \(j<s\) has at least \(b/2\) representations \(i-j=k+l\) with \(0\le k,l<b\). By orthogonality \(Z=(EJL)_i\) has \(\mathbb E Z^2\ge(b/2)\|E\|_2^2\). Its fourth moment is at most \(9(\mathbb E Z^2)^2\): apply the fourth-moment inequality for a Rademacher linear form conditionally on \(J\), and then use Cauchy–Schwarz and the same fourth-moment inequality on each pair of resulting linear forms in \(J\). Paley–Zygmund therefore gives \(\Pr(|Z|\ge\sqrt{\mathbb E Z^2/2})\ge1/36\). The required \(0.99\) success probability forces \(\sqrt b\|E\|_2\le2\), and hence the lower side of (3) up to \(O_{P,G}(1)\). This necessary bound concerns success for random independent pairs; allowing informative excess records leads to (1).

## Keeping distinct endpoints by two Euclidean covers

The same leading width suffices for **all distinct endpoints of the bounded alphabet**, at any fixed positive accuracy in their logarithmic count. Keep the scalar and notation of (1). For \(k,k'\ge1\) put \(\eta=M^4kk' b\|E\|_2^2\). Whenever \(0<\eta\le1/2\),
\[
 \ln |A_{2b+s-2}|\ \ge\ \min\{\ln p,2\ln|A_b|\}
    -\ln2-Cb\bigl(k^{-1}+(k')^{-1}+\eta\ln(2/\eta)\bigr).           \tag{4}
\]
If \(\|E\|_2=0\) one can instead use the exact rounding argument. In particular for \(0<\epsilon\le1/2\), the loss in (4) is at most \(\ln2+\epsilon b\) provided
\[
   \sqrt b\,\|E\|_2
       \ \le\ \frac{c\epsilon^{3/2}}{M^2\sqrt{\ln(2/\epsilon)}}.       \tag{5}
\]
Thus the sufficient fixed-source width (3), with a constant now also depending on the alphabet, applies to the full comparison (4). If the desired loss fraction tends to zero, (2) and (5) state the quantitative cost.

We use the [Euclidean ellipsoid cover](an-abel-count-of-conjugate-radii-for-products-of-distinct-binary-endpoints.md). For a real linear map \(T\), the image of a ball of radius \(L\) can be covered by balls of radius \(R\) with log count at most \(C L^2\|T\|_{\mathrm{HS}}^2/R^2\), where \(\|\cdot\|_{\mathrm{HS}}\) is the Hilbert–Schmidt norm. Indeed axes of length at most \(R/2\) contribute at most \(R/2\) to the length of any point. A packing by \(R/2\)-separated points on the remaining axes has log size at most \(\sum_{a_i>R/2}\ln(Ca_i/R)\ll\sum_i a_i^2/R^2\), by comparing the volumes after adjoining a radius-\(R/4\) ball. This proves the claim, including for a singular map.

Choose one width-\(b\) representative with digits in \([-M,M]\) at each endpoint of \(A_b\). Multiplication by \(E\) on the real coefficient vectors of width \(b\) has squared Hilbert–Schmidt norm \(b\|E\|_2^2\), as its columns are translates of \(E\). The representative tapes lie in the Euclidean ball of radius \(M\sqrt b\). Cover their images \(EJ\) by balls of radius \(R_1=M\sqrt{kb}\|E\|_2\), at log cost \(Cb/k\). The fullest cell represents a set \(S\) of at least \(e^{-Cb/k}|A_b|\) distinct endpoints. Within the cell every difference satisfies \(\|E(D_i-D_j)\|_2\le2R_1\).

If \(|S|=1\) this already implies (4). Otherwise the slope choice above produces at least \(\tfrac12\min\{p,|S|^2\}\) distinct values of \(Q(x)F(x)\) on pairs of the representatives of \(S\). In the full-slope case apply the slope average to the uniform law on \(S\), which has collision \(1/|S|\); averaging over all slopes, including zero, gives average collision \(1/|S|^2+(1-1/|S|)/p\), and every such slope lies in \(R\). In the other case use the injection. The four fixed polynomials are always in the selected cell.

With those four polynomials fixed, consider the real linear map \((J,L)\mapsto EF\) on the \(2b\) input coordinates. Its two blocks are multiplication by \(E(D_3-D_4)\) and by \(E(D_1-D_2+\mathbf1_{\{R\ne\mathbb F_p\}}(D_3-D_4))\). Their kernels as convolution tapes have two-norms at most \(2R_1\) and \(4R_1\), so the squared Hilbert–Schmidt norm of the map is at most \(20bR_1^2\). Its input radius is \(M\sqrt{2b}\). A second cover at radius \(R_2=M^2 b\sqrt{kk'}\|E\|_2\) therefore costs at most \(Cb/k'\) in log count. From each occupied second cell choose an actual input pair and write \(F_*\) for its polynomial. For every pair in that cell,
\[
                         \|E(F-F_*)\|_2^2\le4R_2^2=4b\eta.
\]
Round \(U(F-F_*)\) and clip the resulting integer tape as in (1). Each coordinate of the signed excess has absolute value at most the absolute value of the corresponding coefficient of \(E(F-F_*)\) because \(M\ge B/2\). Thus its integer record \(v\) has at most \(3b\) coordinates and \(\sum_i v_i^2\le4b\eta\). The log count of such records is at most \(Cb\eta\ln(2/\eta)\): weight every integer coordinate by \(e^{-t v_i^2}\), use \(\sum_{j\in\mathbb Z}e^{-tj^2}\le1+Ce^{-t}\) for \(t=\ln(2/\eta)\), then pay \(4b\eta t\) for removing the weight. Every record at a given cell gives one translate \(Q(x)F_*(x)+v(x)+A_{2b+s-2}\). Counting all the preceding distinct outputs in this union proves (4). Taking \(k=k'=C_1/\epsilon\) with a sufficiently large fixed \(C_1\) proves (5).
