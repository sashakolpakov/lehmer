# How the top Cayley eigenvalue forces short odd binary collisions

Take any \(n\) nonzero additive jumps \(v_1,\ldots,v_n\) in a finite abelian group. At a uniform additive character \(\xi\), write \(c_j=\Re\,\xi(v_j)\) and \(S(\xi)=\sum c_j/n\). The largest eigenvalue of the symmetric walk's normalized Laplacian is \(2-\gamma\), with \(\gamma=1+\min_\xi S(\xi)\in[0,1]\). Let \(C\) be the probability that two independent fair binary subset sums agree and \(E=-\ln C\). Let \(g\) be the least **odd** number of distinct sites admitting a signed zero sum; set \(g=\infty\) if there is none. Even signed relations of any size are allowed.

For \(\gamma>0\) and every integer \(k\ge1\) with \(2k<g\),
\[
 C\ \le\
 \operatorname{sech}^2\!\left(k\,\operatorname{arcosh}
                       \frac{4+\gamma}{4-\gamma}\right)
             +e^{-n\gamma/16}.                                          \tag{1}
\]
In particular \(E\ge c\min(g\sqrt\gamma,n\gamma)-O(1)\), with the first term interpreted as infinity at \(g=\infty\). This holds at each actual multiplier \(v_j=x^{j-1}\) without exceptions. If \(g=\infty\) there is also the stronger bound \(C\le(1-\gamma/2)^n\).

If \(E=o(n)\) and the top eigenvalue stays a fixed distance \(\gamma_0>0\) below two, every mask formed by deleting at most \(\gamma_0 n/4\) sites still contains an odd signed relation of weight \(O((E+1)/\sqrt{\gamma_0})\), for all sufficiently large \(n\) at fixed \(\gamma_0\). One can take each such return to have no nonempty proper vanishing subsum. Greedily removing these supports gives \(\gg \gamma_0^{3/2}n/(E+1)\) pairwise disjoint odd returns. In the other direction, a sequence with \(E=o(n)\) and \(g/(E+1)\to\infty\) necessarily has top eigenvalue tending to two. These alternatives relate three observables on the same original sites.

## A random sign at each position

Conditional on \(\xi\), draw independent signs \(V_j\) with mean \(c_j\), and put \(Y=\sum V_j/n\). For any set \(J\),
\[
 \mathbb E\prod_{j\in J}V_j
   =2^{-|J|}\#\{(\epsilon_j)_{j\in J}:\epsilon_j=\pm1,\
                         \textstyle\sum_{j\in J}\epsilon_jv_j=0\}.
\]
This follows from character orthogonality. In an odd power of \(\sum V_j\), repeated factors cancel in pairs because \(V_j^2=1\); each surviving monomial uses an odd number of distinct sites. Consequently, under \(2k<g\), \(Y\) and \(-Y\) have equal expectations for **every polynomial of degree at most \(2k\)**. In addition
\[
  \Pr(Y=1)=\mathbb E_\xi\prod_j(1+c_j)/2=C,
  \qquad
  \Pr(-Y>1-\gamma/2)\le e^{-n\gamma/16}.                               \tag{2}
\]
The first identity is Fourier inversion for the difference of two binary sums. For the second, the conditional number of positive signs is a sum of independent indicators of total mean at least \(n\gamma/2\). The multiplicative Chernoff bound for falling below half the mean proves (2).

Use the polynomial
\[
         Q(y)=T_k\!\left(\frac{2(y+1)}{2-\gamma/2}-1\right)^2,
\]
where \(T_k\) is the Chebyshev polynomial. It lies in \([0,1]\) on \([-1,1-\gamma/2]\), is nonnegative on the real line, and is at most \(Q(1)\) on \([-1,1]\). By (2) and the matching polynomial expectations,
\(C Q(1)\le\mathbb E Q(Y)=\mathbb E Q(-Y)\le1+Q(1)e^{-n\gamma/16}\).
Using \(T_k(\cosh t)=\cosh(kt)\) proves (1). Since \(\operatorname{arcosh}((4+\gamma)/(4-\gamma))=2\operatorname{artanh}(\sqrt\gamma/2)\ge\sqrt\gamma\), taking \(k=(g-1)/2\) for finite \(g\) gives the logarithmic bound. When \(g=\infty\), all polynomial expectations match and the finite laws coincide. Then \(C=\Pr(Y=-1)=\mathbb E_\xi\prod_j(1-c_j)/2\le(1-\gamma/2)^n\) by AM–GM.

For the deletion assertion, write \(J\) for the retained set and \(m=|J|\). Each deleted site costs at most two in \(\sum_j(1+c_j)\); hence \(m\gamma_J\ge n\gamma_0/2\) and \(\gamma_J\ge\gamma_0/2\). The fair collision exponent on \(J\) is at most \(E\): deleting factors in the nonnegative Fourier product only increases the collision probability. Thus (1) on \(J\) gives the required bound, including existence for large \(n\). An odd vanishing signed sum is a disjoint union of nondegenerate vanishing subsums, at least one of which has odd length. This also proves the greedy claim.

## Size of the parity bias at a shrinking digit weight

For the original geometric list write \(r\) for its maximum dissociated size and \(\delta=r/n\). Weight each returning signed word by \(t^{w}\), with \(w\) its number of nonzero sites and \(Z(t)\) the sum of the weights. For \(0<t\le1/4\), \(t\ge\delta\), its parity bias is positive and satisfies
\[
 -\frac1{2nt}\ln\!\left(\frac{Z(-t)}{Z(t)}\right)
      =\gamma+O\!\left(t+\frac{\delta}{t}\ln(2+t/\delta)\right).       \tag{3}
\]
Indeed \(Z(\pm t)=\mathbb E_\xi\prod(1\pm2t c_j)\) and every factor is positive. The uniform real estimate \(\ln(1+u)=u+O(u^2)\) on \([-1/2,1/2]\) changes either log expectation by \(O(nt^2)\) on replacing the product by \(\exp(\pm2t\sum c_j)\). The two real-axis estimates for the original Cayley spectrum then give (3). Since \(Z(-t)/Z(t)\) is the probability of even weight minus the probability of odd weight under this weighted law, (3) also quantifies their cancellation. [Real-axis estimates and original spectral zero count](the-local-zero-count-for-the-transform-of-the-original-cayley-spectrum.md)
