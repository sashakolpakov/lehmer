# How randomly deleted vertices recover binary growth from an affine spectrum

Let \(p\) be an odd prime, \(x\in\mathbb F_p^\times\), and let \(P\) be the ordinary binary walk \(v\mapsto xv+B\) with \(B\) uniform on \(\{0,1\}\). For a set \(H\) of deleted vertices, \(K_H\) is the principal submatrix on the complement. Write \(Z_j(H)=\operatorname{Tr}K_H^j\), \(t=\operatorname{ord}_p(x)\), and let \(\mu_j\) denote the law from zero after \(j\) steps. Its support is \(S_j\), of size \(Y_j\); its collision probability is \(u_j=\sum_y\mu_j(y)^2\). All spectra below count algebraic multiplicity. The scalar return of the ordinary walk at a *moving* deleted state will recover this binary law.

## Which holes change the trace?

If \(t\nmid j\), each binary tape has one closed starting vertex \(h=(1-x^j)^{-1}\sum_{i<j}B_i x^{j-1-i}\). Write \(I\) for the set of its visited vertices at times \(0,\ldots,j-1\). With the tape sampled fairly,
\[
 Z_j(H)=\Pr\{I\cap H=\varnothing\},\qquad
 Z_j(H)=1\quad\Longleftrightarrow\quad H\cap (1-x^j)^{-1}S_j=\varnothing .
 \tag{1}
\]
The first probability keeps \(H\) fixed. For the second equivalence, each visited vertex is the closed start of the cyclic rotation of the same tape. Thus the union of the visit sets is exactly the scaled ordinary support. In particular, if vertices are deleted independently with probability \(\theta\), then \(\Pr_H\{Z_j(H)=1\}=(1-\theta)^{Y_j}\). For a uniformly random set of \(k\) holes the probability is \(\binom{p-Y_j}{k}/\binom pk\).

One can also recover every endpoint probability from single-site spectra. For \(j<t\), Jacobi's cofactor formula and the diagonal resolvent give
\[
 [z^j]\,\frac{\det(I-zK_{\{h\}})}{1-z}
       = (P^j)_{hh}=\mu_j((1-x^j)h).                                    \tag{2}
\]
Indeed the exact resolvent denominator is \(\det(I-zP)\). The formal trace logarithm and \(\operatorname{Tr}P^i=1\) for \(1\le i\le j\) show that this denominator is \(1-z\bmod z^{j+1}\). As \(h\) runs over the field, counting the positive coefficients in (2) gives \(Y_j\); summing their squares gives \(u_j\). The comparison of a single trace defect and a single marked return by cyclic rotation was established earlier for the difference walk. [Single-hole trace defects](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#which-spectral-moment-detects-the-slow-generator)

## The second moment under random deletion

For independent Bernoulli holes and \(t\nmid j\), let \(I,J\) be the visit sets of two independent closed tapes. Their avoidance indicators give the exact identity
\[
 \operatorname{Var}_H Z_j=
 \mathbb E_{I,J}(1-\theta)^{|I\cup J|}
                   \big[1-(1-\theta)^{|I\cap J|}\big] .
\]
Put \(v_h=\Pr(h\in I)\). By rotation, \(\mu_j((1-x^j)h)\le v_h\le j\mu_j((1-x^j)h)\). Thus \(u_j\le\mathbb E|I\cap J|=\sum_hv_h^2\le j^2u_j\). Using \(r\theta(1-\theta)^{r-1}\le1-(1-\theta)^r\le r\theta\) for \(r\ge1\) yields
\[
 \theta(1-\theta)^{2j-1}u_j
 \ \le\ \operatorname{Var}_H Z_j\ \le\ \theta j^2 u_j.                   \tag{3}
\]
For \(\theta=1/(j+1)\), the logarithm of the variance differs from \(\ln u_j\) by \(O(\ln(2j))\). The variance is also half the expected squared difference of the traces from two independent deletions.

An opening of specified cardinality gives the same logarithmic precision after adding the equilibrium floor \(1/p\). Suppose \(4j\le p\) and \(k=\lfloor p/(j+1)\rfloor\). Put \(\theta=k/p\). The probability \(b_r\) of avoiding a specified \(r\)-set then differs from \((1-\theta)^r\) by \(O(\theta r^2/p)\) for \(r\le2j\). In the product \(b_r=\prod_{i<r}(1-k/(p-i))\), each factor differs from \(1-\theta\) by \(\theta i/(p-i)\), and all factors belong to \([0,1]\). For each pair \(I,J\) the fixed-cardinality covariance is \(b_{|I\cup J|}-b_{|I|}b_{|J|}\). Hence the two variances differ by \(O(\theta j^2/p)\). For \(u_j\ge Cj^2/p\), with sufficiently large absolute \(C\), (3) gives a lower bound \(c u_j/j\) for the fixed-cardinality variance. For the other \(u_j\) the equilibrium floor gives a lower bound \(u_j/(Cj^2)\). In both cases
\[
 -\ln\!\big(p^{-1}+\operatorname{Var}_{|H|=k} Z_j\big)
       =-\ln u_j+O(\ln(2j)).                                             \tag{4}
\]
Here \(u_j\ge1/p\) also bounds the additive error in the upper estimate. No assumption on the distribution of the nonnormal eigenvalues enters (3) or (4).

## A positive real resolvent on any fixed outer annulus

Fix \(a>0\) and a positive constant width multiple, and suppose \(t>p^a\) and \(m\asymp\ln p\). Delete vertices independently with \(\theta=1/(m+1)\), once for all observation times. Take \(s=e^{-1/m}\) and form the real delayed trace
\[
 L_H=(1-s)\operatorname{Tr}\!\left[K_H^m(I-sK_H)^{-1}\right]
     =(1-s)\sum_{j=m}^{\infty}s^{j-m} Z_j(H).
\]
Every coefficient of this Abel average is nonnegative. Uniformly in these multipliers,
\[
            c\,\frac{u_m}{m^3}
              \ \le\ \operatorname{Var}_H L_H
              \ \le\ C\,m u_m                                             \tag{5}
\]
for all sufficiently large primes. Every \(Z_j\) is a decreasing function of the independent deletion indicators, including at multiples of the order, by its nonnegative closed-path expansion. The covariances between any two such traces are nonnegative, either by the product correlation inequality or by applying the avoidance formula to each pair of paths. The initial term alone therefore contributes \((1-s)^2\operatorname{Var}_H Z_m\) to the lower bound. For \(m\le j<t\), (3) gives \(\operatorname{sd}Z_j\le j\sqrt{\theta u_m}\), since adding independent digits decreases collision. Past \(t\), bound each standard deviation by \(p\). The triangle inequality in centered \(L^2\) bounds the standard deviation of \(L_H\) by
\[
 \sqrt{\theta u_m}\left(m+\frac{s}{1-s}\right)+p s^{t-m}.
\]
The last term is smaller than any inverse power of \(p\), and \(u_m\ge1/p\), proving (5). More generally, the same proof works whenever this explicit tail is \(O(\sqrt{m u_m})\).

For \(0<r<1\) keep only \(r<|\lambda|\le1\) in
\[
 L_H(r)=(1-s)\sum_{\lambda\in\operatorname{Spec}K_H,\ |\lambda|>r}
                          \frac{\lambda^m}{1-s\lambda}.
\]
The sum is real by conjugation. It differs from \(L_H\) by at most \(p r^m\), by substochasticity. Hence (5) also holds, with changed absolute constants, when \(p r^m=o(p^{-1/2}m^{-3/2})\). At the exact binary width \(n=\lceil\log_2p\rceil\) this permits every \(r<2^{-3/2}\). For **any prescribed** \(r<1\) take instead \(m=D n\), where the fixed positive integer \(D\) satisfies \(D>3\ln2/(2|\ln r|)\). Then
\[
 -\ln\operatorname{Var}_H L_H(r)=-\ln u_{Dn}+O_D(\ln(2n)),
 \qquad -\ln u_n\le-\ln u_{Dn}\le-D\ln u_n .                           \tag{6}
\]
The last inequality counts collisions occurring separately on all \(D\) independent blocks. Thus any fixed outer annulus, with a logarithmic observation width adjusted to that annulus, detects whether the ordinary binary collision has a uniform positive exponent at its original width. The reciprocal lower bound for \(Y_n\) is \(1/u_n\). Conversely a positive lower bound for \(\ln Y_n/n\) forces a positive one for \(-\ln u_n/n\): with \(\pi\) the largest fair atom, the integer-coordinate packing gives \(Y_n\pi^b\le(1+2^{-b})^n\) for each fixed integer \(b\ge1\), and \(\pi\ge u_n\). First choose \(b\) making \(\ln(1+2^{-b})\) smaller than the given support exponent. These comparisons preserve the original choice of eligible primes and marks. [Support and peak estimate](how-much-the-largest-prime-fiber-can-exceed-its-uniform-share.md)

## Why averaging the characteristic polynomial loses this information

For the monic polynomial \(\chi_P(z)=\det(zI-P)\) one has the exact derivative identity
\[
 \mathbb E_{|H|=k}\det(zI-K_H)
                 =\frac{\chi_P^{(k)}(z)}{p(p-1)\cdots(p-k+1)} .          \tag{7}
\]
Differentiating in the \(p\) diagonal slots deletes each chosen set of \(k\) rows and columns in \(k!\) orders. Thus for any two isospectral closed walks *all* the fixed-cardinality averaged polynomials coincide, as do mixtures using any mark-independent distribution of \(k\). The trace variance in (3)–(6) uses the fluctuations of the individually punctured matrices.

For a concrete example, on a positive proportion of primes in every large dyad there are two generators \(x,y\) of one subgroup of order \(>\sqrt p\) for which the closed ordinary operators are similar. At the original width \(n\), a reduction \(x\) of Lehmer's degree-ten Salem number has \(Y_n(x)=p^{0.2342325\ldots+o(1)}\), while a suitable fixed power \(y\) has \(Y_n(y)=p^{1-o(1)}\). If the deletion density is \(p^{-\gamma}\) for fixed \(0.2342325\ldots<\gamma<1\), the probability that the trace stays at one tends to one at \(x\) and to zero at \(y\), by (1). Their averaged characteristic polynomials remain identical for every deletion size. [Isospectral pair and its positive-proportion construction](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md)

Dyatlov and Jin bound the number of resonances outside a prescribed radius for open quantum baker maps with an arithmetic Cantor trapped set. Cunningham's 2026 preprint, Theorem 1.3, refines the radius-dependent exponent using Fourier decay and additive energy through a different determinant. Those counting theorems assume the geometric and Fourier structure of the quantum maps. For the finite affine walk, (6) uses fluctuations of a signed, weighted annular sum across physical deletions. Bounding that variance by a fixed negative power of \(p\) uniformly over high-order multipliers is the remaining arithmetic estimate. [Dyatlov and Jin](https://arxiv.org/abs/1608.02238) · [Cunningham, Theorem 1.3 and Section 4](https://arxiv.org/html/2602.20392v1#S4)


## Removing the order cutoff by omitting resonant times

For every \(x\ne1\), take the same \(s,\theta\) as in (5) and keep just the observation times not divisible by \(t=\operatorname{ord}_p(x)\). The resulting positive real Abel trace is the rational function
\[
 L_H^{\circ}=(1-s)\operatorname{Tr}\!\left[
 K_H^m (I-(sK_H)^t)^{-1}
 \sum_{\substack{0\le h<t\\t\nmid m+h}}(sK_H)^h\right].                \tag{8}
\]
Its geometric expansion gives a convex subaverage of the same closed-path traces. At all retained times (3) gives \(\operatorname{sd} Z_j\le j\sqrt{\theta u_m}\), with no remaining tail. At least one of \(m,m+1\) is retained, and \(u_{m+1}\ge u_m/2\) since the two new bits can agree. Its contribution with its squared Abel weight, using the positive covariances and (3), gives the lower bound in (5). The discarded contribution of every eigenvalue with \(|\lambda|\le r\) has modulus at most \(r^m\), by the absolute geometric series even with the times omitted. Consequently (5)–(6) apply to (8) and its annular truncation at **every** prime multiplier \(x\ne1\), with the same radius and width choices. Here (5) for the untruncated version requires only \(m\ge1\).

## Bounds on the actual annular variance

Fix \(0<r<1\) and an integer \(D>3\ln 2/(2|\ln r|)\), so \(m=D\lceil\log_2p\rceil\). Write \(\mathcal V\) for the variance after truncating (8) to \(|\lambda|>r\). For \(t>p^a\), fixed \(a>0\), one may also use the unfiltered \(L_H(r)\). At every sufficiently large prime, for fixed \(\kappa>0\),
\[
 \mathcal V\le
 \exp\!\left[-c_{D,\kappa}\,m
                   \left(\frac{\ln\ln m}{\ln m}\right)^3\right]
     \qquad(t\ge\kappa m).                                               \tag{9}
\]
The range \(t\ge\kappa m\) alone applies to the order-filtered version. At every sufficiently small fixed \(\varepsilon>0\) the number of marks at **each** sufficiently large prime satisfying \(\mathcal V>p^{-\varepsilon}\) is at most
\[
              p^{\,O_D(\varepsilon^2/\ln(2/\varepsilon))}.               \tag{10}
\]
For (8) this count includes every \(x\ne1\). For \(L_H(r)\) the same count includes every mark as well, by the small-order count below. One may fix \(D\) as a function of \(r\) alone.

Indeed (5) and annular truncation give \(\mathcal V\ll m u_m\). Let \(E=-\ln\max\mu_l\) at \(l=\lceil D\ln p/\ln2\rceil\le m\), so \(m-l=O_D(1)\) and \(u_m\le e^{-E}\). The all-prime inverse for this observed peak applies whenever \(E/\ln p\) is sufficiently small in terms of \(D\). It gives a monic irreducible unit polynomial \(P\) with \(P(x)=0\bmod p\), degree \(d\), and \(H=\ln M(P)\) satisfying
\[
 H\ll_D E/l,\qquad d\ll_D E/\ln(2+l/E).
\]
If \(P\) is cyclotomic the native prefix bound in the same inverse gives \(E\gg_D\min(t,l)\). If \(P\) is nontorsion, Dobrowolski's bound and \(d\ll_D l\) give \(E\gg_D l(\ln\ln l/\ln l)^3\) for large \(l\), also using the positive fixed-degree lower bounds. Together with the case of large \(E/\ln p\), these inequalities prove (9), absorbing \(\ln m\). [Observed-atom inverse, equation (3), and cyclotomic prefix branch](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

For (10), a qualifying mark has \(E\le\varepsilon\ln p+O_D(\ln m)\le2\varepsilon\ln p\) at large \(p\). The cyclotomic branch now has \(t\ll_D\varepsilon\ln p\). There are \(O_D((1+\varepsilon\ln p)^2)\) such marks by summing the numbers of roots of \(T^t-1\), which is absorbed in (10) for fixed \(\varepsilon\). For the nontorsion branch put \(H_0=C_D\varepsilon\) and \(d_0=C_D\varepsilon\ln p/\ln(2/\varepsilon)\) with sufficiently large constants. Dubickas and Konyagin's estimate counts at most \(\exp(O(dH_0+\sqrt d))\) normalized degree-\(d\) polynomials of measure at most \(e^{H_0}\). At every contributing degree, Dobrowolski gives \(\sqrt d\ll dH_0\); bounded degrees follow by adjusting the constant. Thus summing over the contributing \(d\le d_0\), and weighting each polynomial by at most \(d\) roots in the field, costs at most \(\exp(O(1+d_0H_0))\); the polynomial factors in the largest contributing degree are absorbed by its square root. This proves (10) with no exceptional set of primes. [Degree-by-degree counting estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md) · [Dubickas and Konyagin, *On the number of polynomials of bounded measure*](https://doi.org/10.4064/aa-86-4-325-342)


For the unfiltered variance the explicit tail in (5) is already at most \(\mathrm e/p\) when \(t\ge2m\ln p\), which suffices since \(u_m\ge1/p\). Thus (9) for that statistic and its proof of (10) hold on this larger order range. All the remaining orders together contribute at most \(\sum_{j<2m\ln p}j=O((m\ln p)^2)\) marks. This is absorbed in (10) for each fixed positive \(\varepsilon\). The unrestricted count for the ordinary Abel statistic therefore requires no knowledge of the multiplier's order, even though its pointwise bound uses an order cutoff.

## The mean over all multipliers at each prime

Use the fixed \(r,D,m\) from (9). Write \(\mathcal V^\circ(x)\) for the order-filtered annular variance and \(\mathcal V(x)\) for the ordinary one. For all sufficiently large \(p\),
\[
 \frac{c}{m^3p}\ \le\ \frac1{p-2}\sum_{x\ne0,1}\mathcal V^\circ(x)
       \ \le\ \frac{C m^2}{p}.
 \tag{11}
\]
Both inequalities also hold for the ordinary variance averaged uniformly on \(T_p=\{x:t\ge2m\ln p\}\). Thus each mean is \(p^{-1+o(1)}\) at every large prime.

For two independent fair tapes the difference polynomial of width \(m\) is identically zero with probability \(2^{-m}\). Every other tape difference has a coefficient \(\pm1\), so it is nonzero modulo \(p\) and has at most \(m-1\) roots there. Consequently the uniform average of \(u_m(x)\) over \(x\ne0,1\) is at most \(2^{-m}+(m-1)/(p-2)\); the same argument uses \(|T_p|\) in the denominator on that set. The omitted orders supply \(O((m\ln p)^2)\) elements, giving \(|T_p|\sim p\). Now \(2^{-m}\le1/p\) since \(D\ge1\). The upper side of (5) survives annular truncation in both cases and gives the claimed upper means. Its pointwise lower side and \(u_m(x)\ge1/p\) give the lower means.

The ordinary variance can have a much larger unrestricted mean. In fact \(\mathcal V(-1)\asymp p/m\), so this single mark contributes \(\gg1/m\) to that mean. To see the size of the even-time terms, fix \(j=2k<p\). At times \(2i\) a tape started at \(v\) visits \(v+Y_i\), where \(Y_i\) is the integer walk with iid increments distributed as \(B-B'\). It closes exactly when \(Y_k=0\). Summing over **all starts** the fair mass of closed paths visiting a specified vertex at an even time gives
\[
 \mathbb E\big[(1+\max_{i\le k}Y_i-\min_{i\le k}Y_i)\,
                      \mathbf 1_{\{Y_k=0\}}\big]
     =\Pr(Y_k=0)+2\sum_{h\ge1}\Pr(Y_k=2h)=\tfrac12.                   \tag{12}
\]
Indeed the walk visits every intermediate integer and its range does not wrap modulo \(p\). For a positive level \(h\), reflection of the increments after its first visit sends the bridges reaching \(h\) bijectively, preserving their probabilities, to paths ending at \(2h\). Symmetry treats negative levels; \(Y_k\) has exactly fair parity for \(k\ge1\). Omitting the repeated terminal point of a bridge leaves its range unchanged. Rotation by one time step preserves the weighted collection of all closed paths, giving \(1/2\) for odd-time visits as well. The fair mass of closed paths visiting any fixed vertex at any time is therefore between \(1/2\) and \(1\).

Apply the avoidance covariance identity to pairs of closed paths, keeping the sum over all starts for each even time. For even \(j,l\in[m,2m]\) it gives \(\operatorname{Cov}_H(Z_j,Z_l)\ge\theta(1-\theta)^{j+l-1}p/4\), by the lower bound on the mass at each shared vertex. For every even \(j<p\) it gives \(\operatorname{Var}_H Z_j\le\theta p\) by the upper bound. The even times in \([m,2m]\) receive a total Abel weight bounded below, and all other covariances are nonnegative. This gives \(\operatorname{Var}_H L_H\gg p/m\). For the reverse bound, sum the standard deviations. Even times below \(p\) cost at most \(\sqrt{\theta p}\), odd times cost \(O(\sqrt{m})\) by (3) and \(u_j\le1\), and the remaining weighted tail costs at most \(p s^{p-m}\). The annular truncation changes standard deviation by at most \(p r^m\), establishing the claim for \(\mathcal V(-1)\).


At the exact natural width \(n=\lceil\log_2p\rceil\), fix \(r<2^{-3/2}\). On a positive proportion of primes in every large dyad, the degree-ten Lehmer reduction \(x\) above has order \(>\sqrt p\) and \(Y_n(x)=p^{0.2342325\ldots+o(1)}\). Since \(u_n(x)\ge1/Y_n(x)\), (5) and annular truncation give the lower bound \(\mathcal V(x)\ge p^{-0.2342325\ldots-o(1)}\) for the ordinary annular variance. On these same primes its mean over \(T_p\) is \(p^{-1+o(1)}\) by (11).
