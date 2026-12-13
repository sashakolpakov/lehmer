# How closely one algebraic source matches the doubling deficit at every sampling density

Let \(n=\lceil\log_2p\rceil\), let \(x\in\mathbb F_p^\times\) have multiplicative order at least \(\kappa n\) for fixed \(\kappa>0\), and put \(h=E_n(x)/n\), where \(E_n\) is the negative logarithm of the fair binary collision probability. For \(h\) sufficiently small in terms of \(\kappa\), set
\[
       w=\frac{(\ln2)\ln p}{8nh},\qquad \epsilon=(1+w)e^{-2w}.
\]
There is one marked nontorsion algebraic unit \(\alpha\) with the following property. Give the original sites any weights \(0\le\lambda_i\le1\) with \(s=\sum_i\lambda_i>0\). At density \(\theta\) retain site \(i\) independently with probability \(\theta\lambda_i\), obtaining \(J_\theta\). Apply the same mask at both marks. Write \(S_J(z)\) for binary subset sums and \(L_z(J)=\ln(|2S_J(z)|/|S_J(z)|)\). Then
\[
 \int_0^1\frac{\mathbb E|L_x(J_\theta)-L_\alpha(J_\theta)|}{s\theta}
             \frac{d\theta}{\theta}
       \le C(1+w)^2e^{-2w}.                                             \tag{1}
\]
The constant is absolute. The choice of \(\alpha\) precedes all the weights, with no dependence of the bound on their total mass. In particular one can restrict to any prescribed set of sites, however sparse. The logarithmic-density measure of the set where the two **mean** normalized deficits differ by at least \(v>0\) is at most the right side of (1) divided by \(v\). The same bound holds for the expected measure of that event for coupled random masks, for example by sampling one uniform random priority per site. The deficit here subtracts the normalized gain from \(\ln(3/2)\).

The split prime \(p_n\) representing all the native binary and ternary partitions has one eligible residue giving precisely these profiles of \(\alpha\) for every weight vector. On any physical progression \(v+a[0,U)\subset[0,n)\), that residue and \(x\) compare the profiles of the two \(a\)-th powers by using the corresponding layout. Thus (1) transfers simultaneous tests of many sublists to a *single* residue. It also bounds the distance in the finite regularized sum computed from every subset size. [Exact split-prime correspondence (10)](reading-the-logarithmic-measure-from-subset-sums-on-half-the-sites.md#an-equivalent-question-in-one-finite-cyclic-group-per-width) · [Regularized deficit (1)](reading-the-dissociated-rank-from-a-regularized-sum-of-doubling-deficits.md)

## Counting two kinds of support loss

Let \(Y_M(J,z)\) be the number of endpoints with digits \(0,\ldots,M\). For \(M=1,2\) the all-mask plateau theorem gives, simultaneously for every \(J\),
\[
   0\le \ln Y_M(J,\alpha)-\ln Y_M(J,x)\le C\epsilon |J|.               \tag{2}
\]
For the same source the projection of the congruence kernel off its rational relation space has no nonzero vector of length less than \(e^w\). Equal projections of words give equal values at \(\alpha\). These facts follow by selecting the marked factor before restricting to the mask. The order hypothesis rules out a cyclotomic marked factor when \(h\) is sufficiently small. [All-mask transfer (1), (5)](what-one-split-prime-certifies-about-dissociation-at-every-other-prime.md)

For small densities use the full modular binary dissociated rank \(b\). Give each returning word \(W\in[-M,M]^n\) weight \(\prod_{i:W_i\ne0}u\lambda_i\), and call their sum \(Z_M(u)\). Including the zero word, for \(0\le u\le 1/(2M)\) and \(M<p\),
\[
           Z_M(u)\le
         \exp\!\left(4M^2\frac nb u^2\sum_i\lambda_i^2\right).          \tag{3}
\]
Indeed the \(2n-1\) clipped translates of a maximal dissociated set cover each position \(b\) times. Put \(V=(2n-1)/b\). For a uniform additive frequency \(\xi\), each harmonic \(j=1,\ldots,M\) satisfies
\[
 \mathbb E_\xi\exp\!\left(t\sum_i\lambda_i\cos(2\pi\xi jx^i/p)\right)
 \le \exp\!\left(\tfrac12 Vt^2\sum_i\lambda_i^2\right).
\]
Apply Hölder over the translated sets, each with parameter \(Vt\). On a dissociated translate the chord bound for the exponential and character orthogonality bound the average by the product of \(\cosh(Vt\lambda_i)\). This proves the estimate since \(\ln\cosh z\le z^2/2\). The one-site Fourier factors for \(Z_M\) are \(1+2u\lambda_i\sum_{j=1}^M\cos(2\pi\xi jx^i/p)\). They are nonnegative, so bounding by exponentials and applying Hölder over the \(M\) harmonics proves (3). [Unweighted cover and deletion argument (3)–(4)](how-additive-doubling-in-one-shuffled-power-list-measures-its-dissociated-rank.md)

Repeatedly remove the support of a retained nonzero modular return until the digits \(0,\ldots,M\) are injective. If \(R\) sites are removed, their disjoint words add to a single modular return of weight \(R\) supported on the original sample. Hence \(\mathbb E 2^R\le Z_M(2\theta)\). At \(\theta\le1/(4M)\) the expected modular loss from the free digit count is at most
\[
 \mathbb E[|J_\theta|\ln(M+1)-\ln Y_M(J_\theta,x)]
    \ \le\ C M^2\ln(M+1)\frac nb\,\theta^2\sum_i\lambda_i^2 .
\]
This bounds the loss in (2) as well. Take \(M=1,2\) and \(\sum\lambda_i^2\le s\). After division by \(\theta s\) the expected absolute difference of the two log gains is at most \(C\min(\epsilon,(n/b)\theta)\). Above \(1/8\) the bound with the minimum follows from (2) alone for small \(h\). The integral of this minimum is at most \(C\epsilon[1+\ln(n/b)+\ln(1/\epsilon)]\). Finally \(e^{nh}\le |S_{[0,n)}(x)|\le\sum_{j\le b}\binom nj\) by shattering. Thus \(b/n\gg h/\ln(e/h)\), and \(w\asymp1/h\) at the natural width. This proves (1).

For a uniform fixed-size submask \(J_m\) of a nonempty prescribed set \(T\) of \(t\) sites, there is an exact integrated form,
\[
   \sum_{m=2}^{t}
       \frac{\mathbb E|L_x(J_m)-L_\alpha(J_m)|}{m(m-1)}
       \le C(1+w)^2e^{-2w}.                                            \tag{4}
\]
Use \(T\)'s indicator for the site weights in (1), condition on the sample size and integrate the binomial probability. The singleton difference is zero. All bounds also hold for a further average over arbitrary preselected layouts.

## Exact small-arity agreement and a finite-prime localization

A modular return with coefficients in \([-2,2]\) on fewer than \(e^{2w}/4\) sites has Euclidean norm less than \(e^w\). Its projection therefore vanishes, so it is a return at \(\alpha\). The converse follows by reduction. Thus both entire endpoint partitions agree on each such mask. Put \(r=\lceil e^{2w}/4\rceil\). For every set of weights above, \(\mathbb E_\theta[L_x(J_\theta)-L_\alpha(J_\theta)]\) is a polynomial in \(\theta\) whose terms of degree less than \(r\) vanish. If \(r>n\) it is identically zero. In particular the Mellin transforms of the two mean gains divided by \(s\theta\) can differ only by a function holomorphic on \(\operatorname{Re}z>1-r\). This pole agreement is exact for the actual prime at its observed width.

For a finite-prime comparison to the size of the source itself, take all weights equal to one. Put \(H=\ln M(\alpha)\), \(D_x(\theta)=n^{-1}\mathbb E L_x(J_\theta)\), and \(u_2=n^{-1}\ln|2S_{[0,n)}(x)|\). For all sufficiently small \(h\) and \(H\le\theta\le1\),
\[
  D_x(\theta)\le u_2-H+C H e^{-c\theta/H}+\xi\theta,\qquad
             \xi=C\exp[-c\exp(c'/h)].                                  \tag{5}
\]
In fact fair collision exponents satisfy \(E_x(J)\ge E_\alpha(J)-\xi |J|\) for every mask. On averaging at the source, Jensen and the finite Gaussian estimate with \(r\) nearest to \(1/(2H)\) give \(\mathbb E E_\alpha(J_\theta)\ge n H(1-Ce^{-c\theta/H})\), before passage to any limit in the degree or width. The full ternary support bounds that of each retained mask, proving (5). [Fair all-mask comparison](what-one-split-prime-certifies-about-dissociation-at-every-other-prime.md#from-one-native-source-to-the-actual-rank) · [Finite Gaussian lower bound in (4)](reading-the-dissociated-rank-from-a-regularized-sum-of-doubling-deficits.md#random-thinning-at-an-algebraic-unit)

Suppose \(h\to0\) and \(u_2\le(1+o(1))H\). Then \(h\le u_2\) implies \(\xi=o(H)\), and for fixed \(0<\eta<1\) all densities attaining at least \(\eta\sup_\theta D_x(\theta)\) are between \(c_\eta H\) and \(C_\eta H\). Indeed the native rank is \(\gg nH\), and on its dissociated sublist (2) with the shattering bound gives \(b\gg nH\). Taking a sufficiently small absolute constant times \(H\) as density in the sparse-mask estimate above shows \(\sup_\theta D_x(\theta)\gg H\). The free digit ratio \(D_x(\theta)\le\theta\ln(3/2)\) deals with the lower endpoint and (5) with the upper. A sufficient native condition for the displayed hypothesis on \(u_2\) is
\[
      d\ln(Cn/d)+\tfrac12\max(0,d\ln d-\ln|\operatorname{disc}P|)
        =o(nH),
\]
where \(P\) is the minimal polynomial of \(\alpha\) and \(d=\deg P\le n\). The ternary sums are translates of signed sums, so the integral zonotope bound applies before reduction. Without this condition (5) retains the observed term \(u_2-H\). The estimates leave open a positive absolute lower bound for the full binary rate. [Integral zonotope bound (3)](../../solved-conjectures/research/lehmer-mahler-measure/how-long-the-full-binary-partition-lifts-at-a-slow-prime-multiplier.md#when-the-degree-and-discriminant-remove-the-logarithmic-loss)

There is an exact limit under the same observed bound \(u_2\le(1+o(1))H\) if \(nH\to\infty\) and some conjugate \(z\) of the marked source satisfies \(|\ln|z||/H\to1\). Set \(u=\ln2\), \(v=\ln3\) and \(a=v-u\). For each fixed \(\lambda>0\),
\[
 \frac{D_x(\lambda H)}H\ \longrightarrow\
       \min(1,\lambda v)-\min(1,\lambda u),\qquad
 \mathcal B_n(x)-a\ln(1/h)\ \longrightarrow\
       v\ln v-u\ln u-a .                                               \tag{6}
\]
The assumptions here allow the native degree and the endpoint fibers to vary. For alphabets of size \(j=2,3\), the rare-mask radial lemma applied to \(z\), reversing the interval for a contracting conjugate, bounds the expected native collision entropy divided by \(nH\) below by \(\min(1,\lambda\ln j)-o(1)\). In particular it gives this lower bound for native log support. At the actual prime, (2) subtracts at most \(C\epsilon n\lambda H\) from its expectation. The free digit count and the measured full ternary upper give the matching upper bounds for both alphabets. This proves the first limit. The same comparison holds for the conditional fair collision entropies: the proof of (2) bounds the number of distinct native endpoints in each prime fiber by \(\exp(C\epsilon|J|)\), so Cauchy–Schwarz bounds the increase in collision probability by that same factor.

For the constant term, the finite Gaussian estimate at \(\theta=1\) gives \(h\ge H(1-Ce^{-c/H})-\xi\), whereas \(h\le u_2\le(1+o(1))H\). Thus \(h/H\to1\). In the defining integral for \(\mathcal B_n\) change variables to \(\theta=H\lambda\) and subtract \(a\ln(1/H)\). Below \(\lambda=1\) the resulting integrand is bounded absolutely by a constant, by the sparse estimate and \(b\gg nH\). Above one it is bounded by \(C/\lambda^2\) using the observed \(u_2/H\). Dominated convergence and integration of the first profile give (6). The observed full-support bound replaces the dimension restriction in the native upper estimate. [Radial lower bound (3) and evaluation of the integral (2)](the-crossover-in-binary-doubling-on-a-rare-random-mask.md)
