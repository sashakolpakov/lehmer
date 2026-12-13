# The zero density of the even binary collision polynomial

Let \(x\ne0\) be in \(\mathbb F_p\). Write \(n\) for the length of its power list, \(r\) for the largest number of sites whose binary subset sums are all distinct, and \(\delta=r/n\). Count signed words \(F(T)=\sum_{j<n} e_jT^j\), \(e_j\in\{-1,0,1\}\), by their weight \(w(F)=\#\{j:e_j\ne0\}\). Define
\[
 P(z)=\sum_{\substack{F(x)=0\\w(F)\ {\rm even}}}z^{w(F)}.
\]
It includes the zero word. At \(z=1/2\), \(2^{-n}P(1/2)\) is the probability that two independent fair binary words agree both in their endpoint and in the parity of their number of ones. Recording parity changes the ordinary collision probability by at most a factor of two, by Cauchy–Schwarz in each original endpoint fiber.

For \(0<t\le1/2\) and \(\delta/t\to0\), the zeros of this **finite polynomial**, counted with multiplicities, obey the following local count. For fixed \(A>0\) and \(-A\le u<v\le A\),
\[
 \frac{\#\{\rho:P(\rho)=0,\ |\Re\rho|\le At,\ ut\le\Im\rho\le vt\}}{nt}
  =\int_u^v\frac{2\,dy}{\pi(1+4t^2y^2)}
      + O_A\!\left(\sqrt{\frac{\delta}{t}\ln(2+t/\delta)}\right).        \tag{1}
\]
The estimate is uniform in the endpoints of the interval. The same formula holds with the real width \(At\) replaced by \(t\sqrt{(\delta/t)\ln(2+t/\delta)}\), up to an absolute fixed multiplier in that width. Thus intervals whose rescaled length exceeds the error by a factor tending to infinity have the stated leading count. In particular, if \(\delta\to0\), the zero measure divided by \(n\) converges on the whole complex plane to the Cauchy probability measure on the imaginary axis of density \(2/(\pi(1+4y^2))\). For \(\delta\ll t\ll1\) with both ratios tending to zero, the density at scale \(t\) becomes \(2/\pi\) per unit of imaginary length.

The positive regularized count
\[
 {\cal A}(t)=\frac1{nt}\sum_{P(\rho)=0}\frac{1}{1+|\rho/t|^2}
\]
satisfies
\[
 {\cal A}(t)=\frac{2}{1+2t}+o(1)\quad(\delta/t\to0),
 \qquad
 {\cal A}(t)\ll\frac{t}{\delta}\left(1+\ln\frac{\delta}{t}\right)
       \quad(0<t\le\delta,\ t\le1/2).                                  \tag{2}
\]
All statements include varying primes and multipliers without an exceptional set. At \(n=\lceil\log_2 p\rceil\), on any sequence of high-order marks with subexponential support, \(\delta\to0\); the converse follows from Sauer–Shelah. Thus failure of the desired uniform exponential bound forces precisely the first regime on suitable shrinking scales. A uniform positive lower bound on \(\delta\) gives the second regime on every shrinking scale. [Support and rank equivalence](a-weighted-coloring-test-for-the-original-binary-positions.md)

## Real growth using fair digits on a random set of sites

For \(\xi\) uniform in \(\mathbb F_p\), put \(c_j(\xi)=\cos(2\pi \xi x^j/p)\). Character orthogonality gives \(Z(z)=\mathbb E_\xi\prod_{j<n}(1+2z c_j(\xi))\) for the generating polynomial of all signed zeros, and \(P(z)=(Z(z)+Z(-z))/2\). The convexity of \(|1+2zs|\) in real \(s\in[-1,1]\) gives the global envelope
\[
       \ln|P(z)|\le n\ln\max(|1+2z|,|1-2z|).                            \tag{3}
\]
On the positive axis choose a random mask retaining each site with probability \(\theta=4t/(1+2t)\). Use **the same mask** for two fair words, drawing their bits independently on it. Each difference digit has normalized weights \(t,1,t\) for \(-1,0,+1\), divided by \(1+2t\). Hence \((1+2t)^{-n}P(t)\) is their joint probability of agreement in endpoint and parity. Conditional on \(m\) sites, there are at most \(2\sum_{i\le r}\binom mi\le 2[e(1+m/r)]^r\) augmented endpoints by the binary Sauer bound. Their collision probability is at least the reciprocal of this expression. Jensen's inequality, first for the exponential and then for the logarithm, gives
\[
       0\le n\ln(1+2t)-\ln P(\pm t)
           \le \ln2+r\ln\!\big(e(1+4nt/r)\big).                         \tag{4}
\]
Evenness provides the negative real test point irrespective of the multiplier.

## From two real values to the imaginary zero density

Write \(U(z)=(nt)^{-1}\ln|P(tz)|\) and \(H(z)=t^{-1}\ln\max(|1+2tz|,|1-2tz|)\). On each open half-plane \(H\) is harmonic, and \(W=H-U\) is nonnegative and superharmonic. At \(z=\pm1\), (4) gives \(W\ll\epsilon\) where \(\epsilon=(\delta/t)\ln(2+t/\delta)\), using \(r\ge1\). The normalized zero measure \(\mu=(nt)^{-1}\sum_\rho\delta_{\rho/t}\) satisfies \(\Delta U=2\pi\mu\) distributionally, by the local factorization at a zero and \(\Delta\ln|z|=2\pi\delta_0\). The jump of the normal derivative of \(H\) from left to right at \(iy\) is \(4/(1+4t^2y^2)\). Its Laplacian divided by \(2\pi\) is therefore exactly the line measure \(\lambda_t\) in (1).

Here are two error estimates that also control shrinking windows. Map the right half-plane to the disk by \(w=(z-1)/(z+1)\); use reflection on the left. The mean of \(W\) on each centered circle in this disk is at most its value at the center, \(O(\epsilon)\), by superharmonicity. On \(|z|\le B\), \(0<\Re z<h\), the Jacobian of this map is bounded below in terms of \(B\), and \(1-|w|^2=4\Re z/|1+z|^2\le4h\). Integrating the circular means on the corresponding outer annulus and doing the same on the left yields, for \(0<h\le1\),
\[
              \int_{\{|\Re z|<h,\ |z|\le B\}}W\,dA\ll_B h\epsilon.      \tag{5}
\]
Values on the dividing line do not affect the integral. On the right half-plane \(P(tz)/(1+2tz)^n\) is bounded by one. Jensen's inequality in the disk bounds the sum of \(-\ln|w|\) over its zeros by the negative log of its absolute value at \(z=1\), which is \(O(nt\epsilon)\). Since \(-\ln|w|\ge(1-|w|^2)/2\gg_B\Re z\) on \(|z|\le B\), and the left half-plane has the reflected bound,
\[
             \mu\{|\Re z|\ge h,\ |z|\le B\}\ll_B\epsilon/h.             \tag{6}
\]
For clarity, the Jensen bound also follows by dividing out any finite product of disk Blaschke factors and applying the maximum principle.

For \(h=\sqrt\epsilon\) take smooth upper and lower approximations to the indicator of the central strip over \([u,v]\). In the real direction use a cutoff equal to one on \([-h,h]\), supported in \([-2h,2h]\) for the upper test, and the same cutoff at half the scale for the lower test. In the imaginary direction use cutoffs with transition width \(h\) outside, respectively inside, the interval. They have Laplacian bounded by \(O(h^{-2})\). If the lower interval is shorter than two transition widths one can take the zero function. Their \(\lambda_t\)-integrals differ from the desired interval mass by \(O(h)\) since the line density is bounded. Integration by parts against \(\Delta(U-H)\) and (5) gives error \(O_B(\epsilon/h)\); (6) includes the noncentral zeros inside the fixed rectangle. Taking \(B>3A+4\) proves (1), for either convention at the interval boundaries. With \(t=1/2\) and increasing fixed rectangles the limiting mass is one, and \(\deg P\le n\), which proves the global probability limit.

## Summing all radii

Let \(N(s)\) count roots with modulus at most \(s\). Since \(P(0)=1\), applying Jensen at \(2s\) to (3) gives \(N(s)\ll ns\) at every \(s>0\). For \(s\le1/4\), coefficient positivity and the signed-return estimate \(\ln Z(2s)\ll n s^2/\delta\) also give \(N(s)\ll n s^2/\delta\). The latter estimate follows by covering the full window with translates of a maximum dissociated set and applying Hölder to its nonnegative Fourier factors. For \(s>1/4\) and \(s<\delta\), \(ns\ll n s^2/\delta\) as well since \(\delta\le1\). Thus
\[
                       N(s)\ll n\min(s,s^2/\delta)\quad(s>0).          \tag{7}
\]
[Signed-return bound on every mask](../../solved-conjectures/research/lehmer-mahler-measure/randomly-selecting-geometric-powers-with-almost-no-erasures.md#counting-signed-returns-on-a-prescribed-mask)

The contribution of \(|\rho|>Bt\) to \({\cal A}\) is \(O(1/B)\) by (7) and dyadic summation. On compact sets the zero-count formula and (6) give the line integral against \(1/(1+y^2)\). This holds uniformly along varying \(t\in(0,1/2]\), by passing to a convergent subsequence if needed. The full integral is \(2/(1+2t)\), by elementary partial fractions, with continuity at \(2t=1\). For \(t\le\delta\) apply (7) below \(t\), in dyadic shells up to \(\delta\), and beyond \(\delta\). Each middle shell contributes \(O(t/\delta)\). This gives (2).
