# Which orders and scattering angles survive conditioning on two meetings

Choose a prime uniformly in \(X<p\le2X\), \(X=2^{n-1}\), a uniform nonzero multiplier \(x\), and a uniform generator \(y\) of \(\langle x\rangle\). Run the same pair of fair difference tapes at both marks for an independent geometric time \(J\) of parameter \(1-r\), \(0<r<1\). Their signed difference polynomial is \(W\). Require \(W(x)=0\), \(W(y)\ne0\). One may additionally require the meeting at \(x\) to be the first positive-time reunion. Then use fresh tapes for \(n\) positions, with signed difference \(V\), and require \(V(x)=0\). At the second stage each increment is either a fair bit or the sum of \(m=m(n)\to\infty\) fair bits with \(\ln m=o(n)\). There is no order cutoff.

Write \(S\) for success and \(s\) for the infimum of the native fair collision rates in the first case, or the infimum of the positive logarithmic Mahler measures in the second. In both cases \(s<\ln2\). The geometric-time prime mean is \(X\Pr(S)=\exp[-ns+o(n)]\). Indeed a cyclotomic factor vanishing at \(x\) would vanish at all generators of its subgroup, even in ramified characteristic. A shortest fixed native collision gives the matching lower bound at primes splitting in a near-minimizer's field, after removing small-order reductions. Its proper chronological prefixes are nonzero when a first reunion is required. For the upper bound use the native collision estimate and the norm charge detailed below. The same exponent holds when censoring \(J>n\). [Two meetings and the native Gaussian estimate, (1)–(3)](two-meetings-of-affine-walks-at-a-geometric-time-and-at-the-original-width.md)

## The order and the shared algebraic factor under the conditional law

Given \(S\), the clock and actual prime order satisfy, for fixed \(\epsilon>0\) and \(0<\kappa<1/2\),
\[
\begin{split}
 \limsup_{n\to\infty}\frac1n\ln\Pr_r(J\ge\epsilon n\mid S)
      &\le \epsilon\ln r,\\
 \Pr_r(\operatorname{ord}_p x\le X^\kappa\mid S)
      &\le X^{-(1-2\kappa)+o(1)}+X^{-(1-s/\ln2)+o(1)}.       \tag{1}
\end{split}
\]
With conditional probability \(1-X^{-(1-s/\ln2)+o(1)}\), both tapes have precisely one distinct irreducible factor marked at \(x\), and it is the same nontorsion unit factor \(P\) in both. Multiplicity within either tape is allowed. Let \(E(P)\) denote the limiting native fair collision exponent or the log Mahler measure in the respective experiments. For every fixed \(\delta>0\), the conditional probability that **any** marked factor of \(W\) has \(E(P)\ge s+\delta\) is at most
\[
                  e^{-\delta n+o(n)}+X^{-(1-s/\ln2)+o(1)}.           \tag{2}
\]
In particular, if the infimum is not attained, the conditional probability of every fixed finite set of marked factors tends to zero exponentially. In that case the first tape's length tends to infinity in probability, while its ratio to \(n\) tends to zero. These conclusions also hold for the censored clock.

For the clock inequality change parameter from \(r\) to a fixed \(R\in(r,1)\). On \(J\ge\epsilon n\) the likelihood ratio is at most \(O_{r,R}(1)(r/R)^{\epsilon n}\). Both parameters give the same exponent of success. Take the limit and then \(R\uparrow1\).

For the other estimates it is convenient to multiply probabilities by \(X\). The resulting prime average is a sum over roots with the extra factor \(X/(p-1)\), bounded above and below by absolute constants. Freeze \(W\ne0\) of width \(j\) and remove any initial monomial. The sum of its distinct factor degrees is at most \(j\), and the sum of their log measures is at most \(\tfrac12\ln j\). Every marked factor on the first event is nontorsion: the roots modulo \(p\) of \(\Phi_{p^a t}\) with \(p\nmid t\) are precisely the primitive \(t\)-th roots. A discrepancy \(W(x)=0,\ W(y)\ne0\) excludes them.

If \(P\mid W\) and \(P\nmid V\), every pair \((p,x)\) with \(P(x)=V(x)=0\) charges a factor of \(p\) in the nonzero norm \(N(V(\alpha))\), \(\alpha\) a root of \(P\). At each prime the different residue roots give independent quotients of the multiplication cokernel. This allows ramification. The total log norm over these factors is at most \(j\ln(2mn)+(n-1)(\ln j)/2\), with \(m=1\) in the fair case. After division by \(\ln X\), averaging the tapes and dividing by the number of primes shows that all such discrepancies together cost \(X^{-1+o(1)}\) in the scaled success probability. The identically zero \(V\) costs at most \(\mathbb E[J]2^{-n}\) there, because its probability is \( [4^{-m}\binom{2m}{m}]^n\le2^{-n}\).

For either nonzero tape, distinct marked factors at the same root force the prime to divide the discriminant of its primitive squarefree part. For \(W\) this log discriminant is \(O(j\ln(2j))\), and for \(V\) it is \(O(n\ln(2mn))\), by the Vandermonde bound using the two-norm of the tape. Its content and leading coefficient have absolute value \(<p\) for nonzero \(V\) in the stated range of \(m\). Bound the number of candidate first roots by \(j\) at each excluded prime. The geometric clock has all fixed moments, so the union of the two exclusions costs \(X^{-1+o(1)}\) in scaled probability. Dividing by \(X\Pr(S)\) gives the uniqueness assertion.

When a marked nontorsion \(P\mid W\) also divides \(V\), averaging the independent second tape costs at most \(\exp[-ns+o(n)]\). If \(E(P)\ge s+\delta\), this improves to \(\exp[-n(s+\delta)+o(n)]\). For the fair law this is subadditivity at \(P\). For the widened law use the Gaussian estimate of the two-meeting theorem with the fixed number \(s+\delta\) replacing its lower bound on \(\ln M(P)\); the constants can depend on \(\delta\). Summing at most \(j\) field roots per prime and using the preceding discrepancy bound proves (2), with the equivalent overcount by all marked incidences also bounded by the sum of the factor degrees.

For (1), retain the small-order test *before* averaging the native second tape. For \(Y=\lfloor X^\kappa\rfloor\), every root of order at most \(Y\) of every nontorsion \(P\mid W\) charges at least \(\ln X\) to
\[
 \sum_{P\mid W\ {\rm nontorsion}}\sum_{i\le Y}
        \ln|\operatorname{Res}(P,T^i-1)|
       \le jY\ln2+\tfrac14 Y(Y+1)\ln j .
\]
The norms here are nonzero and each distinct field root again counts separately. Multiplying their prime mean by the native second-tape cost, and adding the modular discrepancy, gives a scaled numerator at most \(X^{2\kappa-1+o(1)}e^{-ns+o(n)}+X^{-1+o(1)}\). This proves the stated conditional bound. In particular the order-free observation itself selects orders above \(p^{1/2-\epsilon}\) with exponentially high conditional probability. [Norm charge at distinct marked roots](../../solved-conjectures/research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md)

## Both scattering phases on their boundary circles

At fixed \(p,x,y\), let \(a_j(x,y)\) be the probability of the required first-stage event given \(J=j\), with either reunion convention. For the strict convention these are genuine first-hit probabilities for the joint difference walk: the first coordinate must return to zero for the first time and the second coordinate must then be nonzero. Equivalently, start the joint chain at the origin and sum its first positive-time arrival amplitudes in the section \(\{0\}\times\mathbb F_p\) over the nonzero second coordinates, using transition probabilities.

For the second stage put \(c_k=\Pr(V_k(x)=0)\), \(U_{n,x}(w)=\sum_{h\ge0}c_{n+h}w^h\), and \(H_{n,x}(w)=(1-w)U_{n,x}(w)\), using radial Abel limits on the unit circle away from one. For fixed \(\eta>0\), throughout \(|w|=1,\ |1-w|\ge\eta\), one has
\(\Re H_{n,x}(w)\ge c_\eta c_n\) and \(|H_{n,x}(w)|\le2c_n\). These bounds follow from the positive triangular decomposition of the actual delayed return sequence and hold for either second-stage law. Define the first-stage polynomial with finite observation horizon \(n\) by
\[
 A_n(z,w)=X\,\mathbb E_{p,x,y}
        \left[H_{n,x}(w)\sum_{j=1}^n a_j(x,y)z^j\right],
 \quad B_n(t)=X\,\mathbb E_{p,x,y}
        \left[c_n\sum_{j=1}^n a_j(x,y)t^j\right].
\]
Then the actual boundary values satisfy
\[
\sup_{|w|=1,\ |1-w|\ge\eta}
 \int_{-\pi}^{\pi}
      \left|\frac1n\ln |A_n(e^{i\theta},w)|+s\right|
                        \frac{d\theta}{2\pi}\ \longrightarrow\ 0.       \tag{3}
\]
In particular the first phases where destructive interference changes the measured exponential rate by a fixed amount have vanishing angular measure, uniformly over the chosen second frequency. The statement concerns the prime-averaged amplitudes and allows exceptional individual phases.

For any fixed \(0<t<1\), \(B_n(t)=e^{-ns+o(n)}\) by the censored geometric experiment. The same estimate holds at \(t=1\): the native bound costs at most \(O(n^2)e^{-ns+o(n)}\) on summing \(j\le n\), the norm errors are polynomial multiples of \(X^{-1}\), and \(B_n(1)\ge B_n(t)\). Now \(\sup_{|z|=1}|A_n(z,w)|\le2 B_n(1)\) while \(\Re A_n(t,w)\ge c_\eta B_n(t)>0\). The Poisson kernel at \(t\) is bounded below on the unit circle by \((1-t)/(1+t)\). Poisson–Jensen for the polynomial gives
\[
 \int\ln\frac{2 B_n(1)}{|A_n(e^{i\theta},w)|}\,\frac{d\theta}{2\pi}
 \le\frac{1+t}{1-t}\ln\frac{2 B_n(1)}{c_\eta B_n(t)}=o(n).
\]
Zeros on the circle give integrable logarithms. Since \(n^{-1}\ln[2B_n(1)]\to-s\), this gives (3).

## A zero-count criterion on the first scattering circle

Let \(\mu_{n,w}\) place mass \(1/n\) at every zero of \(A_n(\,\cdot\,,w)\), with its multiplicity. For either second-stage law and **either first-reunion convention** there is the following dichotomy, uniformly on each closed second-frequency arc \(|1-w|\ge\eta>0\).

* If the Lehmer infimum is zero, \(\mu_{n,w}\) converges weakly to uniform probability on \(|z|=1\).
* If the infimum is positive, there is a fixed \(\sigma>0\) such that \(\mu_{n,w}(\{|z|\le1+\sigma\})\to0\).

Thus the zeros of this polynomial of actual first-stage observation times give a gap criterion. The first bullet puts a full unit mass on the original frequency circle. The second leaves an open neighborhood of the closed unit disk with vanishing normalized zero count. The criterion does not decide which alternative holds.

**Positive gap.** Write \(H_0=\ln(1.3)\). A noncyclotomic irreducible unit with \(H\le H_0\) is reciprocal by Smyth's theorem. For a random width-\(j\) fair difference tape,
\[
 \mathbb E\!\left[{\bf1}_{W\ne0}
          \sum_{\substack{P\mid W\ {\rm nontorsion}\\H(P)\le H_0}}\deg P
        \right]\le C e^{-\xi j}                                      \tag{4}
\]
for some \(\xi>0\) under the gap. In fact each such factor has native return probability at most \(e^{-je_*}\), where \(e_*>0\) is the native fair infimum. The bounded-measure polynomial count is at most \(\exp(C(1+d))\) at degree \(d\). Thus degrees at most a sufficiently small fixed multiple of \(j\) cost \(O(e^{-je_*/2})\) together, allowing the degree weights. For the other degrees, the parity polynomial is uniform among binary-coefficient polynomials of degree \(<j\). A rational reciprocal monic factor of degree \(d\) gives a reciprocal monic divisor of the same degree modulo two. Its divisibility probability is \(2^{-d}\) for each of the at most \(2^{\lfloor d/2\rfloor}\) possibilities. Sum over the larger \(d\) and bound total detected degree by \(j\) on the nonzero event. This proves (4). [Reciprocal divisor and degreewise counting estimates](how-often-a-fair-difference-polynomial-can-detect-a-near-invariant-primitive-source.md#counting-all-detected-factors-in-one-sample)

For \(H>H_0\) the native second probability costs at most \(\exp[-n(s+\xi')+o(n)]\) for some fixed \(\xi'>0\). In the widened case use \(H_0>s\) in the Gaussian bound. For the fair case the native largest-atom exponent \(I(H_0)\) is at least \((1-e^{-2H_0})/2>0.20\), from the first term of its positive series. Both infima are at most the log of Lehmer's number, below \(0.164\). [Binary fiber estimate and positive series for \(I\)](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Let \(B_{n,j}=[z^j]B_n(z)\). Applying (4) before paying the native second collision, then using the high-measure bound and the modular norm error, gives uniformly for \(j\le n\)
\[
 B_{n,j}\le C e^{-\xi j}e^{-ns+o(n)}
         +j e^{-n(s+\xi')+o(n)}+X^{-1+o(1)} .
\]
Consequently \(B_n(e^\lambda)\le e^{-ns+o(n)}\) for every sufficiently small fixed \(\lambda>0\), for example when \(\lambda<\min(\xi,\xi',\ln2-s)\). The same holds for \(|A_n(z,w)|/2\) throughout \(|z|\le e^\lambda\). The lower bound at \(z=1/2\) is \(c_\eta e^{-ns+o(n)}\). Poisson–Jensen in this larger disk gives a total Green-function sum of zeros at that point of \(o(n)\); on \(|z|\le1+\sigma<e^\lambda\) its kernel has a strictly positive minimum. This proves the second bullet.

**Zero infimum.** At each fixed \(R>1\) we show \(n^{-1}\ln B_n(R)\to\ln R\) under either reunion convention. The upper bound is \(R^nB_n(1)\). For the lower bound, fix a nontorsion unit \(\beta\) of arbitrarily small positive log measure \(H\), and let \(F\) be a shortest nonzero signed return there, of length \(L\ge3\). Existence follows from the embedding upper bound on binary support; a one- or two-term return is impossible at a nontorsion unit. Choose a fixed arbitrarily large prime \(g\ge3\) such that \(T^g-\beta\) is irreducible over \(\mathbb Q(\beta)\), and write \(\gamma^g=\beta\). Such primes exist since the unit group modulo torsion is finitely generated, and the prime-degree binomial criterion then applies. The power-degree height identity gives \(\ln M(\gamma)=H\).

Use the largest \(j_n=g(ML+1)\le n\). Regard chronological time as \(ML+1\) consecutive rounds of \(g\) sites. In the first position of every round, prescribe \(M\) complete chronological copies of the signed tape \(F\), followed by a zero. In the last position, prescribe a zero followed by \(M\) complete copies of \(F\). Both lanes return at the end. During the interior, after the first lane has hit zero at its \(hL\)-th digit, the last lane has taken either \(hL-2\) or \(hL-1\) digits of its excursion copies, according to whether its digit of that round has been read. Neither is a multiple of \(L\). In the last round the last lane remains nonzero until its last digit. In the first round the very first digit differs. Thus after each proper nonempty prefix at least one prescribed lane is nonzero. Independence of \(1,\gamma,\ldots,\gamma^{g-1}\) over \(\mathbb Q(\beta)\) prevents other lanes from cancelling it, including at intermediate positions where the residue classes of the exponents have rotated.

The two prescribed lanes cost at most \(2(ML+1)\ln4\) in negative log probability. The other \(g-2\) lanes need only return at their last step, with combined probability \(c_{ML+1,1}(\beta)^{g-2}\). Its negative logarithm is at most \(j_n H+o_{\beta,g}(n)\), by Cauchy–Schwarz and norm packing at \(\beta\). The fixed-source second-stage probability at \(\gamma\) is likewise at least \(e^{-nH-o_{\beta,g}(n)}\), using \(\ln m=o(n)\) when applicable. On a positive proportion of the primes, \(\gamma\) has a residue \(x\) of order \(>n^3\). Indeed one can take completely split primes and remove the divisors of the norms of \(\gamma^i-1\) for \(i\le n^3\). At each such root all signed equalities at every prefix through \(n\) are exactly native, since \(n^{\deg\gamma}e^{nH}<p\) for large \(n\). For every nonzero first tape of the indicated length at most \(n\) possible generators \(y\) annihilate it, out of \(\varphi(\operatorname{ord}_p x)\gg(\operatorname{ord}_p x)^{2/3}\). Thus the extra discrepancy test survives with probability \(1-o(1)\). This supplies a genuine first positive-time reunion at \(j_n=n-O_{\beta,g}(1)\) with scaled two-meeting mass at least \(\exp[-n(2H+2\ln4/g)-o_{\beta,g}(n)]\). Let \(H\downarrow0\) and \(g\to\infty\), after taking the width limit, to obtain the lower bound for \(B_n(R)\).

For completeness, along any allowed sequence of second phases the subharmonic functions \(n^{-1}\ln|A_n(z,w)|\) are bounded above on compact sets by \(\ln^+|z|+o(1)\). Inside the unit disk they attain the limiting harmonic upper value zero at the fixed positive test point. Outside it their values at any fixed real \(R>1\) tend to \(\ln R\), since \(\Re A_n(R,w)\ge c_\eta B_n(R)\). Subharmonic compactness and the maximum principle on these two domains therefore give convergence in local \(L^1\) to \(\ln^+|z|\). Taking its distributional Laplacian, divided by \(2\pi\), gives uniform mass one on the unit circle. The degree bound \(n\) upgrades vague convergence to weak convergence. This proves the first bullet and the stated uniformity.


## The second frequency approaching the stationary pole

Continue to use the uniform generator companion. The Abel value at \(w=1\) is \(H_{n,x}(1)=1/p\). For any sequence \(|w_n|\le1\), let
\[
 \tau=\lim_{n\to\infty}-n^{-1}\ln|1-w_n|\in[0,\infty],\qquad
 b(\tau)=\min(s+\tau,\ln2),
\]
when this limit exists, with the usual infinite value at \(w_n=1\). Then
\[
 \int\left|\frac1n\ln|A_n(e^{i\theta},w_n)|+b(\tau)\right|
                      \frac{d\theta}{2\pi}\longrightarrow0.              \tag{5}
\]
The zeros have the following transition, also for a genuine first positive-time reunion.

* For \(\tau\ge\ln2-s\), the measures \(\mu_{n,w_n}\) converge weakly to uniform probability on the unit circle.
* For \(\tau<\ln2-s\), they have the alternatives proved above. Under a positive gap their mass in a fixed disk \(|z|\le1+\sigma\) tends to zero, for some \(\sigma>0\) depending on the gap and \(\tau\). Under a zero infimum they converge to uniform probability on the unit circle.

The stationary part can therefore restore a full circle of zeros even under a positive Mahler gap. There is no restriction on the argument of the approach within the closed Abel disk.

**A finite mixing bound from the two recorded first tapes.** Every passing prefix of width at most \(n\) has a block length \(T\le n^{O(1)}\) for which every nonprincipal Fourier product of the second difference walk is at most \(1/2\). Write \(t=\operatorname{ord}_p x\) and \(q=\ln p\). For \(t\ge q\) this is the uniform large-order mixing bound for ordinary bits, which also bounds all widened laws. For \(t<q\) the discrepancy gives \(p\mid\operatorname{Res}(\Phi_t,W)\ne0\), so \(q\le d\ln n\) with \(d=\varphi(t)\). For \(\xi\ne0\) take the centered residue representatives \(a_i\) of \(\xi x^i\) for \(0\le i<t\). The element \(\sum_i a_i\zeta_t^i\) of the cyclotomic order vanishes modulo \(p\) at each of the \(d-1\) primitive roots other than \(x^{-1}\). At \(x^{-1}\) its value is \(t\xi\ne0\). Because \(p\equiv1\bmod t\), these reductions give distinct prime ideals over \(p\). The nonzero norm, the arithmetic-geometric mean inequality on its conjugates, and Parseval on all \(t\)-th roots give
\[
 \sum_{i<t}\|\xi x^i/p\|^2\ge(d/t)p^{-2/d}\ge d/(tn^2).
\]
The complete-period fair Fourier product is at most the exponential of a negative absolute multiple of this sum. Repeating the period proves the bound, including for the widened layer. [Large-order contraction and complete-period Fourier packing](the-first-return-law-at-every-diverging-multiplicative-order.md#fixed-orders-and-the-recurrence-boundary)

Put \(v_{n+j}=c_{n+j}-1/p\). The Fourier products are nonnegative and any shifted \(T\)-block contracts all nonprincipal frequencies. Therefore
\[
 v_n\le R_x=\sum_{j\ge0}v_{n+j}\le 2T v_n,\qquad
 \sum_{j\ge0}jv_{n+j}\le 4T^2 v_n .
\]
Uniformly at the passing marks, for \(\epsilon=1-w\), \(|w|\le1\),
\[
 H_{n,x}(w)=p^{-1}+\epsilon R_x+O(|\epsilon|^2 T^2v_n).                 \tag{6}
\]
This follows from \(|w^j-1|\le j|\epsilon|\). When \(\tau>0\) and \(w_n\ne1\), rotation by \(-\arg\epsilon/2\) makes both \(p^{-1}\) and \(\epsilon R_x\) have real part at least their modulus divided by \(\sqrt2\), since \(\Re\epsilon\ge0\). The remainder is \(o(|\epsilon|R_x)\). At \(w_n=1\) use the exact stationary term. When \(\tau=0\), the positive triangular expansion used in (3) bounds \(\Re H_{n,x}(w_n)\) below by \(c\min(1,|\epsilon|^3)c_n\) throughout the closed disk: \(\Re(1-w)\ge|\epsilon|^2/2\) and the same geometric sum bounds all the longer triangles. The upper bound is \(2c_n\).

For a fixed \(u\in(0,1]\), the first-gate weighted mass \(X\mathbb E\sum_{j\le n}a_j u^j\) is between a positive constant and \(O(n^2)\). The upper bound counts roots. The lower uses even one fixed nontorsion source and its shortest excursion on a positive fraction of split primes, as above. Replacing \(c_n\) by \(v_n\) in \(B_n(u)\) consequently retains its rate \(e^{-ns+o(n)}\), since \(s<\ln2\). For \(\tau>0\), (6) thus bounds \(|A_n(u,w_n)|\) above and below at rate \(e^{-nb(\tau)+o(n)}\); the upper bound at \(u=1\) also holds for the sum of the absolute coefficient values. The subexponential comparison for \(\tau=0\) gives the same conclusion there. The Poisson–Jensen argument for (3) now gives (5).

For the zero exclusion under a positive gap, take \(\tau<\ln2-s\). At \(\tau=0\) the existing larger-disk upper bound applies together with the new interior lower. For \(\tau>0\), (6) bounds the absolute coefficient sum on \(|z|\le e^\lambda\) by \(O(n^2)e^{\lambda n}/X+e^{-\tau n+o(n)} B_n(e^\lambda)\). Choose \(\lambda>0\) below both the earlier extension radius in log coordinates and \(\ln2-s-\tau\). The upper is \(e^{-nb(\tau)+o(n)}\), and the lower at \(z=1/2\) has the same rate. Interior Jensen again bounds the number of zeros in a smaller closed disk by \(o(n)\).

**Late first reunions for the stationary contribution.** For each prime \(X<p\le3X/2\), all but \(o(p)\) marks have order \(>n^4\) and satisfy \(u_i(x)-2^{-i}\le n^4/p\) for every \(i\le n\), where \(u_i\) is the ordinary first-stage return probability. Indeed \(\sum_x(u_i(x)-2^{-i})\le i\) by counting the roots of each nonzero fair difference word, and there are at most \(O(n^8)\) marks of smaller order. At every such mark \(u_n-2^{-n}\ge1/p-2^{-n}\ge1/(4p)\). If \(f_i\) denotes the true first positive-time return probability, then \(f_1=1/2\) and \(f_i\le u_i-2^{-i}\) for \(2\le i\le n\). Set \(U_0(z)=(1-z/2)^{-1}\) and \(F_+(z)=\sum_{2\le i\le n}f_i z^i\). Through degree \(n\) the renewal series equals \(\sum_{k\ge0}U_0^{k+1}F_+^k\). All terms with \(k\ge2\) have total coefficient sum \(O(n^{10}/p^2)\), by \(F_+(1)\le n^5/p\). In the term \(U_0^2F_+\), an excursion of length \(i\) has multiplier \((n-i+1)2^{-(n-i)}\) at degree \(n\). Thus excursions shorter than \(n-C\ln n\) contribute \(o(1/p)\) for a sufficiently large absolute \(C\), and
\[
                       \sum_{n-C\ln n\le i\le n} f_i(x)\gg 1/p .
\]
Each such excursion has a nonzero first tape. Its generator rejection loses at most \(n/\varphi(\operatorname{ord}_p x)=o(1)\). A positive fraction of dyadic primes lie in this subinterval, so
\[
           X\mathbb E_{p,x,y}\sum_{n-C\ln n\le i\le n}a_i(x,y)\gg1.     \tag{7}
\]
It holds for both reunion conventions.

For \(\tau\ge\ln2-s>0\), use the stationary lower from the rotated real part of (6) on (7). At every fixed real \(R>1\) this gives \(|A_n(R,w_n)|\ge R^{n-O(\ln n)}e^{-n\ln2-O(1)}\). For \(\tau<\ln2-s\) under a zero infimum, use the earlier long two-lane excursion lower. Its scaled \(v_n\) contribution has rate at least \(-2H-2\ln4/g\) for arbitrarily small \(H\) and arbitrarily large fixed \(g\): subtracting the stationary piece costs at most \(n/X\) at its single coefficient. At \(\tau>0\) the rotated real part of (6) retains this contribution times \(|\epsilon|\); at \(\tau=0\) the triangular comparison loses only \(e^{o(n)}\). In both circle cases the normalized potential \(n^{-1}\ln|A_n(z,w_n)|+b(\tau)\) is thus pinned to zero inside and to \(\ln R\) at positive real exterior points. The preceding subharmonic argument proves the asserted weak convergence.



There is also an exact radius just before stationarity takes over. Under a positive gap fix any \(\lambda_0>0\) for which (4) gives \(B_n(e^{\lambda_0})\le e^{-ns+o(n)}\). Whenever \(0<\Delta=\ln2-s-\tau<\min(\lambda_0,\ln2-s)\),
\[
       \mu_{n,w_n}\ \longrightarrow\
       \text{uniform probability on } |z|=e^\Delta .                     \tag{8}
\]
Indeed \(\tau>0\). On each compact subset of \(|z|<e^{\lambda_0}\), (6) bounds the normalized log modulus above by \(\max(-s-\tau,\ln|z|-\ln2)+o(1)\). For \(|z|\le1\) the stationary contribution is \(e^{-n\ln2+o(n)}\), which is smaller than the first entry, and for \(|z|>1\) it is at most \(e^{n(\ln|z|-\ln2)+o(n)}\). The native comparison with \(B_n(e^{\lambda_0})\) supplies the first entry throughout. The value at \(z=1/2\) attains the constant branch in the limit, and (7) together with the rotated real part in (6) attains the logarithmic branch at any positive real \(R\in(e^\Delta,e^{\lambda_0})\). The same compactness argument therefore identifies the limiting potential separately inside the circle and in this outer annulus. Its distributional Laplacian there already gives full mass one on \(|z|=e^\Delta\); the degree bound leaves no mass elsewhere. This proves (8).

