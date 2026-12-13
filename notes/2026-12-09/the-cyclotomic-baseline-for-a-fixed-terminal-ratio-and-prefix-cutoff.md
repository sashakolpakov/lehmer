# The cyclotomic baseline for a fixed terminal ratio and a fixed prefix cutoff

Let \(p\) range uniformly over the primes \(2^{n-1}<p<2^n\). At a multiplier write \(c_j\) for the fair binary collision probability at the first \(j\) powers and \(r_j=c_{j+1}/c_j\). Fix a rational \(0<\delta<1\) and an irrational \(\tau\in(1/2,1)\) of finite irrationality exponent. In particular any algebraic irrational in this interval is allowed. Let \(J_n(p)\) count all nonzero multipliers satisfying
\[
             c_n(y)\ge p^{-\delta},\qquad r_n(y)>\tau,
\]
and let \(J_n^{\rm cyc}(p)\) count just those among them with \(\varphi(\operatorname{ord}_p y)\le n\). These are exactly the orders which can occur at roots of cyclotomic polynomials of degree at most \(n\). A single explicit characteristic-zero constant satisfies
\[
          \lim_{n\to\infty}\frac{\mathbb E_p J_n^{\rm cyc}(p)}{n}
                 =\kappa_{\delta,\tau}.                               \tag{1}
\]
For \(0<\delta<1/2\) this gives a fixed-threshold test of Lehmer's conjecture. Set \(\tau_j=1-\sqrt2/j,\ j\ge3\). Then
\[
 \text{Lehmer's conjecture}\quad\Longleftrightarrow\quad
     \exists j\ge3:\quad
       \liminf_{n\to\infty}\frac{\mathbb E_p J_n(p)}n
                                  =\kappa_{\delta,\tau_j}
          \quad\text{at }\tau=\tau_j .                                 \tag{2}
\]
Under a gap the full limit equals this baseline for all sufficiently large \(j\). Under failure the lower limit is strictly larger for each \(j\), with a possible dependence of the excess on \(j,\delta\).

## The joint model for the prefix and the last bit

Take independent geometric prime valuations \(\Pr(V_\ell\ge k)=\ell^{-k}\), and put \(K_Y=\prod_{\ell\le Y}\ell^{V_\ell}\). For a primitive \(q\)-th root of unity \(\zeta_q\), form the piecewise linear function \(f_q(t)\) by its values
\[
            f_q(j/q)=-q^{-1}\ln c_j(\zeta_q),\qquad j=0,1,\ldots .
\]
The functions have slopes in \([0,\ln2]\). On every compact subinterval of \(x>0\), the cyclotomic ratio theorem gives almost sure uniform convergence of \(r_{\lfloor K_Y/x\rfloor}(\zeta_{K_Y})\) to \(R(x)\). Define
\[
       f(t)=\lim_{Y\to\infty}f_{K_Y}(t),\qquad D(x)=xf(1/x).
\]
In this notation the constant is the finite integral
\[
          \kappa_{\delta,\tau}=\int_0^\infty
              \Pr\{R(x)>\tau,\ D(x)<\delta\ln2\}\,dx.                 \tag{3}
\]
It is positive: for sufficiently small \(x\), the repeated terminal bits give the strict ratio bound, and matching counts separately within each residue class modulo the order gives \(D(x)\le x\ln(2+1/x)<\delta\ln 2\). The same two estimates before passage to the limit give strict inequalities uniformly on a sufficiently short interval away from zero. [Cyclotomic ratio model and stripping estimates (2), (5), (6)](the-cyclotomic-contribution-to-the-mean-terminal-collision-count.md#removing-a-large-prime-from-the-conductor)

To verify the joint model, consider any prime \(\ell\nmid k\). At \(q=k\ell\) and \(j=\ell u+v\), \(0\le v<\ell\), the all-zero contribution of the independent order-\(k\) lanes to \(c_j\) is \(c_u^{\ell-v}c_{u+1}^v\), with both probabilities evaluated at \(\zeta_k\). If \(\epsilon_j\ge0\) is the relative contribution of nonzero common lane values, the exact identity is
\[
        f_{k\ell}(j/(k\ell))
             = f_k(j/(k\ell))-(k\ell)^{-1}\ln(1+\epsilon_j).
\]
The intermediate values interpolate on this same grid. If \(\ell\mid k\), the relative degree is \(\ell\), giving only the all-zero lane contribution and exact interpolation equality. Hence \(f_{K_Y}\) decreases to a nonnegative limit, locally uniformly by the common Lipschitz bound. Its derivative, almost everywhere for \(t>0\), is
\[
                        f'(t)=-\ln R(1/t).                             \tag{4}
\]
Indeed away from the countable collection of grid endpoints the derivatives of the piecewise linear approximants are \(-\ln r_{\lfloor K_Yt\rfloor}(\zeta_{K_Y})\); integrate on any compact interval and pass to the limit by bounded convergence.

The joint law over ordinary conductors follows from the same finite-prime approximation. For \(q/n\) in a compact interval \([a,b]\subset(0,\infty)\), successively remove in descending order the prime divisors \(\ell>Y\). Off a proportion \(o_Y(1)\) uniformly for large \(n\), each occurs once and its preceding conductor \(k\) satisfies \(2^{\omega(k)}\ln(2k)\le\sqrt\ell\). The ratio at the physical width changes by \(O_a(\sum_{\ell>Y}e^{-c_a\sqrt\ell})\). In the same proof the nonzero lane contribution \(\epsilon_j\) itself is bounded by \(O_a(e^{-c_a\sqrt\ell})\) for both endpoints of each interpolated interval with \(j/(k\ell)\le 1/a+1\). The preceding identity thus gives at most the same total error for the prefix function. At fixed \(Y\), the small-prime part \(q_Y\) has the limiting law of \(K_Y\), independent of the uniform coordinate \(q/n\in[a,b]\). This follows by first truncating the valuations and counting the fixed residue classes. For each bounded \(q_Y\) the finitely many floor discontinuities have zero length in \(x=q/n\). Letting \(Y\) increase therefore gives joint convergence of
\[
              \bigl(q/n,\ r_n(\zeta_q),\ -n^{-1}\ln c_n(\zeta_q)\bigr)
                    \quad\text{to}\quad \bigl(x,R(x),D(x)\bigr)
\]
with \(x\) uniform on that interval and independent of the prime valuations.

## Why the two fixed boundaries have zero mass

Almost surely, for **all** \(x>0\) simultaneously, \(R(x)\) is either rational or a Liouville number. Here an irrational Liouville number admits rational approximations of arbitrarily large exponent. We give the argument since it specifies fixed thresholds which the continuity-point formulation would leave undecided.

Set \(y_j=\exp((j!)^2)\), and fix \(H=20\). The elementary prime sum \(\mathbb E\ln K_z=\sum_{\ell\le z}\ln\ell/(\ell-1)\sim\ln z\) implies that \(\ln K_{y_{j-1}^{H}}\le\ln y_j\) eventually almost surely, by Markov's inequality and \(\sum_j j^{-2}<\infty\). In the disjoint block \(y_{j-1}^{H}<\ell\le y_j^{H}\), require the log contribution from \(\ell\le y_j\) to be at most \(3\ln y_j\), and require that no prime between \(y_j\) and \(y_j^H\) is selected. The former event has probability bounded below by Markov, and the latter, independently, has probability tending to \(1/H\) by Mertens' product. These block events occur infinitely often by independence. Along this subsequence \(K_{y_j}\le y_j^4\). Almost surely the good stripping condition holds at every sufficiently large selected prime, by the summable exceptional estimate for (6) in the cyclotomic ratio theorem.

For \(a\le x\le b\), take the rational
\(v_j(x)=r_{\lfloor K_{y_j}/x\rfloor}(\zeta_{K_{y_j}})\).
Its reduced denominator is at most \(4^{1+K_{y_j}/a}\), since it is the quotient of the two fair collision counts with a further denominator factor four. The gap, followed by the stripping estimate, gives
\[
       |R(x)-v_j(x)|
          \ll_a \sum_{\ell>y_j^{H}} e^{-c_a\sqrt\ell}
          \ll_a \exp[-c'_a y_j^{10}].
\]
If \(R(x)\) is irrational these rationals have unbounded denominators as the error tends to zero. Along this sequence the error is eventually smaller than every fixed inverse power of the reduced denominator. Covering \(x>0\) by countably many compact intervals proves the assertion. Consequently \(R(x)=\tau\) never occurs in any such realization for an irrational \(\tau\) of finite irrationality exponent. The order-ratio limiting measure is in particular carried by a set of Hausdorff dimension zero, since both the rationals and Liouville numbers have this property. Rational thresholds and Liouville thresholds are not asserted to be free of atoms.

The prefix boundary also has zero length almost surely. On a set of positive length where \(f(t)=t\delta\ln2\), absolute continuity and the density theorem would give \(f'(t)=\delta\ln2\) at almost every point of that set. By (4) this would imply \(R(1/t)=2^{-\delta}\). For rational \(0<\delta<1\) the latter number is algebraic irrational; Liouville's elementary rational approximation bound for a root of its integer minimal polynomial gives finite irrationality exponent. Hence \(D(x)=\delta\ln2\) has zero length, changing variables \(x=1/t\) on compact intervals. The proof applies as well to any real \(\delta\) for which \(2^{-\delta}\) is irrational of finite irrationality exponent.

## Transfer of the two measured inequalities at the original prime width

Use every label \(\Phi_q\) of degree at most \(n\), so \(q\le2n^2<p\) for large \(n\). Distinct labels give disjoint field-root sets and every root has order exactly \(q\). The excess \(c_i(y)-c_i(\zeta_q)\) at a root is nonnegative, for \(i=n,n+1\). A fixed signed difference word with nonzero native value has absolute norm at most \((n+1)^{\varphi(q)}\); each modular root of that word contributes its own evaluation ideal and hence one \(\ln p\) to the norm. Averaging over the word, summing over these polynomially many labels, and dividing by the prime count gives mean total excess \(2^{-n}n^{O(1)}\). The mean number of incidences with excess above \(2^{-n\delta}/n^2\) at either width is \(2^{-(1-\delta)n}n^{O(1)}\).

Off these incidences, whenever either prefix passes, the errors in the prefix relative to the larger probability and in the terminal ratio are \(O(n^{-2})\). On the dyad, the normalized logarithmic threshold \(\delta\ln p/n\) differs from \(\delta\ln2\) by \(O(1/n)\). Thus the actual count is sandwiched in mean, with an exponentially small additive error, by the sums of \(\varphi(q)\mathbf1_{q\mid p-1}\) over the two deterministic native tests relaxed or tightened by \(O(1/n)\) in normalized log prefix and \(O(n^{-2})\) in ratio. Choose the constants so the inner test implies a passing native prefix at each prime; for the outer comparison it suffices that the measured prefix passes. Any order satisfying the relaxed ratio condition admits a nonzero terminal return natively and hence already has \(\varphi(q)\le n\).

Siegel–Walfisz on moduli \(q\le2n^2\) replaces each weighted dyadic sum in mean by the ordinary number of its native orders, with total error \(o(1)\). On \(a\le q/n\le b\), joint convergence and the zero-measure boundaries prove (3) for either comparison, including the vanishing threshold adjustments. The orders \(q<an\) cost at most \(an\) in the native sum. For \(q>bn\) use \(\varphi(q)\le n\) and the bounded dyadic mean of \((q/\varphi(q))^2\), which costs \(O(n/b)\). The limiting measure has the same far-tail bound, either by the open-set inequality on finite intervals or directly from the ratio-degree condition. Sending \(a\downarrow0,\ b\to\infty\) proves (1).

Finally suppose the Mahler gap holds. For all sufficiently large \(j\), the nontorsion native ratio ceiling lies strictly below \(\tau_j\). Any measured point of order with totient exceeding \(n\) has no cyclotomic marked factor in a nonzero terminal difference. The two-word norm count gives a mean \(O_\delta(2^{-(1-2\delta)n}n^{O(1)})\) of such points passing both tests: the first word hits with terminal disagreement at probability \((r_n(y)-1/2)c_n(y)\), and each eligible marked factor misses the second modular hit with probability at least the fixed ceiling gap times \(c_n(y)\). This proves the forward implication in (2). Under failure, for each fixed \(\tau_j<1\) choose a nontorsion unit of log Mahler measure below both \(\delta\ln2\) and \(-\ln\tau_j\). At a sufficiently large fixed seed width \(u\), the terminal ratio is strictly above \(\tau_j\) and both adjacent prefix collision rates are below \(\delta\ln2\). The fixed-unit radical replication theorem then gives a constant \(c>0\) and at least \(cn\) additional marks of order \(>\sqrt p\) on a proportion at least \(c\) of the primes in every large dyad. They are disjoint from the cyclotomic count since \(q\le2\varphi(q)^2\). The resulting strict excess over (1) proves the converse. [Native ceiling and full-width replication](a-single-terminal-collision-ratio-at-each-prime.md#one-native-ratio-appears-at-more-than-any-fixed-multiple-of-the-width)
