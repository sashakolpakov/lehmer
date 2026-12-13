# A single frequency bound for two weighted relation counts

Let \(p\) be an odd prime, \(x\in\mathbb F_p^\times\), and take any width \(n\ge1\). Write \(a_i=x^i\) for \(0\le i<n\). Use radians and put
\[
 f(t)=(2-\cos t)^{-1},\qquad
 \chi(h)=\prod_{i<n} f(2\pi h a_i/p),\qquad
 R(v)=\frac{\sum_h\chi(h)\cos(2\pi h v/p)}{\sum_h\chi(h)}.
\]
The numerator relative to the denominator is the normalized weighted count \(C_n(v)/C_n(0)\) of integer relations with endpoint \(v\). Its Fourier interpretation uses independent digits with law \((2-\sqrt3)^{|j|}/\sqrt3\) at integer \(j\). In particular \(R(1)=R(x^{n-1})=2-e^{u_n}\), where \(u_n=-\ln(Z_n/Z_{n-1})\) and \(Z_n=p^{-1}\sum_h\chi(h)\). [The finite count and the terminal resolvent identity](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md)

## A witness at one frequency in the original group

For every \(h,v\in\mathbb F_p\) one has both
\[
 \begin{split}
  (R(v)^{-2}-1)(\chi(h)^{-2}-1)&\ge\sin^2(2\pi hv/p),\\
  (R(v)^{-2}-1)(\chi(h)^{-1}-1)&\ge\sin^2(\pi hv/p).
 \end{split}                                                          \tag{1}
\]
In particular, if one frequency has \(\chi(h)\ge c>0\) and \(|\sin(\pi h/p)|\ge b>0\), the actual count ratio \(R(1)\) is at most \((1+b^2c/(1-c))^{-1/2}\) for \(c<1\). Both tests also apply with the last power in place of one. By the ordinary binary comparison, such a witness gives \(|S_n|\ge(2-R(1))^{n/2}\) at that very mark. [Binary collision comparison, (1)](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md)

To prove (1), use the unit vector \(g\) whose Fourier transform is proportional to \(\sqrt\chi\), and write \(T_v,M_h\) for physical translation by \(v\) and multiplication by \(e^{2\pi i h z/p}\), respectively. Their expectations in \(g\) are \(R(v)\) and
\[
 B(h)=\frac{\sum_k\sqrt{\chi(k+h)\chi(k)}}{\sum_k\chi(k)}.
\]
These expectations are positive. If two unitaries \(U,V\) commute up to a phase \(e^{i\gamma}\), their expectations \(r,b\) in a unit vector satisfy
\[
 |\sin(\gamma/2)|\,|r b|
       \le\sqrt{(1-|r|^2)(1-|b|^2)} .
\]
In fact \(\langle UV\rangle-rb\) and \(\langle VU\rangle-rb\) are bounded by the expression on the right, by Cauchy–Schwarz applied to centered vectors. Use the commutation relation and the triangle inequality. Here the phase is \(\pm 2\pi hv/p\).

Write \(\alpha=2-\sqrt3\). Since
\(\ln f(t)=2\sum_{j\ge1}\alpha^j(\cos jt-1)/j\), one has
\[
 \tfrac12(\ln f(t+s)+\ln f(t-s))-\ln f(t)\ge\ln f(s).
\]
This follows term by term from \((\cos js-1)\cos jt\ge\cos js-1\). Center the sum defining \(B(2h)\) at \(k\) and multiply these inequalities to obtain \(B(2h)\ge\chi(h)\). Also, under the even law proportional to \(\chi(k)\), Jensen gives
\[
 \ln B(h)\ge\tfrac12\mathbb E[\ln\chi(k+h)-\ln\chi(k)]\ge\tfrac12\ln\chi(h).
\]
For the last inequality average the two shifts \(h,-h\) in the expectation. The commutation estimate gives (1). The proof works for any labelled list of nonzero steps, with its corresponding \(R(v)\) and \(\chi(h)\).

For example take \(x=2\), \(n=\lceil\log_2p\rceil\) at **every** odd prime, and \(h=(p+1)/2\). At the first site \(\sin^2(\pi h/p)=\cos^2(\pi/(2p))\ge 3/4\). On subsequent sites, \(ha_i/p\) is \(2^{i-1}/p\bmod1\). As \(2^n<2p\), the sum of the squares of these real representatives over \(1\le i<n\) is less than \(1/3\). Since \(\ln(2-\cos t)\le t^2/2\), the witness has \(\chi(h)\ge c_*:=e^{-2\pi^2/3}/3\). Thus \(R(1)\le(1+3c_*/(4(1-c_*)))^{-1/2}<1\) uniformly, including primes immediately above a power of two. This illustrates a one-frequency certificate for the count ratio at the full original width.

There is a finite-dimensional limit of the first inequality in (1). For a generating list of vectors \(a_i\in\mathbb Z^d\), use its dual torus, and put \(G=\sum a_i a_i^{\mathsf T}\). For any \(v\in\mathbb Z^d\),
\[
                R(v)^2\le\frac1{1+v^{\mathsf T}G^{-1}v}.               \tag{2}
\]
If \(R(v)=0\) this is immediate. Otherwise apply the same translation and modulation proof on \(\ell^2(\mathbb Z^d)\), and let the modulating frequency in radians tend to zero along \(s w\). Then \(\chi(sw)^{-2}-1=s^2 w^{\mathsf T}G w+O(s^4)\) and the numerator from the doubled modulation is \(\sin^2(sw^{\mathsf T}v)\). Maximize over \(w\). If only the real span is in use, take the inverse on that span for \(v\) in the span.

## A strict gain at a fixed hyperbolic unit

Let \(P\) be the minimal polynomial of a fixed nontorsion algebraic unit with no conjugate on the unit circle. Let \(A\) be the transpose of multiplication by the unit in the integral power basis. It acts on the character torus \(\mathbb T^d\), and testing the site \(a_i\) reads the first coordinate of \(A^i h\). Put \(H=\ln M(P)\) and \(V(h)=\ln(2-\cos(2\pi h_1))\). The native return mass is
\[
                  Z_n(P)=\int_{\mathbb T^d}
                            \exp\!\left(-\sum_{i<n}V(A^i h)\right)dh .
\]
There are explicit finite constants \(C_P,B_P>0\), specified below, such that
\[
  g(P):=\lim_n-\tfrac1n\ln Z_n(P)
       \le H-B_P^{-1}\ln(1+e^{-C_P})<H.                              \tag{3}
\]
In particular if \(H<\ln2\), the count ratio at the natural width along every prime reduction tends to a value strictly greater than \(2-e^H\). This includes the plastic number. The finite-prime conclusion uses the fixed-source transfer of the **last increment** and its convergence to \(g(P)\). [Last coefficient at a fixed algebraic source](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md#the-last-coefficient-at-a-fixed-algebraic-source)

Choose a Euclidean norm and its induced torus distance \(\|\cdot\|_{\mathbb T}\). Split the real space into the invariant stable and unstable subspaces. Some integral vector \(v\) has nonintegral stable projection \(v_s\). Otherwise the image of \(\mathbb Z^d\) under stable projection would be a full lattice in the positive-dimensional stable space, preserved by both \(A\) and \(A^{-1}\), contrary to contraction of volume. The stable space has positive dimension since \(|\det A|=1\) and no root lies on the unit circle. Put \(z=v_s\bmod\mathbb Z^d\), of distance \(D>0\) from zero. Its orbit decays exponentially in both directions: forward use \(v_s\), backward use the congruent unstable vector \(-(v-v_s)\). Thus \(C_P=\operatorname{Lip}(V)\sum_{j\in\mathbb Z}\|A^jz\|_{\mathbb T}<\infty\). Choose a positive integer \(B_P\) so that \(\sum_{|j|\ge B_P}\|A^jz\|_{\mathbb T}<D/4\).

At any subset \(S\) of the sites \(0,B_P,\ldots,(\lfloor n/B_P\rfloor-1)B_P\), place the center \(z_S=\sum_{j\in S}A^{-j}z\). Its total potential in the observed interval is at most \(C_P|S|\), by the triangle inequality and \(V(0)=0\). Two different subsets give points whose paths are separated by at least \(3D/4\) at any site in their symmetric difference. Indeed the main term there is \(\pm z\) and all other translated terms combined have distance less than \(D/4\).

Around zero take the image of a small fixed stable ball plus \(A^{-(n-1)}\) of a small fixed unstable ball. Their radii can be chosen depending only on \(P\) so that this set is embedded in the torus, its path stays within \(D/4\) of zero, and the sum of its distances over all \(n\) sites is bounded independently of \(n\). The distances are dominated by the two summable norms of the stable forward and unstable backward iterates of the chosen small balls. Its Haar volume is \(c_P e^{-(n-1)H}\) because the unstable Jacobian is \(e^H\). The translates of this set around the \(z_S\) are disjoint. On each translate the added total potential is bounded by a fixed constant, using Lipschitz continuity. Summing their integrals gives \(Z_n(P)\gg_P e^{-nH}(1+e^{-C_P})^{\lfloor n/B_P\rfloor}\), proving (3).

## The interior deficit is positive at each fixed hyperbolic unit

Write \(e(y)=1-\cos(2\pi y)\), \(V=\ln(1+e)\), and \(Z_n(s)=\int\exp[-s\sum_{i<n}V((A^ih)_1)]\,dh\). At a fixed hyperbolic unit there is \(b(P)>0\) such that
\[
  \liminf_{n\to\infty}
       \frac1n\sum_{i<n}\mathbb E_{\chi} e((A^ih)_1)\ge b(P).
                                                                    \tag{4}
\]
The common limit of the single-site expectations as their distance from both ends tends to infinity also satisfies this bound. For \(H<\ln2\) the same deep-site lower bound holds for the actual count deficits \(1-C_n(x^i)/C_n(0)\) at every reducing prime at its natural width.

Here is a finite-volume estimate at large \(s\). Put \(\delta=1/(3\|P\|_1)\) and \(b_0=\ln(1+e(\delta))>0\). If the centered phases are \(y_i\in[-1/2,1/2)\), each recurrence sum \(c_i=\sum_{j=0}^d P_j y_{i+j}\) is an integer. A nonzero carry \(c_i\) forces \(|y_{i+j}|\ge\delta\) at some site. If the set of these bad sites has size \(k\), at most \((d+1)k\) carry positions can be nonzero, and every carry has size at most \(\|P\|_1\). Thus at most \(D_P^k\) carry strings occur for a fixed bad set, where \(D_P=(2\|P\|_1+1)^{d+1}\). For any fixed string, subtract one representative. The difference list obeys precisely the homogeneous real recurrence with polynomial \(P\) and lies in \([-1,1]\). Its first and last \(d\) coordinates are bounded. In the real state space this bounds the stable coordinates initially and the unstable coordinates also after \(n-d\) iterations. Thus the first \(d\) coordinates of the whole string occupy volume at most \(C_P'e^{-nH}\), uniformly in the string for \(n\ge d\). Those first coordinates are uniform Haar phases in the power basis, so this bounds its Haar mass. Summing over bad sets gives
\[
 Z_n(s)\le C_P'e^{-nH}(1+D_Pe^{-s b_0})^n .                           \tag{5}
\]
The carry bound is also valid with unit-circle conjugates, by using the initial bounded coordinates for those conjugates. [Carry strings and their Haar mass](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#the-first-order-term-at-the-endpoint)

Let \(\Delta=B_P^{-1}\ln(1+e^{-C_P})\) from (3). Choose \(s>1\) large enough that \(\ln(1+D_Pe^{-s b_0})<\Delta/2\). Jensen under the original tilt gives
\[
 (s-1)\sum_{i<n}\mathbb E_\chi V((A^i h)_1)
       \ge \ln Z_n(1)-\ln Z_n(s).
\]
Using (3), (5) and \(V\le e\) proves (4) with \(b(P)=\Delta/(2(s-1))\). The cosine correlation inequality makes a site's deficit decrease when more labelled sites are added. For the native unit, dilation identifies translates of any interval. The symmetric-window deficit therefore decreases to a limit which bounds every finite-window deficit from below. At distance at least \(m\) from both ends, the symmetric window of radius \(m\) supplies an upper bound. Its limit is consequently equal to the limiting Cesàro mean in (4). [Site monotonicity](how-flat-the-resolvent-count-is-at-interior-powers.md)

For the finite-prime transfer, truncate each bilateral geometric digit at magnitude \(C n\), with \(C\) a sufficiently large absolute constant. At zero and at target \(x^i\) the total discarded probability is \(O(n\alpha^{Cn})=o(3^{-n/2})\). For fixed \(P\) with \(H<\ln2\), every nonzero native truncated sum minus its target has absolute norm at most \((Cn^2+1)^d e^{(n-1)H}<p\) for all large reducing primes at \(n=\lceil\log_2p\rceil\). Therefore the truncated probabilities at zero and at each corresponding target agree exactly in the two groups. Both complete denominators are at least \(3^{-n/2}\) from the all-zero tape, and both complete numerators are at most their denominators by Fourier positivity. The ratio errors tend to zero uniformly in the site.

The lower constant in (4) depends on the fixed unit. In the other direction there is an exponential small-measure upper bound for every irreducible unit, including those with neutral conjugates. Indeed \(V\ge t_0 e\) with \(t_0=(\ln3)/2\). The archived heat-pressure estimate gives, for \(0<H\le\ln2\),
\[
 0\le H-g(P)\le C H\exp[-A(H)t_0/H],\qquad
 A(H)=\max_{r\ge1,\ r\in\mathbb Z}8rH e^{-2rH}\longrightarrow 4/\mathrm e .
                                                                    \tag{6}
\]
The inequality uses \(g(P)\le H\) from the native support bound. For small \(H\) set \(t=t_0-H/A(H)>0\). Under the original tilt Jensen bounds \((t_0-t)\sum\mathbb E_\chi e\) by the logarithm of the ratio of the heat integral at \(t\) to \(Z_n(1)\), since \(V-(t_0-t)e\ge t e\). The heat estimate and \(g(P)\le H\) bound the limiting mean deficit by \(C\exp[-A(H)t_0/H]\), with an absolute constant. This upper also holds at deep sites, by the same symmetric-window argument, and on their reducing primes for fixed \(H<\ln2\). [Heat-pressure estimate, (6)](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree)
