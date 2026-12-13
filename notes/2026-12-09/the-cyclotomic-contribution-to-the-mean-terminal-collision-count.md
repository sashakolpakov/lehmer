# The cyclotomic contribution to the mean terminal collision count

Let \(c_j(z)\) denote the fair collision probability on \(1,z,\ldots,z^{j-1}\), and put \(r_j(z)=c_{j+1}(z)/c_j(z)\), with \(r_0=1/2\). Fix a primitive complex \(q\)-th root of unity \(\zeta_q\). For \(1/2<\tau<1\) define the integer
\[
       A_m(\tau)=\#\{q\ge1:r_m(\zeta_q)>\tau\}.                         \tag{1}
\]
At fixed width \(m\), this is exactly the limiting contribution of roots of unity to the mean over primes of the number of multipliers with terminal ratio exceeding \(\tau\). Thus subtracting (1) from that mean leaves the number of distinct qualifying nontorsion irreducible polynomials. Each qualifying order contributes one to the mean. Indeed a qualifying root satisfies a nonzero signed relation of degree at most \(m\), so \(\varphi(q)\le m\). All roots of \(\Phi_q\) have the same native ratio, and at primes \(p\equiv1\bmod q\) there are \(\varphi(q)\) of them. At fixed \(m\) the complete signed partitions transfer for all sufficiently large primes. The prime number theorem in progressions, or the orbit-counting formula, gives the assertion. This also gives an exact finite procedure for (1), using all \(q\le2m^2\) and comparing the two rational probabilities after reduction modulo \(\Phi_q\). If \(m^2=o(\ln X)\) and \(m\to\infty\), the dyadic prime mean of this component equals \(A_m(\tau)+o(1)\), uniformly in the threshold. Indeed \(p>4^{m^2}\) suffices for faithfulness and disjointness of all marked labels, and Siegel–Walfisz applies to all the moduli \(q\le2m^2\) with an error summable even after weighting by their totients. [Fixed-width Frobenius model and the discriminant bound](the-exact-prime-proportion-for-a-short-binary-collision-test.md#the-count-over-a-random-fixed-field)

There is a linear asymptotic for (1) at every continuity point of one finite measure, hence at all but at most countably many thresholds in \((1/2,1)\). The measure has a description in terms of short cyclotomic collision problems. Take independent nonnegative integer random variables \(V_\ell\) indexed by primes, with \(\Pr(V_\ell\ge j)=\ell^{-j}\). Put \(K_Y=\prod_{\ell\le Y}\ell^{V_\ell}\). Almost surely the following limit exists, uniformly on each compact subinterval of \(0<x<\infty\):
\[
             R(x)=\lim_{Y\to\infty}
                 r_{\lfloor K_Y/x\rfloor}(\zeta_{K_Y}).                \tag{2}
\]
For Borel sets \(B\subset(1/2,1]\) define \(\mu(B)=\int_0^\infty\Pr(R(x)\in B)\,dx\). Then \(\mu\) is finite and
\[
 \mu((\tau,1])\le\liminf_{m\to\infty}\frac{A_m(\tau)}m
 \le\limsup_{m\to\infty}\frac{A_m(\tau)}m\le\mu([\tau,1]).             \tag{3}
\]
Equivalently, the normalized sum \(m^{-1}\sum_q f(r_m(\zeta_q))\) converges to \(\int f\,d\mu\) for every continuous \(f\) on \([1/2,1]\) with \(f(1/2)=0\). Formula (3) leaves open whether there is any positive threshold atom.

## Removing a large prime from the conductor

Write \(q=k\ell\) with \(\ell\) prime, \(\ell\nmid k\), and take \(j/q\le C\). Use any primitive root, since all ratios are invariant under conjugation. At \(\zeta_k\zeta_\ell\), separate the \(j\) ternary difference digits by their exponent modulo \(\ell\). Each class gives a lane sum \(v_i\in\mathbb Z[\zeta_k]\), including its \(\zeta_k^i\) factor. A return means \(\sum_{i<\ell}\zeta_\ell^i v_i=0\). Since the minimal polynomial of \(\zeta_\ell\) over \(\mathbb Q(\zeta_k)\) is \(1+\cdots+T^{\ell-1}\), all \(v_i\) must have the same value. Let \(\nu_i(v)\) be the independent lane probabilities. Then
\[
      c_j(\zeta_{k\ell})=\prod_{i<\ell}\nu_i(0)(1+\epsilon_j),\qquad
      \epsilon_j=\sum_{v\ne0}\prod_{i<\ell}\frac{\nu_i(v)}{\nu_i(0)}.
\]

For an algebraic integer \(v\in\mathbb Z[\zeta_k]\), put
\(E_k(v)=k^{-1}\sum_{\sigma:\mathbb Q(\zeta_k)\hookrightarrow\mathbb C}|\sigma v|^2\), using all embeddings. The exponential tilt of the squared fair endpoint law gives, for any real linear functional \(X\) on the embeddings and lane columns \(w_t\),
\[
 \nu_i(v)/\nu_i(0)\le \exp\{-X(v)^2/(2\sum_t X(w_t)^2)\}.
\]
If the denominator is zero and the numerator is nonzero, the left side vanishes. For \(v\ne0\) use \(X(w)=\operatorname{Re}\sum_\sigma\overline{\sigma v}\,\sigma w\). The columns run through part of at most \(C_1=\lceil C\rceil+3\) periods of length \(k\), for both \(j\) and \(j+1\). Parseval for the \(k\) discrete Fourier characters bounds the sum of squares on a whole period by \(k\sum_\sigma|\sigma v|^2\). Thus every lane ratio is at most \(\exp[-E_k(v)/(2C_1)]\). [Fair-bridge exponential tilt, inequality (3)](what-near-invariance-of-one-binary-collision-forces-on-the-native-discriminant.md#exponential-tilts-at-both-ends)

Each \(v\) has a representative \(v=\sum_{0\le i<k}a_i\zeta_k^i\), \(a_i\in\mathbb Z\), with
\[
                      \sum_i a_i^2\le 2^{\omega(k)}E_k(v).             \tag{4}
\]
To see this, identify the cyclic group of order \(k\) with the product of its primary cyclic groups. On a cyclic group of prime-power order \(p^h\), form the \(p\)-element fibers modulo \(p^{h-1}\). Subtract from every entry of each fiber the entry at a uniformly chosen position in that fiber. The output is integral, and its mean squared Euclidean norm is twice that of the orthogonal projection which subtracts the mean on each fiber. The removed constant vectors evaluate to zero at every primitive character. Take the tensor product of these random linear maps, choosing the maps independently across prime powers. For any integral representative of \(v\), its new representative has mean square norm \(2^{\omega(k)}\) times the squared norm of the tensor of the orthogonal projections. This follows by taking the expectation of the product map's adjoint times the map. The tensor projects onto exactly the primitive Fourier frequencies; normalized Parseval gives \(E_k(v)\) for its squared norm. Some choice proves (4), also for \(k=1\) by the identity map.

Choose one such representative for each \(v\). They are distinct, so
\[
  0\le\epsilon_j\le
  \left(\sum_{a\in\mathbb Z}
       \exp\left[-\frac{\ell\,a^2}{2C_1\,2^{\omega(k)}}\right]\right)^k-1.
\]
Only the lane at position \(j\bmod\ell\) changes length when the terminal bit is added. Its prior length is \(\lfloor j/\ell\rfloor\), and its powers use a conjugate of \(\zeta_k\). The all-zero contribution therefore has terminal ratio \(r_{\lfloor j/\ell\rfloor}(\zeta_k)\). Taking the quotient of the two exact formulas for \(c_j\) gives, whenever \(2^{\omega(k)}\ln(2k)\le\sqrt\ell\),
\[
 \left|r_j(\zeta_{k\ell})-
           r_{\lfloor j/\ell\rfloor}(\zeta_k)\right|
                  \ll_C e^{-c_C\sqrt\ell}.                            \tag{5}
\]
Indeed the Gaussian sum minus one on a single coordinate is at most \(O(\exp[-\ell/(2C_1\,2^{\omega(k)})])\) once its exponent is large, and the condition absorbs the factor \(k\). Increasing the implicit constant handles bounded \(\ell\).

## Averaging over orders

For a positive integer \(q\) write \(q_Y=\prod_{p\le Y}p^{v_p(q)}\). Take \(q\) uniformly among the integers in \([am,bm]\), where \(0<a<b\) are fixed. With probability tending to one as \(Y\to\infty\), uniformly for large \(m\), every prime \(\ell>Y\) dividing \(q\) occurs once and has
\[
               2^{\omega(q_{\ell-})}\ln(2q_{\ell-})\le\sqrt\ell,
       \qquad q_{\ell-}=\prod_{p<\ell}p^{v_p(q)}.                       \tag{6}
\]
Indeed the total probability cost of repeated prime factors is \(O_{a,b}(\sum_{\ell>Y}\ell^{-2})\), by comparison with uniform integers up to \(bm\). Given \(\ell\mid q\) in this latter upper-bound count, write \(q=\ell h\), so \(h\) is uniform through \(\lfloor bm/\ell\rfloor\). For \(k=\prod_{p<\ell}p^{v_p(h)}\), expanding into squarefree divisors gives \(\mathbb E4^{\omega(k)}\le\prod_{p<\ell}(1+3/p)\ll\ln^3(2\ell)\). Also \(\mathbb E\ln^2(2k)\ll\ln^2(2\ell)\). For distinct prime powers the mixed expectations in this last calculation are bounded by the reciprocal of their product when the primes are distinct; at equal primes \(p\) the sum of the contributions is \(O((\ln p)^2/p)\), using \(\sum_{i,j\ge1}p^{-\max(i,j)}\ll1/p\). Cauchy–Schwarz and Markov give an exceptional fraction
\[
          \ll_{a,b}\sum_{\ell>Y}
            \left(\ell^{-2}+\frac{\ln^3(2\ell)}{\ell^{3/2}}\right)=o_Y(1).
\]
The same proof applies to the independent valuations \(V_p\), and the sum over all \(\ell\) is finite. Almost surely there are only finitely many exceptions in (6) in that model.

Set \(x=q/m\). Strip the primes exceeding \(Y\) in descending order, using (5) with \(j=\lfloor k\ell/x\rfloor\) at a step with remaining conductor \(k\ell\). The floor identity \(\lfloor\lfloor k\ell/x\rfloor/\ell\rfloor=\lfloor k/x\rfloor\) keeps the same \(x\) at every step. Off the exceptional set (6), the accumulated error is at most \(O_a(\sum_{\ell>Y}e^{-c_a\sqrt\ell})\). The same telescoping in the valuation model proves (2) almost surely, uniformly for \(x\in[a,b]\). Countably many such intervals exhaust the positive half-line.

For fixed \(Y\), the finite valuations of a uniform \(q\in[am,bm]\) have the limiting independent laws of the \(V_p\), jointly with \(q/m\) tending to an independent uniform real on \([a,b]\). For instance, truncate the valuations at a large fixed value and count residues in fixed arithmetic progressions; the geometric tails then remove the truncation. For fixed \(q_Y\), the discontinuities of the floor in \(r_{\lfloor q_Y/x\rfloor}(\zeta_{q_Y})\) have zero Lebesgue measure. Taking \(m\to\infty\) at fixed \(Y\), then \(Y\to\infty\) using (5)–(6), proves the weak convergence of the sampled terminal ratio on every such order interval to the law of \(R(x)\) there.

The orders below \(am\) contribute at most \(am\) to a test bounded by one. Above \(bm\), a nontrivial ratio requires \(\varphi(q)\le m\). There are \(O(m/b)\) such integers when \(b\ge1\), by the bounded mean square of \(q/\varphi(q)\) on dyadic intervals and a geometric sum. The same bound for the limiting measure of \(R(x)>1/2\) on \(x>b\) follows first on any finite \(x\)-interval from the open-set bound for weak convergence and then by monotone convergence. Removing the two ends proves (3) and the continuous-test assertion. [Elementary inverse-totient tail](counting-almost-unchanged-binary-collisions-without-an-order-cutoff.md#one-fixed-prime-density-target)

There are also explicit bounds without any exceptional thresholds. As \(\tau=1-\eta\uparrow1\), uniformly for \(m\eta\to\infty\) one has \(A_m(1-\eta)\asymp \eta m\). For the lower bound, take all \(q\le m/\lceil1/(2\eta)\rceil\) and use \(r_m\ge1-[2(1+\lfloor m/q\rfloor)]^{-1}\). For the upper bound apply the two-ended degree bound to \(\Phi_q\): at any qualifying mark \(\varphi(q)\le 8m r_m(1-r_m)\le8m\eta\). Its proof works for all unit roots, including roots of unity. The inverse-totient estimate above gives \(O(m\eta)\) orders. In particular, at continuity thresholds sufficiently close to one, the linear coefficient in (3) has order \(1-\tau\). [Repeated terminal bits](counting-almost-unchanged-binary-collisions-without-an-order-cutoff.md#which-multipliers-contribute-under-a-gap) · [Two-ended degree bound](a-single-terminal-collision-ratio-at-each-prime.md)

## The exact coefficient as the terminal ratio tends to one

The near-one coefficient can be calculated even when the threshold in (3) has positive mass. With \(A_m\) as in (1),
\[
 \lim_{\eta\downarrow0}\liminf_{m\to\infty}\frac{A_m(1-\eta)}{\eta m}
 =
 \lim_{\eta\downarrow0}\limsup_{m\to\infty}\frac{A_m(1-\eta)}{\eta m}
 =2\prod_p\left(1+\frac1{p(p-1)}\right)
 =\frac{2\zeta(2)\zeta(3)}{\zeta(6)}=3.88719\ldots .                 \tag{7}
\]
The prime mean shares this coefficient with the order of limits stated after (1). The argument below first takes the wide-word limit at fixed \(\eta\).

For a conductor \(q\) write \(\theta_q=\varphi(q)/q\). A pointwise lower bound for the loss of one additional bit, uniform in \(q\), is
\[
 \frac{\theta_q}{2t}-O(t^{-2})\le
 -\ln r_{\lfloor qt\rfloor}(\zeta_q)\le O(1/t)\qquad(t\ge2).           \tag{8}
\]
The upper bound is the repeated-bit inequality. For the lower put \(j=\lfloor qt\rfloor\) and \(b=\lfloor j/q\rfloor=\lfloor t\rfloor\). At every individual site the probability of agreement between the two bits, conditional on the whole collision, is at most \(1/(2-1/b)\). Indeed after deleting that site there remain at least \(b-1\) identical columns, so restoring it has collision ratio at least \(1-1/(2b)\). The agreement probability is half the reciprocal of that ratio.

On the signed equality bridge, conditional on the entire difference tape, the centered common endpoint uses independent fair signs of size one half at the agreement sites. Thus the variance of a real linear functional \(X\) under the squared-endpoint law is at most \(\sum_{i<j}X(\zeta_q^i)^2/[4(2-1/b)]\). Use \(X(v)=\operatorname{Re}\operatorname{Tr}(v\zeta_q^{-j})/\varphi(q)\), which takes value one at the new site. Parseval on a full period gives \(\sum_{i<j}X(\zeta_q^i)^2\le q\lceil j/q\rceil/\varphi(q)\). The translation commutator inequality at this site bounds \((2r_j-1)^{-2}-1\) below by \(1/(4\operatorname{Var} X)\), interpreted by continuity if necessary. Consequently \(2r_j-1\le(1+(2-1/b)\theta_q/\lceil j/q\rceil)^{-1/2}\). Taylor expansion, using \(0<\theta_q\le1\), proves (8). [Commutator estimate at a terminal site](reading-all-short-fair-collision-profiles-from-two-punctured-eigenvalues.md#a-shorter-probe-with-deterministic-norm-control)

For integers \(l\ge1\) put \(h_q(l)=-q^{-1}\ln c_{lq}(\zeta_q)\). At \(\ell\nmid k\) prime the complete-period lanes give
\[
             (1-1/\ell)h_k(l)\le h_{k\ell}(l)\le h_k(l).
\]
For the upper bound let all lane sums vanish. For the lower sum over the last lane value and bound each remaining lane probability by its central probability \(c_{lk}(\zeta_k)\), using Cauchy–Schwarz for a difference of two fair words. If \(\ell\mid k\), then \([\mathbb Q(\zeta_{\ell k}):\mathbb Q(\zeta_k)]=\ell\). Here independent lanes give \(h_{\ell k}(l)=h_k(l)\) exactly. Always \(0\le h_q(l)\le-\ln(4^{-l}\binom{2l}{l})\ll\ln(2l)\) by requiring equality separately at every position in the period. In the valuation model, for all \(Z\ge Y\),
\[
 \mathbb E\,|h_{K_Z}(l)-h_{K_Y}(l)|
   \ll \ln(2l)\,\mathbb E
          \sum_{\substack{p>Y\\V_p\ge1}}\frac1p
   \ll \frac{\ln(2l)}Y .                                               \tag{9}
\]

We record the needed finite-period approximation including its normalization. Let \(s\le T^{1/4}\), \(l\asymp T\) and \(\mathcal K_s\subset\mathbb Z^s\) be the kernel of evaluation on one \(\zeta_s\)-period. Uniformly in this range,
\[
       h_s(l)=\frac{\theta_s}{2}\ln(\pi l)
                     +\frac{\ln\det\mathcal K_s}{s}+o(1),              \tag{10}
\]
where the covolume is in the kernel's real span and equals one for the zero lattice. The collision probability is the sum over \(\mathcal K_s\) of the product of one-dimensional masses \(4^{-l}\binom{2l}{l+z_i}\). Their central mass is \((\pi l)^{-1/2}e^{O(1/l)}\); successive ratios bound the mass at \(z_i\) by this central mass times \(e^{-z_i^2/(l+1/2)}\). For \(|z_i|\le l^{5/8}\), Stirling's formula gives the lower bound \((\pi l)^{-1/2}\exp[-z_i^2/l-O(l^{-1/2})]\). Under the lattice Gaussian with weights \(e^{-\|z\|^2/l}\), this coordinate cutoff simultaneously retains \(1-o(1)\) of the mass: completing the square bounds each coordinate tail by \(2e^{-l^{1/4}}\), as the shifted lattice Gaussian mass in its span is at most the central mass by Poisson summation.

The rank of \(\mathcal K_s\) is \(s-\varphi(s)\). It has an integral basis of vectors of norm at most \(\sqrt{s}\): in the primary tensor model, each prime-order factor has the all-ones vector and all but one standard coordinate as a unimodular basis. Expand up to the first all-ones choice, keeping standard coordinates in later factors. These choices form a basis for the kernel and have norm at most the square root of the corresponding prime. Prime-power indices give independent copies in the residue fibers. Thus every nonzero dual vector in the kernel's span has length at least \(1/\sqrt{s}\). At scale \(v=l\) or \(l+1/2\) its dual theta sum with weight \(e^{-\pi^2v\|z\|^2}\) is \(1+o(1)\): the shell of radii between \(i/\sqrt{s}\) and \((i+1)/\sqrt{s}\) has at most \((2i+3)^s\) points by packing, and \(v/s\gg T^{3/4}\). Poisson summation now gives the primal Gaussian mass \((\pi v)^{(s-\varphi(s))/2}(1+o(1))/\det\mathcal K_s\). The two binomial comparisons give (10). [Integral kernel basis and binomial comparison](the-sharp-entropy-profile-for-linear-orders-in-prime-binary-walks.md#the-relation-lattice-of-complete-periods)

Let \(0<a<b<\infty\) be fixed. Integrating \(-\ln r_{\lfloor qt\rfloor}\) over \(aT\le t\le bT\) telescopes to
\(h_q(\lfloor bT\rfloor)-h_q(\lfloor aT\rfloor)+O_{a,b}(1/T)\). The two possible incomplete periods at the integration endpoints cost \(O_{a,b}(1/T)\) by (8). That bound also makes the whole integral \(O_{a,b}(1)\) at every conductor. Set \(Y=(\ln(2T))^2\). Equation (9) compares this integral in expectation at every \(K_Z,\ Z\ge Y\), to the one at \(s=K_Y\), with error \(o(1)\). Further \(\mathbb E\ln K_Y=\sum_{p\le Y}\ln p/(p-1)\ll\ln(2Y)\), so \(s\le T^{1/4}\) with probability tending to one. On those conductors (10) cancels the covolume and gives the integral \(\frac12\theta_s\ln(b/a)+o(1)\). The integrated bound \(O_{a,b}(1)\) treats the exceptional conductors. Also \(\mathbb E|\theta_{K_Z}-\theta_s|\le\sum_{p>Y}p^{-2}=o(1)\).

It follows from the one-sided estimate (8) and this matching integral that
\[
 \mathbb E\int_{aT}^{bT}
   \left|-\ln r_{\lfloor K_Zt\rfloor}(\zeta_{K_Z})
               -\frac{\theta_{K_Z}}{2t}\right|dt=o_{a,b}(1)
 \qquad(T\to\infty),                                                  \tag{11}
\]
uniformly in \(Z\ge Y\): the integral of the negative part costs \(O_{a,b}(1/T)\). Send \(Z\to\infty\) using (2) and \(\theta_{K_Z}\to U=\prod_{p:V_p\ge1}(1-1/p)>0\) almost surely. Positivity of the product follows from \(\sum_p\mathbb E[\mathbf1_{V_p\ge1}/p]<\infty\). The upper bound in (8) permits replacement of \(-\ln R\) by \(1-R\) in (11) at integral cost \(O_{a,b}(1/T)\). Changing variables \(t=T/w\), with \(\eta=1/T\), now gives
\[
              \frac{1-R(\eta w)}{\eta}\ \longrightarrow\ \frac{wU}{2}
          \quad\text{in }L^1(dw\,d\Pr)\text{ on every compact }
                      w\text{-interval in }(0,\infty).
\]
For each \(U>0\) the equation \(wU/2=1\) has zero Lebesgue measure in \(w\). The probabilities of both strict and weak threshold tests therefore have integrals on these intervals converging to the integral for \(wU/2<1\). For the far tail, if \(R(\eta w)\ge1-\eta\), the approximants in (2) have ratio \(>1-2\eta\) eventually. The degree bound then gives \(\varphi(K_Z)\le16\eta\lfloor K_Z/(\eta w)\rfloor\), hence \(U\le16/w\). Since \(\mathbb E[U^{-2}]=\prod_p(1+[(1-1/p)^{-2}-1]/p)<\infty\), this contributes \(O(1/b)\) beyond \(w=b\), uniformly as \(\eta\downarrow0\). The interval \(0<w<a\) costs at most \(a\). Consequently both \(\mu((1-\eta,1])/\eta\) and \(\mu([1-\eta,1])/\eta\) tend to \(\int_0^\infty\Pr(wU/2<1)\,dw=2\mathbb E[1/U]\). Independence of the prime valuations gives the Euler product in (7). Applying (3) proves the claimed order of limits.


## An explicit shrinking threshold at the original prime width

There is a simultaneous version of (7). Suppose
\[
        \eta\downarrow0,\qquad m\eta\to\infty,\qquad
                      m^3\eta^4\ln^2(2m)\longrightarrow0 .
\]
This includes \(\eta=m^{-a}\) for any fixed \(3/4<a<1\). Then
\[
       A_m(1-\eta)\sim
             \frac{2\zeta(2)\zeta(3)}{\zeta(6)}\,m\eta .                \tag{12}
\]
Moreover take the original width \(m=\lceil\log_2p\rceil\). On the primes \(2^{m-1}<p<2^m\), the mean number of field multipliers of order at most \(m/\ln^2m\) satisfying \(c_{m+1}>(1-\eta)c_m\) has the same asymptotic. No prefix mass condition is needed for this order range. At higher orders additional field multipliers may pass the test.

Here a pointwise Fourier estimate suffices. For \(q\ge1\) and \(b=\lfloor m/q\rfloor\), uniformly when \(b\to\infty\) and \(q^3\ln^2(2m)=o(b)\),
\[
               1-r_m(\zeta_q)=(1+o(1))\frac{\varphi(q)}{2m}.            \tag{13}
\]
In the dual torus of \(\mathbb Z[\zeta_q]\), record the \(q\) phases \(\theta_i\in[-1/2,1/2)\) at the individual powers in a whole period. The image torus is described by \(v\cdot\theta\in\mathbb Z\) for all \(v\) in the relation lattice \(\mathcal K_q\). Under its Haar probability the weight
\[
            W(\theta)=\prod_{i<q}\cos^{2b_i}(\pi\theta_i),\qquad
                         b\le b_i\le b+1 ,
\]
has integral \(c_m\). The loss \(1-r_m\) is the expectation of \(\sin^2(\pi\theta_{m\bmod q})\) under the normalized weight. At every coordinate outside the central cube of radius \(r=(100q\ln(2m)/b)^{1/2}\), the weight is at most \(e^{-b r^2}\), using \(\cos^2(\pi u)\le e^{-u^2}\) for \(|u|\le1/2\). Independently matching the counts at each site of a period gives \(c_m\ge(2m+1)^{-q}\), for example by Cauchy–Schwarz on each binomial. Thus the contribution outside the cube to either normalized integral is \(o(m^{-2})\).

In the cube \(qr=o(1)\). The integral basis used in (10) has at most \(q\) coefficients of magnitude one per vector and all other entries zero. Every congruence for these vectors is therefore a real equality. The phases in the cube form its intersection with the real subspace \(\mathcal K_q^\perp\), with Haar measure proportional to Euclidean volume there. The expansion of \(\ln\cos^2(\pi u)\) at zero shows uniformly on the cube that
\[
 W(\theta)=(1+o(1))\exp[-\pi^2b\|\theta\|^2].
\]
The error in the logarithm is \(O(qr^2+qb r^4)=o(1)\) by the stated hypothesis. In the centered Gaussian on this subspace, the variance at each coordinate is \(\varphi(q)/(2\pi^2 bq)\). Indeed the diagonal of the orthogonal projection is constant by cyclic symmetry, and its trace is \(\varphi(q)\). The Gaussian probability outside the cube is \(O(qe^{-cbr^2})=o(1)\); here one can use \(c=\pi^2/2\) from the one-dimensional Gaussian bound. By Cauchy–Schwarz and the Gaussian fourth moment, removing that tail changes the second moment of the terminal coordinate by a relative \(o(1)\). On the cube \(\sin^2(\pi u)=(1+O(r^2))\pi^2u^2\). All integrands being compared are nonnegative, so the uniform relative error in \(W\) gives a relative \(o(1)\) for the loss as well. This proves (13), since \(bq=m(1+O(1/b))\).

For any fixed \(B>0\), (13) applies uniformly through \(q\le Bm\eta\). It places the qualifying orders there between the inverse-totient tests \(\varphi(q)<2(1\mp o(1))m\eta\). The total number of qualifying orders beyond \(Bm\eta\), or orders passing either of these comparison tests there, is \(O(m\eta/B)\) for large \(B\); use \(\varphi(q)\le8m\eta\) and the mean-square argument after (6). The classical asymptotic \(\#\{q:\varphi(q)\le y\}\sim y\zeta(2)\zeta(3)/\zeta(6)\), followed by \(B\to\infty\), proves (12). [Bateman, *The distribution of values of the Euler function*](https://matwbn.icm.edu.pl/ksiazki/aa/aa21/aa2115.pdf)

At the original prime width every \(q\le m/\ln^2m\) has its exact native partition at every field mark of that order. A nonzero signed value through degree \(m\) in \(\mathbb Z[\zeta_q]\) has absolute norm at most \((m+1)^{\varphi(q)}<p\). Conversely all native qualifying orders are in this range for large \(m\), since \(q\le2\varphi(q)^2\le 128(m\eta)^2=o(m/\ln^2m)\). Hence the actual restricted count is precisely \(\sum_{q:\,r_m(\zeta_q)>1-\eta}\varphi(q)\mathbf1_{q\mid p-1}\). Applying Siegel–Walfisz on \((2^{m-1},2^m)\) to these moduli gives \(A_m(1-\eta)+o(1)\). The summation error remains \(o(1)\) after multiplying by the totients because the sum of these weights is \(O(m^2)\). This proves the original-prime assertion. On an arbitrary dyad \((X,2X)\) the same argument at the two possible widths gives the corresponding prime-count-weighted mean of \(A_m(1-\eta(m))\) with absolute error \(o(1)\), by differencing the endpoint prime counts before dividing by the total number of primes in the dyad.


## All orders at the original width with the prefix collision cutoff

Let \(n=\lceil\log_2p\rceil\) and let \(J_n(p,\eta)\) count **all** \(y\in\mathbb F_p^\times\) satisfying \(c_n(y)\ge p^{-1/3}\) and \(c_{n+1}(y)>(1-\eta)c_n(y)\). There exist absolute \(c,C>0\) such that, uniformly for
\[
       0<\eta\le c g_n,\qquad g_n=(\ln\ln n/\ln n)^3,
\]
the characteristic-zero comparison has the following accuracy on the bit-length dyad:
\[
 \mathbb E_p\left|J_n(p,\eta)-
    \sum_{\substack{q\mid p-1\\r_n(\zeta_q)>1-\eta}}\varphi(q)\right|
            \ll (1+n)^C 2^{-n/3}/g_n .                                \tag{14}
\]
In particular \(\mathbb E_p J_n(p,\eta)=A_n(1-\eta)+O_A(n^{-A})\) for every fixed \(A>0\). This result keeps the original prefix measurement and removes the order cutoff from the prime count. If in addition \(n\eta\to\infty\) and \(n^3\eta^4\ln^2(2n)\to0\), then the whole-field prime mean satisfies
\[
       \mathbb E_p J_n(p,\eta)
           =\left(\frac{2\zeta(2)\zeta(3)}{\zeta(6)}+o(1)\right)n\eta. \tag{15}
\]
For example \(\eta=n^{-4/5}\) gives \((3.88719287\ldots+o(1))n^{1/5}\).

To prove (14), every nontorsion unit factor \(P\) of a signed word through degree \(n\) satisfies \(1-r_n(P)\ge a g_n\) for a fixed \(a>0\) and large \(n\). This follows from Dobrowolski's bound at all degrees at most \(n\) and the one-step bound \(2r_n(P)-1\le M(P)^{-1}\). A cyclotomic factor of a signed word detected at \(y\) can only be \(\Phi_q\) for \(q=\operatorname{ord}_p y\), since its index is at most \(2n^2<p\). If \(\varphi(q)>8a n g_n\), its native ratio either equals \(1/2\) or satisfies \(1-r_n(\zeta_q)\ge\varphi(q)/(8n)>a g_n\) by the two-ended degree estimate.

Take \(c<a/2\). For a counted mark with totient exceeding \(8a n g_n\), a first fair difference word of width \(n+1\) hits the mark with opposite terminal bits with probability \((r_n(y)-1/2)c_n(y)\). From that nonzero word select any marked factor \(P\) after trimming the initial powers. Its native ratio is at most \(1-ag_n\). For a second independent word, the probability of hitting \(y\) without vanishing at \(P\) is
\[
      c_{n+1}(y)-c_{n+1}(P)
         \ge (a g_n-\eta)c_n(y) ,
\]
because \(c_n(P)\le c_n(y)\). By charging these two-word events to nonzero norms, the sum of their probabilities over all dyadic prime-root pairs is \(O(\ln(2n))\). Each counted mark in this range contributes at least a constant times \(g_n p^{-2/3}\). Dividing by the number of dyadic primes gives the error in (14). [Two-word norm charge, including distinct evaluation ideals](the-exponential-rate-of-the-largest-binary-collision-in-a-prime-cycle.md#two-independent-binary-differences) · [Degree bound at one step](a-single-terminal-collision-ratio-at-each-prime.md)

At all remaining orders \(d=\varphi(q)\le8a n g_n\). A nonzero signed evaluation through width \(n+1\) at \(\zeta_q\) has absolute norm at most \((n+1)^d<p\), since \(g_n\ln n\to0\). Every reduction therefore has its exact native ratio. Also \(q\le2d^2\) and \(q/d\le1+\log_2q\) give \(q\ll n g_n\ln n=o(n)\). The repeated-power support bound \((2+n/q)^q\) gives \(c_n\ge e^{-o(n)}>p^{-1/3}\) uniformly. All native orders meeting the ratio test lie in this range by the degree estimate. This proves (14). Siegel–Walfisz at each modulus \(q\le2n^2\), with an arbitrarily large fixed error exponent, gives the stated absolute prime-mean error after summing the polynomially many weights. Equation (12) now gives (15).

## The coefficient at every shrinking threshold

For every sequence \(\eta=\eta_n\downarrow0\) with \(Q=n\eta\to\infty\), the qualifying orders agree, up to \(o(Q)\) integers, with the inverse-totient test. More precisely,
\[
 \begin{split}
 \#\bigl(\{q:r_n(\zeta_q)>1-\eta\}\mathbin{\triangle}
                  \{q:\varphi(q)<2Q\}\bigr)&=o(Q),\\
 A_n(1-\eta)&=\left(\frac{2\zeta(2)\zeta(3)}{\zeta(6)}+o(1)\right)Q .
 \end{split}                                                          \tag{16}
\]
Here \(\triangle\) denotes symmetric difference. These limits hold at each width, with no condition on the relative rates at which \(Q\) and \(1/\eta\) grow. In the range \(\eta\le c g_n\), (14) therefore gives the same asymptotic for the full prime mean with the original prefix cutoff. This includes \(\eta=cg_n\) for the absolute constant in (14).

The pointwise input uses any fixed divisor \(s\) of the order, including \(s=1\). Uniformly over its multiples \(q\) and all \(n\) with \(b=\lfloor n/q\rfloor\to\infty\),
\[
              1-r_n(\zeta_q)
                 \le \frac{\varphi(s)/s+o_s(1)}{2b}.                  \tag{17}
\]
The error may depend on \(s\). We first prove a local estimate in \(\mathbb Z[\zeta_s]\). Choose integral basis coordinates, write \(d=\varphi(s)\), and let \(a_i\in\mathbb Z^d\), \(0\le i<s\), be the coordinates of a complete period of powers. They generate \(\mathbb Z^d\). Let \(Z\) be the sum of \(b_i\) independent fair binary differences in direction \(a_i\), where \(b_i\in\{b,b+1\}\), and write \(\nu(z)=\Pr(Z=z)\). For any one of the columns \(w\), and any fixed \(C\), uniformly for \(\|z\|\le C\sqrt{b\ln b}\) one has
\[
       \frac{\nu(z+w)+\nu(z-w)}{2}
         \ \ge\ \left(1-\frac{\varphi(s)/s+o_{s,C}(1)}b\right)\nu(z).
\]

Here are the details of the local estimate. Set \(A=\sum_i a_i a_i^{\mathsf T}\), a fixed positive definite matrix. The log moment generating function is
\[
    K(t)=\sum_i b_i\ln[(1+\cosh(t\cdot a_i))/2],
    \qquad \nabla^2 K(0)=b A/2+O_s(1).
\]
For each of the indicated \(z\) choose \(t\) with \(\nabla K(t)=z\). Indeed \(\nabla^2K(t)\ge c_s b\,I\) throughout a fixed ball about zero, so the minimum of \(K(t)-t\cdot z\) is interior there and \(\|t\|\le\|z\|/(c_s b)\). In particular \(t=o(1)\) uniformly. Under this exponential tilt let \(\psi(u)=\mathbb E_t\exp(iu\cdot(Z-z))\), on an angle cube of side \(2\pi\) centered at zero. Off a fixed neighborhood of zero, \(|\psi|\le e^{-c_s b}\). A single tilted digit has modulus one only if its phase is an integer multiple of \(2\pi\), and the columns generate the full integer lattice. Compactness gives the estimate uniformly for these tilts. In a fixed sufficiently small neighborhood the centered logarithm has real part at most \(-c_s b\|u\|^2\), and its imaginary part is \(O_s(b\|u\|^3)\) by Taylor expansion and centering. Thus
\[
    |\operatorname{Im}\psi(u)|\le C_s b\|u\|^3e^{-c_s b\|u\|^2},
    \qquad
    \psi(v/\sqrt b)\longrightarrow e^{-v^{\mathsf T}Av/4}.
\]
The convergence is uniform for bounded \(v\) and in all the above choices, since \(\nabla^2K(t)/b=A/2+o(1)\). Put \(J=\int\operatorname{Re}\psi(u)\,du\), taking all integrals over the angle cube. Gaussian domination and the change of variable \(u=v/\sqrt b\) give \(J\asymp_s b^{-d/2}\) and
\[
 \frac{\int(1-\cos(u\cdot w))\operatorname{Re}\psi(u)\,du}{J}
       =\frac{w^{\mathsf T}A^{-1}w+o_{s,C}(1)}b,\qquad
 \left|\frac{\int\sin(u\cdot w)\operatorname{Im}\psi(u)\,du}{J}\right|
       \ll_s b^{-1}.
\]
The second bound follows by integrating \(O_s(b\|u\|^4e^{-c_s b\|u\|^2})\). All the quantities \(a_i^{\mathsf T}A^{-1}a_i\) are equal, since multiplication by \(\zeta_s\) cyclically permutes the columns. Their sum is \(\operatorname{tr}(A^{-1}A)=d\). Fourier inversion of the tilted law shows that the average of \(\nu(z+w)/\nu(z)\) and \(\nu(z-w)/\nu(z)\) is \(\cosh(t\cdot w)\int\cos(u\cdot w)\operatorname{Re}\psi/J\) plus a signed term bounded by \(|\sinh(t\cdot w)|O_s(1/b)\). The denominator is positive for large \(b\) by the bound on \(J\). Since \(\cosh(t\cdot w)\ge1\) and \(\sinh(t\cdot w)=o(1)\), this proves the local estimate.

To prove (17), put \(h=q/s\) and choose the actual sites \(0\le i<n\) congruent to \(n\bmod h\). After removal of their common nonzero scalar they form a word at the primitive order-\(s\) root \(\zeta_q^h\). Every column occurs \(b\) or \(b+1\) times, and the terminal site corresponds to one of these directions \(w\). Let \(\omega(v)\) be the law of the sum of the independent differences in the complementary sites, using the same scaling as for the chosen sites. By Cauchy–Schwarz applied to the two identical endpoint laws, \(\omega(v)\le\omega(0)\) for every \(v\). The original collision has probability \(c_n=\sum_z\nu(z)\omega(-z)\ge\nu(0)\omega(0)\). Consequently the conditional probability that the chosen lane has \(\|Z\|>C_s\sqrt{b\ln b}\) is at most \(\Pr(\|Z\|>C_s\sqrt{b\ln b})/\nu(0)=o_s(1/b)\). For the last assertion, \(\nu(0)\ge (b+2)^{-s}\) by matching the two per-column counts separately, and the bounded independent binomial digits give an arbitrarily large inverse power of \(b\) in the numerator by increasing \(C_s\). Adding the terminal digit replaces \(\nu(z)\) by \(\nu(z)/2+[\nu(z+w)+\nu(z-w)]/4\). Sum the local estimate against \(\omega(-z)\) on the central region and use nonnegativity on the complement. This gives (17), with an error independent of \(q\).

Fix \(0<a<B<\infty\) and restrict now to \(aQ\le q\le BQ\). For a fixed \(L\ge2\) choose
\[
                 s=\prod_{\ell\le L,\ \ell\mid q}\ell
\]
over primes. This lies in a finite set depending only on \(L\). With \(\theta_j=\varphi(j)/j\), we have \(0\le\theta_s-\theta_q\le\sum_{\ell>L,\ \ell\mid q}1/\ell\), whose sum over the compact range of \(q\) is at most \(BQ\sum_{\ell>L}\ell^{-2}\). By (8), replacing the logarithmic loss by \(1-r_n\) costs \(O_{a,B}(\eta^2)\) at each order. The lower estimate there gives \(1-r_n\ge\varphi(q)/(2n)-O_{a,B}(\eta^2)\). The upper estimate (17) gives \(1-r_n\le q\,\theta_s/(2n)+o_{a,B,L}(\eta)\), because \(b\asymp_{a,B}1/\eta\). Taking \(n\to\infty\) before \(L\to\infty\) proves the fixed-width comparison
\[
 \frac1Q\sum_{aQ\le q\le BQ}
        \left|\frac{1-r_n(\zeta_q)}{\eta}
                      -\frac{\varphi(q)}{2Q}\right|\longrightarrow0 .
\]
For fixed \(0<\delta<1\), Bateman's inverse-totient asymptotic bounds the number of \(q\) with \(|\varphi(q)/(2Q)-1|\le\delta\) by \(O(\delta Q)+o(Q)\). Away from this ring the number of threshold disagreements on the compact range is \(o(Q)/\delta\). Below \(aQ\) there are at most \(aQ\) orders, and above \(BQ\) either test requires \(\varphi(q)\le8Q\); the inverse-totient tail after (6) bounds their number by \(O(Q/B)\). Sending \(\delta,a\downarrow0\) and \(B\to\infty\) proves the first line of (16). Applying the inverse-totient asymptotic once more proves the second. [Bateman, *The distribution of values of the Euler function*](https://matwbn.icm.edu.pl/ksiazki/aa/aa21/aa2115.pdf)

## The prime proportion at the square-root budget

The baseline proportion from the fixed-threshold criterion is reached unconditionally at the shrinking thresholds covered by (14). Throughout \(0<\eta\le c g_n\), \(Q=n\eta\to\infty\), one has with dyadic prime probability tending to one
\[
            J_n(p,\eta)=\sum_{\substack{q\mid p-1\\\varphi(q)\le Q}}
                              \varphi(q)=T_Q(p).                       \tag{18}
\]
Consequently \(\ln(1+J_n)/\ln Q\) tends in distribution to the Poisson subsum variable \(Z\), in particular
\[
         \Pr_p\{J_n(p,\eta)>\sqrt Q\}\longrightarrow
                       1-\tfrac12e^{-\gamma_{\rm E}}.                 \tag{19}
\]
At \(\eta=c_1g_n\) for sufficiently small fixed \(c_1>0\), the same limit holds with the original budget \(\sqrt n\), since \(\ln Q/\ln n\to1\) and the limit law is continuous. This attains the numerical target at every large bit length with a threshold depending on the bit length. The conjecture requires a fixed threshold.

Indeed at \(q\le Q/2\) the repeated terminal power bound gives \(r_n(\zeta_q)>1-\eta\), and \(\varphi(q)\le Q\). Conversely either of the two native order tests in (18) requires \(\varphi(q)\le8Q\), so \(q\le C Q\ln(2Q)\). The dyadic proportion of primes for which \(p-1\) has a divisor in \([Q/2,CQ\ln(2Q)]\) tends to zero by the shifted-divisor interval estimate for \(Q\to\infty\), \(Q=O(n)\). Outside that set the two sums over native orders coincide. The expectation bound in (14) transfers their equality to the measured count with probability tending to one. The exact limiting law and its continuous distribution at one half give (19). [Poisson subsum law and the divisor gap](counting-almost-unchanged-binary-collisions-without-an-order-cutoff.md#the-size-of-the-contribution-from-small-orders) · [The fixed-threshold criterion](counting-almost-unchanged-binary-collisions-without-an-order-cutoff.md#one-fixed-prime-density-target)

For every shrinking \(\eta\) with \(Q=n\eta\to\infty\), let \(J_n^{\le n}\) count only measured points in \(J_n\) at which \(\varphi(\operatorname{ord}_p y)\le n\). Then
\[
   \mathbb E_p\left|J_n^{\le n}(p,\eta)
       -\sum_{\substack{q\mid p-1\\\varphi(q)<2Q}}\varphi(q)\right|
                   =o(Q).                                               \tag{20}
\]
This also gives the unconditional lower mean \((C_0-o(1))Q\) for \(J_n\) throughout that range. Under the hypothesis of (14), the full count itself satisfies the mean absolute estimate (20).

Indeed for every \(q\) of totient at most \(n\), sum the single-word excess over all prime roots at both widths \(n,n+1\). The log norm is at most \(n\ln(n+2)\) for each nonzero native evaluation. There are at most \(2n^2\) orders, so outside \(O((1+n)^C2^{n/2})\) dyadic primes all these excesses are at most \(2^{-n/2}\) simultaneously. On the discarded primes even the full set of these roots has size \(O(n^3)\), at negligible cost in the mean. A measured point passing the prefix test has terminal ratio within \(O(2^{-n/6})=o(\eta)\) of the native ratio. Conversely at every order \(q\le BQ\) for fixed \(B\) the native prefix meets the cutoff with exponential room, since \((2+n/q)^q=e^{o(n)}\). Apply (16) at the upper and lower perturbed thresholds. The comparison between \(\varphi(q)<2(1+o(1))Q\) and \(\varphi(q)<2Q\) costs \(o(Q)\) orders by the inverse-totient asymptotic. Orders beyond \(BQ\) in either comparison cost \(O(Q/B)\) by the inverse-totient tail. Each order has dyadic mean multiplicity \(1+O_A(n^{-A})\) by Siegel–Walfisz. This proves (20) after sending \(B\) to infinity. Thus the possible excess beyond the computed leading term at thresholds above (14) is specifically the mean contribution from orders with totient greater than the word length.
