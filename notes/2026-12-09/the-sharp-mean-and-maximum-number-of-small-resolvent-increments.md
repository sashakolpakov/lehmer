# The sharp mean and maximum number of small resolvent increments

Let \(p\) range over primes of bit length \(n\), put \(f(t)=(1+2\sin^2\pi t)^{-1}\), and let \(u_n(x)\) be minus the logarithm of the ratio of the width-\(n\) and width-\((n-1)\) zero probabilities for the corresponding bilateral geometric digits on the powers of \(x\in\mathbb F_p^\times\). Take any \(\eta=\eta_n\downarrow0\) with \(Q=n\eta\to\infty\), and put \(A=\zeta(2)\zeta(3)/\zeta(6)\). Count
\[
 J_p=\#\{x:u_n(x)\le\eta,\quad \operatorname{ord}_p x\le(1-\sqrt\eta)\ln(p)/\eta\}.
\]
Then the uniform prime mean and the maximum in **each bit length** satisfy
\[
             \mathbb E_p J_p\sim 2A Q,\qquad
             \max_p J_p\sim 2A Q^2.                                    \tag{1}
\]
If \(\eta=o((\ln\ln n/\ln n)^3)\), both formulas hold for the **entire prime field** with the order cutoff removed. A sufficiently small absolute constant times that Dobrowolski scale also suffices. The formulas hold with either convention at equality in the increment test. For general \(\eta\), a remaining high-order exception requires a nontorsion factor or an order whose totient is at most \(C Q\).

More precisely, for the arithmetic statistic
\[
             B_p=\sum_{t\mid p-1,\ \varphi(t)\le2Q}\varphi(t)
\]
one has
\[
            \sup_p |J_p-B_p|=o(Q^2),\qquad
            \mathbb E_p|J_p-B_p|=o(Q).                                 \tag{2}
\]
The proof uses the actual last increment at each individual prime. The fixed-width terminal-ratio calculation for ordinary binary differences has the same inverse-totient coefficient at the level of its low-order mean. [Resolvent inverse](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md) · [Ordinary binary terminal-ratio calculation, (16)–(20)](the-cyclotomic-contribution-to-the-mean-terminal-collision-count.md#the-coefficient-at-every-shrinking-threshold)

## Which orders can pass at one prime?

Write \(t=\operatorname{ord}_p x\) and \(u=u_n(x)\). For small \(u\), at any order the inverse supplies a monic unit quotient polynomial \(F\) of degree at most \(Cnu\). Every marked irreducible factor \(P\) has logarithmic measure \(H(P)\le u+C\exp(-c/\sqrt u)\). The order assumption in the nontorsion version of the inverse serves only to exclude cyclotomic factors at the end. If a nontorsion \(P\) is marked, a reducing root \(\alpha\) gives
\[
          \ln p\le\ln|N(\alpha^t-1)|\le t H(P)+(\deg P)\ln2.           \tag{3}
\]
Consequently every passing mark within the specified order cutoff has only cyclotomic marked factors for all large \(n\). The loss \(\sqrt\eta\ln p\) dominates \(O(n\eta)\) and the exponentially small height correction times the cutoff. At any passing mark with \(\eta\) below the stated Dobrowolski scale, the degree bound and Dobrowolski exclude all nontorsion marked factors, including at orders beyond the cutoff. A marked cyclotomic factor is \(\Phi_t\): its index is at most twice the square of its degree, hence less than \(p\), so its reduced roots have that exact order. In particular \(\varphi(t)\le C Q\) and \(t\ll Q\ln\ln(3Q)\) by the classical totient lower bound. In the Dobrowolski range this is smaller than the indicated cutoff. [All-order marked factors](which-integer-shifts-of-a-slow-resolvent-multiplier-can-also-be-slow.md#passing-to-the-prime-cycle) · [Height error and common projected lattice](the-measure-recovered-from-one-small-prime-cycle-increment.md)

Here is a sharper pointwise restriction whenever \(\Phi_t\mid F\). Set \(L=n+\lceil n\sqrt u\rceil\), and write \(K_j=-\ln Z_j\) for the log zero-mass cost. The projection for \(F\) holds on every consecutive width at most \(2n\): the per-width proof pads a tape with zero columns into the same projected lattice and bounds its relative excess by \(C n\exp(-c/\sqrt u)\) in logarithms. In particular it applies at \(n\) and \(L\). Native increments decrease and passage to a quotient decreases the increment, while the field increments after \(n\) are at most \(u\). Therefore
\[
 u_L(\Phi_t)\le u_L(F)\le\frac{K_L(F)-K_n(F)}{L-n}
                  \le u+O\big(u^{-1/2}e^{-c/\sqrt u}\big).
\]
For the native cyclotomic Gram matrix \(G_L=\sum_{i<L}v_iv_i^{\mathsf T}\) of power columns, \(G_L\preceq\lceil L/t\rceil G_t\) by simple periodicity. For \(\varphi(t)\le Cnu\), both have full rank. At one period all leverage scores \(v_i^{\mathsf T}G_t^{-1}v_i\) are equal by cyclic invariance, so each is \(\varphi(t)/t\). Thus the endpoint at width \(L\) has leverage at least \(\varphi(t)/(t\lceil L/t\rceil)\). The one-frequency uncertainty inequality says that its normalized translated return \(R\) satisfies \(R\le(1+\ell)^{-1/2}\) at leverage \(\ell\). The identity \(e^{u_L}=2-R\) now gives
\[
            \varphi(t)\le (2+O(\sqrt u)+o_n(1))u(n+t).                 \tag{4}
\]
Indeed \(\ell\le2u+O(u^2)+o(u^2)\) and \(t\lceil L/t\rceil\le n+\lceil n\sqrt u\rceil+t\). All constants are absolute. Thus for \(t=o(n)\) a passing mark has \(\varphi(t)\le(2+o(1))nu\), even if the original integer-to-field reduction merges many endpoints. [Gram bound (2)](a-single-frequency-bound-for-two-weighted-relation-counts.md#a-witness-at-one-frequency-in-the-original-group) · [Quotient comparison](the-last-resolvent-increment-at-a-cyclotomic-factor.md#pinning-a-quotient)

In the other direction, if \(s\mid t\) is fixed, restrict to the terminal lane of step \(t/s\). The multiplier there is a reduction of \(\zeta_s\), and at this smaller quotient its increment can only decrease. The fixed-order native asymptotic therefore yields, uniformly in the actual prime and root as \(n/t\to\infty\),
\[
 u_n(x)\le u_{\lceil ns/t\rceil}(\zeta_s)
        \le \left(\frac{\varphi(s)}s+o_s(1)\right)\frac t{2n}.           \tag{5}
\]
Taking \(s=1\) makes \(u=O(t/n)\) at all \(t=o(n)\). In that range (3) consequently forces a cyclotomic marked factor whether or not a threshold was specified. Equations (4)–(5) apply there to every generator of the order, without a prime exception. [Power-root inequality (1)](which-power-roots-inherit-a-small-last-resolvent-increment.md#a-measured-shorter-width-and-all-its-power-roots) · [Fixed-order asymptotic](the-last-resolvent-increment-at-a-cyclotomic-factor.md)

## Reducing the count to divisors of the same prime minus one

Fix \(0<a<B<\infty\). On \(aQ\le t\le BQ\), every generator satisfies (4) and (5), so its increment is bounded below by \((1-o(1))\varphi(t)/(2n)\). For \(Y\ge2\) fixed take \(s=\prod_{\ell\le Y,\ \ell\mid t}\ell\), with \(\ell\) prime. This uses finitely many divisors, and with \(\theta_j=\varphi(j)/j\) one has \(0\le\theta_s-\theta_t\le\sum_{\ell>Y,\ \ell\mid t}1/\ell\). Summed over \(t\le BQ\) the last expression is at most \(BQ\sum_{\ell>Y}1/\ell^2\). Hence, first taking \(n\to\infty\) then \(Y\to\infty\), the total of the worst absolute errors \(|u/\eta-\varphi(t)/(2Q)|\) over this compact range is \(o(Q)\). The worst is over all actual primes of that bit length and marks of that order, with error zero if none exist. Bateman's theorem gives \(\#\{t:\varphi(t)\le z\}\sim A z\). The orders in a fixed relative-width \(\epsilon\) strip about \(2Q\) therefore number \(O(\epsilon Q)+o(Q)\). Outside that strip a mismatch costs at least \(\epsilon\) in the above absolute error. On sending \(\epsilon\downarrow0\), only \(o_{a,B}(Q)\) orders can disagree anywhere on the compact range. [Bateman, The distribution of values of the Euler function](https://matwbn.icm.edu.pl/ksiazki/aa/aa21/aa2115.pdf)

Below \(aQ\) there are at most \(aQ\) orders. Above \(BQ\), any discrepancy requires \(\varphi(t)\le C Q\), because of the cyclotomic label for every counted mark. The number of such integers is \(O(Q/B)\). Indeed the dyadic mean of \((t/\varphi(t))^2\) is bounded, by expanding its nonnegative squarefree divisor sum and using the convergent Euler product for its mean. On intervals starting at \(2^i BQ\), Markov's inequality and the totient cutoff give \(O(Q/(2^i B))\) integers. Sending \(a\downarrow0,B\to\infty\) gives a deterministic list of \(o(Q)\) orders that can disagree at any prime of this bit length. Every such order has \(\varphi(t)\ll Q\), and \(t\ll n^2\). This proves the worst-prime inequality in (2). For the mean, each order contributes at most \(\varphi(t)\mathbf1_{p\equiv1\bmod t}\), with prime mean \(1+o(1)\) uniformly for \(t\ll n^2\) by Siegel–Walfisz. This proves the other inequality in (2), and the same progression average and Bateman's theorem give the mean in (1).

## A prime attaining the worst leading constant in each bit length

Partial summation of Bateman's formula gives \(\sum_{\varphi(t)\le2Q}\varphi(t)\sim2A Q^2\). Consequently \(B_p\), and by (2) also \(J_p\), is at most \((2A+o(1))Q^2\) at every prime. For a matching lower bound fix \(B\ge2\) and put \(D=\operatorname{lcm}(1,\ldots,\lfloor BQ\rfloor)\), so \(\ln D=O(BQ)=o(n)\). Each sufficiently large bit length contains a prime congruent to one modulo \(D\). To verify the dyadic assertion, apply Thorner–Zaman's Theorem 1.4 to the cyclotomic extension, using its full abelian Galois group. The fixed field is \(\mathbb Q\), and every character conductor divides \(D\). At the two endpoints \(X=2^{n-1}\) and \(2X\), the relative error tends to zero since \(\ln D=o(\ln X)\). With a possible exceptional zero \(\beta\ge1/2\), the principal term before division by \(\varphi(D)\) is
\[
    J(T)=\operatorname{Li}(T)-\operatorname{Li}(T^\beta)
            =\int_\beta^1 T^s\frac{ds}{s}.
\]
Hence \(J(2X)\ge\sqrt2 J(X)\), so subtracting the two approximations gives a strictly positive prime count even in this case. With no exceptional zero the ordinary logarithmic integral gives the same strict positivity. [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3)

At a prime so obtained, all orders \(t\le BQ\) divide \(p-1\). Those above \(BQ\) with \(\varphi(t)\le2Q\) have total totient weight \(O(Q^2/B)\) by the same tail estimate. Thus \(\max_p B_p\ge(2A-O(1/B)-o(1))Q^2\). Let \(B\to\infty\) after the bit-length limit and use (2). This proves the second assertion of (1). The argument allows isolated multipliers of order greater than the cutoff at thresholds above the Dobrowolski scale.

## Prescribing the entire subgroup of passing multipliers

Fix \(\epsilon>0\). For every sufficiently large bit length and **each even integer** \(2\le M\le(2-\epsilon)Q\), there is a prime at which the multipliers counted by \(J_p\) form exactly the subgroup of order \(M\). The prime may depend on \(M\). In particular the minimum of \(J_p\) in each bit length is exactly two. In the Dobrowolski range these conclusions describe every passing multiplier in the field.

Choose \(C\ge3\) so that every order counted by \(J_p\) satisfies \(\varphi(t)\le CQ\). For each prime \(\ell\mid M\) prescribe \(p\equiv1+\ell^{v_\ell(M)}\pmod{\ell^{v_\ell(M)+1}}\). At every other odd prime \(\ell\le CQ+1\) prescribe \(p\equiv-1\pmod\ell\). These unit residue classes combine modulo an integer of logarithm \(O(Q+\ln M)=o(n)\), uniformly in \(M\). The same abelian prime estimate supplies such a prime in the bit interval. In a general reduced class the exceptional main term may also be \(\operatorname{Li}(T)+\operatorname{Li}(T^\beta)\); this positive sum has a dyadic ratio bounded away from one uniformly for \(\beta\ge1/2\). Every prime divisor of a counted order has \(\ell-1\le\varphi(t)\le CQ\). The prescriptions therefore force \(t\mid M\). Conversely every divisor of \(M\) occurs, lies inside the order cutoff, and passes by (5) with \(s=1\), since \(n/t\ge n/M\to\infty\) and \(M\le(2-\epsilon)Q\). Orders one and two pass at every prime by the same estimate. This also proves the stated minimum.

## The exact cutoff at a fixed multiple of the inverse bit length

For any fixed \(q_0>0\) and every prime of sufficiently large bit length, the full set with \(u_n(x)\le q_0/n\) consists exactly of the orders \(t\mid p-1\) satisfying \(\varphi(t)<2q_0\). In particular the minimum increment among **all** multipliers occurs exactly at \(x=1,-1\) and equals \(1/(2n)+3/(4n^2)+O(n^{-3})\). The two increments are identical at every width by symmetry of the digits.

Indeed for a fixed order \(t\) write \(d=\varphi(t)\), \(r=n\bmod t\) in \([0,t-1]\), and let \(c_t(k)=\sum_{1\le a\le t,\,(a,t)=1}e^{2\pi iak/t}\) be its Ramanujan sum. Uniformly in all reducing primes and roots of this order one has
\[
 u_n(x)=\frac{d}{2n}+\frac1{n^2}
 \left(\frac{3d^2}{4}+\frac{rd-\sum_{k=0}^{r-1}c_t(k)^2}{2}\right)
 +O_t(n^{-3}).                                                        \tag{6}
\]
The bracket is at least \(d^2/4\). For a prime power \(t=\ell^b\), the square \(c_t(k)^2\) is \(\ell^{2b-2}\mathbf1_{\ell^{b-1}\mid k}+[\varphi(t)^2-\ell^{2b-2}]\mathbf1_{\ell^b\mid k}\). Multiplicativity consequently expresses \(c_t(k)^2=\sum_{a\mid t}h_a\mathbf1_{a\mid k}\), where \(h_a\ge0\), \(\sum h_a=d^2\) by evaluation at zero, and \(\sum h_a/a=d\) by character orthogonality. There are \(\lceil r/a\rceil\) multiples of \(a\) in \([0,r)\), so the partial sum in (6) is at most \(rd+d^2\). This also covers \(t=1\).

To prove (6), use radians and write \(e=n-1\), \(K_{ij}=v_i^{\mathsf T}G_n^{-1}v_j\), \(h_i=K_{ii}\). At one full period the projection onto the primitive characters is exactly \(K^{(t)}_{ij}=c_t(i-j)/t\). After whitening by \(G_t^{-1/2}\), the width-\(n\) Gram matrix equals \((n/t)I+E_r\) with \(E_r=\sum_{j<r}G_t^{-1/2}v_jv_j^{\mathsf T}G_t^{-1/2}-(r/t)I\) uniformly bounded at fixed \(t\). Expanding its inverse gives \(h_i=d/n+O_t(n^{-2})\) for every site. At the terminal site the second coefficient is explicit:
\[
 h_e=\frac dn+\frac{rd-\sum_{k=0}^{r-1}c_t(k)^2}{n^2}+O_t(n^{-3}).
\]
For \(r>0\), these are the differences from site \(r-1\) to sites \(0,\ldots,r-1\). At \(r=0\) the correction is zero.

Write \(X_i=v_i^{\mathsf T}z\) in the origin chart. Since the period generates the lattice, the per-period integrand is strictly below one off every neighborhood of the origin. In a sufficiently small fixed neighborhood the full width-\(n\) integrand is bounded by a Gaussian of covariance \(O_t(1/n) I\). With respect to the centered Gaussian of covariance \(G_n^{-1}\), the unnormalized tilt has its first relative correction \(U=\frac16\sum_{i<n}X_i^4\), by \(-\ln(2-\cos y)=-y^2/2+y^4/6+O(y^6)\). To quantify the expansion, use \(z=G_n^{-1/2}w\) and restrict to \(|w|\le n^{1/12}\). Expanding the exponential there leaves an error bounded by \(C_t n^{-2}(|w|^6+|w|^8)\), and both outside tails are exponentially small in \(n^{1/6}\). For the second moment the correction is therefore \(\operatorname{Cov}(X_e^2,U)=2\sum_i h_i K_{ei}^2\), with residual \(O_t(n^{-3})\). Since \(K\) is an orthogonal projection, this equals \(2dh_e/n+O_t(n^{-3})\). The tilted fourth moment is \(3h_e^2+O_t(n^{-3})\) and the sixth moment is \(O_t(n^{-3})\). Consequently \(e^{u_n}=2-\mathbb E\cos X_e\) gives \(u_n=h_e/2+dh_e/n-h_e^2/4+O_t(n^{-3})\), proving (6) natively. Truncation of each geometric digit at \(n\) transfers this expansion to every prime of that order: the omitted probability is exponentially small, a nonzero truncated value has norm at most \((n^2)^d<p\), and the native zero mass is of order \(n^{-d/2}\).

Finally, at \(u_n\le q_0/n\) the projected degree is bounded in terms of \(q_0\). Dobrowolski excludes every nontorsion marked factor for all sufficiently large \(n\), so only finitely many orders \(t\) are possible. Formula (6) decides the cutoff simultaneously for them, including the strict exclusion at equality. Conversely it includes every order with \(\varphi(t)<2q_0\) that occurs in the prime field. Taking \(q_0=3/4\) isolates exactly orders one and two, and (6) gives the claimed minimum.
