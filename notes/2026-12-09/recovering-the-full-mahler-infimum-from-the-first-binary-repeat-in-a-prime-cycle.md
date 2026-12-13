# Recovering the full Mahler infimum from the first binary repeat in a prime cycle

Let \(p\) be an odd prime, \(q=\ln p\), \(n=2\lceil(\log_2p)/2\rceil\), and let \(S_j(x)\) be the set of endpoints of the binary words on \(1,x,\ldots,x^{j-1}\). Measure the first repeat
\[
       \ell_p(x)=\min\{j: |S_j(x)|<2^j\}.
\]
It exists by width \(n\). Fix \(a\ge0\). For an alphabet cap \(b(\ell)\) define the following observable in the additive cyclic group, using repeated sumsets of the ordinary endpoints:
\[
 G_p(a;b)=\sum_{\substack{x\in\mathbb F_p^\times\\
                           \operatorname{ord}_p(x)>n^2}}
      4^{-\ell_p(x)}
      \exp\!\left[-a\frac{\ln |b(\ell_p(x))S_n(x)|}{\ln p}\right].
\]
For both \(b(\ell)=1\) and \(b(\ell)=\ell+4\), the mean over the primes \(4^{k-1}<p\le4^k\) has a limit \(G(a;b)\) as \(k\to\infty\). The two corresponding exponential decay rates are
\[
 \begin{split}
 -\lim_{a\to\infty}a^{-1}\ln G(a;1)
   &=\inf_\alpha \frac{s_1(\alpha)}{\ln2},\\
 -\lim_{a\to\infty}a^{-1}\ln G(a;\ell+4)
   &=\inf_P\log_2 M(P).                                             \tag{1}
 \end{split}
\]
Here \(\alpha\) ranges over nontorsion algebraic units, \(s_1(\alpha)=\lim_j j^{-1}\ln|S_j(\alpha)|\), and the second infimum ranges over all monic irreducible nontorsion unit polynomials. This is the full Lehmer infimum. After normalizing the leading sign, a primitive integer polynomial of leading coefficient at least two or of constant coefficient of absolute value at least two has measure at least two. Powers of the variable and cyclotomic factors have measure one. Multiplicativity reduces the infimum of the strictly positive log measures to irreducibles. There are units of measure strictly between one and two. In particular the conjecture is equivalent to \(G(a;\ell+4)=O(e^{-ca})\) for some \(c>0\). The binary case has the same positivity criterion by the uniform native binary entropy bound \(s_1(\alpha)\ge c_1\min(\ln2,\ln M(\alpha))\) and the embedding upper bound \(s_1(\alpha)\le\ln M(\alpha)\). [Native binary entropy lower bound, Theorem 1](https://arxiv.org/abs/1810.13363)

## A uniform tail and a prime average at each fixed first repeat

A first repeat at width \(j\) gives a nonzero polynomial of degree below \(j\) with coefficients in \(\{-1,0,1\}\) vanishing at \(x\). Therefore at most \(j3^j\) multipliers have first repeat \(j\) in *any* prime field. The part of either sum with \(\ell_p>K\) is at most \(\sum_{j>K}j(3/4)^j\), uniformly in \(p,a\). The case \(a=0\) is included.

For a fixed \(K\), factor the finitely many signed words of width at most \(K\) over the integers after removing powers of \(T\) and normalizing the leading sign. Every nonzero root belongs to a monic unit factor. Outside the primes dividing the nonzero pairwise resultants of these distinct factors, each root of any one of them has the same first repeat as in characteristic zero. Write \(\ell(P)\) for this native width at a root of \(P\). The cyclotomic factors have bounded order. At each fixed nontorsion factor \(P\), the primes admitting any root of order at most \(n^2\) have zero proportion in the width interval: they divide \(\prod_{j\le n^2}\operatorname{Res}(P,T^j-1)\), a nonzero integer of logarithmic size \(O_P(n^4+n^2)\). The interval starts at \(X=4^{k-1}\), with \(n=2k\).

For fixed \(P\) and integer \(b\ge1\), set \(Y_n=|b S_n(\alpha)|\) in characteristic zero. Choose one word per native endpoint. At a root \(x\bmod p\), map a uniform draw from these endpoints to the field, using its representative. Let \(C_{p,x}\) be the probability that two independent draws then agree. The diagonal contributes \(1/Y_n\). For each pair of distinct representatives their difference at \(\alpha\) has nonzero integer norm of logarithmic size \(O_{P,b}(n+\ln(2n))\), by the geometric-series bound at all embeddings. Thus at most \(O_{P,b}(1)\) pairs \((p,x)\) in this interval can identify them, since \(p>X\), \(n\asymp\ln X\) and each such prime has at most \(\deg P\) roots. Averaging over the independent draws gives
\[
           \sum_{X<p\le4X}\sum_{P(x)=0}(C_{p,x}-1/Y_n)=O_{P,b}(1).
\]
Outside \(O_{P,b}(X/(\ln X)^2)\) primes, the excess is at most \((\ln X)^2/X\) at *every* root. Cauchy–Schwarz now gives
\[
    \frac1{1/Y_n+(\ln X)^2/X}\ \le\ |b S_n(x)|\ \le\ \min(p,Y_n).
\]
Consequently \(\ln|bS_n(x)|/\ln p\) tends in prime probability at the roots to \(\min(s_b(P)/\ln2,1)\), where \(s_b(P)=\lim_j j^{-1}\ln |b S_j(\alpha)|\) exists by submultiplicativity. This comparison allows native sets larger than the prime field. The bounded summands and the bounded number of roots control the exceptional primes.

For each irreducible \(P\), its mean number of roots in the interval tends to one by Chebotarev and transitivity. On the finite list each \(b(\ell(P))\) is fixed. Removing the cutoff using the uniform tail proves
\[
  G(a;b)=
  \sum_{\substack{P\ \mathrm{irreducible,\ nontorsion}\\\ell(P)<\infty}}
       4^{-\ell(P)}
       \exp\!\left[-a\min\!\left(1,\frac{s_{b(\ell(P))}(P)}{\ln2}\right)\right].
                                                                         \tag{2}
\]
The series on the right has the same elementary tail bound, since a signed word of width \(j\) has at most \(j\) irreducible factors. The existence of the ordinary width limit also gives the identical Cesàro and normalized Abel limits in the width. [Mean root count for an irreducible polynomial](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf)

## Rounding one signed relation recovers the full measure

Take one shortest normalized signed relation \(W\) of width \(\ell=\ell(P)\). Its degree is \(\ell-1\), its leading coefficient is one, its constant coefficient is nonzero, and \(W(\alpha)=0\). The native rate satisfies
\[
                    s_{\ell+4}(P)=\ln M(P).                            \tag{3}
\]
Indeed, let \(Z_n\) be the real zonotope obtained by evaluating \([-1,1]^n\) at all conjugates in the real embedding space of \(\mathbb Z[\alpha]\). Divide each such real-coefficient word by the fixed \(W\), writing it \(WQ+R\) with \(\deg R<\deg W\). Round every coefficient of \(Q,R\) to a nearest integer, keeping zero coefficients zero. The integer word \(W\widehat Q+\widehat R\) has width at most \(n\) and coefficients bounded in absolute value by \(1+(\|W\|_1+1)/2\le(\ell+3)/2\). At every conjugate the evaluation error comes entirely from the rounded remainder. It lies in a fixed bounded set independent of \(n\), since the remainder has bounded degree and coefficient errors at most \(1/2\). Translating the common signed digit interval gives positive digits through \(\ell+4\). Consequently a translate of the integer endpoint set, thickened by a fixed box, covers \(Z_n\).

For clarity, \(Z_n\) has volume at least \(c_P M(P)^n\) for all \(n\ge d=\deg P\). Its first \(d\) columns span the embedding space over the reals and their cube contains a product of real intervals and complex discs of fixed positive radii. Sum disjoint blocks of \(d\) columns. At each expanding embedding the last full block alone scales the radius by at least \(c_P|\alpha_i|^n\); at every other embedding take the first block. Rotations preserve the complex discs, and Minkowski sums of these products allow the coordinates to be chosen independently. The volume lower bound follows, with complex moduli counted twice. The fixed-box covering therefore gives \(|(\ell+4)S_n(\alpha)|\gg_P M(P)^n\). For every fixed cap \(b\), norm packing of the algebraic integers in the embedding box gives \(|bS_n(\alpha)|\ll_{P,b}(1+n)^dM(P)^n\). Together these bounds prove (3). Taking \(b=1\) in the upper bound shows every \(P\) with \(M(P)<2\) has a finite first repeat. Conversely, a finite first repeat gives \(s_1(P)<\ln2\) by submultiplicativity, and infinite first repeat gives \(s_1(P)=\ln2\).

The exponential decay rate of a finite positive measure's Laplace transform is the infimum of its support. The upper estimate follows by bounding every exponential with that infimum, and the reverse estimate follows by retaining any one term of positive mass. Applying this to (2) gives (1); the clipping at one has no effect on either infimum. For example, the degree-ten Lehmer polynomial itself is a signed word of width eleven and no lower-degree polynomial can be a relation there, so its weight is exactly \(4^{-11}\).

Dobrowolski's bound and \(d<\ell(P)\) give, for all sufficiently large \(a\),
\[
     G(a;\ell+4)\ \le\
        \exp\!\left[-c a\left(\frac{\ln\ln a}{\ln a}\right)^3\right].
\]
Split (2) at \(\ell(P)=a\), use the height lower bound for the smaller degrees and \(\sum_{j>a}j(3/4)^j\) for the tail. A constant positive exponential rate remains unproved. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

## One inverse moment at the physical word length

The full gap has a one-limit formula with **no damping parameter to tune**. Set
\[
 A_p(b)=\sum_{\operatorname{ord}_p(x)>n^2}
           \frac{4^{-\ell_p(x)}}{|b(\ell_p(x))S_n(x)|}.
\]
For \(b(j)=j+4\), put \(h_*=\inf_P\ln M(P)\). For \(b=1\), put \(h_*=\inf_P s_1(P)\). Both satisfy
\[
     -\lim_{k\to\infty}\frac1{2k}
          \ln\!\left(\underset{4^{k-1}<p\le4^k}{\operatorname{mean}}
                 A_p(b)\right)=h_* .                                  \tag{4}
\]
Thus the ordinary binary test asks if this mean decays exponentially in the number of positions. The version with \(j+4\) copies gives the precise Mahler exponent.

Here the charge for collisions is summable even with the cutoff removed *before* averaging. For each first repeat \(j\le n\) overcount its roots by all signed words \(W\) of that width and all their distinct nonmonomial irreducible factors \(P\). If \(x\) is a root of a cyclotomic factor of degree at most \(n\), its order divides a conductor \(m\) with \(\varphi(m)\le n\). The elementary bound \(\varphi(m)\gg m^{3/4}\) excludes these roots by the order screen for large \(n\); it follows from the Euler product, using \(1-1/r\ge r^{-1/4}\) for every sufficiently large prime \(r\). For any remaining \(P\mid W\) we have \(d\le j\), \(H\le\tfrac12\ln j\) by the coefficient two-norm of \(W\), and \(\ell(P)\le j\). Submultiplicativity implies \(Y_n=|b(j) S_n(\alpha)|\ge e^{n h_*}\) at every \(n\), using (3) and monotonicity in the digit cap in the enlarged case.

Each pair of distinct native endpoints has norm of its difference at most \((2bn)^d e^{(n-1)H}\). Hence across \(X<p\le4X\), \(X=4^{k-1}\), it can give at most \(O(j^3)\) bad prime-root pairs uniformly in \(j\le n=2k\): divide the logarithm of the norm by \(\ln X\) and multiply by \(d\). The collision calculation above and Cauchy–Schwarz therefore bound the sum of the reciprocals of the field supports over all such prime-root pairs, including the good primes, by
\[
             \#\{X<p\le4X\}\,d\,e^{-n h_*}+O(j^3).
\]
Summing over at most \(3^j\) words and \(j\) factors per word with weights \(4^{-j}\) gives
\[
                  \operatorname{mean}_p A_p(b)
                      \ll e^{-nh_*}+(\ln X)/X .                        \tag{5}
\]
Since \(h_*<\ln2\), this gives the required lower bound on the decay exponent. Conversely fix a polynomial with native rate within \(\epsilon\) of \(h_*\) and finite first repeat. On a positive proportion of the width interval it has a root of order above \(n^2\). That root has \(\ell_p\le\ell(P)\); monotonicity in the cap and reduction bound its support by the native one at \(b(\ell(P))\). This gives a contribution at least \(4^{-\ell(P)}\exp(-n(h_*+\epsilon+o_P(1)))\). Let \(\epsilon\downarrow0\). This comparison in both directions proves (4) without interchanging the limits in (1).

## A scattering observable using fair bits

For a fixed algebraic unit define \(c_j(P)=\Pr(W_j(\alpha)=W'_j(\alpha))\) for two independent words of \(j\) fair bits. Put \(h_2=\inf_P\lim_j-j^{-1}\ln c_j(P)\), again over nontorsion units. The limit exists since collisions in each of two consecutive blocks suffice for a collision of the combined word. Replace the reciprocal support in \(A_p(1)\) by the *actual* fair-word collision probability. Formula (4) for this observable holds with exponent \(h_2\). To verify the upper bound (5), draw the two native words with their fair laws. Pairs which already agree natively have total probability \(c_n(P)\le e^{-nh_2}\), and every other pair still has the uniform \(O(j^3)\) prime-root charge. In the other direction all native word collisions persist after reduction. An infinite native first repeat gives rate \(\ln2\), while a unit of measure below two gives collision rate below \(\ln2\) by the embedding upper for support and Cauchy–Schwarz. The native maximum-atom estimate at positive Mahler height shows \(h_2>0\) under a Mahler gap. Conversely \(c_n(P)\ge1/|S_n(\alpha)|\) gives \(h_2\le\inf_P\ln M(P)\). [Native binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For the fair walk \(v\mapsto xv+\epsilon\) on the prime cycle, open the graph at zero and write \(I_l(p,x)\) for the total scattering intensity at time \(l\) in its full unitary completion. The positive tail \(\sum_{l>n}(l-n)I_l\) divided by \(p\) is between \(1-2n/p\) and \(1-1/p\) times the fair collision probability. Consequently the **direct scattering measurement**
\[
    \sum_{\operatorname{ord}_p(x)>n^2}4^{-\ell_p(x)}
             \frac1p\lim_{r\uparrow1}\sum_{l>n}(l-n)r^{l-n-1}I_l(p,x)
\]
has the same prime-mean exponential rate \(h_2\). All intensities are nonnegative. The radial limit at each finite graph follows by monotone convergence, and the uniform relative comparison suffices for the logarithmic prime limit. A positive exponential decay rate here would prove the full conjecture. [Physical scattering tail, (1)](../../solved-conjectures/research/lehmer-mahler-measure/the-binary-collision-count-as-a-positive-tail-of-physical-scattering.md)

An alternative performs the weighting by observing an actual meeting at an independent geometric time. Independent copies of the same fair binary walk can also read the exact Mahler exponent: for the second leg, summing \(m\) fresh bits at each step has the same endpoint law as summing the endpoints of \(m\) independent ordinary binary walks started at zero, up to the common initial translation. [Two observed meetings and the exact Mahler exponent](two-meetings-of-affine-walks-at-a-geometric-time-and-at-the-original-width.md)

The first-meeting weight itself is an exact scalar resolvent difference. For fixed \(p,x\), put \(V(r)=\sum_{j\ge0}r^j c_j(x)\) and \(V_0(r)=(1-r/2)^{-1}\), where \(0<r<1\). At geometric observation with law \((1-r)r^{j-1}\), the probability of a meeting with different fair tapes is \((1-r)(V-V_0)/r\). Requiring that this be the first positive-time reunion gives exactly
\[
        \frac{1-r}{r}\left(V_0(r)^{-1}-V(r)^{-1}\right).
\]
Indeed the generating function of the first return to zero of the difference walk is \(1-1/V(r)\) by the renewal equation; the return at step one has probability \(1/2\) and uses identical digits. The first-reunion weight is therefore the unrestricted meeting weight divided by \(V(r)V_0(r)\), at every field and multiplier. Since \(1\le V(r)\le(1-r)^{-1}\), this change costs a bounded factor for fixed \(r\). Multiplying the displayed difference by the delayed return resolvent at \(-1\) reads both legs using scalar matrix elements of the affine difference walk.

## A paired walk on the whole prime field without an order cutoff

The two-meeting experiment can use every \(x\in\mathbb F_p^\times\), with one control multiplier specified by \(p\). At the bit length \(n=\lceil\log_2p\rceil\) let \(a_p\) be the least prime at least \(\sqrt n\) that does not divide \(p-1\). Choose \(x\) uniformly and set \(y=x^{a_p}\). Start two fair paths at zero with multiplier \(x\), and run the *same respective digit tapes* with multiplier \(y\). At an independent geometric time \(J\), require a first positive-time reunion at \(x\) and unequal endpoints at \(y\). Continue the two paths at \(x\) with fresh independent digits for \(n\) steps, and require them to meet at the end. There is no order computation on the sampled multiplier.

Choose \(p\) uniformly from the primes \(X<p\le2X\). With one fair bit per second-stage step the event has probability \(X^{-1-h_2/\ln2+o(1)}\). With \(m=\lceil\ln(2+n)\rceil\) independent fair bits per second-stage step its probability is \(X^{-1-h_*/\ln2+o(1)}\), where here \(h_*=\inf_P\ln M(P)\) is the full Mahler infimum. In either experiment the normalized probability also obeys the unconditional upper bound in (5) of the two-meeting paper. The second-stage delayed return at frequency \(-1\) can replace its meeting probability with the same exponent.

For the upper bound freeze the first difference \(W\). An accepted trial has \(W(x)=0\) and \(W(x^{a_p})\ne0\). At lengths \(j\le A_r n\) as in the original geometric-clock proof, every cyclotomic factor \(\Phi_s\) of \(W\) has \(s\ll_r n^{4/3}<p\). Each of its field roots therefore has exact order \(s\), and raising to \(a_p\) permutes all the elements of that order. In particular **no** cyclotomic factor of \(W\) can account for the marked root. This is exactly the exclusion needed for the first-word norm charge. The bounds for larger \(J\), the native second probability and unintended modular collisions apply verbatim. The unconditional bound uses the same degree cutoff and the native fair-atom bound. [Prime average and physical return estimates](two-meetings-of-affine-walks-at-a-geometric-time-and-at-the-original-width.md)

For the reverse inequality \(a_p\to\infty\), and at all but a vanishing fraction of primes in every dyad one has \(a_p\le2\sqrt n\). Indeed, if this fails, \(p-1\) is divisible by the product of all primes in \([\sqrt n,2\sqrt n]\). Its logarithm is \(\gg\sqrt n\) by the prime number theorem. For each of the bounded number of possible widths this leaves \(O(Xe^{-c\sqrt n}+1)=o(X/\ln X)\) integers in the dyad. Fix a near-minimizing unit \(\alpha\), a shortest signed return \(W\) there and two tapes realizing it. At all sufficiently large root primes, no proper nonempty chronological prefix of these tapes gives a reunion, by its nonzero fixed norm. For large \(a_p\), \(W(\alpha^{a_p})\ne0\) since the positive powers of \(\alpha\) are distinct and \(W\) has finitely many roots. Off the preceding negligible set, the logarithm of its absolute norm is at most
\[
      (\deg\alpha)\ln\|W\|_1+a_p(\deg W)\ln M(\alpha)<\ln p .
\]
Thus \(W(x^{a_p})\ne0\) at every reducing root there. The specified first stage still succeeds with a fixed positive probability at such a root, and root primes have positive dyadic density. The second-stage native lower comparison gives the claimed exponents. This paired measurement distinguishes genuine small-measure returns from cyclic-order identities by changing only the multiplier.

In fact *any fixed positive-integer clock of full support and finite mean* gives the same two exponents in this order-free experiment. For example one can use \(\Pr(J=j)=4/[j(j+1)(j+2)]\), of mean two. At arbitrary widths write a cyclotomic conductor as \(p^v s\) with \(p\nmid s\). Modulo \(p\) the roots of \(\Phi_{p^v s}\) have exactly order \(s\), by the reduction identity \(\Phi_{p^v s}\equiv\Phi_s^{\varphi(p^v)}\) when \(v\ge1\). Thus the control test excludes these factors at every width. For a frozen first tape the sum of the degrees of its distinct irreducible factors is at most \(j\), and the sum of their log measures is at most \(\tfrac12\ln j\). Counting distinct common roots at a prime by the rank defect of multiplication in the power order, the aggregate excess charge per first difference is at most
\[
          [j\ln(mn)+(n-1)\ln(j)/2]/\ln X \ll 1+j
\]
for the prescribed second-stage laws. The native contribution per prime costs at most \(j\) times the applicable native collision bound. A finite mean pays both charges, and full support gives the positive probability for every fixed first tape used in the lower bound. The unconditional bound also persists: for factors of degree below \(n\) use Dobrowolski and the binary atom estimate, while at degrees at least \(n\) there are no nonzero native signed differences of width \(n\), giving fair collision probability \(2^{-n}\). Adding independent fair layers only decreases the field or native collision probability.

One can also take \(a_p\) to be simply the **least prime not dividing \(p-1\)**. The upper bound only uses coprimality. For each fixed source polynomial and shortest word in the lower bound, choose a prime \(L\) unramified in its splitting field such that \(W(\alpha^L)\ne0\). Only finitely many positive exponents fail this latter condition. Adjoin to the splitting field all \(r\)-th roots of unity for primes \(r<L\). The augmented field remains unramified at \(L\), hence intersects the totally ramified \(L\)-th cyclotomic field trivially. A positive proportion of primes in each large dyad split in the augmented field and have nonidentity Frobenius in the \(L\)-th cyclotomic field. At each of these primes \(a_p=L\). Excluding the finitely many prime divisors of the relevant nonzero norms gives the required reunion at \(x\) and unequal endpoints at \(x^L\). This fixed-field argument yields the same exponents with a control multiplier depending only on the prime.

## A pointwise bound with the observed digit cap

For \(b(j)=j+4\) the enlarged support even satisfies
\[
                   |b(\ell_p(x)) S_n(x)|\ \ge\ \exp(nh_*)             \tag{6}
\]
at *every* eligible \(x\) and sufficiently large \(p\). For \(j=\ell_p(x)\le A\ln(2q)\), use any marked factor \(P\) of a shortest signed word. It is nontorsion by the order screen. At width \(m\le n\), the entire \(b(j)\)-digit partition lifts whenever \((m-1)H+d\ln(2bn)<q\), by the norm of a nonzero difference. For \(H\le(\ln2)/2\), take \(m=n\). For larger \(H\), take \(m=\min(n,\lfloor(q-d\ln(2bn)-2)/H\rfloor)\), which is positive in this range. Formula (3), monotonicity in the cap and submultiplicativity give \(\ln|bS_m(\alpha)|\ge mH\) at this finite width. In the first case this is at least \(nh_*\); in the second it is at least \(\min(nH,q)-O(j\ln(2q))>nh_*\) for large \(p\), since \(h_*\le\ln(1.177)<(\ln2)/2\). Pad the prefix to \(n\).

For \(j>A\ln(2q)\), use the stationary estimate (3) of the all-prime growing-alphabet theorem at \(n_0=\lceil\log_2p\rceil\), with \(L=j+4\), \(w=4+2\ln2\), \(K=(1-e^{-1/(2e)})^{-1}<7\). If any prefix has full low lattice, its support has logarithm at least \(q-8n_0e^{-c_wL}>nh_*\). Otherwise the last equal codimensions have value \(k'\ge1\), giving at that prefix the lower bound
\[
 n_0 h_*+(w-\ln K-2h_*)k'-8n_0 e^{-c_w L}.
\]
Choose the fixed \(A\) large enough for the error to tend to zero. The coefficient of \(k'\) exceeds \(2\), whereas \(n-n_0\le1\) and \(h_*<(\ln2)/2\). Padding therefore gives at least \(nh_*\). This proves (6). [Growing digit alphabets at every prime, (3) and the choice of prefix](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#choosing-the-prefix)

In particular for **any** choice \(a(p)\to\infty\) the liminf over primes of \(-\ln G_p(a(p);\ell+4)/a(p)\) equals \(h_*/\ln2\), with \(-\ln0=+\infty\). The lower bound uses (6) and the uniformly bounded sum of the weights. For the upper bound use the fixed near-minimizing polynomials and their positive-density root primes as in (4); the fixed first-repeat weight costs \(o(a(p))\) in the logarithmic comparison. The same argument gives (4) with any fixed positive power \(\tau\) of the reciprocal enlarged support and rate \(\tau h_*\).
