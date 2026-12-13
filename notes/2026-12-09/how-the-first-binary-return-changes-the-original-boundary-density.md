# How the first binary return changes the original boundary density

Let \(p\) be an odd prime, \(y\in\mathbb F_p^\times\), and let \(c_j\) be the collision probability of two independent fair words on \(1,y,\ldots,y^{j-1}\). The original affine difference walk has a nonnegative boundary density \(f_y\) of mass \(1-1/p\) against \(d\mu=d\theta/(2\pi)\), with Fourier coefficient \(c_j-1/p\) at every positive integer \(j\). Write \(P(\theta)=(1-1/4)/|1-e^{i\theta}/2|^2\) for the Poisson kernel of mass one at radius \(1/2\). [The boundary integral of the original walk](independent-positions-and-the-boundary-integral-for-binary-subset-sums.md#the-boundary-integral-for-the-original-walk)

If all the first \(u\ge1\) positions are dissociated, then, with an absolute constant,
\[
                \int |f_y(\theta)-P(\theta)|\,d\mu
                         \le C(1+u)2^{-u}.                              \tag{1}
\]
Thus the original scattering densities converge in total variation along every hypothetical slow sequence at high order on the prime set of the transfer theorem. In fact the length of its first dissociated interval tends to infinity, since a subsequence with bounded shortest return span would have its exact label among finitely many roots of fixed signed words. The order condition excludes torsion. In each remaining label some conjugate has modulus above one, so a single fixed stride gives a linearly sized dissociated subset by dominance, contradicting slow growth. The estimate also applies at every prime and base having the stated initial interval, without any assumption on subsequent growth.

To prove (1), \(c_j=2^{-j}\) for \(j\le u\), and \(2^u\le p\). The sequence \(a_j=c_j-1/p\) is nonnegative and nonincreasing, since convolution by an independent bit contracts the squared \(\ell^2\) norm, and tends to zero at each fixed prime. In particular \(0\le a_u\le2^{-u}\). The coefficients of \(P\) are \(2^{-|j|}\). On the first \(u\) frequencies the discrepancy is just the constant correction \(-1/p\), whose trigonometric sum is \(O(1/(p|\sin(\theta/2)|))\). By summation by parts, the tail of any decreasing nonnegative coefficient sequence starting at \(A\) is bounded in modulus by \(A/|\sin(\theta/2)|\) away from zero. Applying this separately to the two tails yields
\[
           |f_y(\theta)-P(\theta)|
                         \le C\,2^{-u}/|\sin(\theta/2)|,\qquad
                              \theta\not\equiv0\pmod{2\pi}.
\]
The negative part of the difference is at most \(P\le3\) by positivity. Integrating the lesser of the two bounds, then using \(\int(f_y-P)\,d\mu=-1/p\), proves (1). This avoids any uniform bound on the peak height at angle zero.

## An additive bound for the long-time Fourier tail

In fact one has the uniform estimates
\[
 c_j-\frac1p\ll 2^{-u}\sqrt{\frac uj}\quad(j\ge u),\qquad
 \|f_y-P\|_1\ll2^{-u}\ln(2u),\qquad
 \|f_y-P\|_q\ll_q 2^{-u}u^{1-1/q}\quad(1<q<2).                       \tag{4}
\]
The corresponding weak \(L^2\) norm is \(O(2^{-u}\sqrt u)\).

Let \(A\) be the support of the \(u\)-bit word, \(s=2^u\), and \(\widehat\mu(t)=s^{-1}\sum_{a\in A}\exp(2\pi ita/p)\) its uniform-law Fourier transform. Set \(d(t)=(1-|\widehat\mu(t)|^2)^{1/2}\). This is \(1/\sqrt2\) times the \(L^2\) norm of \(e^{2\pi it(a-b)/p}-1\) over independent uniform \(a,b\in A\). Hence \(d(t+t')\le d(t)+d(t')\). For \(0<\delta\le1/4\), choose \(k=\lfloor1/(2\delta)\rfloor\) and write \(B_\delta=\{d\le\delta\}\). The \(k\)-fold sum of \(B_\delta\) lies in \(B_{1/2}\), which has size at most \(4p/(3s)<p\) by Parseval and \(s\ge2\). Cauchy–Davenport gives \(k(|B_\delta|-1)+1\le|B_{1/2}|\), and therefore
\[
                 |B_\delta\setminus\{0\}|\ll\delta p/s .
\]
This and the Parseval bound give \(p^{-1}\sum_{t\ne0}|\widehat\mu(t)|^{2l}\ll 1/(s\sqrt l)\) for all integers \(l\ge1\). Indeed where \(d>1/4\) the sum is bounded by \((15/16)^{l-1}/s\) after keeping one squared factor. Where \(d\le1/4\), use \((1-d^2)^l\le e^{-ld^2}\) and integrate the small-ball count against \(2l\delta e^{-l\delta^2}\,d\delta\), keeping its \(O(e^{-l/16}/s)\) end term.

For \(lu\) positions the nonstationary return is \(p^{-1}\) times the sum over \(t\ne0\) of \(\prod_{h=0}^{l-1}|\widehat\mu(y^{hu}t)|^2\). Hölder with exponent \(l\) and invariance of the frequency sum under nonzero dilations give the same upper bound \(C/(s\sqrt l)\). Monotonicity interpolates to arbitrary \(j\ge u\). The proof works for any \(u\)-bit prefix law with largest atom \(1/s\), \(s\ge2\), since Parseval then costs at most \(p/s\).

Write \(x\in(0,\pi]\) for angular distance to zero. For \(x\le1/u\) split the Fourier tail at \(J=\lfloor 1/x\rfloor\). The sum of \(a_j\) up to \(J\) starting at \(u\) is \(O(2^{-u}\sqrt{u/x})\) by the first part of (4). Summation by parts costs \(O(a_{J+1}/x)\) for the remaining tail, of the same order. The low-frequency correction and the geometric reference tail are smaller. For \(x>1/u\) use the earlier \(O(2^{-u}/x)\) bound. Integrating these two bounds gives the norm statements in (4). The endpoint distribution estimate gives the stated weak \(L^2\) bound.

The endpoint \(2\) is sharp among unrestricted multipliers. At \(y=1\) one may take \(u=1\), and \(c_j\ge4^{-j}\binom{2j}{j}\gg j^{-1/2}\) by keeping just the ordinary integer collisions. Consequently \(\sum_{j\ge1}(c_j-1/p)^2\gg\ln p\) already on \(j\le p\). Parseval shows the \(L^2\) norm of \(f_y-P\) is unbounded in this example.

## The leading oscillation at full golden radicals

Let \(\phi=(1+\sqrt5)/2\), let \(\ell=2^k\to\infty\), and take \(\alpha=\phi^{1/\ell}\). Choose \(p\) with a reducing root \(y\) of \(\alpha\), of order \(>p^{1/3}\), and assume \(\ell\ln(2\ell)=o(\ln p)\). Such sequences exist by taking \(p\) sufficiently large at each \(\ell\). Set
\[
 A(w)=\frac1{1-5w/8}-\frac1{1-w/2}.
\]
In \(L^1(d\mu)\) the original finite-prime density satisfies
\[
 f_y(\theta)-P(\theta)
       =2\,4^{-\ell}\operatorname{Re}
                  \big[e^{2i\ell\theta}A(e^{i\theta})\big]
                 +O_{L^1}\big(\ell(5/32)^\ell\big).                    \tag{2}
\]
In particular the exponential scale \(2^{-u}\) in (1) is attained, with \(u=2\ell\) the exact first dissociated length in these examples. More precisely,
\[
 4^\ell\int |f_y-P|\,d\mu\ \longrightarrow\
                      \frac4\pi \int |A(e^{i\theta})|\,d\mu>0.          \tag{3}
\]

Here \([\mathbb Q(\alpha):\mathbb Q(\phi)]=\ell\). For the first square root, \(\phi\) has a negative real conjugate, so it is not a square. Inductively \(T^{2^j}-\phi\) is irreducible over \(\mathbb Q(\phi)\), and its positive root has a negative real conjugate over this field. It cannot be a square in the real number field generated by that root, giving the next quadratic extension. Hence the minimal polynomial over \(\mathbb Q\) is \(T^{2\ell}-T^\ell-1\), and \(M(\alpha)=\phi\). The \(1,\alpha,\ldots,\alpha^{\ell-1}\) coordinates are independent over \(\mathbb Q(\phi)\). For each fixed \(\ell\) choose \(p\) split completely in a Galois closure by Chebotarev. Primes in \((X,2X]\) with any reducing root of order at most \(p^{1/3}\) divide the product of the norms of \(\alpha^j-1\) for \(j\le (2X)^{1/3}\). Its log is \(O_\alpha(X^{2/3})\) by the product over conjugates, so these primes have zero relative density. This allows diagonal choice with the required width margin. At every prime as in the statement, signed equalities through width \(3\ell\) lift exactly because a nonzero norm is at most \((3\ell)^{2\ell}\phi^{3\ell}<p\).

In each independent coordinate the first two powers of \(\phi\) are dissociated. Upon adding its third site the sole extra pair of words is \(001,110\) in ascending power order, by \(\phi^2=\phi+1\). The length-three fair collision probability is \(5/32\). It follows that \(c_j=2^{-j}\) for \(j\le2\ell\) and
\[
                   c_{2\ell+h}=4^{-\ell}(5/8)^h,
                                      \qquad 0\le h\le\ell.
\]
The next site after \(2\ell\) indeed causes a collision. The explicit term in (2) supplies exactly the Fourier differences \(c_j-2^{-j}\) through \(3\ell\). For all large \(\ell\), the proposed approximant \(G=P+2\,4^{-\ell}\operatorname{Re}(e^{2i\ell\theta}A(e^{i\theta}))\) is positive and uniformly bounded since \(P\ge1/3\) and \(A\) is bounded. Its mass is one. For \(j>3\ell\) its coefficients are \(4^{-\ell}(5/8)^{j-2\ell}\), a nonnegative decreasing sequence with initial value at most \((5/32)^\ell\). The actual positive-frequency coefficients after \(3\ell\) decrease from at most the same bound. Their low-frequency correction is \(-1/p\), with \(1/p\le(5/32)^\ell\). Applying the same negative-part proof as in (1) to \(f_y-G\) gives (2).

For (3), approximate \(A(e^{i\theta})\) uniformly by a step function on finitely many intervals. On each interval the normalized integral of \(|\operatorname{Re}(e^{2i\ell\theta}a)|\) tends to its interval length times \(2|a|/\pi\) in normalized units. Passing to the limit in the approximation gives the stated positive constant because \(A(e^{i\theta})\) never vanishes. The density convergence controls fixed fractions of the mass. The coefficient at the full width still depends on cancellations at that particular frequency.

The calculation has a version for Lehmer's Salem unit itself. More generally, let \(\beta\) be any fixed nontorsion algebraic unit with a first binary collision upon adding site \(u_0+1\). Take \(\ell\to\infty\) through primes and \(\alpha^\ell=\beta\). At all sufficiently large prime \(\ell\) this has full relative degree \(\ell\). Indeed if its root has degree \(e<\ell\), the relative norm raised to the \(\ell\)-th power is \(\beta^e\). Bézout would give an \(\ell\)-th root of \(\beta\) in \(\mathbb Q(\beta)\). Such roots have height \(h(\beta)/\ell\) and bounded degree, so Northcott finiteness excludes infinitely many \(\ell\). Choose high-order reducing primes as above with \(\ell\ln(2\ell)=o(\ln p)\). The norm bound for exact transfer at \((u_0+1)\ell\) has log \(O_\beta(\ell\ln(2\ell))\). Put
\[
        b_0=2^{-u_0},\qquad a=\frac{c_{u_0+1}(\beta)}{b_0},\qquad
        A_a(w)=\frac1{1-aw}-\frac1{1-w/2}.
\]
In fact \(a=(1+|S_{u_0}(\beta)\cap(S_{u_0}(\beta)+\beta^{u_0})|/2^{u_0})/2\), by splitting on the last bit and the freeness of the prefix. Hence \(1/2<a<1\) since a nonempty finite set of algebraic numbers cannot equal its translate by a nonzero one. The same independent-coordinate argument now gives \(c_{u_0\ell+j}=b_0^\ell a^j\) for \(0\le j\le\ell\), and thus
\[
        f_y-P=2b_0^\ell\operatorname{Re}
                 [e^{iu_0\ell\theta}A_a(e^{i\theta})]
                   +O_{L^1,\beta}\big(\ell(b_0 a)^\ell\big).
\]
The leading \(L^1\) coefficient is \((4/\pi)\int|A_a(e^{i\theta})|\,d\mu\), after division by \(b_0^\ell\).

For Lehmer's root \(\tau\), its monic degree-ten minimal polynomial has coefficients in \(\{-1,0,1\}\) and nine nonzero coefficients. Thus \(u_0=10\), and up to sign that polynomial gives the only nontrivial signed difference at width eleven. The fair collision multiplier there over the free value \(2^{-11}\) is \(1+2^{1-9}=257/256\), so the explicit profile uses \(b_0=2^{-10}\) and \(a=257/512\). The minimal return at the first width and the sparsest return across all widths can have different weights. At this same root the latter has weight five. [Shortest five-term returns](the-first-zeros-of-the-even-return-polynomial-at-high-order-multipliers.md)

## Uniform boundary derivatives at high order

At \(\mathrm{ord}_p(y)>p^{1/3}\) the archived prefix and multiple-width return estimates give, for every fixed nonnegative integer \(k\),
\[
            \|f_y-P\|_{C^k}\ll_k
                     2^{-u}\bigl(2+u\bigr)^{2(k+1)}.                   \tag{5}
\]
The polynomial factor can be reduced by powers of \(\ln(2+u)\) as below. This also upgrades the explicit radical profiles to every fixed \(C^k\) norm with exponentially smaller remainders. In particular at zero angle, for Lehmer's unit and the full prime radicals in the preceding construction,
\[
                  f_y(0)=3+\frac4{255}\,2^{-10\ell}
                                       +o(2^{-10\ell}).                 \tag{6}
\]

For detail put \(N=\lceil\log_2p\rceil\). The all-prime mask estimate on \(j\) consecutive positions gives \(a_j\le \exp[-c\sqrt j\ln(2j)]\) for \(1\le j\le N\). Its order condition holds for the present bases. The centered all-multiples estimate gives \(a_{hN}\le C a_N\exp[-c\sqrt h/(\ln(2h))^{3/2}]\) for \(h\ge2\). Its version with \(\varphi(\mathrm{ord}_p y)\ge3\ln p/\ln\ln p\) applies since \(\varphi(t)\ge\sqrt{t/2}\). Both estimates concern the same ordinary collision coefficients. Summing blocks with monotonicity gives \(\sum_{j\ge N} j^k a_j\ll_k N^{k+1}a_N\). [All-prime mask bound](a-span-independent-fair-entropy-bound-for-sparse-power-masks.md) · [Centered returns at multiples of the natural width and the totient order range](../../solved-conjectures/research/lehmer-mahler-measure/how-fast-centered-binary-returns-fall-at-multiples-of-the-original-width.md)

In particular take any \(1\le U\le N\), \(b=a_U>0\), and \(\Lambda=\ln(1/b)\). With absolute constants,
\[
     \sum_{j\ge U} j^k a_j
            \ll_k b \left(2+\frac{1+\Lambda}{\ln(2+\Lambda)}
                              \right)^{2(k+1)} .                       \tag{7}
\]
Choose \(L=C(2+(1+\Lambda)/\ln(2+\Lambda))^2\) so that \(c\sqrt L\ln(2L)\ge2\Lambda\), increasing \(C\) absolutely to cover bounded values. Up to \(L\) use \(a_j\le b\) for \(j\ge U\). Between \(L\) and \(N\) retain half of the stretched-exponential prefix bound to make its weighted sum \(O_k(b)\). If \(N>L\) the same half-exponent estimate gives \(N^{k+1}a_N\ll_k b\). If \(N\le L\) monotonicity gives \(N^{k+1}a_N\le L^{k+1}b\). This proves (7), absorbing the finite small primes. With an exactly dissociated prefix \(b=2^{-u}-1/p\) lies between \(1/(2^u(2^u+1))\) and \(2^{-u}\), using \(p>2^u\). Apply (7) to the true tail. The geometric reference tail and the low-frequency stationary correction satisfy the same bound by direct summation. Absolute weighted Fourier convergence proves (5).

For the radical formula take \(U=(u_0+1)\ell\). The high-order hypothesis and the chosen size of \(p\) give \(a_U=(b_0 a)^\ell-1/p\sim(b_0 a)^\ell\). The low-frequency correction in \(C^k\) costs \(O_k(\ell^{k+1}/p)\), negligible here. Above \(U\) the explicit reference coefficients form a geometric tail \(O_{\beta,k}(\ell^k(b_0a)^\ell)\) after weighting. Equation (7) bounds the actual weighted tail by \(O_{\beta,k}(\ell^{2k+2}(b_0a)^\ell)\), which is \(o(b_0^\ell)\) for each fixed \(k\). At zero angle \(P(0)=3\), and at Lehmer's unit \(2A_{257/512}(1)=2(512/255-2)=4/255\), giving (6).

For example the maximally growing base \(y=2\) has \(u=\lfloor\log_2p\rfloor\) because its sums range from zero to \(2^u-1<p\). All but a zero-density set of primes have \(\mathrm{ord}_p(2)>p^{1/3}\), by the elementary product argument above with \(2^j-1\). Thus on these primes its density tends to \(P\) in every fixed \(C^k\) norm. If the Mahler gap fails, a family of nontorsion units of measure tending to one also produces high-order slow reductions with the very same \(C^\infty\) limit. For each fixed unit choose sufficiently large splitting primes of high order, and use its volume bound \(O_\beta(n^{O_\beta(1)}M(\beta)^n)\) and \(M(\beta)<2\) for exact transfer at the required width. Their degrees tend to infinity by fixed-degree finiteness, so the free prefixes tend to infinity as well. In this sense even the entire limiting smooth angular profile is compatible with both full binary growth and hypothetical failure of the gap. The moving Fourier frequency in the original criterion is essential.

The convergence can also be arbitrarily slow as a function of the prime on an explicitly fast family. Given any positive \(\epsilon(p)\to0\), take the full prime radicals of Lehmer's unit above, choosing \(p\) so large at each \(\ell\) that \(\epsilon(p)=o(2^{-10\ell})\) along the sequence and \(\ell\ln(2n)=o(n)\), \(n=\lfloor\log_2p\rfloor\). Full binary transfer through width \(n\) holds here by \(n^{10\ell}\tau^n<p\) for all sufficiently large members. Within each of the \(\ell\) independent native coordinates keep every fifth power of \(\tau\), since \(\tau^5>2\). Together these give at least \(n/5\) jointly dissociated sites. The ordinary collision is at most \(2^{-n/5}\), while (6) makes \(f_y(0)-3\) larger than \(\epsilon(p)\) by a factor tending to infinity. This occurs with \(u=10\ell\to\infty\). A rate of smooth-profile convergence given in terms of \(p\) alone cannot certify slow full-word growth even on generators with diverging free prefixes.
