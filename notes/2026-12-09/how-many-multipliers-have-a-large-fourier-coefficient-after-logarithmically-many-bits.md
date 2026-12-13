# How many multipliers have a large Fourier coefficient after logarithmically many bits

For an odd prime \(p\), put \(n=\lceil\log _2p\rceil\). Let \(\mu_{j,x}\) be the law of the sum of independent fair bits times \(1,x,\ldots,x^{j-1}\) in \(\mathbb F_p\), for \(x\ne0\). Use \(F_{j,x}(h)=|\widehat\mu_{j,x}(h)|^2\), with the unnormalized Fourier transform, and \(c_j(x)=\sum_t\mu_{j,x}(t)^2\).

## One frequency and the whole endpoint law

For every sufficiently large \(p\), at most
\[
             p\exp(-c\sqrt n\ln n)
\]
multipliers have \(\max_{h\ne0}F_{4n,x}(h)>n^{-1/8}\), with an absolute \(c>0\). More generally, at any \(M\) with \(\ln n\le M\le c'\sqrt n\ln n\), outside at most \(Cpn e^{-M}\) multipliers the actual pointwise mixing error is at most \(n^{-A}\) by the common time
\[
            J\le C n(1+A+M/\ln n),\qquad A\ge0.                         \tag{1}
\]
The constants are absolute. For example, \(M=\ln n\ln\ln n\) gives \(O_A(n\ln\ln n)\) steps and a smaller exceptional count than \(p/n^D\) for every fixed \(D\). At a fixed multiple of \(n\), the stretched-exponential estimate above measures the largest Fourier coefficient. The known total-mass estimate at such a time has a polynomial saving in \(n\). [Pointwise mixing from one collision measurement](from-one-fair-collision-bound-to-logarithmic-pointwise-mixing.md) · [Signed-shift amplification at a fixed energy](when-every-nonzero-frequency-has-large-energy-at-a-slow-binary-multiplier.md)

Put \(d=\lfloor n/10\rfloor\), \(w=3n\), \(r=\lfloor\sqrt n\rfloor\). Outside at most \(d3^d\) multipliers the first \(d\) powers are dissociated, since each nonzero signed polynomial there has at most \(d-1\) roots. Take \(f(u)=1-\tfrac12\sin^2\pi u\), and \(Z_x=\sum_h\prod_{j<w}f(hx^j/p)\). The Fourier coefficients of \(f\) give a digit equal to \(0\) with probability \(3/4\) and to each of \(\pm1\) with probability \(1/8\). Counting roots of each nonzero digit polynomial gives
\[
            \sum_{x\ne0}Z_x\le p\{(p-1)(3/4)^w+w\}=O(pn).
\]
In fact \(2(3/4)^3<1\). For a nonzero \(h\) with \(F_{4n,x}(h)>n^{-1/8}\), its centered phases \(v_i\) through width \(4n\) satisfy \(\pi^2\sum_i v_i^2<\ln(n)/8\) by \(-\ln\cos^2\pi u\ge\pi^2u^2\) on the centered interval. Orient all \(d\) sites by independent fair signs. For every orientation the frequencies \(h\sum_{i\in I}\epsilon_i x^i\) indexed by \(r\)-subsets \(I\) are pairwise distinct by dissociation. Since \(-\ln f(t)\le\sin^2\pi t\le\pi^2 t^2\) on the real line, the expected negative log of the soft product at that frequency is at most \(r\ln(n)/8\). Cross terms vanish under the signs, and every shifted \(w\)-window fits. Jensen and summation now give
\[
        Z_x\ge {d\choose r}n^{-r/8}\ge\exp(c_0\sqrt n\ln n).
\]
Markov proves the claimed count, including the discarded \(d3^d\). The threshold can be varied. For every fixed \(0<a<1\), take \(r=\lfloor c_1 n^{1-a}\rfloor\) with sufficiently small absolute \(c_1\). The same proof bounds the number with \(\max_{h\ne0}F_{4n,x}(h)>n^{-a}\) by \(O(pn\exp(-c_2 n^{1-a}))\), once \(p\) is sufficiently large in terms of \(a\).

For (1), the ordinary root mean \(\sum_x c_n(x)\le n\) discards at most \(pn e^{-M}\) marks with \(p c_n(x)>e^M\). The soft exception is absorbed by decreasing \(c'\). Cauchy–Schwarz on two consecutive \(n\)-blocks bounds the sum of absolute Fourier coefficients through \(2n\) by \(p c_n(x)\). Every following \(4n\)-block costs a factor \(n^{-1/16}\) on every nonzero frequency, because dilation permutes these frequencies. Taking \(\lceil16(A+M/\ln n)\rceil\) such blocks and applying Fourier inversion proves (1). This argument charges \(\ln(p c_n)\) explicitly, which accounts for the time dependence on \(M\).

Summing all subset sizes gives the uniform distribution bound
\[
 \#\{x:\max_{h\ne0} F_{4n,x}(h)\ge\lambda\}
 \le d3^d+Cpn(1+\lambda)^{-d},\qquad 0<\lambda\le1.                 \tag{3}
\]
Indeed for any such \(h\) and any \(I\subset[0,d)\), the expected negative log of the soft product at its signed frequency is at most \(-|I|\ln F_{4n,x}(h)\). One common orientation makes the frequencies of different subsets distinct, including the empty subset at zero; in fact every orientation does. Jensen and summation give \(Z_x\ge(1+F_{4n,x}(h))^d\). In particular the exceptional count at \(\lambda=n^{-1/8}\) improves to \(O(pn\exp(-c n^{7/8}))\).

For \(\ln n\le M\le c_3n\), discard \(O(pn e^{-M})\) marks using (3) with \(\lambda=C_3 M/n\) and the ordinary collision mean as in (1). Choose \(C_3\) sufficiently large, then \(c_3\) sufficiently small that \(d3^d\) is absorbed and \(\ln(1/\lambda)\ge\frac12\ln(n/M)\). Each subsequent block now pays \(\sqrt{\lambda}\). Thus with the same exceptional count the uniform pointwise estimate holds by
\[
              J\ll n\left[1+
                       \frac{A\ln n+M}{\ln(n/M)}\right].              \tag{4}
\]

## How many projective changes preserve slow growth near a specified high-order mark

Let \(\rho>1\) be the real root of \(T^3-T-1\). Of all \(f\in\mathrm{PGL}_2(\mathbb Q)\), exactly eight send \(\rho\) to a number at which two different binary words of some common length agree:
\[
         \pm T,\quad\pm1/T,\quad\pm(T+1)/T,\quad\pm T/(T+1).           \tag{2}
\]
Requiring this property at both \(\rho\) and \(-\rho\) leaves the first four maps. All four preserve every fair collision probability at every nonzero multiplier in odd characteristic by reversal and by complementing the odd bits.

Indeed evaluation on rational projective maps is injective at any cubic element, by cross multiplication. Every point \(f(\rho)\) again generates the cubic field. If it has a signed return it is a unit and its real absolute value lies strictly between \(1/2\) and \(2\), by the finite geometric-series bound for the signed polynomial and its reversal. The field \(\mathbb Q(\rho)\) has one real place and one complex pair, so its unit group is \(\{\pm \xi^j:j\in\mathbb Z\}\), with positive real generator \(\xi>1\). Such a generator is cubic, its conjugate pair has modulus \(\xi^{-1/2}\), and its Mahler measure is \(\xi\). An odd-degree irreducible cubic unit is nonreciprocal, so Smyth's lower bound implies \(\xi\ge\rho\). Hence \(\xi=\rho\). Since \(\rho^2<2<\rho^3\), only the exponents \(\pm1,\pm2\) qualify. Conversely, the native support of a word of length \(j\) at each of these four powers has size \(O_\rho(\rho^{2j})\). For the positive powers bound the expanding real coordinate by a geometric series and the two contracting coordinates by constants in the embedded lattice \(\mathbb Z[\rho]\). Reversal and alternating-bit complementation cover inverses and signs. The support is smaller than \(2^j\) at large \(j\). Now \(\rho^2=(\rho+1)/\rho\), whereas \(|(1-\rho)/(-\rho)|<1/2\). This gives (2) and the two-input assertion. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

Here is a finite-prime comparison for a growing family at a common mark. Fix \(D>0\). On a positive proportion of primes in every sufficiently large dyad there is a root \(z\) of the plastic cubic such that \(\pm z\) have order \(>\sqrt p\) and
\[
      |S_n(\pm z)|\ll_\rho \rho^n .
\]
At each such prime, for every rational projective map of primitive coefficient height at most \(n^D\) outside the first four in (2), at least one of \(f(z),f(-z)\) has \(|S_n|\ge p/n^{C_D}\) and satisfies (1)'s pointwise accuracy \(n^{-A}\) at \(O_{A,D}(n)\) sites. Outside all eight maps for \(\rho\), the plus input alone has these conclusions. All these transformed marks also have order \(>\sqrt p\). Thus an arbitrarily large polynomial-height projective menu supplies no further symmetry shared by these two slow marks.

To check the uniformity, take the primes split in the normal closure of \(\mathbb Q(\rho)\), a positive dyadic fraction by Chebotarev. On the dyad \(X<p\le2X\) include every relevant map at the larger of the two possible \(n\)'s. Write \(f(T)=A(T)/B(T)\) with integral linear forms, \(\alpha=\pm\rho\), and \(H_0\) for their maximum coefficient size. The nonzero numerator and denominator at \(\alpha\) have norm \(O_\rho((2H_0)^3)\), so reduction at every prime over \(p\) is defined and nonzero. The determinant of the matrix stays nonzero modulo \(p\) as well. Distinct maps give distinct outputs at one input whenever \(p>C_\rho H_0^6\), by taking the norm of the nonzero cross-multiplied quadratic.

For a tested input with no native signed return, each nonzero difference word \(W\) of width \(n\) gives a nonzero algebraic integer \(B(\alpha)^{n-1}W(f(\alpha))\). Its absolute norm has logarithm \(O_\rho(n\ln(2H_0)+\ln n)\), so it charges at most \(O_\rho(\ln(2H_0))\) dyadic primes. A fixed prime has at most three base roots. Average over the actual fair difference word, sum over signs, widths and \(O(n^{4D})\) maps, and divide by the dyadic prime count \(\asymp X/\ln X\). The mean total of all excesses \(c_n(f(\pm z))-2^{-n}\) on the tested pairs is \(O_D(n^{4D+1}\ln(2n)/X)\). Markov gives the simultaneous \(p c_n\le n^{C_D}\) outside a vanishing relative fraction. Cauchy–Schwarz and the one-collision mixing theorem give the support and time asserted above.

For the order assertion, every transformed native value is a cubic nontorsion number, since the cubic has a real place and the map is invertible. For \(j\le Y=\sqrt X/(\ln X)^{4D+4}\), the nonzero algebraic integers \(A(\alpha)^j-B(\alpha)^j\) have log absolute norm \(O_\rho(j\ln(2H_0))\). Summing over maps, signs and \(j\) removes \(o(X/\ln X)\) dyadic primes. This includes the identity for the two initial marks. Ford's bound for shifted primes with a divisor in \((Y,\sqrt{2X}]\) removes \(o(X/\ln X)\) more, uniformly in the maps. [The shifted-prime divisor estimate used here](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md) · [Mixing from the measured collision](from-one-fair-collision-bound-to-logarithmic-pointwise-mixing.md)

The same norm calculation gives a power-size neighborhood at a smaller support threshold. Fix \(0<\kappa<1/6\) and \(\varepsilon>0\). On a positive proportion of each large dyad, every projective map of height at most \(p^\kappa\) outside the eight in (2) has
\[
                  |S_n(f(z))|\ge p^{1-4\kappa-\varepsilon}.
\]
The neighborhood at one \(z\) contains \(\asymp_\kappa p^{4\kappa}\) distinct ordinary residues: count primitive nonsingular integral matrices up to sign in the coefficient box, and use the quadratic norm bound above for injectivity. The sum of the mean excesses is now \(O_\kappa(X^{4\kappa-1}(\ln X)^2)\), so the probability of violating the claimed support bound tends to zero. In this larger neighborhood only the order of the base inputs is asserted. The joint sign test also works with this support threshold.
