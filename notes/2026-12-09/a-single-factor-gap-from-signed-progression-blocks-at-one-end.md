# A single-factor gap from signed progression blocks at one end

Let \(W\) be a nonzero signed polynomial, normalized to constant coefficient \(1\) after removing its initial monomial and choosing a sign. Let \(P\mid W\) be the minimal polynomial of a nontorsion unit of degree \(d\), and put \(H=\ln M(P)\). Either orientation of the word can be used. Fix a block length \(b\ge1\) and write
\[
 W(z)=U(z)+\sum_{j\ge1}z^{jb}V_j(z),\qquad \deg U,\deg V_j<b
\]
with empty blocks allowed. A progression block of rank at most \(r\) is a polynomial of the form
\[
 \pm z^v \prod_{\nu=1}^{k}
   (1+\epsilon_\nu z^{u_\nu}+\cdots+(\epsilon_\nu z^{u_\nu})^{m_\nu-1}),
 \qquad k\le r,\quad u_\nu,m_\nu\ge1,\quad v\ge0,\quad
 \epsilon_\nu\in\{-1,1\}.
\]
On a proper progression of subset exponents these are exactly the signs obtained by multiplying the coordinate signs and an overall sign. The estimates also hold when several terms combine at one exponent.

Suppose \(U\) is a single such block and \(V_j\) is a sum of \(M_j\) such blocks for each \(j\ge1\). Take \(r\ge1\) and define
\[
        \mathcal M=\max\!\left(1,\sum_{j\ge1}e^{-2(j-1)}M_j\right).
\]
With an absolute constant \(C\), every marked factor satisfies
\[
 \frac b d(1-3H)_+^2
       \le C r H\left[1+\ln^+\!\left(\frac{C r\sqrt{\mathcal M}}{H}\right)\right].
                                                                         \tag{1}
\]
In particular \(b\ge a d\), \(r\le r_0\) and \(\sup_j M_j\le M_0\) give a positive Mahler gap depending only on \(a,r_0,M_0\). The total number of occupied sites, the width relative to \(d\), and the other irreducible factors are unrestricted. The leading block can contain arbitrarily many sites; for example it can be any single constant-sign or alternating run. Subsequent blocks may contain any bounded number of such runs. This applies in particular to a shortest binary difference.

## Circle estimates

Use normalized circle averages at \(z=e^{-t+i\theta}\), \(t>0\), and write \(s=1/(4r)\). For \(0\le\rho\le1\) and each positive integer \(u\),
\[
  \int |1-\rho e^{iu\theta}|^{-1/2}\,\frac{d\theta}{2\pi}\le2 .
\]
Rotation invariance removes \(u\); the denominator before the power is at least \(|\sin\theta|\), and integration on four quadrants gives the bound. A geometric sum is a quotient of two such binomials with moduli parameters at most one. Bound the numerator by two and apply Hölder across the at most \(r\) denominators. As \(2sr\le1/2\), this gives an absolute upper bound, say four, on \(\int|Q|^{2s}\) for every progression block \(Q\), even with a monomial translate. The same argument bounds \(\int|U|^{-2s}\le4\) after exchanging numerators and denominators. Here \(U(0)=1\) excludes a monomial translate. Every zero of \(U\) is on the unit circle, so \(\int\ln|U|=0\).

Put \(V=W-U\). Since \(2s\le1\), for \(t\ge1/(sb)\) we have
\[
 \int |V|^{2s}\le4\sum_{j\ge1}M_j e^{-2sjbt}
                    \le4\mathcal M e^{-2sbt}.
\]
Using \(\ln(1+y)\le y^s/s\), Cauchy–Schwarz and the preceding negative moment,
\[
    \int\ln|W|\le \frac1s\int |V/U|^s
                       \le (4/s)\sqrt{\mathcal M}\,e^{-sbt}.            \tag{2}
\]
These estimates allow overlaps in any chosen representation of the later blocks.

For a unit factor \(P\), define \(J_P^-(t)=\sum_{\sigma}(-\ln|\sigma\alpha|-t)_+\), where \(\alpha\) is one root. Jensen's formula and the unit constant coefficient of \(W\) give
\(0\le J_P^-(t)\le\int\ln|W(e^{-t+i\theta})|\,d\theta/(2\pi)\). Also \(J_P^-(t)\le H\) since \(\alpha\) is a unit. Integrate \(H\) through \(t=1/(sb)\) and the minimum of \(H\) and (2) thereafter. This gives
\[
 \sum_\sigma((-\ln|\sigma\alpha|)_+)^2
 =2\int_0^\infty J_P^-(t)\,dt
 \le \frac{2H}{sb}\left[2+\ln^+\!\frac{4\sqrt{\mathcal M}}{sH}\right].
\]
The one-sided quadratic Mahler inequality applied to \(\alpha^{-1}\) bounds \(10d\) times its left side below by \((1-3H)_+^2\), which proves (1). Reversal exchanges the roles of the two ends. The earlier sparse-end estimate handles a bounded total number of terms by controlling fractional moments of the leading block. Here both moment estimates are uniform in the geometric side lengths, and the physical block shifts keep the entire tail summable. [One-sided quadratic inequality](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Earlier sparse leading-block Jensen comparison](../../solved-conjectures/research/lehmer-mahler-measure/a-jensen-bound-for-small-factors-and-separated-leading-terms.md#leading-blocks-with-more-terms)

## What unsigned support alone can guarantee

Even an actual shortest signed return supported on one full interval need not have a bounded positive fractional circle moment. To see this, start with \(R_0=S_0=1\) and form the Rudin–Shapiro polynomials
\[
 R_{k+1}=R_k+z^{2^k}S_k,\qquad S_{k+1}=R_k-z^{2^k}S_k.
\]
For \(n=2^k\ge4\) the \(n\) coefficients of \(R_k\) are signs and \(\|R_k\|_\infty\le\sqrt{2n}\) on the unit circle, by the identity for \(|R_{k+1}|^2+|S_{k+1}|^2\). Flip one nonleading sign if needed to obtain \(F(1)\equiv2\bmod4\), and normalize its leading sign. Then \(F(T+1)\equiv T^{n-1}\bmod2\), since \(F(T)\equiv(1+T)^{n-1}\bmod2\). Eisenstein at two makes \(F\) irreducible. Its roots are units and are nontorsion since its degree is odd and greater than one. At any root \(F\) itself is a shortest signed return by degree. On \(|z|=e^{-1/n}\), Parseval gives \(\int|F|^2\ge ne^{-2}\), and maximum modulus gives \(\|F\|_\infty\le\sqrt{2n}+2\). Thus for every fixed \(0<u\le2\),
\[
                  \int |F|^u\gg_u n^{u/2}.
\]
This family obstructs extending the circle-moment argument solely from additive structure of the unsigned support. The example makes no assertion that its own Mahler measures approach one.
