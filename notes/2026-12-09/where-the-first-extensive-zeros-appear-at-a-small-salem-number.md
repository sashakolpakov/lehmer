# Where the first extensive zeros appear at a small Salem number

For a positive real number \(\alpha=e^h>1\), let \(Z_n(z)\) sum \(z^{|\operatorname{supp}W|}\) over signed words \(W\) on positions \(0,\ldots,n-1\) such that \(W(\alpha)=0\), including the empty word. Let \(P_n(z)=(Z_n(z)+Z_n(-z))/2\). This polynomial counts returns of even weight. The following estimate uses only the real value of \(\alpha\) for its upper bound. A Salem number supplies the matching lower bound and the interpretation at primes.

For a fixed \(C>0\), as \(h\downarrow0\) put \(B=\tfrac12\ln(1/h)\). With constants uniform for \(C\) on any compact subinterval of \((0,\infty)\), one has
\[
  \frac{\ln Z_n(Ch)}{nh}
  \le (2C-1)_+ + O\!\left(\frac{\ln(2+B)}B +\frac B{nh}+h\right).       \tag{1}
\]
For a Salem number of degree \(d\), both this quantity and \(\ln P_n(Ch)/(nh)\) differ from \((2C-1)_+\) by at most
\[
 \Delta=K\left(\frac{\ln(2+B)}B+\frac B{nh}
                    +\frac{d\ln(2n)}{nh}+h\right),                       \tag{2}
\]
where \(K\) depends only on that compact parameter interval. In particular at every fixed \(0<c<1/2\) the number of zeros in \(|z|\le ch\) is \(o(nh)\) whenever \(\Delta\to0\). On an annulus between two fixed distinct positive multiples of \(h\) below \(h/2\), the fraction of the reference count missing tends to one. The reference uses \(nF(s)\) for a disk of radius \(s\), with \(F(s)=(2/\pi)\arctan(2s)\). This inner conclusion uses only (1) and requires no degree error.

At \(h/2\) there are zeros on the original complex plane. If \(h\to0\), \(\epsilon\to0\) and \(\Delta=o(\epsilon)\), then at each of \(+h/2,-h/2\) the following count holds with multiplicities,
\[
  \#\{\rho:P_n(\rho)=0,\ |\rho\mp h/2|\le\epsilon h\}
       =\left(\frac2\pi+o(1)\right)nh\epsilon.                           \tag{3}
\]
The rescaled zero measure divided by \(nh\epsilon\) converges on compact sets to length measure on the imaginary axis divided by \(\pi\). These are extensive counts on the indicated scales. Isolated zeros can occur nearer the origin. [Reference disk count, (11)](the-residue-classes-of-occupied-sites-in-a-fair-binary-collision.md#counting-zeros-in-an-annulus-with-a-sharp-boundary) · [Smaller zero-free disks and individual first roots](the-first-zeros-of-the-even-return-polynomial-at-high-order-multipliers.md)

## The block estimate at one real embedding

Let \(t=Ch\) and take independent signed digits with probabilities proportional to \(1,t,t\) for \(0,1,-1\). The probability of a zero sum equals \(Z_n(t)/(1+2t)^n\). Multiplication by \(\alpha^{-n}\) and reindexing permit the powers \(e^{-jh}\), \(1\le j\le n\). Take \(m=\lceil B/h\rceil\), \(A=e^{mh}\) and \(S=\sum_{j=1}^m \xi_j e^{-jh}\). Write \(\nu=\min(2C,1)\). Uniformly over all intervals \(I=[v,v+A^{-1}]\),
\[
                     \Pr(S\in I)\le K_1(1+B)e^{-|v|}A^{-\nu}.          \tag{4}
\]
To prove this, for \(\sigma=\pm1\) and \(|u|\le A\), the logarithm of the modulus of the tilted characteristic function is at most
\[
 2Ch\sum_{j=1}^m\{\cosh(e^{-jh})\cos(ue^{-jh})-1\}+O_C(mh^2).
\]
This follows from expanding each \(\ln|1+2t\cosh((\sigma+iu)e^{-jh})|\) around one, with uniform error since \(\cosh(1)\) bounds the modulus of the inner hyperbolic cosine. Replacing the first hyperbolic cosine in the sum by one costs \(O_C(1)\), since \(\cosh(v)-1=O(v^2)\) for \(0\le v\le1\). The error in replacing the remaining \(h\)-sum by the integral on \([0,mh]\) is at most \(h|u|\int_0^{mh} e^{-s}ds\le hA\), by total variation. For \(1\le |u|\le A\),
\[
 \int_{1/A}^1(1-\cos(uv))\frac{dv}{v}\ge \ln |u|-O(1)
\]
by integrating on \(1\le |u|v\le |u|\), since the integrals of \(\cos w/w\) there are uniformly bounded. As \(hA+mh^2=O(1)\), this proves
\(\left|\mathbb E e^{(\sigma+iu)S}\right|\le K_2(1+|u|)^{-2C}\).
For the positive finite measure \(e^{\sigma v}\Pr(S\in dv)\), the mass of any interval of length \(A^{-1}\) is at most \(K A^{-1}\int_{-A}^A|\mathbb E e^{(\sigma+iu)S}|du\). Indeed a translated, rescaled squared sinc function is bounded below on the interval, has Fourier support in \([-A,A]\) and Fourier supremum \(O(A^{-1})\). The integral bound is \(O((1+B)A^{-\nu})\) after division by \(A\), uniformly including \(2C=1\). Taking the sign of \(v\) for the tilt gives (4).

Take \(f(v)=(1+|v|)^{-2}\) and let \(Kf(x)=\mathbb E f(A(x-S))\). Splitting the real line into intervals with left endpoints \(x+l/A\) gives
\[
 Kf(x)\le K_3(1+B)A^{-\nu}\sum_{l\in\mathbb Z}
            \frac{e^{-|x+l/A|}}{(1+|l|)^2}
          \le K_4(1+B)A^{-\nu}f(x).
\]
For \(|x|>1\) the terms with \(|l|\le A|x|/2\) cost \(O(e^{-|x|/2})\). For the rest, the denominator is \(\gg A^2 x^2\) and \(\sum_l e^{-|x+l/A|}=O(A)\). When \(|x|\le1\) summability suffices.

Write \(k=\lfloor n/m\rfloor\). Iterating the positive operator \(k\) times bounds every individual point probability of the first \(km\) digit sum by \([K_4(1+B)A^{-\nu}]^k\). Indeed the iterated potential is the expectation of \(f(A^k(x-\sum_{i=0}^{k-1}A^{-i}S_i))\) with independent block sums \(S_i\), and \(f(0)=1\). Conditioning on the remaining digits retains that upper bound. Since \(kmh\ge nh-(B+h)\) and \(k\le nh/B\), taking logarithms proves (1).

## Matching pressure and original prime widths

The lower bound is elementary. The even target records the sum in the order \(\mathbb Z[\alpha]\) and the number of occupied input bits modulo two. For \(0\le t\le1/2\) the symmetric one-site ternary characteristic factor \((1+2t\Re\chi)/(1+2t)\) decreases to the nonnegative fair-difference factor at \(t=1/2\). Fourier inversion for the augmented target gives \(P_n(t)/(1+2t)^n\ge e^{-E_*}\), where \(E_*\) is its fair collision entropy. Also \(P_n(t)\ge1\). At a Salem number the original binary support has at most \((K_5 n)^d e^{(n-1)h}\) elements. In each embedding the sum is bounded by \(n\max(1,|\alpha_i|)^{n-1}\); partition its real and complex coordinate boxes into cells of side \(1/2\). Two distinct algebraic integers in a cell would have a nonzero integer norm of modulus less than one. Counting these cells and the two parities gives \(E_*\le nh+d\ln(K_6 n)+\ln2\). These bounds prove (2).

At every prime reduction \(x\) let \(n=\lceil\log_2 p\rceil\). Whenever \(d\ln n+(n-1)h<\ln p\), all the signed returns there lift to \(\alpha\), by applying the nonzero integer norm bound \(n^d e^{(n-1)h}<p\). Every coefficient of \(Z_n\) and \(P_n\) then agrees. In particular (1)–(3) apply to such actual prime words. For a moving Salem family the condition \(d\ln(2n)=o(nh)\) and \(h\downarrow0\) ensures faithfulness. One may instead let \(p\to\infty\) first at each fixed source with \(h<\ln2\). Such a source has a high-order reduction on a positive lower proportion of each sufficiently large prime dyad, with the proportion allowed to depend on the source. The scarcity conclusion at \(c<1/2\) needs only faithfulness, \(h\to0\) and \(nh/B\to\infty\). A sequence of Salem numbers tending to one would be required for the small-\(h\) Salem limits. The real block estimate (1) is unconditional. [High-order reductions](which-primitive-templates-can-carry-the-required-growth-at-a-small-unit.md#removing-templates-supported-in-a-single-stride)

## The local zero measure

Jensen's formula at \(c'h\), \(c<c'<1/2\), bounds the count in \(|z|\le ch\) by \(\ln P_n(c'h)/\ln(c'/c)\). This gives the inner estimate from (1), including the annular comparison since \(F(r)\sim4r/\pi\) at zero.

For the positive center set \(u_n(w)=\ln|P_n(h(1/2+\epsilon w))|/(nh\epsilon)\). On every fixed compact set its positive-coefficient radial upper bound from (2) is \(2(\Re w)_++o(1)\), using \(|1/2+\epsilon w|=1/2+\epsilon\Re w+O(\epsilon^2|w|^2)\). At the real points \(w=-1,+1\), (2) gives limits zero and two. The locally upper-bounded subharmonic functions are compact in \(L^1_{\rm loc}\) along subsequences unless they tend locally uniformly to minus infinity; either witness excludes the latter. Any limit, taken in its upper semicontinuous representative, stays below \(2(\Re w)_+\) and equals that upper bound at both witnesses by the submean inequality. On each open half-plane the difference from the harmonic majorant attains its maximum at the corresponding witness, so the two functions coincide throughout that half-plane. Thus the entire sequence converges in \(L^1_{\rm loc}\) to \(2(\Re w)_+\). Applying its distributional Laplacian divided by \(2\pi\) gives length measure \(dy/\pi\) on the imaginary axis, using the normalization in (3). A unit disk has boundary of zero limiting measure and contains a line segment of length two. Evenness proves the reflected count.

## The full zero distribution at radius proportional to \(h\)

For complex \(w\) in any fixed bounded disk, the physical even polynomial obeys
\[
 |P_n(hw)|\ \le\ \exp(O(nh^2|\Im w|^2))\, P_n(h\Re w).
\]
Indeed use the unnormalized product \(\prod_i(1+2hw\Re\chi_i)\) integrated over the dual of the group augmented by parity. At small \(h\) all the real factors \(1+2h\Re w\,\Re\chi_i\) are at least \(1/2\). Taking the complex modulus changes each by a factor at most \(\exp(8h^2|\Im w|^2)\). This retains the real cancellation constraints imposed by the original word.

Suppose \(\Delta\to0\). Equations (1) and (2) on the positive real axis and evenness imply convergence of \(\ln P_n(hs)/(nh)\) to \((2|s|-1)_+\), uniformly on real compact sets. Near zero the coefficients are nonnegative, so the upper at any fixed \(s\in(0,1/2)\) and \(P_n(0)=1\) suffice. The complex bound gives the same function of \(\Re w\) as a limiting majorant everywhere. On the three open regions cut out by the lines \(\Re w=\pm1/2\), this majorant is harmonic. At the real points \(-1,0,1\) it is attained in the limit. The subharmonic compactness and maximum argument used for (3) shows that
\[
  \frac{\ln|P_n(hw)|}{nh}\ \longrightarrow\ (2|\Re w|-1)_+
  \ \text{in }L^1_{\rm loc}(\mathbb C),\qquad
  \frac{N_n(Rh)}{nh}\ \longrightarrow\
        \frac4\pi\sqrt{(R^2-1/4)_+}\quad(R>0).                          \tag{5}
\]
Here \(N_n(s)\) counts zeros in the closed disk of radius \(s\). The limiting zero measure is length divided by \(\pi\) on each of the two vertical lines. The boundary of every disk has zero limiting measure.

There is consequently a sharp outer radius for a prescribed *relative* annular shortage on every sequence of faithful prime words or native Salem words in (2) with \(\Delta\to0\). Let \(R_{1/2}\) be the supremum of those \(0<r\le1/2\) for which the annulus \(r/2<|z|\le r\) contains at most half the reference count \(n(F(r)-F(r/2))\). Then
\[
                         R_{1/2}/h\ \longrightarrow\ 2/\sqrt{15}.       \tag{6}
\]
Indeed, for \(r/h\to C\in(0,\infty)\), the ratio of the measured annulus count to its reference tends to
\[
   \frac{2}{C}\left(\sqrt{(C^2-1/4)_+}-
                            \sqrt{(C^2/4-1/4)_+}\right).
\]
For \(C\le1/2\) it is zero. On \(1/2<C\le1\) it increases through one half at \(2/\sqrt{15}\), and through one at \(1/\sqrt3\). For every \(C>1\) it exceeds one, since \(u\mapsto\sqrt{u^2-1/4}\) has derivative greater than one there and on \((1/2,1]\). The moving-\(C\) convergence follows by monotonicity of disk counts and continuity of the limit. For \(r/h\to\infty\) with \(r\le1/2\), (11) of the [physical disk-count estimate](the-residue-classes-of-occupied-sites-in-a-fair-binary-collision.md#counting-zeros-in-an-annulus-with-a-sharp-boundary) gives a relative annulus count \(1+O(\sqrt{E_* /(nr)})=1+o(1)\), since \(E_*\le(1+o(1))nh\). Applying these conclusions just below the threshold and along all sequences above it proves (6).

The ordinary fair comparison at small Mahler measure already gives a rate close to \(h\). The profile in (5) measures the normalized ternary collision from vanishing jump activity through the transition at \(h/2\), and (6) identifies the resulting change from a shortage to a surplus on the original prime list. [Fair comparison at small Mahler measure](../../solved-conjectures/research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md)
