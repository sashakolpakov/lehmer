# When one binary endpoint realizes every initial bit string

For \(x\ne0\) in a field write \(S_n(x)=\{\sum_{i<n}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}\), \(Y_n=|S_n(x)|\). Call a width \(b\le n\) admissible if some single endpoint can be reached with all \(2^b\) initial bit strings. We read the bits in increasing exponent order. One can additionally require that all these representations have the same total number of ones.

## A test using only the prime cycle

Put \(L=\lfloor n/b\rfloor\). If \(Y_n<2^L\), then \(b\) is admissible. If \(Y_n<\binom Lh\) for any integer \(0\le h\le L\), the representations can have the same total number of ones. Both conclusions have a direct simultaneous construction.

Look at \(1,x^b,\ldots,(x^b)^{L-1}\). Its binary sums belong to \(S_n(x)\). Under the respective hypotheses there are two equal sums from distinct binary words, in the second case both from layer \(h\). Subtract, discard the initial zeros and normalize the first sign to \(+1\). The resulting signed polynomial \(R\) has \(R(x^b)=0\), degree less than \(L\), and \(R(0)=1\). Its positive and negative sites give the same value. For each \(0\le i<b\), put either of these two representations on the sites \(i+bj\). They include or exclude the initial site \(i\) depending on this choice. The \(b\) choices occupy disjoint sets of sites, so they can be made independently at a common endpoint. In the layer case \(R\) has as many positive as negative sites and their total number is at most \(2h\).

Let \(w\) be the number of occupied sites of \(R\). On all sites outside its \(b\) copies one may use any common assignment. At least a fraction \(2^{-bw}\) of all distinct endpoints have the asserted flexibility, because the total support has size at most \(2^{bw}\) times the support on the free sites. Under the ordinary fair word measure the probability of such an endpoint is at least \(2^{-b(w-1)}\), by prescribing either of two patterns on each of the \(b\) disjoint copies. Equal cardinality in this assertion means the cardinality is common to the \(2^b\) words at any one of these endpoints.

The unrestricted conclusion also holds if the probability that two fair words meet exceeds \(2^{-L}\). Indeed, if all binary sums on the stride lane were distinct, its fair law would have squared \(\ell^2\)-norm \(2^{-L}\). Convolution with the independent law on the remaining sites cannot increase that norm.

## Bounds at every algebraic unit, including complex contractions

For a nontorsion algebraic unit \(\alpha\), let \(H=\ln M(\alpha)\), let \(t_* = \max_\sigma(-\ln|\sigma\alpha|)\), and take the maximum width over all finite words. For both versions of admissibility the maximum lies between
\[
           \left\lceil\frac{\ln2}{H}\right\rceil-1
           \quad\text{and}\quad
           \left\lceil\frac{\ln2}{t_*}\right\rceil-1.                \tag{1}
\]
For the lower bound the native binary support at \(\alpha^b\) is at most \(C_{\alpha,b}(L+1)^{[\mathbb Q(\alpha):\mathbb Q]}\exp(bHL)\) by the lattice point bound. If \(bH<\ln2\), the middle layer eventually exceeds it. The lane construction applies.

For the upper bound fix any conjugate \(z\) of modulus \(r<1\), and let \(N\) be a finite witness width. If the endpoint has every prefix, its differences from the set of prefix values lie in the tail support. In direction \(e^{i\theta}\), the width of the convex hull of a binary sumset is the sum of the segment widths of its individual sites. Thus for every \(\theta\)
\[
   \sum_{j<b}|\operatorname{Re}(e^{i\theta}z^j)|
        \le \sum_{b\le j<N}|\operatorname{Re}(e^{i\theta}z^j)|.
\]
Integrating in \(\theta\) cancels the common factor \(2/\pi\) and gives \(1-r^b\le r^b-r^N<r^b\). This proves the upper bound even when all the contracting conjugates are nonreal. With \(k\) contracting embeddings counted with multiplicity, \(t_*\ge H/k\), so a common fiber of width \(b\) forces \(bH<k\ln2\). The individual directional inequalities give further necessary tests before averaging.

## The exact integer for positive Salem numbers

Let \(\beta>1\) be Salem and \(H=\ln\beta\). Allow the full word to have any finite length. The maximum admissible width, including the equal-cardinality requirement, is
\[
                         B=\left\lceil\frac{\ln2}{H}\right\rceil-1 .
\]
Here width zero is always admissible. To see necessity, compare the all-ones and all-zeros prefixes in the proposed common fiber at the conjugate \(\eta=1/\beta\). The difference in the first \(b\) positions is \((1-\eta^b)/(1-\eta)\). The absolute value of the finite signed tail is strictly less than \(\eta^b/(1-\eta)\), yielding \(\beta^b<2\).

Conversely if \(\beta^b<2\), the number of native binary sums of length \(L\) at \(\beta^b\) is at most \(C_{\beta,b}(L+1)^{\deg\beta}\beta^{bL}\). This follows by counting points of the fixed order lattice in its embedding box. There is one expanding conjugate and all other conjugates have modulus at most one. The middle binary layer exceeds this bound for all sufficiently large \(L\). The disjoint-lane construction gives an equal-cardinality witness. Thus a single pattern of signs at one stride supplies the full set of independently specifiable initial bits.

At every sufficiently large prime reduction of a fixed Salem number \(\beta<2\), the exact same maximum is observed at \(n=\lceil\log_2p\rceil\). The witness for \(B\) eventually fits at this width. Every signed equality through this width lifts, since a nonzero difference has norm of size at most \(C_\beta\beta^n n^{\deg\beta-2}<p\). In particular the two extreme prefixes cannot meet if \(b>B\). The fraction bounds above are positive constants for each fixed source using its fixed witness. For Lehmer's degree-ten number the maximum is four even though a particular signed Euler difference extends through 62 sites. [Exact Euler threshold](eulers-pentagonal-pattern-at-both-ends-of-a-first-binary-reunion.md)

## Full radicals separate this statistic from Mahler measure

Take the positive real root \(\gamma\) with \(\gamma^m=\beta\) and \([\mathbb Q(\gamma):\mathbb Q(\beta)]=m\). Its exact maximum is **\(m B\)**, also with equal cardinality. Indeed the coefficients in the basis \(1,\gamma,\ldots,\gamma^{m-1}\) are sums of powers of \(\beta\) on separate exponent classes modulo \(m\). For \(b=mB\), choose the previous common endpoint independently on each class, shifting by the corresponding power of \(\gamma\). For \(b>mB\) the class \(0\bmod m\) alone has at least \(B+1\) prescribed initial bits. A common endpoint would prescribe its coefficient in the basis uniquely while allowing all of those bits, contrary to the upper bound at \(\beta\). If \(\beta<2\), the transfer to prime cycles at the natural width again holds by the norm bound \(n^{\deg\gamma}M(\gamma)^n<p\), since \(M(\gamma)=\beta\). Thus both the flexibility width and algebraic degree grow by \(m\) in this construction while the Mahler measure is fixed.

Both sides of (1) coincide for a Salem number, and its full radicals exhibit a factor equal to the radical degree between the two scales up to rounding. Estimating the number of endpoints uniformly over the eligible multipliers still requires information beyond the presence of a large common fiber.

## The conjugate-count loss even when every power generates the same field

There are reciprocal units of degree tending to infinity such that every positive power generates the same number field, the logarithmic Mahler measures stay bounded away from zero and below the logarithm of the plastic number, and the equal-cardinality common-prefix width is proportional to the degree. This also exhibits the full linear dependence on the number of contracting embeddings in (1).

Set \(D=2b+1\) and take the positive root \(\alpha>1\) of
\[
         P(T)=T^{2D}-T^{D+b}-T^D-T^{D-b}+1 .
\]
The five occupied exponents have successive gaps \(D-b,b,b,D-b\). The \(b\) translates \(T^i P\), \(0\le i<b\), consequently have disjoint supports. All \(b\) initial bits can be chosen independently at one endpoint by toggling these signed relations. To maintain equal cardinality use \(T^i(1-T^{2D+b})P\) on the same translates. The second group of copies avoids every site of the first.

Here are the size and field checks. For an exterior root \(z\) put \(v=z^b+z^{-b}\). The identity
\[
     |z^j+z^{-j}-2|+|z^j+z^{-j}+2|
                       =2(|z|^j+|z|^{-j})
\]
and \(z^D+z^{-D}=1+v\) give \(|z|^D+|z|^{-D}\le1+|z|^b+|z|^{-b}\) by the triangle inequality. Equality requires \(v\) real with \(v\ge2\), which forces both \(z^b\) and \(z^D\) positive real. Since \((b,D)=1\), the positive root is uniquely dominant. Thus \(\mathbb Q(\alpha^j)=\mathbb Q(\alpha)\) for every \(j\ge1\), as two distinct conjugates above \(\alpha^j\) would have the same maximal modulus. The positive root satisfies \(\cosh(D\ln\alpha)-\cosh(b\ln\alpha)=1/2\), yielding \(D\ln\alpha\le C\). Reciprocity of the host now bounds \(|\ln|z||\le C/D\) for every root.

The full host has logarithmic Mahler measure tending to the two-variable measure \(H_*\le\pi/12\) of \(Y+Y^{-1}-1-X-X^{-1}\), by Lawton's theorem for the coprime substitutions \((X,Y)=(T^b,T^D)\). Thus the positive-root factor has \(H<\ln\rho\) for large \(b\), where \(\rho\) is the plastic number. It is reciprocal by Smyth. The one-sided quadratic estimate gives
\[
 (1-3H)_+^2\le 10d\sum_{|z|<1}(\ln|z|)^2
       \le 10d(C/D)H\le 20 C H
\]
with the sum over its own conjugates and \(d\le2D\). Consequently \(H\ge c>0\). Since the contracting logarithms sum to \(H\) in magnitude and each is \(O(1/D)\), there are \(\gg D\) of them. The upper bound of (1) also gives width \(O(D)\) since the reciprocal of the dominant root has depth \(\asymp1/D\), by the same real equation. Every fixed source transfers to its sufficiently large prime reductions at the natural width. This example leaves open stronger restrictions involving \(H\to0\) as well as the contracting-place count. [Five-term family and its measure bound](a-logarithmic-gain-in-the-split-prime-count-from-several-degrees.md#two-independent-exponent-parameters) · [One-sided quadratic estimate](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)
