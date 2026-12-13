# The first zeros of the even return polynomial at high-order multipliers

At an odd prime let \(n=\lceil\log_2 p\rceil\), \(x\in\mathbb F_p^\times\), and let \(b\) be the largest number of the first \(n\) sites whose binary sums at \(x\) are all distinct. Write
\[
 Z(z)=\sum_{W(x)=0}z^{|\operatorname{supp}W|},\qquad
 P(z)=\tfrac12[Z(z)+Z(-z)],\qquad F(r)=\tfrac2\pi\arctan(2r).
\]
Here \(W\) ranges over signed polynomials of degree below \(n\), including zero. Let \(N(r)\) be the number of zeros of \(P\) in \(|z|\le r\) counted with multiplicity. The reference count for a disk is \(nF(r)\). The formulas below concern the polynomial in the signed jump weight. [Global disk estimate](the-residue-classes-of-occupied-sites-in-a-fair-binary-collision.md#a-global-count-and-a-finite-family-of-annuli)

There is a fixed absolute \(c>0\) such that, for all sufficiently large \(p\), every \(x\) of order above \(\sqrt p\) has at least half the reference count missing from the **same annulus** \(t/2<|z|\le t\), where
\[
                 t=c\left(\frac{\ln\ln n}{\ln n}\right)^3.               \tag{1}
\]
This gives a shortage of order \(n(\ln\ln n/\ln n)^3\) there. On a smaller disk, using only \(\operatorname{ord}_p(x)>2n\), one has
\[
 \sup_{|z|\le c\sqrt{b g}/n}|Z(z)-1|=o(1),\qquad
            g=\left\lfloor c_0(\ln n/\ln\ln n)^{1/4}\right\rfloor,       \tag{2}
\]
for sufficiently small absolute \(c,c_0>0\). The same assertion holds for \(P\). In particular this disk is zero-free. The growing factor \(\sqrt g\) in its radius comes from the scarcity of short signed returns.

## A common annulus and the small-weight coefficients

Put \(q=(2n-1)/b\). For \(0\le u\le1/2\), the [translated dissociated-mask estimate](../../solved-conjectures/research/lehmer-mahler-measure/randomly-selecting-geometric-powers-with-almost-no-erasures.md#counting-signed-returns-on-a-prescribed-mask) gives
\[
                         \ln Z(u)\le 2nqu^2.                            \tag{3}
\]
Indeed its Fourier integrand is \(\prod_j(1+2u\cos\theta_j)\), with \(\theta_j=2\pi\xi x^j/p\) and \(\xi\) uniform. Dominate each factor by \(e^{2u\cos\theta_j}\). The \(2n-1\) translates of a largest dissociated mask, intersected with the original interval, cover each site \(b\) times. Hölder over these translates reduces the log integral to the average of the log integrals on single translates with tilt \(2qu\). On such a mask of size \(m\), \(e^{v\cos\theta}\le\cosh v+\sinh v\cos\theta\) and dissociation bound its integral by \((\cosh v)^m\). The average mask size is \(n/q\), giving \((n/q)\ln\cosh(2qu)\le2nqu^2\).

Jensen at \(2t\), together with coefficient positivity, now gives \(N(t)\le 8nqt^2/\ln2\) when \(t\le1/4\). On the other hand \(F(t)-F(t/2)\ge c_1t\) there, with absolute \(c_1>0\). Thus every \(0<t\le c_2 b/n\) gives a shortage of at least half the reference count on this annulus, for a fixed small \(c_2\). At every original-width multiplier of order above \(\sqrt p\), the [rank-sensitive lift and the all-prime rank lower bound](how-small-binary-rank-prevents-any-extra-return-at-the-original-prime.md#comparing-every-word-by-its-norm) give \(b\gg n(\ln\ln n/\ln n)^3\). This proves (1). It uses the rank scale directly and saves a factor of order \(\ln\ln n\) compared with applying the general disk inverse only to the known fair entropy lower bound.

For (2), there are no one- or two-site signed returns under the order hypothesis. At size \(3\le s\le g\) the number of primitive signed returns, with positions and signs retained, is at most \(n\exp(C s^5\ln(2s))\). Fix the least occupied site and its sign. The other entries give a nondegenerate signed sum at a prescribed nonzero target in an interval of length \(n\). The factor for its length in the prime-field theorem is exponential in \(s\) and is absorbed in the displayed estimate. [Prescribed sums, formula (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers)

Take \(r=c\sqrt{bg}/n\). Since \(r\le n^{-1/2+o(1)}\), choosing \(c_0\) small ensures
\[
 \sum_{s=3}^g n\exp(C s^5\ln(2s))r^s=o(1).
\]
For example \(Cs^5\ln(2s)\le(s-2)\ln n/12\) throughout the range for all sufficiently large \(n\). Any nonempty return of size at most \(g\) is a disjoint union of these signed primitives. Multiplying the factors \(1+r^s\) over all allowed signed primitives and subtracting one therefore bounds the total mass of such returns by \(o(1)\). The remaining mass is at most
\[
                    2^{-g} Z(2r)\le \exp[-g\ln2+8nqr^2]=o(1)
\]
by (3), taking \(c\) sufficiently small. These nonnegative coefficient bounds apply throughout the complex disk.

## The first scale at a fixed algebraic source

Let \(\alpha\) be a fixed nontorsion algebraic unit with at least one signed return, let \(s\) be its least return weight, and let \(T_j\) count its primitive signed returns of weight \(j\), normalized by placing the first site at zero with positive sign. Write \(Z_n,P_n\) for the native polynomials. For every fixed \(R<\infty\), uniformly for \(|w|\le R\),
\[
 \begin{aligned}
 Z_n(n^{-1/s}w)&\longrightarrow \exp(2T_s w^s),\\
 P_n(n^{-1/s}w)&\longrightarrow
 \begin{cases}
   \exp(2T_s w^s),&s\ \text{even},\\
   \cosh(2T_s w^s),&s\ \text{odd}.
 \end{cases}                                                        \tag{4}
 \end{aligned}
\]
If \(\ln M(\alpha)<\ln2\), the identical conclusions hold at the original width of **every sufficiently large prime with a degree-one reduction of this source**, for every such reduction. Indeed a nonzero native signed value has absolute norm at most \(n^{\deg\alpha}M(\alpha)^{n-1}<p\) eventually. This preserves the full signed return polynomial. Both the source and \(R\) are fixed in (4).

The [all-arity native template bound](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md) gives \(T_j\le C_\alpha^{j-1}\). This finite exponential constant makes the following disjoint placement comparison uniform on compact sets. For real \(u=Rn^{-1/s}\), counting all possible collections of primitive pieces gives \(Z_n(u)\le\exp(2n\sum_{j\ge s}T_j u^j)\); its exponent is \(2T_sR^s+O_{\alpha,R}(n^{-1/s})\). For the converse at any fixed nonnegative \(R\), retain words made from precisely \(k\) of the signed minimum-weight templates, with the gap between consecutive templates larger than their largest span. There are
\[
                 \frac{(2T_s)^k n^k}{k!}+O_{\alpha,k}(n^{k-1})
\]
choices for each fixed \(k\ge1\). Indeed, there are \(2T_sn+O_\alpha(1)\) signed placements, and any pair whose starting positions are within twice the largest span excludes only \(O_{\alpha,k}(n^{k-1})\) ordered tuples in total. The remaining gaps determine the template blocks from their resulting signed word. Multiplying by \(u^{ks}\), summing over any bounded range of \(k\) including zero, then increasing the range gives \(\liminf Z_n(u)\ge e^{2T_sR^s}\). Positivity and the same bound on a larger disk yield local boundedness of the analytic functions in (4). Their convergence on the positive real axis identifies every subsequential analytic limit. Evenization gives the second assertion.

For odd \(s\), the least modulus of a zero of \(P_n\) is therefore
\[
                  (1+o(1))\left(\frac{\pi}{4T_s n}\right)^{1/s}.       \tag{5}
\]
On every fixed compact region in the scaled plane whose boundary avoids the zeros of the limiting hyperbolic cosine, the counts converge with multiplicity. This follows by uniform convergence on the boundary and Rouché's theorem. For even \(s\), every fixed disk of radius \(Rn^{-1/s}\) is eventually zero-free.

For the golden ratio \(\phi\), the unique normalized three-site shape comes from \(\phi^2=\phi+1\). Indeed at the positive embedding a signed relation at three distinct powers requires \(\phi^a=\phi^b+1\) with \(a>b>0\) after shifting, and \(1=\phi^b(\phi^{a-b}-1)\ge\phi^{b-1}\) forces \(b=1,a=2\). Thus (5) gives \((\pi/(4n))^{1/3}(1+o(1))\). This example occurs with order above \(\sqrt p\) on a positive lower proportion of each sufficiently large prime dyad. Split primes have density \(1/2\), while a prime where either root has order \(\le\sqrt p\) divides the norm of \(\phi^j-1\) for some \(j\le\sqrt{2X}\) on \((X,2X]\). The log norm sum costs at most \((\ln\phi+o(1))X\), and \(\ln\phi<1/2\). [The prime-order count](the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md#erasures-on-the-original-coordinates)

Hence (2) and (5) leave a gap in the possible uniform first-zero radius over all high-order multipliers. Formula (1) proves a common missing count on a shrinking physical annulus. Its count is sublinear in \(n\); the uniform linear shortage on one of finitely many fixed annuli remains open.

## A sharp fifth-power scale for moving reciprocal sources

Let \(\vartheta>1\) be the real root of \(T^3-T-1\). There are absolute constants \(\kappa,\eta>0\) with the following property. Let \(x\) at the original prime width be the reduction of any nontorsion algebraic unit \(\alpha\) of degree \(d\le n^\kappa\) and Mahler measure \(M(\alpha)<\vartheta\). Write \(m_5(x)\) for the number of signed returns of weight five, counting both signs and all positions. For every fixed \(R\), uniformly over this whole class,
\[
 \sup_{|w|\le R}
 \left|P(n^{-1/5}w)-
       \cosh\!\left(\frac{m_5(x)}n\,w^5\right)\right|=o_R(1).          \tag{6}
\]
In particular every such mark has a zero-free disk \(|z|\le\eta n^{-1/5}\). If \(m_5(x)=o(n)\), every fixed disk of radius \(Rn^{-1/5}\) is eventually zero-free. The absolute exponent \(\kappa\) in this conclusion need only be a sufficiently small positive constant. This statement imposes no stability assumptions on the powers or the conjugates of the sources.

The bound \(n^d M(\alpha)^{n-1}<p\) holds uniformly here, so all signed returns and their subsums lift. By [Smyth's theorem on nonreciprocal algebraic integers](https://doi.org/10.1112/blms/3.2.169), the minimal polynomial of \(\alpha\) is reciprocal. No nontorsion reciprocal algebraic number has a signed return on four or fewer sites. For two sites such a return would force a root of unity. For three sites write \(W=1+aT^j+cT^l\) after normalization. The difference \(W-cW^*\), with \(W^*=T^lW(T^{-1})\), forces \(l=2j,c=1\) at a common nontorsion root; the resulting \(W\) has only torsion roots. For four sites write \(W=1+aT^j+bT^k+cT^l\), with strictly increasing exponents and all three signs in \(\{\pm1\}\). Then
\[
           W-cW^*=(a+bT^{k-j})\bigl(T^j-c(b/a)T^{l-k}\bigr).
\]
A nontorsion common root forces \(j+k=l,\ c=ab\), when \(W=(1+aT^j)(1+bT^k)\). Reciprocity makes \(\alpha\) such a common root whenever \(W(\alpha)=0\).

For every fixed arity \(j\), there are at most \(C_j\) normalized primitive templates uniformly in the algebraic source, by the prescribed-sum theorem. For all arities at once their counts satisfy \(T_j\le (2d)^{A(j-1)}\) for some absolute \(A\), by the [native exponential bound and its reduced-degree estimate](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md#the-optimal-exponential-constant-and-full-degree-radicals). Take \(\kappa\) small enough that \((2d)^A\le n^{1/10}\) eventually. At \(u=Rn^{-1/5}\), all arities \(6\le j<20\) together contribute \(o_R(1)\) to \(\sum 2nT_j u^j\), using the fixed-arity bounds separately. All \(j\ge20\) contribute \(o_R(1)\) by the geometric series with ratio \(Rn^{-1/10}\). Thus \(Z(u)\le\exp(m_5(x)u^5+o_R(1))\), and \(m_5(x)/n\le2C_5\).

For the matching lower bound, template spans can grow with \(n\). Keep the normalized five-site templates that fit, and let \(\mathcal D\) contain every difference of two sites in any one of them, including zero. Its cardinality is bounded by \(25C_5\), independently of their spans. In an ordered \(k\)-tuple of signed placements, forbid a site in one placement and a site in another from having difference in \(\mathcal D\). For each fixed \(k\), only \(O_k(n^{k-1})\) tuples are forbidden. After choosing the two relevant templates, sites, difference and the position of the first template, the second position is determined. The remaining good placements are disjoint, and their signed union determines them up to permutation. Indeed a five-site return in the union must use just one placement, since any two of its sites have their difference in \(\mathcal D\). This supplies at least \((m_5(x)^k-O_k(n^{k-1}))/k!\) distinct signed words of weight \(5k\).

On any subsequence with \(m_5(x)/n\to v\), the positive real argument and local boundedness from (4) therefore give \(Z(n^{-1/5}w)\to\exp(vw^5)\) locally uniformly. Since every sequence has such a subsequence, evenization proves (6) with the displayed moving parameter. Choosing \(\eta\) so that \(2C_5\eta^5<\pi/4\) gives the claimed uniform disk.

The fifth power in this result is attained at high-order prime multipliers. Write \(P_{\rm L}\) for Lehmer's degree-ten polynomial. It has \(M(P_{\rm L})=1.17628\ldots<\vartheta\), and
\[
             (T^2-T+1)P_{\rm L}(T)=1-T^5-T^6-T^7+T^{12}.
\]
Its roots therefore have least arity five. For this fixed source \(m_5(x)=2T_5n+O(1)\), and (5) gives first zero radius asymptotic to \((\pi/(4T_5n))^{1/5}\). One can count reducing pairs at prime ideals of this fixed number field. Their total on \((X,2X]\) is \((1+o(1))X/\ln X\); each low-order pair contributes a factor \(p\) to a norm of \(\alpha^j-1\) at \(j\le\sqrt{2X}\). Their total cost in log norm is at most \((\ln M(P_{\rm L})+o(1))X\), leaving a positive lower dyadic proportion of primes with a high-order root. [Prime ideal count with multiplicities](the-least-period-that-removes-repeated-nonzero-subset-sums-in-a-radical-family.md#transfer-to-high-order-primes)

For Lehmer's number the constant in (5) is explicitly \((\pi/24)^{1/5}\). In fact \(T_5=6\). In a normalized five-term word with exponents \(0=e_1<\cdots<e_5\), the signed suffix starting at \(e_{j+1}\), divided by \(\lambda^{e_{j+1}}\) for \(\lambda=M(P_{\rm L})\), is nonzero by primitivity. Its other nine conjugates have modulus at most \(5-j\), since these conjugates of the Salem number have modulus at most one. Its integral norm therefore bounds its value at \(\lambda\) from below by \((5-j)^{-9}\). The prefix has modulus at most \(j\lambda^{e_j}\), giving \(\lambda^{e_{j+1}-e_j}\le j(5-j)^9\). Multiplication gives \(\lambda^{e_5}\le24^{10}\), hence \(e_5<210\): one has \(6^{10}P_{\rm L}(7/6)=-13481789<0\) and \(7^{210}>24^{10}6^{210}\).

The following integer calculation checks the six shapes in that full range. Exponents after zero are displayed in increasing order in the expected list; in all six cases their signs are \((-1,-1,-1,+1)\).

~~~python
from collections import defaultdict

low = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1)
power = [(1,) + (0,) * 9]
for _ in range(210):
    v = power[-1]
    power.append(tuple(a - v[-1] * b for a, b in zip((0,) + v[:-1], low)))

pairs = defaultdict(list)
for i in range(1, 211):
    for j in range(i + 1, 211):
        for a in (-1, 1):
            for b in (-1, 1):
                value = tuple(a*u + b*v for u, v in zip(power[i], power[j]))
                pairs[value].append((i, j, a, b))

solutions = set()
for value, first in pairs.items():
    complement = tuple(-u-v for u, v in zip(power[0], value))
    for i, j, a, b in first:
        for k, l, c, d in pairs.get(complement, ()):
            if j < k:
                solutions.add((i, j, k, l, a, b, c, d))

expected = [(1, 13, 16, 19), (2, 10, 11, 15), (3, 6, 18, 19),
            (3, 7, 11, 14), (4, 5, 13, 15), (5, 6, 7, 12)]
assert solutions == {sites + (-1, -1, -1, 1) for sites in expected}
~~~
