# The resultant of a section against all conjugate fibers

Let $G(T,Y)\in\mathbb Z[T,Y]$ be primitive and irreducible over $\mathbb Q$, with degrees $a=\deg_TG\ge1$ and $b=\deg_YG\ge1$. Put $s=m(G)$, with logarithmic Mahler measure and Haar probability. Let $P\in\mathbb Z[T]$ be primitive irreducible of degree $d$, with $H=m(P)$ and discriminant $\Delta$. Neither polynomial need be monic. Set
\[
 R_G(Y,Z)=\operatorname{Res}_T(G(T,Y),G(T,Z)),\qquad C_G=2as-m(R_G),\qquad J_d=-\ln(1-e^{-1/d}).
\]
Then $0\le C_G\le2as$, and
\[
 m_Y(\operatorname{Res}_T(P,G))
 \le ds+aH+\frac a4+
 \sqrt{C_G\, [dJ_d+(d-1)/2+2(d-1)H-\ln|\Delta|]}.                    \tag{1}
\]
For fixed $G$ and bounded $H$ this is $ds+O_G(\sqrt{d\ln(2d)})$, with the constant also depending on the bound for $H$. In particular the resultant error is smaller than one gets by bounding each fiber individually by the circle maximum of $P$.

## Finite energy of the fiber roots

For $z\in\mathbb C$ put $z^\circ=z/\max(1,|z|)^2$. For any $z,w$,
\[
 |z-w|\le\max(1,|z|)\max(1,|w|)\,|1-z^\circ\overline{w^\circ}|.       \tag{2}
\]
On the same side of the circle this follows from $|u-v|\le|1-u\overline v|$ in the disk; for a mixed pair it is equality. Also $|1-\rho t|\ge\sqrt{\rho}\,|1-t|$ for $|t|\le1$ and $0<\rho<1$.

For generic $y$ on the unit circle, write $G(T,y)=g(y)\prod_{i=1}^a(T-z_i(y))$, including multiplicities. Put $v_k=\int\sum_i(z_i(y)^\circ)^k\,dy$. The polynomial $R_G$ is nonzero: a common factor over $\mathbb Q(Y,Z)$ would, by Gauss and irreducibility after adjoining $Z$, force $G(T,Y)$ to divide $G(T,Z)$ in $\mathbb Q[T,Y,Z]$, contrary to its positive $Y$-degree. The integral coefficients give $m(R_G)\ge0$. For independent circle arguments $y,z$ the resultant product, (2) and smoothing give almost everywhere
\[
 -\sum_{i,j}\ln|1-\rho z_i(y)^\circ\,\overline{z_j(z)^\circ}|
 \le a[m_T(G(T,y))+m_T(G(T,z))]-\ln|R_G(y,z)|-\tfrac12a^2\ln\rho.
\]
The leading coefficients in the resultant combine with the root moduli to give precisely the two fiber measures. Integration of the convergent power series makes the left side $\sum_{k\ge1}\rho^k|v_k|^2/k$. The log of the nonzero resultant is integrable on the two-torus. Taking $\rho\uparrow1$ monotonically on the Fourier side yields
\[
                           \sum_{k\ge1}|v_k|^2/k\le C_G.                 \tag{2a}
\]

## Pairing with a single polynomial

Write $\alpha_1,\ldots,\alpha_d$ for the roots of $P$, $c_k=\sum_i(\alpha_i^\circ)^k$, and $\tau=e^{-1/d}$. Its regularized energy satisfies
\[
 \sum_{k\ge1}\tau^k|c_k|^2/k\le dJ_d+(d-1)/2+2(d-1)H-\ln|\Delta|.      \tag{3}
\]
Expand the series as $-\sum_{i,j}\ln|1-\tau\alpha_i^\circ\overline{\alpha_j^\circ}|$. The diagonal costs at most $dJ_d$, and smoothing the ordered off-diagonal pairs costs at most $(d-1)/2$. In (2) the product of the ordinary off-diagonal differences is $|\Delta|/|\operatorname{lc}P|^{2(d-1)}$. Its leading-coefficient contribution combines with $2(d-1)\sum_i\ln^+|\alpha_i|$ to give exactly $2(d-1)H$ even for nonmonic $P$. [Folded discriminant estimate](the-least-torus-measure-of-a-second-section-through-a-marked-power.md#a-lower-bound-independent-of-the-second-degree)

The cross resultant is nonzero because $G$ has no pure $T$ factor. Apply (2) to its product over all $i,j$ at each generic $y$. The leading coefficients and root moduli now contribute $d\,m_T(G(T,y))+aH$. Smooth the remaining $ad$ logarithms with $\sqrt\tau$ at total cost $a/4$. After averaging in $y$ they contribute at most
$-\operatorname{Re}\sum_{k\ge1}(\sqrt\tau)^k c_k\overline{v_k}/k$ plus that smoothing cost. Cauchy–Schwarz with (2a) and (3) proves (1).

## Relative heights on a fixed mixed curve

Let $\alpha$ be a root of $P$ with $d>a$. Factor $G(\alpha,Y)$ over $\mathbb Q(\alpha)$, counting irreducible factors with multiplicity. For a root $\beta$ in one such factor put $t=[\mathbb Q(\alpha,\beta):\mathbb Q(\alpha)]$ and $e=dt$. Across these orbits $\sum e=bd$. The leading and constant $Y$ rows cannot vanish at $\alpha$ by their $T$-degree; $G$ is irreducible and mixed so both rows are nonzero. The integral cross resultant has among its roots precisely the $\beta$ across all conjugate fibers, counting multiplicities. Each orbit contributes $e/[\mathbb Q(\beta):\mathbb Q]$ copies of the minimal polynomial of $\beta$, up to scalars. The primitive integral factors contribute their Mahler measures with those multiplicities; the integral content has nonnegative log. Thus, writing $h$ for absolute logarithmic Weil height,
\[
                   \sum_{\rm orbits} e\,h(\beta)\le m_Y(\operatorname{Res}_T(P,G)).          \tag{4}
\]

For a single orbit choose a rectangle with $w,k\ge1$ satisfying $b(w-1)+a(k-1)<e$. Its integral polynomial relations at $(\alpha,\beta)$ are precisely the multiples of $G$ in the rectangle. Indeed for a nonzero relation $W$ the Sylvester matrix for $\operatorname{Res}_Y(G,W)$, reduced modulo $(P)$, has cokernel dimension at least $t$: its image vanishes at the $t$ distinct $\mathbb Q(\alpha)$-conjugates of $\beta$. Evaluation there gives $t$ independent conditions on the target polynomials, since that target has dimension $\deg_YG+\deg_YW\ge t$. This remains valid when $W$ loses degree in the special fiber. The Smith factors over the discrete valuation ring at $(P)$ give $P^t\mid\operatorname{Res}_Y(G,W)$ over $\mathbb Q[T]$. Its degree bound forces the resultant to vanish identically and Gauss gives $G\mid W$ integrally. The converse holds upon evaluation. Consequently the finite-digit Gram estimate gives log support at least $wk(s-\epsilon)$ for digits $0,\ldots,r$ with $\ln(r+1)=O(1+s+\ln(1/\epsilon))$, for $0<\epsilon\le1/2$. [Integral rectangle kernel and finite-digit estimate](how-an-irreducible-moving-section-distributes-mahler-measure-among-its-factors.md#testing-a-chosen-collection-of-roots)

To count the same values above in $K=\mathbb Q(\alpha,\beta)$, record their cosets modulo $\mathcal O_K$. They all belong to the inverse of the integral ideal with exponent $(w-1)\max(0,-v_{\mathfrak p}\alpha)+(k-1)\max(0,-v_{\mathfrak p}\beta)$ at each finite prime, using the ordinary integral ideal valuations. Its norm is the number of cosets. For every archimedean embedding use real-coordinate boxes of side $1/4$ within the modulus bound $rwk\max(1,|\alpha|)^{w-1}\max(1,|\beta|)^{k-1}$ at that embedding, choosing one from each conjugate pair and counting two real coordinates there. Two values with the same coset and box are equal by the integral norm. The two counts yield
\[
 wk(s-\epsilon)\le e\{\ln(C(r+1)wk)+(w-1)h(\alpha)+(k-1)h(\beta)\}.
\]
Uniformly as $d\to\infty$ and $h(\alpha)=H/d\to0$, take $k=\lceil\sqrt{d(\ln(2d)+H)}\rceil$, $w=1+\lfloor(e-1-a(k-1))/b\rfloor$, $\epsilon=d^{-1/2}$. Then $k=o(d)$, $w=e/b+O_G(k)>0$, $d\le e\le bd$, and the bin-count log is $O_G(\ln(2d))$. Dividing by $ek$ gives for each orbit
$h(\beta)\ge s/b-O_G(\sqrt{h(\alpha)+\ln(2d)/d})$. Applying this to the other orbits in (4), and using $e\ge d$, $J_d\le\ln(2d)$ and $|\Delta|\ge1$ in (1), yields
\[
 h(\beta)=s/b+O_G\!\left(\sqrt{h(\alpha)+\frac{\ln(2d)}d}+h(\alpha)\right).               \tag{5}
\]
The constants are uniform in all roots $\beta$ over each such $\alpha$. In particular for any primitive irreducible factor $P$ of $G(T,T^D)$, $D>a$, the elementary section upper bound gives $H\le m(G(T,T^D))\le s+(a/D)\ln2$ regardless of the leading coefficients. Taking $\beta=\alpha^D$ in (5) shows $D\,m(P)/d=s/b+O_G(\sqrt{\ln(2d)/d})$ as $d\to\infty$. The result allows arbitrarily small degree shares and nonmonic marked factors. The curve $G$ remains fixed. [Section upper bound by averaging over a circle fiber](the-full-mahler-measure-of-moving-intermediate-packets.md#averaging-over-the-roots-of-a-circle-point)
