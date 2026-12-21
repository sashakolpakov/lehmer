# The sharp determinant and digit count on a shorter interval

Let $\alpha$ run through a sequence of nontorsion algebraic units with minimal polynomial $P$ of degree $d\to\infty$. Write

~~~math
D=\ln d,\qquad L=\ln D,\qquad z=D/L,\qquad X=dD,\qquad
H=\ln M(P).
~~~

Assume $Hz^3\to9/4$. The conclusions are conditional on this asymptotic, with no assumption that such a sequence exists. Neither a degree record nor a restriction on quotients of conjugates is needed.

For an integer polynomial $F$ with nonzero constant coefficient, let $T_F(t)$ be the Euclidean covolume of the first $t$ coefficient shifts of $F$, starting at shift zero. Put $E_F(t)=\ln T_F(t)-t\ln M(F)$. Let $\Lambda_w$ be the kernel on $\mathbb Z^w$ of evaluation at the first $w$ powers of $\alpha$, starting at $1$. Write

~~~math
C_v(w)=\min_{J\subseteq\Lambda_w}
\{\ln\det J+v(w-\mathop{\mathrm{rank}}J)\},
\qquad m_0=\lceil X/(2L)\rceil,\qquad m=\lceil3X/L\rceil.
~~~

Here $J$ runs over sublattices, determinants are covolumes in their spans and the zero lattice has determinant one. Then

~~~math
E_P(m_0)=X/2+o(X),\qquad C_{L/2}(m)=X/2+o(X).
\tag{1}
~~~

Take $B=\lceil\sqrt{\ln d}\rceil$ and let $Y=\sum_{i=0}^{m-1}U_i\alpha^i$ for independent digits uniform on $`\{0,\ldots,B-1\}`$. Both extreme counts have the same leading term,

~~~math
-\ln\max_y\Pr(Y=y)=X/2+o(X),\qquad
\ln|\mathop{\mathrm{supp}}Y|=X/2+o(X).
\tag{2}
~~~

In particular the logarithm of the support per position is asymptotic to $(\ln B)/3$. For ordinary binary digits, [the earlier theorem on angular energy](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#consequences-for-ordinary-binary-sums) already gives exponential growth at the scale $m/d\asymp H^{-1/3}$.

There is also a consequence for [binary averages at a degree record](linear-binary-averages-at-a-degree-record.md#a-finite-width-at-which-the-degree-term-survives). Take $n=\lceil AX/H\rceil$ with fixed $A>0$. At every $n$-bit prime $p$ where $P$ has a root $x$, (2) holds with $x$ in place of $\alpha$. For $`\phi(y)=1-4\|y\|_{\mathbb R/\mathbb Z}`$, uniform $u$ modulo $p$, $s=1/4$ and $f_\epsilon(T)=\sum_{0\le j\lt r}\epsilon_jT^j$, set

~~~math
Z_r=-\ln\Pr\left(
2^{-r}\sum_{\epsilon\in\{0,1\}^r}
\sum_{i=0}^{n-1}\phi\left(\frac{ux^if_\epsilon(x)}p\right)
\ge sn\right).
~~~

Uniformly for $m\le r\le n$,

~~~math
Z_r=(sn+r)H+X+o(X).
\tag{3}
~~~

Thus the full degree term persists even for some $r=o(n)$.

## A positive combination of the prime powers

We recall the argument for [an almost constant sum of positive densities](an-abel-sum-and-a-cutoff-below-the-degree.md#an-almost-constant-sum-of-positive-densities), keeping the weights that determine the shorter width. On the circle with probability measure, put $V(y)=-\ln|2\sin\pi y|$, $`\mathcal B(f,g)=\int(V*f)g`$ and

~~~math
\mathcal E(f)=\mathcal B(f,f)=\sum_{j\ge1}|\widehat f(j)|^2/j.
~~~

We use the same pairing of real measures when defined. Write $\mu_F$ for the sum, over the roots $\beta$ of $F$ counted with multiplicity, of Poisson measures at their arguments with radii $\exp(-|\ln|\beta||)$. A radius of one indicates a point mass. For coprime integer polynomials of degrees $a,b$ the [folded distance bound](linear-binary-averages-at-a-degree-record.md#a-lower-bound-for-the-finite-excess) gives

~~~math
\mathcal B(\mu_F,\mu_G)
\le b\ln M(F)+a\ln M(G)-\ln|\mathop{\mathrm{Res}}(F,G)|.
\tag{4}
~~~

This also holds for nonmonic polynomials since leading coefficients cancel in the expression on the right.

Take $Y_0=(2/3)z^2L$. For each prime $q\le2Y_0$ for which $\alpha^q$ has degree $d$, take $a_q=(3/(2z))(1-q/(2Y_0))$. At most $\log_2 d$ primes are omitted by the [degree drop argument](the-binary-generating-function-at-the-lower-degree-bound.md#dropping-the-degree-record-hypothesis). Indeed, for each omitted prime two conjugates have quotient a primitive $q$-th root of unity. Raise all conjugates successively to the omitted primes, using each prime once. Just before the step for $q$, this pair still has quotient of order $q$. Thus that step reduces the current degree by an integer factor of at least two, by the tower law.

Writing $W=\sum a_q$, $U=\sum q a_q$, we obtain

~~~math
W\sim z/2,\quad U\sim zY_0/3,\quad HU\sim L/2,\quad
\sum a_q^2\sim1/2,\quad \sum a_q\ln q\sim D.
\tag{5}
~~~

Indeed the prime number theorem gives the scale $Y_0/\ln Y_0\sim z^2/3$ for the sums in the variable $y=q/Y_0$, with $O(D)=o(z^2)$ omitted primes. The integrals of $1-y/2$, $y(1-y/2)$ and $(1-y/2)^2$ on $[0,2]$ are $1,2/3,2/3$ respectively.

For $j=1$ and the retained primes, let $P_j$ denote the minimal polynomial of $\alpha^j$, with degree $d$ and log measure $jH$. These polynomials are distinct. By Frobenius $P_q\equiv P\bmod q$, so $`|\mathop{\mathrm{Res}}(P_q,P)|\ge q^d`$. Smooth each $\mu_{P_j}$ by a Poisson kernel of radius $e^{-\lambda}$ with $\lambda=1/(dD^3)$, obtaining $f_j$. The inequality $|1-tw|^2\ge t|1-w|^2$ for $0\le t\le1$, $|w|\le1$, gives $`V*f_j\le V*\mu_{P_j}+d\lambda/2`$. Consequently (4) and the corresponding off-diagonal discriminant calculation give, uniformly,

~~~math
\begin{aligned}
\mathcal E(f_j)&\le d\ln(1/(1-e^{-2\lambda}))+2djH+d^2\lambda
\le X+o(X),
\\ \mathcal B(f_i,f_j)&\le d(i+j)H+d^2\lambda-
\ln|\mathop{\mathrm{Res}}(P_i,P_j)|\qquad(i\ne j).
\end{aligned}
\tag{6}
~~~

For the first line, the logarithmic discriminant subtracted for distinct root pairs is nonnegative, and the first term bounds the $d$ diagonal contributions. Now

~~~math
\begin{aligned}
\mathcal E\left(f_1+\sum a_q f_q\right)
&\le (X+o(X))(1+\sum a_q^2)-2d\sum a_q\ln q
\\ &\quad+2dH(1+W)(1+U)+d^2\lambda(1+W)^2
=o(X).
\end{aligned}
\tag{7}
~~~

The first three terms divided by $X$ tend to $3/2,-2,1/2$ by (5).

## A sharp bound for every multiple on the shorter interval

Let $G$ be an integer polynomial with nonzero ends of degree $k$, and write $h_G=\ln M(G)$. For each positive integer $t$ there are a bounded nonnegative density $\nu$ of mass $k$ and a number $\delta\ge0$ with

~~~math
V*\nu\le V*\mu_G+\delta,\qquad
\ln T_G(t)\ge t(h_G+\delta)+\tfrac12\mathcal E(\nu)-k/2.
\tag{8}
~~~

This is the lower estimate in the [finite Toeplitz argument](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial). For clarity, with $\mu_G$ first Poisson smoothed, take the minimizing $\rho$ of mass $t$ in (5) there. It satisfies $0\le\rho\le t+k$ and $`V*(\rho+\mu_G)\ge-\delta`$, with equality $\rho$-almost everywhere. Use $\nu=t+k-\rho$ and $\mathcal E(\nu)=\mathcal E(\rho)$ in the lower determinant estimate following (8) there. This gives (8) for the smoothed symbol. At fixed $G,t$, the determinants converge on removing the smoothing. Hence $\delta$ stays bounded, and we can take a subsequence converging for $\delta$ and weakly in $L^2$ for $\nu$. The energies converge by the uniform $L^2$ bound and the Fourier tail estimate. The potentials on the left converge pointwise since $V\in L^2$. Those on the right converge off the boundary roots, where the limiting potential is infinite. This proves (8).

We claim that for $P\mid G$, $k=O(m_0)$ and $t\ge(1-o(1))m_0$,

~~~math
\ln T_G(t)+(k-d)L/2\ge X/2-o(X).
\tag{9}
~~~

We may suppose $\ln T_G(t)\le X$. Then $h_G+\delta=O(X/t)$ and $\mathcal E(\nu)=O(X)$. Remove from (7) the primes for which $P_q\mid G$. There are at most $k/d=O(z)$ of them, with total weight $O(1)$ and sum of squared weights $O(1/z)$. The removed sum has energy $o(X)$ by (6) since $Y_0H=o(1)$. Thus the remaining combination, still including $f_1$, has energy $o(X)$. Its pairing with $\nu$ is $o(X)$ by Cauchy–Schwarz.

For each remaining $q$, the nonzero resultant of $P_q$ with $G$ has absolute value at least $q^d$ by $P\mid G$ and multiplicativity. Integrating the first inequality of (8) against $f_q$, moving the smoothing to the other factor and applying (4) yields

~~~math
\mathcal B(f_q,\nu)\le
d(h_G+\delta)+kqH+kd\lambda/2-d\ln q.
~~~

The sum of $a_q\ln q$ over the removed primes is $O(L)=o(D)$, and $kd\lambda W=o(X)$. Using the full $W,U$ in the positive terms, we get

~~~math
\mathcal B(f_1,\nu)\ge X-dW(h_G+\delta)-kHU-o(X).
~~~

Now $\mathcal E(\nu-f_1)\ge0$, (5), (6) and $kL=O(X)$ give

~~~math
\tfrac12\mathcal E(\nu)\ge X/2-dW(h_G+\delta)-kL/2-o(X).
~~~

Substituting into (8) leaves a contribution of $(t-dW)(h_G+\delta)-k/2\ge-o(X)$, since $dW\sim m_0$ and $k=o(X)$. This proves (9) as $dL=o(X)$.

Taking $G=P$ and $t=m_0$ proves the required lower estimate for $E_P(m_0)$ since $m_0H=o(X)$. The reverse inequality follows from the [finite determinant upper bound](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width)

~~~math
E_P(t)\le\tfrac d2\ln(t+d)+(d-1)H-\tfrac12\ln|\mathop{\mathrm{disc}}P|.
\tag{10}
~~~

In particular $E_P(t)\le X/2+o(X)$ uniformly for $1\le t\le4n$.

## The minimizing lattice on the shorter interval

Put $v=L/2$. The trial lattice of fitting shifts of $P$ gives

~~~math
C_v(m)\le dv+\ln T_P(m-d)\le X/2+o(X)
~~~

by (10). The cost is nondecreasing in the width. Indeed restricting a lattice to the kernel of its last coordinate drops its rank by at most one and can only decrease its covolume, by integrality of that coordinate.

At each width $j$ from $\lceil m/2\rceil$ through $m$ take a minimizer of greatest rank, with codimension $k_j$. Since integer lattices have covolume at least one,

~~~math
k_j\le C_v(m)/v\le(1+o(1))X/L.
~~~

In particular these ranks are positive. By the [consecutive span argument](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts) both the unshifted span and its shift fit inside the next minimizing span. Thus $k_j$ is nonincreasing, and two adjacent values must agree since the interval has length $(3/2+o(1))X/L$. At the first width $j$ of such a pair the same argument gives a span generated by $t=j-k_j$ consecutive shifts of a primitive integer polynomial $G$.

Remove any initial power of the variable, continuing to write $G$ for the result, and let $k$ denote its degree. Then $d\le k\le k_j$ since $P\mid G$. The minimizing lattice is saturated in the ambient integer lattice because $\Lambda_j$ is saturated. By Gauss's lemma it is exactly the integer span of the indicated shifts, with the common initial power restored. Since $t\ge(1-o(1))m_0$ and $k=O(m_0)$, (9) now gives

~~~math
C_v(m)\ge C_v(j)=k_jv+\ln T_G(t)\ge X/2-o(X).
~~~

This finishes (1).

## The two digit estimates

For a lattice $\Lambda$ write $\rho_B(\Lambda)=\sum_{a\in\Lambda}\exp(-\pi|a|^2/B^2)$. The [Gaussian bound (5)](the-lattice-cost-of-a-binary-subset-sum-average.md#the-cost-of-an-enlarged-set-of-starts) at fixed $\eta=1/4$, scale $T=B$ and ambient dimension $m$ gives

~~~math
B^{-m}\rho_B(\Lambda_m)\le\exp(-C_v(m)+O(m)).
~~~

Indeed the cost parameter in that proof is $\ln B-O(1)=v+O(1)$, and $C_v(m)$ is $m$-Lipschitz in the parameter. The proof works unchanged for lower rank kernels. For the projected lattice $J$ of rank at most the codimension $k$ used there, Poisson summation gives $`\rho_B(J)\le(B/a)^{\mathop{\mathrm{rank}}J}\rho_a(J)\le(B/a)^k\rho_a(J)`$ at the intermediate scale $a\le B$.

Subtract one digit vector in a nonempty fiber from all its members. The resulting distinct vectors in $\Lambda_m$ have length at most $B\sqrt m$ and hence Gaussian weight at least $e^{-\pi m}$. This proves

~~~math
\max_y\Pr(Y=y)\le e^{\pi m} B^{-m}\rho_B(\Lambda_m)
\le \exp(-X/2+o(X)).
~~~

Conversely project the digit cube orthogonally off the fitting shifts of $P$. Distinct readings give distinct points of the projected integer lattice. Its covolume is $1/T_P(m-d)$, since the first $d$ coordinate vectors complete those shifts to an integer basis by monicity. Attach to each projected digit point the half-open cell spanned by the first $d$ projected coordinate vectors. These disjoint cells fit in the projection of $[0,B]^m$. Its volume is at most $B^d\sqrt{\binom md}$ by the zonotope volume formula and Cauchy–Schwarz, since the squared maximal minors of the orthogonal projection in orthonormal target coordinates sum to one. Therefore

~~~math
\ln|\mathop{\mathrm{supp}}Y|
\le \ln T_P(m-d)+d\ln B+\tfrac12\ln\binom md
\le X/2+o(X)
~~~

by (10) and $dL=o(X)$. This proves (2). At the stated reductions any nonzero difference of digit readings has nonzero integer norm of absolute value at most $(mB)^d e^{mH}=\exp(O(X))\lt p$. Thus the reduction preserves the entire partition by digit reading.

## The average over binary words

For a set of positions $I$, use the same cost definition with ambient dimension $|I|$ and the kernel on those positions. The [two-sided variational estimate (1)](the-lattice-cost-of-a-binary-subset-sum-average.md#a-two-sided-variational-estimate) with $K=6$ bounds $Z_r$ above and below, up to $O(n/(\ln r)^6)=o(X)$, by minima of the prime kernel cost $C_u(I)$ for parameters

~~~math
u=\tfrac12\ln r+O(\ln\ln r)=D/2+o(D),\qquad
I=S+\{0,\ldots,r-1\},\qquad
S\subseteq\{0,\ldots,n-1\},\quad |S|=\lceil sn\rceil.
~~~

For these parameters the prime kernel cost on $I\subseteq[0,2n)$ equals the cost at $\alpha$. Here is the [common cost argument](linear-binary-averages-at-a-degree-record.md#a-common-cost-for-intervals-and-larger-masks) for this range. Every row in a greatest-rank minimizer on $I$ has its first $d$ shifts in the greatest-rank prime minimizer on $[0,4n)$ by [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). That larger lattice has log covolume $O_A(X)$ by testing with the fitting shifts of $P$ and (10). Adding the lattice of these fitting shifts preserves this upper bound by the lattice determinant inequality, since the intersection is integral. If the row is nonzero modulo $P$, its first $d$ shifts span the rational remainder space by irreducibility. The resulting full rank lattice in the prime kernel would have determinant at least $p$, impossible as $X=o(n)$. Thus these minimizing rows vanish at $\alpha$, proving equality of costs.

Every $I$ starts with at least $m$ consecutive sites and has cardinality at least $r+\lceil sn\rceil-1$. On the initial $m$ sites every sublattice of the kernel at $\alpha$ has codimension at least $d$, so

~~~math
C_u(m)\ge C_{L/2}(m)+(u-L/2)d\ge X-o(X).
~~~

Each subsequent site costs at least $H$, even across gaps. Indeed, if the new coordinate is inactive in a minimizing lattice it costs $u\ge H$. Otherwise intersect the lattice with the earlier coordinate space. The rank-one orthogonal quotient has length at least $e^H$ by Jensen and Parseval, since its generator is a real polynomial multiple of $P$ retaining a nonzero integral leading coefficient. This proves $C_u(I)\ge X+(sn+r)H-o(X)$ since $mH=o(X)$.

For consecutive starts the fitting shifts of $P$ and (10) give the matching upper bound $du+\ln T_P(r+\lceil sn\rceil-1-d)\le X+(sn+r)H+o(X)$. This proves (3).
