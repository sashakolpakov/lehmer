# The cyclic overlap at square-root width

Let $p$ be prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ have order at least $n$. Use only the first $m$ positions, where $m=o(n)$. The limit below holds whenever $m\ge\lceil\sqrt n\rceil+16$ for all sufficiently large primes. An elementary covering argument first proves it when

~~~math
                     m^2\ge n+\tfrac32 m\log_2m+6m.                      \tag{1}
~~~

In particular $m=\lceil\sqrt n+\log_2(2n)\rceil$ works, as does any fixed asymptotic ratio $m^2/n\to c>1$. Put $J=2^m$. Let $A$ consist of the ordinary subset sums of $1,x,\ldots,x^{m-1}$, let $S=(J-1)A$ be the repeated sumset, and write $D=S-S$. Then

~~~math
 \liminf_{p\to\infty}\min_{\mathrm{ord}_p(x)\ge n}
       \frac{\ln|D\cap JD|}{m}
 =
 \liminf_{p\to\infty}\min_{\mathrm{ord}_p(x)\ge n}
       \frac1m\ln\frac{|S|^2}{|S+JS|}
 = H_* ,
~~~

where $`H_*`$ is the infimum of log Mahler measure over nontorsion algebraic units. Both limits are unchanged after restriction to any density-one set of primes. Thus this prescribed width and radix suffice to test a uniform positive gap. The positivity of the limit is open.

## The number of sums controls every low relation space

Write $L=\ln p$, $h_0=\ln\tau$ for Lehmer's number $\tau=1.176280818\ldots$, and $R=|S|^2/|S+JS|$. As $`H_*\le h_0`$, for the lower bound we may suppose $R\le e^{mh_0}$. Then

~~~math
    \ln|S|\le T=(L+mh_0)/2,\qquad
    e^w=J/(8m),\qquad A_0=w-\ln(4\sqrt m).
~~~

By (1) one has $2T<mA_0$.

In width $1\le u\le m$ let $\Lambda_u$ be the lattice of integer coefficient lists vanishing at $x$ modulo $p$. It has determinant $p$. Take the rational span $V_u$ through the last slope at most $w$ in its Euclidean stable filtration, and set $k_u=u-\dim V_u$. The low lattice $B_u=\Lambda_u\cap V_u$ has maximum slope at most $w$. Each rank-$`k'`$ sublattice of the orthogonal projection of $\Lambda_u$ onto $V_u^\perp$ has determinant strictly greater than $e^{wk'}$ for $k'>0$. These facts also follow by taking the largest-rank primitive minimizer of $`\ln\det-w\,\mathrm{rank}`$. The maximum-slope property says every rank-one orthogonal quotient of $B_u$ has determinant at most $e^w$, so $`\lambda_1(B_u^*)\ge e^{-w}`$ in its span. Euclidean transference bounds its covering radius by $u e^w/2$. Use covering radius zero in rank zero. [Stable filtration and its dual](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair) · [Euclidean transference, equation (1)](https://arxiv.org/pdf/1907.09020#page=1)

If $k_u=0$, every residue has an integral representative in width $u$ of coefficient norm at most $u e^w/2\le J/16$. Translating the signed coefficient box and padding to width $m$ would give $S=\mathbb F_p$, contradicting $R\le e^{mh_0}<p$. Thus $k_u>0$ for all these widths. Also $B_u=\mathbb Z^u\cap V_u$. Otherwise its index in this saturated lattice is $p$, since evaluation maps to a group of prime order. Its determinant would be at least $p$, while the high quotient has determinant greater than one and their product is $p$.

For orthogonal projection $\pi$ onto $V_u^\perp$, put $\Gamma=\pi\mathbb Z^u$. Its determinant is $1/\det B_u$, by completing a basis of the saturated lattice to an integral basis. We claim

~~~math
                  T\ge\ln|S|\ge k_u A_0+\ln\det B_u.                     \tag{2}
~~~

Every point of $\Gamma$ of Euclidean norm at most $e^w/3$ has a signed integral lift of coefficient norm at most $e^w/3+ue^w/2<J/4$. Indeed choose an integral lift and subtract a low-lattice vector approximating its $V_u$ component. Such points give distinct residues: the difference of two distinct projections has norm less than $e^w$ and cannot belong to $\pi\Lambda_u$. One common translation puts all lifts in the digit cube for $S$. A measurable fundamental region of $\Gamma$ fits in $\pi[-1/2,1/2]^u$ since its translates cover, and hence has radius at most $\sqrt m/2$. The translates about the points just counted cover the centered $k_u$-dimensional cube of side $e^w/(4\sqrt m)$ in orthonormal coordinates, since its radius is at most $e^w/8$ and $\sqrt m/2<e^w/8$ eventually. Comparing volumes gives (2). In particular all $k_u\le b=\lfloor T/A_0\rfloor<m/2$, since $\det B_u\ge1$.

## The last equal pair supplies a polynomial at the mark

Both padding maps, inclusion and multiplication by the polynomial variable, take $V_u$ into $V_{u+1}$. A nonzero projection from the low lattice into the next high quotient would contract volume from a rank-$`k'`$ quotient of determinant at most $e^{wk'}$ to a rank-$`k'`$ lattice of determinant strictly greater than that number. From $u=b+1$ onward $V_u$ is nonzero. Its span together with its shift gains at least one dimension by the highest degree, so $k_u$ is nonincreasing from that width. The $m-b>b$ positive ranks there lie between one and $b$. Take the last equal consecutive pair $k_u=k_{u+1}=k$. All subsequent steps strictly decrease and the final rank is positive. Hence $m-u\le k$.

Writing the polynomial variable as $X$, equality forces $\dim(V_u+XV_u)=\dim V_u+1$. Thus $V_u=F\mathbb Q[X]_{<u-k}$ for a primitive integer polynomial $F$ of degree at most $k$. For dimension one take a generator. Otherwise the subspace of $f\in V_u$ with $Xf\in V_u$ has codimension one, and together with its shift spans $V_u$ by the same dimension bound. Induction proves the assertion. Saturation from (2) gives $F(x)=0$ modulo $p$. Gauss's lemma identifies $B_u$ with the integral shifts of $F$ through length $u-k$. Their Euclidean covolume is at least $M(F)^{u-k}$: each successive Gram distance is the infimum of coefficient Euclidean norms of $FQ$ over monic real $Q$ of the specified degree. Parseval and Jensen bound each such norm below by $M(F)M(Q)\ge M(F)$. [Equal-pair argument and shift lattice](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Take a primitive irreducible factor $P$ with $P(x)=0$, degree $d\le k$ and $H=\ln M(P)\le\ln M(F)$. By (2),

~~~math
  (m-2k)H\le T-kA_0,\qquad H\le T/m,\qquad
  \ln\|P\|_1\le H+d\ln2\le \tfrac12(A_0+m\ln2).                       \tag{3}
~~~

Indeed $(T-zA_0)/(m-2z)$ decreases for $0\le z<m/2$ by $2T<mA_0$. The last estimate uses the elementary coefficient bound $`\|P\|_1\le 2^dM(P)`$. Thus $`\|P\|_1/J=O(m^{-3/4})`$. The factor is noncyclotomic. A cyclotomic polynomial at this mark would have conductor $r\ge n$ and degree $\varphi(r)\ge\sqrt{r/2}$, by multiplying the prime factors in $r/\varphi(r)^2\le2$. But $d\le T/A_0\le(1/2+o(1))n/m\le(1/2+o(1))\sqrt n$, since $m=o(n)$ and (1) holds. Its constant term is nonzero as $x\ne0$ and the marked factor cannot be $X$.

## The native volume and reduction modulo the prime

Let $Z$ be the orthogonal projection of $[-1/2,1/2]^m$ along the real width-$`m`$ multiples of $P$. Write $V$ for its volume in units of the determinant of the projected integer lattice. This lattice models the additive group generated by $1,\alpha,\ldots,\alpha^{m-1}$ for a root $\alpha$, even when $P$ is nonmonic. For the number $Y_q$ of distinct native values with digits from zero to $q$ one has

~~~math
       (q-\|P\|_1-2)^d V\le Y_q\le(q+1)^d V
                  \qquad(q>\|P\|_1+2).                                \tag{4}
~~~

A fundamental region fits in $Z$ by projection of the covering by unit cubes. Its translates about the attainable values yield the upper bound. For the lower bound round a point of $`(q-\|P\|_1-2)Z`$ modulo this region. The resulting lattice point has a real coefficient list of height at most $`(q-\|P\|_1-1)/2`$ and an integral lift. The difference is $P$ times a real cofactor. Rounding the cofactor gives an integral list of height at most $(q-1)/2$. A common translation puts these lists into the nonnegative cap. This proves (4) by the same volume comparison.

Let $W_s$ be the Euclidean covolume of $s$ coefficient shifts of $P$, with $W_0=1$. The normalized volume $V$ is the sum of the absolute maximal minors of the $(m-d)$-shift matrix, so $V\ge W_{m-d}$. Indeed the complementary minors are the Plücker coordinates for orthogonal projection in the cube zonotope formula, with normalization fixed by saturation of the integral shift lattice. Equivalently apply the maximal-minor formula to the images of the coordinate vectors in any integral quotient basis: its complementary minors agree in absolute value with the primitive kernel minors by unimodular completion. The Gram distance bound above gives $W_{s+1}\ge M(P)W_s$.

If $P$ represents a unit, in its integral power basis the map in width $2d$ has matrix $[I,C^d]$ for the unimodular companion matrix $C$. Complementary minors and Cauchy–Binet give $W_d^2=\det(I+C^d(C^d)^{\mathsf T})\ge2^d$ by $1+s^2\ge2s$ on the singular values, whose product is one. Since $2d\le m$, this gives

~~~math
         V\ge 2^{d/2}M(P)^{m-2d}\ge \min\{M(P),2^{1/4}\}^m.
~~~

A nonunit has $M(P)\ge2$ from its nonzero constant and leading coefficients and instead $V\ge M(P)^{m-d}\ge2^{m/2}$. In particular $`\ln V/m\ge H_*`$ in every case, since $\tau<2^{1/4}$. [Power basis and shift Gram volumes](../2026-12-11/which-recurrence-every-low-frequency-must-satisfy.md)

Let $a$ be the positive leading coefficient of $P$. At each conjugate put $s_i=\sum_{j<m}|\alpha_i|^j$, and take the product of intervals and complex disks of these radii, using one disk per complex pair. Write $E=a^{m-1}\prod_i s_i\le m^d M(P)^{m-1}$, counting both complex embeddings. If a native difference $U(\alpha)\ne0$ reduces to zero, $a^{m-1}|N(U(\alpha))|$ is a positive integer divisible by $p$. This follows from the resultant for the degree-less-than-$`m`$ list $U$ and $P(x)=U(x)=0$ modulo $p$. The same identity ensures that reduction on the native group is well defined: an integral list vanishing at $\alpha$ is an integral multiple of primitive $P$. A nonzero kernel difference therefore has norm at least $(p/E)^{1/d}$ in the gauge of the product body.

If $(J-1)^d E<p$, all cap-$`(J-1)`$ values lift exactly, since a difference has coordinate bounds $(J-1)s_i$. The two-place digit identity gives $S+JS=(J^2-1)A$. Using (3) and (4) twice yields $\ln R\ge\ln V-o(m)$ uniformly, since $d\le m/2$ and $`\|P\|_1/J=o(1)`$. Otherwise, packing disjoint translates of half the separation body in a single fiber shows that its size is at most $(1+2J(E/p)^{1/d})^d\le3^dJ^d E/p$. Formula (4) now gives $\ln|S|\ge L+\ln V-\ln E-O(d)-o(m)$. Consequently

~~~math
       \ln R\ge L-2dH-O(d\ln m)-o(m)
             \ge L-T-o(L)=(1/2-o(1))L .
~~~

Here $V\ge M(P)^{m-d}$, $2dH\le mH\le T$, and $d\ln m=O((L/m)\ln m)=o(L)$. As $m=o(n)$ this proves the uniform lower bound in both cases.

## An additive constant in the width

We now prove the same lower bound assuming just $m\ge\lceil\sqrt n\rceil+16$. In the filtration take $e^w=J$ and set

~~~math
 C=(1-e^{-1/(2e)})^{-1},\qquad T'=T+m(\pi+\ln C).
~~~

At every width $u\le m$, including when the high rank is zero, one has

~~~math
              T'\ge k_u\ln J+\ln\det B_u.                               \tag{5}
~~~

To see this let $`\rho_s(B)=\sum_{b\in B}\exp(-\pi\|b\|_2^2/s^2)`$ and let $E_u$ denote the projected high lattice. Both $E_u/J$ and $`J B_u^*`$ are weakly stable, that is, every sublattice has determinant at least one. For the second assertion use the volume duality of primitive sublattices and orthogonal quotients of $B_u$. The Gaussian mass of a rank-$`r`$ weakly stable lattice at parameter one is at most $C^r$ by the reverse Minkowski estimate. The Gaussian mass of a translate is at most the centered mass by Poisson summation. Thus decomposing into fibers above $E_u$ gives

~~~math
 \rho_J(\Lambda_u)\le\rho_J(B_u)\rho_J(E_u)
 \le\frac{J^{u-k_u}}{\det B_u}\, C^u,
~~~

where Poisson summation on $B_u$ produces $`\rho_1(JB_u^*)`$. A fiber of the $J$-digit box at width $u$ has at most $e^{\pi u}\rho_J(\Lambda_u)$ points: subtract one representative and every coordinate difference is smaller than $J$. Dividing the $J^u$ words by this bound proves (5). [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=20)

Rank zero would give $\det B_u=p$, contradicting (5) as $T'=L/2+O(m)$. Also

~~~math
     m\ln2-2T'/m\ge(m-n/m)\ln2-h_0-2(\pi+\ln C)>\ln 1000
~~~

eventually, since $m-n/m\ge30$ eventually, $C<6$ and $h_0<0.164$. Thus all $k_u\le T'/\ln J<m/2$. The same padding, saturation and last-pair argument supplies $P$ with $d\le T'/\ln J$ and $H\le T'/m$ by (5). Cyclotomic exclusion still applies since $T'/\ln J\le(1/2+o(1))n/m$. The coefficient estimate improves the fixed ratio to $`\|P\|_1/J\le1/1000`$, using $H+d\ln2\le2T'/m$.

In the exact lifting case (4) gives $R\ge(1-1/1000-3/J)^{2d}V$. For a unit,

~~~math
      \ln V\ge mH_*+d(\tfrac12\ln2-2h_0)>mH_*+d/100 .
~~~

This uses $m\ge2d$, $`H\ge H_*`$, and $`H_*\le h_0`$. The nonunit bound $(m-d)\ln2$ exceeds the same right side. Since $2\ln(1-1/1000-3/J)>-1/100$ eventually, the volume gain pays the full rounding loss and gives $`\ln R\ge mH_*`$. In the other case (4) loses at most $O(d)$ in the log count, and $2dH\le T'$. Thus $\ln R\ge(1/2-o(1))L$ as before. This proves the additive-constant assertion.

## Attainment along split primes and a lower width obstruction

The centered intersection is at least $R$: choose a largest fiber of $(u,v)\mapsto u+Jv$ on $S^2$ and subtract one pair in it. For the matching upper bound fix a nontorsion unit of measure $M<2$ and degree $d$. At sufficiently large completely split primes each scalar root has order at least $n$, since for $1\le k<n$ one has $0<|N(\alpha^k-1)|\le 2^d M^k<p$. At such a root, every congruence $u=Jv$ with $u,v\in D$ lifts at width $m$: the coefficient bound for the difference is $O(J^2)$, giving absolute norm at most $(O(J^2)m)^d M^m<p$ since the source is fixed and $m=o(n)$. Now the native representative of $v$ lies in the box of radii $s_i$ because $u$ has bounds $(J-1)s_i$. Norm separation for nonzero integral differences bounds their number by $O_d(\prod_i s_i)\le O_d(m^d M^m)$. The positive-density split primes survive any density-one restriction. Taking the infimum proves both equalities. The largest fiber and normalized additive energy lie between the same two quantities, so they also have this limit. [Fiber inequalities](overlap-between-two-adjacent-blocks-of-binary-digit-places.md)

In the other direction, if $\limsup m^2/n<1/2$ then at every sufficiently large prime some eligible mark gives $|D\cap JD|=1$. There are at most $(2J^2)^m$ nonzero possible differences of two full two-place words. Each difference has coefficients of modulus below $p$ and rules out at most $m$ residues as roots. Excluding all these roots and the fewer than $n^2$ residues of order below $n$ still leaves an eligible mark because $m(2J^2)^m+n^2<p$. Every two-place word is then distinct there, so a centered overlap would give equality of the two component words and thus the zero difference. This leaves an interval between the proven obstruction and the width in (1).

## A comparison at the same multiplier with the ordinary binary word

Take $m=\lceil\sqrt n\rceil+16$. There is a pointwise consequence with an effective onset. At every eligible prime with $n\ge4096$, if $R\le\tau^m$, the recovered polynomial is that of a nontorsion unit and satisfies

~~~math
                 \ln R\ge m\ln M(P)+d/100,\qquad M(P)<\tau .           \tag{6}
~~~

In particular a single eligible mark passing $|D\cap JD|\le\tau^m$ at such a prime would exhibit a strict improvement on $\tau$ in degree at most $m/2$. Conversely each fixed unit with measure strictly smaller than $\tau$ gives passing marks at every sufficiently large completely split prime by the upper estimate above.

Here are numerical bounds verifying the onset. For $t=\sqrt n\ge64$ one has $t+16\le m\le t+17$, $m-n/m\ge28$, and $L/(2m)>0.26t$. Use $\pi+\ln C<5$ and $h_0<0.164$. Then $m\ln2-2T'/m>\ln1000$ and $d\le T'/\ln J<t/2+7.4<\sqrt{n/2}$, which excludes a cyclotomic factor. Rank zero in (5) is impossible as $T'<L$. In the branch $(J-1)^d E\ge p$, (4) and packing give $\ln R\ge L-2dH-2d\ln(6m)$. This exceeds $mh_0$ because $2dH\le T'$, $6m<8t$, and $5+1.5h_0+\ln(8t)<0.26t$ for $t\ge64$.

In the other branch write $b=(\ln2)/2+2\ln(1-1/1000-3/J)>2h_0+1/100$. A nonunit has $\ln R\ge(m-d)\ln2+2d\ln(1-1/1000-3/J)>mh_0$. For a unit $\ln R\ge (m-2d)H+db$. Thus $H\ge h_0$ is impossible, and rearranging the same inequality proves (6).

Let $A_k(x)$ now denote the **ordinary** subset sums with digits zero and one through width $k$. At the same multiplier, for every $k$ with $\ln(1+2k)/k\le1/(200m)$, native norm packing gives

~~~math
     \frac{\ln |A_k(x)|}{k}\le H+\frac{d\ln(1+2k)}k
                  \le \frac{\ln R}{m}-\frac{d}{200m}.                 \tag{7}
~~~

In particular $k=n$ is allowed for every $n\ge10^8$, since $m\le1.01\sqrt n$ and $\ln(1+2n)/\sqrt n$ is decreasing there. Even all equalities of binary words through that width lift: $n^d M^{n-1}<p$ follows from $d\le m/2$ and $H<h_0$. Thus a small square-root-width overlap forces a small ordinary subset-sum count at the full prime width, at the very same multiplier. The estimate is one-sided and retains a degree-dependent strict margin.
