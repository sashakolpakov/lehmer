# The least torus measure of a second section through a marked power

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, let $P$ be its monic minimal polynomial, and put $H=m(P)$ and $\Delta=\operatorname{disc}P$. Write $m$ for logarithmic Mahler measure, with Haar probability on each circle. We seek an integral Laurent polynomial $G(T,Y)$ with $G(\alpha,\alpha^N)=0$ such that $G(\alpha,Y)$ is not identically zero. The qualification excludes multiples of $P(T)$ which impose no condition on the second coordinate.

For every integer $N\ge1$ there is such a $G=A(T)-Y B(T)$, with $\deg A,\deg B<d$ and $B(\alpha)\ne0$, satisfying
\[
 m(G)\le L_N:=\frac{NH}{d}+\ln d-\frac{\ln|\Delta|}{2d}+2H+\tfrac32\ln 2.
 \tag{1}
\]
Conversely, any such nonzero equation of $T$-width $w$ and $Y$-width $b$, with arbitrary integral coefficients and any number of terms, satisfies
\[
 m(G)\ge (N-w)H/d-(w+b)\ln2.
 \tag{2}
\]
Thus, for a fixed $\alpha$, the infimum over linear equations of $T$-width $<d$, divided by $N$, tends to $H/d$, the absolute logarithmic height of $\alpha$. Even allowing varying widths $w+b=o(N)$ cannot lower that slope. The conclusion depends on keeping the original algebraic input fixed in this limit; (1) and (2) are the estimates for varying inputs.

## A small equation from the multiplication lattice

In the power basis of $\mathbb Z[\alpha]$, let $M$ be the integral matrix of multiplication by $\alpha$ on coefficient columns. Its graph $\{(v,M^Nv):v\in\mathbb Z^d\}$ has covolume $\det(I+(M^N)^*M^N)^{1/2}$ in its real span. If $\alpha_1,\ldots,\alpha_d$ are the distinct conjugates, the evaluation matrix $V=(\alpha_i^j)_{1\le i\le d,\ 0\le j<d}$ satisfies $VM^N=\operatorname{diag}(\alpha_i^N)V$ and $|\det V|=|\Delta|^{1/2}$. For every $k$, Hadamard on each $k$-row Gram minor gives
\[
 \|\wedge^k V\|_{\rm op}\le\|\wedge^k V\|_{\rm HS}
 \le {d\choose k}^{1/2}d^{k/2}\exp((d-1)H).
\]
Indeed row $i$ has squared norm at most $d\max(1,|\alpha_i|)^{2(d-1)}$, and Cauchy–Binet sums the Gram minors. The singular-value identity
$\|\wedge^k V^{-1}\|_{\rm op}=\|\wedge^{d-k}V\|_{\rm op}/|\det V|$
and the upper bound $e^{NH}$ for every exterior power of the diagonal matrix now give
\[
 \max_k\|\wedge^k M^N\|_{\rm op}\le
 2^d d^{d/2}\exp(NH+2(d-1)H)/|\Delta|^{1/2}.
\]
For any matrix the square root of $\det(I+A^*A)$ is at most $2^{d/2}\prod_i\max(1,\sigma_i(A))=2^{d/2}\max_k\|\wedge^k A\|_{\rm op}$. Minkowski's convex body theorem supplies a nonzero graph vector of Euclidean length at most $\sqrt d$ times the $d$-th root of the graph covolume: the Euclidean unit ball contains the cube of side $2/\sqrt d$ in an orthonormal basis of the span. Its first component represents $B$ and its second represents $A$, giving $A(\alpha)=\alpha^N B(\alpha)$, with $B(\alpha)\ne0$ by the power basis. The squared $L^2$ norm on the two-torus of $A-YB$ is exactly the squared vector length. The geometric mean is at most this quadratic mean. This proves (1), including the stated upper bound $e^{L_N}$ on the coefficient two-norm.

## The lower bound for all fibers

Multiply $G$ by a Laurent monomial to arrange $0\le\deg_T\le w$ for its exponents and $0\le\deg_Y\le b$. In the specialization $G(\alpha,Y)$ let $j$ be the highest nonvanishing coefficient index and $g_j(T)$ that coefficient polynomial before specialization. At every conjugate $\alpha_i$ the specialization has the same degree $j$, contains the root $\alpha_i^N$, and has leading coefficient $g_j(\alpha_i)$. By Jensen in $Y$,
\[
 \sum_i m_Y(G(\alpha_i,Y))\ge \ln|N_{\mathbb Q(\alpha)/\mathbb Q}g_j(\alpha)|+NH\ge NH,
\]
since the norm is a nonzero integer. Each of these fiber measures is at most $\ln\|G\|_1+w\ln^+|\alpha_i|$, where $\|\cdot\|_1$ is the sum of absolute coefficients. To compare with torus measure, for each nonzero $Y^s$ row apply the one-variable elementary symmetric coefficient bound pointwise on the $T$-circle and take log means. This gives $m(g_s)\le m(G)+\ln {b\choose s}$. The same bound on the individual coefficients of $g_s$ gives $\|g_s\|_1\le2^w\exp(m(g_s))$. Summing in $s$ yields $\ln\|G\|_1\le m(G)+(w+b)\ln2$. Summing the fiber upper bounds proves (2).

## The common factor at the original section

Now assume $P$ is reciprocal of degree $d=2u\ge4$. For $N\ge u$ take the [canonical section](../../solved-conjectures/research/lehmer-mahler-measure/every-reciprocal-unit-as-a-factor-of-a-separated-quadratic-section.md)
\[
 S_N(T)=T^{2N}-T^N C_N(T+T^{-1})+1,
\]
where $C_N$ is the remainder of the $N$-th trace polynomial modulo the degree-$u$ trace polynomial of $P$. Thus $\deg C_N<u$, $S_N$ is monic of degree $2N$ with constant one, and $P\mid S_N$.

For **every** $N\ge u$ one additional coefficient position suffices to obtain an exact gcd. In (1) replace $A$ by $A+tP$, where $t$ ranges over the integers $0,\ldots,2N+1$. At each root $\gamma$ of $S_N$ outside $P$ at most one value of $t$ can give $A(\gamma)+tP(\gamma)-\gamma^NB(\gamma)=0$. There are at most $2N-d$ such roots. At $\alpha$ at most one more value makes the derivative in $T$ of $A(T)+tP(T)-T^N B(T)$ vanish, since $P'(\alpha)\ne0$. This same simplicity then holds at every conjugate. Hence some $t$ gives
\[
 \gcd_{\mathbb Q[T]}(S_N(T),G_t(T,T^N))=P,\qquad
 G_t=A+tP-YB,\qquad m(G_t)\le
 \ln\big(e^{L_N}+(2N+1)2^d e^H\big).
 \tag{3}
\]
Indeed $\|P\|_2\le\|P\|_1\le2^d e^H$. The two-variable fiber at $\alpha$ is unchanged. Thus exact isolation at every $N$ also has optimal limiting slope $H/d$ when a $T$-width of $d$ is allowed.

For inputs with no root-of-unity ratios between distinct conjugates, the original equation from (1) already isolates $P$ at $T$-width $<d$ for all sufficiently large primes $N$ (threshold depending on $P$). The $Y$-resultant of $A-YB$ and the canonical quadratic is
$A^2-C_N(T+T^{-1})AB+B^2$. It is nonzero because the canonical quadratic is absolutely irreducible at these primes, and its Laurent width is at most $2(d-1)+2(u-1)=3d-4$. Any common irreducible factor of the two specializations divides this resultant up to a Laurent unit, including if $A$ and $B$ share a root. The [bounded-degree exclusion](../../solved-conjectures/research/lehmer-mahler-measure/every-reciprocal-unit-as-a-factor-of-a-separated-quadratic-section.md#isolating-the-prescribed-factor-by-degree) leaves only $P$, simple in $S_N$, at threshold $3d$. Earlier [consecutive canonical sections](../../solved-conjectures/research/lehmer-mahler-measure/isolating-a-reciprocal-polynomial-by-consecutive-trace-sections.md) give a different exact gcd construction.

For a fixed Salem input, $H=\ln\max_i|\alpha_i|$ and the archived canonical construction has middle coefficient height of exponential rate $H$. Its two-variable measure has the same slope: Jensen in $Y$ bounds the measure above by $\ln(2+\|C_N(T+T^{-1})\|_1)$ and below by $m(C_N(T+T^{-1}))-\ln2$, with the latter within $O_P(1)$ of the log of the largest middle coefficient by the one-variable coefficient bound. The archive's comparison at a maximal-modulus root and its interpolation upper give this last log as $NH+O_P(1)$. The linear equation (3) therefore isolates the same factor with $1/d$ of that slope. The estimates do not give a uniform lower bound for $H$ when $d$ varies.

## A lower bound independent of the second degree

In fact, writing $K_P=\ln\max_{|z|=1}|P(z)|$, one has
\[
                   m(G)\ge (NH-wK_P)/d.                                  \tag{4}
\]
There is **no bound** on the exponents of $Y$ in (4). To prove it, shift by Laurent monomials as before and put $\mathcal R(Y)=\operatorname{Res}_T(P,G(T,Y))$. This is the product of the nonzero $G(\alpha_i,Y)$. The fiber lower bound above gives $m_Y(\mathcal R)\ge NH$. For generic $y$ on the circle factor $G(T,y)=c\prod_{j=1}^{w'}(T-z_j)$ with $w'\le w$. The maximum principle applied to $P$ on the closed disk and to its reversal on that disk gives $|P(z)|\le e^{K_P}\max(1,|z|)^d$ for every complex $z$. The opposite product formula for the same resultant now gives $\ln|\mathcal R(y)|\le wK_P+d\,m_T(G(T,y))$. Integration proves (4). Thus even arbitrary growth of the second degree cannot beat the fixed-source slope $H/d$ when $w=o(N)$.

For a bound using only the source discriminant, measure and degree, put $\rho=e^{-1/d}$ and $J=\ln(1/(1-\rho))\le\ln(2d)$. Then
\[
 K_P\le H+\tfrac12+
 \sqrt{J\,\big[dJ+(d-1)/2+2(d-1)H-\ln|\Delta|\big]}.                   \tag{5}
\]
Indeed fold each exterior root into the disk by sending $\alpha_i$ to $z_i=1/\overline{\alpha_i}$, and put $z_i=\alpha_i$ at the other roots. On the circle $|P(t)|=e^H\prod_i|1-z_i\overline t|$. Smoothing each factor uses $|1-\rho z|\ge\sqrt\rho\,|1-z|$ for $|z|\le1$ and costs at most $1/2$ in total logarithm. The logarithm of the smoothed product is at most $\sqrt{J\mathcal E}$ by Fourier expansion and Cauchy–Schwarz, where $\mathcal E=\sum_{j\ge1}\rho^j|\sum_i z_i^j|^2/j=-\sum_{i,h}\ln|1-\rho z_i\overline z_h|$.
The diagonal terms cost at most $dJ$. Before smoothing, the off-diagonal modulus $|1-z_i\overline z_h|$ is at least $|\alpha_i-\alpha_h|/[\max(1,|\alpha_i|)\max(1,|\alpha_h|)]$. This is equality for a mixed pair, and for a pair on one side follows from $|1-u\overline v|\ge|u-v|$ in the disk. Off-diagonal smoothing adds at most $d(d-1)(-\ln\rho)/2=(d-1)/2$. The product of all ordered off-diagonal root differences has modulus $|\Delta|$. These estimates imply (5). At bounded $H$ this gives $K_P=O(\sqrt d\ln(2d))$ uniformly for the inputs here since $|\Delta|\ge1$. The same $e^{K_P}$ can replace $2^d e^H$ in (3).
