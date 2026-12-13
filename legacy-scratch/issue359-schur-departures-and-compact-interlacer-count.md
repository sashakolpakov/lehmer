# A bounded number of non-nearest choices determines an integral interlacer

Fix real $t$, integer $k\ge1$, $u_0=0$ and $u_1=k$. For an integer path $u_2,\ldots,u_{m+1}$ put
$$
 c_0=k,\qquad c_j=(u_{j+1}+u_{j-1}-tu_j)/2,\qquad
 T_{m+1}=(c_{|i-l|})_{0\le i,l\le m}.
$$
Feasibility means $T_{m+1}$ is positive semidefinite. This is equivalent to an even positive circle measure of mass $k$ with the stated cosine moments. Necessity follows from the Gram identity. For sufficiency realize the matrix by Gram vectors. Shifting its first $m$ vectors to its last $m$ vectors is an isometry of their spans. Extend it to a unitary on the joint ambient space and take its spectral measure at the first vector, then average with reflection.

There are $O_k((m+1)^{16k^2})$ feasible prefixes, uniformly in $t$, and $O((m+1)^9)$ when $k=1$. Each is determined by finitely many departures from nearest-integer prediction before a possible uniquely determined singular tail.

## Exact prediction budget

Before choosing $u_{j+1}$ suppose $T_j$ is positive definite. Let $\rho_j=\det T_j/\det T_{j-1}$, with empty determinant one. For $j\ge2$, set $v=(c_1,\ldots,c_{j-1})^\top$, let $Jv$ be its reversal, and put $s_j=v^\top T_{j-1}^{-1}Jv$. At $j=1$ use $s_1=0$, $\rho_1=k$. In the Schur complement of the middle $j-1$ indices of $T_{j+1}$ the two endpoint variances are both $\rho_j$, and the off-diagonal entry is $c_j-s_j$. With $b_j=2s_j+tu_j-u_{j-1}$, $e_j=u_{j+1}-b_j$, we obtain
$$
 |e_j|\le2\rho_j,\qquad
 \rho_{j+1}=\rho_j-e_j^2/(4\rho_j).                                    \tag{1}
$$
Strict inequality gives positive definiteness; equality gives the first singular step. The interval length is at most $4k$. Since $e_j^2=4\rho_j(\rho_j-\rho_{j+1})\le4(\rho_j^2-\rho_{j+1}^2)$, every positive-definite path, optionally including its first singular step, satisfies
$$
 \sum_j e_j^2\le4(k^2-\rho_{\rm last}^2)\le4k^2.                       \tag{2}
$$
Always choose the lower integer at a nearest-integer tie. Every other choice than this deterministic nearest integer costs at least $1/4$ in (2). Thus there are at most $16k^2$ departures on an entire path.

At $k=1$, each departure gives $\rho_{\rm new}\le f(\rho_{\rm old})$, $f(x)=x-1/(16x)$ increasing for $x>0$. Other steps cannot raise $\rho$. Starting at one, successive upper bounds after nine departures, each obtained by rounding $f$ of the preceding bound upwards, are
$$
 .938,\ .872,\ .801,\ .724,\ .638,\ .541,\ .426,\ .280,\ .057.
$$
A tenth departure requires $\rho\ge1/4$, which is impossible. With $b=9$ for $k=1$, $b=16k^2$ otherwise, the number of paths through $m$ choices is at most
$$
 \sum_{r=0}^{\min(b,m)}\binom mr(4k+1)^r .                             \tag{3}
$$
Choose the departure positions, and at each choose the rank of an integer in its ordered interval; any unspecified step uses the deterministic nearest integer. An admissible nonempty interval contains that nearest integer. For a singular prefix, every representing measure is supported on the circle zeros of a nonzero polynomial in the Gram nullspace, of degree at most $j$ at a first singular step of order $j+1$. The first $j$ moments determine all masses on this set by Vandermonde inversion. Thus the measure and all subsequent moments and prospective integers are forced. Failure of integrality ends the path. This rule extends the encoding to singularity without charging further choices.


## Full coefficient vectors at a fixed Salem trace

Let $t=t_d$ be the distinguished trace of a Salem number of degree $2d$, let $p$ be the trace polynomial and $t_1,\ldots,t_{d-1}$ its compact nodes. Put $V_i(X)=p(X)/[(X-t)(X-t_i)]$ and $r(X)=p(X)/(X-t)$. By interpolation and the leading coefficient, a degree-$(d-2)$ polynomial $K$ of positive leading coefficient $k$ strictly interlaces all compact nodes exactly when $K=\sum_{i<d}w_iV_i$ with $w_i>0$, $\sum_iw_i=k$. With $C_j(z+z^{-1})=z^j+z^{-j}$ set
$$
 L(A)=\sum_{i<d}w_i\frac{A(t)-A(t_i)}{t-t_i},\qquad u_j=L(C_j).
$$
Here $L(1)=0$, $L(T)=k$, and $C_0=2$ yields $u_0=0$. For $p(X)=\sum_\ell p_\ell X^\ell$ put $B_a(Y)=\sum_{\ell>a}p_\ell Y^{\ell-a-1}$. The secant of $B_a$ at $t,t_i$ is the $X^a$ coefficient of $V_i$, by evaluating $(p(X)-p(Y))/(X-Y)$ at these two points. Thus the lower coefficients of $K$ are $L(B_{d-3}),\ldots,L(B_0)$. Both $1,T,B_{d-3},\ldots,B_0$ and $1,T,C_2,\ldots,C_{d-1}$ are monic integral bases through degree $d-1$. Therefore these lower coefficients and $u_2,\ldots,u_{d-1}$ are related by a unimodular integral affine transformation; for $d=2$ the path is empty.

The identity $L(TA)-tL(A)=\sum_iw_i A(t_i)$ and $TC_j=C_{j-1}+C_{j+1}$ give $c_j=\sum_iw_i\cos(j\theta_i)$ for $t_i=2\cos\theta_i$. The corresponding matrices are positive definite through order $d-1$ because the even measure has $2d-2$ distinct positive-mass sites. Formula (3) thus bounds the number of actual full integral $K$ by $O_k(d^{16k^2})$, or $O(d^9)$ at $k=1$. A finite procedure enumerates feasible prefixes by (1), recovers each polynomial by the triangular change of basis and checks $K(t_i)/r'(t_i)>0$ on every compact node. The number of prefixes across all depths is $O_k((d+1)^{b+1})$. This counts prefixes for arithmetic evaluation at the supplied algebraic input; a bit complexity bound requires accounting for the cost of each evaluation. The enumeration establishes an upper bound, and allows an empty output.

Recursive integer coefficient intervals for Pisot and Salem numbers occur in work of Dufresnoy and Pisot and Boyd. Guichard and Verger-Gaugry also use Schur–Cohn coefficient restrictions for expansive associations over a prescribed Salem polynomial. Here the cumulative variance loss applies to the affine cosine moments at one target. [Boyd, Pisot and Salem numbers in intervals of the real line](https://doi.org/10.1090/S0025-5718-1978-0491587-8). [Guichard and Verger-Gaugry, On Salem numbers, expansive polynomials and Stieltjes continued fractions](https://doi.org/10.5802/jtnb.923).


## One list as the exterior trace varies

Fix $B>0$ and allow every $t=2\cosh h$ with $0\le h\le B/m$, $m\ge1$. The union of all feasible prefixes has size $O_{k,B}((m+1)^{b+1})$ with the exponent in (3). For a given prefix its true set of trace parameters in this interval is one closed interval, possibly empty or a point: $T_{m+1}$ is affine in $t$ and positive semidefiniteness is convex and closed.

The even representing measure at any feasible parameter, projected onto $[-2,2]$ and denoted by $\mu$, has mass $k$. The recurrence gives $u_j=\int (C_j(t)-C_j(x))/(t-x)\,d\mu(x)$, using the derivative at equality. On $[-2,2\cosh h]$, $|C_j'|\le j^2 e^{(j-1)h}$ since $C_j'(z+z^{-1})=j(z^{j-1}+z^{j-3}+\cdots+z^{1-j})$ and one may take $|z|=1$ or $1\le z\le e^h$. Hence $|u_j|\le k m^2 e^B$ through $j=m$. Moving the parameter by $\Delta$ changes the matrix by operator norm at most $\Delta k(m+1)m^2e^B/2$ by the maximum row sum. Use a grid including the endpoints of mesh at most $\delta_k/[k(m+1)m^2e^B]$ for $\delta_k=1/(1000k)$. The interval has length $2\cosh(B/m)-2=O_B(m^{-2})$, so $O_{k,B}(m+1)$ grid points suffice. At a neighboring grid point adding $\delta_kI$ to the matrix restores positivity. This auxiliary recursion retains $u_1=k$ and every off-diagonal formula, while its initial variance is $k+\delta_k$.

By (2) at most $\lfloor16(k+\delta_k)^2\rfloor=16k^2$ departures are possible per auxiliary path, with $O_k(1)$ choices at a step. At $k=1$ iterating the increasing function $f$ from initial variance $1.001$ gives the successive rounded upper bounds $.939,.873,.802,.725,.639,.542,.427,.282,.061$ after departures, again ruling out a tenth. Combining the grid lists proves the uniform union bound. Filter the candidates by the original affine positive-semidefinite condition to recover the exact intervals. For $B=C\ln(2m)$ with fixed $C$ the list still has polynomial size: the same grid now has $O_{k,C}(m e^B B^2+1)$ points for large $m$ since $2\cosh(B/m)-2=O(B^2/m^2)$. The count imposes no degree bound on the varying trace.

