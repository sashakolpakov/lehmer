# Integral bases on a growing grid of intervals

## A bound uniform in the number of blocks

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with monic minimal polynomial $P$, log Mahler measure $H$ and absolute logarithmic height $h=H/d$. For integers $k\ge2$, $q\ge b\ge1$ put

~~~math
 \begin{aligned}
       I&=\{u+qv:0\le u\lt b,\ 0\le v\lt k\},\qquad J=\ln(2bk),
       \\ \phi(k)&=\left(\frac{\ln\ln(3k)}{\ln(3k)}\right)^3,\qquad
       \psi(k)=\frac{\phi(k)}{k\ln(3k)} .
 \end{aligned}
~~~

**Theorem.** Fix $`0<\delta\le1`$. Take any prime $\ell$, write a bar for reduction modulo $\ell$ and put

~~~math
        A=1+\frac{J}{\ln\ell},\qquad B=1+\frac{\ln(3k)}{\ln\ell},
        \qquad \eta=\frac{\phi(k)}{kB}.
~~~

Suppose $`g\in\mathbb F_\ell[T,U]`$ is nonzero, $`\deg_T g<b`$, $`\deg_U g<k`$ and

~~~math
                  \deg\gcd(\bar P(T),g(T,T^q))\ge\delta d .
~~~

Then there are constants $`C_\delta,c_\delta>0`$ depending only on $\delta$ such that

~~~math
          \boxed{\displaystyle
             d\ge C_\delta\, b A J/\eta
                        \quad\Longrightarrow\quad qh\ge c_\delta\,\eta.}   \tag{1}
~~~

This includes multiple roots. It extends the [bound for a fixed number of blocks](a-height-gap-from-a-fraction-of-the-residual-roots.md#a-modular-common-divisor) to growing $k$. A comparison of two lattices over a discretely valued field forces a positive fraction of the roots of an auxiliary polynomial to pass a local test. A count by distance among the roots saves another factor of $k$ in the discriminant estimate.

**Every prime at once.** Since $A\ll J$ and $\eta\gg\psi(k)$, a sufficient degree condition independent of $\ell$ is $`d\ge C'_\delta b J^2/\psi(k)`$, with conclusion $`qh\ge c'_\delta\psi(k)`$. At $\delta=1$ a dependence of the powers $\alpha^i$ for $i\in I$ modulo $\ell$ in the full order $\mathbb Z[\alpha]$ gives exactly such a $g$, by monic division. Thus if $`d\ge C'_1 b J^2/\psi(k)`$ and $`qh<c'_1\psi(k)`$, these $bk$ powers extend to a $\mathbb Z$-basis of $\mathbb Z[\alpha]$. Indeed their matrix in the power basis has full column rank at every prime, so every Smith invariant factor is one. This also gives independence modulo every integer greater than one, including after translating the grid.

## How many intervals fit at a fixed multiple of the degree

Fix $K>0$. As $H\to0$, the integral basis conclusion holds simultaneously for

~~~math
 \begin{gathered}
       kq\le Kd,\qquad
       2\le k\le\exp\left(c_K H^{-1/4}\ln^{3/4}(1/H)\right),
       \qquad q\ge b\ge1,
                  \\ b\le\frac{c_0 d\,\psi(k)}{\ln^2(2d)}
 \end{gathered}                                                       \tag{2}
~~~

with a small absolute $`c_0>0`$ and a small $`c_K>0`$ depending only on $K$. Indeed $bk\le d$ and the degree condition holds. A dependence would require $`KH\ge c'_1 k\psi(k)`$. The function $(\ln t)^3/t^4$ is decreasing for large $t$. At the indicated upper cutoff, with $t=\ln(3k)$, its ratio to $H$ tends to $`1/(64c_K^4)`$. This excludes dependence by taking $`c_K`$ small enough, with bounded $k$ immediate. The [one-variable measure bound (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives $H^{-1/4}\ln^{3/4}(1/H)=O((\ln d)^{3/4})$. Thus the width cutoff in (2) is $d^{1-o(1)}$ even at the largest allowed number of blocks.

## The auxiliary polynomial

Fix $\delta$ throughout, allowing implicit constants to depend on it. Argue by contradiction along a sequence with $d\eta/(bAJ)\to\infty$ and $qh=o(\eta)$. Then $d/(bkAJ)\to\infty$ and $kqh\to0$. The substitution $U=T^q$ preserves distinct monomials, so $`\delta d\le (k-1)q+b-1<kq`$ and eventually $`\deg_U g\ge1`$. We may assume $J\to\infty$ by passing to a subsequence. Indeed if $k,b$ stay bounded, enlarge $b$ to $\lfloor\sqrt d\rfloor$ and recompute $J,A$. The limits and $q\ge b$ persist.

Set $\rho=\delta/2$. Lift $g$ with coefficients in $`\{0,\ldots,\ell-1\}`$ and denote the lift by $\widetilde g$. For at least $\rho d$ conjugates $`\zeta_i`$ in $`\overline{\mathbb Q}_\ell`$ we have $`v_\ell\widetilde g(\zeta_i,\zeta_i^q)\ge\rho`$ by the [gcd estimate (3)](a-height-gap-from-a-fraction-of-the-residual-roots.md#from-polynomial-gcd-to-small-values-at-embeddings), using $`v_\ell(\ell)=1`$. Call these rows good. Write

~~~math
          t=\lceil1/\rho\rceil,\qquad
          f=\widetilde g^{\,t},\qquad r=\deg_U f,\qquad b_0=tb .
~~~

Thus $`1\le r<tk`$, $`\deg_T f<b_0`$, the leading coefficient in $U$ has Gauss norm one, and $`\gamma_i=f(\zeta_i,\zeta_i^q)/\ell`$ is integral on all good rows.

For a rectangle $`0\le u<X`$, $`0\le v<Y`$ put

~~~math
        N=XY,\qquad D(X,Y)=\tfrac12\ln N+(X+qY)h .
~~~

Use the [good row determinant comparison (5)](a-height-gap-from-a-fraction-of-the-residual-roots.md#a-rectangle-with-only-some-good-rows) at $(T,U)=(\alpha,\alpha^q)$. If the monomial values are independent over $\mathbb Q$ but their columns on all good rows together are spanned modulo $\ell^a$ by $`s_0`$ integral columns with integral coefficients for the valuation, then

~~~math
                       (\rho-s_0/N)a\ln\ell\le D(X,Y).              \tag{3}
~~~

Indeed the same comparison there uses a uniformizer with $`s`$th power $\ell$. Modulo $\ell^a$ the guaranteed valuation is $a$. In general, if the rational rank is $R$, the log covolume of the lattice of exact integral relations is at most $R D(X,Y)$ by the [second determinant comparison (3)](a-uniform-height-gap-for-regular-grids-at-every-prime.md#two-determinant-comparisons).

Set $a=\lceil100 A/\rho\rceil$, $`X_0=\lceil16ab_0/\rho\rceil`$, $`Y_0=\lceil16ar/\rho\rceil`$. All translates of $f^a$ with starts $`0\le u<X_0-ab_0`$, $`0\le v<Y_0-ar`$ vanish modulo $\ell^a$ on the good rows. Their distinct leading monomials with unit coefficients leave at most a fraction $\rho/8$ of the columns needed to span the rectangle modulo $\ell^a$. Here we use that the leading monomial of $\widetilde g$ has coefficient prime to $\ell$ and that leading monomials multiply. But $`D(X_0,Y_0)\le J/2+o(J)`$ since $A\ll J$ and $kqh\to0$. Thus (3) gives an exact rational relation.

Take a primitive irreducible integral factor $F(T,U)$ of that relation vanishing at the point. Write

~~~math
                b_1=1+\deg_T F\le X_0=O(bA),\qquad
                1\le m=\deg_U F\lt Y_0=O(kA).
~~~

Here $`X_0=o(q)`$ and $`X_0<d`$, so $F$ depends on $U$ and cannot be cyclotomic in a monomial up to a Laurent unit. Indeed a character with nonzero $U$-exponent and $T$-exponent of absolute value less than $q$ takes a nontorsion value. If

~~~math
                          Xm+Yb_1\lt d,                                \tag{4}
~~~

every rational relation on the rectangle is divisible by $F$, since its resultant with $F$ in $U$ vanishes at $\alpha$ and has degree less than $d$.

Write $m(F)$ for log Mahler measure in both variables. We claim

~~~math
                              m(F)=o(m\eta).                         \tag{5}
~~~

Fix any large constant $`A_0`$ and take $`L'=\lceil A_0(1+J/(m\eta))\rceil`$, $`X=L'b_1`$, $Y=L'm$. The degree test (4) holds since

~~~math
        2L'b_1m=O_{A_0}(bkA^2+bAJ/\eta)=O_{A_0}(bAJ/\eta).
~~~

The [translated polynomial basis argument](a-uniform-height-gap-for-regular-grids-at-every-prime.md#a-larger-rectangle-gives-the-contradiction) gives $R\le2N/L'$ and log covolume at least $(N-R)m(F)$ for the exact relation lattice. Thus the second determinant comparison gives

~~~math
          m(F)\le\frac4{L'}\big(\tfrac12\ln N+L'(b_1+qm)h\big)
                     \le\frac{6+o(1)}{A_0}m\eta+o(m\eta).
~~~

Here $\ln N\le3J+o(J)$ since $`b_1m=O(bkJ^2)`$ and $1/\eta\ll k\ln^4(3k)$. Also $`b_1=o(q)`$ and $qh=o(\eta)$. Sending $`A_0`$ to infinity after the sequence limit proves (5). In particular $m(F)=o(A)$ since $m=O(kA)$ and $k\eta=O(1)$.

## The number of roots close to the congruence

Give $\mathbb Q(T)$ the $\ell$-adic Gauss absolute value, the maximum of the coefficient absolute values on polynomials with $`|\ell|_\ell=1/\ell`$. Write $`K_\ell`$ for its completion, $\mathcal O$ for the valuation ring and $`v_\ell`$ for the additive valuation normalized by $`v_\ell(\ell)=1`$. This is a complete discretely valued field with uniformizer $\ell$. Use the extended absolute value on its algebraic closure.

Let $`u_i`$ be the $m$ distinct roots of $F$ in $U$ over that closure. Put $`M_i=\max(1,|u_i|_\ell)`$ and

~~~math
     \delta_i=\sum_{j\ne i}\log_\ell\frac{M_i M_j}{|u_i-u_j|_\ell},
     \qquad
     e=\#\{i:|f(T,u_i)|_\ell\le\ell^{-1/2}\}.
~~~

The $`\delta_i`$ are nonnegative. With $`\Delta(T)=\mathop{\mathrm{disc}}_U F`$,

~~~math
       \left(\sum_i\delta_i\right)\ln\ell
          \le m(\Delta)\le m\ln m+2(m-1)m(F).                        \tag{6}
~~~

Indeed in the discriminant product the extracted $`M_i`$ factors together with the leading coefficient give the Gauss norm of $F$ to power $2m-2$, at most one. Thus the first bound follows by divisibility of the coefficients and nonnegativity of log measure of a nonzero integral polynomial. The upper bound is the [ordinary Vandermonde estimate (6)](a-uniform-height-gap-for-regular-grids-at-every-prime.md#a-discriminant-with-quadratic-divisibility). Since $\ln m\le J+o(J)$ and $m(F)=o(A)=o(J)$, we get $`\sum_i\delta_i\le2mJ/\ln\ell\le2mA`$ for large inputs. Thus at most $\rho m/8$ indices have $`\delta_i>16A/\rho`$.

In the $m$-dimensional $`K_\ell`$-algebra $`K_\ell[U]/(F)`$ let $w$ denote the class of $U$, and put $V=f(T,w)/\ell$. Define the two full $\mathcal O$-lattices

~~~math
       E=\sum_{i=0}^{m-1}\mathcal O w^i,\qquad
       E_L=\sum_{j=0}^L V^j E,\qquad L=4a .
~~~

Let $s$ be the number of elementary divisors of $`E\subseteq E_L`$ with valuation strictly less than $a$. We claim

~~~math
                                s\le e+\rho m/8 .                    \tag{7}
~~~

Choose a Smith basis $`\beta_i`$ of $`E_L`$ so that $`\ell^{\nu_i}\beta_i`$ form a basis of $E$, with $`\nu_i<a`$ for $i\le s$. Call an index exceptional if $`\delta_i>16A/\rho`$ or $`|f(T,u_i)|_\ell\le\ell^{-1/2}`$. Suppose $s>e+\rho m/8$. Over the algebraic closure take a nonzero linear combination $y$ of the first $s$ dual basis vectors, written in the evaluation basis as

~~~math
                       y=\sum_i c_i\,\mathrm{ev}_{u_i},
~~~

with $`c_i=0`$ at every exceptional index. This is possible by dimension, since the distinct roots give a basis of evaluations after scalar extension. Scale the coefficients in the Smith dual basis to have maximum absolute value one. Thus $y$ is integral on $`E_L`$ and takes a value of valuation less than $a$ on $E$.

For each nonexceptional $i$ put $`V_i=f(T,u_i)/\ell`$, so $`|V_i|_\ell>\ell^{1/2}`$. Apply $y$ to $V^L$ times the interpolation polynomial $`\prod_{j\ne i}(w-u_j)/(u_i-u_j)`$. Since $y$ is integral on every $V^Lw^j$ for $`0\le j<m`$, we get

~~~math
           |c_i V_i^L|_\ell\le
                     \prod_{j\ne i}\frac{M_j}{|u_i-u_j|_\ell}
                     =\ell^{\delta_i} M_i^{1-m}.
~~~

Hence $`|c_i|_\ell M_i^{m-1}\le\ell^{16A/\rho-L/2}\le\ell^{-a}`$. Summing in the ultrametric norm, $y$ has valuation at least $a$ throughout $E$, a contradiction proving (7).

## Returning the lattice calculation to the actual powers

We next prove $s\ge\rho m/2$. To retain the dependence on $k$, we count polynomial relations on all columns together.

In the power basis $1,w,\ldots,w^{m-1}$ choose an $m$-tuple $\mathcal B$ among the columns $w^i V^j$ for $`0\le i<m`$, $0\le j\le L$ maximizing the Gauss absolute value of the determinant. It is a basis of $`E_L`$ by Cramer's rule. Let $C$ be the matrix of the original $m$ columns $w^i$ in this basis. Its entries are integral at the Gauss valuation. Choose a minor of $C$ of order $s$ of largest absolute value, taking the empty minor if $s=0$. Replace the corresponding $s$ columns of $\mathcal B$ indexed by the minor's rows by the original columns indexed by its columns. Call the resulting tuple $\mathcal B'$ and write the $m-s$ unchanged columns as $`w^{i_j} V^{l_j}`$.

In coordinates on $\mathcal B'$ every original column has coefficients of valuation at least $a$ on the unchanged columns. Indeed Cramer's rule gives ratios with the chosen $s$-minor as denominator and, up to sign, a minor of order $s+1$ or zero as numerator. The minimum valuation at order $s+1$ exceeds that at order $s$ by at least $a$ by the Smith invariants of $C$, since invertible integral row and column operations preserve the ideal of minors of each order. When $s=m$ the desired lower bound on $s$ is immediate.

Put

~~~math
       D_1=L(mb_0+rb_1),\qquad
       X=\left\lceil\frac{100D_1}{\rho m}\right\rceil,\qquad Y=m .
~~~

We have $`D_1=O(bkA^2)`$, so $`Xm+mb_1=O(bkA^2)<d`$ by $A\ll J$. Thus (4) gives independence over $\mathbb Q$ by the $U$-degree restriction. Moreover $D(X,m)\le J/2+o(J)$ since $Xm=O(bkJ^2)$, $X=o(d)$, $`\delta d<kq`$ and $kqh\to0$.

Consider the rational space of polynomial identities

~~~math
       \sum_{i=0}^{m-1}P_i(T)U^i+
       \sum_{j=1}^{m-s}Q_j(T)U^{i_j}(f(T,U)/\ell)^{l_j}
                  +\sum_{t'=0}^{rL-1}Z_{t'}(T)U^{t'}F(T,U)=0,        \tag{8}
~~~

with degrees of $`P_i,Q_j,Z_{t'}`$ strictly below $`X,X-Lb_0,X-b_1`$ respectively. A nonpositive cutoff permits only zero. The left side has $T$-degree below $X$ and $U$-degree below $m+rL$. The number of variables minus the number of coefficient equations is at least

~~~math
       mX+(m-s)(X-Lb_0)+rL(X-b_1)-(m+rL)X
                    \ \ge\ (m-s)X-D_1 .
~~~

Projection to the $`(P_i,Q_j)`$ coefficients is injective since $F\ne0$. Intersect this projected space with the integer coordinate lattice. The intersection has the full dimension as rank, and is saturated, so a lattice basis has independent reductions modulo $\ell$.

For every such integral tuple the $`Q_j`$ are divisible coefficientwise by $\ell^a$. Indeed take (8) modulo $F$ over $`K_\ell`$ and compare coordinates on the unchanged columns of $\mathcal B'$. Each $`P_i`$ satisfies $`v_\ell(P_i)\ge0`$, and the original columns have coordinates of valuation at least $a$ there. Therefore $`v_\ell(Q_j)\ge a`$, exactly the claimed coefficient divisibility. In particular on reducing the lattice basis modulo $\ell$, the $`P_i`$ parts alone are independent.

Now specialize (8) at $(\zeta,\zeta^q)$ for all good rows $\zeta$. The last sum is zero because $F$ vanishes at every conjugate of the point. The middle sum has valuation at least $a$ since $f(\zeta,\zeta^q)/\ell$ is integral. Thus the $`P_i`$ give at least $`(m-s)X-D_1`$ relations modulo $\ell^a$ simultaneously on these rows, with independent coefficients modulo $\ell$. A maximal minor is a unit, so simultaneous elimination leaves at most

~~~math
                  sX+D_1\le sX+\rho Xm/100
~~~

generators modulo $\ell^a$. If $`s<\rho m/2`$, (3) contradicts the upper bound on $D(X,m)$. This proves $s\ge\rho m/2$ and hence $e\ge\rho m/4$ by (7).

## A discriminant estimate using all distances

Write $`z_1,\ldots,z_r`$ for the roots of $f$ in $U$, with multiplicities. All are integral at the Gauss valuation since the leading coefficient has norm one. Each of the $e$ selected roots $`u_i`$ with $`|f(T,u_i)|_\ell\le\ell^{-1/2}`$ is also integral and satisfies

~~~math
                           \sum_j v_\ell(u_i-z_j)\ge1/2 .
~~~

Take the list of all selected roots and all $`z_j`$. Use $`v_\ell(0)=+\infty`$. For each entry $x$ put $`n_x(t)=\#\{j:v_\ell(x-z_j)\ge t\}`$ and let $`\tau_x`$ be the first time with $`\int_0^{\tau_x}n_x(t)\,dt=1/2`$. It exists and is at most $1/2$ since the nonincreasing integer count has total integral at least $1/2$. The kernel

~~~math
                  K(x,y)=\min(\tau_x,\tau_y,v_\ell(x-y))
~~~

is positive semidefinite. Indeed integrate over $t\ge0$ the matrix of the equivalence relation $`v_\ell(x-y)\ge t`$ restricted to entries with $`\tau_x\ge t`$, zeroing the other rows and columns. Also $`\sum_j K(x,z_j)=1/2`$ since two entries in the same class at time $t$ have identical counts up through $t$, hence identical stopping decisions up through that time. Cauchy–Schwarz between the sums on the two lists gives

~~~math
                   \sum_{i,i'\ {\rm selected}} K(u_i,u_{i'})
                       \ge \frac{(e/2)^2}{r/2}=\frac{e^2}{2r}.
~~~

The diagonal costs at most $e/2$. On distinct selected roots the contribution to $`\delta_i`$ from $`u_{i'}`$ is at least $`K(u_i,u_{i'})`$ since both roots are integral. Thus (6) gives

~~~math
            \left(\frac{e^2}{2r}-\frac e2\right)\ln\ell
                          \le m\ln m+2(m-1)m(F).                     \tag{9}
~~~

Take $`C_1`$ sufficiently large depending only on $\delta$. For $`m\ge C_1 k B`$ we have $e\ge\rho m/4$ and $`r<tk`$, so the left side of (9) is at least $`c_1 m^2\ln\ell/k`$ with $`c_1>0`$ depending only on $\delta$. We may ensure $m\ln m$ is at most half that bound. Indeed $\ln m/m$ decreases in this range, and $`\ln(C_1 k B)/(C_1 B\ln\ell)\ll(1+\ln C_1)/C_1`$ since $B\ll\ln(3k)$ and $B\ln\ell\ge\ln(3k)$. Hence $m(F)\gg m/k$.

When $`m<C_1 k B`$, we have $m\ll k\ln(3k)$, so the [one-variable measure bound (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives $m(F)\gg\phi(k)$. In both ranges $m(F)\gg m\eta$, contradicting (5). This proves (1).

## Combining primes on the same grid

Let $\mathcal P$ be a nonempty finite set of primes. At each of them suppose the gcd hypothesis of (1) holds with the same $k,b,q,\delta$ but possibly a different polynomial $`g_\ell`$. Define

~~~math
      W=\sum_{\ell\in\mathcal P}\ln\ell,\qquad
      A_*=1+\frac{J}{\max_{\ell\in\mathcal P}\ln\ell},\qquad
      B_*=1+\frac{\ln(3k)}{W},\qquad
      \eta_*=\frac{\phi(k)}{kB_*}.
~~~

Then (1) holds with $`A_*,\eta_*`$ in place of $A,\eta$, with constants depending only on $\delta$. In particular when the product of the primes is at least $k$, the lower bound on $qh$ is of order $\phi(k)/k$.

To verify the uniformity, argue by contradiction with $`d\eta_* /(bA_*J)\to\infty`$ and $`qh=o(\eta_*)`$. Use the largest prime to construct $F$, so $`b_1=O(bA_*)`$ and $`m=O(kA_*)`$. The bound (5) still holds with $`\eta_*`$ since it uses only the degree and height conditions once $F$ is constructed. Thus $`m(F)=o(A_*)`$.

Now keep this one $F$. For any prime $\ell$ in the set use its own good rows and $f$, with $`A_\ell=1+J/\ln\ell`$, $`a=\lceil100A_\ell/\rho\rceil`$ and $L=4a$. The bound after (6) holds with $`A_\ell`$ since $`A_*\le A_\ell`$. The Smith argument is unchanged. The degree cost at (8) is

~~~math
        D_1=O(bk A_* A_\ell),\qquad
        Xm+mb_1=O(bk A_* J)=o(d).
~~~

Also $D(X,m)\le J/2+o(J)$ uniformly since $`m qh=o(A_*)`$. Thus $e\ge\rho m/4$ at each prime. In (9) the divisibilities apply to the coefficients of the **same** nonzero discriminant. They multiply. If $`m\ge C_1 kB_*`$ with $`C_1`$ sufficiently large depending only on $\delta$, this gives

~~~math
            c_1 m^2 W/k\le m\ln m+2(m-1)m(F)
~~~

with $`c_1>0`$ depending only on $\delta$. Since $`B_*W\ge\ln(3k)`$, absorb the first term as in (9). In the other case use $m(F)\gg\phi(k)$ as before. Both cases contradict (5) with $`\eta_*`$.
