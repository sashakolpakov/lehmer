# A contour bound for carries at larger widths

Take the [prime-cycle Perron matrices](the-perron-rate-of-a-bounded-carry-in-a-prime-cycle.md#the-matrix-and-its-rate) with $`R=\lfloor n^{3/2}\rfloor`$. The number of powers allowed in the carry can grow nearly quadratically in $\ln n$. The key is that every intermediate carry on a short return has **two** representations. A contour integral recovers the power basis coefficients using both, without dividing by individual root derivatives.

## Larger widths

Explicitly, let $`n=\lceil\log_2p\rceil`$ at an odd prime, and let $x$ have order at least $n$ modulo $p$. For an integer width $w\ge1$ set

~~~math
 C=\left\{\sum_{j=0}^{w-1} c_j x^j\bmod p:
                c_j\in\mathbb Z,\ |c_j|\le n^3\right\}.
~~~

Let $h$ be the minimum of $\ln2$ and the positive log Mahler measures of monic irreducible integral unit polynomials of degree at most $w$ vanishing at $x$ modulo $p$. For independent copies $U,U'$ with masses proportional to $\cos(\theta(j-1/2))\cos(\theta(j+1/2))$ on $[-R,R]\cap\mathbb Z$, where $\theta=\pi/(2R+3)$, form

~~~math
       T_b(y,z)=\Pr(U-U'-b=y-xz\bmod p)\quad(y,z\in C,\ b=0,1).
~~~

For any nonempty product $Q$ of $m$ factors chosen from these two matrices, let $r(Q)=-m^{-1}\ln\rho(Q)$ with $\rho$ the spectral radius.

**Theorem.** There is an absolute $c\gt0$ such that, for all sufficiently large $n$, if an integer $L\ge w$ satisfies

~~~math
                \ln(2L)+\sqrt{w\ln(2w)\ln(2L)}\le c\ln n,             \tag{1}
~~~

then simultaneously for every such product

~~~math
     \boxed{\displaystyle
      \min\{\ln2,r(Q)\}=h+O\left(\frac{w\ln n}{L}\right).}            \tag{2}
~~~

If $h\lt\ln2$, the clipping on the left may be omitted. In particular for every fixed $A\gt0$ there is $`c_A\gt0`$ such that

~~~math
             w\le c_A\left(\frac{\ln n}{\ln\ln n}\right)^2
       \quad\Longrightarrow\quad
          \min\{\ln2,r(Q)\}=h+O_A((\ln n)^{-A}).                      \tag{3}
~~~

Take $`L=\lceil(\ln n)^{A+3}\rceil`$ and decrease $`c_A`$. As before, the estimate gives a finite approximation to the local minimum. It leaves open a uniform positive lower bound on that minimum.

## A circle on which the polynomial stays away from zero

Let $F$ be monic integral with simple roots $`\beta_1,\ldots,\beta_d`$, degree $1\le d\le L$, unit constant term and $H=\ln M(F)\le\ln2$. Write

~~~math
       D=d\ln(2d),\qquad V=\ln(2L),\qquad B=V+\sqrt{DV}.
~~~

There is $r\in[1+1/(2L),1+1/L]$ such that

~~~math
                \max_{|z|=r}\big|\ln|F(z)|\big|\ll B.                \tag{4}
~~~

Choose $r$ at distance at least $1/(8dL)$ from every root modulus by deleting intervals of total length at most $1/(4L)$. Put $`b_i=\beta_i/r`$. Fold these numbers into the closed unit disk, taking $`g_i=b_i`$ for $`|b_i|\le1`$ and $`g_i=1/\overline{b_i}`$ otherwise. At $`z=r e^{it}`$,

~~~math
        \ln |F(z)|=d\ln r+\sum_i\ln^+|b_i|
                              +\sum_i\ln|1-g_i e^{-it}|.
~~~

The first two terms are bounded. The nonzero integral discriminant gives

~~~math
          \sum_{i\ne j}\ln\frac1{|1-g_i\overline{g_j}|}
               \le d(d-1)\ln r+2(d-1)H\ll d.                       \tag{5}
~~~

Indeed $`|b_i-b_j|\le \max(1,|b_i|)\max(1,|b_j|)|1-g_i\overline{g_j}|`$. For two points in the disk this follows by squaring and using $`(1-|b_i|^2)(1-|b_j|^2)\ge0`$. Invert both points for the exterior case. With one on each side there is equality.

Use either of the two parameters $\lambda=1-1/(4d^2)$ or $\lambda=1-1/(2d)$. The energy

~~~math
     \sum_{i,j}\ln\frac1{|1-\lambda^2 g_i\overline{g_j}|}
         =\sum_{k\ge1}\frac{\lambda^{2k}}{k}
                              \left|\sum_i g_i^k\right|^2
~~~

is nonnegative and $O(D)$. In fact the diagonal contributes at most $`d\ln(1/(1-\lambda^2))`$. Each off-diagonal term exceeds its counterpart in (5) by at most $-\ln\lambda$, since $`|1-\lambda^2 u|\ge\lambda |1-u|`$ in the disk. Subtracting the energy from (5) and using the same one-sided bound gives, with $`s_+=\max(s,0)`$,

~~~math
 \sum_{i\ne j}\left(\ln
        \frac{|1-\lambda^2 g_i\overline{g_j}|}
             {|1-g_i\overline{g_j}|}\right)_+\ll D.                  \tag{6}
~~~

Take $`s_i=|1-g_i e^{-it}|`$. The choice $\lambda=1-1/(2d)$ in (6) shows there are $O(\sqrt D)$ indices with $`s_i\lt1/(10d)`$. Indeed for any two such indices the denominator is at most $`s_i+s_j\lt1/(5d)`$ and the numerator at least $3/(4d)$.

For the rest of the circle estimate use $\lambda=1-1/(4d^2)$ and $\delta=1-\lambda^2$. The regularized sum satisfies

~~~math
       \left|\sum_i\ln|1-\lambda^2 g_i e^{-it}|\right|
          \le \sqrt{O(D)\ln(1/\delta)}\ll\sqrt{DV}
~~~

by the series for the energy and Cauchy–Schwarz. Set $`a_i=\ln^+(\delta/(2s_i))`$. The choice of $r$ gives $`s_i\ge1-|g_i|\gg1/(dL)`$, so $`a_i\ll V`$. For $i\ne j$ the positive part in (6) is at least $`\min(a_i,a_j)`$, using $`|1-g_i\overline{g_j}|\le s_i+s_j`$. Thus

~~~math
      \left(\sum_i a_i\right)^2
             \ll V\left(\sum_i a_i+D\right),\qquad
                         \sum_i a_i\ll B .
~~~

Finally the change per term before regularization is bounded in the two directions by

~~~math
       \ln\lambda\le
         \ln\frac{|1-\lambda^2g_i e^{-it}|}{s_i}
                      \le\ln(1+\delta/s_i).
~~~

The last bound sums to $O(1)$ over $`s_i\ge1/(10d)`$. On the remaining $O(\sqrt D)$ indices use $`\ln(1+\delta/s_i)\le\ln3+a_i`$. This proves (4).

## Two short representations determine small coefficients

Suppose a residue modulo $F$ has the two Laurent polynomial representatives

~~~math
             f(X)=\sum_{j=0}^{L-1} f_j X^j,\qquad
             g(X)=\sum_{j=1}^{L} g_{-j} X^{-j},
             \qquad |f_j|,|g_{-j}|\le 2R .
~~~

The constant term of $F$ makes $X$ invertible in the quotient. The unique representative $Y$ of degree below $d$ satisfies

~~~math
 \begin{aligned}
       Y(X)&=\frac1{2\pi i}\int_{|z|=r}
          (f(z)-g(z))\frac{F(X)-F(z)}{(X-z)F(z)}\,dz,
              \\ \|Y\|_\infty&\le R\exp(O(B)),
 \end{aligned} \tag{7}
~~~

where the norm is the maximum absolute coefficient. For the first formula take the positive orientation. The $f$ part sums the interpolation terms at roots inside the circle. The negative $g$ part sums those at the exterior roots since its integrand is $`O(|z|^{-2})`$ at infinity, with $X$ fixed. The terms are $`f(\beta_i) F(X)/((X-\beta_i)F'(\beta_i))`$ in both cases since the two representatives agree at every root. Their sum is $Y$ by interpolation.

For the bound, (4) gives $`\|F\|_1\le(d+1)\exp(O(B))`$ by the coefficient formula at radius $r\ge1$. The difference quotient has each coefficient in $X$ bounded by $`r^d\|F\|_1`$. Also $r^L\le e$ gives $`|f(z)|+|g(z)|\ll RL`$. Now apply (4) to the denominator. The polynomial factors in $L$ are absorbed by $V$.

## An upper bound on the cost of staying in the graph

Suppose $h\lt\ln2$ and take a polynomial $F$ realizing $h$ with degree $d\le w$. Write $\alpha$ for a root. Use the [common law for all prescribed bits and shift comparison (7)](the-perron-rate-of-a-bounded-carry-in-a-prime-cycle.md#a-single-law-for-every-prescribed-output). It supplies independent inputs $`V_i`$ on $[-R,R]\cap\mathbb Z$ with a common law and an independent copy $`V_i'`$. For every prescribed bit pattern of length $L$, any sign-symmetric set of difference words $`v_i=V_i-V_i'`$ producing returns inside $C$ has probability under the shifted inputs $`U_i-U_i'-b_i`$ at least $\exp(-O(L/R^2))$ times its probability under those differences.

Use the set with $`\sum_{i\lt L}v_i\alpha^i=0`$. At cut $k$ the carry has representatives

~~~math
          y_k=\sum_{k\le i\lt L}v_i\alpha^{i-k}
                   =-\sum_{0\le i\lt k}v_i\alpha^{i-k}.
~~~

By (7) and (1) each power basis coefficient is at most $n^3$ in modulus for sufficiently small absolute $c$, since $R\le n^{3/2}$. These coefficients are integral by monicity. Reduction at $x$ gives the required return, because $`y_k-\alpha y_{k+1}=v_k`$ and both endpoints are zero.

The number of possible totals $`\sum_{i\lt L} V_i\alpha^i`$ is at most $`(1+2LR)^d e^{Lh}`$ by norm packing. Each embedding has modulus at most $`LR\max(1,|\beta_i|)^L`$ and two different totals have some embedding distance at least one. Pack disjoint open balls of radius $1/2$ in the maximum of the embedding moduli, counting a disk per complex pair. Cauchy–Schwarz now bounds the collision probability below by the reciprocal count. Therefore the zero diagonal entry for every length-$`L`$ product is at least

~~~math
                      \exp(-Lh-O(d\ln n+L/R^2)).
~~~

Repeat $Q$ exactly $L$ times, splitting the resulting word into $m$ blocks of length $L$. Requiring returns on each block and using $`\rho(Q)^L\ge Q^L(0,0)`$ proves $r(Q)\le h+O(w\ln n/L)$.

## A lower bound using short pieces of the product

For this direction the coefficient bound $`3^w`$ in the original matrix argument would require a larger digit interval. We use pieces of length $`l=\lceil\sqrt n\rceil`$ and the [finite sumset estimate (3)](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#an-exact-lower-bound-for-a-finite-sumset).

The [common evaluation for all edges](the-perron-rate-of-a-bounded-carry-in-a-prime-cycle.md#one-common-algebraic-evaluation-for-every-edge) applies here. In fact (1) gives $`w=O((\ln n)^2)`$, so the log resultant bound $`O(w^2+w\ln n)`$ is still $o(n)$ and $2w^2\lt n$. Thus every path between given endpoints with prescribed bits fixes the sum of the inputs $`U_i-U_i'`$ evaluated on powers of a single number $\alpha$. Either all binary sums at that number are distinct or it is a nontorsion unit of log measure at least $h$.

In the unit case every rank-$`j`$ sublattice of the integer relations on $`1,\alpha,\ldots,\alpha^{l-1}`$ has covolume at least $`e^{jh}`$. Order a basis by distinct increasing leading positions using integer row operations. The residual after subtracting earlier orthogonal components retains a nonzero integral leading coefficient and is divisible over the reals by the minimal polynomial. Its coefficient norm is at least $e^h$ by Jensen and Parseval. Multiply these bounds.

Put $`b=l^2`$. The number of distinct sums on these $l$ positions with digits in $[-b,b]$ is at least $`e^{lh}`$. Indeed in the unit case apply the cited finite sumset estimate with $`t=e^h\le2`$ and $`M=2b`$, since $`2b+1>t l^{3/2}`$. In the distinct binary case use $`2^l\ge e^{lh}`$. The [shift comparison (5)](the-perron-rate-of-a-bounded-carry-in-a-prime-cycle.md#a-sharp-shift-comparison-on-the-digit-interval) bounds every fixed endpoint transition on a length-$`l`$ piece by

~~~math
                      \exp(-lh+O(lb^2/R^2)).
~~~

Sum over at most $`|C|`$ endpoints. Apply the resulting maximum row sum bound to the $m$ consecutive length-$`l`$ pieces of $`Q^l`$. Since $`\ln|C|\le w\ln(2n^3+1)`$, this gives

~~~math
       r(Q)\ge h-O\left(\frac{w\ln n}{\sqrt n}+\frac1n\right).
~~~

Choose $c\le1/4$ in (1). This proves the remaining side of (2).

## Enlarging the coefficient interval

If the carry coefficient interval is allowed to grow, the width can be a power of the bit length. Fix $A\gt0$, put $`L=\lceil n^{A+2}\rceil`$ and now take

~~~math
       R=L^3,\qquad
       C=\left\{\sum_{j=0}^{w-1}c_j x^j\bmod p:
                   c_j\in\mathbb Z,\ |c_j|\le Z\right\},
       \qquad Z=\exp(K_A\sqrt w\ln n).
~~~

For a sufficiently large constant $`K_A`$ and sufficiently small $`c_A'\gt0`$, all large $n$ satisfy

~~~math
 \boxed{\displaystyle
     w\le c_A'\left(\frac n{\ln n}\right)^{2/3}
       \quad\Longrightarrow\quad
       |C|\le p^{1/10},\qquad
       \min\{\ln2,r(Q)\}=h+O_A(n^{-A}) .}                             \tag{8}
~~~

Again this holds for all products, with clipping unnecessary for $h\lt\ln2$. The definition of $h$ uses the new width. In the digit law also recompute $\theta=\pi/(2R+3)$ with this $R$. Choose $`K_A`$ so large that $Z\ge 2R+1$ and $`R\exp(O(B))\le Z`$ in (7) throughout this range. This is possible since $`B\ll_A\sqrt w\ln n`$. The same return argument gives the upper bound on the cost for $h\lt\ln2$, with error $`O_A(w\ln n/L+1/R^2)`$.

For the other direction the common algebraic evaluation needs a more precise resultant estimate. Choose representatives of degree below $w$ for every state as before. Each edge polynomial has degree at most $w$ and coefficient one-norm at most $4wZ$. If one such polynomial $G$ is nonzero, take its primitive irreducible factor $P$ vanishing at $x$ modulo $p$. Its existence follows from $4wZ\lt p$. For any other nonzero edge polynomial $J$,

~~~math
    |\mathop{\mathrm{Res}}(P,J)|
        \le M(P)^{\deg J}\|J\|_1^{\deg P}
        \le \|G\|_1^w\|J\|_1^w
        \le (4wZ)^{2w}.
~~~

Indeed evaluate $J$ at each root of $P$, including the leading coefficient factor in the resultant, and use $`M(P)\le M(G)\le\|G\|_1`$. Since $`w\ln(4wZ)\le O(K_A(c_A')^{3/2} n)`$, decreasing $`c_A'`$ gives both $`(4wZ)^{2w}\lt p`$ and $`|C|\le(2Z+1)^w\le p^{1/10}`$. Divisibility by $p$ forces every such resultant to vanish. The factor cannot be cyclotomic. Indeed $\varphi(s)\gg s^{3/4}$ since $1-1/q\ge q^{-1/4}$ for all sufficiently large primes $q$, with a fixed loss for the other primes in the product formula. Thus $\varphi(s)\le w$ would imply $`s\ll w^{4/3}=o(n)`$, contradicting the order assumption. As before $P=X$ is excluded, and if all edge polynomials vanish identically one can evaluate at $2$.

Use the preceding short-piece proof with $l=L$ and $`b=L^2\le R`$. It gives the lower bound on the cost with error $`O(\ln|C|/L+L^4/R^2)=O(n/L+1/L^2)`$. This proves (8).
