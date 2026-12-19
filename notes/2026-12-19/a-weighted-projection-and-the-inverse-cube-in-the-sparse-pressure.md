# A weighted projection and the inverse cube in the sparse pressure

The normalized pressure at activity $\lambda$ is at most $O(\exp(-c/\lambda^3))$ in the small-measure limit. The earlier [all-orders estimate](all-orders-decay-of-the-sparse-return-pressure.md) had $1/(\lambda^2\ln(e/\lambda))$ in the exponent. The new bound comes from controlling **all regular labels at once in a metric chosen before computing their means**. A limiting pressure near the bound forces many visits of one orbit to small balls. At a quadratic bound on those visits the pressure estimate becomes doubly exponential.

## The uniform bound

Use the [pressure and signed series](all-orders-decay-of-the-sparse-return-pressure.md#the-estimates) for a nontorsion algebraic unit $\beta$ with minimal polynomial $P$, with any multiplicity $r\ge1$. Thus $h=r\ln M(\beta)\le1/2$, $O=\mathbb Z[X]/(P^r)$ and $\alpha=X\bmod P^r$. With Haar probability on the character torus of $O$ and angles $y_\xi$ in radians, put

~~~math
 \begin{aligned}
 \mathcal P(t)&=\lim_{n\to\infty}\frac1n
      \ln\int\exp\left(t\sum_{j=0}^{n-1}\cos y_{\alpha^j}\right),
      & p_h(\lambda)&=\mathcal P(\lambda h)/h,
 \\ Z_{w,r}(x)&=\sum_{b}x^{|\mathrm{supp}\, b|},
      & b&\in\{0,1,-1\}^w,\qquad\sum_{i\lt w} b_i\alpha^i=0 .
 \end{aligned}
~~~

**Theorem 1.** With an absolute $c>0$, for $0<\lambda\le1$ and every $w\ge1$,

~~~math
 \boxed{\begin{aligned}
       p_h(\lambda)&\ll e^{-c/\lambda^3}+h\lambda^2,
       \\ \frac{\ln Z_{w,r}(\lambda h/2)}{wh}
                  &\ll e^{-c/\lambda^3}+h\lambda^3 .
 \end{aligned}}                                                       \tag{1}
~~~

For the [selected prime and its Hasse readings](all-orders-decay-of-the-sparse-return-pressure.md#consequences-at-one-prime-and-for-derivative-readings), write $\rho$ for the ordinary log count per site, $n$ for the bit length, and $T=\ln(1/\rho)$. With $Z_{w,r}$ now requiring the first $r$ readings to vanish in that prime, we get

~~~math
 \boxed{\displaystyle
    \sup_{1\le w\le n}\frac{\ln Z_{w,r}(\rho/2)}{w\rho}
         \ll r e^{-c r^3}+\frac{\rho}{r}
       \quad\left(1\le r\le\lfloor\rho^{-1/6}/T^7\rfloor+1\right).}   \tag{2}
~~~

In particular $r\ge C T^{1/3}$ suffices for a bound $O(\rho/r)$ throughout the indicated range. Indeed the lifting result there gives the very same polynomial relations and $\ln M(\beta)\sim\rho$. Use (1) with $\lambda=\rho/h$, decreasing $c$ and using the trivial bound if $\lambda>1$.

## A metric that allocates more weight to late sites

Use the [contracting space and projection](all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity). In detail, let $V$ be the real span in $\ell^2(\mathbb N_0)$ of the real and imaginary parts of the sequences $`(\binom{i}{l}z^{i-l})_{i\ge0}`$ for roots $z$ of $P$ inside the disk and $0\le l<r$. With orthogonal projection $\Pi$ onto $V$ write

~~~math
       a=1-e^{-2h},\qquad u_i=\Pi e_i/\sqrt a,\qquad U(\alpha^i)=u_i .
~~~

Then $U$ is an additive map on $O$, $`\|u_0\|=1`$ and $`a\sum_{i\ge0}u_i u_i^*=I_V`$. The adjoint $A$ on $V$ of the restricted left shift is a contraction with $Au_i=u_{i+1}$ and $|\det A|=e^{-h}$. Indeed the left shift has a triangular block with diagonal $z$ at each contracting root by Pascal's identity. Those blocks are independent by the distinct poles and their orders in the generating functions. The product of the contracting moduli is $M(\beta)^{-1}$.

Take $0<b<1/16$ and $3/4\le\sigma\le1$. Define

~~~math
        f(x)=\min(1,(b/x)^\sigma),\qquad f(0)=1,\qquad
                  \gamma=\left(4\int_0^1 f(x)\,dx\right)^{-1}.
~~~

We use a positive matrix $K$ and vectors $v_i$ given by

~~~math
 \begin{gathered}
       K=a\sum_{i\ge0} w_i u_i u_i^*,\qquad
       v_i=K^{-1/2}u_i,\quad x_i=\|v_i\|^2,\quad
       w_i=1+\gamma f(x_i),
       \\ a\sum_i w_i v_i v_i^*=I_V,\qquad
       1\ge x_0\ge 3/4,\qquad x_i\downarrow0.
 \end{gathered}                                                       \tag{3}
~~~

To construct $K$, start at $K=I_V$ and update by the displayed right hand side. This is an increasing map in positive semidefinite order, since inversion reverses order and $f$ decreases. The iterates increase and are bounded above by $(1+\gamma)I_V$. They converge to a solution by dominated convergence. At each stage $`K-AKA^*\succeq0`$. Indeed this holds initially, implies $K^{-1/2}AK^{1/2}$ is a contraction, and hence the new weights are nondecreasing. At the next stage the difference is $`a\sum_i(w_i-w_{i-1})u_i u_i^*`$ with $w_{-1}=0$.

At the limit put $B=K^{-1/2}AK^{1/2}$. Then $v_{i+1}=Bv_i$ and $x_i$ decreases to zero by the frame identity. The eigenvalues of $`BB^*`$ are in $(0,1]$ with product $e^{-2h}$. Therefore

~~~math
  a\le\mathrm{tr}(I-BB^*)=a\sum_{i\ge0}(w_i-w_{i-1})x_i
               \le a\left(x_0+\gamma\int_0^{x_0}f(x)\,dx\right).
~~~

For the last bound sum by parts, using the right endpoints on the intervals $[x_{i+1},x_i]$. This proves the lower bound on $x_0$ in (3). In particular even a large increase in the weights at small $x_i$ leaves the initial vector of order one.

## Counting visits in this metric

For $Y$ of norm $R>0$ and $0<s\le1/8$, let $N(Y,s)$ be the number of $v_i$ with $`\|v_i-Y\|\le sR`$, counting indices $i\ge0$. The following bound has an absolute constant,

~~~math
       a R^2 (1+\gamma f(R^2)) (N(Y,s)-1)_+\ll s.                    \tag{4}
~~~

To prove it use the [sumset argument for a contraction](a-cubic-bound-for-sparse-signed-returns.md#a-contraction-and-two-counting-estimates). If the set of visits is nonempty, let $j$ be the last one and $D$ the set of all differences $j-i$ with visiting times $i$. For $q\in D$ we have $`\|v_{j+q}-v_j\|\le2sR`$ by applying $B^q$ to $v_j-v_i$. For $l=\lfloor1/(8s)\rfloor$ every sum $q$ of $l$ members of $D$ gives $`\|v_{j+q}-Y\|\le R/2`$ by telescoping and contraction. The number of distinct sums is at least $1+l(|D|-1)$ by ordering the integers. At those sites the projection onto $Y/R$ is at least $R/2$ and the weight is at least $w_j\gg1+\gamma f(R^2)$. Apply the frame identity (3) in this direction.

We will also give a conditional estimate using a stronger bound on visits. Fix a number $\nu\ge1$ and now take

~~~math
       \sigma=\min(1,(2+\nu)/4).
~~~

Use this value in (3). Assume for a constant $D_0\ge1$ that

~~~math
 a R^2 (1+\gamma f(R^2))(N(Y,s)-1)_+\le D_0 s^\nu
       \qquad \left(\sqrt b\lt R\le2,\quad \sqrt b/R\le s\le1/8\right).
                                                                         \tag{5}
~~~

In particular $\nu=1$ applies unconditionally. For a fixed $b$ the test only uses balls of absolute radii at least $\sqrt b$.

## Bounding every regular mean simultaneously

For sites $`I=\{1,\ldots,n\}`$ let $Q(\xi)$ denote the mean of $\cos y_\xi$ under the Haar density proportional to $\exp(t\sum_{j\in I}\cos y_{\alpha^j})$, where $t=\lambda h$. Write $m=p'_{h,+}(\lambda)$. We use the [regular-label bound (2) and second derivative inequality (6)](all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character). A label is regular if its reduction modulo $P$ is nonzero. Then $0\le Q(\xi)\le m$ for every regular $\xi$, by Hölder applied to its entire orbit. All other means are in $[0,1]$.

Put $Y=K^{-1/2}U(\xi)$, $`R=\|Y\|`$, $x=R^2$ and, when $R>0$,

~~~math
                  \mu(j)=a|\langle Y/R,v_j\rangle|^2 .
~~~

These depend on $\xi$. We have $\mu(j)\le a$ and $\sum_j w_j\mu(j)=1$. The direction $\ell(\zeta)=\langle Y/R,K^{-1/2}U(\zeta)\rangle$ is additive. The cited second derivative estimate, homogeneous in this direction, gives

~~~math
 x Q(\xi)\le\frac{t}{a}\sum_{j\in I}\mu(j)
     \left[Q(\alpha^j)+\frac{Q(\xi+\alpha^j)+Q(\xi-\alpha^j)}2\right].
                                                                         \tag{6}
~~~

At most one sign and site can give a nonregular neighbor, since distinct powers of $\beta$ never agree up to sign.

Define $L_b=\ln(e/b)$, and let $G_\nu(b)=L_b$ for $\nu=2$ and $G_\nu(b)=1$ otherwise. We claim that (5) implies, with $c_0>0$ depending only on $\nu,D_0$,

~~~math
 \boxed{\displaystyle
    \lambda\le c_0\gamma b/G_\nu(b)\quad\Longrightarrow\quad
         Q(\xi)\le (m+h\gamma) f(\|K^{-1/2}U(\xi)\|^2)
                               \quad(\xi\text{ regular}).}            \tag{7}
~~~

Indeed let $M$ be the maximum of $m+h\gamma$ and the supremum of $Q(\xi)/f(x)$ over regular labels. This is finite even for unbounded $x$, by (6) with all means at most one and $\sigma\le1$. For $x\le b$ use $Q(\xi)\le m$. For $x>b$ the first term in brackets in (6) costs at most $M/\gamma$ after summing against $\mu$. Neighbors with $`\|Y\pm v_j\|\ge R/8`$ cost $O(M/\gamma)$, apart from the nonregular exception costing at most $a$. In fact $`\|v_j\|\le9\|Y\pm v_j\|`$ there, so $`f(\|Y\pm v_j\|^2)\le81 f(x_j)`$.

Consider the remaining neighbors for a fixed sign. Charge any nonregular exception here separately at cost at most $a$ too. Here $R\le2$, $x_j\asymp x$ and $\mu(j)\ll ax$. Omit the closest remaining index at a cost $O(a)$ using $Q\le1$. For $z=b/x$ and $\sqrt z\le s\le1/8$, the remaining $\mu$-mass at distance at most $sR$ from the center $\mp Y$ is at most

~~~math
                   C D_0 s^\nu/(1+\gamma f(x))
~~~

by (5). At $s=\sqrt z$ use the bound one for $f$ in the ball. For increasing dyadic radii starting there and ending at $1/8$, use the upper bound $(z/s^2)^\sigma$ on the annulus from $sR$ to $2sR$, shortening the last annulus as needed. If $\sqrt z>1/8$ simply use $\sum_{\rm near}\mu(j)\ll1/(1+\gamma f(x))$ by (3). Consequently these neighbors cost at most

~~~math
 \frac{C_{\nu,D_0}M}{1+\gamma f(x)}
 \begin{cases}
           z^{\nu/2} & 1\le\nu<2,
           \\ z\ln(e/z) & \nu=2,
           \\ z & \nu>2 .
 \end{cases}
~~~

For $1\le\nu<2$ this uses $\nu<2\sigma$ and the identity $\nu/2-\sigma=\sigma-1$. Thus in all cases the last bound is at most

~~~math
                 C_{\nu,D_0}(M/\gamma)G_\nu(b)\, z^{\sigma-1}.
~~~

The same bound absorbs $O(M/\gamma+a)$, since $M\ge h\gamma$, $a\le2h$ and $z<1$. Substitute into (6), using $x f(x)=b z^{\sigma-1}$ and $t/a\ll\lambda$. This gives

~~~math
                  Q(\xi)/f(x)\le
                    C_{\nu,D_0}\frac{\lambda G_\nu(b)}{\gamma b}M .
~~~

Choose $c_0$ to make the coefficient below $1/2$. Taking the supremum proves (7).

## The pressure and the possible obstruction

For $\nu=1$ we have $\gamma\asymp b^{-3/4}$. Choose $b=C\lambda^4$ with sufficiently large absolute $C$ and $\lambda$ sufficiently small. Then (7) applies unconditionally. By (3), uniformly at every width,

~~~math
             Q(1)\ll \lambda^3 m+h .
~~~

The [boundary estimate (3)](all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character) gives $p_h(\lambda)\le\lambda\lim_n Q(1)+h\lambda^2/2$. Therefore with an absolute constant $C_1$,

~~~math
              p_h(\lambda)\le C_1\lambda^4 p'_{h,+}(\lambda)
                                                    +C_1 h\lambda .
~~~

Subtract $2C_1 h\lambda$ on a sufficiently small fixed interval $(0,\lambda_0]$. The difference $g$ satisfies $g\le C_1\lambda^4g'$ almost everywhere, so integration from $\lambda$ to $\lambda_0$ gives $p_h(\lambda)\ll e^{-c/\lambda^3}+h\lambda$. To reduce the last error use (6) directly at $\xi=1$ with $K=I_V$. Both neighbors are regular since $j\ge1$. Hence $Q(1)\ll\lambda m$. Using $m\le p_h(2\lambda)/\lambda$ now yields the first bound in (1).

For the signed series use the same [single-site comparison](all-orders-decay-of-the-sparse-return-pressure.md#removing-the-diagonal-for-signed-returns) at $u=2\lambda h$. For $\lambda\le1/8$ this gives

~~~math
         \ln Z_{w,r}(\lambda h/2)/w
              \ll (u\lambda+u^2)\mathcal P'_+(u).
~~~

Indeed the normalized exponential at $u$ dominates $1+\lambda h\cos y$ coefficientwise. The first harmonic uses $Q(1)\ll\lambda m$ at $u$ and the higher harmonics use the regular bound. Insert $`\mathcal P'_+(u)\le p_h(4\lambda)/(2\lambda)`$ to obtain (1), decreasing $c$ if necessary. For activities bounded away from zero both inequalities follow from the trivial bound $\lambda$ on the normalized logs.

**Theorem 2.** Along a sequence $h\to0$, let $p$ be any locally uniform limit of the $p_h$. Suppose that for some $\nu\ge1$ and $D_0$ the condition (5) holds for every sufficiently small fixed $b$ eventually on the sequence. The starting index may depend on $b$. Then for sufficiently small $\lambda>0$,

~~~math
 \boxed{\displaystyle
 p(\lambda)\ll
 \begin{cases}
    \exp(-c\lambda^{-(2+\nu)/(2-\nu)}) & 1\le\nu<2,
    \\ \exp(-\exp(c/\sqrt{\lambda})) & \nu=2,
    \\ \exp(-\exp(c/\lambda)) & \nu>2 .
 \end{cases}}                                                        \tag{8}
~~~

Indeed at each differentiability point of $p$, convexity and local uniform convergence give $`p'_{h,+}\to p'`$ by bounding between secants. Thus (7) and the boundary estimate give $p(\lambda)\ll\lambda b^\sigma p'(\lambda)$ whenever $\lambda\le c_0\gamma b/G_\nu(b)$. For $\nu<2$, $\gamma\asymp_\nu b^{-\sigma}$ and we can take $b=C_\nu'\lambda^{1/(1-\sigma)}$ with a sufficiently large constant depending also on $D_0$. For $\nu\ge2$, $\gamma b=1/(4L_b)$ and we can take $b=\exp(-c'/\sqrt\lambda)$ or $b=\exp(-c'/\lambda)$ respectively, with $c'$ sufficiently small. In each case integrate the differential inequality as before. Already the integral over $[\lambda,2\lambda]$ of the reciprocal of the coefficient of $p'$ gives the displayed exponents after adjusting constants.

In particular, if a limiting pressure is positive throughout a neighborhood of zero and decays more slowly than one of the bounds in (8) for every $c>0$, it must violate the corresponding visit estimate with arbitrarily large constants at arbitrarily small fixed scales, along subsequences. For instance a pressure with $\ln(1/p(\lambda))=O(\lambda^{-3})$ requires this for **every** $\nu>1$. The weighted estimate (4) alone still allows such a pressure. These results leave open a universal interval of zero limiting pressure and the uniform growth question.
