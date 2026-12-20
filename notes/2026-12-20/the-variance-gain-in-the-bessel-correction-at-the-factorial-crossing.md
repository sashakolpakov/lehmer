# The variance gain in the Bessel correction at the factorial crossing

## The two centers

Use the [factorial crossing and return test](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#the-return-ratio-and-its-correction). Thus $p$ is an $n$-bit prime, $x$ has order at least $n$ modulo $p$, $m=\lfloor n/2\rfloor$ and $A_j$ counts pairs of ordered lists of $j$ indices in $[0,m)$ with equal sums of the powers of $x$, allowing repetitions. Put

~~~math
   M_j=A_j/m^{2j},\qquad M_0=1,\qquad
   q=\min\{j\ge1:(2j)^{2j}M_j\ge (2j)!\},\qquad r=q/m .
~~~

Write

~~~math
   \lambda_j=\ln(M_{j-1}/M_j),\quad \lambda=\lambda_q,\quad
   \kappa=\frac{(2q)^{2q}M_q}{(2q)!}\ge1,\qquad z_t=r^2 e^t .
~~~

For $0\le t\le2$ define

~~~math
  W(z)=\sum_{j\ge0}\frac{z^j}{(j!)^2},\quad
  R(z)=W(z)^{-m}\sum_{j\ge0}\frac{A_j z^j}{(j!)^2},\quad
  U_t=qt-m\ln W(z_t).
~~~

The term $1$ in $R$ is the contribution of all pairs with identical multiplicities. The two centers are $t=\lambda$, making terms $q-1,q$ of the original series equal, and $t=b$ given by $U_b=0$. The latter is unique in $[0,2]$ for small $r$ by contraction, since $W'\le W$. Log convexity and the crossing give $0\le\lambda\le2$.

**Theorem.** For sufficiently large $n$ and sufficiently small $r$, uniformly in $0\le t\le2$, put

~~~math
             x_t=e^{\lambda-t},\qquad
             V_t=x_t^2\left(e^{\lambda_{q-1}-\lambda}-1\right).
~~~

With absolute constants $C,c>0$,

~~~math
 \boxed{\displaystyle
 \frac{R(z_t)-1}{\kappa e^{U_t}}
      \ge 1+\frac{1}{24q}-\frac C{q^2}
        +\left(\frac q4-C\right)
                  \left[\left(x_t-1+\frac1{2q}\right)^2+V_t\right].}  \tag{1}
~~~

In particular at the original center we have

~~~math
          \frac{R(z_\lambda)-1}{\kappa e^{U_\lambda}}
             \ge 1+\frac5{48q}-\frac C{q^2}
                 +\left(\frac q4-C\right)
                            \left(e^{\lambda_{q-1}-\lambda}-1\right).
                                                                         \tag{2}
~~~

The stronger estimate below uses $M_{m4^{\lfloor\sqrt m\rfloor}}\ge2^{-m/2}$. Write $d$ for the degree obtained by [rounding the adjacent ratio at that time](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#numerical-rigidity-at-every-prime). Then

~~~math
    \boxed{\begin{aligned}
       e^{\lambda_{q-1}-\lambda}-1 &\ge c d/m^2,
       \\ R(z_b)&\ge 1+\kappa\left(1+c\,\frac{dr^2}{q}
                                     +c q\left(e^{\lambda-b}-1\right)^2\right).
    \end{aligned}}                                                       \tag{3}
~~~

Here $dr^2\to\infty$ on any such sequence with $r\to0$. The variance term therefore improves on the scale $1/q$. It does not supply the lower bound of order $q$ for $\ln R$ at the original center.

## A tilted average after subtraction of the identical pairs

Take $a$ uniform modulo $p$ and put

~~~math
         Y=\left|m^{-1}\sum_{i\lt m}e^{2\pi\mathrm i a x^i/p}\right|^2,
         \qquad \mathbb E_q f=\frac{\mathbb E(Y^q f)}{M_q}.
~~~

Thus $M_j=\mathbb E Y^j$. Under the tilted probability $Y>0$ almost surely. For $X_t=e^{-t}/Y$, its tilted mean and variance are exactly $x_t,V_t$ once $q>2$. We have $q\to\infty$ since $M_1=1/m$ and $M_j$ is nonincreasing.

Keep only $j\ge q/2$ after subtracting the identical pairs term by term. Define for $u>0$

~~~math
           K_q(u)=\frac{(2q)!}{(2q)^{2q}}
                   \sum_{j\ge q/2}\frac{q^{2j}u^{q-j}}{(j!)^2}.
~~~

Then

~~~math
          \frac{R(z_t)-1}{\kappa e^{U_t}}
                       \ge \mathbb E_q K_q(X_t)-O(e^{-c q}).            \tag{4}
~~~

Indeed the retained terms before subtraction give the displayed average exactly. The corresponding tail of the identical-pair series $W(z_t)^m$ is at most $r^{q/2}W(z_t/r)^m\le r^{q/2}e^{e^2q}$ by positivity and $W(v)\le e^v$. After division by $\kappa e^{qt}$ this costs exponentially little for sufficiently small $r$.

## Uniform curvature of a Laurent series

For $q$ sufficiently large we have

~~~math
 \begin{aligned}
       K_q(1)&=1+\frac5{48q}+O(q^{-2}),&
       K_q'(1)&=\tfrac14+O(q^{-1}),
       \\ \inf_{u>0}K_q''(u)&=\tfrac q2+O(1).
 \end{aligned}                                                        \tag{5}
~~~

Here the global assertion follows from a local expansion because the integer powers in the series make $K_q^{(4)}(u)\ge0$. All differentiations are justified by local uniform absolute convergence.

For $4/5\le u\le6/5$, write $L=\ln K_q$. Uniformly through three derivatives with respect to $u$,

~~~math
    L(u)=q(\ln u+2u^{-1/2}-2)+\tfrac14\ln u+
            \frac{1/24+\sqrt u/16}{q}+O(q^{-2}).                       \tag{6}
~~~

To verify this, filling in $0\le j<q/2$ replaces the sum by $u^q I_0(2q/\sqrt u)$. The omitted terms are exponentially small relative to the full series, even after up to three differentiations on this interval. In fact the successive terms have ratio $q^2/(u(j+1)^2)$, bounded away from one on the high side through $j+1\le 3q/4$. This gives exponential decay of the omitted sum relative to a single retained term. Derivatives of the omitted terms cost only powers of $q$. For the full series use the integral of $\exp(2q\cos\theta/\sqrt u)$ over the circle, equal to $I_0(2q/\sqrt u)$ by expanding the two exponentials in $e^{\pm\mathrm i\theta}$. Its normalized derivatives cost only powers of $q$ as well.

In that integral set $v=2\sqrt q\sin(\theta/2)$ on $[0,\pi]$. This gives

~~~math
    I_0(2q/\sqrt u)=\frac{e^{2q/\sqrt u}}{\pi\sqrt q}
         \int_0^{2\sqrt q} e^{-v^2/\sqrt u}
                            (1-v^2/(4q))^{-1/2}\,dv .
~~~

Above $v=\sqrt q$ the integral and its first three derivatives are exponentially small. Below it expand the last factor as $1+v^2/(8q)+O(v^4/q^2)$. Integrating the two Gaussian moments gives the leading factor $`\sqrt\pi\,u^{1/4}/2`$ times $1+\sqrt u/(16q)+O(q^{-2})$. Each derivative of the Gaussian introduces only a fixed polynomial bound in $v$, so the integrated error retains its order. Stirling's expansion of $(2q)!$ proves (6).

At $u=1+w/q$, $0\le w\le2$, we have

~~~math
       L'=w/2+1/4+O(1/q),\qquad L''=q/2+O(1),
                         \qquad L'''=-7q/4+O(1).
~~~

Consequently $K_q''=q/2+O(1)$ there and

~~~math
       K_q'''/K_q=L'''+3L'L''+(L')^3
                        =q(3w/4-11/8)+O(1).
~~~

The signs at $w=0,2$ are opposite. Since $K_q'''$ is nondecreasing, the minimum of $K_q''$ lies in this interval, proving (5).

Use the quadratic lower bound from (5) tangent at $u=1$. Completing the square gives

~~~math
          K_q(u)\ge 1+\frac1{24q}-O(q^{-2})
                       +\left(\frac q4-O(1)\right)
                                  \left(u-1+\frac1{2q}\right)^2 .
~~~

Indeed the shifted linear term has coefficient $O(1/q)$, which can be absorbed by a constant times the displayed square plus $O(q^{-2})$. Averaging in (4) proves (1) and (2).

### An exponential estimate on the tails

For $\phi(v)=\min(v^2,|v|)$ we also have

~~~math
       \frac{R(z_t)-1}{\kappa e^{U_t}}
           \ge e^{c/q}\mathbb E_q
                    \exp\left(cq\,\phi\left(\frac{t+\ln Y}{2}\right)\right).
                                                                         \tag{7}
~~~

Indeed $\ln K_q(e^{-2v})$ is convex in $v$ by positivity of the series. On $|v|\le1/16$, (6) gives

~~~math
     \ln K_q(e^{-2v})
            =2q(e^v-1-v)-v/2+(1/24+e^{-v}/16)/q+O(q^{-2}).
~~~

Use $2(e^v-1-v)\ge0.9v^2$ and $1/24+e^{-v}/16>0.098$. Keeping $0.1qv^2$ and completing the square costs at most $1/(12.8q)$. Outside this interval, convexity and the value $O(1/q)$ at zero give a lower bound $c q|v|$ from the two endpoint secants. This proves (7) after decreasing $c$ to absorb the exponentially small error in (4).

## A lower bound on the variance from phase derivatives

Assume the large-time test. Let $\alpha$ be its nontorsion unit, $H$ its log Mahler measure and $d$ its degree. Then $d\le3\sqrt m/4$, $H<\ln 2$, and all returns through length $m$ [lift to this unit](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#the-tauberian-step-at-a-specified-coefficient). In this section take the same moments on the Haar characters of the additive group $\mathbb Z[\alpha]$. They agree with the prime moments at all indices used, including $q-2$ and $q+2$.

First, $dr^2\to\infty$ whenever $r\to0$ under the test. To see this, let $S$ be the log binary support at width $m$. Its value is the same at $\alpha$ and $x$ by [norm transfer](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#extracting-a-polynomial-from-just-the-first-count). The [binary atom and support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $S\gg mH$. Indeed for any rank-$`l`$ sublattice of the integer relations at $\alpha$, take an integral echelon basis with distinct degrees. Each orthogonalized polynomial still vanishes at $\alpha$ by divisibility by its minimal polynomial over the reals, and has leading coefficient of modulus at least one. Jensen and Parseval give log covolume at least $lH$. Thus the minimum in that comparison is at least $m\min(H,\ln\sqrt2)$.

The [tail bound used for the factorial crossing](the-second-order-cost-of-disjoint-lists-at-one-integer.md#bounds-in-the-direction-of-the-proposed-inequality) now gives

~~~math
           e^{-2q}\le M_q\le 16^{-q}+\exp(-c S/\ln(em/S)),
              \qquad r\gg\frac H{\ln(e/H)} .
~~~

By the [degree estimate in (14)](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence), $H\gg(\ln\ln(4d)/\ln(4d))^3$. Hence $d\to\infty$ as $r\to0$ and in fact $dr^B\to\infty$ for every fixed $B>0$.

### A marked slot in the Laplacian

Let $z_i$ be the character values at $\alpha^i$, $V=m^{-1}\sum_{i<m}z_i$ and $Y=|V|^2$. Use $\mathbb E_q$ for the tilt on this torus. Differentiate in radians in the phase coordinates along the tangent space of the character torus, with orthogonal projection $P$ of rank $d$. Indeed the columns in the power basis begin with an identity matrix, so the real phase map has rank $d$. Differentiation in any such direction integrates to zero by translation invariance. Let $G$ be the gradient within this space, $B$ the Hessian of $Y$, and $`T=\mathop{\mathrm{tr}} B`$. Direct differentiation gives

~~~math
 \begin{aligned}
    T &=\frac{2}{m^2}\|Pz\|^2
              -\frac2m\sum_{i\lt m}P_{ii}\Re(z_i\bar V),
    \\ \|B\|_{\rm op}&\le 4/m,\qquad \|G\|^2\le4Y/m .
 \end{aligned}                                                        \tag{8}
~~~

Indeed the second derivative along a real unit vector $w$ is $2|\sum w_i z_i|^2/m^2-2\sum_i w_i^2\Re(z_i\bar V)/m$. The first derivative is bounded in absolute value by $2|V|/\sqrt m$.

For every site $i$ we have

~~~math
  \mathbb E_q\big[Y\Re(z_i\bar V)\big]
       \ge\frac{q+2}{m}\frac{M_{q+1}}{M_q}
                               -\binom{q+2}{2}\frac1{m^2}\gg r .
~~~

The numerator before division by $M_q$ is the return probability at length $q+2$ with one positive slot fixed to $i$. Require at least one negative slot to match. Each single choice has probability $M_{q+1}/m$ including the return constraint. For a pair of choices, cancellation leaves $q+1$ random positive slots, $q$ random negative slots and one fixed negative slot. Its return probability is bounded by $\mathbb E |V|^{2q+1}\le M_q$. Inclusion-exclusion through pairs proves the inequality, since $M_{q+1}/M_q\ge e^{-2}$ and $r$ is small.

As $`\|Pz\|^2\le m`$ and $dr\to\infty$, (8) and integration by parts give

~~~math
       (q+1)\mathbb E_q\|G\|^2
                    =-\mathbb E_q[YT]\gg dr/m .                       \tag{9}
~~~

### Controlling the variance of the derivative

For a function $f$ write $\mathcal L f=\Delta f+q\langle G,\nabla f\rangle/Y$, and let $`L=\mathcal L Y=T+q\|G\|^2/Y`$. Integration by parts against $Y^q$ gives

~~~math
       \mathbb E_q L=0,\qquad
       \mathbb E_q[YL]=-\mathbb E_q\|G\|^2,\qquad
       q\mathbb E_q(\|G\|^2/Y)=-\mathbb E_q T\le4d/m .
~~~

The squared norm of $L$ satisfies

~~~math
 \begin{aligned}
       \mathbb E_q L^2
          &=\mathbb E_q\|B\|_{\rm HS}^2
                 -q\mathbb E_q\frac{\langle BG,G\rangle}{Y}
                 +q\mathbb E_q\frac{\|G\|^4}{Y^2}
          \\ &\le 16d/m^2+(8q/m)\mathbb E_q(\|G\|^2/Y)
             \le48d/m^2 .
 \end{aligned}                                                       \tag{10}
~~~

Here $`\|B\|_{\rm HS}^2`$ is the sum of the squares of the entries in an orthonormal basis. For the equality write $\mathbb E_q L^2=-\mathbb E_q\langle G,\nabla L\rangle$ and use

~~~math
              \nabla L=\mathcal L G+q BG/Y-q G\|G\|^2/Y^2
~~~

with the operator acting componentwise. Integrating once more gives the first term. These integrations are valid even at zeros of $Y$ since $q>2$. In detail one may use $(Y+\epsilon)^q$ and the corresponding operator with $Y+\epsilon$ in the denominator, then let $\epsilon$ decrease to zero. All terms in (10) are bounded for fixed $m,q$ by (8).

Finally Cauchy–Schwarz, (9) and (10) yield

~~~math
       \mathop{\mathrm{Var}}_q(Y)
               \ge\frac{(\mathbb E_q\|G\|^2)^2}{\mathbb E_q L^2}
               \gg\frac{dr^2}{q^2}=\frac d{m^2}.
~~~

Since $0<Y\le1$ almost surely under the tilt, taking reciprocals can only increase the variance by comparison of two independent copies. This proves the first line of (3) because $`\mathop{\mathrm{Var}}_q(1/Y)=e^{2\lambda}(e^{\lambda_{q-1}-\lambda}-1)`$ and $\lambda\le2$. Use (1) at $b$, the bound $x_b\ge e^{-2}$ and $(x_b-1+1/(2q))^2\ge (x_b-1)^2/2-1/(4q^2)$. The resulting error $O(1/q)$ is absorbed by the gain $cd r^2/q$ since $dr^2\to\infty$. This proves the second line of (3).
