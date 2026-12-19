# A quadratic angular bound at distinct prime ratios

Consider a nontorsion algebraic unit $\alpha$ whose distinct conjugates have no root of unity as a quotient. This includes [all the strict degree records](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#every-degree-is-a-strict-record). Let $Q$ be the minimal polynomial of $\alpha$, $d=\deg Q$, $H=\ln M(Q)$, and use

~~~math
                    J=\ln d,\qquad L=\ln J.
~~~

We take $d$ sufficiently large. Write $P_a$ for the minimal polynomial of $\alpha^a$. It has degree $d$ and log measure $aH$. The $P_a$ at distinct positive indices are coprime by the distinct absolute logarithmic heights of their roots.

There is a superlinear contribution to the angular energy on **every sufficiently large set of prime strides** if $H$ is close to the scale $(L/J)^3$. It can be read either from a rational Gram determinant ratio for the product polynomial or from a positive fraction of the pairwise resultants at distinct rational ratios. The latter gives a quantitative gain in the lower bound on $H$ when that fraction is small.

## A degree estimate with a measured gain

For a monic polynomial $F$ let $\Delta_F(n)$ be the Gram determinant of its first $n$ coefficient shifts. Put

~~~math
          \widehat H=\frac{\ln\Delta_Q(d^2)}{2d^2}.
~~~

Take $X=C_1 J^2/L$ and any set $\mathcal P$ of at least $C_0 J^2/L^2$ primes in $[X,4X]$, for sufficiently large absolute constants $C_0$ and then $C_1$. There are enough primes by the [elementary interval count](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Let $\epsilon$ be the fraction of ordered pairs $p\ne q$ from $\mathcal P$ satisfying

~~~math
        \frac1d\ln|\mathop{\mathrm{Res}}(P_p,P_q)|
                    \le (p+q)\widehat H-\frac1J .                       \tag{1}
~~~

Each ordered pair gives a different reduced ratio $p/q$. The test is allowed to choose the set of primes minimizing this fraction.

**Theorem 1.** Uniformly in that choice,

~~~math
          \boxed{\displaystyle
             H\gg \frac{(L/J)^3}{\epsilon+L/J}.}                       \tag{2}
~~~

For instance a fraction $O(1/L)$ gives an extra factor $L$ over the usual degree dependence. A fraction $O(L/J)$ gives $H\gg(L/J)^2$. No such upper estimate on the fraction is assumed in the proof of (2) or established here.

The normalization in (1) has a geometric interpretation. On the original conjugates $z_i$ the resultant is $\prod_{i,j}|z_i^p-z_j^q|$ in absolute value. Dividing each distance by $\max(1,|z_i|)^p\max(1,|z_j|)^q$ subtracts exactly $(p+q)H$ from its total log divided by $d$. Replacing $H$ by $\widehat H$ changes the threshold by $o(1/J)$ whenever $H\le1$, by the discriminant bound proved below.

## A joint determinant at variable stride and rotation order

For any monic polynomial with unit constant term define

~~~math
   E_F(n)=\tfrac12\ln\Delta_F(n)-n\ln M(F),\qquad
   G_F(n)=\tfrac12\ln\frac{\Delta_F(n)^2}{\Delta_F(2n)}.
~~~

The second quantity uses no measure input. Let

~~~math
 \begin{gathered}
    C_1 J^2/L\le X\le J^3,\qquad
    \mathcal P\subseteq\{p\in[X,4X]:p\text{ prime}\},\qquad
    s=|\mathcal P|\ge C_0 J^2/L^2,
    \\ r\ge1\ \text{an integer},\qquad
        Z=\prod_{p\in\mathcal P}P_{rp},\qquad D=sd .
 \end{gathered}
~~~

**Theorem 2.** If $r X H\le L/16$, then

~~~math
       \boxed{\displaystyle
           \frac{G_Z(D^2)}D\asymp\frac{E_Z(D^2)}D
                \ \ge\ \frac{E_Z(D)}D
                \ \gg\ \frac{s L^2}{J}.}                              \tag{3}
~~~

In fact the pairing below gives the lower bound for $E_Z(D)$ already for $s\ge C J/L^2$. The larger cutoff on $s$ in Theorem 2 is used to separate the interactions between different primes from the individual determinants. Put

~~~math
  \delta_{pq}(r)
       =(p+q)rH-\frac1d\ln|\mathop{\mathrm{Res}}(P_{rp},P_{rq})| .
~~~

Under the same hypotheses,

~~~math
       \boxed{\displaystyle
         \frac1{s(s-1)}\sum_{p\ne q}\delta_{pq}(r)
                                      \gg\frac{L^2}{J}.}               \tag{4}
~~~

The sum is signed. In particular any negative entries must also be paid for. For all $r$ the exact resultant is

~~~math
   |\mathop{\mathrm{Res}}(P_{rp},P_{rq})|
       =\prod_{\zeta^r=1}\prod_{i,j=1}^d |z_i^p-\zeta z_j^q|.
~~~

This follows by factoring the difference of two $`r`$th powers and using preservation of degrees. Thus (4) also holds for the combined log deficits over **all** cyclotomic rotations of order dividing $r$, simultaneously in the displayed range of $r$.

### What a nonconstant improvement would require

Fix $0\lt\gamma\le1$. Use all primes with $X=(J^2/L)(J/L)^\gamma$. Then $s\asymp X/L$. Either

~~~math
    H\gg (L/J)^{3-\gamma},
     \qquad\text{or}\qquad
    \frac{G_Z(D^2)}D\gg J(J/L)^\gamma\quad(r=1).                        \tag{5}
~~~

Thus the upper estimate $G_Z(D^2)/D=o(J(J/L)^\gamma)$ for these products would suffice to improve the exponent. For comparison each $E_{P_p}(D^2)/d$ is $O(J)$ in the second case with $XH\le L/16$. Even a factor tending to infinity over the sum of these individual upper bounds is allowed by the sufficient estimate. We have no corresponding upper estimate on the product.

More explicitly, suppose $H\le C_3(L/J)^3$ with fixed $C_3>0$. Take all primes in the indicated interval with $X=J^3/(32 C_3 L^2)$, and set $r=1$. Then $XH\le L/32$, $s\asymp_{C_3}(J/L)^3$, and

~~~math
      \boxed{\displaystyle
         G_Z(D^2)\gg_{C_3} D J^2/L
                  \gg_{C_3} (J/L)\sum_{p\in\mathcal P} E_{P_p}(D^2).}
~~~

Thus near the usual degree bound the ratio to the sum of the individual excesses must grow by at least order $\ln d/\ln\ln d$.

## The angular pairing of the two lists

For a monic polynomial $F$ write $d_F=\deg F$, $H_F=\ln M(F)$. For squarefree integral $F$ we have

~~~math
        0\le E_F(n)
           \le (d_F-1)H_F+\frac{d_F}2\ln(n+d_F)
                                -\tfrac12\ln|\mathop{\mathrm{disc}} F|.   \tag{6}
~~~

Indeed the first $n+d_F$ powers in the power basis modulo $F$ form a matrix whose row volume equals $\sqrt{\Delta_F(n)}$ by [complementary minors](the-determinant-at-the-onset-of-many-signed-ratios.md#the-two-volume-bounds). Passing to the evaluation rows multiplies this by the absolute square root of the discriminant. Hadamard bounds each evaluation row at a root $z$ by $\sqrt{n+d_F}\max(1,|z|)^{n+d_F-1}$. Orthogonalization of the monic shifts and Jensen's inequality give nonnegativity. In particular $0\le\widehat H-H\ll(J+H)/d$.

For general monic integral $F$ with unit constant term, fold each root $z$ to the Poisson probability measure centered at its direction with radius $\exp(-|\ln|z||)$, using a point mass when the radius is one. Write $\mu_F$ for the sum with multiplicities. On the circle of unit length put $V(x)=-\ln|2\sin\pi x|$. The bilinear form $`\langle a,b\rangle=\int(V*a)\,db`$ has nonnegative quadratic form on bounded densities by its Fourier series.

Use the [bounded density formula (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) at any width $n_F\ge K d_F$ with a sufficiently large absolute integer $K$. It gives a bounded density $\nu_F$ of mass $d_F$ and $b_F\ge0$ with

~~~math
   V*\nu_F\le V*\mu_F+b_F,\qquad
   n_F b_F+\tfrac12\langle\nu_F,\nu_F\rangle
                               \le E_F(n_F)+d_F/2 .
~~~

For coprime $A,B$ these formulas and the [folded resultant inequality](../2026-12-18/negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density) give

~~~math
  \langle\nu_A,\nu_B\rangle
     \le d_B(H_A+b_A)+d_A(H_B+b_B)
                                -\ln|\mathop{\mathrm{Res}}(A,B)| .         \tag{7}
~~~

In detail, replace each density by the folded measure using the potential inequalities against the other positive measure. For two roots $z,w$ the folded pairing is $-\ln|1-\overline{x_z} x_w|$ where $x_z=z$ inside the closed disk and $1/\bar z$ outside. The elementary inequality $|z-w|\le\max(1,|z|)\max(1,|w|)|1-\overline{x_z} x_w|$ proves (7). The two widths may differ.

Take $A=P_r$, $B=Z$, $n_A=\lceil d J\rceil$, $n_B=K D$. By (6),

~~~math
        b_A\ll1,\qquad \langle\nu_A,\nu_A\rangle\ll dJ .
~~~

For each $p$, the polynomial on the $`p`$th powers of the roots of $P_r$ is $P_{rp}$, so $P_{rp}\equiv P_r\bmod p$ by Frobenius. Hence $`|\mathop{\mathrm{Res}}(P_r,P_{rp})|\ge p^d`$ by taking the norm of $P_{rp}(\alpha^r)$, a nonzero multiple of $p$ in the ring of integers. By (7) this yields, with $Y=E_Z(K D)+D/2$,

~~~math
   D\big(\ln X-(1+4X)rH-O(1)\big)
                \le 2\sqrt{C d J Y}+\frac{dY}{K D}.                   \tag{8}
~~~

Here we used Cauchy–Schwarz and $b_B\le Y/(K D)$. In this range $\ln X\ge(2-o(1))L$ and $(1+4X)rH\le L/3$. The left side is at least $D L$ eventually. Thus

~~~math
         Y\gg\min\left(\frac{D^2 L^2}{dJ},\ \frac{D^2 L}d\right)
                    =D\,\frac{sL^2}J .
~~~

For $s\ge C J/L^2$ with sufficiently large $C$, absorb $D/2$. Monotonicity and subadditivity of the excess follow by orthogonalizing and projecting subsequent shifts. They give $E_Z(D)\ge E_Z(KD)/K$. The [comparison of the two block conditions (6)](../2026-12-18/the-two-boundary-conditions-for-a-binary-shift-minimum.md#selecting-a-finite-grid) gives $G_Z(D^2)\le E_Z(D^2)\ll G_Z(D^2)+D$ since $D^2$ exceeds the required absolute multiple of $D$. This proves (3).

## The contribution of distinct ratios

Apply (6) with $F=Z$, $n=D$. Since all powered polynomials have distinct simple roots, the discriminant of $Z$ is the product of their discriminants times the squares of all pairwise resultants. The individual absolute discriminants are at least one. Write $\bar p=s^{-1}\sum p$ and let $\bar\delta(r)$ be the average on the left of (4). Then

~~~math
 \begin{aligned}
   \frac{E_Z(D)}D
     &\le \frac12\ln(2D)+s r H\bar p
                    -\frac1{2D}\sum_{p\ne q}
                           \ln|\mathop{\mathrm{Res}}(P_{rp},P_{rq})|
     \\ &=\frac12\ln(2D)+r H\bar p+\frac{s-1}{2}\bar\delta(r).
 \end{aligned}                                                       \tag{9}
~~~

The first two terms are $O(J)$ with an absolute constant since $s\le 4J^3$ and $r X H\le L/16$. The lower bound on $E_Z(D)/D$ in (3) absorbs them by taking $C_0$ sufficiently large. This proves (4).

For Theorem 1 set $r=1$ and $X=C_1J^2/L$. When $XH>L/16$ we already have $H\gg L^2/J^2$, which implies (2). Otherwise (4) holds. For pairs outside (1) we have $\delta_{pq}(1)\le1/J$ since $\widehat H\ge H$. For the remaining pairs, integrality and nonvanishing of the resultants give $\delta_{pq}(1)\le 8 XH$. Consequently

~~~math
          \frac{L^2}J\ll\bar\delta(1)\le\frac1J+8\epsilon XH.
~~~

Absorption of $1/J$ gives the asserted gain. The dichotomy (5) follows directly by applying (3) when $XH\le L/16$, and (6) bounds the individual terms there.

The same argument shows that if $H\le C_3(L/J)^3$ for any fixed $C_3$, then **every** permitted subset of primes in Theorem 1 has a fraction bounded below in (1), uniformly in $d$. Even replacing $1/J$ by $c L^2/J$ for a sufficiently small absolute constant $c$ preserves this conclusion. A proof excluding those simultaneous deficits would therefore give a nonconstant improvement in the general degree bound.
