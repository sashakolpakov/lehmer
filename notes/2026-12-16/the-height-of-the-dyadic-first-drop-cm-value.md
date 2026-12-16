# The height of the dyadic first-drop CM value

Let $W$ be the first dyadic width at which the score comparison fails, with $W=\infty$ if it always holds. The comparison may be either persistence of the degree-ten benchmark or the positive-threshold comparison $\log G_{2^j}\ge a2^j$ for the unrestricted Graeffe minima. For the modular unit $B$ obtained from these bits, set $X=2B(i/2)$. Its absolute logarithmic Weil height satisfies, with an absolute error bound,

~~~math
 h(X)=
 \begin{cases}
 0, & W=\infty,\\
 \log W+O(1), & W<\infty .
 \end{cases}                                                        \tag{1}
~~~

For a finite drop, the defining real value satisfies $X=1+O(e^{-\pi W})$. The leading term of (1) comes from its other archimedean conjugates. [Definition of the dyadic unit and the two score comparisons](the-level-and-cm-value-of-the-dyadic-first-drop.md#a-modular-unit-from-the-bits)

In particular, let $X_a$ be the value from the threshold $a$. If the infimum of the log measures of nontorsion units is zero, then

~~~math
 h(X_a)\ \ge\ \left(\frac{(9/4)^{1/3}}3-o(1)\right)
                 a^{-1/3}\log(1/a)\qquad(a\downarrow0).              \tag{2}
~~~

An upper estimate for the heights along any sequence of positive thresholds tending to zero, with a strictly smaller leading constant, would prove a positive gap. Equation (2) follows by substituting the known lower bound on $\log W_a$ into (1). If a positive gap holds, then $X_a=1$ for every sufficiently small $a$. The required upper height bound for the actual score thresholds remains open. [Lower bound on finite first widths](the-level-and-cm-value-of-the-dyadic-first-drop.md#a-complex-average-with-a-fixed-separation)

## The full archimedean conjugate list

Let $\lambda$ be the classical modular lambda function. For finite dyadic $W\ge2$ put

~~~math
 w_j=\frac{iW}{1+2ij},\qquad
 \tau_j=-\frac1{w_j}=\frac{i-2j}{W},\qquad
 X_j=\frac1{1-\lambda(w_j)}=\frac1{\lambda(\tau_j)}
              \qquad(0\le j<W).
~~~

The $X_j$ give each conjugate of $X=X_0$ once. To see this, let $u_s=\lambda(is)$. The dyadic degree theorem gives $[\mathbb Q(u_s):\mathbb Q]=s$. Landen duplication puts $u_{2s}$ in the reciprocal quadratic whose linear coefficient is minus $A(u_s)$, with $A(t)=2+16(1-t)/t^2$. Since the child has degree $2s$, the coefficient $A(u_s)$ has degree $s$ and generates $\mathbb Q(u_s)$. In particular different parent conjugates give different quadratic coefficients. The same duplication identity is valid at every point of the upper half-plane by analytic continuation. At width one there is just $u_1=1/2$. At width $W=2s$, the pair of indices $j,j+s$ lies over the parent at index $j$ modulo $s$. Indeed the parent argument at $j+s$ is the image of the parent at $j$ under $w\mapsto w/(1+2w)$, which fixes $\lambda$. The two child arguments differ by $w\mapsto w/(1+w)$, which sends $\lambda$ to $1/\lambda$. They therefore give both roots of the corresponding irreducible quadratic. Induction gives the list, and the rational change $t\mapsto 1/(1-t)$ preserves it. [Landen identities, degree and valuation](the-level-and-cm-value-of-the-dyadic-first-drop.md#one-factor-of-two-at-the-cm-point) · [Lambda transformations](https://dlmf.nist.gov/23.18)

Write $\log^+u=\max(0,\log u)$ for $u>0$. The integrality of $16X$ and the valuation $v_2(16X)=3/W$ at every place above two determine the finite-place contribution to its height. Thus

~~~math
 h(X)=(4-3/W)\log2+\frac1W\sum_{j=0}^{W-1}\log^+|X_j| .              \tag{3}
~~~

## Which modular transforms contribute to the height

A primitive bottom row $(c,d)$ of an integral determinant-one matrix sends $\tau_j$ to a point of imaginary part

~~~math
      Y=\frac{W}{c^2+k^2},\qquad k=dW-2jc .
~~~

There is at most one such row up to sign with $Y>1$. Indeed, a determinant-one change from one transformed point to another, with nonzero lower-left entry, sends a point of height $Y>1$ to height at most $1/Y$. A change with zero lower-left entry keeps the same bottom row up to sign.

If a row with $Y>1$ has even $c$, its matrix modulo two acts on $\lambda$ either trivially or by $t\mapsto t/(t-1)$. Both transformations preserve the zero at infinity. The expansion $\lambda(z)=16e^{\pi i z}+O(e^{-2\pi\operatorname{Im}z})$ gives $\log^+|X_j|=\pi Y+O(1)$, uniformly for this case. For the other four transformations the limit of $\lambda(\tau_j)$ at that cusp is one or infinity, and $\log^+|X_j|=O(1)$. These bounds follow at large $Y$ from the expansion and extend over the bounded-height range by continuity, using translation to a fixed real strip. If there is no row with $Y>1$, the fundamental-domain representative has height between $\sqrt3/2$ and one, and all six transforms again have bounded $\log^+|X_j|$. The lambda function omits zero, one and infinity in the upper half-plane. [Definition of lambda and its Fourier parameter](https://dlmf.nist.gov/23.15) · [Modular transformations](https://dlmf.nist.gov/23.18)

Consequently the archimedean average in (3) is $\pi/W$ times the sum of $Y$ over the rows with $Y>1$ and $c$ even, up to $O(1)$. We can take $c>0$ since $c=0$ gives $Y=1/W$.

## Counting the primitive bottom rows

Write $c=2^v u$ with $v\ge1$ and $u$ positive and odd. For $Y>1$ we have $c<\sqrt W$, so $2^{v+1}\mid W$. Write $M=W/2^{v+1}$. The condition on $k$ requires $k=2^{v+1} b$, with $b=Md-ju$. For fixed $v,u,b$, it determines $j$ modulo $M$, since $u$ is odd. As $j$ traverses its $2^{v+1}$ lifts modulo $W$, the corresponding $d$ traverses an arithmetic progression of odd step $u$. Exactly $2^v$ choices have $d$ odd. Also $\gcd(u,d)=\gcd(u,b)$ since $M$ is coprime to $u$. The count of primitive rows is therefore exactly $2^v$ if $\gcd(u,b)=1$ and zero otherwise. This argument allows $b=0$. Each counted row determines its $j$, and the uniqueness at $Y>1$ prevents overcounting in the height sum.

Put

~~~math
 S(R)=\sum_{\substack{u>0\ {\rm odd},\ b\in\mathbb Z,\ (u,b)=1\\
                         u^2+4b^2<R^2}}
                              \frac1{u^2+4b^2}.
~~~

Since $c^2+k^2=4^v(u^2+4b^2)$, the preceding count gives

~~~math
 \frac1W\sum_j\log^+|X_j|
        =\pi\sum_{v\ge1}2^{-v}S(\sqrt W/2^v)+O(1).                   \tag{4}
~~~

For $R\ge1$, the number of unrestricted points in the indicated half-ellipse with positive odd $u$ is $\pi R^2/8+O(R+1)$. One can integrate the cross-section lengths or cover the ellipse by lattice rectangles of side lengths two and one. The boundary cells cost $O(R+1)$. Imposing coprimality by Möbius inversion involves only odd common divisors. The resulting count is

~~~math
 \frac{\pi R^2}{8}\prod_{\ell\ {\rm odd\ prime}}(1-\ell^{-2})
                 +O(R\log(2R))
     =\frac{R^2}{\pi}+O(R\log(2R)),
~~~

using $\zeta(2)=\pi^2/6$. Partial summation gives $S(R)=(2/\pi)\log R+O(1)$ for $R\ge1$, and $S(R)=0$ for $R\le1$. In (4) the weighted sum of the positive parts of $\log(\sqrt W/2^v)$ equals $\log\sqrt W+O(1)$, since $\sum_{v\ge1}2^{-v}=1$ and $\sum_{v\ge1}v2^{-v}=2$. This gives $\log W+O(1)$ for the archimedean term and proves (1). For $W=\infty$ the value is exactly one.
