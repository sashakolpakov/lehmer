# Testing punctured signed Salem returns at the compact conjugates

Let $\lambda>1$ be a Salem number, $P$ its minimal polynomial of degree $d$, $H=\ln\lambda$ and $r=(d-2)/2$. Take one root $\zeta_j$ from each of the $r$ compact conjugate pairs. For a nonzero polynomial $f$ with coefficients in $`\{-1,0,1\}`$, write $t$ for its number of occupied sites and $m>0$ for its exponent span. Define the raw compact mean and the mean square about one by

```math
 E(f)=\frac1r\sum_{j=1}^r |f(\zeta_j)|^2,\qquad
 W(f)=\frac1r\sum_{j=1}^r \big(|f(\zeta_j)|^2-1\big)^2 .
```

A signed word that vanishes at even one compact conjugate is divisible by $P$, so it also vanishes at the two real conjugates. Likewise a positive pool of squared absolute values can vanish at a compact conjugate only if every word of positive weight vanishes there. The compact-only and all-conjugate optimization problems for **genuine signed words with exact zeros** therefore have identical feasible pools at every width. Removing some occupied sites from a return gives a different test, with observable positive compact values. [Variance for a pool of exact returns](a-mean-square-bound-for-collision-polynomials-in-a-thin-annulus.md)

Set $u=f(\lambda)f(\lambda^{-1})$. If $u\ne0,1$, then

```math
 mH\ \ge\ \frac{4r}{5}\left(\frac54-E(f)\right)-\ln(1+t^2).
 \tag{1}
```

If $u\ne1$, then $W(f)>0$ and

```math
 mH\ \ge\ -\frac r2\ln W(f)-\ln(1+t^2).
 \tag{2}
```

Thus at $m\le Cd$ and growing degree, either $E(f)\le5/4-\delta$ in (1) or $W(f)\le1-\delta$ in (2) gives a fixed positive lower bound on $H$. Both statistics use the original signed coefficients without normalization. Any nonempty proper subword of a signing having no proper zero subsum has $u\ne0$. The other exception is decidable by polynomial division. After shifting $f$ to have constant term nonzero, $u=1$ holds exactly when $P(X)$ divides $X^m(f(X)f(1/X)-1)$. In that case every compact value has squared modulus one.

## Two integer norms

The involution $\lambda\mapsto\lambda^{-1}$ fixes the totally real field $L=\mathbb Q(\lambda+\lambda^{-1})$ of degree $r+1$. The element $u$ is an algebraic integer of $L$. Its values at the $r$ compact embeddings are $x_j=|f(\zeta_j)|^2$. Shifting all exponents leaves $u$ and these values unchanged. After shifting to $[0,m]$, the triangle inequality at the two real roots gives $|u|\le t^2e^{mH}$.

If $u\ne1$, the norm of $u-1$ in $L$ is a nonzero integer. Thus

```math
  1\le |u-1|\prod_j|x_j-1|
    \le(1+t^2)e^{mH}W(f)^{r/2},
```

proving (2). If also $u\ne0$, use both integer norms and the scalar inequality

```math
  x-\ln x-\tfrac14\ln|x-1|>\tfrac54
              \qquad (x>0,\ x\ne1).
```

The function tends to infinity at zero, one and infinity. Its critical points are $(9\pm\sqrt{17})/8$. The smaller lies between $0.609$ and $0.610$, where the bound follows from $-\ln(1-y)\ge y+y^2/2$ applied to both logarithms. The larger lies between $1.640$ and $1.641$. There $\ln x<1/2$ by the first four terms of $\exp(1/2)$, and $-\ln(x-1)>0.44$ by the first four terms of $-\ln(1-y)$ at $y=0.359$. These bounds give the strict inequality. This use of auxiliary logarithms comes from the trace method for totally positive algebraic integers. Only the compact entries have to be positive here. [Liang and Wu, *The trace problem for totally positive algebraic integers*, §2.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/029C46294DEFED663A0BC6F9320BC674/S1446788711001030a.pdf#page=4)

Summing the scalar inequality over $x_j$ and using the two norms gives

```math
 rE(f)>\tfrac54 r-\ln|u|-\tfrac14\ln|u-1|
       \ge\tfrac54r-\tfrac54\big(mH+\ln(1+t^2)\big).
```

This proves (1). Using only the norm of $u$ would give $mH\ge-(r/2)\ln E(f)-2\ln t$, which requires compact mean below one for a positive asymptotic bound.

## Two punctures in one family of signed collisions

Put $B(X)=X^3-X-1$, $C(X)=1-X^2-X^3$, and let $\theta$ be the positive root of $B$. For $N\ge8$ the signed polynomial $Q_N=X^N B-C$ has a Salem factor $P_N$ with degree $d_N=N+O(1)$ and bounded Salem root $\lambda_N$. Take the two terms in positions $0,N$, or those in positions $2,N+1$. Up to overall sign and translation these give, respectively,

```math
                       f_N=1+X^N,\qquad g_N=1-X^{N-1}.
```

They satisfy $u(f_N)>4$ and $u(g_N)<0$. On each compact root $z$ of $P_N$ one has $z^N=R(z)=C(z)/B(z)$. The function $R$ is continuous and has modulus one on the circle. The compact conjugates are equidistributed there as $N$ grows. Indeed the angular discrepancy of an irreducible monic unit polynomial of unbounded degree and bounded logarithmic Mahler measure tends to zero, and removing two real conjugates changes any bounded average by $O(1/d_N)$. [Signed Salem family and degree estimate](../2026-12-13/which-sparse-tests-can-detect-the-plastic-number-salem-family.md) · [Angular averages at each fixed frequency](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md)

Write $\langle\cdot\rangle$ for circular mean. The only pole of $R$ outside the circle is the simple pole $\theta$. The residue theorem applied to $R(z)/z$ gives $\langle R\rangle=-1+(\theta+1)/(3\theta^2-1)$. Consequently

```math
 \lim E(f_N)=2+2\langle R\rangle
       =\frac{2(\theta+1)}{3\theta^2-1}
       =1.090231\ldots\ \in(1,9/8).
```

The bracket follows already from $1.32<\theta<4/3$. Using $E(f_N)<9/8$ for all sufficiently large $N$ in (1) gives $\liminf\ln\lambda_N\ge1/20$. Here the compact mean stays strictly above the threshold of one obtained from the norm of $u$ alone.

For the second puncture put $w(z)=R(z)/z$. Its compact variance tends to $3-4\langle w\rangle+2\langle w^2\rangle$. The two means equal the negatives of the residues at $\theta$ of $C(z)/(z^2B(z))$ and $C(z)^2/(z^3B(z)^2)$. For the second write $a=C^2/z^3$. The residue is $a'(\theta)/B'(\theta)^2-a(\theta)B''(\theta)/B'(\theta)^3$. Reducing the resulting expressions by $\theta^3=\theta+1$ gives

```math
 \lim W(g_N)=\frac{1689-12\theta-682\theta^2}{529}
              =0.900334\ldots<1.
```

Equation (2) therefore gives a second positive gap, at least $-\frac14\ln(0.900334\ldots)$ in the limit, from the variance of a genuine puncture. At $N=120$ the Salem factor has degree $122$, with $1.07<E(f_{120})<1.08$ and $0.93<W(g_{120})<0.94$. The finite inequalities can be verified using only exact rational arithmetic after isolating the real root. [Exact checks for the two punctures](verify_punctured_salem_returns.gp)

The tests require an eligible signed word with the indicated strict margin and controlled span. A proof that every candidate Salem source supplies such a word is still missing. The displayed family verifies that both tests can pass in unbounded degree.
