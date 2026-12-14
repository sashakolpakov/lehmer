# The lag weights in a mixed autocorrelation test for Salem roots

Let $\lambda$ be a Salem number of degree $D$, and let $H=\ln\lambda$. Let $T(z)=\sum_{k=-L}^L c_k z^k$ be real and nonnegative on the unit circle, with $c_0=1$. Suppose $T$ vanishes at the $D-2$ unit-circle conjugates $\zeta$ and at $1$. For the original determinant one may take $T=|(z-1)P(z)|^2$ divided by its mean, with $P$ the minimal polynomial and $L=D+1$. Either sign of each autocorrelation is allowed. Define

```math
       V=\sum_{k=1}^L|c_k|\sqrt{k/D},\qquad S=\sum_{k=1}^L|c_k|.
```

At every degree,

```math
 1\le 2\sqrt{2e^{1/D}H}\,V+
 4H\sqrt{L/D}\,V+
 2\sqrt{\frac{e^{1/D}(\ln(2D)+1/2)}D}\, S.                             \tag{1}
```

In particular, if $L/D$ and $V$ stay bounded, then $H$ has a positive lower bound. The unweighted coefficient sum $S$ may grow with $D$ in this test. More quantitatively, every sequence $H\to0$, $L=O(D)$ satisfies

```math
                 \liminf\sqrt H\,V\ \ge\ \frac1{2\sqrt2}.               \tag{2}
```

## The powers of the angular measure

Let $\mu$ be the empirical probability measure of all $D$ conjugates projected radially to the unit circle. Both real conjugates project to $1$. For $k\ge1$, the Salem number $\lambda^k$ still has degree $D$. Indeed only one conjugate of $\lambda$ can map to the conjugate $\lambda^k>1$ under powering, so the relative field degree is one. The angular measure of its conjugates therefore has first moment $`\widehat\mu(k)=\int z^k\,d\mu(z)`$. The discriminant estimate applied with absolute height $kH/D$ gives

```math
 |\widehat\mu(k)|\le
 \sqrt{e^{1/D}(2kH+\ln(2D)+1/2)/D}+2kH/D.
```

[Per-power discriminant estimate (3)](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md#one-angular-coefficient-at-the-degree-of-the-actual-power)

The identity $`\int T\,d\mu=0`$ implies $`1\le2\sum_{k\ge1}|c_k|\,|\widehat\mu(k)|`$. Split the square root by subadditivity and use $k/D\le\sqrt{L/D}\sqrt{k/D}$ to obtain (1).

Nonnegativity and normalization imply $|c_k|\le1$. For every integer $m\ge1$, splitting the sum at $m$ gives $`S\le m+\sqrt{D/m}\,V`$. Taking $m=\max(1,\lceil D^{1/3}V^{2/3}\rceil)$ yields

```math
                         S\le1+2D^{1/3}V^{2/3}.                          \tag{3}
```

For $V\le C$ and $L\le\kappa D$, the last term in (1) is $O_C(D^{-1/6}\sqrt{\ln(2D)})$. Thus the lower limit of $H$ as $D\to\infty$ is at least the positive solution $u$ of $2\sqrt2 C\sqrt u+4\sqrt\kappa C u=1$, provided $C>0$. In bounded degree the monic integer polynomials with bounded Mahler measure form a finite set, giving the remaining positive bound.

For (2) it suffices to take a subsequence with $`\sqrt H\,V`$ bounded. The effective degree bound gives $H\gg(\ln(3D))^{-3}$, so $V=O((\ln(3D))^{3/2})$. Equation (3) makes the last term in (1) tend to zero. Its middle term also tends to zero since $HV=O(\sqrt H)$. Equations (1) and (2) apply to any set of autocorrelations meeting the hypotheses, including the pooled correlations of several common multiples after normalization. [Voutier, effective lower bound for the height](https://doi.org/10.4064/aa-74-1-81-95)

For example, at $P=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ the nonnegative-lag autocorrelations of $(X-1)P$ before normalization are

```math
              (6,2,-2,-2,0,-1,-2,-1,2,2,0,-1).
```

They give $S=5/2$ and $V=1.7417196\ldots$. Equations (1) and (2) leave open the behavior of $V$ across all Salem polynomials of growing degree.
