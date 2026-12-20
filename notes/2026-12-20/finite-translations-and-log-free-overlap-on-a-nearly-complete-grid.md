# Finite translations and overlap on a nearly complete grid

A finite translation of the character torus caps the contribution of a large projected digit at one. This gives a quadratic pressure bound up to a fixed multiple of the log measure when one additive projection has controlled counts on multiplicative intervals. It tolerates a square-summable error on a separate set of sites. One application allows arbitrarily many contracting roots in a nearly complete rotating grid.

## A grid with no bound on its denominator

Let $\beta$ be a nontorsion algebraic unit with $H=\ln M(\beta)$ small, and set $T=\ln(e/H)$. Fix $c_0>0$, $C_0\ge1$ and $\epsilon>0$. Suppose for some integer $q\ge1$, real $\theta$, $c_0H\le g\le C_0H$ and $0\le\eta\le C_0 T^{-1-\epsilon}$, distinct conjugates of $\beta$ include

~~~math
 z_b=e^{\mathrm i\theta+2\pi\mathrm i b/q}
           \exp\big((g/q)(-1+d_b)\big),
 \qquad b\in B\subseteq\{0,\ldots,q-1\},\quad
 |d_b|\le\eta,\quad q-|B|\le q\eta^2 .                               \tag{1}
~~~

The errors $d_b$ may be complex. A grid of expanding roots is allowed by taking inverses and reversing words.

For a finite set $I$ of nonnegative exponents, put $m=|I|$ and write $y_\xi$ for the angle of a Haar character of $\mathbb Z[\beta]$ evaluated at $\xi$. Define

~~~math
 F_I(t)=\mathbb E\exp\left(t\sum_{j\in I}\cos y_{\beta^j}\right),
 \qquad
 \mathcal P(t)=\lim_{N\to\infty}N^{-1}\ln F_{[0,N)}(t).
~~~

**Theorem.** Under (1), for sufficiently small $H$ there is a constant $c>0$ depending only on the fixed parameters such that

~~~math
 \boxed{\displaystyle
  \mathcal P(t)\ll t^2,\qquad
  \ln F_I(t)\le mt^2/4+O(mt^3/H)
         \qquad (0\lt t\le cH).}                                       \tag{2}
~~~

In particular choose two independent uniform lists of $h$ exponents in $I$ with replacement and condition on equality of their sums of powers. Let $L$ count the distinct indices shared by the lists. For $0<\rho\le1$,

~~~math
 \boxed{\displaystyle
  \Pr(L\le(1-\rho)h)\le
      \left[C\left(\frac{h}{mH^2}\right)^{\rho/3}\right]^h
             \qquad (1\le h\le m).}                                  \tag{3}
~~~

The bounds use constants independent of $q$. The list estimate (3) also holds after reduction in any prime at which the equalities of the list sums lift. In particular on the [sequence at the shorter factorial crossing](an-exponential-bound-for-disjoint-lists-at-every-prime.md#where-the-exponential-bound-would-break-down), whenever (1) holds, the first $h$ with $\Pr(L=0)\ge e^{-h/2}$ is of order $mH^2$. This removes the logarithm in the lower location on this class. We do not know that a general small-measure unit admits (1).

## A projected count sufficient for the bound

More generally let $U:\mathbb Z[\beta]\to\mathbb C$ be an additive map with $|U(1)|=1$, and write $v_j=U(\beta^j)$, $r_j=|v_j|$. Require $r_j\le1$ for every $j$. Fix a number $0<\nu<1$. Suppose that for some $0<D<1$ with $D^\nu T\le C_1$, the indices $j\ge1$ split into two sets $J,E$ satisfying

~~~math
 \begin{aligned}
  H\#\{j\in J: |r_j-y|\le sy\}&\le C_1(s+H)
                 &&(y>0,\ 0\lt s\le1/2),
  \\ H\sum_{j\in E}r_j^2 &\le C_1 D^2 .
 \end{aligned}                                                       \tag{4}
~~~

The counts include repeated values. We prove (2) under (4), with constants depending on $C_1,\nu$. An estimate needed only at scales $y\ge D$ will absorb the contribution of $E$ without using any spacing there.

Use a tilt proportional to the integrand of $F_A(t)$ with a finite $`A\subseteq\{1,2,\ldots\}`$, and denote the tilted cosine means by $Q(\xi)$. Write

~~~math
 \lambda=t/H,\qquad p(\lambda)=\mathcal P(\lambda H)/H,\qquad
                    M=p'_+(\lambda).
~~~

We use the [orbit and boundary bounds (2)–(3)](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character). Thus $0\le Q(\xi)\le M$ for all $\xi\ne0$, $Q(0)=1$, $0\le M\le1$, and $p(\lambda)\le\lambda\sup_A Q(1)+H\lambda^2/2$.

### The capped inequality

For any real additive functional $\ell$, translating the Haar variable by $\ell$ and using $e^u\ge1+u$ gives

~~~math
 \begin{aligned}
 (1-\cos\ell(\xi))Q(\xi)
 &\le t\sum_{j\in A}(1-\cos\ell(\beta^j))
     \left[Q(\beta^j)+
       \frac{Q(\xi+\beta^j)+Q(\xi-\beta^j)}2\right].
 \end{aligned}                                                       \tag{5}
~~~

Indeed let $G$ be the unnormalized tilt. Integrate $(1+\cos y_\xi)G(y+\ell)$, dividing by $F_A(t)$. By translation the result is $1+\cos(\ell(\xi))Q(\xi)$. Bounding $G(y+\ell)/G(y)$ from below by one plus the difference of the exponents gives the right side of (5) subtracted from $1+Q(\xi)$ as a lower bound. All sine terms vanish by reflection. The test factor is nonnegative.

Take $y=|U(\xi)|>0$ and $\ell(\zeta)=\pi\Re(U(\zeta)/U(\xi))$. Dividing (5) by two bounds $Q(\xi)$ by a constant times

~~~math
 t\sum_{j\in A}\min(1,r_j^2/y^2)
    \left[Q(\beta^j)+
       \frac{Q(\xi+\beta^j)+Q(\xi-\beta^j)}2\right].                   \tag{6}
~~~

This remains useful when $y$ is much smaller than many of the $r_j$.

### The comparison at every label

We claim for sufficiently small fixed $\lambda_0>0$ that

~~~math
             Q(1)\ll \lambda (M D^\nu+H)
                       \qquad(0<\lambda\le\lambda_0).                \tag{7}
~~~

Set $f(u)=\min(1,(D/u)^\nu)$ for $u>0$ and $f(0)=1$. Put $W$ equal to the largest of $M$, $H D^{-\nu}$ and $\sup_{\xi\ne0}Q(\xi)/f(|U(\xi)|)$. This is finite for fixed $A$ by (6) with all means bounded by one, giving decay $O_A(y^{-2})$ as $y\to\infty$.

For $y>D$ the sites in $E$ cost at most $O(\lambda M D^2/y^2)$ in (6), apart from at most one exceptional neighbor $\xi\pm\beta^j=0$. Such a neighbor anywhere costs $O(\lambda H)$ and can occur only when $r_j=y$. Thus it occurs only at $y\le1$, where $H\le W f(y)$. The uniqueness follows from nontorsion.

For the remaining terms use $Q(\beta^j)\le W f(r_j)$ and the bound $\min(1,W f(|y-r_j|))$ on each nonexceptional neighbor, by the reverse triangle inequality. We show

~~~math
 H\sum_{j\in J}\min(1,r_j^2/y^2)
       \big[W f(r_j)+\min(1,W f(|y-r_j|))\big]
                  \ll W f(y)+H\mathbf1_{\{y\le2\}} .                  \tag{8}
~~~

Indeed each multiplicative interval $[u,2u]$ for $u>0$ has $H$ times its count bounded by a constant by (4). At $0<r_j<y/2$ sum over intervals $2^{-k-1}y\le r_j\le2^{-k}y$. The cap costs $2^{-2k}$ and the bracket costs $O(2^{k\nu}W f(y))$, a summable product. For $r_j>2y$, doubling intervals above $2y$ give a geometric series with ratio $2^{-\nu}$. Sites with $r_j=0$ contribute zero. In the middle range $y/2\le r_j\le2y$, the first term and the part of the second with $|y-r_j|>y/2$ cost $O(Wf(y))$.

For the rest integrate the superlevel indicator of the second term over $0<z<1$. Where $z\le z_0=2^\nu W f(y)$ use the whole middle count. At higher levels use (4) with $s=(D/y)(W/z)^{1/\nu}\le1/2$. Integrating from $z_0$ to one when this interval is nonempty costs

~~~math
        O\left(H+\frac D y W^{1/\nu}\int_{z_0}^1 z^{-1/\nu}\,dz\right)
                            =O(H+Wf(y)).
~~~

The middle range is empty when $y>2$, proving (8). The $H$ term for $y\le2$ is $O(Wf(y))$ since $W\ge H D^{-\nu}$.

Consequently (6) gives $Q(\xi)\le C\lambda W f(y)$ for $y>D$. For $0\le y\le D$ and $\xi\ne0$ use $Q(\xi)\le M$. Taking $C\lambda_0\le1/2$ proves $W=\max(M,H D^{-\nu})$. Use $y=1$ to get (7).

### The pressure and the quadratic term

By (7) and the boundary bound, with a fixed $K\ge1$,

~~~math
       p(\lambda)\le K\lambda^2 D^\nu p'_+(\lambda)+K H\lambda^2
                              \qquad(0<\lambda\le\lambda_0).
~~~

Decrease $\lambda_0$ so $4K\lambda_0\le1$. Then $R(\lambda)=p(\lambda)-2KH\lambda^2$ satisfies $R\le K\lambda^2 D^\nu R'$ almost everywhere. Indeed the extra derivative term is $4K^2H\lambda^3 D^\nu\le KH\lambda^2$. Integrating the inequality with multiplier $\exp(1/(K D^\nu\lambda))$ and using $p(\lambda_0)\le\lambda_0$ gives

~~~math
 p(\lambda)\le 2KH\lambda^2+
      \lambda_0\exp\left(-\frac1{2K D^\nu\lambda}\right)
                  \qquad(0<\lambda\le\lambda_0/2).                   \tag{9}
~~~

As $D^\nu T\le C_1$, the last term is $O(H\lambda^2)$ for $\lambda$ below a sufficiently small fixed constant. This proves the first bound in (2) and yields $M\ll H\lambda$ on a slightly shorter interval by convexity.

For the second bound in (2), insert the sites of $I$ from right to left. At an insertion, translate exponents to put the inserted site at zero. This preserves Haar measure since $\beta$ is a unit. In (6) at $\xi=1$ all neighbors are nonzero. Also $H\sum r_j^2\ll1$ by (4) and summation on doubling intervals below one. Thus $Q(1)\ll\lambda M\ll t^2/H$. The identity $\cos^2 y_1=(1+\cos y_2)/2$ and $Q(2)\le M$ now bound the log increment by

~~~math
       t Q(1)+t^2(1+Q(2))/4+O(t^3)\le t^2/4+O(t^3/H).
~~~

Here we expanded $e^{t\cos y_1}$ and used $\ln z\le z-1$. Summation finishes (2).

## The projection on the rotating grid

Under (1) use the additive map that averages the evaluations at the $z_b$ over $b\in B$. It has $U(1)=1$ and $r_j\le1$. Set $D=T^{-1-\epsilon}$ and choose $1/(1+\epsilon)<\nu<1$, so $D^\nu T\le1$. For $j=kq+r$ with $k\ge0$, $0\le r<q$, remove the rotation $e^{\mathrm i j\theta}$ from $v_j$. For each $k$ we have

~~~math
 \left(\sum_{r=1}^{q-1}|v_{kq+r}|^2\right)^{1/2}
     \le C e^{-kg}\left(\eta+e^{(k+1)g\eta}-1\right).                 \tag{10}
~~~

Indeed expand $\exp((k+r/q)g d_b)$ in powers of $d_b$. For each positive power $l$, the vector with entries $|B|^{-1}\sum_{b\in B}d_b^l e^{2\pi\mathrm i rb/q}$ has Euclidean norm at most $\sqrt{q/|B|}\eta^l$ by Parseval. The degree zero term with $r\ne0$ is the negative Fourier sum over the omitted residues divided by $|B|$ and has norm at most $\sqrt{q(q-|B|)}/|B|\ll\eta$. Using $(k+r/q)g\le(k+1)g$ proves (10). Squaring and summing over $k$ gives $H\sum_{q\nmid j}r_j^2\ll\eta^2$ by $H\asymp g$ and $e^u-1\le u e^u$ for $u\ge0$.

At $j=kq$, the modulus is

~~~math
        r_{kq}=e^{-kg}|A(kg)|,\qquad
          A(u)=|B|^{-1}\sum_{b\in B}e^{u d_b}.
~~~

Retain in $J$ just the positive $kq$ with $kg\le2\ln(1/D)$. The tail has $H$ times its squared sum $O(D^2)$ by $r_{kq}\le e^{-(1-\eta)kg}$. In the retained range $|A(u)-1|\le e^{u\eta}-1=o(1)$ and $|A'(u)|\le\eta e^{u\eta}=o(1)$. The derivative of $u-\ln|A(u)|$ therefore lies between $1/2$ and $2$. The interval $|r_{kq}-y|\le sy$ has logarithmic length at most $3s$ for $s\le1/2$, hence contains at most $1+6s/g$ retained sites. This proves (4).

## Equal lists

Apply the [marked product calculation (3)](an-exponential-bound-for-disjoint-lists-at-every-prime.md#a-sharper-estimate-when-ordinary-sums-grow-slowly) on the torus, using (2) at $2t$. For $0<b\le1$ it gives

~~~math
 \frac{t^{2h}A_h}{(h!)^2}\mathbb E_{\rm return} b^L
       \le\exp(bmt^2+Cmt^3/H),\qquad
                      A_h\ge(mh/(2e))^h ,
~~~

where $A_h$ counts returning pairs and $2t\le cH$. Take $t=a(Hh/m)^{1/3}$ for a small fixed $a>0$ and $b=h/(mt^2)$. If $b>1$ or $2t>cH$, (3) is trivial after enlarging its constant. Otherwise the exponential costs $e^{O(h)}$. Use $h!\le h^h$ and Markov's inequality at $b^{(1-\rho)h}$ to obtain (3). For an expanding grid use the unit $\beta^{-1}$ and the reversed set $\max(I)-I$, since the original labels are a common unit multiple of the new ones up to relabeling. This also preserves the pressure.

The unresolved case is obtaining the same pressure bound without a projection satisfying (4) or an alternative hypothesis on the conjugates.
