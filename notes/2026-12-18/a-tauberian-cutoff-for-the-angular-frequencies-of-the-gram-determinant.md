# A Tauberian cutoff for the angular frequencies of the Gram determinant

At width $n$ and degree $d$, the first $O(d(n/d)^\epsilon)$ folded angular moments suffice to measure the determinant excess up to a factor $O(1/\epsilon)$ and a degree cost. Here $\epsilon>0$ can be arbitrarily small and fixed. A concave quadratic optimization on **one finite cycle** gives both sides of the comparison. Even the first $O(d H^{1/3})$ moments must carry a large signal if $H=\ln M(Q)$ is small and positive for a nontorsion algebraic unit.

The key estimate is a logarithmic gain in the energy charged to intervals where a density reaches its upper bound. It lets us compare the determinant at widely separated widths before applying a positive Fourier cutoff.

## The finite test

Let $Q$ have degree $d\ge1$ and leading coefficient one. Write
~~~math
   H=\ln M(Q),\quad D(m)=\tfrac12\ln\det A_m(Q),\quad
   E(m)=D(m)-mH,\quad G(m)=2D(m)-D(2m),
~~~
where $A_m$ is the Gram matrix of the first $m$ shifts in coefficient norm. For every root $\alpha$ let $x_\alpha=\alpha$ inside the closed disk and $x_\alpha=1/\bar\alpha$ outside it. Use the moments
~~~math
                    s_l=\sum_{Q(\alpha)=0}\bar x_\alpha^l
                        \qquad (1\le l\le K)
~~~
with multiplicities. Fix any integer $p>2K$, including any prime in this range. For $y:C_p\to[0,k+d]$ of mean $d$ set
~~~math
 \widehat y_l=\frac1p\sum_{a\in C_p} y(a)e^{-2\pi i la/p},
                  \qquad w_l=1-\frac l{K+1}.
~~~
Use the concave quadratic maximum
~~~math
 \mathcal C(k,K)=\max_y\sum_{l=1}^K
      \frac{w_l\mathop{\rm Re}(s_l\overline{\widehat y_l})
                 -w_l^2|\widehat y_l|^2/2}{l}.                        \tag{1}
~~~
The value is nonnegative by taking $y=d$. We suppress the cycle length because the estimates are uniform in it.

**Theorem.** There is an absolute $A\ge4$ such that for integers $n\ge k\ge Ad$ and $K\ge1$,
~~~math
 \begin{aligned}
   0\le\mathcal C(k,K)&\le E(k)+d/2\le E(n)+d/2,
   \\ E(n)+d&\ll
     \frac{\ln(n/d)}{\ln(k/d)}
             \left(\mathcal C(k,K)+d+\frac{kd}{K+1}\right).
 \end{aligned}                                                        \tag{2}
~~~
In particular take $0<\epsilon\le1$ and
~~~math
                 k=K=\lceil d(n/d)^\epsilon\rceil .
~~~
Once $n/d$ is sufficiently large in terms of $\epsilon$,
~~~math
             \mathcal C(k,k)+d\ll G(n)+d
                    \ll\epsilon^{-1}(\mathcal C(k,k)+d).              \tag{3}
~~~
Here we used $G(n)\le E(n)\ll G(n)+d$ from [the two boundary conditions (6)](the-two-boundary-conditions-for-a-binary-shift-minimum.md#selecting-a-finite-grid). Keeping the quadratic cost and the pointwise bounds on $y$ gives the comparison in both directions. Dropping them gives the simpler one-sided inequality $\mathcal C(k,K)\le\frac12\sum_{l=1}^K |s_l|^2/l$ by completing squares.

## An energy gain from the saturated intervals

Use the circle of length one and $V(x)=-\ln|1-e^{2\pi i x}|$. Write
~~~math
 B(u,v)=\int (V*u)v,\qquad
      \mathcal E(u)= B(u,u)=\sum_{l\ge1}|\widehat u_l|^2/l
~~~
for real densities. Start with the smoothing used in [the Gram increment theorem (3)–(7)](the-gram-increments-of-every-factor-from-one-short-block.md#a-circle-potential). Contract all $x_\alpha$ by a factor $r<1$ and let $\mu$ be the sum of their Poisson densities, so $\widehat\mu_l=r^l s_l$ for $l>0$. Work with the resulting log modulus $`H-V*\mu`$ and the corresponding smoothed $E$. We remove the contraction at the end.

At width $k\ge4d$ put $b=k+d$. The cited estimates give $0\le\rho\le b$ of mass $k$, $\nu=b-\rho$ of mass $d$, and a nonnegative continuous function $h$ satisfying
~~~math
 h\rho=0,\qquad V*(\mu-\nu)=h-\bar h,\qquad \bar h=\int h ,
 \qquad
 0\le k\bar h+\tfrac12\mathcal E(\nu)-E(k)\le d/2.                     \tag{4}
~~~
Let $I$ run over the open components of $`\{h>0\}`$, of lengths $L_I$. On their union $\nu=b$ almost everywhere, so $b\sum_I L_I\le d$. The endpoint estimate there gives $\int_I h\ll b L_I^2$.

We claim the stronger form of the interval estimate
~~~math
             \boxed{\displaystyle
           k^2\ln(k/d)\sum_I L_I^2\ll\mathcal E(\nu).}                  \tag{5}
~~~
For bounded $k/d$ this follows from [equation (7) there](the-gram-increments-of-every-factor-from-one-short-block.md#controlling-the-intervals-where-the-density-vanishes), since $\mathcal E(\nu)=\mathcal E(\rho)$. For large $k/d$ take the Poisson semigroup $P_t$ with multipliers $e^{-t|l|}$. By Parseval,
~~~math
                 \int_0^\infty\|P_t\nu-d\|_2^2\,dt
                              =\mathcal E(\nu).
~~~
For each $I$ restrict attention to
~~~math
          L_I\le t\le c b L_I/d,\qquad
                       \mathop{\rm dist}(x,I)\le t
~~~
with $c>0$ a sufficiently small absolute constant. Here $t\le c$ and the Poisson kernel is $\gg1/t$ at distances up to $2t$. Consequently
~~~math
             v_I(x,t)=P_t(b\,1_I)(x)\gg bL_I/t,\qquad v_I(x,t)\ge2d.
~~~
At each $(x,t)$ sum over the intervals meeting these restrictions. Positivity gives $P_t\nu\ge\sum_I v_I$. If there is any term, $(P_t\nu-d)^2\ge\frac14\sum_I v_I^2$. Thus the same point can serve several intervals without an overlap loss. Integration gives at least a constant times $b^2 L_I^2\ln(cb/d)$ per interval. This proves (5). In particular,
~~~math
                  k\bar h\ll\frac{\mathcal E(\nu)}{\ln(k/d)}.           \tag{6}
~~~

## Comparing widths with no accumulated degree error

Define
~~~math
 L(t)=\sup_{0\le u\le t+d,\ \int u=d}
                       \left(B(\mu,u)-\tfrac12\mathcal E(u)\right).
~~~
At width $t$ use subscripts $t$ on the densities in (4). Completing the square gives for any such $u$
~~~math
 B(\mu,u)-\tfrac12\mathcal E(u)
    =\tfrac12\mathcal E(\nu_t)-\tfrac12\mathcal E(u-\nu_t)
                                      +\int u(h_t-\bar h_t).
~~~
The last term is at most $t\bar h_t$, with equality for $u=\nu_t$ since $\nu_t=t+d$ wherever $h_t>0$. Hence $L(t)=t\bar h_t+\mathcal E(\nu_t)/2$ and $E(t)\le L(t)\le E(t)+d/2$. The same calculation for $v\ge t$ gives
~~~math
                     L(v)-L(t)\le(v-t)\bar h_t.                       \tag{7}
~~~
This compares the maxima before approximating them by determinants.

For every $t\ge2k$ the [component comparison (8)–(9)](the-gram-increments-of-every-factor-from-one-short-block.md#passing-to-a-factor-at-a-larger-width) with the same polynomial gives
~~~math
            t\bar h_t\ll b^2\sum_I L_I^2
                    \ll \mathcal E(\nu_k)/\ln(k/d).
~~~
Indeed the components at $t$ lie inside the original ones. Those inside a given $I$ have combined length $\ll b L_I/(t+d)$. Apply the endpoint estimate there and then (5) at $k$. The same bound at $t=k$ follows from (6). Use (7) at $t=k,2k,4k,\ldots$ up to $n$, shortening the last step. We obtain
~~~math
   L(n)-L(k)\ll \frac{1+\ln(n/k)}{\ln(k/d)}\mathcal E(\nu_k),
       \qquad
   L(n)\ll\frac{\ln(n/d)}{\ln(k/d)}\mathcal E(\nu_k).                  \tag{8}
~~~
In particular there is just one error of order $d$ in comparing the two determinants.

## The positive Fourier cutoff

Let $F_K$ denote the Fejér kernel of mass one, with Fourier multipliers $(1-|l|/(K+1))_+$. Each admissible vector on the cycle gives
~~~math
                  u(x)=\frac1p\sum_{a\in C_p}y(a)F_K(x-a/p).
~~~
Since $p>2K$, the translates with equal weights average to one. Thus $0\le u\le b$, $\int u=d$, and the objective in (1) is $B(\mu,u)-\mathcal E(u)/2$ with the smoothed moments. This proves its upper bound by $L(k)$.

Conversely sample $`y(a)=(F_K*\nu_k)(a/p)`$. The mean is exactly $d$. Orthogonality on the cycle recovers all coefficients through degree $K$ without aliasing, so $`u=F_K*F_K*\nu_k`$. Write $\nu=\nu_k$. Since $(1-w_l^2)^2\le2l/(K+1)$ for $1\le l\le K$ and $2\sum_{l>0}|\widehat\nu_l|^2\le bd-d^2=kd$,
~~~math
              \mathcal E(u-\nu)\le\frac{kd}{K+1}.
~~~
Completing the square again and using $h\ge0$ gives
~~~math
    \mathcal C(k,K)\ge\tfrac12\mathcal E(\nu)-d\bar h
                                       -\frac{kd}{2(K+1)} .            \tag{9}
~~~
By (6), $d\bar h\le\mathcal E(\nu)/4$ for $k\ge Ad$ with $A$ an absolute integer chosen large enough. Now (8) proves (2). Finally let $r\uparrow1$. The finite maximum varies continuously with the moments on a fixed compact feasible set, and the squared symbols converge uniformly, giving convergence of all the finite determinants. This also handles roots on the unit circle.

## A necessary signal below the degree

Let $Q$ be the minimal polynomial of a nontorsion algebraic unit and take $H>0$ sufficiently small. There are absolute constants $A,B_0$ such that, for
~~~math
                   k=Ad,\qquad K=\lceil B_0 d H^{1/3}\rceil,
~~~
and **every** $p>2K$, we have
~~~math
 \boxed{\displaystyle
     \mathcal C(k,K)\gg d H^{-1/3},\qquad
     \frac1p\sum_{a\in C_p}
        \left|\mathop{\rm Re}\sum_{l=1}^K
             \frac{w_l s_l}{l}e^{2\pi ila/p}\right|\gg H^{-1/3}.}      \tag{10}
~~~
Indeed take $n=\lfloor c d H^{-4/3}\ln(1/H)\rfloor$ with $c>0$ a sufficiently small fixed constant. The [fourth-root determinant estimate (2)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives
~~~math
       D(n)+d\gg c^{1/4}d H^{-1/3}\ln(1/H).
~~~
Subtracting $nH+d$ leaves $E(n)\gg d H^{-1/3}\ln(1/H)$ since the coefficient of $nH$ is at most $c$. In (2) the ratio of logarithms is $O(\ln(1/H))$, so $\mathcal C(k,K)+d+kd/(K+1)\gg d H^{-1/3}$. Fix $B_0$ large enough to absorb the last term. This proves the first bound. In (1) drop the quadratic penalty and use $0\le y\le(A+1)d$ to prove the second.

The sampled function has mean zero, so each sign accounts for half its absolute mean. The same estimate holds for the circle integral by letting $p\to\infty$. On the circle the function is the Fejér mean of $H-\ln|Q|$. Thus even after averaging on a scale larger than a single degree-grid spacing by a factor of order $H^{-1/3}$, this oscillation must grow at least as fast as $H^{-1/3}$. The estimate also forces $\sum_{l\le K}|s_l|^2/l\gg d H^{-1/3}$ by (1). These are necessary conditions. No upper bound contradicting them is assumed.

## The Abel test with fewer moments

At the [dyadic minima](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#matrices-and-rates) write $n=2^j$ and retain the notation $a_j,d_j,Q_j$. Fix $0<\epsilon\le1$ and set $k_j'=\lceil d_j(n/d_j)^\epsilon\rceil$. Use any cycle length above $2k_j'$ at each index. By (3) the desired gap is equivalent to
~~~math
    \sup_{0\lt z<1}\sum_{j\ge j_0}
            \frac{z^j}{2^j a_j}\mathcal C_{Q_j}(k_j',k_j')<\infty.      \tag{11}
~~~
Indeed $\sum_j d_j/(2^j a_j)<\infty$ by the [two convergent sums](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#discarding-the-bounded-part-of-each-logarithm), so $n/d_j\to\infty$. The full series in $(G_j+d_j)/(2^j a_j)$ converges exactly in the positive-gap case. All coefficients in (11) are nonnegative, so monotone convergence identifies the supremum with their sum.

The Abel limit in (11) uses positivity alone. The estimate passing from all angular frequencies to a short initial segment uses the distribution of the energy across scales in (5). Boundedness in (11), or a contradiction to (10), remains open.

## A test on subsets of prescribed size

The real weights can be removed. Take $p>2K$ with $p\ge b/d$, where $b=k+d$ and $k\ge4d$. Put
~~~math
        m=\left\lceil\frac{pd}{b}\right\rceil,\qquad b'=\frac{pd}{m}.
~~~
Let $\mathcal S(k,K)$ be the maximum of zero and the objective in (1) on the vectors $y=b'1_S$ for $S\subset C_p$ of size exactly $m$. For each such set the transform in (1) is just
~~~math
                    \widehat y_l=\frac{d}{m}
                                    \sum_{a\in S}e^{-2\pi ila/p}.
~~~
Then
~~~math
 \boxed{\displaystyle
     \mathcal S(k,K)\le\mathcal C(k,K)
       \le 4\mathcal S(k,K)+O\left(\frac{b\sqrt{bd}}{p}\right).}         \tag{12}
~~~
In particular when $K=k$ take $p\ge 3k\sqrt{b/d}$. The last error is $O(d)$, so the equivalence (11) holds unchanged with $\mathcal S$ in place of $\mathcal C$. At $k=Ad$ and $K$ as in (10), the error is $O_A(d^2/K)$ even for $p$ just above $2K$. Increasing the fixed $B_0$ if necessary gives $\mathcal S(k,K)\gg d H^{-1/3}$ for every such cycle with $p\ge A+1$.

To prove (12), $b/2\le b'\le b$ by rounding and $pd/b\ge1$. This proves the first inequality by feasibility. Take an optimizer $y$ in (1) and replace it by $y'=d+\gamma(y-d)$ where $\gamma=(b'-d)/k\in[1/4,1]$. The new objective is at least $\gamma\mathcal C$ by concavity. The numbers $q_a=y'(a)/b'$ are in $[0,1]$ and sum to $m$.

Set $Q_a=\sum_{0\le i<a}q_i$ for $0\le a\le p$ and choose one uniform $U\in[0,1)$. Include $a$ in $S$ when
~~~math
             \lfloor Q_{a+1}+U\rfloor-\lfloor Q_a+U\rfloor=1.
~~~
Then $|S|=m$ and $\Pr(a\in S)=q_a$. Write $e=b'1_S-y'$. Its expectation vanishes in every coordinate. Each prefix sum $D_a=\sum_{i<a}e(i)$ has magnitude at most $b'$ and $D_p=D_0=0$. Parseval applied first to $e$ and then to its periodic primitive $D$ gives
~~~math
 \sum_{l=1}^K|\widehat e_l|^2\le 2b'd,\qquad
 \sum_{l=1}^K\frac{|\widehat e_l|^2}{l^2}
                  \le \frac{4\pi^2(b')^2}{p^2}.
~~~
Indeed $|e|\le b'$ and its mean absolute value is at most $2d$, while $|\widehat e_l|=|e^{2\pi i l/p}-1||\widehat D_l|$. By Cauchy–Schwarz the quadratic cost of this error is $O(b\sqrt{bd}/p)$. All linear error terms vanish in expectation, including the mixed part of the quadratic term. Some set achieves at least the resulting expected objective. This proves (12) without a logarithmic loss in the number of tested frequencies.

The subset in this test selects angular sample points. The input moments $s_l$ still come from $Q$. For a complementary interpretation using differences of binary sums of powers in a prime cycle, see [the conditional probability formula](the-abel-trace-from-a-conditional-binary-sum-in-one-prime-cycle.md).
