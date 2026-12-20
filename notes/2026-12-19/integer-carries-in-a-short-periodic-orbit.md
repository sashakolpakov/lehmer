# Integer carries in a short periodic orbit

For an algebraic unit $\beta$ with minimal polynomial $P$, write $D=\deg P$, $H=\ln M(P)>0$ and $U=H^{-1/3}$. Work at prime periods $N$ with

~~~math
                         D\ln(6N)\le NH^2.                            \tag{1}
~~~

The shift on the cycle is $`(Sy)_j=y_{j+1}`$. A real word $y$ in turns represents a periodic character orbit when its **carry vector** $z=P(S)y$ is integral. This follows from the presentation of $\mathbb Z[\beta]$ by the relation $P(\beta)=0$ and the unit constant term. The action is

~~~math
             \Delta(y)=\sum_{j=0}^{N-1}(1-\cos(2\pi y_j)).
~~~

For a hypothetical sequence of Salem numbers tending to one, the [critical pressure estimate (7)](the-nuclear-norm-of-phase-translates-at-critical-pressure.md#a-sharper-estimate-at-a-salem-unit) forces $\Delta(y)\ge(1-o(1))\ln(1/H)/H$ on every nonconstant orbit modulo one. Constructing such an orbit with a strictly smaller leading constant would exclude this sequence.

We prove two restrictions on that construction and give a sufficient estimate using only local integer choices and the neutral conjugates.

* For every sufficiently small $H$, a nonzero carry vector supported on at most $cU$ sites forces $`\|y\|_2\ge e^{cU}\|z\|_\infty`$. The amplitudes may be arbitrarily large and the sites can be anywhere. This part works for any algebraic unit, even for complex vectors without integrality.
* For a Salem source, a lift with $`\|y\|_2^2=O(\ln(1/H)/H)`$ cannot have all its carries in clusters of length at most $c' D\ln(1/H)/H$ separated by gaps of length $D/H^2$, for any fixed $c'<1/2$, unless the orbit is zero modulo one. Each cluster can be completely filled.
* In the [local construction](#a-local-construction-using-only-neutral-roots) the real expanding and contracting modes together contribute an exponentially small error. Integer choices on separate blocks of up to $\lfloor D/4\rfloor$ sites can be made independently after specifying an approximate closed path of neutral states. We give the admissible errors explicitly. Finding such a path with the required cost remains open.

All vector norms are unnormalized unless an average is written explicitly. Throughout, asymptotics are for $H\to0$. We use the [degree bound at small log measure](../2026-12-18/the-abel-sum-of-spacings-at-dyadic-ranks.md#what-a-small-log-measure-forces), in particular $\ln D\gg U\ln U$.

## Arbitrary amplitudes at a small number of sites

The [weighted prime-cycle bound](an-exponential-bound-for-the-whole-weighted-prime-cycle-spectrum.md#all-nonconstant-integer-vectors) constrains the size of the carry vector. Here we bound the output **relative to** the largest carry. We use a dilation to estimate the average of a clipped logarithm, then use the original order of the grid for the denominator.

Let $R(T)=\sum_{a=0}^{N-1}r_a T^a$ have $t$ nonzero coefficients, normalized by $\max|r_a|=1$. Write $\zeta=\exp(2\pi i/N)$. There are absolute $c,c_1>0$ such that for $1\le t\le cU$,

~~~math
                \frac1N\sum_{j=0}^{N-1}
                  \left|\frac{R(\zeta^j)}{P(\zeta^j)}\right|^2
                           \ge \exp(c_1 U).                          \tag{2}
~~~

Parseval with $R$ the normalized representative of $z$ in powers $T^{-j}$ yields the assertion about carries after decreasing $c$.

### Clipping the numerator

Put $B=t\ln N$ and $b(v)=\min(B,\ln^-|v|)$, where $\ln^- x=\max(0,-\ln x)$ and $b(0)=B$. We claim

~~~math
                          \frac1N\sum_j b(R(\zeta^j))\ll t.           \tag{3}
~~~

For $t=1$ this is immediate. For $t\ge2$, shift one exponent to zero. Simultaneously dilate the other $t-1$ residues by a nonzero multiplier so that their centered representatives have absolute value at most $C N^{1-1/(t-1)}$. Indeed put $K=\lfloor(N-1)^{1/(t-1)}\rfloor$ and sort the $N$ multiples of this tuple into $K^{t-1}$ equal boxes in the unit torus after division by $N$. Two are in the same box. The multiplier from their difference is invertible by primality. After another monomial shift, the resulting polynomial $R_0$ has degree $a\ll N^{1-1/(t-1)}$ and the grid moduli have merely been permuted.

By [Akhtari and Vaaler, Theorem 1.1](https://arxiv.org/pdf/1810.12413#page=2), $M(R_0)\ge 2^{-(t-1)}$. The integral of $\ln^-|R_0|$ on the circle is therefore at most $\ln t+(t-1)\ln 2$ since $|R_0|\le t$. The total variation of $b(R_0)$ is $O(aB)$, since the derivative of the squared modulus is a trigonometric polynomial of degree at most $a$ with at most $2a$ zeros unless identically zero. On every monotonicity interval the clipped function varies by at most $B$. Thus the average in (3) is at most

~~~math
                       O(t)+O(t\ln N\,N^{-1/(t-1)}) .
~~~

This is $O(t)$ since $\ln N\gg U\ln U$ and $t\le cU$ with $c$ sufficiently small.

In the **original** ordering every $t$ consecutive samples contain one of modulus at least $N^{-t}$. To see this, choose an occupied $a$ with $|r_a|=1$ and use the polynomial

~~~math
                 \prod_{\substack{h\ne a\\r_h\ne0}}
                        \frac{T-\zeta^h}{\zeta^a-\zeta^h}.
~~~

Its coefficient sum in absolute value is at most $N^{t-1}$ by grid separation. Applying its coefficients to the consecutive samples isolates a term of modulus one. This proves the claim.

### Moving the test measure locally

Use the [continuous test for the weighted spectrum](an-exponential-bound-for-the-whole-weighted-prime-cycle-spectrum.md#one-probability-measure-for-all-the-errors) at a sufficiently large fixed parameter. It gives a probability density $w\ll1$ on the unit circle in turns, with

~~~math
             \int w V\gg U,\qquad V(x)=-\ln|P(e^{2\pi i x})|.
~~~

Write $V(x)=-H-\sum_i\ln|1-\gamma_i e^{2\pi i x}|$ where $|\gamma_i|\le1$ by reflecting the exterior roots. For $r=1-1/N$ use the minorant

~~~math
           V_r(x)=-H+\sum_i\big(\ln r-\ln|1-r\gamma_i e^{2\pi i x}|\big).
~~~

Indeed $|1-rv|\ge r|1-v|$ for $|v|\le1$. The integral of $V-V_r$ is $-D\ln r\ll D/N$ by Jensen's formula. The total variation of $V_r$ is $O(D\ln N)$ since each term has two monotone arcs and range $O(\ln N)$.

Move the $w$ mass of each cell $[j/N,(j+1)/N)$ to the first grid point $h/N$ at or after its left endpoint with $|R(\zeta^h)|\ge N^{-t}$, cyclically. This moves it by at most $t$ grid spacings. The resulting probability $\pi_h$ is at most $Ct/N$ at each point. The loss in the integral of $V_r$ is at most $O(tD\ln N/N)$ because each cell has mass $O(1/N)$ and the traversed intervals overlap at most $O(t)$ times. Thus

~~~math
        \sum_h\pi_h V(h/N)\ge c_2U-O(tD\ln N/N+D/N).
~~~

Every cell starting at a sample below threshold already has clipped cost $B$, and cells at or above threshold stay at their own left endpoint. By (3) the new mean of $\ln^-|R|$ is consequently at most $O(t)$, with no additional factor $t$. Under (1), decreasing $c$ if necessary, the mean of $\ln|R/P|$ is at least $c_2 U/2$. Jensen and the cap on $\pi$ prove (2).

In particular no integer filter $A(S)$ with $`\|A\|_1\le\exp(c_1U/4)`$ can turn the carries of a lift of polynomially bounded norm in $1/H$ into a **nonzero** vector supported on at most $cU$ sites. Indeed apply (2) to $A(S)y$ and use the integer lower bound one on the largest resulting carry. This also excludes, for instance, carries with at most $cU$ changes around the period, unless all carries are equal. In that case invertibility gives a constant lift.

## Salem roots and the two real modes

From here on assume $\beta=e^H$ is a Salem number. Write $P(T)=(T-\beta)(T-\beta^{-1})Q(T)$, and denote the $m=D-2$ roots of $Q$ by $\lambda_i$. Put $h=D/2$. We will use

~~~math
     \ln\|P\|_1=o(DH),\qquad
     \ln|P'(\beta)|=(1+o(1))DH,\qquad
     |P'(\beta^{-1})|=\beta^{2-D}|P'(\beta)| .                          \tag{4}
~~~

Here the first norm is the sum of absolute coefficients. For completeness, the neutral Vandermonde product $\prod_{i<j}|\lambda_i-\lambda_j|$ is at least $e^{-O(D)}$ by the nonzero integer discriminant of $P$, since only $O(D)$ bounded factors were omitted. With $r=1-1/D$ the power-series identity

~~~math
     \sum_{a\ge1}\frac{r^a}{a}\left|\sum_i\lambda_i^a\right|^2
                =-\sum_{i,j}\ln|1-r\lambda_i\bar\lambda_j|
                \ll D\ln D
~~~

follows by separating the diagonal and using $`|1-rv|\ge\sqrt r\,|1-v|`$ for $|v|=1$. Cauchy–Schwarz in the power series now gives

~~~math
                 \left|\sum_i\ln|1-z\lambda_i|\right|
                                \ll\sqrt D\ln D\quad(|z|\le r).
~~~

Use $z=\beta^{-1}$ for the derivative, and compare radius one with radius $r$ by the same $\sqrt r$ inequality to bound the circle maximum of $Q$. Each coefficient is bounded by the circle maximum. Since $\sqrt D\ln D=o(DH)$, the first two estimates in (4) follow. The last is reciprocity.

A word of norm polynomially bounded in $1/H$ therefore has $`\|z\|_2\le\exp(o(DH))`$. We use this scale for the real modes. The number of terms and coefficients of the carry vector can both be large.

## Separated clusters of large carries

Suppose $`\|y\|_2^2=O(\ln(1/H)/H)`$ and the integer carries lie in disjoint cyclic intervals of at most $c'D\ln(1/H)/H$ sites, with at least $L=\lceil D/H^2\rceil$ empty sites between consecutive intervals. Allow one interval with the same requirement on its complementary gap. We show that if $c'<1/2$ then $y$ is integral for sufficiently small $H$. This is useful at long periods, where the [single unused interval estimate](sampling-all-integral-numerators-on-a-cycle-with-a-short-unused-interval.md#the-discrete-estimate) can require more than the available gaps.

At each root $\alpha$ of $P$ put

~~~math
              u_\alpha(j)=\left(\frac{P(T)}{T-\alpha}\right)(S)y_j .
~~~

Then $u_\alpha(j+1)=\alpha u_\alpha(j)+z_j$ and interpolation gives $y_j=\sum_\alpha u_\alpha(j)/P'(\alpha)$. The $u_\alpha(j)$ all have modulus at most $\exp(o(DH))$ by (4), since synthetic division uses at most $D$ terms for each coefficient, dividing from the appropriate end according to whether $|\alpha|\le1$ or $|\alpha|>1$.

If the carry polynomial of each interval is divisible by $P$ then $y$ is integral by monic division and invertibility of $P(S)$ on real periodic words. Here the polynomial for an interval $[0,v)$ after rotation is

~~~math
                  B(T)=\sum_{j=0}^{v-1} z_j T^{v-1-j}.
~~~

Its shift by $T^{1-v}$ represents the interval in powers $T^{-j}$. Suppose some interval has $P\nmid B$, and use it as $[0,v)$. The adjacent empty intervals may be taken of the same length $L_0=\lfloor L/2\rfloor$ on each side, disjoint even in the one-interval case. We have

~~~math
              u_\alpha(v)-\alpha^v u_\alpha(0)=B(\alpha).
~~~

At the two real roots this gives $|B(\beta)B(\beta^{-1})|\le\exp(vH+o(DH))$. Thus the nonzero integer norm yields

~~~math
                     \prod_i |B(\lambda_i)|\ge e^{-vH-o(DH)}.         \tag{5}
~~~

Write $w_j=\sum_i u_{\lambda_i}(j)/P'(\lambda_i)$ for the neutral part of the interpolation. On an empty interval, after discarding the first $D$ sites we have $|w_j-y_j|\le\exp(-(1-o(1))DH)$. Indeed the contracting mode decays by a factor $\beta^{-D}$, while the expanding denominator is large by (4).

Take a Hankel matrix $`(w_{a+j+k})_{0\le j,k<m}`$ in the remaining portion of each empty interval, denoted by $H_-$ and $H_+$. Let $`V=(\lambda_i^j)_{0\le j<m,\,1\le i\le m}`$. Each matrix is $`V\mathop{\mathrm{diag}}(c_i^\pm)V^{\mathsf T}`$ where

~~~math
       |c_i^-|=\frac{|u_{\lambda_i}(0)|}{|P'(\lambda_i)|},\qquad
       |c_i^+|=\frac{|u_{\lambda_i}(v)|}{|P'(\lambda_i)|}.
~~~

The absolute values do not depend on the starting points, by the neutral recurrence. The combined row Gram matrix satisfies

~~~math
 \det(H_-H_-^*+H_+H_+^*)
    \ge |\det V|^4\prod_i(|c_i^-|^2+|c_i^+|^2).
~~~

Indeed after taking out the left factor $V$, row $i$ in the concatenation is the tensor of column $i$ of $V$ with $(c_i^-,c_i^+)$. The distance of this tensor from the preceding rows is at least the distance of that column from preceding columns times the norm of the pair, by projecting the first tensor factor. Multiply the squared distances.

Since $|\det V|^2=\prod_i|Q'(\lambda_i)|$ and
$\prod_i|(\lambda_i-\beta)(\lambda_i-\beta^{-1})|=|Q(\beta)Q(\beta^{-1})|=\exp(O(DH))$ by (4), (5) gives

~~~math
   \frac{\|H_-\|_F^2+\|H_+\|_F^2}{m}
      \ge \det(H_-H_-^*+H_+H_+^*)^{1/m}
      \ge (1/2-o(1)) \exp(-2vH/m).
~~~

Here $`\|\cdot\|_F`$ is the Frobenius norm, and the factor $1/2$ uses $|u_{\lambda_i}(0)|^2+|u_{\lambda_i}(v)|^2\ge |B(\lambda_i)|^2/2$. Each squared entry of the two sequences is counted at most $m$ times. Using disjoint pairs of windows of length $2m$ gives

~~~math
             \|y\|_2^2 \gg \frac Lm \exp(-2vH/m)
                        \ge H^{-2+2c'+o(1)}
~~~

since the discarded real-mode error is exponentially small. This contradicts the assumed norm. Hence every cluster is divisible as claimed.

## A local construction using only neutral roots

Here is a sufficient estimate for the missing upper bound on the action. It permits dense carries of large height and independent choices on different intervals. It uses a discrete approximation in the real space of conjugate-symmetric vectors indexed by the $m$ neutral roots. The only matrices to invert in the local test are Vandermonde matrices of size at most $\lfloor D/4\rfloor$.

Define the diagonal matrix $`\Lambda=\mathop{\mathrm{diag}}(\lambda_i)`$ and the column $c$ with entries

~~~math
                   c_i=\frac{\lambda_i^h}{P'(\lambda_i)} .
~~~

Partition $[0,N)$ into $b$ consecutive blocks of lengths $1\le l_j\le\lfloor D/4\rfloor$, starting at $t_j$, and write $t_b=N$ with block indices starting at zero. Choose conjugate-symmetric vectors $v_0,\ldots,v_b=v_0$ in $\mathbb C^m$. The real output prescribed on each block is

~~~math
                 f_{t_j+s}=\sum_i\lambda_i^s v_{j,i}
                            \qquad (0\le s\lt l_j).
~~~

On block $j$ use the matrix with columns $\Lambda^{l_j-r}c$, $1\le r\le l_j$, and denote it by $M_j$. Define the transition residual for an integer list $a_j$ of length $l_j$ by

~~~math
         e_j=v_{j+1}-\Lambda^{l_j}v_j-M_j a_j .
~~~

Fix $0<\rho<1$. The following conditions suffice for the existence of a nonconstant character orbit of action at most $(1-\rho+o(1))\ln(1/H)/H$.

1. The prescribed outputs satisfy $\Delta(f)\le (1-\rho)\ln(1/H)/H$ and
   $\inf_{a\in\mathbb R}\sum_{k=0}^{N-1}\mathrm{dist}(f_k-a,\mathbb Z)^2\ge 1/4$.
2. On each block separately there is an integer list with
   $`\|a_j\|_2\le e^{DH/32}/\sqrt b`$ and
   $\sum_i |e_{j,i}|/|1-\lambda_i^N|\le 1/(10b\sqrt N)$.

In particular the weighted distance test in the second condition is finite. Given the two states, any $l_j$ rows form an invertible system after removing the nonzero row factors. Applying the inverse to the prescribed difference and to the permitted errors bounds the candidate integer lists in those coordinates. The construction needs no consistency check between these lists beyond the shared states. One can also replace the individual budgets by $`\sum_j\|a_j\|_2^2\le e^{DH/16}`$ and $\sum_{j,i}|e_{j,i}|/|1-\lambda_i^N|\le1/(10\sqrt N)$.

### Why the construction works

Use the chosen lists as $z_{t_j+r}=a_{j,r}$ for $1\le r\le l_j$, with cyclic indices. Let $y=P(S)^{-1}z$ over the reals. Write $[s]_N$ for the residue from zero through $N-1$. The periodic Green formula, after a cyclic shift of the output, is

~~~math
 y_{k+h+1}
   =\sum_{\alpha:\,P(\alpha)=0}
       \frac{\alpha^h}{P'(\alpha)}
       \sum_{r=0}^{N-1}
          \frac{\alpha^{[k-r]_N}}{1-\alpha^N}\,z_r .                 \tag{6}
~~~

Indeed solving $u_\alpha(k+1)=\alpha u_\alpha(k)+z_k$ periodically and using interpolation gives the formula with numerator $\alpha^{[k+h-r]_N}$ in place of $\alpha^{h+[k-r]_N}$. Upon changing the exponent the difference in the sum over roots vanishes by

~~~math
               \sum_\alpha \frac{\alpha^s}{P'(\alpha)}=0
                                      \qquad(0\le s\le D-2),
~~~

the leading coefficient in Lagrange interpolation. Only $0\le s<h$ is needed here. This choice of representative suppresses **both** real poles. Their two convolution kernels have combined $\ell^1$ norm

~~~math
 \frac{\beta^h}{(\beta-1)|P'(\beta)|}
      +\frac{\beta^{-h}}{(1-\beta^{-1})|P'(\beta^{-1})|}
                  =\exp(-(1/2-o(1))DH)
~~~

by (4). Thus their output has negligible norm under the budget on $z$.

The neutral summands in (6) form a periodic vector $A(k)$ satisfying
$A(k+1)=\Lambda A(k)+c z_{k+1}$. Hence the exact states $A(t_j)$ satisfy the same block transitions as $v_j$ with zero errors. Iterating the difference through one period gives, for every starting block,

~~~math
             |A_i(t_j)-v_{j,i}|
                      \le\frac{\sum_{r=0}^{b-1} |e_{r,i}|}{|1-\lambda_i^N|}.
~~~

In computing the output inside each block, the state errors therefore cost at most $1/10$ in total Euclidean norm. The direct effect of the injections inside a block involves only the sums
$\sum_i\lambda_i^{h+s}/P'(\lambda_i)$ with $0\le s\le D/4$. By interpolation these sums equal the negatives of the two real terms. By (4) they are bounded by $\exp(-(1/4-o(1))DH)$. The operator norm of the separate within-block convolutions is at most $D$ times this bound. With the budget on $z$ this also costs $o(1)$ in total Euclidean norm. We obtain

~~~math
                \|(y_{k+h+1})_{k=0}^{N-1}-f\|_2\le1/10+o(1).
~~~

The distance of the word from the set of constant words modulo integral words is therefore positive. Its square root of action differs from $\sqrt{\Delta(f)}$ by at most $\sqrt2\pi(1/10+o(1))$ by the triangle inequality on the vectors with entries $(e^{2\pi i x}-1)/\sqrt2$. This proves the action bound. The resulting phases are those of a character, since the prescribed values on the powers respect the polynomial relation modulo one.

The local test retains all potential short orbits in the following sense. A centered lift of a nonconstant orbit with action at most $(1-2\rho)\ln(1/H)/H$, for fixed $0<\rho<1/2$, supplies exact states meeting the test with the summed budgets. Its squared norm is at most $\Delta(y)/8$ by the sine chord bound on $[-1/2,1/2]$, so its carries have norm $\exp(o(DH))$. To check the separation from constant words, every lift $y'$ differing by integers has nonconstant integral carries. Their Fourier values at the $N-1$ nontrivial frequencies have product of moduli at least one by primality and the integer norm. Meanwhile $\prod_{r=1}^{N-1}|P(\zeta^r)|\le2^D e^{NH}$ by the root product. Parseval and the arithmetic–geometric mean inequality bound the squared distance of $y'$ to real constants below by

~~~math
           \frac{N-1}{N}\exp\left(-\frac{2NH+2D\ln2}{N-1}\right)
                         =1-o(1).
~~~

For the exact states the error in the comparison to $f$ is $o(1)$, so the asserted test follows.

The estimates above rule out sparse carries and separated short clusters. They reduce a possible construction with dense carries to finding the displayed neutral states and the local integer approximations. No existence theorem for these states is proved here.
