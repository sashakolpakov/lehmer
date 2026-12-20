# A logarithm-free bound for consecutive returns at every prime

Let $p$ have bit length $m$ and let $x$ have order at least $m$ modulo $p$. For $1\le b\le m$ take a uniform interval of $b$ consecutive sites on the cycle of $m$ positions and choose independent uniform $L,R$ inside it. A step is $x^L-x^R$ with exponents represented in $[0,m)$. Let $D_j(b)$ be the probability of returning to zero in $j$ independent steps, and $D_0(b)=1$. At $b=m$ this is the ordinary experiment of two lists with repetitions. Write

~~~math
       w_j(b)=\frac{D_j(b)}{D_{j-1}(b)},\qquad
             g_m=\left(\frac{\ln\ln m}{\ln m}\right)^3 .
~~~

## A bound at all radii

**Theorem.** At every sufficiently large eligible input, simultaneously for all lengths and all integers $j\ge1$,

~~~math
         \boxed{\displaystyle
           w_j(b)\ll \frac{1/b+j/m}{g_m} .}                            \tag{1}
~~~

In particular $w_j(m)\ll j/(m g_m)$ at every radius. For $j=\lceil m/b\rceil$ this gives

~~~math
    \boxed{\displaystyle
      \Pr(L_1=R_1\mid\text{return})\gg g_m,\qquad
        \Psi(m,p,x,b)\gg \max(g_m,b^{-1/2}).}                          \tag{2}
~~~

Here $\Psi$ is the expected fraction of the cycle covered by the $j$ windows conditional on return. These follow by deletion and the [two lower bounds (5)](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds), with $b<4$ immediate. Applying the previous estimate for $w_j$ with just the known lower bound on the factorial crossing would cost a further factor $\ln(1/g_m)$.

There is a stronger comparison with a polynomial at the given prime. Put

~~~math
       q=\min\{i\ge1:(2i)^{2i}D_i(m)\ge(2i)!\},\qquad
                   Q=q/m,\qquad T=\ln(e/Q).
~~~

If $Q$ is sufficiently small, there is one monic irreducible polynomial $F$ with unit constant term, no root of unity and $F(x)=0\bmod p$, of degree $d=o(m)$ as $Q\to0$. Let $H=\ln M(F)$. Uniformly for $m/b\le j\le m$,

~~~math
        \ln(m/j)\le\exp(c/Q)
          \quad\Longrightarrow\quad
        \boxed{\displaystyle
            w_j(b)\ll\frac{j}{m(H+d/m)}}                              \tag{3}
~~~

with an absolute $c>0$. The polynomial can be chosen independently of $b,j$. In fact the denominator admits a finite Gram determinant improvement. We give a proof including the range where $\ln(m/j)$ is larger than the indicated threshold.

## A finite functional for the translations

First work at a nontorsion unit $\beta$ of degree $d$ with minimal polynomial $F$, using equality in $\mathbb Z[\beta]$. Write $v_i$ for the column of $\beta^i$ in its integral power basis and $G_u=\sum_{i<u}v_i v_i^{\mathsf T}$ for prefixes starting at zero. Set

~~~math
        a_m=\begin{cases}
             1 & (m\le d),
             \\ 1-\det G_{m-1}/\det G_m &(m>d).
        \end{cases}
~~~

The finite number $a_m$ is the squared norm of evaluation at zero on the real solution space of this recurrence restricted to $[0,m)$, using the Euclidean norm there. For $m\le d$ this is the whole space. Otherwise use the matrix determinant lemma, since the Gram sum omitting the first column is obtained from $G_{m-1}$ by conjugating with the unimodular matrix of multiplication by $\beta$. Thus there is a real linear functional on the power basis with values $u_i$ at $\beta^i$ satisfying

~~~math
               u_0=1,\qquad
             \sum_{i=1}^{m-1}u_i^2=a_m^{-1}-1 .                      \tag{4}
~~~

Moreover for $d\le m$ and $H\le1$,

~~~math
                      a_m\gg H+d/m .                                 \tag{5}
~~~

Indeed take the modes for the roots inside $|z|<e^{1/m}$ and use the [rescaled prediction identity](the-polynomial-for-a-large-probability-of-missing-the-windows.md#charging-the-degree-as-well-as-the-measure) at $\sigma=1/m$, $c=i=0$. There is a functional with initial value one and $\sum_{i>0} e^{-2i/m}u_i^2=1/(e^{2h}-1)$ where $h\ge\max(H,d/m)$. Its squared norm beyond the first site up to $m-1$ is at most $e^2/(e^{2h}-1)$. Minimize and use (4).

The [random translation bound](a-quadratic-bound-for-translations-from-a-random-mask.md#splitting-the-window-energy-at-a-cut) now gives, at the unit,

~~~math
         D_{2j}^{\beta}(b)\le
             \left(\frac{Cj}{m a_m}\right)^j D_j^{\beta}(b)
                                 \qquad(j\ge m/b).                    \tag{6}
~~~

To see the replacement, take the parameter called $h$ in that proof to be $a_m/2$ and the translating functional to be (4). Every forward difference used in [the random mask proof](a-quadratic-bound-for-translations-from-a-random-mask.md#random-translates) is at most $m-1$. The only required norm bound is $\sum_{i=1}^{m-1}u_i^2\le1/(2h)$. Negative indices used in the construction are defined since $\beta$ is a unit. All other estimates, including the deduction for $m=b$, are unchanged.

## Passing the ratio to the prime

Suppose $Q$ is sufficiently small. The [dissociated dimension estimate (7)](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#weighted-estimates-and-the-size-of-a-dissociated-subset) and shattering give a log binary count per site $\rho\ll QT$. Use the [common polynomial construction](the-polynomial-for-a-large-probability-of-missing-the-windows.md#a-common-polynomial-and-the-mixed-integral) at this $\rho$, independently of $b,j$. It gives $d=o(m)$, $H=o(1)$ as $Q\to0$ and a threshold $t\gg \ln(1/\rho)/\rho\gg1/Q$. Recall that the projection $\Pi$ off the minimizing span takes the lattice $\Lambda$ of modular relations to a lattice with $e^{-t}\Pi\Lambda$ weakly stable. The projection of a modular relation determines its reading at $\beta$.

As in the [mixed integral proof (4)](the-polynomial-for-a-large-probability-of-missing-the-windows.md#a-common-polynomial-and-the-mixed-integral), conditional on return after $2j$ steps, the signed multiplicity vector $N$ satisfies $`\mathbb E\|N\|^2\le4j`$. In particular at least half the mass has $`\|\Pi N\|^2\le8j`$. Use the [stable Gaussian sum (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) with squared width $e^{-2t}$ on the rescaled lattice. This gives

~~~math
    \ln\#\{y\in\Pi\Lambda:\|y\|^2\le8j\}
           \le4j-m\ln(1-\exp(-c_0 e^{2t}))=O(j)
~~~

whenever $\ln(m/j)\le\exp(c/Q)$, upon taking $c$ small enough. The point here is to retain the actual radius $\sqrt{8j}$ in the Gaussian estimate.

Every one of these readings has unconditioned probability at most $D_{2j}^\beta(b)$ at the unit, by the nonnegative Fourier transform. Conversely every return at the unit reduces to a return at the prime. Thus

~~~math
      D_{2j}(b)\le e^{O(j)}D_{2j}^\beta(b),\qquad
                    D_j^\beta(b)\le D_j(b).
~~~

Combining with (6) and log convexity gives

~~~math
          w_j(b)\le\left(D_{2j}(b)/D_j(b)\right)^{1/j}
                                      \ll\frac{j}{m a_m}.             \tag{7}
~~~

This proves (3) by (5).

## Completing the estimate at every prime

For $m/b\le j\le m$ we always have

~~~math
                           w_j(b)\ll jT/q .                           \tag{8}
~~~

Indeed $W\ge|m^{-1}\sum_i z_i|^2$ by averaging the window means. Thus $D_j(b)\ge D_j(m)\ge(cj/m)^j$ by taking $j$ distinct sites and permuting them. Here $\binom mj\ge(m/j)^j$ and $j!\ge(j/e)^j$. Also $D_l(b)\le e^{m/b}l!/(c_1 q)^l$ by the [Gaussian estimate for windows](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds). For $l=j+\lceil j T\rceil$, log convexity gives

~~~math
          w_j(b)\le\left(\frac{D_l(b)}{D_j(b)}\right)^{1/(l-j)}
             \le\frac{l}{c_1 q}
                     \left(\frac{C m l}{q j}\right)^{j/(l-j)}
             \ll\frac{jT}{q}.
~~~

For $b<4$ one may use the trivial bound one. Also $q\le m/2$ for large $m$ by the mass at zero frequency and Stirling.

If $Q\ge1/\ln^2 m$, then $T/Q\ll\ln^2 m\ln\ln m\ll1/g_m$ and (8) suffices. Otherwise the hypothesis on $\ln(m/j)$ in (3) holds automatically for every positive $j\le m$, since $\exp(c\ln^2 m)>\ln m$ eventually. Now $H\gg g_m$ by the [bound for the degree of an algebraic unit](../2026-12-18/power-bounds-for-the-rank-at-the-first-change-of-slope.md#how-many-parameters-a-small-slope-allows). Thus (3) gives (1) for $m/b\le j\le m$. For $j<m/b$ use monotonicity up to $\lceil m/b\rceil$ and for $j>m$ use $w_j(b)\le1$.

## Disjoint ordinary lists

There is an immediate gain in an ordinary subset problem. Draw independent ordered lists of $k$ uniform indices in $[0,m)$ with repetitions, conditioned on equality of the sums of powers modulo $p$. If $P_k$ is the probability that the two lists have no index in common, then for $C_0/g_m\le k\le m/8$ with an absolute $C_0$,

~~~math
                  -\ln P_k\gg k g_m .                                 \tag{9}
~~~

To verify it, normalize the number of returning pairs by dividing by $(k!)^2$, obtaining $A_k=m^{2k}D_k(m)/(k!)^2$. Each multiplicity table then has weight the reciprocal of the product of the factorials of its entries. For $1\le s\le k$ insert one common occurrence at each of $s$ previously unused positions into a disjoint table. Removing the common entries recovers it without changing the weight, giving

~~~math
    P_k^{-1}\ge\binom{m-2k}{s}\frac{A_k}{A_{k+s}}
      =\binom{m-2k}{s}\prod_{i=k+1}^{k+s}\frac{i^2}{m^2 w_i(m)}
      \ge (c k g_m/s)^s .
~~~

For $c k g_m\ge 2$ choose $s=\lfloor c k g_m/2\rfloor$, decreasing $c$ if needed. This proves (9) in the stated range. The insertion is the same as in the [estimate using the factorial crossing](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#consecutive-moments-and-reinsertion), so one can use the larger of $g_m$ and $Q/T$ here.

## Missing all windows at repeated trials

At $j=\lceil m/b\rceil$ let $P$ denote the covered fraction conditioned on return. For any number $l$ of fresh independent uniform points, the probability of missing the same union at all $l$ trials satisfies

~~~math
       \mathbb E(1-P)^l\le
           \min\left(e^{-l/j},\,4\exp(-c g_m\min(l,j))\right).         \tag{10}
~~~

The first bound is deterministic since $P\ge1/j$. For the second suppose $j\ge16$ and $l\ge1$, and put $u=\min(l,\lfloor j/8\rfloor)$. The law $\nu$ of the frequency with density $W^j/D_j(b)$ has

~~~math
     \nu\{W>B/(b g_m)\}
       \le (b g_m/B)^j D_{2j}(b)/D_j(b)\le e^{-j}
~~~

for large absolute $B$ by (1) at $2j$ and log convexity. For the first $u$ test points the fraction $1-\Gamma$ of starts whose windows they hit is at most $ub/m\le1/4$, and at least $ub/(2m)$ except with probability $\le e^{-c' u}$. This follows as in the [width argument](the-polynomial-for-a-large-probability-of-missing-the-windows.md#removing-any-width-restriction), using the bounded differences tail with change $b/m$ per point. The same cancellation estimate there now gives

~~~math
      \mathbb E(1-P)^l
        \le e^{-c'u}+4^{-j}+e^{-j}
               +\exp\left(-\frac{ju b g_m}{2m B}\right).
~~~

This proves (10), reducing the absolute $c$ to cover $j<16$ as well.

All these estimates leave open a positive constant in place of $g_m$. In particular (10) proves an increasing number of test points suffice in a growing width range, while the [majority test](poisson-deviations-for-the-covered-fraction-of-a-return.md#a-tauberian-converse-and-one-majority-test) still requires all sufficiently large widths for the same number of points.
