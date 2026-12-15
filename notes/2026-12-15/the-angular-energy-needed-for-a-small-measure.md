# The angular energy needed for a small measure

Let $P$ be a monic irreducible reciprocal noncyclotomic integer polynomial of degree $d\ge2$. Assume that no quotient of distinct roots is a root of unity. Write $H=\log M(P)$, and let $\alpha_i$ be its roots with arguments $u_i=\alpha_i/|\alpha_i|$. Define two angular statistics. The first uses only $2d$ Fourier coefficients,

~~~math
 S_j=\sum_{i=1}^d u_i^j,\qquad A=\sum_{j=1}^{2d}\frac{|S_j|^2}{j}.
~~~

For the second, write the angles in grid units as $u_i=e^{2\pi\mathrm{i}y_i/d}$, in nondecreasing order, extended by $y_{i+d}=y_i+d$. Fit a rotated regular polygon by least squares and put

~~~math
 E=\min_{c\in\mathbb R}\frac1d\sum_{i=1}^d(y_i-i-c)^2,
 \qquad V=E+1/12.
~~~

Both quantities allow repeated arguments and arbitrary root moduli. The following estimates hold independently of the degree.

1. At $k=\lceil24\sqrt{1+V}\rceil$ one has $H>2^{-k}$. In particular an upper bound on $E$ above a specified degree gives an explicit determinant margin on that entire tail.
2. Along every sequence with $H\to0$, put $L=\log(1/H)$, $X=H^{-1/3}$ and $a=12^{-1/3}$. The prime-weighted determinant gives

~~~math
             \liminf\frac{E}{XL}\ge\frac a{19},\qquad
             \liminf\frac{A}{dXL}\ge\frac{3a}{46}.
~~~

The elementary dyadic calculation below already gives $E>L^2/121$ eventually and $\liminf A/(dL\log L)\ge1/(3\log2)$. A finite recipe for bounded $A/d$ is given below. An upper bound on either statistic throughout the unrestricted degree tail remains open.

## The close pairs in terms of the angular variance

Put $D_{ij}=|\alpha_i-\alpha_j|/\sqrt{|\alpha_i\alpha_j|}$ and let $s$ count the **unordered** pairs with $D_{ij}<1/d$. Put $w=s/d$. For the capped log product define

~~~math
 B=\log d-\frac1d\sum_{i\ne j}\log\max(1/d,D_{ij}).
~~~

The dyadic determinant inequality with the chosen close pairs divided out gives, for every $k\ge2$,

~~~math
 2(2^k-1)H\ge\frac{k^2-1}{3}\log2-\log k-B
              -w\big(2\log k+(k-1)\log2\big).                         \tag{1}
~~~

The factor on the left has been rounded upwards. The geometric smoothing estimate gives $B\le 5/2+10A/d$. [Dividing only the chosen pairs](cutting-off-degrees-without-a-root-separation-hypothesis.md#dividing-only-the-chosen-pairs) · [Smoothing and Fourier truncation](a-degree-tail-test-from-angular-moments-and-close-conjugates.md#smoothing-the-angular-product-at-one-radius)

Choose the minimizing $c$ and put $t_i=y_i-i-c$, so $\sum_i t_i=0$. On the interval from $y_i$ to $y_{i+1}$ take the counting discrepancy $i+c+1/2-y$. Its integral over a period is zero. The integral of its square divided by $d$ is $V$. Indeed at each $y_i$ the antiderivative calculation contributes the difference of the two endpoint cubes, divided by three, which is $t_i^2+1/12$. The analogous difference of squares gives $-t_i$ for the integral of the discrepancy itself. These formulas also hold across zero-length intervals. The nonconstant Fourier coefficients of this periodic discrepancy have magnitudes $|S_j|/(2\pi|j|)$, by integration against its derivative. Thus

~~~math
                     \sum_{j\ge1}\frac{|S_j|^2}{j^2}=2\pi^2 V.
~~~

With $q=1-1/d$, the log-kernel expansion and the Poisson kernel bound from the smoothing proof before truncating give

~~~math
 B\le\frac12+\sum_{j\ge1}\left(\frac{q^j}{dj}+\frac{q^j}{d^2}\right)|S_j|^2
    \le\frac12+2\pi^2(e^{-1}+4e^{-2})V < \frac12+19V.
~~~

Here $q^j\le e^{-j/d}$, and the maxima of $x e^{-x}$ and $x^2e^{-x}$ for $x\ge0$ give the two constants. The last strict bound uses $\pi^2<10$ and $e>8/3$.

To count close pairs, rotate a grid of $d$ equal sectors uniformly through one grid unit. The angular distance in radians of a close pair is at most $2\arcsin(1/(2d))\le\pi/(2d)$ because the angular chord is at most $D_{ij}$. The two angles therefore share a sector with probability at least $3/4$. If a sector contains $m$ roots, lift their arguments to its one-unit interval. Their consecutive integer indices have variance $(m^2-1)/12$. Their positions $y_i$ have variance at most $1/4$. The identity $i=y_i-c-t_i$ and the variance triangle inequality give

~~~math
                  (m^2-1)/12\le 1/2+(2/m)\sum_{i\text{ in sector}}t_i^2 .
~~~

Summing after multiplication by $12m$ gives $\sum m^3\le d(24E+7)$ for every rotation whose sectors have no points on their boundaries. Cauchy–Schwarz bounds $\sum m^2$ by $d\sqrt{24E+7}$. Taking the expectation of $\sum\binom m2$ proves

~~~math
                    w\le\frac23\big(\sqrt{24V+5}-1\big).               \tag{2}
~~~

For $U=1+V$ the estimates give $B<19U$ and $w\le(10/3)\sqrt U$. At $k=\lceil24\sqrt U\rceil$, use $(k^2-1)\log2/3>k^2/5$, $\log k\le k/6$ and $2\log k+(k-1)\log2<21k/20$. The right side of (1) exceeds

~~~math
       k^2/5-k/6-19U-(7/2)k\sqrt U\ge
                (24/5-1/6-7/2)k\sqrt U-19U>2.
~~~

This gives $H>2^{-k}$. For the asymptotic claim choose $k=\lfloor L/\log 2\rfloor$ in (1), so its left side is at most two. If $E\le L^2/121$ along a subsequence, division by $L^2$, using (2), would give

~~~math
            \frac1{3\log 2}\le\frac{19}{121}+\frac{2\sqrt{24}}{33}.
~~~

This is impossible since $\log2<7/10$, $\sqrt{24}<5$, and $19/121+10/33<10/21$. This proves the claimed eventual bound for $E$.

## What close pairs cost in finite Fourier energy

For integers $j\ge1$ let $K_j(u)=|1+u+\cdots+u^{j-1}|^2/j$. This Fejér kernel is nonnegative. Write $N_j=\sum_{h=1}^j|S_h|^2$. Expansion gives

~~~math
             d^2+2N_j\ge\sum_{i,l}K_j(u_i\bar u_l).
~~~

For a close pair at angular distance $\theta$, project the $j$ summands onto the bisector of the arc they span. This gives $K_j\ge j\cos^2((j-1)\theta/2)$ whenever $(j-1)\theta\le\pi$. In particular $K_j\ge j/2$ for each close pair if $j\le d$. If $w>3$ and $j\ge\lceil2d/w\rceil$ as well, we get $N_j\ge sj/4$. Partial summation up to $d$ gives

~~~math
                     A/d\ge (w/4)\log(w/3)\qquad(w>3).                 \tag{3}
~~~

Indeed $A\ge\sum_{j<d}N_j/[j(j+1)]$, and the harmonic sum from $j_0=\lceil2d/w\rceil$ to $d-1$ of $1/(j+1)$ is at least $\log((d+1)/(j_0+1))\ge\log(w/3)$, since $w\le(d-1)/2$.

This constant improves at large $w$. For $\lceil d\log w/w\rceil\le j\le\lfloor d/\log w\rfloor$ the same projection gives $K_j\ge(1-o(1))j$ on every close pair, uniformly in that range. Also $d^2\le sj/\log w$. Consequently $N_j\ge(1-o(1))s j$. The harmonic sum on this range is at least $\log w-2\log\log w-O(1)$, since $d\ge2w$. Thus

~~~math
                        A/d\ge(1-o(1))w\log w\qquad(w\to\infty).        \tag{4}
~~~

Consider any subsequence on which $A/(dL\log L)$ is bounded while $H\to0$. Then $B\le5/2+10A/d=o(L^2)$. Use $k=\lfloor L/\log2\rfloor$ in (1). The left side is bounded, the first term is $(1/(3\log2)+o(1))L^2$, and the coefficient of $w$ is $(1+o(1))L$. Hence $w\ge(1/(3\log2)-o(1))L$. Equation (4) gives the claimed lower limit. If that ratio has no bounded subsequence its lower limit is infinite.

For an explicit finite test suppose $A/d\le C$ above degree $D$, with $C\ge0$. Equation (3) yields $w\le w_0=\max(9,4C)$ since $\log3>1$. Insert $B_0=5/2+10C$ and $w_0$ in place of $B,w$ in (1) and take the first integer $k\ge2$ making the resulting right side at least two. The search terminates since that expression is quadratic to leading order in $k$. It yields $H>2^{-k}$ beyond $D$, and the Gram determinant ratio there is at least $\exp(2^{1-k})$. On the coefficient-bounded admissible list the remaining degrees through $D$ have finitely many polynomials. [From the height to the determinant ratio](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

## Dividing close pairs with multiplicities at prime powers of a root

Take exponents $q=1$ and finitely many primes, with positive integer multiplicities $m_q$. Write

~~~math
 W=\sum_q m_q,\quad N=dW,\quad S=\sum_q m_q^2,\quad
 U=\sum_q q m_q,\quad T=\sum_{i\lt j}\log^+(1/(dD_{ij})).
~~~

The following inequality retains the power-law scale after capping the close distances,

~~~math
 B+2w\left(\log W+\frac1S\sum_q m_q^2\log q\right)
   \ge \frac{2m_1\sum_{q>1}m_q\log q-2HWU}{S}-\log W .               \tag{5}
~~~

Let $V_0$ be the square matrix formed by the Taylor coefficient rows of $1,Z,\ldots,Z^{N-1}$ of orders zero through $m_q-1$ at each $\alpha_i^q$. The confluent Vandermonde formula and integral resultants give

~~~math
        |\det V_0|^2\ge |\mathrm{disc}(P)|^S
                             \prod_{q>1}q^{2d m_1m_q}.
~~~

Indeed the power-order discriminants are multiples of the original discriminant. Frobenius gives $q^d$ dividing the resultant between exponents $1$ and $q$. The root sets at different exponents are disjoint by their distinct positive absolute heights, so the remaining integral resultants have magnitude at least one. [Prime-weighted determinant proof](a-discriminant-test-at-every-slow-prime-multiplier.md#a-finite-prime-sum-for-any-proposed-set-of-weights)

For the upper bound perturb the $m=m_q$ copies of each original $\alpha_i$ to distinct points $z_{ih}=\alpha_i e^{\mathrm{i}h\eta}$, $0\le h<m$. In the $q$ block of the matrix evaluate the functions $z^{q\ell}$, $0\le\ell<N$, at those points. Use sufficiently small positive $\eta$. Order each block by nondecreasing original modulus, group copies of the same root together, and use increasing $h$ within a group. At a row for $(i,h)$ select the $h$ earlier copies of that root and all $m$ copies of each earlier root forming a close pair with $i$. Write $b_i$ for the number of such earlier roots, so $\sum_i b_i=s$. Subtract the interpolation on the selected nodes from the current row. Performed relative to the original rows these operations form a unit lower triangular matrix. Each new entry is the product of the $h+mb_i$ selected differences in $z$, times the divided difference of the monomial at those nodes and the current node.

Set $R_i=\max(1,|\alpha_i|)$. A divided difference of order $v=h+mb_i$ of $z^{q\ell}$ vanishes if $q\ell<v$. Otherwise it is a complete homogeneous polynomial of degree $q\ell-v$ in its $v+1$ nodes, with $\binom{q\ell}{v}\le(qN)^v$ monomials, each of modulus at most $R_i^{q(N-1)-v}$. Hadamard therefore costs at most $\sqrt N(qN)^v R_i^{q(N-1)-v}$ for this row after the selected differences are taken out. Divide the determinant by all within-group Vandermonde products in the original $z$ coordinates, and let $\eta\downarrow0$. For each selected original close pair $(i,j)$ its $m^2$ difference factors are each bounded after division by $R_i$ by $D_{ij}$. This uses $\sqrt{|\alpha_i\alpha_j|}\le R_i$ for the later root $i$. The remaining factor $R_i^{-h}$ at each row is at most one.

The limit on the determinant side is $\det V_0$ up to sign times the product of $(q\alpha_i^{q-1})^{\binom m2}$ over all $q,i$. This follows by first dividing by the within-group Vandermonde in the powered nodes $z_{ih}^q$, which converges to the Taylor-row determinant, and then taking the quotient of the two Vandermondes. Its multiplier has absolute value $\prod_q q^{d\binom{m_q}2}$ since the root moduli have product one. The same powers of $q$ occur in the Hadamard factors from the $h$ earlier copies in each group and cancel. Multiplying the $\sqrt N$ and remaining within-group $N^h$ factors gives $N^{dS/2}$. The radial factors are at most $e^{NHU}$. Each of the $s$ selected root pairs contributes $m_q^2$ factors $qN D_{ij}$ in block $q$, so altogether

~~~math
 |\det V_0|\le N^{dS/2}e^{NHU-ST}\prod_q(qW)^{s m_q^2}.
~~~

Finally $\log|\mathrm{disc}(P)|=d(\log d-B)-2T$. Comparison eliminates $T$ and proves (5). The bound only uses the elementary estimate for the monomial count. All factorials implicit in the Taylor rows are already accounted for by the coalescing Vandermondes.

For an asymptotic application take $z=(2/3)^{2/3}X^2 L$ and $l=\lceil\log z\rceil$. Use $m_1=\lceil l\sqrt{2z/(3\log z)}\rceil$ and $m_q=\lfloor l(1-q/z)\rfloor$ for primes $q\le z$, omitting zero weights. The prime number theorem and partial summation in the cited calculation give the right side of (5) at least $(a-o(1))XL$. In addition $W\sim lz/(2\log z)$ and $\sum_{q>1} m_q^2/S\to1/3$. Therefore $\log W\sim2L/3$, and the weighted average of $\log q$ in (5) is at most $(2/9+o(1))L$. This bounds the close-pair coefficient in (5) as follows. [Weight asymptotics and the constant](a-discriminant-test-at-every-slow-prime-multiplier.md#choosing-the-weights-and-their-cutoff)

~~~math
                   B+(16/9+o(1))wL\ge(a-o(1))XL.                     \tag{6}
~~~


On a subsequence with bounded $V/(XL)$, (2) gives $wL/(XL)=O(\sqrt{L/X})=o(1)$. Since $B\le1/2+19V$, (6) gives $\liminf V/(XL)\ge a/19$. For a subsequence with $A/(dXL)\to b<\infty$, (4) implies $\limsup w/X\le3b$. Indeed whenever $w/X$ is bounded below by a positive number, $\log w\ge L/3-O(1)$, and division of (4) by $XL$ gives the bound. Inserting $B\le5/2+10A/d$ in (6) now yields $a\le(10+16/3)b$, proving the asserted constant $3a/46$.
