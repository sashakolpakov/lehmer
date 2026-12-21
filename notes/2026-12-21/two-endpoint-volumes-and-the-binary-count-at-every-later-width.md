# Two endpoint volumes and the binary count at every later width

## Transfer of the volume ratio

Let $P$ be a monic real polynomial of degree $d\ge1$ with $`|P(0)|=1`$. We allow repeated roots. Write $`V_m`$ for the matrix of the remainders of the first $m$ powers modulo $P$ in the monomial basis. For $m\ge d$ write

~~~math
 S_m=\ln |V_m\{0,1\}^m|,\qquad Z_m=\mathop{\mathrm{vol}}_d(V_m[0,1]^m).
~~~

**Theorem.** For every $N\ge m\ge d$,

~~~math
 \boxed{\displaystyle
 S_N-S_m\ge\ln Z_N-\ln Z_m-O(d)
                         \qquad\text{if }S_m\le m/10000 .}            \tag{1}
~~~

The smallness requirement is only at the earlier width. More generally it suffices for there to be a real polynomial $f$ divisible by $P$, of degree at most $m$, with $f(0)=1$ and $`\|f\|_2^2\le 1.02`$ in coefficient norm.

For the minimal polynomial of a nontorsion algebraic unit of sufficiently small $H=\ln M(P)$ put $`u_i=|\ln|\alpha_i||`$ at the roots and

~~~math
 R_m=\sum_{i=1}^d\ln\left(1+\frac{\min(m,1/u_i)}d\right),
~~~

using $1/0=+\infty$. Then **without** the smallness requirement on $`S_m/m`$, for all $N\ge m\ge d$,

~~~math
 \boxed{\displaystyle S_N-NH-R_N\ge S_m-mH-R_m-O(d).}                 \tag{2}
~~~

In particular if $\nu$ is the number of roots on the unit circle, then

~~~math
 S_N-S_m\ge (N-m)H+\nu\ln(N/m)-O(d).
~~~

Indeed $(d+N)/(d+m)\ge N/(2m)$ and the nonneutral summands of $`R_N-R_m`$ are nonnegative.

The constants are absolute. This sharpens the [earlier preservation estimate (11)](the-radial-contribution-and-the-largest-folded-minor.md#preserving-an-earlier-excess-above-the-full-radial-term) when $m/d$ is large. The argument uses a finite polynomial to concentrate all rounding errors on the final $m$ columns. Restoring all binary choices there costs only an absolute factor per dimension relative to the volume on those columns.

## A short polynomial with small squared tail

Apply the [support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) to the columns of $`V_m`$. In the integer kernel take a minimizer $L$ of

~~~math
              \ln\det L+(m-\mathop{\mathrm{rank}}L)/200 .
~~~

Here the determinant is the Euclidean covolume in the span. By decreasing the threshold from $\ln\sqrt2$ to $1/200$, the minimum is at most $`48 S_m`$. Under the hypothesis of (1) this is strictly less than $m/200$, so $L\ne0$.

Let $j$ be its first active coordinate, numbering from zero. Intersect $L$ with the hyperplane of zero $j$-th coordinate. Testing this sublattice in the minimum shows that the rank-one orthogonal quotient has determinant at most $e^{1/200}$. A generator of the quotient, viewed as a vector of $`\mathop{\mathrm{span}} L`$, has zero earlier coordinates and a nonzero integral $j$-th coordinate. Indeed it is obtained from a lift by subtracting a vector in that hyperplane. Its coordinate there is therefore $\pm1$. Choose the positive sign and remove the first $j$ zero coordinates. This gives the coefficients of a real polynomial $f$ of degree less than $m$ with constant term one and squared norm at most $`e^{1/100}<1.02`$. It is a multiple of $P$ since the original generator lies in the real kernel, and $P(0)\ne0$.

## The error in the last block

Use any $f$ as in the more general statement. Let $C$ denote the size $N$ lower triangular convolution matrix with entries $`f_{i-j}`$ and zeros for negative indices. Let $V$ now denote just the last $m$ columns of $`V_N`$. These are the image of $`V_m`$ under multiplication by $T^{N-m}$ modulo $P$, an invertible map of determinant of modulus one. Thus

~~~math
       \mathop{\mathrm{vol}}_d(V[0,1]^m)=Z_m,\qquad
       V_N C=[\,0,\ VC_m\,],
~~~

where $`C_m`$ is the size $m$ convolution. The zero block follows from divisibility, since those columns are full shifts of $f$.

Put $G=(VV^{\mathsf T})^{1/2}$. The rows of $G^{-1}V$ are orthonormal, so every column of $`G^{-1}V_N C`$ has squared norm at most $1.02$. Use the [triangular rounding theorem (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) on

~~~math
           \begin{pmatrix}C&0\\ G^{-1}V_N C/100&I_d\end{pmatrix}.
~~~

Its squared column tails are at most $`0.02+1.02/10000<67/3200`$. With inputs $(v,0)$ for $v\in[-1/32,1/32]^N$, the first $N$ output signs $s$ satisfy

~~~math
                 \|G^{-1}V_N(s-v)\|_\infty\le 5100 .
~~~

Indeed the inverse image of the full sign error has sup norm at most $50$, and the last $d$ signs have modulus one.

For each target $`V_N v`$ replace the last $m$ signs by all possible sign words. The resulting full readings include $`e^{S_m}`$ distinct points since the final block is an invertible image of the earlier word and signs are affinely equivalent to bits. All these points belong to the translate by the target of

~~~math
                    K=V[-2,2]^m+G[-5100,5100]^d .
~~~

We claim $`|K|\le C_0^d Z_m`$ for an absolute $`C_0`$. In fact $G=VU$ where $U=V^{\mathsf T}G^{-1}$ has orthonormal columns. For $`|I|=d-k`$, $`|J|=k`$, multilinearity gives

~~~math
   |\det[\,V_I,G_J\,]|
       \le\sum_{|B|=k,\ B\cap I=\varnothing}
                          |\det V_{I\cup B}|\,|\det U_{B,J}|
       \le\sum_{|B|=k,\ B\cap I=\varnothing}|\det V_{I\cup B}| .
~~~

Summing over $I,J$ counts each absolute minor of $V$ at most $\binom dk^2$ times. Use the [zonotope volume formula](the-radial-contribution-and-the-largest-folded-minor.md#statements) and the segment lengths $4,10200$ to obtain the claim. This avoids a loss depending on the number of columns in the last block.

Integrate the number of full sign readings in the translate over the target body. The count is a finite sum of indicators, so the pointwise choice of signs requires no measurability assumption. The result is

~~~math
                   16^{-d} Z_N e^{S_m}\le |K|e^{S_N}.
~~~

This proves (1).

## Increasing the volume in each invariant quotient

Let $A$ denote multiplication by $T$ modulo $P$. For every full-dimensional convex body $B$ and nonnegative integers $`t_1,\ldots,t_q`$,

~~~math
  \mathop{\mathrm{vol}}\left(\sum_{j=1}^q A^{t_j}B\right)
       \ge \mathop{\mathrm{vol}}(B)
                    \prod_{i=1}^d\left(\sum_{j=1}^q|\alpha_i|^{t_j}\right).
                                                                    \tag{3}
~~~

To see this, split off a real invariant line or plane $E$ corresponding to an eigenvalue or a nonreal conjugate pair. Write $b=\dim E$ and $\rho$ for the common modulus. Project along $E$ onto a complement and let $D(y)$ be the $b$-dimensional volume of the section of $B$ at $y$. Write $\bar A$ for the induced quotient map. At every point of $`\sum_j\bar A^{t_j}\{D>u\}`$ the section of the sum on the left has volume greater than $`u(\sum_j\rho^{t_j})^b`$ by Brunn–Minkowski in $E$. Indeed the chosen fibers translate into that fiber after applying the powers of $A$, and their volumes are multiplied by $`\rho^{b t_j}`$. The sets $`\{D>u\}`$ are convex by the same inequality. Apply induction on the quotient to these sets of positive volume, using interiors if needed, and integrate the superlevel measures in $u\ge0$. This proves (3), starting in dimension zero.

For $N\ge2m$ take $q=\lfloor N/m\rfloor$ disjoint blocks of $m$ positions starting at $`t_j=\lfloor(j-1)(N-m)/(q-1)\rfloor`$. The first start is zero, the last is $N-m$ and the successive gaps are between $m$ and $2m$. Thus for $u\ge0$ both $`\sum_j e^{-u t_j}`$ and $`\sum_j e^{-u(N-m-t_j)}`$ are at least an absolute constant times $1+\min(N,1/u)/m$. Apply (3) to $`V_m[0,1]^m`$, taking out $e^{(N-m)H}$ from the expanding factors. For every $i$,

~~~math
 \frac{d+\min(N,1/u_i)}{d+\min(m,1/u_i)}
                   \le 1+\frac{\min(N,1/u_i)}m .
~~~

Consequently

~~~math
                \ln Z_N-\ln Z_m
                     \ge (N-m)H+R_N-R_m-O(d).                       \tag{4}
~~~

For $`m\le N<2m`$ take the first and last blocks of length $m$, each with coefficient weight $1/2$. Their sum is still inside the long zonotope. Apply (3) with these two starts and pay $d\ln2$, using $`R_N-R_m\le d\ln2`$. This proves (4) without a bound on $H$.

## Removing the early smallness condition

Let $P$ be the minimal polynomial in (2), $\tau=1/10000$ and $H\le\tau/8$. We use the [earlier preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support),

~~~math
               S_l-lH\ge S_m-mH-d\ln64\qquad(l\ge m).
~~~

Also $`R_l-R_m\le d\ln(l/m)`$. If $`S_l\le\tau l`$ for some $m\le l\le N$, take the first such $l$. Equations (1) and (4) give $`S_N-NH-R_N\ge S_l-lH-R_l-O(d)`$. If no such $l$ exists take $l=N$, so the same comparison holds trivially.

If $l/m$ is bounded by a sufficiently large absolute constant, earlier preservation proves (2). Otherwise $`S_l\ge S_{l-1}>\tau(l-1)`$, so

~~~math
 S_l-lH-(R_l-R_m)\ge\tau(l-1)-lH-d\ln(l/m)\ge m\ln2\ge S_m
~~~

for sufficiently large $l/m$, since $d\le m$. This proves (2).
