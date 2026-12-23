# The discriminant and close root pairs in the cost of a finite carry graph

The [finite Perron minimum](a-finite-perron-minimum-and-its-abel-sum.md) pays for both the number of states and the cost per step. Here we bound the first term using the discriminant, the radial distances of the roots and a product over pairs. The product can remove the entire loss from an exceptionally close pair on one side of the circle. We obtain a sufficient summability test and a sharp description of the possible jumps when the normalized minimum is near its known lower bound.

## A bound for a fixed source

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with minimal polynomial $P$, roots $`\beta_i`$ and $H=\ln M(P)$. For a finite set $C\subset\mathbb Z[\alpha]$ containing zero use the matrix

~~~math
         T_C(y,z)=\Pr(y-\alpha z=B-B')
~~~

for independent fair bits. Write $`\delta(C)=-\ln\rho(T_C)`$, where $\rho$ is the spectral radius. Write $`R_N`$ for the negative log probability that two independent fair binary words of length $N$ agree at $\alpha$, reading on powers starting at zero. Put $`h_2=\lim_N R_N/N`$, which exists by subadditivity.

Partition the roots into $I$ of modulus at most one and $O$ of modulus greater than one. Either assignment of roots on the circle works, provided conjugate pairs stay together. For $m\ge d$ put

~~~math
      z_i=\begin{cases}\beta_i&i\in I,\\ \beta_i^{-1}&i\in O,\end{cases}
        \qquad r=e^{-1/m}.
~~~

Write $i\sim j$ when $i,j$ are in the same part. Define

~~~math
 \begin{aligned}
  U_m(P)={}&\frac12\sum_i\ln\frac1{1-r^2|z_i|^2}
             -\frac12\ln|\mathop{\mathrm{disc}}P|+(d-1)H
           \\ &+\sum_{\substack{i\lt j\\ i\sim j}}
                  \ln\left|\frac{r(z_i-z_j)}
                                   {1-r^2z_i\overline{z_j}}\right|.
 \end{aligned}                                                       \tag{1}
~~~

Each term of the pair sum is nonpositive by the disk distance inequality. The individual terms of the first sum can use $`\ln(1+\min(m,1/|\ln|\beta_i||))`$ in place of the displayed logarithms with a total error $O(d)$, using infinity at a zero denominator.

**Theorem.** There is a strongly connected set $C$ containing zero for which

~~~math
 \boxed{\begin{aligned}
        \ln|C| &\le U_m(P)+O\big(d+d\ln(1+\ln(2m)/d)\big),
        \\ h_2&\le \delta(C)\le h_2+O(d/m).
 \end{aligned}}                                                       \tag{2}
~~~

The constants are absolute. This complements the [recording of block boundaries](recording-block-boundaries-for-every-binary-mask.md). We choose a metric in which the norm of each time step is at most $e^{1/m}$. Consequently a record at every $`m`$th cut costs only $O(d)$ per block, including when roots are arbitrarily close.

## The two quadratic forms

Use a separate space for each of $I,O$, omitting empty parts. Its vectors have complex coordinates indexed by that part, with real entries at real embeddings and conjugate entries at conjugate embeddings. Use the squared norm given by the sum of squared moduli, counting both members of each pair. The real dimension equals the number of indices. For that part take

~~~math
       A=\mathop{\mathrm{diag}}(z_i),\qquad v=(1,\ldots,1)^{\mathsf T},
       \qquad G=\sum_{k\ge0} r^{2k} A^k vv^*(A^*)^k .
~~~

These operations preserve the real space just described, and the complex matrices represent their complexifications. The series converges and the first powers span by Vandermonde. Use the norm $`\|y\|_G=\|G^{-1/2}y\|`$. From $`r^2 AGA^*=G-vv^*`$ we have

~~~math
        \|A^j y\|_G\le e^{j/m}\|y\|_G\qquad(j\ge0).                   \tag{3}
~~~

Also for either $s=0$ or $s=d$ and every $1\le l\le m$,

~~~math
     \sum_{k=0}^{l-1} A^{s+k}vv^*(A^*)^{s+k}\preceq e^4G              \tag{4}
~~~

because $s+l\le2m$. Send a state $y$ to the embedding vector $`(\sigma_i y)_{i\in I}`$ in the first space and $`(\beta_i^{-(d-1)}\sigma_i y)_{i\in O}`$ in the second, where $`\sigma_i\alpha=\beta_i`$. Retain the integral states for which both vectors have their respective $G$-norms at most $`K u\sqrt d`$, with $u\ge1$ and a sufficiently large absolute $K$.

### Counting the states

The transformed order is a lattice of covolume $`\sqrt{|\mathop{\mathrm{disc}}P|}\,e^{-(d-1)H}`$. Indeed the original embedding matrix in the power basis is Vandermonde. In our real metric the orthonormal coordinates of a conjugate pair are the real and imaginary parts multiplied by $\sqrt2$, related to the two complex coordinates by a unitary change of rows. The additional scaling on $O$ gives the exponential factor.

Consider the centered half-open fundamental cell from the power basis. In either part the images of the basis vectors are $`v,Av,\ldots,A^{d-1}v`$, in reverse order on $O$. Thus a uniform point of the cell has covariance at most $`e^2G/12`$ in each part by summing the first $d$ terms of the series. Its expected sum of the two squared $G$-norms is $O(d)$. At least half of the cell is inside the product of the two ellipsoids of radii $`K\sqrt d`$. Translate these half-volume pieces by the retained states. The pieces are disjoint and fit in the product of radius $`2Ku\sqrt d`$, which lies in a single ellipsoid of radius $`2\sqrt2 Ku\sqrt d`$ for the direct sum metric.

The Euclidean ball of radius $\sqrt d$ has volume at most $e^{O(d)}$ by comparison with the Gaussian integral. The determinant of each $G$ is

~~~math
        \det G=\det\left(\frac1{1-r^2 z_i\overline{z_j}}\right)
          =\prod_i\frac1{1-r^2|z_i|^2}
             \prod_{i\lt j}\left|\frac{r(z_i-z_j)}
                                     {1-r^2z_i\overline{z_j}}\right|^2
~~~

over that part, by the Cauchy determinant formula. One can obtain it by clearing the denominators in $`\det(1/(1-x_i y_j))`$, factoring out the Vandermonde products in the two lists, and using the lowest-degree term of the geometric series to obtain constant one. The volume comparison gives $`\ln|C|\le U_m(P)+O(d\ln(2u))`$.

## Keeping the whole return

Take a length $N$ divisible by $m$. Use the law $\mathbb Q$ of two independent binary words conditional on having the same total $Y$ at $\alpha$. Given $Y$ under this law, the two words are independent and identically distributed. For $`\eta_j=B_j-\mathbb E_{\mathbb Q}[B_j\mid Y]`$ the [conditional exponential moment bound](a-quadratic-error-bound-for-truncating-neutral-carry-states.md#simultaneous-prefix-bounds-given-an-exact-collision) and Jensen give

~~~math
        \mathbb E_{\mathbb Q}\exp\left(\sum_j t_j\eta_j\right)
                           \le\exp\left(\tfrac12\sum_jt_j^2\right)
~~~

for every real list. This is averaged over the common total. Form a trajectory from one word in each part, starting at zero and using the update

~~~math
                  y\longmapsto Ay+A^s v\,\eta_j .
~~~

On $I$ read the positions backwards with $s=0$. On $O$ read them forwards with $s=d$ and replace $`\eta_j`$ by its negative. At every cut $k$, the difference of the two trajectories in each part equals the corresponding scaled embedding of

~~~math
       y_k^{\rm int}
           =\sum_{j\ge k}(B_j-B'_j)\alpha^{j-k}
           =-\sum_{j\lt k}(B_j-B'_j)\alpha^{j-k},
~~~

where both sums use only the length-$`N`$ word. The equality follows from the common total, and the centerings cancel in the differences. These are integral carries from zero to zero.

In each part use orthonormal real coordinates after multiplying by $`G^{-1/2}`$, and let $L$ be the resulting step matrix. Within a block of $m$ successive positions in the chosen direction, let $X$ be its starting vector. At the cut after $l$ steps the vector is

~~~math
                      L^l X+Z_l,\qquad \|L^l\|\le e \quad(0\le l\le m).
~~~

By (4) every scalar projection of $`Z_l`$ in a unit direction has exponential moments at $t$ bounded by $`\exp(e^4t^2/2)`$. In particular $`\mathbb E_{\mathbb Q}\|Z_l\|^2=O(d)`$.

Record the coordinatewise floors of the trajectory at each block boundary. The joint entropy in nats is $O(dN/m)$. Indeed if $a$ is the previous floor vector, subtract $`\lfloor L^m a\rfloor`$ from the new vector of floors. This transformation of the list is invertible from the fixed initial zero. The resulting integer vectors have expected squared norm $O(d)$, by the step bound and the estimate on $`Z_m`$. Each thus has entropy $O(d)$ by comparison with probabilities proportional to $`e^{-\|v\|^2}`$ on the integer lattice of the corresponding dimension.

At interior cuts use an additional null symbol when $`\|Z_l\|\le Ku\sqrt d/4`$, and otherwise record the floors of $`Z_l`$ with a flag. Each such symbol has entropy $`O(e^{-c u^2d})`$ for an absolute $c\gt0$. Indeed a $1/2$-net of at most $5^d$ points on the unit sphere and the scalar moment bound give $`\mathbb Q(\|Z_l\|>t)\le 2\cdot5^d\exp(-t^2/(8e^4))`$. As in the [exceptional record estimate](the-state-cost-of-surviving-every-binary-mask.md#a-short-record-even-for-very-long-words), the flag and the expected squared norm on the exceptional event each cost exponentially little by tail integration. Apply the same discrete Gaussian comparison there.

Agreement of records forces the two trajectories to differ by at most $`Ku\sqrt d`$ at every cut. The starting difference is at most $\sqrt d$, its propagated norm is at most $`\exp(1)\sqrt d`$, and the two increment vectors either have matching floors or each satisfies the null-symbol bound. Conditional independence given $Y$ and Jensen bound the probability of agreement under $\mathbb Q$ below by the exponential of minus the combined record entropy. Thus

~~~math
      T_C^N(0,0)\ge
          \exp\big(-R_N-O(Nd/m+Ne^{-cu^2d})\big).
~~~

Choose $`u=\max(1,\sqrt{\ln(2m)/(cd)})`$. Every return stays in the strongly connected component of zero, so restrict to this component and let $N$ tend to infinity through multiples of $m$. This proves the upper bound on the cost in (2). Conversely every length-$`N`$ entry is at most $`e^{-R_N}`$ because endpoints fix a difference of two independent readings and this difference has largest probability at zero by Cauchy–Schwarz. Taking roots gives the lower bound in (2).

## The state charge of an optimizer

Use $`m=2^j`$, $`w_j=W(m)/m`$, $`b_j=\ln k(m)`$ from the [finite minimum](a-finite-perron-minimum-and-its-abel-sum.md#the-finite-test). Realize a smallest optimizer by any unit $\alpha$ as there and write $`\delta_j=\delta(C)`$, so $`w_j=\delta_j+b_j/m`$. Suppose uniform growth fails. Then $`w_j\to0`$, and eventually $`d\le m`$, $H=o(1)$. Indeed $`R_m\le mw_j`$ by the endpoint bound. The [support versus peak estimate](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives log support at most $`96R_m`$. A binary collision forces $d\lt m$, and the [fitted estimate (5)](the-state-cost-of-surviving-every-binary-mask.md#sharpness-at-a-low-rate) gives $H=o(1)$.

Put $`c_*=12^{-1/3}/2`$ and $`L_j=\ln(1/\delta_j)`$. We have

~~~math
 \boxed{\begin{aligned}
      b_j/d &\ge c_*\delta_j^{-1/3}
                            (L_j+\tfrac32\ln L_j-O(1)),
      \\ b_j+m(\delta_j-h_2)&\le U_m(P)+O(d+\ln(2m)).
 \end{aligned}}                                                       \tag{5}
~~~

The upper bound follows by comparing with (2) at this same unit. For the lower bound take

~~~math
         N=\left\lceil \frac{c_*}{3}\,d\,\delta_j^{-4/3}
                     (L_j+\tfrac32\ln L_j)\right\rceil .
~~~

The endpoint bound gives $`b_j\ge R_N-N\delta_j`$ also at this length. The [second-term fourth-root estimate (1)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives, with $t=N/d$,

~~~math
            R_N/d\ge 24^{-1/4}t^{1/4}
                              (\ln t+\ln\ln t-O(1))^{3/4}.
~~~

Here $`\ln t+\ln\ln t=\tfrac43(L_j+\tfrac32\ln L_j)+O(1)`$. Substitution gives the stated constant. The transition cost is positive since a nonempty finite set in characteristic zero cannot be closed under both moves differing by a unit translation.

### A sufficient summability estimate

For $d\ge\ln(2m)$ put $`D_j=\max(2,U_m(P)/d)`$. Equation (5) forces $`D_j\to\infty`$ along these indices under failure, and $`\delta_j\gg(\ln D_j/D_j)^3`$. Indeed writing $`v=\delta_j^{-1/3}`$ gives $`v\ln v\ll D_j`$. In particular

~~~math
              \frac{b_j}{m w_j}\ll
                    \frac{d\,D_j^4}{m(\ln D_j)^3}.                    \tag{6}
~~~

Thus convergence of the series on the right over these indices would prove uniform growth. One may restrict further to any of the fixed-power jump sets in [the Abel test](a-finite-perron-minimum-and-its-abel-sum.md#only-jumps-approaching-a-square). Indeed the omitted small degrees have $`b_j\ll(\ln(2m))^2`$ by (5) and (1), so their contributions on the left are summable by $`w_j\gg(\ln j/j)^3`$. The criterion allows choosing the realization and the assignment of neutral pairs separately at each index. It does not give convergence unconditionally.

### Near the known lower bound

Write $`c_0=9/(4(\ln2)^3)`$ and $`f_j=c_0(\ln j)^3/j^3`$. Along any sequence with $`w_j/f_j\to1`$,

~~~math
 \boxed{\displaystyle
            b_j\sim \tfrac12 d\ln m,\qquad
            \ln|\mathop{\mathrm{disc}}P|=o(d\ln m).}                    \tag{7}
~~~

Indeed the first line of (5) with $`\delta_j\le w_j`$ gives $`b_j/d\ge(1/2-o(1))\ln m`$. For the upper side one can use the [all-embedding box estimate (6)](a-finite-perron-minimum-and-its-abel-sum.md#the-degree-must-change-at-these-jumps), giving $`b_j/d\le(\ln m)/2+O(1)`$. The degree tends to infinity by finiteness at bounded degree and bounded measure. Now compare (5) with (1), dropping the nonpositive pair terms and using $`1/(1-r^2|z_i|^2)\le O(m)`$. This gives the discriminant assertion, and also shows that the sum of the absolute values of the pair terms is $o(d\ln m)$.

The same bounds force $`\delta_j/f_j\to1`$, since a fixed fractional reduction would contradict the upper bound on $`b_j/d`$. In particular $`b_j/(m w_j)\to0`$. Testing the minimizing line at $j$ also at $j-s$ for fixed $s\ge1$ gives
$`w_j\le w_{j-s}\le w_j+(2^s-1)b_j/m`$.
Thus (7) holds there too. If $j$ is also one of the [records (5)](a-finite-perron-minimum-and-its-abel-sum.md#only-jumps-approaching-a-square), the degrees of any two such realizations now satisfy

~~~math
                   \frac{d_{j-s}}{d_j}\le 2^{-s}+o(1).
~~~

Even the immediately preceding degree can therefore be at most half as large asymptotically in this regime. The argument does not exclude changes of source on that scale.
