# The exact small-measure bound at one fixed cardinality

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x$ a multiplier of order at least $n$. Put

~~~math
   Y_{n,k}=\#\left\{\sum_{i\in A}x^i\bmod p:
               A\subseteq\{0,\ldots,n-1\},\ |A|=k\right\}.
~~~

Let $H_j$ be the smallest log Mahler measure of a nontorsion algebraic unit of degree at most $j$, with infinity for an empty class. With $\sigma=10^{-40}$ we have, at every eligible prime,

~~~math
        \boxed{\displaystyle
           \ln Y_{n,k}\ge n\min\{H_{n-1},\sigma/384\}
                                \qquad (|2k/n-1|\le1/64).}             \tag{1}
~~~

This removes the logarithmic subtraction in the [earlier bound (7)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#prescribing-the-number-of-selected-sites) at a smaller absolute cutoff. Whether the $H_j$ are bounded away from zero remains open.

We keep the count as an extra integer coordinate of the reading, use a central hyperplane section of the input cube, and bound how much volume can be lost by slicing the error parallelepiped. The number of sites to reserve depends on a polynomial degree.

## The lattice with a count coordinate

We use the proof of the [full binary transfer](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) with the following changes. At width $j$ use the list $(x^i,1)$ in $\mathbb F_p\times\mathbb Z$ and take the greatest-rank minimizer $M_j$ of

~~~math
       (j-\mathop{\mathrm{rank}}M)\sigma+\ln\det M
~~~

over sublattices of its integer relation lattice. Thus the kernel imposes both modular evaluation zero and integer coefficient sum zero. Determinants are Euclidean covolumes in the respective spans and $\det0=1$. Take $l=\lfloor n/3\rfloor$. For $n<6$ the claim follows from $Y_{n,k}\ge2$ by keeping $k-1$ sites fixed and varying the last one.

If $M_l=0$, the [ordinary binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) applied to this list gives

~~~math
             (l+1)Y_{n,k}\ge\sum_{h=0}^l Y_{l,h}
                          \ge e^{l\sigma/48}.
~~~

The left inequality extends all sets of each given size $h$ by the same $k-h$ positions outside the first $l$ sites. Moreover $Y_{n,k}\ge n-k+1\ge l+1$ by varying the last site and using the distinct powers. Since $l\ge n/4$ for $n\ge6$, this proves (1).

Henceforth $M_l\ne0$. At every width $3n/4\le m\le n$, all coordinates are occupied by shifts from $l$, by the [inclusion and quotient bounds](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-projection-at-a-small-fixed-threshold). Write $`W_m=(\mathop{\mathrm{span}}M_m)^\perp`$ and $D_m=\dim W_m$. The all-ones vector belongs to $W_m$. The projected kernel $J_m$ is a lattice of rank $D_m-1$ in $W_m\cap\mathbf1^\perp$, still with every sublattice of determinant at least one. Each coordinate vector projects to $W_m$ with squared norm at most $2\sigma$ by the same rank-one quotient argument. The [common divisor proof](../2026-12-18/counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#the-common-divisor-at-a-strict-increase) still applies. In its saturation step the integer saturation automatically satisfies the count constraint, and the remaining index divides $p$ by modular evaluation. Multiplication by $X$ preserves both constraints and $e^{(2m-2)\sigma}<p$.

Write $F_m$ for the primitive positive-leading gcd of the rows, $H(m)=\ln M(F_m)$ and $a_m$ for the number of its roots in the open disk with multiplicities. The gcd is monic with unit constant coefficient by the small measure bound. It has a nontorsion factor by the same [cyclotomic exclusion](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) and satisfies $F_m(1)=0$. Consequently

~~~math
       H_{n-1}\le H(m)<\sigma,\qquad
            1\le a_m\le \deg F_m-1\le D_m-1,\qquad D_m\le2\sigma m,
~~~

using the codimension of the multiples of $F_m$ and then summing the squared projections. The gcd at width $m+1$ divides the gcd at $m$ by inclusion of the minimizers under padding. Thus $a_m$ is nonincreasing in $m$.

Reserve the smallest integer $r$ with $0\le r\le\lfloor n/4\rfloor$ satisfying $r\ge200000 a_{n-r}$. Such an integer exists by $a_{n-r}\le2\sigma n$. The first crossing and monotonicity give $r=200000 a_{n-r}$, since $r-1<200000a_{n-r+1}\le200000a_{n-r}$. Set $m=n-r$ and abbreviate $D=D_m$, $W=W_m$, $J=J_m$, $a=a_m$ and $H=H(m)$.

## Two estimates for partial sums

Take the product over the roots $\beta$ of $F_m$ in the open disk with multiplicities. Use

~~~math
      f(z)=\prod_\beta\frac{1-z/\beta}{1-\bar\beta z}
                =\sum_{j\ge0}f_j z^j,\qquad
      C=(f_{i-j})_{0\le i,j\lt m},\qquad
      g_j=\sum_{i=0}^j f_i ,
~~~

with $f_i=0$ at negative indices. Put $\eta=\mathbf1/\sqrt m$. We need

~~~math
            |g_j|\le12a\quad (j\ge0),\qquad
                    \|C^*\eta\|\ge e^{-7a}.                           \tag{2}
~~~

For the first estimate, the variation of $f(e^{it})$ around the circle is $2\pi a e^H$, since each Blaschke factor contributes an increasing argument of total change $2\pi$ and $|f|=e^H$. Since the negative Fourier coefficients vanish, $g_j$ is the integral of this boundary function against the symmetric Dirichlet kernel divided by $2\pi$. The primitive of the kernel from zero to any point in $[-\pi,\pi]$ is bounded by $\pi^2$ in absolute value. Indeed $\sin((j+1/2)t)/\sin(t/2)$ has alternating lobes decreasing in absolute integral up to $\pi$, and the first has integral at most $\pi^2$ by $\sin(t/2)\ge t/\pi$ on $[0,\pi]$. Integration by parts gives $|g_j|\le e^H(1+\pi^2 a)\le12a$, including the boundary term.

For the lower bound put $b=10a+4$, $h=b/m$. We have $2h<1$ by the degree bound. For real $1-2h\le z\le1-h$ and any root $\beta$ in the product,

~~~math
     \ln\left|\frac{1-\bar\beta z}{z-\beta}\right|
        \le\ln\left(1+\frac{4h}{|z-\beta|}\right).
~~~

Indeed $1-\bar\beta z=1-z^2+z(z-\bar\beta)$. Averaged over the interval the right side is less than $4$, by replacing $\beta$ by its real part, centering it in the interval, and using $`2\int_0^{1/2}\ln(5/t)\,dt<4`$. Thus some such $z$ has $|f(z)|\ge e^{-4a}$. The tail from $m$ onwards in $\sum_{j\ge0}g_j z^j=f(z)/(1-z)$ has absolute value at most $12a e^{-b}/(1-z)\le e^{-4a}/(2(1-z))$. By Cauchy–Schwarz,

~~~math
         \|C^*\eta\|=\left(\frac1m\sum_{j=0}^{m-1}|g_j|^2\right)^{1/2}
                \ge\frac{e^{-4a}}{2\sqrt{2b}}\ge e^{-7a}.
~~~

This proves (2).

## Rounding with a count constraint

Use orthonormal coordinates to write $L$ for projection onto $W$ and set $`B=(LCC^*L^*)^{1/2}`$ and $U=B^{-1}LC$. Identify $J$ with its image in those coordinates. By [the finite triangular determinant calculation (4)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-finite-triangular-matrix-and-its-projected-determinant) and its [extension to repeated roots](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#a-simultaneous-degree-and-measure-bound),

~~~math
       \det B=e^{-(m-D)H},\qquad
       \|Ue_i\|\le5\sqrt\sigma,\qquad
       \|B L\eta\|=\|C^*\eta\|\ge e^{-7a}.
~~~

The last identity uses $\eta\in W$. Apply the [triangular rounding theorem](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) to the matrix

~~~math
      \begin{pmatrix}
          C&0&0
          \\ U/(40\sqrt\sigma)&I_D&0
          \\ \mathbf1^* C/(1000a)&0&1
      \end{pmatrix}.
~~~

The squared off-diagonal norm of any column is at most $3\sigma+1/64+(12/1000)^2<67/3200$ by (2) and the bound on each column of $C-I$ from Parseval. Put $w=2k/n-1$ and consider inputs $v$ in

~~~math
             K=w\mathbf1+
                 \big([-1/64,1/64]^m\cap\mathbf1^\perp\big).
~~~

They lie in $[-1/32,1/32]^m$ and have sum $mw$. Appending zeros in the auxiliary coordinates gives signs $`s\in\{-1,1\}^m`$ with

~~~math
       L(s-v)\in B[-\delta,\delta]^D,\qquad
         |\mathbf1^*s-mw|\le51000a,\qquad \delta=2040\sqrt\sigma.
~~~

Indeed the first block of the inverse error is $u=C^{-1}(s-v)$, and both auxiliary blocks applied to $u$ have coordinates bounded by $51$, since their signs have magnitude one and inverse errors have magnitude at most $50$. As $51000a<r(1-|w|)$ every resulting number of positive signs can be extended to the required count $k$.

## Comparing the slice volumes

Put $d=D-1\ge a$ and $\nu=L\eta$, a unit vector. Work in the affine plane $L(w\mathbf1)+\nu^\perp$ modulo $J$ with Euclidean $d$-volume on a fundamental domain. We claim that the image of $LK$ has volume at least $1600^{-d}$.

To see this take the uniform distribution on the central section of the cube of side $h_0=1/32$ and then translate by $w\mathbf1$. The section has volume at least $h_0^{m-1}$. Indeed for the unit cube, the sum of coordinates divided by $\sqrt m$ has an even density nonincreasing on the positive axis by convolution of interval densities. Its variance is $1/12$, so its density at zero is at least one. Among densities bounded by $A$ the second moment is minimized by filling $[-1/(2A),1/(2A)]$ with density $A$. Scaling the central section proves the stated lower bound.

The fibers of $L$ within this section are sections of the original cube parallel to $W^\perp$. The [geometric Brascamp–Lieb section estimate](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#volume-left-after-taking-residues) bounds each such volume by $h_0^{m-D}e^{D/2}$. Thus the density on the affine plane is at most $32^d e^{D/2}\le(32e)^d$, since $L$ restricts to an orthogonal projection in these coordinates. Permutation symmetry on the central section makes its covariance scalar on $\mathbf1^\perp$, with eigenvalue at most $mh_0^2/(4(m-1))\le h_0^2/2$ by the trace. Consequently at least half the projected mass lies within radius $\sqrt d/16$ of its center. As in the same volume estimate, each coset of $J$ meets this ball in at most $7^d$ points by the stable Gaussian bound. This proves the claim since $2(32 e\cdot7)^d\le1600^d$.

Now for each fixed pair consisting of a modular sign reading and its number of positive signs, the possible vectors $Ls$ are identical modulo $J$. This uses equality of the count over the integers. The part of $LK$ attainable from one pair therefore has volume at most the largest section of $B[-\delta,\delta]^D$ perpendicular to $\nu$. This is at most

~~~math
        (2\delta)^d\sqrt D\,\frac{\det B}{\|B\nu\|}
           \le (2\delta)^d\sqrt D\,e^{7a-(m-D)H}.
~~~

Indeed the corresponding section of the input cube has normal $B\nu$, so projection off its largest normal coordinate bounds its area by $(2\delta)^d\sqrt D$. The area scale of $B$ on that hyperplane is $`\det B/\|B\nu\|`$ by the normal transformation formula.

There are at most $51000a+1$ possible counts. At each count the number of distinct modular sign readings is at most $Y_{n,k}$ by extension using the same reserved sites for that count and invertibility of $2$ modulo $p$. Hence

~~~math
      Y_{n,k}\ge
       \frac{e^{(m-D)H-7a}}
        {(51000a+1)\sqrt D\,(1600\cdot4080\sqrt\sigma)^d}.
~~~

The log of the reciprocal of $1600\cdot4080\sqrt\sigma$ exceeds $30$. Also $\ln(51000a+1)\le11a$, $\tfrac12\ln D\le d$, and $(r+D)H\le(200000a+D)\sigma\le d$. Since $a\le d$, the displayed bound gives $\ln Y_{n,k}\ge nH$. This proves (1).
