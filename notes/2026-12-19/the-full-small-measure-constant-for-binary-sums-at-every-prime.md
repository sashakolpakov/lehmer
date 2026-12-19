# The full small-measure constant for binary sums at every prime

Put $n=\lceil\log_2 p\rceil$ at an odd prime and let $x$ have multiplicative order at least $n$. Write $H_j$ for the least log Mahler measure of a nontorsion algebraic unit of degree at most $j$, with infinity for an empty class. Let

~~~math
           Y=\#\left\{\sum_{i=0}^{n-1} b_i x^i\bmod p:
                                      b_i\in\{0,1\}\right\}.
~~~

**Theorem.** With $\lambda=10^{-14}$ one has

~~~math
               \boxed{\displaystyle
                   \ln Y\ge n\min\{H_{n-1},\lambda/144\}.}              \tag{1}
~~~

The constant in front of $H_{n-1}$ is one even when comparing all primes and their actual binary sums. No lower bound on the infimum of the $H_j$ is obtained here.

Some binary collisions modulo $p$ may fail to lift to the algebraic unit used in the proof. We use a projection modulo a lattice to count the sums directly. The [triangular rounding theorem](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) makes the error volume small in every projected direction, with an additional determinant factor from the contracting conjugates.

## The projection at a small fixed threshold

At width $j$ let $\Lambda_j$ be the integer kernel of evaluation at $x$ modulo $p$, and take the greatest-rank minimizer of

~~~math
     B(j)=\min_{M\subseteq\Lambda_j}
          \left((j-\mathop{\mathrm{rank}}M)\lambda+\ln\det M\right).
~~~

Here $\det M$ means covolume in the real span and $\det0=1$. Put $l=\lfloor n/2\rfloor$. If the minimizer at $l$ is zero then $B(l)=l\lambda$. The [ordinary binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $\ln Y\ge B(l)/48\ge n\lambda/144$ since the comparison threshold is larger than $\lambda$. This proves (1) in this case.

Otherwise take $M$ to be the greatest-rank minimizer at $n$ and put

~~~math
    W=(\mathop{\mathrm{span}}M)^\perp,\qquad D=\dim W,\qquad
                       J=\mathop{\mathrm{proj}}_W\Lambda_n .
~~~

We record the [variational properties and common divisor argument](../2026-12-18/counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#the-common-divisor-at-a-strict-increase) used here. Every orthogonal quotient of a minimizing lattice by a primitive sublattice has determinant at most $e^{a\lambda}$ at quotient rank $a$, by comparison with that sublattice. Every positive-rank sublattice of the projected kernel $J$ has determinant strictly greater than $e^{a\lambda}$ at rank $a$, by lifting it and using maximal rank. The projection is a lattice because the span is rational. In particular any isometric embedding of a minimizing lattice into the kernel at another width places it inside the greatest-rank minimizer there. Otherwise orthogonal projection contracts a quotient of the first lattice into a sublattice violating the second bound. The minimizer is primitive inside its kernel by the determinant term.

Thus the minimizer at $l$ uses both end positions, since a missing end would permit shifting it into itself, contradicting the other extreme occupied position. All its shifts fitting at width $n$ lie in $M$. Hence **every coordinate is used by $M$**. For each coordinate vector $e_i$, its projection onto $`\mathop{\mathrm{span}}M`$ is a nonzero element of the dual lattice of $M$. It has norm at least $e^{-\lambda}$ by the rank-one quotient bound, applied to the kernel of its pairing with $M$. Consequently

~~~math
       \|\mathop{\mathrm{proj}}_W e_i\|^2\le1-e^{-2\lambda}\le2\lambda
                        \qquad (0\le i\lt n).                             \tag{2}
~~~

There is a monic irreducible polynomial $P$ of degree below $n$, with unit constant term, dividing every row of $M$ and satisfying

~~~math
                 P(x)=0\bmod p,\qquad 0\lt H=\ln M(P)<\lambda.
~~~

Indeed the primitive positive-leading gcd of the rows vanishes at $x$ and has log Mahler measure below $\lambda$ by the common divisor argument at the link above. Its saturation step uses $e^{(2n-2)\lambda}<p$. Select an irreducible factor vanishing at $x$. Monicity and unit constant term follow from the measure bound and the nonzero constant coefficient of the gcd. A cyclotomic factor vanishing there would have to be the cyclotomic polynomial of index equal to the order of $x$ as in [the proof of (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition). Padding $M$ by zeros to that order would contradict the lower bound $(\ln2)/3$ on the log covolume per rank of relations at distinct roots of unity. This proves the claim.

## The finite triangular matrix and its projected determinant

Take the $a$ roots $\beta$ of $P$ inside the unit disk. They are distinct and closed under conjugation. Their product of moduli is $e^{-H}$ by the unit constant coefficient. Put

~~~math
    f(z)=\prod_\beta\frac{1-z/\beta}{1-\bar\beta z}
             =\sum_{k\ge0} f_k z^k,\qquad
           C=(f_{j-i})_{0\le j,i\lt n},
~~~

where $f_k=0$ for $k<0$. Then $C$ is real lower triangular with diagonal one. Since $|f|=e^H$ on the unit circle, every column of $C-I$ has norm at most $\sqrt{e^{2H}-1}\le\sqrt{3\lambda}$.

Let $E$ be the real span of real and imaginary parts of the vectors $(\beta^j)_{0\le j<n}$. We have $E\subseteq W$ by divisibility and $\dim E=a$ by Vandermonde. For the reversal matrix $R$ and transpose $`C^*`$ we have

~~~math
     CC^*=e^{2H}I\ \text{on } E^\perp,\qquad
                 C^* E=R E.                                         \tag{3}
~~~

Indeed the Fourier coefficients of $|f|^2$ give

~~~math
      e^{2H}I-CC^*=\sum_{h\ge1} v_h v_h^*,
                   \qquad v_h=(f_{i+h})_{0\le i\lt n}.
~~~

The span of the $v_h$ is exactly $E$. For $k\ge1$ partial fractions express $f_k$ as a sum of nonzero constant multiples of $\bar\beta^k$. All poles are simple and uncanceled, and the first $a$ vectors suffice by Vandermonde. Thus $E$ is precisely the spectral subspace with eigenvalues strictly below $e^{2H}$. For $`C^*C=RCC^*R`$ the corresponding subspace is $RE$, and $`C^*`$ carries the first subspace onto the second.

Represent orthogonal projection to $W$ in orthonormal coordinates by a $D$ by $n$ matrix $L$. Set

~~~math
              B=(LCC^*L^*)^{1/2},\qquad U=B^{-1}LC .
~~~

The rows of $U$ are orthonormal and

~~~math
        \det B=e^{-(n-D)H},\qquad
                         \|Ue_i\|\le5\sqrt\lambda.                     \tag{4}
~~~

In fact $`CC^*`$ has determinant one and acts by $e^{2H}$ throughout $W^\perp$. For the second assertion the row space of $U$ is the orthogonal sum of $RE$ and $`C^*(W\cap E^\perp)`$. The first projection of $e_i$ has norm at most $\sqrt{2\lambda}$ by (2) applied at the reversed coordinate. On $W\cap E^\perp$ the map $`C^*`$ is a scaled isometry with factor $e^H$. Thus the second projection has norm at most

~~~math
           e^{-H}\|\mathop{\mathrm{proj}}_W C e_i\|
                \le \sqrt{2\lambda}+\sqrt{3\lambda}.
~~~

This proves (4).

## Rounding inside the projected space

Apply [Theorem 2](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) to the block lower triangular matrix

~~~math
             \begin{pmatrix}
                C&0\\ U/(40\sqrt\lambda)& I_D
             \end{pmatrix}.
~~~

The squared off-diagonal norm of each column is at most $3\lambda+1/64<67/3200$. Given $v\in[-1/32,1/32]^n$, append zero auxiliary inputs. The theorem gives signs $`s\in\{-1,1\}^n`$ and a vector $u$ with

~~~math
             s-v=Cu,\qquad \|Uu\|_\infty\le 51\cdot40\sqrt\lambda.
~~~

Indeed the auxiliary coordinates of the inverse image have absolute value at most $50$, and the auxiliary signs have absolute value one. Hence $L(s-v)=BUu$ lies in a fixed centered parallelepiped of volume

~~~math
                    (4080\sqrt\lambda)^D e^{-(n-D)H}.                  \tag{5}
~~~

The number of sign readings modulo $p$ is $Y$ since $p$ is odd. Signs with the same reading have the same image under $L$ modulo $J$. Consequently the image of $L[-1/32,1/32]^n$ in $W/J$, with volume induced from Euclidean volume on a fundamental domain, has volume at most $Y$ times (5).

## Volume left after taking residues

Let $V$ be uniform on $[-1/32,1/32]^n$. The density of $LV$ is at most $(16\sqrt e)^D$. Here is the section argument. For a cube of side one the density is the volume of an affine section parallel to $W^\perp$. Put $`c_i=\|\mathop{\mathrm{proj}}_{W^\perp}e_i\|^2`$. The corresponding unit directions with weights $c_i$ decompose the identity on $W^\perp$. Each coordinate constraint is an interval of length $1/\sqrt{c_i}$ in its direction. By the [geometric Brascamp–Lieb inequality](https://arxiv.org/pdf/2510.14047#page=6) the section volume is at most

~~~math
          \prod_i c_i^{-c_i/2}
           \le\exp\left(\tfrac12\sum_i(1-c_i)\right)=e^{D/2}.
~~~

Here $c_i>0$ by (2). Scaling gives the density bound.

Since $`\mathbb E\|LV\|^2=D/(3\cdot32^2)`$, the ball of radius $\sqrt D/16$ has probability at least one half. Each coset of $J$ meets this ball in at most $7^D$ points. Indeed by the [stable Gaussian bound (4)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) the count is at most

~~~math
             e^{\pi D/256}(1-e^{-1/(2e)})^{-D}\le7^D,
~~~

using that all sublattices of $J$ have determinant at least one. The restriction of the law to the ball therefore has density at most $(112\sqrt e)^D$ after projection modulo $J$. The volume of the image is at least $400^{-D}$ since $D\ge a\ge1$. Comparing with (5) gives

~~~math
         \ln Y\ge (n-D)H+
                    D\ln\left(\frac1{400\cdot4080\sqrt\lambda}\right)
                         \ge nH.
~~~

The last inequality uses the displayed choice of $\lambda$ and $H<\lambda$. As $H\ge H_{n-1}$ this completes (1).

## A simultaneous degree and measure bound

Put $b=(\ln Y)/n$. Whenever $150b\le10^{-14}$, the proof applies at the smaller threshold $\sigma=150b$ in place of $\lambda$. In fact the zero-minimizer case would give $b\ge\sigma/144>b$. Thus a unit $P$ as above exists, and the calculation with the error volume gives

~~~math
        \ln Y\ \ge\ nH+D\left(\tfrac12\ln(1/b)
                       -\ln(400\cdot4080\sqrt{150})-H\right).          \tag{6}
~~~

Here $D\ge\deg P$, since all rows of the minimizer are multiples of $P$. The bracket is positive by $H<\sigma\le10^{-14}$. Thus the excess over the full measure term alone pays for a degree term with leading coefficient $1/2$ as $b$ tends to zero.

One can even take $H$ in (6) to be the log measure of the entire primitive gcd of the minimizing rows. To verify this, take all its roots in the open unit disk, including multiplicities, in the product defining $f$. Use their evaluation vectors and derivatives up to order one less than multiplicity to define $E$. Divisibility still gives $E\subseteq W$, and no simplicity assumption is necessary in (3). Indeed partial fractions give the positive-index coefficients as sums of $q_\beta(k)\bar\beta^k$, with $\deg q_\beta$ exactly one less than the multiplicity of $\beta$ since the pole has that order. Each $v_h$ therefore belongs to $E$. If a real vector $z$ is orthogonal to all $v_h$, then

~~~math
     \sum_{\beta\ \mathrm{distinct}}\bar\beta^h
          \sum_{i=0}^{n-1} z_i\bar\beta^i q_\beta(i+h)=0
                                      \quad(h\ge1).
~~~

The individual polynomials in $h$ vanish, by taking generating functions and separating their distinct poles. Reading coefficients from highest degree down shows $\sum_i z_i\bar\beta^i i^j=0$ for every $j$ below that multiplicity. Thus the $v_h$ span $E$, as required. The codimension $D$ now bounds the total degree of the gcd, including all its cyclotomic factors.

## Prescribing the number of selected sites

Let $Y_{n,k}$ count the sums with exactly $k$ of the $n$ bits equal to one. Uniformly for $|2k/n-1|\le1/64$ one has

~~~math
   \boxed{\displaystyle
      \ln Y_{n,k}\ge n\min\{H_{n-1},\lambda/192\}
                                         -O(\ln(2n)).}                \tag{7}
~~~

The implied constant is absolute. Use $r=\lceil200000\ln(2n)\rceil$ reserved positions at the end. If $r\ge n/4$ the estimate follows from $Y_{n,k}\ge1$, so suppose otherwise. Put $m=n-r$, $w=2k/n-1$ and $l=\lfloor n/3\rfloor$. Every subset of the first $l$ sites can be extended to size $k$ by a fixed choice of added sites **for each initial size**. Among the $l+1$ initial sizes, one thus supplies at least $Y_l/(l+1)$ distinct final values, where $Y_l$ counts all initial sums. Consequently if the minimizer at $l$ is zero we get

~~~math
          \ln Y_{n,k}\ge l\lambda/48-\ln(l+1)
                         \ge n\lambda/192-\ln(l+1).
~~~

Otherwise apply the projection argument at width $m$ instead of $n$. We have $2l\le m$, so the first $l$ sites still force every coordinate to be used. The common divisor argument applies by $e^{(2m-2)\lambda}<p$ and the order bound. Keep the same letters $H,C,U,L,D,J$ at width $m$.

### Reserving the count in the rounding

In the block matrix used above, append to $U/(40\sqrt\lambda)$ the single additional row

~~~math
                \frac{\mathbf 1^* C}{1000\ln(2m)}
~~~

and enlarge the auxiliary identity block accordingly. Each numerator entry is a partial sum of the coefficients of $f$ of length $j\le m$. On the unit circle $|f|=e^H$, so by Fourier inversion the absolute value is at most

~~~math
     e^H\int_{-1/2}^{1/2}\min\{j,1/(2|t|)\}\,dt
               =e^H(1+\ln j)\le4\ln(2m).
~~~

Thus the squared column bound is now at most $3\lambda+1/64+(4/1000)^2<67/3200$. Rounding gives the same error parallelepiped (5) with $m$ replacing $n$. In addition the signs satisfy

~~~math
             |\mathbf 1^*(s-v)|\le51000\ln(2m).
~~~

Restrict the inputs to the strip $`|\mathbf 1^*v-mw|\le1`$ inside $[-1/32,1/32]^m$. Then the number $h$ of positive signs obeys

~~~math
       |2h-m(1+w)|\le1+51000\ln(2m)\lt r(1-|w|).
~~~

It follows that $0\le k-h\le r$. Indeed $2(k-h)$ differs from $r(1+w)$ by at most the displayed error.

### The projected volume of the strip

Start with the smaller cube $[-1/128,1/128]^m$. The same second moment and section argument gives image volume at least $1600^{-D}$ in $W/J$, since the density before taking residues is now at most $(64\sqrt e)^D$. Partition by the coordinate sum into at most $m+1$ intervals of length at most one in $[-m/128,m/128]$. One piece has projected volume at least $1600^{-D}/(m+1)$. If the midpoint of its sum interval is $a$, translate the piece by $(w-a/m)\mathbf 1$. Its volume modulo $J$ is unchanged, its coordinate magnitudes are at most $1/128+1/64+1/128=1/32$, and it lies in the required strip.

Consequently the number of distinct readings on the first $m$ sites with some admissible count $h$ is at least

~~~math
       \frac{e^{(m-D)H}}{(m+1)(1600\cdot4080\sqrt\lambda)^D}
                                    \ge \frac{e^{mH}}{m+1},
~~~

by (5) and $`1600\cdot4080\sqrt\lambda\,e^H<1`$. Some single count supplies at least $e^{mH}/(m+1)^2$ distinct readings. Complete each with the same $k-h$ sites in the reserved positions. The resulting sums remain distinct and $rH=O(\ln(2n))$, proving (7).
