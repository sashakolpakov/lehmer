# Angular separation in the persistent relations of an orbit

Let $`y_i=T^iy_0`$ for $`0\le i<n`$, where $T$ is an automorphism of an abelian group and $`y_0\ne0`$. Let $R$ be the maximum size of a set of positions on which all binary sums are distinct. On the first $w$ sites minimize

~~~math
  \ln\det A + v(w-\mathop{\mathrm{rank}}A),\qquad v=\ln\sqrt2,
~~~

over lattices of integer relations, with determinant meaning covolume in the real span. Write $B(w)$ for the minimum, $`A_w`$ for the minimizer of largest rank, and $k(w)$ for its codimension. We use the [two comparisons (5) and (7) and the half determinant (8)](a-triple-logarithm-in-the-number-of-independent-positions.md#a-comparison-over-all-widths-with-one-error-budget).

## How long each root survives

Put $M=8192 R$ and suppose $2M\le n$. Take all scales $`s_j=M2^j`$ with $`2s_j\le n`$, starting at $j=0$. Identify rows with polynomials in increasing order of degree. Let $`G_j`$ be the monic gcd over the rationals of all rows in $`A_{2s_j}`$. These lattices are nonzero and $`G_j(0)\ne0`$ by the [endpoint argument](a-triple-logarithm-in-the-number-of-independent-positions.md#a-lower-bound-from-the-two-halves). The gcd at any later scale divides every earlier one, by padding.

Label the roots of $`G_0`$ with their multiplicities. Keep the initial copies of each root at each later scale. For a label $z$ let $`\ell_z`$ count the scales at which it is present, and set

~~~math
  L=\sum_z\ell_z,\qquad \mathcal E=R\ln(2+L/R).
~~~

Use angles in radians modulo $2\pi$ with circular distance. Let $`\delta_z`$ be the least distance from $\arg z$ to the argument of another label $w$ with $`\ell_w\ge\ell_z`$, or infinity if none exists. Distinct copies at the same point have distance zero.

**Theorem.** With absolute constants, writing $`\log_2^+x=\max(0,\log_2 x)`$ and using the limiting conventions at zero and infinity,

~~~math
 B(n)=\tfrac12(\ln 2)L+O(\mathcal E),                                \tag{1}
~~~

~~~math
 \sum_z M2^{\ell_z}|\ln|z||\ll\mathcal E,                            \tag{2}
~~~

~~~math
 \sum_z\min\left\{\ell_z,\log_2^+\frac{1}{M\delta_z}\right\}
      \ll\mathcal E.                                                 \tag{3}
~~~

For example, if $R=o(B(n))$, choose a label with probability $`\ell_z/L`$. Then $`\ell_z\to\infty`$ in probability. For each fixed $\epsilon>0$, with probability tending to one,

~~~math
 \boxed{\displaystyle
   |\ln|z||\le M^{-1}2^{-(1-\epsilon)\ell_z},
   \qquad \delta_z\ge M^{-1}2^{-\epsilon\ell_z}.}                    \tag{4}
~~~

Indeed $L/R\to\infty$ by (1), there are $O(R)$ labels, and $\mathcal E=o(L)$. For the first bound in (4) use $`\ell\ll_\epsilon 2^{\epsilon\ell}`$ on the exceptional set in (2). For the second use (3) directly. In particular all copies beyond the first at any multiple root together have total lifetime $O(\mathcal E)$.

For $`y_i=x^i`$ modulo a prime, the [binary comparison](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) puts $B(n)$ within constant factors of the logarithm of the number of distinct sums. Thus a loss of an unbounded factor between this logarithm and $R$ requires long persistence even for simple roots satisfying (4). The estimate does not rule out that possibility.

## From the rank sum to the gcd

For $`s=s_j`$ let $`Q_s`$ denote the quadratic form of the first $s$ coordinates on the complex orthogonal complement of $`A_{2s}`$, in an orthonormal frame for all $2s$ coordinates. Its eigenvalues lie strictly between zero and one. Put

~~~math
 D_s=\tfrac14\sum_{\lambda\in\mathop{\mathrm{spec}}Q_s}
                 \ln\frac1{4\lambda(1-\lambda)},\qquad
 I=\sum_{w=M}^{n-1}\frac{k(w)}w .
~~~

The cited comparisons give

~~~math
 B(n)=I/2+O(R\ln(2+I/R)),\qquad
 \sum_j D_{s_j}\ll R\ln(2+I/R).
~~~

Indeed the lower comparison retains the sum of the $`D_s`$ on its right before dropping nonnegative terms. We have $k(w)\le2048R$ by the projection argument there, since $vk(w)\le48R(1+\ln(1+k(w)/R))$. Also $k$ is nonincreasing from $M$ onwards. Hence $`I=(\ln2)\sum_j k(2s_j)+O(R)`$ by comparing with both endpoints of each interval of doubling.

Write $`d_j=\deg G_j`$. We have $`d_j\le k(2s)`$ by divisibility. When $4s\le n$ there is some $`2s\le t<4s`$ with $k(t)=k(t+1)$, as otherwise the drop exceeds $2048R$. At such a width the [two shifts argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives a common polynomial of degree $k(t)$ dividing every row at $t$. By padding it divides $`G_j`$. Thus $`d_j\ge k(4s)`$. Telescoping, including an $O(R)$ cost for the last scale, gives

~~~math
         I=(\ln2)\sum_j d_j+O(R)=(\ln2)L+O(R).
~~~

This proves (1) and $`\sum_j D_{s_j}\ll\mathcal E`$.

## A determinant test for a polynomial of the shift

Fix one scale $`s=s_j`$ and assume $`d_j>0`$. Consider the complex space of sequences satisfying the recurrence $`G_j`$ and identify them with their first $s$ entries in Euclidean norm. This is possible since $`d_j\le2048R\le s`$. Write $A$ for the shift forward by one on this space, so $`(Af)_r=f_{r+1}`$. Its eigenvalues with algebraic multiplicity are precisely the roots of $`G_j`$, by the companion matrix on the initial $`d_j`$ entries. On the first $2s$ entries the space consists of the vectors

~~~math
                         (f,A^sf).
~~~

These lie in the perpendicular space defining $`Q_s`$, by divisibility of each relation by $`G_j`$. Write $`\sigma_i`$ for the singular values of $A^s$. On this subspace the compressed first-half form has eigenvalues $`1/(1+\sigma_i^2)`$, by taking right singular vectors in the first half. The defect sum defining $`D_s`$ cannot increase upon compression. Indeed above any threshold greater than $1/2$ there can only be fewer eigenvalues, and likewise below any threshold less than $1/2$, by the variational principle. The summand increases away from $1/2$ on each side. Thus

~~~math
        2D_s\ge\sum_i\ln\cosh(\ln\sigma_i)
          \ge\sum_{z:G_j(z)=0}\ln\cosh(s\ln|z|).                     \tag{5}
~~~

For the second inequality, every complex square matrix $X$ satisfies

~~~math
 \det(1+X^*X)\ge\prod_{\lambda\in\mathop{\mathrm{spec}}X}(1+|\lambda|^2)
~~~

by unitary triangularization and keeping the principal minors in the sum of squared minors. Apply this with $X=A^s$ and divide by $`2^{d_j}|\det X|`$. Taking the last scale of each label in (5), using $`|a|\le\ln\cosh a+\ln2`$ and summing proves (2).

The same argument gives a useful test for **any** polynomial $`P(X)=\sum_{b=0}^{s-1}p_bX^b`$,

~~~math
 \boxed{\displaystyle
  \sum_{z:G_j(z)=0}\ln(1+|P(z)|^2)
                     \ll D_s+s\sum_{b=0}^{s-1}|p_b|^2.}               \tag{6}
~~~

Indeed let $C$ take $2s$ entries to the first $s$ convolutions $`\sum_b p_b f_{r+b}`$ for $`0\le r<s`$. Its squared Frobenius norm is $`s\sum_b|p_b|^2`$. In a right singular frame of $A^s$ take $Z$ diagonal with entries $`\max(1,\sigma_i/2)`$. Then

~~~math
   Y=\binom{1}{A^s}Z^{-1},\qquad
   P(A)=CYZ,\qquad \|Y\|\le\sqrt5,\qquad
   \ln\det Z\le 2D_s .
~~~

For the last inequality use $\ln(\sigma/2)\le\ln\cosh(\ln\sigma)$ when $\sigma>2$. The output of $P(A)$ uses the ambient first-half Euclidean metric. Thus

~~~math
 \begin{aligned}
   \ln\det(1+P(A)^*P(A))
     &=2\ln\det Z+\ln\det(Z^{-2}+Y^*C^*CY)
     \\ &\le 4D_s+\|CY\|_{\rm F}^2
      \le 4D_s+5s\sum_b|p_b|^2 .
 \end{aligned}
~~~

Triangularization as above proves (6), without any assumption on eigenvectors.

## Counting all labels in crowded arcs

Fix $\eta=10^{-3}$ and call a root near if $`s|\ln|z||\le\eta`$. By (5) there are $`O(D_s)`$ other labels. Partition the circle into $N=10000s$ equal cells centered at $`\theta_a=2\pi a/N`$.

For **any** set $J$ of $h$ cells, the number of near labels in those cells, with multiplicity, is $`O(h+D_s)`$. To see this put

~~~math
  P(X)=\frac1s\sum_{a\in J}
       \left(1+2\sum_{b=1}^{s-1}(1-b/s)
                      (e^{-\eta/s-i\theta_a}X)^b\right).
~~~

Each parenthesis has nonnegative real part for $`|X|\le e^{\eta/s}`$, by the Fejér kernel on the boundary and the minimum principle. On a near root in its own cell the real part is at least $s/2$, since every radial weight is at least $e^{-2\eta}$ and the cosine is at least $\cos(\pi/10000)$. Therefore $`|P|\ge1/2`$ at all the desired labels. Discrete orthogonality gives

~~~math
  s\sum_b|p_b|^2\le\frac4s\sum_{b=0}^{N-1}
               \left|\sum_{a\in J}e^{-ib\theta_a}\right|^2
        =4Nh/s.
~~~

Apply (6). This argument counts the entire population of each cell even when it is much larger than one.

It remains to count cells containing a near label with another near label at angular distance at most $\eta/s$. Choose one such pair $z,z'$ per such cell $a$, the first in that cell. Write

~~~math
        z=e^{i\theta_a+b/s},\qquad z'=e^{i\theta_a+b'/s}
       \qquad (|b|,|b'|\le3\eta).
~~~

With $`0\le r<2s`$ set

~~~math
 \begin{aligned}
    u_a(r)&=(2s)^{-1/2} e^{ir\theta_a},
    \\ v_a(r)&=u_a(r)e^{rb/s},
    \\ w_a(r)&=u_a(r)(r/s)\int_0^1 e^{r((1-t)b+tb')/s}\,dt .
 \end{aligned}
~~~

Both $`v_a`$ and $`w_a`$ belong to the recurrence space in the $2s$ entries. The latter is a divided difference in $b$, or the derivative in the repeated case. Put $`H=Q_s-\tfrac12 I`$ on the perpendicular space. Its form between these two vectors has absolute value at least $1/8$. Indeed the signed half sum using $`u_a`$ and $`(r/s)u_a`$ instead is

~~~math
       \frac{1}{4s}\left(\sum_{r=0}^{s-1}r/s
                      -\sum_{r=s}^{2s-1}r/s\right)=-\tfrac14 .
~~~

The error is bounded by $e^{12\eta}-1$ by expanding the product of the two exponentials. Also $`\|w_a\|\le2e^{6\eta}`$.

The matrix with columns $`v_a`$ has operator norm at most $e^{6\eta}\sqrt{N/(2s)}$. In fact this holds with the exponential omitted for the columns $`u_a`$ by discrete orthogonality. Expand $e^{rb/s}$ in its series. Term $m$ multiplies the rows by $(r/s)^m$ and the columns by $b^m/m!$, increasing the norm by a factor at most $(6\eta)^m/m!$. Summation proves the bound. Consequently the number of chosen pairs satisfies

~~~math
     \#\{a\}\ll\sum_a\|Hv_a\|^2\ll\|H\|_{\rm F}^2\le D_s ,
~~~

where the final estimate uses $-\ln(1-y)\ge y$ for $y=(2\lambda-1)^2$. The cell count just proved with (6) now bounds **all** the labels in these cells by $`O(D_s)`$.

Finally include near labels within distance $\eta/s$ of a label outside the near annulus. Such arcs occupy $`O(D_s)`$ cells as well, so (6) handles them. In all,

~~~math
  \#\{z\text{ present at }s:
        \text{another present label lies within angle }\eta/s\}
               \ll D_s.                                             \tag{7}
~~~

Any other label witnessing $`\delta_z`$ is present throughout the lifetime of $z$. Therefore (7) counts $z$ at all $`j<\ell_z`$ with $`M2^j\delta_z\le\eta`$. This accounts for the summand of (3) up to an absolute additive constant per label. Summing (7) proves (3).
