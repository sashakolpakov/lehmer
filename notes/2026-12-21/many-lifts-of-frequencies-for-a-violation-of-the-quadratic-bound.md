# Many lifts of frequencies for a violation of the quadratic bound

## A necessary condition on the ordinary frequencies

Let $j\ge1$ and $k\ge2$ be integers. At an odd prime of bit length at least $kj$ take a multiplier $x$ of order at least $kj$. For independent fair binary polynomials $f,g$ starting at degree zero put

~~~math
      a=-\ln\Pr(f(x)=g(x)\text{ at length }j),\qquad
      b=-\ln\Pr((T-x)^k\mid f-g\bmod p\text{ at length }kj).
~~~

We also allow the integer model at a monic polynomial $P$ of degree $d$, constant coefficient $\pm1$, with at least one nontorsion root. Here use divisibility by $P$ and $P^k$ respectively over the integers. Write $x$ for the class of $T$ modulo $P$ in this case.

We show that a violation $b>k^2a$ requires a large family of distinct integer vectors obtained from the **ordinary** reading. The proof compares the $D/2$ error in the [Toeplitz power bound (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) with the larger $(D/2)\ln\pi$ in the Gaussian integral at the origin. It applies also to part of the [one fewer collision test](the-number-of-ordinary-collisions-needed-for-convergence.md).

At width $w$ let $\Lambda_w$ be the integer kernel of the ordinary reading. Take the representatives

~~~math
  Y_w=\{y\in[-1/2,1/2)^w:\langle y,\Lambda_w\rangle\subseteq\mathbb Z\}
~~~

of its characters. At a prime these are exactly the centered fractional parts of $(u x^i/p)_{0\le i\lt w}$ for $u\bmod p$. Given a monic polynomial $F$ of degree $D\lt w$ vanishing at $x$, define

~~~math
     c_F(y)=\left(\sum_{h=0}^D F_h y_{i+h}\right)_{0\le i\lt w-D},
              \qquad F(T)=\sum_{h=0}^D F_h T^h .
~~~

All entries are integers. Write $z_F(y)$ for the orthogonal projection of $y$ onto the span of the fitting coefficient shifts of $F$. Two vectors $c_F(y)$ coincide exactly when the projections coincide.

**Theorem.** For every sufficiently large $k$, if $b>k^2 a$, there are a width $w$, a monic polynomial $F$ with unit constant coefficient vanishing at $x$, and a real $R>0$ with

~~~math
      1\le j-w\le D,\qquad D\ll a\ll j/k,\qquad
         \ln M(F)\ll a/j,\qquad R\ll a
~~~

such that

~~~math
   \boxed{\displaystyle
       \#\{c_F(y):y\in Y_w,\ c_F(y)\ne0,\,
           \|z_F(y)\|^2\le R,\ \|y\|^2\le40R\}
                 \ \ge\ \exp(0.02D+9R).}                            \tag{1}
~~~

The count is of **different vectors**, even if many frequencies give the same vector. Their real span has dimension at least $(0.02D+8R)/9$. The choice of $w,F$ below uses just the short ordinary reading.

The same conclusion holds if $b>(k^2-1)a$ and $a\le0.01k^2D$ for that choice of $D$. In particular, in the integer model it holds for a violation at $k^2-1$ whenever

~~~math
              j\le d k^3/100 .                                       \tag{2}
~~~

Thus for given $j,d$ one can take any sufficiently large $k\ge(100j/d)^{1/3}$ in this implication without computing $a$. The [signed estimate (1)](the-quadratic-collision-exponent-to-within-one-integer.md#a-signed-bound-for-all-short-lengths) now excludes violations throughout (2) for sufficiently large $k$. The conclusion at the exact square applies without a width limit.

## The last pair of equal codimensions

In both cases assume first only $b>(k^2-1)a$. Identical pairs give $b\le kj\ln2$, so $t=a/j\le k\ln2/(k^2-1)\le1/k$. The first bit gives $a\ge\ln2$, hence $j$ tends to infinity with $k$.

At each width $l\le j$ minimize

~~~math
        B_v(l)=\min_{M\subseteq\Lambda_l}
                   \{\ln\det M+v(l-\mathop{\mathrm{rank}}M)\}
~~~

over sublattices with Euclidean covolumes in their spans and determinant one at rank zero. Take $v=3$ and greatest rank at ties. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $B_3(j)\le (3/\ln\sqrt2)B_{\ln\sqrt2}(j)\ll a$, since the collision cost dominates the negative log peak. Here every integer covolume is at least one. By [nesting and consecutive widths](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), the costs are nondecreasing, and padding on either side respects the minimizers. They are primitive in their kernels. They are also saturated in the ambient integer lattices, by torsion freeness in the integer case. At a prime the saturation index divides $p$ but is at most $\exp(B_3(j))\lt p$ for large $k$.

On $[\lceil j/2\rceil,j]$ their codimensions are $O(a)=o(j)$, so the minimizers are nonzero. The spans grow by at least one dimension at each step since they contain the old span and its shift. Hence the codimensions are nonincreasing and positive. Let $w$ be the last width before $j$ where the next codimension is the same. Such a pair exists by the bound $o(j)$. If $D$ is the common codimension, the subsequent strict drops give $j-w\le D$.

The consecutive widths result gives the minimizing lattice $M$ at $w$ as all fitting multiples of a primitive polynomial $F$ of degree $D$ with nonzero end coefficients. Write $f_F(r)$ for the log volume of the first $r$ coefficient shifts. We have

~~~math
       (w-D)\ln M(F)\le f_F(w-D)=\ln\det M\le B_3(j)\ll a
~~~

by orthogonalization and Jensen on each residual. This makes both end coefficients units for large $k$, so choose $F$ monic. It vanishes at $x$ by saturation. Moreover $D\to\infty$ uniformly as $k\to\infty$ on these inputs. Otherwise bounded degree and measure leave only finitely many possible $F$. The measures tending to one force all roots of these recurring polynomials to be roots of unity by Kronecker's theorem. This is impossible in the integer model since $P\mid F$, and at a prime a root of a fixed cyclotomic polynomial has bounded order.

The increments of $f_F$ decrease weakly by shifting the previous least squares approximation. Thus

~~~math
          f_F(j-D)\le \ln\det M+
              (j-w)\frac{f_F(w-D)}{w-D}
                    \le \ln\det M+O(tD).                              \tag{3}
~~~

The fitting shifts of $F^k$ at width $kj$ are relations for the long reading. By the [binary collision upper bound (1)](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group), the Toeplitz comparison and (3),

~~~math
   \begin{aligned}
        b&\le f_{F^k}(k(j-D))+kD\ln2\le k^2(f_F(j-D)+D/2)+kD\ln2,
        \\ b/k^2&\le \ln\det M+(1/2+O(1/k))D .
   \end{aligned}                                                       \tag{4}
~~~

Under either hypothesis of the theorem $a\le b/k^2+0.01D$. For (2) use $D\ge d$ and $a\le j/k$. Write $a_w$ for the ordinary collision cost at $w$. Convolution with independent bits cannot increase the squared $\ell^2$ norm of the law. Consequently, for all sufficiently large $k$,

~~~math
                 a_w\le a\le \ln\det M+0.512D .                       \tag{5}
~~~

## The contribution of one projected vector

Write $`V=\mathop{\mathrm{span}}M`$, $E=V^\perp$, and let $\Gamma$ be the projection of $\Lambda_w$ onto $E$. This is a lattice since $V$ is rational. By optimality of $M$, all rank-$`r`$ sublattices of $\Gamma$ have covolume at least $e^{3r}$, by lifting and adjoining $M$. All rank-$`r`$ orthogonal quotients of $M$ have covolume at most $e^{3r}$ by testing their kernels. Thus both $e^{-3}\Gamma$ and $e^3 M^\vee$ are weakly stable, meaning that all sublattice covolumes are at least one. Here duals are taken in the span with integer pairings. For the second assertion a primitive dual sublattice is dual to the projection onto its span.

Under Haar probability on $Y_w$, Fourier inversion gives

~~~math
              e^{-a_w}=\int_{Y_w}\prod_{i=0}^{w-1}\cos^2(\pi y_i)\,dy .
~~~

On each slice with $z=z_F(y)\in M^\vee$ fixed, write $y=z+u$, $u\in E$. Before restricting to the cube the allowed $u$ have projection onto $`\mathop{\mathrm{span}}\Gamma`$ in a translate of $\Gamma^\vee$ and the remaining components free. The integration measure there is

~~~math
       \frac1{\det M\det\Gamma}\,
             (\text{counting on that translate})\,
             (\text{Lebesgue in the free directions}).               \tag{6}
~~~

Indeed extend a basis of $M$ to a basis of $\Lambda_w$ by primitivity. The first equations give $z$ and the others prescribe the indicated translate. Also $\det\Lambda_w=\det M\det\Gamma$. For the normalization, take a fundamental parallelepiped of the saturation of $\Lambda_w$ in its span and complete the underlying basis to an integer basis of $\mathbb Z^w$. The projected complementary basis has volume the reciprocal of the saturation covolume. In the span of $\Lambda_w$, the number of discrete dual classes modulo the saturation equals the product of the saturation covolume and $\det\Lambda_w$. Hence the counting and Lebesgue product before division has mass $\det\Lambda_w$ modulo $\mathbb Z^w$. This gives (6), also at rank zero for $\Gamma$.

For $0\lt \alpha\le1$ the Gaussian integral on this slice without the cube restriction is bounded by

~~~math
   \int e^{-\alpha\pi^2\|u\|^2}\,d\text{(slice measure)}
      \le \frac{(\alpha\pi)^{-D/2}}{\det M}
                            \sum_{\gamma\in\Gamma}e^{-\|\gamma\|^2/\alpha}.
                                                                         \tag{7}
~~~

This follows by integrating the free components and applying Poisson summation on the translated dual, bounding each phase by one. The [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) applied to $e^{-3}\Gamma$ bounds the log of the last sum by

~~~math
          -D\ln(1-\exp(-e^6/(2\pi e\alpha)))\le 10^{-8}D .
~~~

For $z$ that occur let $q(z)$ be the infimum of $`\|y\|^2`$ on that slice inside the half-open cube, and put

~~~math
            Q(z)=\|z\|^2+q(z)/40 .
~~~

Using $\cos^2(\pi y_i)\le e^{-\pi^2 y_i^2}$ and $\alpha=0.975$ gives on the slice

~~~math
   \prod_i\cos^2(\pi y_i)
     \le \exp(-9.5 Q(z))\exp(-\alpha\pi^2\|u\|^2) .
~~~

Indeed $\alpha\pi^2>9.5$ and $(1-\alpha)\pi^2>9.5/40$. In particular, by (7) the contribution of any such slice is at most

~~~math
        \frac1{\det M}
          \exp\big(-(\tfrac12\ln\pi-0.013)D-9.5Q(z)\big).             \tag{8}
~~~

## Counting different integer vectors

Discard the part of the Fourier integral with $`\|y\|^2>a/\pi^2+D`$. This costs at most $e^{-a-\pi^2D}$, by the same cosine bound and the probability normalization. The surviving slices all have $Q(z)\le(41/40)(a/\pi^2+D)$. From (5) and (8) their indices satisfy

~~~math
         \sum_z e^{-9.5Q(z)}
              \ge (1-e^{-\pi^2D})\exp((\tfrac12\ln\pi-0.013-0.512)D)
              \ge e^{0.04D}
~~~

for large $D$. The vector zero contributes at most one. Let $N(R)$ count the surviving nonzero indices with $Q(z)\lt R$. Since

~~~math
        9.5\int_0^\infty e^{-9.5R}N(R)\,dR
              =\sum_{z\ne0}e^{-9.5Q(z)}\ge e^{0.04D}-1 ,
~~~

some $R>0$ satisfies $N(R)\ge e^{0.02D+9R}$, since otherwise the integral with its prefactor would be at most $19e^{0.02D}$. We can take $R\le(41/40)(a/\pi^2+D)+1$ by constancy of the count beyond the last index. As $Q(z)\lt R$, each such index admits an actual representative with $`\|y\|^2\le40R`$ even if the infimum is not attained. Its projection has squared norm at most $R$. The identification of $z$ with $c_F(y)$ proves (1).

Finally let $h$ be the dimension of the span of the indices counted by $N(R)$. Their ambient lattice in that span is a sublattice of $M^\vee$. After multiplication by $e^3$ it is weakly stable. Thus the log of its Gaussian sum with weight $`e^{-\|z\|^2}`$ is at most

~~~math
                 -h\ln(1-\exp(-e^{-6}/(2\pi e)))\lt9h .
~~~

The $N(R)$ points alone give log sum at least $0.02D+8R$. Since $z\mapsto c_F(z)$ is linear and injective on $V$, this proves the rank assertion for the integer vectors. An upper bound excluding these families at the ordinary reading remains open.
