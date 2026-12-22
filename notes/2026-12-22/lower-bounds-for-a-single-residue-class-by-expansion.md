# Lower bounds for a single residue class by expansion

Let $p$ be an $n$-bit prime, let $x$ have order at least $n$ in $`\mathbb F_p^\times`$ and let $Y$ be the set of binary sums on the first $n$ powers of $x$, starting with $1$. Fix an integer $q\ge2$. Write $`Y_0`$ for the sums using just the positions divisible by $q$, and put

~~~math
     S=\ln|Y|,\qquad s=S/n,\qquad T=\ln(|Y|/|Y_0|).
~~~

We work as $s\to0$. There is a nontorsion algebraic unit $\beta$ reducing to $x$, chosen independently of $q$. Write $d=\deg\beta$ and $H=\ln M(\beta)$. We have $H\le s$, $d\to\infty$ and $T\ge(1-o(1))d\ln q$. If $\beta^q$ has smaller degree then $T\ge(1/2-o(1))S$.

Suppose now $\beta^q$ has degree $d$. Put $`P=\mathop{\mathrm{minpoly}}(\beta^q)`$ and

~~~math
 I=\ln[\mathbb Z[\beta]:\mathbb Z[\beta^q]],\qquad
 D=d\ln(2d)+2(d-1)qH+d-\ln|\mathop{\mathrm{disc}}P|.
~~~

We prove

~~~math
 \boxed{\displaystyle
       T\gg_q d+\min\{nH,\ I,\ I^2/D\}.}                            \tag{1}
~~~

In particular, at a minimizing pair in the [original dyadic word](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#pointwise-bound-in-the-original-prime) with $n=2^j$ and $`s<3h_n/2`$, every fixed prime $q$ preserves degree and

~~~math
       L_j(q)\gg_q \frac dS+
           \min\left\{1,\frac IS,\frac{I^2}{DS}\right\}.             \tag{2}
~~~

Here $`h_n`$ is the least positive log Mahler measure of algebraic units through degree $n$. In (2) the unit is the same up to conjugacy as in the cited pointwise bound. Indeed its initial gcd has log measure at most $s$ and can contain only one nontorsion irreducible factor, with multiplicity one. The cited argument excludes substitution and proves degree preservation. Also $`nH\ge n h_n>2S/3`$.

This uses the full index, including large cyclic factors. The [earlier invariant-factor bound (1)](../2026-12-21/the-index-of-a-powered-order-in-ordinary-binary-sums.md) truncates each factor according to the rate of the shorter word. In (1) the loss in passing from $I$ to $I^2/D$ concerns the angular distribution of the powered roots. Since $`D\ll_q d\ln(2d)`$, an index with $I\gg d\ln d$ costs $`\gg_q\min(nH,d\ln d)`$ even if concentrated in a single factor.

## A restriction on the orders at the primes dividing the index

There is also a bound linear in the log index outside an explicit set of primes. Suppose $`T<c_q n h_n`$ for a sufficiently small positive constant $`c_q`$. Call a rational prime $\ell$ exceptional here if $P$ has a root in $`\overline{\mathbb F}_\ell`$ of multiplicative order $a$ with

~~~math
             \varphi(a)\le C_q T/\ln(n/T).
~~~

Then

~~~math
 \boxed{\displaystyle
   \sum_{\ell\ \mathrm{not\ exceptional}}
   v_\ell([\mathbb Z[\beta]:\mathbb Z[\beta^q]])\ln\ell\ll_q T.}     \tag{3}
~~~

The bound remains true if the exception is narrowed to orders dividing those of the roots of a particular list of cyclotomic polynomials of **total** degree $`O_q(T/\ln(n/T))`$. No prime-counting exception on the original $p$ is needed.

## Choosing the lift at the original bit length

Start with the [full-width lift (1)–(2)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement), with its parameter $\lfloor(\ln2)/(2s)\rfloor$. Denote the initial minimizing lattice at threshold $\lambda=\ln\sqrt2$ by $M$ and its primitive gcd by $G$. This gives $\ln M(G)\le s$. No cyclotomic divisor of $G$ vanishes at $x$. Otherwise its order is at least $n$, and the [cycle estimate (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) gives $`\ln\det M\ge (\ln2)\mathop{\mathrm{rank}}(M)/3`$. But $`\mathop{\mathrm{rank}}(M)=n-o(n)`$ and $\ln\det M\le48S=o(n)$ by the [binary support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md).

Use the [stride lift and cube estimates (3)–(8)](../2026-12-21/a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#a-lift-allowing-very-few-different-readings-per-residue) at width $N=n$. We detail the changes to its hypotheses. Through $3n$ the costs at $\lambda$ are at most $144 S=o(n)$, and at the chosen higher threshold they are $O(S)=o(n)$. Thus every comparison there with $\ln p$ still holds for an $n$-bit prime. At the consecutive equal codimensions in $[2n,3n]$ the resulting monic polynomial $`G_*`$ of degree $b\ll S/\ln(1/s)$ divides $G$, since the minimizing lattice at this larger width and higher threshold contains the zero padding of $M$. The order assumption exceeding $\sqrt p$ in that note was used to exclude cyclotomic factors vanishing at $x$, which we have done for every divisor of $G$. Take any irreducible factor of $`G_*`$ vanishing at $x$ and a root $\beta$ of this factor. It satisfies $H\le s$, hence $d\to\infty$ by finiteness at bounded degree and measure.

For every mask $J$ of positions in the first $n$ sites we consequently have, writing $`S_J`$ for the log count,

~~~math
      S_J(x)\le S_J(\beta)\le S_J(x)+O(b/\ln(1/s)).
~~~

Indeed equality modulo $`G_*`$ implies equality at $\beta$ and this implies equality at $x$. The cube estimate gives $T\ge (1-o(1))b\ln q$, since $q$ is fixed, $b\to\infty$ and $b=o(n)$. In particular the error above is $o(T)$. Write $`T_\beta`$ for the same difference of log counts at $\beta$, so $`T_\beta=(1+o(1))T`$. If $\beta^q$ has smaller degree, the first two rows of powers in classes $0,1$ have independent readings over $\mathbb Q(\beta^q)$, and their log sizes differ by at most $\ln2$. This proves the degree-drop assertion.

## Counting successive quotient readings

Assume degree preservation and write $y=\beta^q$, $m=\lfloor n/q\rfloor$. For $`0\le i<q`$ define

~~~math
  A_i=\sum_{j=0}^i\beta^j\mathbb Z[y],\qquad
  C_i=A_i/A_{i-1}\quad(1\le i\lt q).
~~~

Each $`C_i`$ is finite and cyclic as a $\mathbb Z[y]$-module, generated by the class $`v_i`$ of $\beta^i$. Multiplication by $y$ is an automorphism, as $y^{-1}\in\mathbb Z[y]$. We have $`\sum_{i=1}^{q-1}\ln|C_i|=I`$ since $`A_{q-1}=\mathbb Z[\beta]`$. Let $`U_i`$ be the log number of binary sums in $`C_i`$ on

~~~math
                  v_i,yv_i,\ldots,y^{m-1}v_i .
~~~

When row $i$ is added, one choice for every distinct quotient reading gives disjoint translates of all the preceding rows' sums. Keep the full row zero and just the first $m$ entries of every other row. Hence

~~~math
                      \sum_{i=1}^{q-1} U_i\le T_\beta .              \tag{4}
~~~

Fix one row, abbreviating $`C=C_i`$, $`v=v_i`$ and $`U=U_i`$. We have $U=o(m)$ uniformly. If $U=0$ then $C=0$. Otherwise we will find a monic integral polynomial $R$ of degree $r$ with unit constant term and a width $w\in[m/2,m]$ such that, with $k=w-r$,

~~~math
   \lambda r + kH_R+E_R(k)+\ln|R(y)C|\le48U,\qquad
   r\ll U/\ln(m/U).                                                   \tag{5}
~~~

Here $`H_R=\ln M(R)`$ and $`kH_R+E_R(k)`$ is the log Euclidean volume of the coefficient vectors of the first $k$ shifts of $R$. The excess $`E_R(k)`$ is nonnegative by orthogonalization and Jensen.

Indeed at each width $a\le m$ take the greatest-rank minimizer in the integer relation lattice of $v,yv,\ldots,y^{a-1}v$ of the cost $`\ln\det B+\lambda(a-\mathop{\mathrm{rank}}B)`$. By the binary support comparison the cost is at most $48U$. The [equal codimension argument](../2026-12-21/the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension) applies to the rational spans. More explicitly, padding at either end maps a minimizer into the next since padding maps kernels into kernels. This follows by comparing volumes of orthogonal quotients of the source minimizer with sublattice volumes after projection off the target minimizer. Dividing by the shift when the first coordinate is unused is allowed by invertibility of $y$. The codimensions are $O(U)=o(m)$, and nonincreasing on the second half because shifting adds a rank. Choose two successive widths there of equal codimension $r$, with upper width $w$.

At the lower width the minimizing span $V$ uses both endpoints, by uniqueness and shifting toward any unused endpoint. The space $V+XV$ has dimension $\dim V+1$. Thus every vector of $V$ below the top degree shifts into $V$, by inspecting the last coordinate of the extended word. A primitive integral polynomial $R$ of least degree in $V$ therefore spans $V$ by its fitting shifts, and one more shift spans the upper minimizing space together with these. Its degree is $r$. By Gauss's lemma the upper minimizer's saturation in the full integer lattice consists of all fitting multiples of $R$. The log volume of this saturation is at most $48U$, so $`H_R\le48U/k=o(1)`$, forcing both extremes to be units. Choose the monic sign.

The minimizer is primitive in the **relation lattice** by minimality. The index of the minimizer in its saturation is therefore the size of the image of the fitting multiples in $C$. This is exactly $`|R(y)C|`$, since $k\ge d$ eventually and the first $d$ iterates of $v$ generate $C$ by the recurrence $P$. This gives the first inequality in (5). For $r>0$ the saturation volume is at least $\lfloor w/r\rfloor^{r/2}$ by the [remainder matrix calculation](../2026-12-21/a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#a-lift-allowing-very-few-different-readings-per-residue), using consecutive unimodular blocks of $r$ columns. Since $r=O(U)$ and $U=o(m)$, this gives the second estimate in (5).

If $P\mid R$, then $`H_R\ge qH`$ and (4)–(5) imply $`T\gg_q nH`$. Otherwise

~~~math
             |C|\mid |R(y)C|\cdot|\mathop{\mathrm{Res}}(P,R)| .          \tag{6}
~~~

In fact $C/R(y)C$ is a quotient of $\mathbb Z[X]/(P,R)$ by sending one to $v$, and the latter group has size $`|\mathop{\mathrm{Res}}(P,R)|`$ by the multiplication determinant.

Already (3) follows. For $`T<c_q n h_n`$, (4)–(5) give $`H_R<h_n`$ and $`r<n`$ in every row. All irreducible factors of each $R$ are cyclotomic, by Kronecker's theorem and the definition of $`h_n`$. Their total degree is $`O_q(T/\ln(n/T))`$. If a prime divides the resultant in (6), the common residue root has order dividing the order of one of those cyclotomic factors. Its totient is at most that factor's degree. All remaining primes thus contribute at most $`\sum_i48U_i`$ to the log index.

## Bounding the resultant by the two angular energies

Suppose $P$ and $R$ are coprime. We prove

~~~math
         \ln|\mathop{\mathrm{Res}}(P,R)|\ll U+\sqrt{D U}.                \tag{7}
~~~

For a root $z$ put $`z^*=z`$ if $`|z|\le1`$ and $`z^*=1/\bar z`$ otherwise. For two roots $z,t$ the elementary inequality

~~~math
       |z-t|\le \max(1,|z|)\max(1,|t|)\,|1-z^*\overline{t^*}|
~~~

follows by squaring when both roots are in the disk, by inversion when both are outside, and by equality in the mixed case. Also for $`|a|\le1`$, $`|1-a|\le e^{u/2}|1-e^{-u}a|`$ for $u\ge0$, again by squaring.

Let $\mu$ on the circle of length one be the sum of the Poisson probability densities with parameters $`e^{-1/(2d)}z^*`$ over the roots of $P$. Its energy satisfies

~~~math
  \mathcal E(\mu)=\sum_{j>0}\frac{|\widehat\mu(j)|^2}{j}
     =-\sum_{z,z'}\ln|1-e^{-1/d}z^*\overline{(z')^*}|\le D.          \tag{8}
~~~

The diagonal costs at most $d\ln(2d)$. On the ordered distinct pairs the two elementary inequalities give a bound of $`-\ln|\mathop{\mathrm{disc}}P|+2(d-1)qH+(d-1)/2`$. This also proves $D>0$.

Contract the folded roots $`t^*`$ of $R$ by a factor $e^{-\epsilon}$ with $\epsilon>0$ and denote the sum of their Poisson densities by $\eta$. With $`V(\theta)=-\ln|1-e^{2\pi i\theta}|`$, the same two inequalities give

~~~math
  \ln|\mathop{\mathrm{Res}}(P,R)|
   \le r qH+d H_R+\frac{dr}2\left(\frac1{2d}+\epsilon\right)
                        -\int (V*\eta)\,\mu .                        \tag{9}
~~~

Here the integral uses normalized circle measure. The Poisson convolution identity follows directly from the Fourier expansion of $V$.

Apply the [circle estimates (3)–(5)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#a-circle-potential) to this smoothed $R$ at shift count $k$. They supply a density $\rho$ and a nonnegative function $h$ with

~~~math
 -V*\eta\le \int h+V*\rho,\qquad
       k\int h+\tfrac12\mathcal E(\rho)\le E_{R,\epsilon}(k)+r/2 ,
~~~

where the smoothed excess tends to $`E_R(k)`$ as $\epsilon\downarrow0$. Consequently the last term in (9) is at most

~~~math
    \frac d k\big(E_{R,\epsilon}(k)+r/2\big)
       +\sqrt{D\big(2E_{R,\epsilon}(k)+r\big)}
~~~

by Fourier Cauchy–Schwarz and (8). Let $\epsilon\downarrow0$ and use $k\ge d$, $qH=o(1)$ and (5). This proves (7), also immediate for $R=1$.

Unless some row already gave $`T\gg_q nH`$, summing (6)–(7) with (4) gives

~~~math
                  I\ll T+\sqrt{(q-1)DT}.
~~~

Inverting this inequality proves (1). One may also use $\mathcal E(\mu)$ itself in the square-root term. Whether the index must be large compared with $S$ remains open, as does divergence of the series in the original word.

## When the entire initial polynomial preserves degree

There is another way to recover a linear bound, independent of $D$. Use the initial gcd $G$ at $\lambda=\ln\sqrt2$, let $\alpha=X\bmod G$, and form the additive group

~~~math
 B=\mathbb Z[\alpha]/\mathbb Z[\alpha^q],\qquad
 C=\mathbb Z[\beta]/\mathbb Z[\beta^q].
~~~

Write $`B_{\rm tor}`$ for the torsion subgroup. Under degree preservation for $\beta$ we have

~~~math
      \ln |\mathop{\mathrm{im}}(B_{\rm tor}\longrightarrow C)|
                     \le 96T_\beta.                                    \tag{10}
~~~

In particular if no two distinct roots of $G$ have equal $q$-th powers, then $I\le(96+o(1))T$. Indeed $\alpha^q$ then generates $\mathbb Q[X]/(G)$ over $\mathbb Q$. The least polynomial annihilating it must vanish at each powered root with at least its original multiplicity because the power map has nonzero derivative at the original root. Thus the polynomial has degree at least $\deg G$, so $B$ is finite and maps onto $C$.

To prove (10), view the columns $\beta^j$ as elements of $C$. The log count on the first $n$ columns in this group is at most $`T_\beta`$ by disjoint translation of the full row zero, since the positions on row zero have zero image. Put $W=2q\lfloor n/q\rfloor$. The log count at width $W$ is at most $`2T_\beta`$, by splitting in half and using the automorphism given by multiplication by $\beta^{W/2}$. Hence the greatest-rank minimizing lattice $N$ in the kernel of the map $\pi:\mathbb Z^W\to C$ at threshold $\lambda$ has $`\ln\det N\le96T_\beta`$.

Every fitting shift of the initial lattice $M$ at width $n$ belongs to $N$. Indeed the lattice vanishes modulo $G$, so each shifted copy is in this kernel, and every rank-$`a`$ orthogonal quotient of the copy by a primitive sublattice has volume at most $e^{a\lambda}$ by minimality at the original prime. Projection off $N$ would give a contradiction if nonzero, since every positive-rank sublattice of the projected kernel has volume strictly above this bound in its rank, by maximal rank at ties. Primitivity in the kernel gives membership. Likewise $N$ contains every coordinate vector in row zero, since it lies in the kernel and has length one.

The shifted copies span over $\mathbb Q$ all fitting multiples of $G$ at width $W$. To see this divide the original rows by $G$ and put $g=\deg G$, $l=n-1-g$. These polynomials have gcd one and include some $f$ of degree $l$, since otherwise the original minimizer could shift to the right. Modulo $f$ they therefore span the whole quotient after allowing shifts by $0,\ldots,l-1$. All those shifts fit, since $g\ge d\to\infty$ and $W\ge2n-2q$. Subtracting such a combination leaves a fitting multiple of $f$, and the shifts of $f$ supply it. For $l=0$ the last step alone suffices.

Since the first $g$ powers of $\alpha^q$ span $\mathbb Z[\alpha^q]$ additively and fit in row zero, it follows that $`\mathop{\mathrm{span}}_{\mathbb Q}N`$ contains the kernel of $\mathbb Z^W\to B$. Thus its integral saturation $N^{\rm sat}$ contains the entire preimage of $`B_{\rm tor}`$. The map to $B$ is onto, so

~~~math
    |\mathop{\mathrm{im}}(B_{\rm tor}\to C)|
        \le |\pi(N^{\rm sat})|\le [N^{\rm sat}:N]\le\det N ,
~~~

as asserted. At the minimizing pairs in (2), any failure of injectivity of the power map on the distinct roots of $G$ must come from cyclotomic factors, since the nontorsion factor preserves degree and cannot power to a root of unity.
