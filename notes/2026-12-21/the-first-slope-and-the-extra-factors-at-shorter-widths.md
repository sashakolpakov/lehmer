# The first slope and the extra factors at shorter widths

## A power saving or an additional nontorsion factor

Let $\alpha$ be a nontorsion algebraic unit. For a finite set $I$ of nonnegative integer positions, let $\Lambda_I$ be the lattice of integer polynomials supported on $I$ that vanish at $\alpha$. Use Euclidean covolumes in the span and put

~~~math
 C_a(I)=\min_{M\subseteq\Lambda_I}
   \{\ln\det M+a(|I|-\mathop{\mathrm{rank}} M)\},\qquad \det 0=1.
~~~

Write $n$ for the interval $[0,n)$ when used as an argument of a cost. At a width with nonzero kernel define the first slope

~~~math
 t=\min_{0\ne M\subseteq\Lambda_n}
            \frac{\ln\det M}{\mathop{\mathrm{rank}} M}.
~~~

Choose $M$ of greatest rank attaining $t$, equivalently the greatest-rank minimizer for $C_t(n)=nt$. Let $G$ be the primitive gcd of its rows with positive leading coefficient. For a polynomial $R$ write $d_R=\deg R$, $H_R=\ln M(R)$ for log Mahler measure, and $E_R(m)$ for the log volume of the first $m$ coefficient shifts of $R$ minus $mH_R$. Put

~~~math
       h=H_G,\qquad Y=n(t-h),\qquad v=\sqrt t .
~~~

We work at sufficiently small $t$. Then $G$ is monic with unit constant coefficient and $Y>0$. Let $C_a^G$ be the same cost restricted to integer multiples of $G$. This restriction keeps all rows of $M$. Set

~~~math
     \omega(j)= C_v^G(j)-jh,\qquad
     w=\lceil n t^{2\eta}\rceil ,
~~~

where $\eta>0$ is a sufficiently small absolute constant.

**Theorem.** At least one of the following statements holds.

**First alternative.** The cost at $v$ satisfies

~~~math
        0\le C_v(n)-nt\le C_v^G(n)-nt\ll Y t^\eta.                    \tag{1}
~~~

**Second alternative.** There is an integer $j$ in $[w/2,w)$ where the greatest-rank minimizers for $C_v^G$ at $j,j+1$ have equal codimension. At **every** such pair, the minimizer at $j$ consists of all fitting multiples of a monic polynomial $J=GK$ with unit constant coefficient. The factor $K$ satisfies

~~~math
     \boxed{\displaystyle
       cY/n\le H_K\ll Y/w,\qquad
       E_K(n)\asymp Y,\qquad
       E_J(n)\le E_G(n)-cY,\qquad
       d_J\ll Y/\ln(1/t).}                                          \tag{2}
~~~

Here $c>0$ is absolute. In particular $K$ must have a nontorsion root. The bounds allow repeated factors, including common factors of $G,K$.

There is no restriction on the decrease of the ordinary minimum at a doubling. The exception in (2) requires a decrease of the determinant excess itself by a fixed proportion when multiplying $G$ by $K$. We do not rule out this exception.

## Covolume on the active coordinates

We use the [variational inequalities and nesting of minimizing lattices](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The active set $A$ of $M$ consists of the sites used by at least one row. It contains both endpoints by maximality of rank and the unit shifts. Every rank-$`r`$ orthogonal quotient of $M$ by a primitive sublattice has log covolume at most $tr$. In particular the projection of each active coordinate vector onto the span has length at least $e^{-t}$. Indeed the quotient by the kernel of that coordinate has length equal to the positive generator of the coordinate image divided by this projection length.

For the shift $T$ by one site, form

~~~math
     N_i=\sum_{b=0}^i T^b M,\qquad U_i=A+[0,i],\qquad
     m_i=|U_i|,\qquad k_i=m_i-\mathop{\mathrm{rank}}N_i .
~~~

All sums and intervals of sites use integers. The same projection bound holds at every site of $U_i$ by inclusion. Projecting each added lattice off the preceding span factors through an orthogonal quotient and a contraction. Enlarging within a fixed span can only decrease the covolume. Thus

~~~math
      k_i\le 2t m_i,\qquad
      \ln\det N_i\le t(m_i-k_i).                                     \tag{3}
~~~

These estimates also hold after saturating $N_i$ in the ambient integer lattice. Every row still has $G$ as a divisor by rationality and Gauss's lemma.

In a lattice of integer multiples of $G$, each new independent row in order of increasing leading position costs at least $h$ in log covolume. Its orthogonal residual keeps a nonzero integer leading coefficient and is divisible by $G$ over the reals. Apply Jensen and Parseval, using that the leading coefficient before projection is a multiple of the leading coefficient of $G$. This gives $t\ge h>0$ since $G(\alpha)=0$. In particular $G$ has unit end coefficients since $h<\ln2$. Also $n t\ge 1/2$ by (3) at $i=0$, since the kernel on the active coordinates has positive codimension.

We need to charge the full codimension in (3) to $t-h$. We give the details because an error proportional only to $nt$ would be too large at very small decreases.

### A basis argument on runs

Let $U$ be a union of disjoint runs of consecutive positions. Let $N$ be a saturated lattice of multiples of $G$ on $U$, of rank $m-k$ where $m=|U|$, with log covolume at most $t(m-k)$. Represent $\mathbb Z^U/N$ in integral coordinates by columns $a_i\in\mathbb Z^k$. Suppose an invertible linear map $B$ takes each $a_i$ to $a_{i+1}$ within runs. Let $b=\lceil t^{-1/2}\rceil$ and suppose every run has length at least $bk$. We claim

~~~math
                       k\ln(1/t)\ll (t-h)m.                          \tag{4}
~~~

Read runs from left to right. The span of any completed run is invariant under $B$, by invertibility and Cayley–Hamilton since its length is at least $k$. In the quotient by the span of all earlier runs let $q$ be the dimension contributed by the present run. Every consecutive $q$ columns there form a basis of their span, since the first dependent step in a single orbit stops its growth and $B$ is invertible on the quotient.

For any prefix of the positions being read, take the covolume of the kernel on that prefix. The first $bq$ positions of this run increase its logarithm by at least $(q/2)\ln b$. Here is a verification allowing changes of lattice index. In a basis of the image lattice of the prefix, the kernel covolume squared is the sum over bases of columns of the squared indices of those bases in that image lattice. This follows by orthogonal projection along the kernel and Cauchy–Binet. For the enlarged prefix retain every old column basis together with any basis among the new columns projected modulo the old span. Each index is at least the product of the old index and the projected index. Indeed the intersection of the enlarged image lattice with the old span contains the old image lattice. The projected image is a lattice by rationality. In its coordinates each of the $b$ successive blocks of $q$ columns has Gram matrix of the rows with determinant at least one. By the Minkowski determinant inequality their sum has determinant at least $b^q$. Cauchy–Binet now gives the asserted gain. For $q=0$ this initial step is empty.

Each remaining site increases kernel rank by one and costs at least $h$ by the leading-position argument. The values of $q$ sum to $k$, so

~~~math
      t(m-k)\ge\ln\det N\ge (m-bk)h+(k/2)\ln b .
~~~

Since $bh\le bt=O(\sqrt t)$, this proves (4).

### A short range of shifts suffices

Take $L=\lceil nt^\eta\rceil$, with $0<\eta<1/8$. There is some $i\in[L,2L]$ with $k_i=k_{i+1}$. In fact the increments of $m_i$ are nonincreasing and at most $2n/L$ in this range, by counting the runs of $U_i$. The rank increments of $N_i$ are nonincreasing too, since the shift maps each successive quotient of spans onto the next. On an interval of constant $m_{i+1}-m_i$, the differences $k_{i+1}-k_i$ are therefore nondecreasing integers. If they never vanish, the interval has length $O(tn+1)$ by (3), counting the decreasing and increasing portions separately. All the intervals together would have length $O((n/L)(tn+1))=o(L)$, a contradiction.

At this $i$ the orthogonal complement of $N_{i+1}$ in the space on $U_{i+1}$ restricts isomorphically to the complement of $N_i$ on either copy of $U_i$, the original and the shift by one. Indeed the dimensions agree. A vector in the kernel of restriction would be supported on at most $2n/L$ sites. The sum of squared lengths of the projections of those coordinate vectors onto the complement is at most $4tn/L<1$ by the active projection estimate. This excludes a unit vector in the kernel. Composing the two restriction isomorphisms gives an invertible map on the complement on $U_i$. Its dual sends the evaluation column at each position to that of the next position within a run. These columns identify with those of the quotient by the saturation of $N_i$.

Now $`bk_i=O(\sqrt t\, n)<L`$ and each run has length at least $L$. Apply (4) and test the saturation at $v$ to obtain

~~~math
      \frac{C_v^G(U_i)}{m_i}\le
       t+(v-t)\frac{k_i}{m_i}
        \le t+O\left(\frac{\sqrt t}{\ln(1/t)}(t-h)\right).            \tag{5}
~~~

## Comparing an active set with the whole interval

The interval increments of $\omega$ are nonnegative and nonincreasing. Indeed $C_v^G$ is submodular by taking sums and intersections of padded minimizing lattices. Orthogonal projection gives the determinant inequality and the ranks add. Translation preserves the cost since $G(0)\ne0$. Appending an extreme site to any set costs at least $h$, by intersecting the new minimizer with the kernel of that coordinate and using the leading-position estimate, or the reversed estimate at the other end. An inactive site costs $v\ge h$. These facts prove the assertions about increments. We have

~~~math
                   Y\le\omega(n)\le\omega(2n)\le 3Y.                 \tag{6}
~~~

To verify this, $C_v^G(n)\ge C_t(n)$ gives the first inequality. The lattice $N_n$ in (3) spans all the multiples of $G$ in width $2n$. To see this, put $a=n-1-d_G$. After dividing the rows of $M$ by $G$, a rational linear combination of degree $a$ exists by endpoint activity. Since the gcd is one, another combination can avoid all its roots by avoiding finitely many proper subspaces. The shifts of these two coprime polynomials by $0,\ldots,n$ span all polynomials of degree at most $a+n$. Indeed their relations with multipliers of degree at most $n$ have dimension $n-a+1$ by coprimality. Consequently the saturation of $N_n$ consists of the fitting multiples of $G$. Its codimension $d_G$ is at most $4tn$ by (3). The basis argument (4) applies on this single run since multiplication by $T$ acts invertibly modulo $G$. This gives

~~~math
        d_G\ln(1/t)\ll Y,\qquad
        E_G(2n-d_G)\le (2n-d_G)(t-h).
~~~

In particular $Y>0$. By nesting, the greatest-rank minimizer for $C_v^G(2n)$ contains all the shifts used in $N_n$. It is saturated, so

~~~math
            \omega(2n)=E_G(2n-d_G)+(v-h)d_G.
~~~

This proves (6).

### Averaging with the first run after a gap

Suppose first that $\omega(w)\ge (9/10)\omega(2n)$. Use $U=U_i$ and $W=n+i$ from (5). Put $a_j=\omega(j)-\omega(j-1)$, $j\ge1$. We prove

~~~math
      \frac{C_v^G(U)}{|U|}\ge
          h+\frac{\omega(W)}W-\frac wL\frac{\omega(W)}W .            \tag{7}
~~~

This comparison works even when $|U|/W$ is small. It refines the [averaging on translated intervals](averaging-the-active-positions-over-translated-intervals.md#averaging-in-a-set-made-of-long-intervals).

For each $0\le r<W$, first adjoin sites of $U$ at or to the right of $r$ in increasing order, then the earlier sites in decreasing order. The excess costs over $h$ at the sites $p$ are at least

~~~math
        a_{p-r+1}\quad(p\ge r),\qquad a_{W-p}\quad(p\lt r)
~~~

by submodularity, comparing with all positions between $r$ and $p$ in the first case, and all positions to the right of $p$ in the second. Over the full interval these charges sum to $\omega(W)$.

If $r$ is missing and the next occupied site is at distance $z\ge w$, the first $L$ occupied sites are consecutive, since $U$ contains the last site and every run has length at least $L$. Their actual excess is $\omega(L)$. We may add to the preceding bound a bonus of

~~~math
    \omega(L)+\omega(z)-\omega(L+z)
        \ge \omega(L)+\omega(w)-\omega(L+w)
        \ge (4/5)\omega(2n).
~~~

The first inequality uses decreasing increments.

Summed over all $r$, the charge at a missing site $p$ is

~~~math
     \omega(p+1)+(W-p-1)a_{W-p}
        \le \omega(W)+2(\omega(2n)-\omega(w)).
~~~

Indeed $W-p\ge L\ge 2w$ for small $t$, because the last run has length at least $L$. For $j\ge 2w$ through $W$ one has $j a_j\le 2(\omega(j)-\omega(w))$. Thus the bonus at $r=p$ pays the part above $\omega(W)$ unless the next run is closer than $w$. There are at most $w|U|/L$ such exceptions, and each excess charge is at most $\omega(W)$, since $j a_j\le\omega(j)$. Subtract all missing charges from $W\omega(W)$ and add the bonuses. Division by $W|U|$ proves (7).

Combining (5) and (7), using $w/L=O(t^\eta)$, $W/n=1+O(t^\eta)$ and $\omega(n)\le\omega(W)$, gives (1).

## What a smaller short-interval cost forces

Suppose now that $\omega(w)<(9/10)\omega(2n)$. For all widths $j\in[w/2,w]$ the codimension $k$ of the greatest-rank minimizer for $C_v^G(j)$ satisfies

~~~math
       (v-h)k\le\omega(j)\le 3Y,\qquad k\ll n\sqrt t=o(w).
~~~

This uses Jensen on the rows. The minimizers are nonzero, their codimensions are nonincreasing by nesting both shifts, and some consecutive pair has equal codimension. At every such pair the [consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) and saturation give the fitting multiples of a primitive $J=GK$ of degree $k$ at the first width $j$. The log measure $H_J$ is at most $h+3Y/(j-k)=O(t^{1-2\eta})$, by orthogonalizing those shifts. Thus $J$ and $K$ are monic with unit constant terms after signs are chosen. In particular

~~~math
      \omega(j)=(v-h)k+(j-k)H_K+E_J(j-k).
~~~

This gives $H_K\ll Y/w$. We also have $k\ln(1/t)\ll Y$. Indeed the first $bk$ sites with $b=\lceil t^{-1/4}\rceil$ fit in $j$ since $k\ll n\sqrt t$. The $b$ disjoint bases modulo $J$ give log covolume at least $(k/2)\ln b$ there by the same basis argument as in (4). The remaining shifts cost at least $H_J$ each. Thus $E_J(j-k)\ge(k/2)\ln b-bk H_J\gg k\ln(1/t)$.

Use the [comparison of determinant excesses at two widths (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). For $R$ monic and $m\ge m_0\gg d_R$ with sufficiently large width to degree ratio it gives

~~~math
   0\le E_R(m)-E_R(m_0)
       \ll d_R+\frac{1+\ln(m/m_0)}{\ln(m_0/d_R)}
                                      (E_R(m_0)+d_R).
~~~

Use $m=2n$ with $m_0=j-k$ for $J$ and $m_0=n$ for $G$. For $J$ the logarithm in the denominator is at least $(1/2-2\eta)\ln(1/t)-O(1)$ by $k\ll n\sqrt t$. All implied constants can be taken absolute for $0<\eta<1/8$. Therefore

~~~math
 \begin{aligned}
       E_J(2n)&\le (9/10)\omega(2n)+O((\eta+1/\ln(1/t))Y),
       \\ E_G(n)&=\omega(2n)+O(Y/\ln(1/t)).
 \end{aligned}
~~~

Choose $\eta$ sufficiently small, then $t$ sufficiently small. In view of (6) we obtain $E_J(2n)\le\omega(2n)-cY$ and $E_J(n)\le E_G(n)-cY$ with an absolute $c>0$. Using the fitting multiples of $J$ as a trial at $2n$ now gives

~~~math
         \omega(2n)\le (v-h)k+(2n-k)H_K+E_J(2n).
~~~

As $vk=o(Y)$, this proves the lower bound for $H_K$.

### The excess of the additional factor

We include the quantitative reason that $K$ itself must have a large angular contribution. Use the [circle variational principle and pairing bound (2)–(3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) at width $n$. With normalized circle measure let $f_R(x)=\ln|R(e^{2\pi i x})|-H_R$, and write

~~~math
       L_R=\max_{0\le\nu\le n+d_R,\ \int\nu=d_R}
        \left(-\int\nu f_R-\tfrac12\sum_{\ell\ge1}
                            |\widehat\nu(\ell)|^2/\ell\right).
~~~

The cited estimates give a maximizer $\nu_R$, $E_R(n)\le L_R\le E_R(n)+d_R/2$, and $|\int\nu_R f_B|\le 2\sqrt{L_R L_B}+3L_B$. Since $f_K=f_J-f_G$, testing with $\nu_K$ gives $L_K\ll\sqrt{L_KY}+Y$ and hence $L_K\ll Y$. For the reverse bound, $\nu_G+d_K$ is admissible for $J$ with unchanged nonconstant Fourier coefficients. The $f_R$ have mean zero. Thus

~~~math
       c'Y\le L_G-L_J\le\int\nu_G f_K
                  \le 2\sqrt{L_G L_K}+3L_K .
~~~

Here the first inequality uses $k=o(Y)$. We get $E_K(n)\asymp Y$, completing (2).

## The quantity charged at dyadic minima

At width $n=2^j$ choose $\alpha$ attaining $s_j=n^{-1}\min_\beta\ln Y_n(\beta)$ over nontorsion algebraic units, where $Y_n(\beta)$ counts distinct ordinary binary sums on its first $n$ powers. Take $u=\ln\sqrt2$. Let $F$ denote the gcd of the greatest-rank minimizing rows at $u$ and put $X=n(s_j-H_F)$. For sufficiently small $s_j$, the [two-block estimates (1) and (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give

~~~math
    C_u(n)\ll ns_j,\qquad C_u(n)-nH_F\ll X,\qquad
                               X\ll n(s_j-s_{j+1}).
~~~

In particular $t\le C_u(n)/n$ since the first slope is at most $u$ once $C_u(n)<nu$. By nesting $F\mid G$, so $Y\le C_u(n)-nH_F\ll X$. On every index satisfying (1) the normalized discrepancy is therefore bounded by

~~~math
          \frac{C_v(n)-nt}{ns_j}\ll s_j^{\eta-1}(s_j-s_{j+1}).
~~~

These terms have finite sum, by integration of $x^{\eta-1}$ over the disjoint intervals $[s_{j+1},s_j]$. This leaves the contribution of the indices requiring (2) open. The comparison here concerns the lattice cost at the two thresholds. A separate estimate is needed to compare the higher threshold with the ordinary support.
