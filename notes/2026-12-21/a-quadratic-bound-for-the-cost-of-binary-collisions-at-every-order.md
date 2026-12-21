# A quadratic bound for the cost of binary collisions at every order

## The ordinary cost and the cost of higher derivatives

Use independent fair binary polynomials $f,g$ of length $N$, starting at degree zero. At an odd prime $p$ with $N\le\lceil\log_2 p\rceil$ and a multiplier $x$ of order at least $N$, put

~~~math
      C_k(N)=\Pr\{(T-x)^k\mid f-g\bmod p\},\qquad
                       b_k(N)=-\ln C_k(N).
~~~

Alternatively let $R\in\mathbb Z[T]$ be **any monic nonconstant polynomial with constant term $\pm1$ and at least one nontorsion root**. Use

~~~math
      C_k(N)=\Pr\{R^k\mid f-g\text{ in }\mathbb Z[T]\},\qquad
                       b_k(N)=-\ln C_k(N).
~~~

Here $x$ denotes the class of $T$ in $\mathbb Z[T]/(R)$, so vanishing at $x$ means divisibility by all of $R$, including multiplicities. A nontorsion algebraic unit with minimal polynomial $P$ gives the special case $R=P$. The two models include all the [finite tables for the minimum collision ratio](the-radius-of-the-series-of-minimum-collision-ratios.md#computing-the-minimum-with-finitely-many-polynomials).

**Theorem.** Suppose $t=b_1(N)/N$ is sufficiently small. Put $L=\ln(1/t)$ and $\eta=(1+\ln\ln L)/L$. There is a common monic unit polynomial $F$ of degree $D<N$ vanishing at $x$ in the indicated model. Set

~~~math
       H=\ln M(F),\qquad X=f_F(N-D)-(N-D)H ,
~~~

where $f_F(v)$ denotes the log volume of the first $v$ coefficient shifts of $F$. For absolute constants including $c>0$,

~~~math
   \begin{aligned}
      &0\lt H\ll t,\qquad D L\ll X,
      \\ & b_1(N)=NH+X+O\big(\eta X+NH e^{-c/H}\big),
      \\ & \boxed{\displaystyle b_k(N)\le kNH+k^2\big(X+O(D)\big)
                                         \qquad(k\ge1).}
   \end{aligned}                                                     \tag{1}
~~~

The error in recovering the ordinary excess is relative to $X$, apart from the exponential term. The same recovery holds for the negative log peak and Shannon entropy of the ordinary binary reading. In particular, uniformly even for growing $k$,

~~~math
 \boxed{\displaystyle
     b_k(N)\le k^2 b_1(N)-k(k-1)NH+
                    O\big(k^2(\eta X+NH e^{-c/H})\big)
                 \le (1+O(\eta)) k^2 b_1(N).}                        \tag{2}
~~~

The constants and smallness threshold are absolute, independent of $R$, its degree and its multiplicities. In the polynomial model $R\mid F$ and $H\ge\ln M(R)$. In either model $H\ge h_N$, the smallest positive log Mahler measure of an algebraic unit of degree at most $N$. In the prime model one can replace $k$ on the right of the last line of (1) by $\lceil k/\mu\rceil$ if $x$ has multiplicity $\mu$ in the reduction of $F$. In the polynomial model one may use any positive integer $a$ with $R^k\mid F^a$ in place of $k$ on that right side.

In particular fix any such polynomial $P$, write $b_i^{(P)}$ for the costs of its powers and take $R=P^\ell$ with arbitrary $\ell\ge1$. The entire theorem applies with $b_1=b_\ell^{(P)}$, $b_k=b_{k\ell}^{(P)}$ whenever $b_\ell^{(P)}(N)/N$ is sufficiently small. Then $H\ge\ell\ln M(P)$ and, if $P^\mu\mid F$, we may use $a=\lceil k\ell/\mu\rceil$ in the upper bound of (1). For any $i>\ell$ and $q=\lceil i/\ell\rceil$, (2) and monotonicity of the costs in the order give

~~~math
    b_i^{(P)}(N)\le q^2 b_\ell^{(P)}(N)-q(q-1)N\ell\ln M(P)
              +O\big(q^2(\eta X+N\ell\ln M(P)e^{-c/(\ell\ln M(P))})\big).
~~~

Here $X$ is still computed from $F$ for $R=P^\ell$. Indeed the terms $-q(q-1)NH+Cq^2NH e^{-c/H}$ decrease in $H$ for all sufficiently small $H$ uniformly in $q\ge2$.

The [earlier peak comparison (1)](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md) retained a fixed positive fraction of the ordinary excess. The main change below is to average over the initial Fourier variables before using the estimate on the later bits. This recovers the fraction $1-O(\eta)$.

## Localizing a strict collision deficit

Write $D_j,H_j,X_j,\eta_j$ for the quantities in (1) constructed at width $1\le j\le N$ for the same $x$ whenever $b_1(j)/j$ is sufficiently small. We will prove the following variant. For any such $j$ with $N\le kj$,

~~~math
                    b_k(N)\le kNH_j+k^2(X_j+O(D_j)).                \tag{3}
~~~

In particular with $j=\lceil N/k\rceil$,

~~~math
 \boxed{\begin{aligned}
       b_k(N)-k b_1(N)
        &\le kN\left(\frac{b_1(j)}j-\frac{b_1(N)}N\right)
        \\ &\quad+O\big(k^2(\eta_j X_j+jH_j e^{-c/H_j})\big).
 \end{aligned}}                                                       \tag{4}
~~~

Indeed substituting (1) into (3) leaves a rounding difference of at most $k^2 X_j/j$ from the main term, absorbed since $j\ge(\ln2)\exp(L_j)$ by the first fair bit. A fixed $k$ and $t\to0$ automatically put this shorter width in range, since adding independent digits cannot increase collision probability. Equations (2) and (4) bound the same possible excess over $k b_1(N)$ by two different quantities. They do not preclude a positive excess, which would violate $C_k(N)\ge C_1(N)^k$.

## The lattice and its first interval of shifts

Use the ordinary kernel $\Lambda_j$ of integral coefficient words of length $j$ vanishing at $x$. At threshold $v$ write

~~~math
        B_v(j)=\min_{M\subseteq\Lambda_j}
                  \{\ln\det M+v(j-\mathop{\mathrm{rank}}M)\}.
~~~

Use Euclidean coefficient coordinates, determinant in the span, determinant one at rank zero and greatest rank at ties. Set $B_v(0)=0$. Take $u=\ln\sqrt2$, $\lambda=\sqrt t$, $B(j)=B_\lambda(j)$ and let $M_j$ be the minimizer at $\lambda$, of codimension $k_j$. By [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md),

~~~math
                     B(N)\le B_u(N)\le48 b_1(N).
~~~

The [nesting and consecutive widths argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) applies. The minimizers are primitive inside their kernels, since passing to relative saturation cannot increase determinant and strictly decreases it for a nontrivial enlargement. They are also saturated in the ambient integer lattice. In the prime case the index in the saturation divides $p$ and is bounded by the determinant, at most $e^{uN}<p$ for large $N$. In the polynomial model the target is a free abelian group of rank $\deg R$ by monic division, giving saturation directly. Shifting an interval preserves its kernel in both models since $x$ is invertible, in the polynomial case by the unit constant coefficient. These properties require neither irreducibility nor distinct roots. Padding on either side sends each minimizer into the subsequent one, also if the threshold is increased. Intersecting with a last coordinate hyperplane shows the costs increase weakly in the width.

In this proof use $\ell$ locally for the first positive width with $M_\ell\ne0$. The bound on $B(N)$ precludes the zero minimizer, and $M_1=0$ by saturation. Thus $2\le\ell\le N/3$ for small $t$ since $B(\ell-1)=(\ell-1)\lambda$ and $B(N)\le48Nt$. At $2\ell$ the translates of $M_\ell$ activate every site since both extreme sites occur at $\ell$. By the [coordinate projection bound](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#one-deletion-and-its-cost), $k_{2\ell}\le4\lambda\ell$. Once the minimizer is nonzero the codimensions cannot increase. Thus at two consecutive widths starting at some $2\ell\le m\le(2+4\lambda)\ell$ they agree. At $m$ the minimizing lattice consists of all fitting multiples of one primitive polynomial $Q$ of degree $d=k_m\le4\lambda\ell$, with nonzero end coefficients. Orthogonalizing its shifts and applying Jensen gives $(m-d)\ln M(Q)\le B(m)\le m\lambda$, so $Q$ can be taken monic with unit constant coefficient.

Let $M$ be the minimizer at $N$ for threshold $u$, of codimension $h\le k_N\le d$. Use as $F$ the primitive greatest common divisor of its rows. These include the shifts of $Q$, so $F$ divides $Q$ and we choose it monic. In particular $D\le h$ by dimension. We recall why

~~~math
                    F(x)=0,\qquad f_F(N-D)\le B_u(N)+u h.            \tag{5}
~~~

Use the [shift argument for the actual gcd](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd). In width $N+i$ sum the translates of $M$ by $0,\ldots,i$. Each rank increase costs at most $u$ per new rank in log determinant, by projecting the added copy of $M$ and testing the kernel in the minimization. Rank increases by at least one each time. For some $i\le h$ the next increase is exactly one, so the rational span at $i$ consists of all fitting multiples of $F$ by the consecutive shifts argument. Both endpoints occur and the gcd is unchanged. The lattice at $i$ has log determinant at most $\ln\det M+u(h+i)\le B_u(N)+uh$. Its saturation still consists of relations, since in the prime case its index is less than $p$ by this bound. The saturation has a basis of the fitting shifts of $F$ by monic division. This proves (5) by monotonicity of their log volume.

In the polynomial model (5) means $R\mid F$ since the saturated lattice still consists of relations modulo $R$. This guarantees a nontorsion factor and gives $H\ge\ln M(R)$ by multiplicativity. In the prime case at least one irreducible factor of $F$ vanishes at $x$. A cyclotomic factor vanishing there would have order at least $N$, giving log support $\gg N$ at a complex root by the [finite root-of-unity estimate](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md) on a sufficiently small fixed fraction of the word. But $M$ consists of relations at that root, so the support comparison gives log support at most $2 B_u(N)$. Hence $F$ has a nontorsion factor in either model. We have $H\ge h_N>0$ and by (5) and Jensen, $H\ll t$, using $uh\le B_u(N)$.

Every $M_j$ through $N$ consists of multiples of $F$ by nesting. Thus $B(j)-B(j-1)\ge H$. If intersecting with the last-coordinate hyperplane drops rank, the lost orthogonal quotient has a generator that is a real multiple of $F$ with nonzero integral leading coefficient, hence length at least $e^H$ by Jensen and Parseval. Otherwise the saving is $\lambda\ge H$. Put $\mathcal X=B(N)-NH$. It follows that

~~~math
   \ell\lambda\ll\mathcal X,\qquad
     B(m)\ll\mathcal X,\qquad dL\ll\mathcal X,\qquad
                    X=\mathcal X+O(d).                                \tag{6}
~~~

Indeed $\mathcal X\ge(\ell-1)(\lambda-H)$. For the third estimate use the [disjoint bases bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) to obtain $(d/2)\ln\lfloor m/d\rfloor\le B(m)$, with $m/d\ge1/(2\lambda)$. Finally the fitting multiples of $F$ give a trial for $B(N)$, and $B_u(N)\le B(N)+u k_N$. Compare with (5) to obtain the last estimate.

## A shifted Gaussian for the later bits

Use the notation of the [Fourier estimate (5)](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#fourier-inversion-with-the-congruences-imposed-in-order), with final width $N$. Let $T_j$ denote the lattice of fitting multiples of $Q$ in width $j\ge m$. In particular $T_m=M_m$ and $T_N\subseteq M_N$. Let $P_0$ be a real $d$ by $N$ matrix of orthonormal rows spanning the orthogonal complement of $T_N$. Denote its columns by $v_1,\ldots,v_N$, its first $j$ columns by $P_j$ for $j\ge m$, and put $G_j=P_jP_j^{\mathsf T}$. Write

~~~math
   \mathcal B=P_0\mathbb Z^N=P_m\mathbb Z^m,\qquad
          J=P_0\Lambda_N,\qquad \Gamma=P_0 M_N .
~~~

The equality for $\mathcal B$ follows from monic division by $Q$. The first $d$ columns form its lattice basis. In particular $G_m$ is positive definite. The integer kernel of $P_j$ is $T_j$.

Write $`J^\#=\{\xi\in\mathbb R^d:\langle\xi,J\rangle\subseteq2\pi\mathbb Z\}`$. Give this group the Fourier measure $\nu$ of the cited proof. In the span of $J$ this is counting measure on $2\pi J^\vee$ divided by $\det J$, where the dual is taken within that span. On the orthogonal complement it is Lebesgue measure divided by $2\pi$ per dimension. Set

~~~math
          \Psi(\xi)=\prod_{i=m+1}^N|\cos(\langle v_i,\xi\rangle/2)|.
~~~

Uniformly in $a\in\mathbb R^d$,

~~~math
  \int_{J^\#} e^{-(\xi-a)^{\mathsf T} G_m(\xi-a)/2} \Psi(\xi)\,d\nu(\xi)
     \le \frac{1}{\det\Gamma}
          \exp\left(O(d)+O(\mathcal X/L)+O(NH e^{-c/H})\right).        \tag{7}
~~~

We detail the changes to the cited proof. That proof bounds the absolute Fourier integral at $a=0$ before bounding the density. Its proof from the [shrinking spaces](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#the-shrinking-spaces-for-the-frequencies) through the final integration needs only the fitting shifts of $Q$ at $m$, nesting and saturation, divisibility by $F$, and the variational inequalities at the fixed threshold $\lambda$ throughout the word. All hold here. At each $i>m$ the cost increment $\delta_i=B(i)-B(i-1)$ belongs to $[H,\lambda]$ by intersection and padding. These increments are nonincreasing by submodularity on two intervals differing by one shift. Indeed the intersection and sum of the minimizing lattices are admissible for the intersection and union, with product of determinants at most the original product by orthogonal projection. Translation preserves the cost since $x$ is invertible. The choice of color multiplicities there uses the largest power of two $t_i$ at most $\beta/(H+\sqrt{\delta_i-H})$ for a small absolute $\beta$. It is independent of the Gaussian center.

In each color, start the quadratic minimization with $(\xi-a)^{\mathsf T}G_m(\xi-a)$ of minimum zero. The change of center does not change any quadratic matrix. The bound for imposing new integer targets uses a translated dual Gaussian with a bound uniform over its translate. Each bit term likewise sums a translated one-dimensional Gaussian uniformly over its center. The final integration over the remaining frequencies also uses a uniform translated bound. Thus the same reverse summation and Hölder estimate give an upper bound on the log integral of

~~~math
           -\ln\det\Gamma+O(d)+O\left(\sum_{i>m}t_i^{-1}e^{-c t_i}\right)
~~~

with absolute constants for all small enough $\lambda$. When $\delta_i-H\le H^2$ the summand is $O(H e^{-c'/H})$. Otherwise it is at most $`O(\sqrt z\,e^{-c'/\sqrt z})`$ for $z=\delta_i-H\le\lambda=\sqrt t$, hence $O(z/L)$ uniformly. The sum of these $z$ is at most $\mathcal X$. This proves (7) after adjusting $c$.

## Retaining the initial bits in Fourier inversion

Let $\Delta=2\pi\mathcal B^\vee$. The ordinary reading takes values in $\mathbb Z^N/\Lambda_N\simeq\mathcal B/J$, since $T_N\subseteq\Lambda_N$. Its frequency group is $`J^\#/\Delta`$ and the probability normalization on this quotient is $`\det(\mathcal B)\,d\nu`$. To see this take $`U=\mathop{\mathrm{span}}J`$, $\mathcal B_U=\mathcal B\cap U$, $\mathcal B'=\pi_{U^\perp}\mathcal B$. Basis completion gives $\det\mathcal B=\det\mathcal B_U\det\mathcal B'$. The projection of $\Delta$ to $U$ is $2\pi\mathcal B_U^\vee$ and its intersection with $U^\perp$ is $2\pi(\mathcal B')^\vee$. Thus there are $\det J/\det\mathcal B_U$ discrete frequency classes each with weight $1/\det J$, with continuous fibers of mass $1/\det\mathcal B'$. This also covers rank zero and full rank for $J$.

Write $`p_*`$ for the largest probability of one ordinary reading. Put

~~~math
     w(\xi)=\exp\left(-\frac18\sum_{i=1}^m
           \mathop{\mathrm{dist}}(\langle v_i,\xi\rangle,2\pi\mathbb Z)^2\right).
~~~

This $\Delta$-periodic function majorizes the absolute characteristic function of the initial bits by the cosine bound. Fourier inversion gives

~~~math
    p_*\le\det(\mathcal B)\int_{J^\#/\Delta} w(\xi)\Psi(\xi)\,d\nu(\xi).
~~~

For every $z\in\mathbb R^d$, using the same nearest integer targets as at $\xi$ for both translates gives

~~~math
       \tfrac12(w(\xi+z)+w(\xi-z))
                     \ge w(\xi)e^{-z^{\mathsf T}G_m z/8}.
~~~

Indeed the mixed terms cancel in their geometric mean. Integrating against a centered Gaussian gives

~~~math
     w(\xi)\le C^d\sqrt{\det G_m}
       \int_{\mathbb R^d}w(a)e^{-(\xi-a)^{\mathsf T}G_m(\xi-a)/2}
                         \frac{da}{(2\pi)^d}.
~~~

Split this last integral over translates of a fundamental cell $D_0$ of $\Delta$. Translate $\xi$ back by the same period as $a$. The $\xi$ integrals unfold from the quotient to $`J^\#`$ since $\Psi$ is periodic and $\nu$ is invariant. Consequently

~~~math
   p_*\le C^d\sqrt{\det G_m}
      \left(\det(\mathcal B)\int_{D_0} w(a)\frac{da}{(2\pi)^d}\right)
      \sup_a\int_{J^\#}e^{-(\xi-a)^{\mathsf T}G_m(\xi-a)/2}\Psi(\xi)\,d\nu(\xi).
                                                                         \tag{8}
~~~

In particular the initial factor is an average over **all** characters of $\mathcal B$. The estimate was applied to the joint Fourier integral before conditioning on any value of the sum.

The parenthesis in (8) is at most $\exp(-(1-O(\eta))B(m))$. For the list of the first $m$ columns in $\mathcal B$ the ordinary integral kernel is $T_m=M_m$. Restricting the original kernel $\Lambda_m$ to $M_m$ leaves the minimum at threshold $\lambda$ unchanged. Apply the [arbitrary list proof (9)–(10)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#keeping-the-codimension-term-in-the-gaussian-estimate) with its small parameter $h=\lambda$. Its (10) holds for $w_I^q$, the $q$-th power of the same product on any sublist $I$, because the first step there replaces the cosine power by exactly this Gaussian majorant with $\sigma=\sqrt q/2$. Thus the negative log integral of $w_I^q$ is at least $(1-Ce^{-cq})$ times the cost of $I$ at threshold $u$. Color the list independently uniformly in $q=\lceil C_1\ln L\rceil$ colors and apply Hölder to the product over classes. For each class, (9) there bounds the expected cost at $\sqrt\lambda\le u$ below by $(1-O(\ln q/L))B(m)$. Averaging proves the claim for large absolute $C_1$.

Finally the determinant identities are

~~~math
         \sqrt{\det G_m}=\frac{\det T_m}{\det T_N},
              \qquad \det\Gamma=\frac{\det M_N}{\det T_N}.
~~~

For the first identity, $\det\mathcal B=1/\det T_N$ by orthogonal projection, while $P_m$ has image lattice of determinant $\sqrt{\det G_m}/\det T_m$ by projecting off $T_m$ and then applying its nonsingular part. For the second, $T_N$ is the primitive kernel of $P_0$ on $M_N$, and $P_0$ acts isometrically off its span. Hence

~~~math
     \ln\frac{\sqrt{\det G_m}}{\det\Gamma}
                 =B(m)-B(N)-\lambda(d-k_N)\le B(m)-B(N).
~~~

Combining (6)–(8) now gives

~~~math
      -\ln p_*\ge B(N)-O(\eta\mathcal X+NH e^{-c/H})
                 = NH+X-O(\eta X+NH e^{-c/H}).                        \tag{9}
~~~

Here $d\ll\mathcal X/L$ and $X=(1+O(1/L))\mathcal X$.

## All orders from one polynomial

For (3) use $F,D,H,X$ constructed at width $j$ instead of $N$, with $N\le kj$. The order-$`k`$ reading at width $N$ is determined by the residue modulo $F^k$ over the integers, since $(T-x)^k$ divides its reduction modulo $p$ in the prime case, and $R^k\mid F^k$ in the polynomial case. If $kD\ge N$ its Shannon entropy is at most $N\ln2=O(kD)$. Otherwise project the binary cube orthogonally off the fitting shifts of $F^k$ in width $N$. Equality after projection implies equality of residues by monic division. The projected integer lattice has rank $kD$ and log covolume $-f_{F^k}(N-kD)$.

By the [entropy estimate (5)](trading-long-runs-for-ordinary-binary-subset-sums.md#reading-the-binary-words-on-the-dual-lattice), the negative log collision probability is at most the Shannon entropy of the projection, which is bounded by

~~~math
                       f_{F^k}(N-kD)+O(kD).
~~~

Indeed the discrete Gaussian normalizer on this lattice with weight $`e^{-\pi\|z-v\|^2}`$ about the projected mean $v$ is at most $7^{kD}\exp(f_{F^k}(N-kD))$, since the dual is integral. The expected squared distance to $v$ is $kD/4$.

Put $v=\lceil N/k\rceil-D$. Then $1\le v\le j-D$, $v\le N/k$ and $N-kD\le kv$. Use the [power and width comparison (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) to get

~~~math
   f_{F^k}(N-kD)\le k^2(f_F(v)+D/2)
                   \le kNH+k^2(X+D/2).
~~~

The last step uses monotonicity of $f_F(v)-vH$, since every extra orthogonalized shift has norm at least $e^H$ by Jensen. This proves (3). At $j=N$ the same proof works with $F^a$ whenever that polynomial vanishes to the required order, since $N\le aN$. This gives both multiplicity assertions.

For the ordinary reading the negative log peak is at most $b_1(N)$, which is at most Shannon entropy. Thus (9) and the upper bound with $j=N$, $k=1$ prove (1), since $D\le d\ll X/L$. Finally $X\ll B(N)\ll b_1(N)$ by (6), and $H\ll t$ gives $NH e^{-c/H}\ll\eta b_1(N)$. Substitution proves (2).

## Why the quadratic term matters

For comparison, if uniform growth fails, the [one-block collision law (5)](zeros-of-the-generating-polynomial-for-binary-collisions.md#collision-counts-across-gaps) gives conditional examples reaching this coefficient on the excess. Fix $k\ge2$. Use the selected prime at regular bit length $n$ and take $N=k^2r$ in that law, with $r=o(n)$ and $s=Z/r\sim h_n\to0$ by the [regular scale estimates](the-cost-of-each-gap-in-colored-binary-sums-and-their-derivatives.md#all-the-derivative-equalities-lift-at-the-selected-prime). Then

~~~math
                   b_a(N)=aNs+a^2 Z+o(Z)\qquad(1\le a\le k).
~~~

Here $Ns=k^2 Z$, so (2) at $k$ forces $NH\le Ns+o(Z)$, while $H\ge h_N\ge h_n$ gives the reverse inequality to this accuracy. It follows that $X\sim Z$ and $b_k(N)=kNH+(k^2+o(1))X$. Consequently a uniform strict saving on that coefficient, even at a single fixed order $k\ge2$ on these inputs, would prove uniform growth. The estimates above leave this open.
