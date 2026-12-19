# Lifting every mask through the full width by weighted recurrence projections

A log count below $n(\ln2)/k$ at the first $n$ sites gives one algebraic unit for **all subsets of the first $kn$ sites**, even when the prime has just $n$ bits. The log loss on a subset is exponentially small in $k\ln k$ per site. The same unit crosses the original threshold at a width in $[n,(1+o(1))n]$.

The point at $kn$ is to keep an error small compared with the excess over the common polynomial's linear term. That excess can be much smaller than $n$. We use a Euclidean norm on the remainder space in which every binary difference has squared length $O(\deg G)$, independently of the number of sites. The change in log covolume is controlled by the excess itself. Padding and shifting contract these norms.

## Statement

Take an odd prime $p$ with at least $n$ bits, a residue $y$ of order at least $n$ and a positive integer $k$ tending to infinity. For a finite set $J$ of nonnegative integer sites and either a complex or a modular multiplier $z$, put

~~~math
  S_J(z)=\ln\left|\left\{\sum_{i\in J} b_i z^i:b_i\in\{0,1\}\right\}\right|,
                    \qquad S_w(z)=S_{\{0,\ldots,w-1\}}(z).
~~~

Assume

~~~math
                \rho=S_n(y)/n\lt u=(\ln2)/k .
~~~

For a set of sites take the lattice of integer relations among the indicated powers. At threshold $t$ minimize

~~~math
          (|J|-\mathop{\mathrm{rank}}M)t+\ln\det M
~~~

over its sublattices, using Euclidean covolume in the span, $\det0=1$, and greatest rank at ties. At the initial $n$ sites for $y$ take this minimizer $M$ at $\lambda=\ln\sqrt2$. Write $G$ for the primitive gcd of its rows as polynomials in $T$, with positive leading coefficient. Use

~~~math
 \begin{aligned}
    f&=\deg G,\qquad H_0=\ln M(G),\qquad X=S_n(y)-nH_0,
    \\ L&=kn+\lfloor k^2 X/4\rfloor,\qquad U=kX/(4f),
 \end{aligned}
~~~

where $M(G)$ denotes Mahler measure.

**Theorem.** For sufficiently large $k$ we have $f\ge1$, $X\gg f\ln(1/\rho)$ and $U\gg k\ln k$. There is a nontorsion algebraic unit $\beta$ with $G(\beta)=0$ reducing to $y$ such that

~~~math
 \boxed{\begin{aligned}
    0\le S_J(\beta)-S_J(y)&\ll\min\{|J|,f\}\,U e^{-2U}
                                   &&(J\subseteq [0,L)),
                    \\ S_j(\beta)&\lt ju &&\text{for some } n\le j\le(1+o(1))n,
                    \\ \deg\beta&\ll X\frac{\rho^{1/3}}{\ln(1/\rho)}
                                      =o(n/k^{4/3}).
 \end{aligned}}                                                       \tag{1}
~~~

In fact the first error bound holds for the log number of distinct native readings inside **each** modular fiber. On each such mask every minimizing lattice through threshold $U$ is the same in the modular and native kernels. An integer polynomial supported there of coefficient two-norm at most $e^U$ vanishes at $\beta$ if and only if it vanishes at $y$. Thus the order of $y$ is at least $L$ by testing $T^i-1$ for $1\le i\lt L$.

In particular the [estimate on ordinary powers](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-bound-at-every-threshold-and-width) can use $`m_q=\min\{n,\lceil L/q\rceil\}`$ by taking the sites $0,q,\ldots,(m_q-1)q$.

## The available determinant at the full length

Let $`D=n-\mathop{\mathrm{rank}}M`$. Write $E_G(a)$ for the log volume of the coefficient vectors of $G,TG,\ldots,T^{a-1}G$ less $aH_0$. The estimates [at the initial width (7)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#extending-one-lift-past-the-original-length) give $G(y)=0$, monicity, unit constant term and

~~~math
           1\le f\le D,\qquad D\ln(1/\rho)\ll X,\qquad E_G(n)\ll X.
                                                                         \tag{2}
~~~

These inputs use only the short lift at $n$. Indeed the [projection estimate (9)](the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small) there gives a nontorsion unit with the same minimizer $M$ and log count $S_n(y)+o(D)$, since the threshold is $\ln p/(5D)\gg n/D$. Apply the [native two-block estimates (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and absorb this error. In particular $X\le n\rho$.

Use $N=L+2f$. Since $N=O(kn)$ and $n/f\gg k$, the [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
        E_G(N)\ll (E_G(n)+f)\frac{\ln(N/f)}{\ln(n/f)}\ll X .          \tag{3}
~~~

At width $w$ let $A_w$ be the integer lattice of fitting multiples of $G$. Its basis consists of the first $w-f$ shifts by monicity. For $L\le w\le L+f$ we have

~~~math
 \begin{aligned}
       \ln\det A_w
          &=(w-f)H_0+E_G(w-f)
          \\ &\le k n H_0+(k^2X/4)H_0+O(X)
          \\ &\le n\ln2-(1-(\ln2)/4)kX+O(X)
           \ \le\ \ln p-\tfrac12 k X .
 \end{aligned} \tag{4}
~~~

Here $E_G$ is nondecreasing by Jensen on orthogonalized shifts, $nH_0=n\rho-X$, $H_0\le u$ and $\ln p\ge(n-1)\ln2$. The margin in (4) is uniform even when $u-\rho$ is arbitrarily small.

## A norm on the remainder space

Identify the real remainder space $\mathbb R[T]/(G)$ at width $w$ with the orthogonal complement of the span of $A_w$ by projecting coefficient vectors. This is the real recurrence space of dimension $f$. Over the complex numbers it is spanned by

~~~math
             (i^a z^i)_{0\le i\lt w},
                 \qquad G(z)=0,\quad 0\le a\lt\mathop{\mathrm{mult}}_z G,
~~~

by evaluation with derivatives. We use a nested family of subspaces obtained by selecting roots, with all their multiplicities.

More precisely, assign the [effective lengths (14)–(15)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#effective-lengths-of-recurrence-subspaces) to the roots of $G$ at width $N$. For clarity write a root as $z_i=|z_i|e^{2\pi\mathrm i\theta_i}$, put $r_i=|\ln|z_i||$ and use the Poisson kernel $P_t$ on turns with Fourier coefficients $e^{-t|j|}$. The numbers used there are

~~~math
 \begin{aligned}
    m_i&=f^{-1}\sum_l P_{1/f+r_l}(\theta_i-\theta_l),
    \\ T_i&=\min\left\{N/f,\,
            \max(1,1/(fr_i))(1+fr_i)^2\max(1,m_i)\right\}.
 \end{aligned}
~~~

Use $1/0=\infty$ and include repetitions. For $j\ge0$ let $W_j(w)$ be the real recurrence subspace from roots with $T_i\le 2^j$. The selection is invariant under conjugation. By (14)–(15) of the cited argument and its [radial bound (7)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space),

~~~math
       \sum_i\ln T_i\ll E_G(N-f)+f(1+H_0)\ll X,\qquad
       \|a\|_1\ll\sqrt{f2^j}\,\|a\|_2
                                   \quad(a\in W_j(w)).                \tag{5}
~~~

Indeed recomputing at $w\le N$ could only decrease the cap $N/f$, hence enlarge the subspace in the second estimate. We keep the selection at $N$ fixed.

For $v\in\mathbb R^w$ write $[v]$ for its remainder and $P_{j,w}$ for orthogonal projection to $W_j(w)$. Set

~~~math
                \|[v]\|_w^2=\tfrac34\sum_{j\ge0}
                                      4^{-j}\|P_{j,w}v\|_2^2 .        \tag{6}
~~~

This is a Euclidean norm since eventually $W_j(w)$ is the whole recurrence space. We will use three properties.

1. The map $v\mapsto [v]$ contracts the original Euclidean norm. On each orthogonal difference $W_j(w)\ominus W_{j-1}(w)$, with $W_{-1}(w)=0$, the length scale in (6) relative to ordinary projection is exactly $2^{-j}$. The total log loss of determinant is $\sum_i\lceil\log_2 T_i\rceil\ln2=O(X)$ by (5). The same upper bound for the loss holds on **any** subspace by the product of the smallest singular values.
2. Both padding a zero on the right and padding on the left induce contractions from width $w$ to $w+1$. Indeed the adjoint of either padding on the original coefficient spaces restricts vectors of $W_j(w+1)$ into $W_j(w)$ by the recurrence description. It has norm at most one. Taking the supremum of the inner product over unit vectors of $W_j(w+1)$ proves contraction in every term of (6).
3. If $v$ is a difference of binary words on $m$ sites, contraction gives squared norm at most $m$. Also, pairing with unit vectors of $W_j(w)$ and using (5) gives $`\|P_{j,w}v\|_2\ll\sqrt{f2^j}`$. Summing the geometric series in (6) gives

~~~math
                \|[v]\|_w^2\ll\min(m,f).                              \tag{7}
~~~

## One polynomial at consecutive widths

The integer remainders form the free abelian group $\mathcal R=\mathbb Z[T]/(G)$, embedded as a lattice with norm (6). Let $\Gamma$ be its subgroup of index $p$ on which evaluation at $y$ vanishes. This is well-defined since $G(y)=0$. In the ordinary projection metric the covolume of $\mathcal R$ equals $1/\det A_w$, by completing the shift basis with the first $f$ coordinate vectors. Thus in (6), by (4) and the first property,

~~~math
      \ln\det_w\Gamma\ \ge\ \ln p-\ln\det A_w-O(X)
               \ \ge\ \tfrac12 kX-O(X)>fU .                           \tag{8}
~~~

At every $L\le w\le L+f$ take a greatest-rank minimizer $B_w\subseteq\Gamma$ of

~~~math
                (f-\mathop{\mathrm{rank}} B)U+\ln\det_w B .
~~~

It has rank below $f$ by comparison with zero and (8).

We recall the [variational inequalities](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) in a useful form. A minimizer is primitive in its ambient lattice. Any rank-$`r`$ orthogonal quotient of a minimizer by a primitive sublattice has determinant at most $e^{rU}$ by testing that sublattice. Every positive rank-$`r`$ sublattice of the projected ambient lattice off the greatest-rank minimizer has determinant strictly above $e^{rU}$ by lifting and testing the larger lattice. These facts hold in every Euclidean metric. Therefore a linear contraction taking one ambient lattice into another takes any minimizing lattice at a threshold $\le U$ into the second greatest-rank minimizer at $U$. Otherwise projection off its span would give a nonzero sublattice with determinant strictly above $e^{rU}$, although the map factors through a contraction from a rank-$`r`$ orthogonal quotient. Primitivity handles membership once the image is in the span.

Apply this to the two paddings. On $\mathcal R$ they are the identity and multiplication by $T$, both invertible since $G(0)=\pm1$. They carry $\Gamma$ onto itself. Thus $B_w$ and $TB_w$ are contained in $B_{w+1}$. At some $L\le w\lt L+f$ the ranks coincide. The rational span of $B_w$ is now a proper invariant subspace for multiplication by $T$, hence an ideal in $\mathbb Q[T]/(G)$. Its preimage is generated by a nonconstant monic divisor $P$ of $G$, integral by Gauss's lemma. This includes $P=G$ for the zero subspace.

To check that $P(y)=0$, pull $B_w$ back to $\mathbb Z^w$, obtaining a relation lattice $C$ containing $A_w$. Its ordinary log determinant is

~~~math
        \ln\det C
          \le \ln\det A_w+\ln\det_w B_w+O(X)
          \le \ln\det A_w+fU+O(X)<\ln p .                             \tag{9}
~~~

The first inequality uses the determinant conversion on the span of $B_w$. Thus its index in its saturation is below $p$, so the saturation still consists of relations. Since $P$ belongs to this saturation, it vanishes at $y$.

Take an irreducible factor of $P$ vanishing at $y$ and let $\beta$ be a root. It is an algebraic unit. If it had finite order, that order would be at least $n$ by reduction. All rows of the original $M$ vanish at $\beta$ since $P\mid G$. The [cycle bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would give $\ln\det M\ge(n-D)(\ln2)/3$. This contradicts the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) giving $\ln\det M\le48n\rho$ and (2). Hence $\beta$ is nontorsion.

## All masks, the crossing and the degree

Fix $J\subseteq[0,L)$ of size $m$. Pad by zeros to the chosen $w$ and pass to remainders with norm (6). This is a contraction into the remainder space, taking the modular kernel into $\Gamma$. Thus every modular minimizer on $J$ through threshold $U$ maps into $B_w$ by the variational argument, and vanishes at $\beta$. The native kernel is contained in the modular one, proving equality of the minimizing lattices. A single relation of length at most $e^U$ also maps into $B_w$, by the strictly greater determinant of every rank-one projected sublattice. This proves the assertion about short relations.

Within a modular fiber subtract a fixed word, then project the remainders of the differences off the span of $B_w$ in norm (6). Equal projections give equal native readings, since the intervening remainder is in the ideal generated by $P$. All these projections belong to the projection of $\Gamma$. Take the sublattice they generate and scale by $e^{-U}$. Its rank is at most $b=\min(m,f)$ by linearity, and every sublattice has determinant at least one by optimality. The scaled points have squared norm $O(b e^{-2U})$ by (7).

Use the [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) for such a lattice with variance $c/(2U)$, where $c$ is the exponent constant there. Its log Gaussian sum is at most $-b\ln(1-e^{-2U})$. Removing the weights in the indicated ball adds at most $O(b U e^{-2U})$ to the logarithm. This proves the first bound in (1) in every fiber.

In particular the same $M$ and $G$ apply to $\beta$ at width $n$ and threshold $\lambda$. Write $X'=S_n(\beta)-nH_0$. We have

~~~math
                  0\le X'-X\ll fUe^{-2U}=o(X)
~~~

since $fU=kX/4$ and $U\gg k\ln k$. In particular $S_n(\beta)/n=o(1)$. The [later width estimate (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) gives, uniformly for $n\le j\le 2n$,

~~~math
          S_j(\beta)\le j H_0+X'+o(X')
                         \le ju-(j/n-1)X+o(X).
~~~

This is strictly below $ju$ at $j=\lceil(1+\epsilon)n\rceil$ for any fixed $0\lt\epsilon\lt1$ once $k$ is sufficiently large. Hence the first such $j$ at or after $n$ is at most $(1+o(1))n$.

Finally write $d=\deg\beta$ and take $a=\lceil X/\rho\rceil\le n$. By (2), $a\asymp X/\rho$, $a/d\ge a/f\gg1/\rho$ and $f+aH_0+E_G(a)\ll X$. Apply the [fourth root determinant estimate (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) to the multiple $G$ of the minimal polynomial of $\beta$ with $a$ shifts. It gives

~~~math
          X\gg d^{3/4} a^{1/4}(\ln(a/d))^{3/4}
             \gg d^{3/4}(X/\rho)^{1/4}(\ln(1/\rho))^{3/4}.
~~~

Rearranging proves the degree bound in (1), since $X\le n\rho$ and $\rho\lt (\ln2)/k$.
