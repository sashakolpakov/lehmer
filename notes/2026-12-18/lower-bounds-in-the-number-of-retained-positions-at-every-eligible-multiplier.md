# Lower bounds in the number of retained positions at every eligible multiplier

Fix a prime $p$, $n=\lceil\log_2p\rceil$ and any multiplier $x$ of order at least $n$ modulo $p$. For $I\subseteq[0,n)\cap\mathbb Z$ with $m=|I|\ge1$, use independent fair bits and put
~~~math
       A_I=-\ln\max_y\Pr\left(\sum_{i\in I}B_i x^i=y\right).
~~~
The following bounds are simultaneous in the positions. Their constants are absolute. In particular there is no requirement on the totient of the order.

**Arbitrary positions** satisfy
~~~math
                 A_I\gg m^{1/4}(\ln(2m))^{3/4}.                        \tag{1}
~~~
If, after a common translation, the positions belong to the set of **signed sums of $l\ge1$ integers** with coefficients in $`\{-1,0,1\}`$, then
~~~math
                 A_I\gg \min\{\sqrt m\ln(2m),m/l^3\}.                  \tag{2}
~~~
In particular $l$ may be the maximum size of a subset of positions whose ordinary integer subset sums are all distinct, using $l=1$ for $`I=\{0\}`$. A maximal such family represents all the other positions as signed sums by cancellation in a collision.

For an **arithmetic progression** $I$ we have
~~~math
              A_I\gg m\left(\frac{\ln\ln(3m)}{\ln(3m)}\right)^3.        \tag{3}
~~~

Every estimate also bounds the log number of distinct sums from below since it dominates $A_I$. The bounds hold unchanged for an arbitrary finite set of distinct integer exponents at a nontorsion algebraic unit, with no restriction on the span. They are most useful for widely spaced positions. The ratios of the displayed bounds to $m$ can still tend to zero.

## A single unit for all choices of positions

Write $\Lambda_I(z)$ for the lattice of integer relations among the powers of $z$ indexed by $I$. For $u=\ln\sqrt2$ put
~~~math
     B_I(z,t)=\min_{M\subseteq\Lambda_I(z)}
           \left(t(m-\mathop{\mathrm{rank}}M)+\ln\det M\right),\qquad
        \lambda_n=\min_{0\ne M\subseteq\Lambda_n(x)}
                      \frac{\ln\det M}{\mathop{\mathrm{rank}}M}.
~~~
The integer subscript $n$ denotes the full set of first $n$ positions. Lattice determinants are covolumes in the span. Use the [arbitrary weight comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), with $A_I(z)$ the corresponding negative log probability at $z$,
~~~math
           A_I(z)\le2B_I(z,u)\le96 A_I(z).                             \tag{4}
~~~
If $\lambda_n$ is bounded below by a fixed positive constant, then $B_I(x,u)\ge m\min(u,\lambda_n)$ by padding, giving a positive rate on every retained set. Otherwise [the first change of slope estimate (10)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier) gives $B_n(x,u)/n\ll\lambda_n$ for small $\lambda_n$. Apply [the exact transfer theorem (2)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md), choosing the absolute cutoff on $\lambda_n$ sufficiently small. For one nontorsion algebraic unit $\alpha$ reducing to $x$, all $B_I(x,t)$ coincide with $B_I(\alpha,t)$ for $0\le t\le u$, including their sets of minimizers. This treatment applies for all sufficiently large primes. Finitely many smaller primes may be absorbed into the constants, since every nonempty set has $A_I\ge\ln2$ by conditioning on all but one bit.

It therefore suffices to prove the bounds for $B_I(\alpha,u)$ at a nontorsion unit. Negative exponents can be translated away.

## Counting relations supported on the retained positions

Put $B=B_I(\alpha,u)$. A lattice attaining $B$ has rank at least $m-B/u$. If $B<mu/2$, the [rank bound (1)](power-bounds-for-the-rank-at-the-first-change-of-slope.md) on this lattice gives $B\gg m^{1/4}(\ln(2m))^{3/4}$. This proves (1), since larger $B$ suffices already.

For (2) take $m$ large and put $t=2B/m$. We may assume $t<m^{-1/3}$ since otherwise the square root bound follows directly. Minimize the objective on $I$ at parameter $t$. Its value is at most $B$ by monotonicity. A minimizing lattice $M$ has rank $h\ge m-B/t=m/2$ and $\ln\det M\le B$. Every orthogonal quotient by a primitive sublattice has determinant at most $e^{rt}$ in quotient rank $r$, by comparing the two objectives.

Let $E$ be the active positions of $M$, and $k=|E|-h$. The [coordinate projection argument (5)](power-bounds-for-the-rank-at-the-first-change-of-slope.md#the-unit-and-the-used-positions) applies with this quotient bound. Thus
~~~math
        k\ln\frac1{1-e^{-2t}}\le2\ln\det M,\qquad
        k\ll B/\ln m.                                                 \tag{5}
~~~
All the rows vanish at $\alpha$ and the echelon argument in the same reference gives $H(\alpha)=\ln M(\alpha)\le(\ln\det M)/h\le t$, writing $M(\alpha)$ for Mahler measure.

There are $|E|-k$ independent integer relations on $E$ with coefficients bounded by $\det M\le e^B$. Indeed apply the adjugate of any nonsingular maximal submatrix to a row basis and use Cauchy–Binet. Apply the [two-variable alternative (6)–(7)](power-bounds-for-the-rank-at-the-first-change-of-slope.md#restricting-the-exponents-to-two-variables) on these positions. With the coefficient bound $e^B$ it gives either $|E|\le k^2$ or a positive power of $\alpha$ of degree $D$ with
~~~math
                  \ln(2D)\ll l\ln(2l+B+\ln(2m)).
~~~
For every positive power, [the relative norm bound (11)](power-bounds-for-the-rank-at-the-first-change-of-slope.md#how-many-parameters-a-small-slope-allows) gives $\ln(2D)\gg t^{-1/3}\ln(1/t)$. Since $m<t^{-3}$ and $B=mt/2$, the degree alternative is impossible for $l<c t^{-1/3}$ with a sufficiently small absolute $c$. In that range $m/2\le|E|\le k^2$, so (5) gives $B\gg\sqrt m\ln m$. Otherwise $t\ge c^3/l^3$ gives the other bound in (2).

For (3), let the step be $q>0$. The observation at $\alpha$ on $I$ is a rescaling of the first $m$ powers of the unit $\gamma=\alpha^q$. If $\deg\gamma\ge m$, the powers are linearly independent. Otherwise the [echelon bound (9)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit) gives $B_I(\alpha,u)\ge m\min(u,H(\gamma))$. Apply [Dobrowolski's degree bound](https://arxiv.org/pdf/1211.3110#page=2) at degrees below $m$, using the decreasing ratio for large degrees and fixed-degree separation. This proves (3). In the same progression of length $m$, the [degree-uniform fourth root estimate](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) and (4) also give
~~~math
            A_I\gg d_q (m/d_q)^{1/4}(\ln(m/d_q))^{3/4}
~~~
for $d_q=\deg(\alpha^q)$ and $m/d_q$ sufficiently large, in the case of a common unit as above.

## The rank bounds at every eligible order

The same reasoning removes the totient condition from the two [rank bounds (1) and (3)](power-bounds-for-the-rank-at-the-first-change-of-slope.md) at the full width $n$. In detail, if $A$ has $h>0$ independent integer rows in $\Lambda_n(x)$, then
~~~math
 \begin{aligned}
       \ln\det(AA^{\mathsf T}) &\gg h^{1/4}(\ln(2h))^{3/4},
       \\ \ln\det(AA^{\mathsf T}) &\gg h^{2/5}(\ln(2h))^{3/5}
        \quad\text{if the row lattice attains }\lambda_n .
 \end{aligned}
~~~
If $\lambda_n$ is bounded away from zero, the lower bound is already linear. Otherwise $B_n(x,t)=B_n(\alpha,t)$ through $u$ with identical minimizers as above. The first departure from the line $nt$ is thus at the same parameter for the two kernels. Every attaining lattice is a minimizer at that parameter and transfers to an attaining lattice at $\alpha$, giving the second bound.

For the first bound, take a nonzero sublattice of minimum log determinant per rank in the given row lattice. Write $b\le h$ for its rank and $\tau$ for its slope. We may assume $\tau<u$, since otherwise the given matrix already has a linear lower bound. By minimality every orthogonal quotient of this sublattice by a primitive sublattice has log determinant at most its rank times $\tau$. Thus it is contained in the greatest-rank minimizer for $B_n(x,u)$, by projecting off the minimizing span as in the [variational argument](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). It therefore consists of relations at $\alpha$. The rank bound there gives $\tau\gg(\ln(2b)/b)^{3/4}\gg(\ln(2h)/h)^{3/4}$, proving the first bound. For finitely many small primes use the positive lower bound for the determinant of any nonzero relation lattice given by Cauchy–Binet.

These estimates do not extend the **exact threshold** equivalence at an arbitrary specified $\theta$ to every order. The argument uses absolute cutoffs on the first change of slope.
