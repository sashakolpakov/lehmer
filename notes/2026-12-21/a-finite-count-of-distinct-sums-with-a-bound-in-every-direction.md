# A finite count of distinct sums with a bound in every direction

## A finite statistic and its change on doubling the length

At $p>2^{n-1}$ prime and $x$ of order at least $n$ in $\mathbb F_p^\times$, use the sums

~~~math
              a\longmapsto\sum_{i=0}^{n-1}a_i x^i\pmod p,
                         \qquad -32\le a_i\le31,\quad a_i\in\mathbb Z .
~~~

Let $K_n(p,x)$ be the greatest number $m$ of **distinct** residues for which we can choose one row per residue to form an $m$ by $n$ matrix $A$ satisfying

~~~math
                    A^{\mathsf T} A\preceq 3000^2 m I .                \tag{1}
~~~

This is an integer test, for example by the principal minors of the difference. Put $K_n=\min K_n(p,x)$ over primes of bit length $n^2$ and orders at least $n^2$, and $w_n=(\ln K_n)/n$. Write $S_n(x)$ for the subset sums of the first $n$ powers. For any input,

~~~math
             K_n(p,x)\le |63S_n(x)|\le |S_n(x)|^6,
~~~

since translating the digits gives $[0,63]$ and each digit has six bits. Here $bS$ denotes a sum of $b$ copies.

Let $t_n$ be the [minimum log volume per fitting shift](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#a-bound-with-the-actual-error-in-the-minimum) and $D_n$ the degree of any minimizing polynomial. For all sufficiently large $n$,

~~~math
 \boxed{\begin{aligned}
          \ln K_n(p,x)&\ge nt_n&&\text{at every input},
                   \\ 0&\le n(w_n-t_n)\ll D_n .
 \end{aligned}}                                                     \tag{2}
~~~

The relative errors are summable on dyadic scales. For $z=t,w$ write

~~~math
      d_z(n)=\ln(z_n/z_{2n}),\qquad
      A_z(n,r)=(1-r)\sum_{i\ge0} r^i d_z(2^i n),\quad 0\lt r<1 .
~~~

If $t_n\to0$, then $w_n>w_{2n}$ at every sufficiently large width. Put $L_n=\ln(1/t_n)$. Uniformly for $1/2\le r<1$,

~~~math
 \boxed{\displaystyle
        A_w(n,r)=\left(1+O\left(\frac{t_n^{1/3}}{L_n}\right)\right)
                            A_t(n,r).}                              \tag{3}
~~~

At $r=1/2$ the relative comparison already holds using just $0\le i<\lceil2\log_2 n\rceil$, so every count on the left uses width at most $2n^3$. The estimates below distinguish what transfers pointwise from what requires averaging. The constants in (1) and the digit range are convenient for a covering argument.

## One quadratic constraint at a time

For any integer lattice $\Lambda\subseteq\mathbb Z^n$, identify words differing by $\Lambda$. Minimize

~~~math
      C_\lambda=\min_{M\subseteq\Lambda}
            \{\ln\det M+\lambda(n-\mathop{\mathrm{rank}} M)\}
~~~

using covolume in the span, with $\det 0=1$. At $\lambda=\ln8$ take a greatest-rank minimizer $M$, $`E=\mathop{\mathrm{span}} M`$, $k=n-\dim E$, $F=E^\perp$, and let $\Gamma$ be the orthogonal projection of $\Lambda$ to $F$. Put

~~~math
                        J=(\det M)\exp(0.65 k).
~~~

**Lemma.** For every positive semidefinite $T$ of trace one, at least $J$ different classes have digit representatives with $`\|a\|_T=\sqrt{a^{\mathsf T}Ta}\le2000`$.

Indeed $M=\Lambda\cap E$ by minimality. By the [quotient and lifting inequalities](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension), the dual of $M$ in $E$ has every rank-$`r`$ sublattice of determinant at least $8^{-r}$, and $\Gamma$ has every rank-$`r`$ sublattice of determinant at least $8^r$. These comparisons require only saturation inside $\Lambda$.

We first show that every point of $E/M$ has a representative $v$ satisfying

~~~math
                    \|v\|_\infty\le26,\qquad\|v\|_T\le1700 .          \tag{4}
~~~

The case $E=0$ is immediate. As in the [central section argument](../2026-12-20/reading-the-first-divergent-moment-by-comparing-two-ranks.md#the-short-rows-contain-the-minimizing-lattice), apply [Letwin, Reis and Rothvoss, Corollary 4.2](https://hexagonmath.org/pdf/2612.01564v1#page=12) with differentiated space $E$. We give the modification that enforces both constraints. On the ambient cube $[-\pi/2,\pi/2]^n$ take $g$ proportional to the product of cosines, zero off the cube, normalized by $\int g^2=1$. For any unit vector $v$ one has $`\|\partial_v g\|_2=1`$ by parity and integration. Use the amplitude

~~~math
           f(y)=g(y)(1-\|y\|_T/100)_+ .
~~~

Since $g^2$ is a product of centered densities with variances at most $\pi^2/4$, integration gives $`\|f\|_2\ge1-\pi/200`$. Also $`\|\partial_v f\|_2\le1.01`$ since the seminorm is 1-Lipschitz. Thus $f^2/\int f^2$ has directional Fisher information bounded above by $4(1.01/(1-\pi/200))^2$ in every unit direction. One may first smooth the amplitude by a symmetric smooth probability kernel of arbitrarily small support. The derivative bounds persist by convolution, the norm converges, and the two support bounds increase by arbitrarily little. The mean is zero. The cited corollary covers $E$ by $M$ plus the central section dilated by at most $16(1.01/(1-\pi/200))+o(1)$. Multiplying by $\pi/2$ and by $100$ gives (4). For $k=0$ apply (4) to integer classes to prove the lemma, as then $M=\Lambda$ and the representatives are integral.

## Volume of the admissible classes

Suppose $k\ge1$. Let $Y$ be standard Gaussian in $F$, with ambient coordinate variances $s_i\in[0,1]$, $\sum s_i=k$. Conditioning on any symmetric convex set of positive measure cannot increase the second moment of any linear functional. Indeed, given its standardized value, the probability of the section is even and log concave by integration of a log concave function, as in the [central section argument](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#a-central-section-of-the-characteristic-function). This probability decreases with absolute value, so its covariance with the squared value is nonpositive. The zero functional is immediate.

Impose the slabs $|Y_i|\le4$ successively. By Chebyshev each conditional probability is at least $1-s_i/16$. After all slabs we still have conditional $`\mathbb E\|Y\|_T^2\le1`$ by diagonalizing $T$. Thus

~~~math
 \Pr(\|Y\|_\infty\le4,\ \|Y\|_T\le10)
           \ge 0.99\prod_i(1-s_i/16)\ge0.99(15/16)^k .
~~~

The final step uses concavity of $\ln(1-s/16)$ on $[0,1]$. The density modulo $\Gamma$ is bounded by

~~~math
   (2\pi)^{-k/2}\sum_{\gamma\in\Gamma} e^{-\|\gamma\|^2/2}
              \le (2\pi)^{-k/2}(1-e^{-16/(\pi e)})^{-k}.
~~~

Indeed translates are bounded by the centered sum by Poisson summation. Apply [Letwin, Reis and Rothvoss, Corollary 4.4, (4.6)](https://arxiv.org/pdf/2610.29238#page=19) in the span of $\Gamma$ to the weakly stable lattice $\Gamma/8$ at parameter $\sqrt{2\pi}/8$. Rank zero just gives the initial term one.

Use Lebesgue volume on the quotient spaces, without normalization. The image of the indicated set in $F/\Gamma$ has volume at least $0.99 B^k$, with

~~~math
              B=\tfrac{15}{16}\sqrt{2\pi}(1-e^{-16/(\pi e)}).
~~~

Above each of its points take the full fiber in $\mathbb R^n/\Lambda$. The fiber is a translate of $E/M$ and has volume $\det M$. The volumes multiply by orthogonal decomposition, taking a fundamental domain in $F$ and then a fundamental domain in $E$. By (4) every point of this union has a representative $y$ with $`\|y\|_\infty\le30`$ and $`\|y\|_T\le1710`$.

For a common random vector $U$ of independent uniform $[0,1)$ coordinates, round by $a=\lfloor y+U\rfloor$ coordinatewise. This commutes with translation by $\Lambda$. Each fixed $y$ has independent centered rounding errors of variance at most $1/4$, so $`\mathbb E\|a-y\|_T^2\le1/4`$. Thus the output class has a permitted representative with probability at least $0.99$. This statement depends only on the input class, so we may integrate it over the union. For each fixed $U$ the preimage of each integer class has volume one by translation of the half-open unit cube. The number of permitted classes is therefore at least

~~~math
                         0.99^2 B^k\det M\ge J ,
~~~

since $0.99^2 B>e^{0.65}$. This proves the lemma.

## Distinct representatives with a simultaneous matrix bound

The lemma gives a probability distribution on the digit vectors such that

~~~math
         \Pr(\text{any prescribed class})\le1/J,\qquad
                       \mathbb E aa^{\mathsf T}\preceq2000^2 I .       \tag{5}
~~~

Indeed take the compact convex set of probability laws with the first constraint. For each positive semidefinite $T$ of trace one the uniform law on one permitted representative per class in the lemma gives $\mathbb E a^{\mathsf T}Ta\le2000^2$. By the finite-dimensional minimax theorem for compact convex sets and the bilinear payoff, one law works for all $T$. Testing rank one gives (5).

Use the modular kernel at the stated prime and multiplier. Set $u=\ln\sqrt2$ and let $k_u$ be the codimension of a greatest-rank minimizer at $u$. The [last equal codimension estimate (5)](the-full-fitting-lattice-at-twice-the-minimum.md#an-integer-experiment-with-a-summable-relative-error) gives

~~~math
      \ln J\ge C_u+(0.65-u)k
            \ge nt_n+(u-t_n)k_u+(0.65-u)k.                          \tag{6}
~~~

In particular $J$ grows faster than every power of $n$, uniformly in the input. This follows at once when $t_n$ has a positive limit. Otherwise the [cube root bound](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#a-bound-with-the-actual-error-in-the-minimum) gives $1\le D_n\ll nt_n^{4/3}$, so $nt_n\gg n^{1/4}$.

Independently for each class of positive probability $p_c$ under (5), select it with probability $Jp_c$ and then draw one row conditionally in it. The expected count is $J$ with variance at most $J$, and the expected sum of outer products is at most $2000^2 J I$. Each entry of this sum has variance at most $32^4 J$ by independence. By Chebyshev and a union bound there is a choice with $m\ge0.99J$ and entrywise deviation from the expected matrix at most $J/n$. Indeed the failure probability is $O(n^4/J)$. The operator norm deviation is at most $J$, giving (1). If $k=0$ there are exactly $J$ classes, so all are selected. For $k>0$ we absorb the factor $0.99$ into $\exp(0.65k)$. As $k_u\ge k$ by comparing the two objectives and $t_n<0.17$ eventually, this proves

~~~math
 \boxed{\displaystyle
    \ln K_n(p,x)\ge nt_n+(u-t_n)k_u+(0.63-u)k
                           \ge nt_n+0.46 k .}                         \tag{7}
~~~

## The matching upper estimate

Take the reduction of a nontorsion root of the chosen minimizer at a prime of bit length $n^2$ and order at least $n^2$, as in the [upper estimate (6)](the-full-fitting-lattice-at-twice-the-minimum.md#an-integer-experiment-with-a-summable-relative-error). The whole fitting lattice $N$ is in the modular kernel, has rank $n-D_n$ and log covolume $(n-D_n)t_n$. It is saturated in $\mathbb Z^n$ by monic division. Project off its span by $P$. The projected integer lattice has covolume $1/\det N$ by completion of a basis, and all rows of any matrix counted in (1) have distinct projections.

Take a uniform random row and project it. Its second moment is at most $3000^2 D_n$ by (1). Add independent uniform noise in the centered Voronoi cell of the projected lattice. Its second moment is at most $D_n/12$ by [projection of a uniform cube](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side). Indeed this projection is uniform modulo the projected lattice, and choosing a closest representative only decreases the norm. By disjointness of cell interiors the differential entropy of the result is $\ln m-\ln\det N$. Comparing to the Gaussian of the same second moment per coordinate gives

~~~math
            \ln m\le(n-D_n)t_n+
                  \tfrac{D_n}2\ln(2\pi e(3000^2+1/12)).
~~~

This proves (2).

## Growth on adding more copies at the same input

For all sufficiently large $n$ and **every** input, put $S=S_n(x)$. For $b\ge63$ an integer we have

~~~math
 \boxed{\displaystyle
  \ln\frac{|bS|}{|63S|}
       \le k\ln\frac{b+1}{8}
       \le \frac{\ln K_n(p,x)-nt_n}{0.46}\ln\frac{b+1}{8}.}          \tag{8}
~~~

In fact the image of the centered cube of side $b+1$ in $\mathbb R^n/\Lambda$ has volume exactly $|bS|$ by partition into translates of a unit cube. Its projection in $F/\Gamma$ has volume at least $|bS|/\det M$. Conversely every point in the projected image of the cube of side eight has a lift of sup norm at most four. By (4) its whole fiber is covered by the cube of side 64. Finally, the quotient volume of a dilated projected cube grows at most as the $`k`$th power of the dilation factor. Indeed for a symmetric convex body $Z\subset F$ with interior, the volume of its image modulo $\Gamma$ equals the volume of $Z$ intersected with a region of closest representatives for the norm with unit ball $Z$. Break ties by lexicographic order of the representatives in fixed coordinates. This region is star shaped about zero by the triangle inequality and translation invariance of tie breaking. Intersecting its contraction by a factor at most one with $Z$ can only decrease volume. This proves the first inequality of (8) by taking $Z$ to be the projection of the cube of side eight. The second follows from (7).

In particular at a minimizing input for $K_n$ we have $\ln(|126S|/|63S|)\ll D_n$. This controls ordinary sumset growth even though the minimizing input was selected with a matrix constraint.

## Transfer of the series on dyadic scales

Use the notation of the [comparison at consecutive widths (3)–(5)](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#the-cost-of-changing-the-minimizer). Put $R_n=1-t_{n+1}/t_n$ and let $p_n$ be the log length of the next orthogonalized shift of the minimizer at $n$. There

~~~math
 B_n=\frac{1-p_n/t_n}{n-D_n+1},\qquad B_n\le R_n\le(1+O(1/n))B_{n+1}.
~~~

Thus on $n\le i<2n$ we have $R_n\ll R_i$ by iteration. The [first shifts estimate](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#summable-dimension-terms) gives $D_n/n\ll t_n-p_n$, so

~~~math
             \frac{D_n}{nt_n}\ll nR_n
                        \ll\ln(t_n/t_{2n}).                         \tag{9}
~~~

If $t_n\to0$, $t_n-p_n\sim t_n-\ln M(G_n)$ at each minimizer $G_n$. Thus the [cube root estimate](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#a-bound-with-the-actual-error-in-the-minimum) inserts the factor $t_n^{1/3}/L_n$ on the right of (9).

For the error at the **other** endpoint we need a bound in terms of the preceding interval. This requires a separate comparison when a new minimizing polynomial enters.

Write $e_n=\ln(w_n/t_n)$. By (2) and (9),

~~~math
   0\le e_n\ll d_t(n),\qquad
   e_n\ll \theta_n d_t(n)\ \text{ if }t_n\to0,\qquad
                    \theta_n=t_n^{1/3}/L_n.                          \tag{10}
~~~

The exact single-interval identity is
$d_w(n)=d_t(n)+e_n-e_{2n}$. The error in (10) at $2n$ involves $d_t(2n)$, and (9) gives no upper bound on that next drop in terms of $d_t(n)$.

Nevertheless, if $t_n\to0$, test the polynomial $G_n$ again at $2n$ by taking a reduction at bit length $(2n)^2$. The upper estimate by projection still applies, with the same dimension $D_n$. The next $n$ shifts add at most $np_n$ to the log covolume by concavity. Therefore

~~~math
   w_{2n}\le\frac{(n-D_n)t_n+np_n+O(D_n)}{2n}
               \le t_n-\big(\tfrac12-O(\theta_n)\big)(t_n-p_n)
               \lt w_n
~~~

eventually. Strictness uses $t_n-p_n\gg D_n/n>0$. In particular $d_w(n)\gg1/n$ eventually in this case.

Since $R_n=O(1/n)$, $d_t(n)=O(1)$, and (10) ensures convergence in the definition of $A_z$. The absolute difference between the two series in (3) is at most a constant times

~~~math
          \theta_n(1-r)\sum_{i\ge0}r^i
            \big(d_t(2^in)+d_t(2^{i+1}n)\big)
          \le (1+1/r)\theta_n A_t(n,r).
~~~

Here $\theta_n$ is nonincreasing. This proves (3). For $r=1/2$ and the finite truncation, the one additional drop on the right has weighted size $O(n^{-2})$, whereas $d_t(n)\gg1/n$ by (9). This proves the finite version as well.

## A positive series and the missing bound

For every sufficiently large $N$, unconditionally,

~~~math
       \sum_{i\ge0} e_{2^i N}<\infty,\qquad
       \sum_{i\ge0}|d_w(2^i N)-d_t(2^i N)|<\infty .                  \tag{11}
~~~

If $t_n$ has positive limit then $\sum_i d_t(2^i N)$ converges by telescoping, giving both statements by (10). If $t_n\to0$ then (10) gives the more precise estimate

~~~math
       \sum_{i\ge0} e_{2^i N}
          \ll \sum_{i\ge0}\frac{t_{2^iN}^{1/3}-t_{2^{i+1}N}^{1/3}}{L_N}
          \le \frac{t_N^{1/3}}{L_N}.
~~~

Here $1-e^{-u/3}\gg u$ for the bounded nonnegative drops $u=d_t(2^iN)$. The second assertion follows by subtraction. Thus the difference of the generating functions of the drops extends continuously to the **whole closed unit disk** by absolute convergence.

Take $n=2^iN$, $D_i^+=\max(0,d_w(n))$. A purely finite counting expression for the coefficient is

~~~math
             D_i^+=\left(\ln\frac{2\ln K_n}{\ln K_{2n}}\right)_+ .
~~~

The following statements are equivalent.

* There is an absolute positive exponential rate for ordinary binary subset sums, at all sufficiently large primes with width the prime bit length and multiplier order at least that width.
* $\sum_i D_i^+<\infty$.
* $\sum_i D_i^+ r^i$ stays bounded as $r\uparrow1$.

Indeed the first is equivalent to $\inf t_n>0$ by the [ordinary binary comparison](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#passing-to-ordinary-subset-counts). Apply (11), nonnegativity and telescoping for $d_t$. The final equivalence follows by monotone convergence. In particular no Tauberian hypothesis about cancellation is needed.

At the same widths choose minimizing inputs for $K_n$ and write $S^{(i)}$ for their ordinary binary supports. By (8), (2), and (9) with its improvement when $t_n\to0$, the estimates proving (11) already give

~~~math
  \boxed{\displaystyle
    \sum_{i\ge0}\frac{\ln(|126 S^{(i)}|/|63 S^{(i)}|)}{\ln K_{2^iN}}
                   <\infty .}                                       \tag{12}
~~~

This proves summability for doubling the number of copies at a fixed width. Proving the bound on $D_i^+$ requires controlling the loss when doubling the **length**. We have no estimate of that loss by (12) plus a summable error.
