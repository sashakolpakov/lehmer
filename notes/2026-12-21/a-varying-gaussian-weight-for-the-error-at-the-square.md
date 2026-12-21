# A varying Gaussian weight for the error at the square

## The finite estimate

Use two independent fair binary words at each length, starting at degree zero. At a prime of bit length at least $N$, and a multiplier $x$ of order at least $N$, let $u$ be minus the natural log probability of agreeing at $x$ at length $N$. Let $`w_k`$ be the corresponding cost of agreeing modulo $(T-x)^k$ at length $kN$. Alternatively, over the integers use agreement modulo $P$ and $P^k$ for any monic unit polynomial $P$ having a nontorsion root. Write $t=u/N$.

**Theorem.** At every such input and for all sufficiently large $k$,

~~~math
       \boxed{\displaystyle
         w_k/u\le k^2+C\exp\left(-c\frac{k\ln\ln k}{\ln k}\right).}    \tag{1}
~~~

In the integer model, a strict violation $`w_k>k^2u`$ requires

~~~math
                   N/\deg P\gg
                      \exp\left(c\frac{k\ln\ln k}{\ln k}\right).
~~~

Here and below the constants are absolute. For small $t$ set

~~~math
     L=\ln(1/t),\qquad \lambda=\frac{\ln L}{L},\qquad
     \tau=\frac{t}{\lambda},\qquad J=\ln(1/\tau).
~~~

For $k\ge J$ we will obtain a monic unit polynomial of degree $b\ge1$, vanishing in the ordinary reading, with

~~~math
           w_k/k^2\le u-0.03b+CN e^{-c/\tau}.                         \tag{2}
~~~

This improves the error of order $\exp(-c\sqrt k)$ in the [previous estimate](the-quadratic-collision-exponent-to-within-one-integer.md) at the square. In particular the [exponential rate](an-abel-test-one-collision-below-the-square.md#the-rate-at-a-real-exponent) $`s_{k,0}`$ is at most the error term of (1), by its supremum formula and $t\le\ln2$. The sign at the square and the estimate at one fewer ordinary collision remain open.

We use a varying weight on the old coordinates when adding a new turn of a character. The weights follow the increments of a lattice minimum. When additional relations on **old** positions appear, they are imposed before inserting the new turn. The estimate below for this step keeps its Gaussian normalizing factor even if the number of new relations is very large.

## The lattice at each width

Let $`\Lambda_r`$ be the ordinary relation lattice on $r$ consecutive sites, identified in increasing order. This is independent of the initial position by invertibility. All lattice determinants are Euclidean covolumes in their spans, with determinant one in rank zero. For a monic unit polynomial $R$ use $`F_R(r)`$ for the log determinant of its fitting shifts in width $r$.

At threshold $\lambda$ minimize $`\ln\det M+\lambda(r-\mathop{\mathrm{rank}}\,M)`$ over sublattices of $`\Lambda_r`$, taking greatest rank at ties. We use the [first interval argument through (5)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-lattice-and-its-first-interval-of-shifts), with our choice of $\lambda$. It gives a monic unit polynomial $Q$ of degree $d$ vanishing in the ordinary reading, whose fitting lattices $`T_m,T_{m+1}`$ are the minimizers at those widths, with

~~~math
                 d\lt m\ll N\tau,\qquad d\ll Nt/\ln L .                  \tag{3}
~~~

Indeed the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group) bounds every cost through width $N$ at threshold $\ln\sqrt2$ by $48u$. For the smaller $\lambda$ the first width $\ell$ with nonzero minimizer therefore satisfies $(\ell-1)\lambda\le48u$. The active coordinate estimate and equal codimensions argument in the first interval proof use only small $\lambda$ and $\ell=o(N)$. They give $2\ell\le m\le(2+4\lambda)\ell$ and $d\le4\lambda\ell$. At this width $`F_Q(m)\le48u`$ and $`F_Q(m)\ge(d/2)\ln\lfloor m/d\rfloor`$ by disjoint consecutive power bases. Since $\ln(m/d)\gg\ln L$, this gives (3). Also

~~~math
   F_Q(r)-F_Q(r-1)\le\lambda\quad(r>m),
~~~

by padding at $m+1$ and the nonincreasing increments of the shift volume. Every orthogonal quotient of $`T_m`$ of rank $s$ has determinant at most $e^{\lambda s}$ by testing its kernel.

For $m\le r\le N$ and real $v$ use the **restricted** minimum

~~~math
    C_v(r)=\min_{T_r\subseteq M\subseteq\Lambda_r}
               \{\ln\det M+v(r-\mathop{\mathrm{rank}}\,M)\}.
~~~

Equivalently project off $`T_r`$, minimize at threshold $v$ in the projected lattice and add $`F_Q(r)`$. Write $`M_r`$ for the greatest rank minimizer at

~~~math
                        v=-J/2+C_0
~~~

where $`C_0>0`$ is a sufficiently large absolute constant fixed below. We always take $t$ small enough that $`v<-J/4`$. The [nesting argument after projection](the-quadratic-collision-exponent-to-within-one-integer.md#two-thresholds-after-projection) applies under padding at either end and under increasing the threshold. In particular $`M_m=T_m`$. All lifts for thresholds between $v$ and $3$ have log determinant at most

~~~math
                  48u+(J+3)d\ll N\tau.                               \tag{4}
~~~

Indeed the unrestricted minimizer at $\ln\sqrt2$ contains $`T_r`$ by nesting from $m$ and has codimension at most $d$. Use it as a trial. The lifts are primitive in the relations by minimality, hence saturated in $\mathbb Z^r$ by torsion freeness in the integer model. At a prime their saturation index divides $p$ and is smaller than $p$ by (4).

Put $`\delta_r=C_v(r)-C_v(r-1)`$ for $`m<r\le N`$. Then

~~~math
  0\le\delta_r\le\lambda,\qquad
  \delta_r\ \text{is nonincreasing},\qquad
  \sum_{r=m+1}^N\delta_r\ll N\tau .                                   \tag{5}
~~~

For the upper bound on each increment, pad $`M_{r-1}`$ and adjoin the last shift of $Q$. The log determinant increase is at most the corresponding increment for $Q$, and the codimension stays the same. For the lower bound, work in an ordering where the added coordinate is last, and put $`K_r=M_r\cap\mathbb Z^{r-1}`$. We have $`M_{r-1}\subseteq K_r`$, and $`M_r`$ is generated by $`K_r`$ and a vector with last entry one, by the end coefficients of $Q$. Project this generator off $`K_r`$, writing the result as $(z,1)$ of length $\mu$. Testing $`K_r`$ at the preceding width gives

~~~math
                   0\le\ln\mu\le\delta_r,\qquad
                         \|z\|^2\le3\delta_r .                        \tag{6}
~~~

The same argument works at either end with the coordinates reordered. Concavity follows by the determinant inequality for intersection and sum of the two minimizers on adjacent intervals of the same length. Indeed their intersection contains the fitting shifts on the overlap, and their sum contains all fitting shifts on the union. Their codimension terms add exactly and the product of determinants cannot increase by projection. Finally $`C_v(m)\ge vd`$ and (4) give the sum bound.

Let $`L_r`$ be the orthogonal quotient $`K_r/M_{r-1}`$. Every orthogonal quotient of $`L_r`$ of rank $s\ge1$ has determinant at most $e^{vs+\lambda}$. To see this take its kernel lifted to $U$ between $`M_{r-1}`$ and $`K_r`$. Adjoin the shift of $Q$ ending in the new coordinate with entry one. This gives a trial at width $r$ containing $`T_r`$, of determinant at most $e^\lambda\det U$ by projection off $`T_{r-1}`$. It has rank $s$ less than $`M_r`$. Hence

~~~math
      \frac{\det K_r}{\det U}
         =\frac{\det M_r}{\mu\det U}\le e^{vs+\lambda}.
~~~

It follows by duality that $`e^{v+\lambda}L_r^\vee`$ is weakly stable, meaning every sublattice has determinant at least one.

## A normalized integral and the cost of imposing old congruences

Fix $\beta=4\pi^2/5$. Give each site a weight $`q_i\ge1`$ and write $`|y|_q^2=\sum_i q_i y_i^2`$. The factor at site $i$ is either

~~~math
   \phi_i(y_i)=e^{-\beta q_i\mathop{\mathrm{dist}}(y_i,\mathbb Z)^2}
       \qquad\text{or}\qquad
   \phi_i(y_i)=\sum_{\ell\in\mathbb Z}e^{-\beta q_i(y_i-\ell)^2}.
~~~

For a saturated lattice $M$ put $`D=(\mathrm{span}\,M)^\perp`$ and $R=D\cap\mathbb Z^r$ in the appropriate width $r$. Normalize by

~~~math
     \mathcal R(M)=
      \frac{\int_{D/R}\prod_i\phi_i(y_i)\,dy}
           {\int_D e^{-\beta|y|_q^2}\,dy}.                             \tag{7}
~~~

The measures in numerator and denominator use the same Euclidean volume on $D$, so we may equally use the volume from the weighted metric in both. The torus $D/R$ is the annihilator of $M$ by saturation.

Suppose $M\subseteq K$ are saturated lattices in the same width. Let $`D'=(\mathrm{span}\,K)^\perp`$, and let $E$ be its complement inside $D$ for the **weighted** metric. Project $R$ to $E$ in that metric, obtaining a lattice $\Sigma$. For $\xi\in E$, integrate $`\prod\phi_i(y_i+\xi_i)`$ over $D'/(D'\cap R)$ with weighted volume, writing $f(\xi)$ for the result. This is $\Sigma$-periodic and even. Moreover $`e^{\beta|\xi|_q^2}f(\xi)`$ is convex. Indeed for every choice of integer translates on the summed sites, the other factors choose nearest integers. Multiplying by the exponential cancels the quadratic in $\xi$, leaving a supremum of exponentials of affine functions. Sums and integration preserve convexity. In particular, writing $`g(\xi)=e^{-\beta|\xi|_q^2}`$,

~~~math
                 f(\xi)\ge f(0)\max_{\ell\in\Sigma}g(\xi+\ell).
~~~

On a fundamental cell of $\Sigma$ the maximum is at least the sum of squares of the translates divided by their sum. Integrating this quotient and unfolding gives

~~~math
 \begin{aligned}
 \frac{\int_{E/\Sigma}\max_{\ell\in\Sigma}g(\xi+\ell)\,d\xi}
      {\int_E g(\xi)\,d\xi}
    &\ge\mathbb E\left[\frac{g(X)}{\sum_{\ell\in\Sigma}g(X+\ell)}\right]
    \\ &\ge\left(\sum_{\ell\in\Sigma} e^{-\beta|\ell|_q^2/4}\right)^{-2},
 \end{aligned}
~~~

where $X$ has density proportional to $g$. For the second inequality set $`S=\sqrt{\sum_{\ell}g(X+\ell)/g(X)}`$ and apply $\mathbb E S^{-2}\ge(\mathbb E S)^{-2}$. The expectation of $S$ is at most the sum of the expectations of $\sqrt{g(X+\ell)/g(X)}$, evaluated by completing squares.

In (7) the numerator for $M$ integrates $f$ over $E/\Sigma$ and the numerator for $K$ is $f(0)$. Indeed take a cell for $\Sigma$ and a cell for $D'\cap R$ in the complementary spaces. These form a fundamental region for $R$ by reducing the projection first. The Gaussian denominator factors over the same two spaces. Thus

~~~math
       \mathcal R(K)\le\mathcal R(M)
                 \left(\sum_{\ell\in\Sigma}e^{-\beta|\ell|_q^2/4}\right)^2 .
                                                                         \tag{8}
~~~

To compare metrics, ordinary orthogonal projection inside $D$ off $D'$ maps $\Sigma$ injectively into $(K/M)^\vee$, the dual of the ordinary orthogonal quotient. In fact on $E$ this map is an isomorphism of vector spaces. The image of the weighted projection of $z\in R$ equals the ordinary projection of $z$ and pairs integrally with the projection of $K$ off $M$. This also proves discreteness of $\Sigma$, which spans $E$ since $R$ spans $D$. The ordinary norm of the image is at most the weighted norm of the original vector.

Apply (8) with $`M=M_{r-1}`$ and $`K=K_r`$. By weak stability of $`e^{v+\lambda}L_r^\vee`$, the [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives

~~~math
      \big(\ln\mathcal R(K_r)-\ln\mathcal R(M_{r-1})\big)_+
          \ll (\mathop{\mathrm{rank}}\,L_r)\exp(-c e^{-2v-2\lambda})
          \ll (\mathop{\mathrm{rank}}\,L_r)e^{-c'/\tau}.                         \tag{9}
~~~

Here $c'$ can depend on the fixed $`C_0`$. This step controls all the old congruences with no dimensional loss outside the exponential error.

## Inserting the new sites

Fix a final width $N/2\le n\le N$. Choose an interval $I$ of $m$ sites uniformly inside $[0,n)$. Start with $I$, add all sites on its right in increasing order and then those on its left in decreasing order. Always use the minimizer on the current interval. For a small fixed $\gamma>0$, give sites of $I$ weight $`q_0=1+\gamma/\tau`$ and the summed factor of (7). At step $r>m$ the new site gets weight

~~~math
                     q(r)=1+\gamma\delta_r/\tau
~~~

and the nearest-integer factor. The weights are nonincreasing in this insertion order. For every fixed site $i$ its random weight satisfies

~~~math
                        \mathbb E_I q_i\le1+C\gamma                    \tag{10}
~~~

with an absolute constant. Indeed the expected excess from $I$ is at most $2m\gamma/(n\tau)$. At a right insertion step $r$ just one initial offset can give the site $i$, costing at most $`2\gamma\sum_r\delta_r/(n\tau)`$ in expectation over all such steps. On a left insertion the step is $r=n-i$ and at most $r-m$ offsets can give it. Now $`(r-m)\delta_r\le\sum_s\delta_s`$ by (5). This proves (10) by (3) and (5). Fix $\gamma$ so $`\beta\mathbb E_I q_i\le\pi^2`$.

Initially $`\mathcal R(T_m)=\sum_{\xi\in T_m^\vee}e^{-\beta q_0\|\xi\|^2}`$ by unfolding over integer translates and projecting onto the span of $`T_m`$. Indeed the orthogonal projections of $\mathbb Z^m$ there form $`T_m^\vee`$ by primitivity. The kernel of projection is the period lattice of (7). Thus $`\ln\mathcal R(T_m)\ll m e^{-c/\tau}`$ by weak stability of $`e^\lambda T_m^\vee`$.

At step $r$ impose $`K_r`$ first, using (9). In the real space $D'$ perpendicular to $`K_r`$ the new phase is the linear form $a(y)=-\langle z,y\rangle$ from (6). Its value is integral on $D'\cap\mathbb Z^{r-1}$ since the original generator is integral. The space and period lattice for $`M_r`$ are graphs over the old ones. Their common graph Jacobian cancels in (7). Write

~~~math
       U=\sup_{0\ne y\in D'}\frac{a(y)^2}{|y|_q^2}
             \le \frac{3\delta_r}{q(r)}\le 3\tau/\gamma ,
~~~

using zero if the space is zero. The denominator of (7) acquires the factor $(1+q(r)U)^{-1/2}$ after canceling the Jacobian. If $U=0$ there is no change in the ratio. Otherwise the numerator acquires a factor at most

~~~math
    \frac{\int_{-1/2}^{1/2}e^{-\beta(U^{-1}+q(r))s^2}\,ds}
         {\int_{-1/2}^{1/2}e^{-\beta U^{-1}s^2}\,ds}
       \le(1+q(r)U)^{-1/2}\exp(O(e^{-c/\tau})).
~~~

For the first inequality use the [one-dimensional comparison](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison). Move in the direction of least weighted norm with $a(y)=1$, of squared norm $U^{-1}$. On averaging over the zero fiber of the phase, the density multiplied by $e^{\beta U^{-1}s^2}$ is even and convex by the same argument as for (8). Its covariance with the decreasing new weight as a function of $`|s|`$ is nonpositive under the truncated Gaussian law. The second inequality follows by bounding the omitted tail of the denominator relative to the full Gaussian integral.

The ranks in (9) sum to at most $d$ because each is the decrease in codimension at that step. In particular for **every** initial interval,

~~~math
                          \ln\mathcal R(M_n)\ll N e^{-c/\tau}.          \tag{11}
~~~

## Returning to the binary integral

Let $C$ be the binary collision probability in width $n$, with $`D=(\mathrm{span}\,M_n)^\perp`$ of dimension $a$, and let $\Gamma$ be the orthogonal projection of $`\Lambda_n`$ to $D$. Write $`\Theta(\Gamma)=\sum_{\gamma'\in\Gamma} e^{-\|\gamma'\|^2}`$. We claim

~~~math
      \ln C\le -\ln\det M_n-\tfrac12 a\ln\pi+\ln\Theta(\Gamma)
                         +O(N e^{-c/\tau}).                           \tag{12}
~~~

The squared norm of the projection of each coordinate vector to $D$ is $O(\tau)$. Indeed the site is an endpoint of an interval of size $r=\lfloor n/2\rfloor$. The corresponding vector $(z,1)$ from (6) belongs after padding to the span of $`M_n`$, and $`\delta_r=O(\tau)`$ by (5). Thus the squared distance to this span is at most $`\|z\|^2\ll\tau`$.

Here are the details of applying the [slice comparison (2)–(4)](a-gaussian-upper-bound-on-each-slice-of-the-collision-integral.md#the-cost-of-a-single-projection) with the varying weights. That comparison uses only saturation for the initial slicing. For $`z'\in M_n^\vee`$ minimize

~~~math
     \pi^2\|y\|^2+\sum_i p(y_i),\qquad p(s)=\pi^4s^4/6,
~~~

on $(z'+D)\cap[-1/2,1/2]^n$, writing $`y_{z'}`$ for a minimizer when nonempty and $`A_{z'}`$ for the minimum, infinite on empty sets. By the cited comparison,

~~~math
        C\,\pi^{a/2}\det M_n/\Theta(\Gamma)
                                 \le\sum_{z'}e^{-A_{z'}} .
~~~

Indeed each slice of the character integral lies on a translate of the subgroup of $D$ pairing integrally with $\Gamma$. The bound $\cos^2(\pi s)\le e^{-\pi^2s^2-p(s)}$ on the centered interval and convexity leave a Gaussian around $`y_{z'}`$. Its integral on a translate is at most its centered value by Poisson summation.

Put $\eta=1/500$ and let $\rho$ be one for $`|s|<1/2-\eta`$, one half for $`1/2-\eta\le |s|\le1/2+\eta`$ and zero otherwise. It satisfies

~~~math
   \rho(s+v')\ge e^{-p(s)}
             \quad (|s|\le1/2,\ |v'|\le\eta),\qquad
   \sum_{\ell\in\mathbb Z}\rho(s-\ell)e^{-\beta q_i(s-\ell)^2}
                   \le e^{-\beta q_i\mathop{\mathrm{dist}}(s,\mathbb Z)^2}.
~~~

A Gaussian of density proportional to $`e^{-\beta|y|_q^2}`$ on $D$ has all coordinate variances $O(\tau)$ by the projection bound and $`q_i\ge1`$. The probability of the box $`\|y\|_\infty\le\eta`$ is at least $\exp(-O(N e^{-c/\tau}))$, by the [rounded coordinate argument (3)](a-gaussian-upper-bound-on-each-slice-of-the-collision-integral.md#enlarging-the-slices). For each feasible $z'$ pair opposite Gaussian displacements about $`y_{z'}`$ within this box. The geometric mean cancels the linear term. It follows that

~~~math
 \frac{\int_{z'+D}e^{-\beta|y|_q^2}\prod_{i\notin I}\rho(y_i)\,dy}
      {\int_D e^{-\beta|y|_q^2}\,dy}
  \ge \exp\left(-\beta|y_{z'}|_q^2-\sum_i p((y_{z'})_i)
                        -O(N e^{-c/\tau})\right).
~~~

Average over $I$ and use Jensen and (10). The right side averages to at least $`e^{-A_{z'}-O(N e^{-c/\tau})}`$. Summing the left sides over all $z'$ unfolds to a periodized integral on $D/(D\cap\mathbb Z^n)$. By the second inequality for $\rho$ this sum at each choice of $I$ is at most $`\mathcal R(M_n)`$. Applying (11) proves (12).

## Controlling the loss between the two thresholds

Use the last $`n<N`$ where the codimensions at thresholds $v,3$ both stay constant from $n$ to $n+1$. By the [last tie argument (3)–(4)](the-quadratic-collision-exponent-to-within-one-integer.md#two-thresholds-after-projection), the two minimizers there are the fitting lattices of monic unit polynomials $B\mid A\mid Q$, with $A$ at $v$ and $B$ at $3$. Both vanish in the ordinary reading. Put $a=\deg A$, $b=\deg B$, $\ell=a-b$. We have $1\le b\le a\le d$, and $N-n\le1+a+b\le3a$ since every step after the tie uses at least one remaining codimension. Thus $n\ge N/2$ and (12) applies. By (4) and nonincreasing increments of shift volumes,

~~~math
    F_A(n),F_B(n)\ll N\tau,\qquad
      F_A(N)-F_A(n),F_B(N)-F_B(n)\ll a\tau.
~~~

In $\Gamma$ from (12) let $K$ be the projection of the higher minimizer, of rank $\ell$. Write

~~~math
         E=\ln\det K-v\ell=F_B(n)-F_A(n)-v\ell\ge0,
~~~

where the inequality follows by optimality at $v$. To control the Gaussian error on $K$ we keep this slack. Split $K$ at the intermediate threshold $v'=-J/4$ into the projected intermediate minimizer $`K_1`$ and the orthogonal quotient $`K_2=K/K_1`$. These are primitive extensions by the nesting and saturation above. Testing the larger lattice at each of the first two thresholds gives

~~~math
       \ln\det K_1\ge v\,\mathop{\mathrm{rank}}\,K_1,\qquad
       \ln\det K_2\ge v'\,\mathop{\mathrm{rank}}\,K_2,\qquad
       \mathop{\mathrm{rank}}\,K_2\le E/(v'-v)\le 8E/J .
~~~

All orthogonal quotients of $`K_1`$ have determinant at most $e^{v'}$ per rank by optimality at $v'$, since one may keep the entire low minimizer when testing a kernel. The same holds for $`K_2`$ with $3$. The orthogonal quotient $\Gamma/K$ has sublattice determinants at least $e^3$ per rank. Thus by Poisson summation, centering on cosets, and the [weakly stable Gaussian bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice),

~~~math
 \begin{aligned}
   \ln\Theta(\Gamma)
       &\le\ln\Theta(K_1)+\ln\Theta(K_2)+\ln\Theta(\Gamma/K)
       \\ &\le\kappa\ell-\ln\det K+
             O(\ell e^{-c/\sqrt\tau})+C_1 E/J+0.001 b,
              \qquad \kappa=\tfrac12\ln\pi .
 \end{aligned}
~~~

Indeed on $`K_i`$ the remaining Gaussian after Poisson summation has exponent $`-\pi^2\|\xi\|^2`$ on its dual. The two log sums cost $O(\ell e^{-c e^{-2v'}})$ and $`O(\mathop{\mathrm{rank}}\,K_2)`$ respectively. For the last quotient the bound is $-b\ln(1-\exp(-e^6/(2\pi e)))$. Here $`C_1`$ is independent of $`C_0`$ for all sufficiently large $J$.

Since the collision cost cannot decrease on adding independent bits, (12) now gives

~~~math
    u\ge F_B(N)+(\kappa-0.001)b-C_1 E/J
                -O(a\tau+\ell e^{-c/\sqrt\tau}+N e^{-c/\tau}).        \tag{13}
~~~

## The sign of the degree terms

Choose a large absolute $`D_0>C_1+1`$ and $`i=\lceil kD_0/J\rceil`$. Since $k\ge J$, the fraction $\theta=i/k$ belongs to $`[D_0/J,(D_0+1)/J]`$. Apply the [mixed determinant estimate (1)](a-saving-for-products-of-two-different-recurrences.md#a-determinant-bound-at-the-same-total-width) with rate parameter $\tau$ to $A^i B^{k-i}$, followed by the [binary collision upper bound (1)](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group). The required degree and volume bounds hold by (3) and (4). They have absolute constants independent of $`C_0`$ once $J$ is large, since $`|v|\le J/2`$. We get

~~~math
 \begin{aligned}
  w_k/k^2
    &\le F_B(N)+\theta(F_A(N)-F_B(N))
      +\left(\tfrac12+\frac{\ln2}{k}\right)(b+\theta\ell)
          -\frac{\theta(1-\theta)}2\ell(J-O(1))
    \\ &\le F_B(N)+\left(\tfrac12+\frac{\ln2}{k}\right)b
           -\theta E
           +\theta\ell\left(-C_0+\frac{\theta J}{2}+O(1)\right)
           +O(a\tau).
 \end{aligned}
~~~

In fact $`F_A(N)-F_B(N)\le (J/2-C_0)\ell-E+O(a\tau)`$. Take $`C_0`$ large after $`D_0`$. The coefficient inside the parentheses multiplying $\theta\ell$ is then at most $-1$. Subtract (13). The term $-\theta E$ absorbs $`C_1E/J`$. The margin $\kappa-0.001-1/2-(\ln2)/k$ exceeds $0.05$ for sufficiently large $k$, and $\tau+e^{-c/\sqrt\tau}=o(1/J)$. Using $a=b+\ell$ proves (2).

For (1), identical words suffice at $t>1/k$. If $t\le1/k$ and $k\ge J$, use (2) and $\tau^{-1}\gg k\ln\ln k/\ln k$, absorbing $k^2/t$ into the exponential. If $`k<J`$, the [previous signed estimate (1)](the-quadratic-collision-exponent-to-within-one-integer.md#a-signed-bound-for-all-short-lengths) suffices because $1/\sqrt t\ge e^{k/2}$. Finally each of the two signed estimates saves an absolute constant times a degree at least $\deg P$ in the integer model, giving the asserted necessary length.
