# Counting word growth at all integer ratios

Write $S_m(y)$ for the natural logarithm of the number of distinct binary sums on $1,y,\ldots,y^{m-1}$, and $\rho_m=S_m(y)/m$. We work either at a nontorsion algebraic unit or in the original prime field.

## A lower bound for the increase

**Theorem.** At a nontorsion algebraic unit put $\beta=y$. At an odd prime $p$, take $n=\lceil\log_2 p\rceil$ and $y\in\mathbb F_p^\times$ of order at least $n$. If $\rho_n$ is sufficiently small there is a single nontorsion algebraic unit $\beta$ reducing to $y$ for which the following holds. In both cases write $d=\deg\beta$ and $H=\ln M(\beta)$.

For every $m$ with $\rho_m$ sufficiently small and every integer $k\ge2$, imposing $km\le n$ in the prime case,

~~~math
 \boxed{\displaystyle
 S_{km}(y)-S_m(y)\ge \sum_{\lambda}\ln\!\left(\sum_{j=0}^{k-1}|\lambda|^{jm}\right)
                 -C d\rho_m^{1/6}.}                                  \tag{1}
~~~

Here $\lambda$ runs over all conjugates of $\beta$, counting the members of each complex pair separately. The constants are absolute. The error is independent of $k$. In particular, in the prime case the choice of $\beta$ precedes both widths.

In fact let $B_j(y)$ be the set of binary readings counted at length $j$. The same lower bound holds for

~~~math
       \ln\frac{|X+y^m B_{(k-1)m}(y)|}{|X|}
                \qquad(\varnothing\ne X\subseteq B_m(y)).
~~~

The hypothesis still uses the rate of the whole first word. Thus one can keep any collection of earlier values and allow free continuation.

The sum in (1) is at least $d\ln k$ by the arithmetic-geometric mean inequality and the unit norm. More precisely, with $r_\lambda=|\ln|\lambda||$ it equals

~~~math
      (k-1)mH+\sum_\lambda \ln\!\left(\sum_{j=0}^{k-1}
                                              e^{-jmr_\lambda}\right).
                                                                         \tag{2}
~~~

Thus the full measure contribution and the earlier log count can be retained together with $\ln k$ for each conjugate on the unit circle. Even at doubling we get a restriction. For every fixed $L\ge0$,

~~~math
 \#\{\lambda:mr_\lambda\le L\}
       \le\frac{S_{2m}(y)-S_m(y)-mH+Cd\rho_m^{1/6}}{\ln(1+e^{-L})}.
                                                                         \tag{3}
~~~

In particular if $\rho_m\to0$ and the increase at doubling is $mH+o(d)$, the fraction of conjugates within every such logarithmic range tends to zero. This excludes, for instance, Salem units of growing degree in that regime. The estimates allow $d=o(m)$ and do not give a uniform positive lower bound for $\rho_m$.

The argument uses the [energy method for binary rounding](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md) with the first word supplying an initial convex set. We apply a volume bound separately to **every level of the local count of the first word**. This keeps the actual cardinality of that word.

## A rounding step with almost the entire segment

For a bounded open convex set $K$ and a positive definite matrix $P$, use the convention that $K$ admits $P$ if a nonnegative unit vector $f\in H^1_0(K)$ in the $L^2$ norm satisfies

~~~math
          \int \nabla f\,\nabla f^{\mathsf T}\preceq P^{-1}.
~~~

For $0<\delta\le1/4$, suppose $K$ is centrally symmetric about zero, admits $P$, and $q=v^{\mathsf T}P^{-1}v\le\delta^2/10000$. Then there is another such symmetric bounded open convex set $K'$ admitting $P+\delta vv^{\mathsf T}$ with

~~~math
     K'+[-(1-\delta),1-\delta]v\subseteq(K+v)\cup(K-v).                \tag{4}
~~~

Here are the parameter changes in the [one-step proof](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#one-rounding-step). Take $R=2+\delta$, $R_0=2+\delta/2$. Write $`J_y=\{s\in(-R,R):y+sv\in K\}`$ and $`K_t=\{y:|J_y|>2t\}`$. Use $K'=K_{1+\delta/8}$. For every $|h|\le1-\delta$, the points $h-1,h+1$ split $(-R,R)$ into intervals of lengths at most two. Thus each $J_y$ of length greater than two contains at least one of these points, proving the inclusion.

Let $g$ be the $L^2$ normalization of the even function equal to one through radius $R_0$, linear down to zero from $R_0$ to $R$, and zero beyond. Then

~~~math
       \int (g')^2\le1/\delta,\qquad
       \int |s|g(s)^2\,ds\ge R_0/2,\qquad
       \int s^2g(s)^2\,ds\le9.
~~~

Indeed the unnormalized derivative has squared integral $4/\delta$, and the squared norm is at least four. The two tails only raise the mean absolute coordinate of the central uniform interval.

Rearrange $f(y+sv)g(s)$ symmetrically in $s$. By the [translation estimate](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#a-lift-and-the-energy-gained-by-translation), the integrated horizontal energy in direction $u$ is bounded by the minimum over $a$ of
$(u+av)^{\mathsf T}P^{-1}(u+av)+a^2/\delta$,
which is $u^{\mathsf T}(P+\delta vv^{\mathsf T})^{-1}u$. The [height estimate](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#height-retained-by-rearrangement) gives mean absolute height under the squared rearrangement at least

~~~math
       \int |s|g(s)^2\,ds-\sqrt q\int s^2g(s)^2\,ds
             \ge 1+\delta/4-9\delta/100>1+\delta/8.
~~~

Both estimates use only the product lift and the even decreasing profile on positive $s$. The [section selection](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#selecting-the-section) therefore applies. In detail, the sections $K_t$ are nested with the Minkowski inclusion under interpolation of $t$ because $J_y$ are intervals in a convex set. Their first Dirichlet eigenvalues for any positive definite quadratic form are increasing and convex in $t$. Jensen applied to the normalized horizontal slices bounds that eigenvalue at $1+\delta/8$ by the integrated energy for the form. The section is nonempty by the strict mean bound. The matrix criterion there gives the claimed admission.

## Rounding all later digits from the first word

Use a monic integral polynomial $F$ of degree $f\ge1$ with $|F(0)|=1$. Work in the real power basis modulo $F$, let $T$ be multiplication by the variable and $v_i=T^i v_0$ where $v_0$ is the element one. Write

~~~math
     Z_m=\sum_{i\lt m}[-1,1]v_i,\qquad
     A_m=\left\{\sum_{i\lt m} b_i v_i:b_i\in\{-1,1\}\right\},
     \qquad G_m=\sum_{i\lt m}v_iv_i^{\mathsf T},
~~~

with indices starting at zero. Changing signs to bits preserves cardinalities. Suppose $m\ge f$ and there is a real relation

~~~math
     v_{m-1}=\sum_{i\lt m-1}a_i v_i,\qquad
                     \sum_{i\lt m-1}a_i^2\le400\rho                       \tag{5}
~~~

for a sufficiently small $\rho>0$. Set $\delta=32\rho^{1/6}$ and $\epsilon=\delta^2$. In particular $\delta\le1/4$. For any $N>m$ we claim

~~~math
     (1-\delta)\sum_{i=m}^{N-1}[-1,1]v_i\subseteq
        \left\{\sum_{i=m}^{N-1}b_i v_i:b_i\in\{-1,1\}\right\}
                                      +\epsilon Z_m .                  \tag{6}
~~~

Start with $`K_m=\mathop{\mathrm{int}}(\epsilon Z_m)`$, which admits $P_m=\epsilon^2G_m/\pi^2$. For this take independent coordinates on $(-\epsilon,\epsilon)$ with density proportional to $\cos^2(\pi t/(2\epsilon))$, and push the product law forward by the matrix $V$ of the first $m$ columns. Its rank is $f$. The square root of the product density has derivative energy $`\pi^2\|b\|^2/(4\epsilon^2)`$ in direction $b$. For the pushed law the square root has derivative energy in direction $u=Vb$ at most this. Indeed the $L^2$ distance of square roots under translations contracts by Cauchy–Schwarz on the fibers, and one can take difference quotients. Minimize $`\|b\|^2`$ to get $u^{\mathsf T}G_m^{-1}u$. The square root vanishes outside $\epsilon Z_m$, hence belongs to $H^1_0(K_m)$ by shrinking and mollifying.

Apply (4) successively with $v_m,\ldots,v_{N-1}$. Before processing $v_i$, the matrix admitted is

~~~math
       P_i=P_m+\delta\sum_{j=m}^{i-1}v_jv_j^{\mathsf T}
                                  \succeq\epsilon^2 G_i/\pi^2.
~~~

Shift (5) by $i-m+1$. The minimum squared coefficient norm expressing $v_i$ by all the preceding columns is $v_i^{\mathsf T}G_i^{-1}v_i$, so

~~~math
       v_i^{\mathsf T}P_i^{-1}v_i
           \le 400\pi^2\rho/\epsilon^2\le\delta^2/10000 .
~~~

The last inequality uses $32^6>400\pi^2\cdot10000$. The final symmetric convex set contains zero. Unwinding the inclusions (4) from the last index back to the first proves (6).

## From the local counts to a product over roots

For any nonempty compact $E\subseteq\mathbb R^f$, invertible real $U$ with eigenvalues $\mu_i$ counted with multiplicity, and positive $c_j$,

~~~math
    \mathop{\mathrm{vol}}\!\left(\sum_{j=0}^{k-1} c_j U^j E\right)
       \ge \mathop{\mathrm{vol}}(E)
                       \prod_{i=1}^f\sum_{j=0}^{k-1}c_j |\mu_i|^j .    \tag{7}
~~~

This is the [triangular volume argument (6)](a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md#volume-growth-by-a-triangular-change-of-coordinates) with no convexity requirement on $E$. To justify this point, take the real Schur form, and replace each fiber along the first diagonal block by the centered closed ball of equal volume. Use a singleton for a nonempty null fiber and keep an empty fiber empty. The resulting set is compact. Indeed the projection is compact and the fiber volumes are upper semicontinuous, since the fibers near a base point lie in any open neighborhood of its compact fiber. Volume is preserved by Fubini.

If the first block is $J$ and its eigenvalues have modulus $r$, perform this replacement on both $E$ and the sum on the left. The latter replacement contains the corresponding sum of the replaced inputs with $J$ changed to $rI$ and all couplings in its block row set to zero. In fact each fixed list of complementary coordinates specifies the complementary output. The fiber there contains a translate of the sum of the chosen fibers transformed by $c_j J^j$. By Brunn–Minkowski its replacement radius is at least the sum of their replacement radii weighted by $c_j r^j$. Null fibers can contribute by one point. Repeat with the next block, since all earlier blocks are now uncoupled. For the resulting diagonal matrix with entries $|\mu_i|$ use the same point of the final replaced input in all summands. The volume of this linear image gives (7).

For $N=km$ define

~~~math
    u(x)=|A_m\cap(x+\delta Z_m)|,\qquad
    w(x)=|A_N\cap(x+(\delta+\epsilon) Z_m)|.
~~~

For positive integers $a$ put $`E_a=\{x:u(x)\ge a\}`$. These are compact subsets of $(1+\delta)Z_m$. By (6),

~~~math
    \{x:w(x)\ge a\}\supseteq E_a+(1-\delta)\sum_{j=1}^{k-1}T^{jm} Z_m
       \ \supseteq\ E_a+\frac{1-\delta}{1+\delta}
                                    \sum_{j=1}^{k-1}T^{jm} E_a.         \tag{8}
~~~

For the first inclusion, approximate the requested later contribution by one sign sum within $\epsilon Z_m$. Add this same sum to every earlier reading counted at the chosen point of $E_a$. All the resulting readings are distinct.

Apply (7) with $U=T^m$, $c_0=1$ and $c_j=(1-\delta)/(1+\delta)$ for $j\ge1$ to every nonempty level. Sum the volumes in (8), using $`\int u=|A_m|\delta^f\mathop{\mathrm{vol}}(Z_m)`$ and the corresponding formula for $w$. The eigenvalues of $T$ are the roots of $F$, with multiplicities. Since $\delta+\epsilon=\delta(1+\delta)$ this gives

~~~math
       \frac{|A_{km}|}{|A_m|}
          \ge \left(\frac{1-\delta}{(1+\delta)^2}\right)^f
                    \prod_{F(\lambda)=0}\sum_{j=0}^{k-1}|\lambda|^{jm}.
                                                                         \tag{9}
~~~

The log cost of the prefactor is at most $4f\delta$. All later segments were rounded in one application of (6), so this cost occurs only once. Replacing $A_m$ by any nonempty subset in $u$ and using just its continuations in $w$ leaves the argument unchanged. Indeed its values still lie in $Z_m$, and (6) uses only the earlier columns, independently of the subset. The corresponding statement for bits follows by the affine change from bits to signs.

## Obtaining the relation and working at the original prime

In width $w$ let $\Lambda_w$ be the integer kernel of evaluation at $y$. Use

~~~math
      C_s(w)=\min_{M\subseteq\Lambda_w}
                   \big(\ln\det M+s(w-\mathop{\mathrm{rank}}M)\big),
~~~

where the determinant is Euclidean covolume in the span. Write $M_s(w)$ for the greatest-rank minimizer and $D_s(w)$ for its codimension. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $C_{\ln\sqrt2}(w)\le48S_w(y)$.

Take $s=100\rho_m<\ln\sqrt2$. Then $M_s(m)$ is nonzero, since the zero trial costs $100S_m(y)$ and the minimum is at most $48S_m(y)$. It uses the last coordinate by [shift inclusion for minimizing spans](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Indeed if the last coordinate is unused the entire lattice can be shifted one place to the right and must still lie in the same minimizer, contradicting the greatest occupied index.

Let $b$ be the orthogonal projection of the last unit vector onto the span of $M_s(m)$. The rank-one orthogonal quotient by the kernel of the last coordinate has determinant at least $`1/\|b\|`$, as that coordinate has integral values. Comparison with the kernel gives determinant at most $e^s$. Hence $`b/\|b\|^2`$ has last coordinate one and squared norm at most $e^{2s}$. Whenever the rows of this minimizer are divisible by $F$, a nonzero row forces $f<m$ and the projection proves (5) with $\rho=\rho_m$, since $e^{200\rho_m}-1\le400\rho_m$ for small $\rho_m$. In the native case take $F$ to be the minimal polynomial of $y$. This proves (1) there by (9).

### One polynomial for all the shorter words

In the prime case put $r=\rho_n$ and start at threshold $s_0=\ln(1/r)$, assumed at least ten. Using the minimizer at $\ln\sqrt2$ as a trial and the nonnegativity of its log determinant gives

~~~math
           C_{s_0}(n)\le\frac{48s_0}{\ln\sqrt2}S_n(y)
                                \ll nr\ln(1/r).
~~~

In particular $D_{s_0}(n)\ll nr$. Follow the [threshold and width argument](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#adjusting-the-projection) with a smaller target error. At threshold $s=s_0$ increase the width from $n$ until $D_s(w)=D_s(w+1)=f$. This takes at most $D_{s_0}(n)$ steps, each costing at most $s$ by padding. Indeed, once the minimizer is nonzero the codimension cannot increase, by padding and shifting. At an equality test whether

~~~math
                  \epsilon_s=200ns e^{-2s}\le fr.                    \tag{10}
~~~

On failure double $s$ and increase the width from $w$ to the next equality. This costs at most $3sf$ and takes at most $f$ width steps, using the old $s,f$. The threshold change costs at most $sf$ and cannot increase the codimension. Thus by failure of (10) the total additional cost is at most

~~~math
           \frac{600n}{r}
               \sum_{s=s_0,2s_0,4s_0,\ldots}s^2 e^{-2s}
                            \ll nr\ln^2(1/r).
~~~

Likewise the total additional width is $O(nr\ln(1/r))$. At all times the cost is $o(n)<\ln p$, so full rank is impossible. Since $f\ge1$ the test eventually succeeds.

At the final equality the minimizing lattice consists of all fitting integral multiples of a primitive polynomial $F$ of degree $f$ with $F(0)\ne0$ and $F(y)=0$ in the prime field, by the [minimizing span argument](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#first-projection-and-the-dimension-bound). The cost below $\ln p$ ensures saturation. We have $1\le f\ll nr$ and $(w-f)\ln M(F)\le C_s(w)=o(n)$ by Jensen on the shifts. Thus $F$ can be taken monic with unit constant term. All the smaller-threshold minimizers used for (5) in widths $m\le n$ are contained after padding in this lattice by nesting. In particular their rows are divisible by the same $F$.

Choose a root $\beta$ of an irreducible factor vanishing at $y$. This unit cannot have finite order. Otherwise its order would be at least $n$ by reduction and the [cycle determinant bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would give log determinant at least $(n-D_{s_0}(n))(\ln2)/3$ for the initial minimizer at width $n$. Its rows are divisible by the factor, and its cost is $o(n)$, a contradiction.

For the sign sets in the real remainder space modulo $F$, at every $j\le n$ we have

~~~math
        S_j(y)\le\ln |A_j|\le S_j(y)+\epsilon_s .                    \tag{11}
~~~

For this comparison use binary representatives, which give the same cardinality as the signs in each space. Reduction gives the first inequality. In a single modular fiber subtract a fixed word and pad to width $w$. Different remainders give different projections off the minimizing span. The [Gaussian count of these projections (4)](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#how-many-remainders-can-one-residue-contain) applies since all differences have norm at most $2\sqrt n$, the projected kernel has all rank-$`\ell`$ subdeterminants at least $e^{s\ell}$ and $w\le2n$. It gives the second inequality.

### Keeping a single irreducible factor

Since $km\le n$, subadditivity and monotonicity give $r\le\lceil n/m\rceil S_m(y)/n\le2\rho_m$. Thus (9)–(11) yield (1) with the sum over all roots of $F$ and a loss at most $C f\rho_m^{1/6}$. Removing one copy of the minimal polynomial of $\beta$ leaves a monic polynomial with unit constant term. Its contribution to the sum is at least $(f-d)\ln k$ by the arithmetic-geometric mean inequality. For sufficiently small $\rho_m$ this pays the entire error $C(f-d)\rho_m^{1/6}$ on those roots, giving (1) as stated.

For the version with $X$, choose one binary word for each member of $X$ and use its remainder as an earlier value. These remainders are distinct by reduction. Every continuation lies in a modular fiber already bounded in (11), so the same single error $\epsilon_s$ suffices.
