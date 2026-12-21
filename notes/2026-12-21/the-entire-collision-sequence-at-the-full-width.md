# The entire collision sequence at the full width

## All orders on the same word

Let $k$ be sufficiently large and $N\ge1$. Fix a prime $p$ of bit length at least $kN$ and a multiplier $x$ of order at least $kN$. On binary polynomials starting with the constant position use the reading modulo $(T-x)^j$ over $\mathbb F_p$. Alternatively use the reading modulo $P^j$ over $\mathbb Z$, where $P$ is the monic minimal polynomial of a nontorsion algebraic unit. In each model let $B_j(m)$ be minus the natural logarithm of the probability of equal readings of two independent fair words of length $m$. Put

~~~math
               n=kN,\qquad u=B_1(N),\qquad t=u/N .
~~~

Assume a violation at one fewer ordinary collision,

~~~math
                     B_k(n)>(k^2-1)u .                                \tag{1}
~~~

**Theorem.** In the prime model there is a monic irreducible unit polynomial $P$ with nontorsion roots and a simple root at $x$ modulo $p$. In both models, writing $H=\ln M(P)$ for its log Mahler measure, we have $\deg P\ll u/k^2$, $NH\le u+O(u/k^2)$ and, simultaneously for $1\le j\le k$,

~~~math
 \boxed{\displaystyle
       j^2u+j(k-j)NH-O(u)\le B_j(n)\le jku+O(ju/k).}                  \tag{2}
~~~

The estimates use the original reading in each model. In particular the prime estimate requires no transfer to a different prime. The [earlier estimates](ordinary-constraints-from-all-the-intermediate-collision-orders.md) use lengths $jN$. Here we keep the full length $kN$ and include orders arbitrarily close to $k$.

There is also a simultaneous conclusion for **every additive quotient** $Y$ of the order-$`k`$ reading, including any list of linear combinations of its coordinates. For its integer relation lattice $\Lambda$ in width $n$ define

~~~math
 C_\lambda(\Lambda)=
      \min_{L\subseteq\Lambda}
         \big(\ln\det L+\lambda(n-\mathop{\mathrm{rank}} L)\big)
~~~

over sublattices, with Euclidean covolume in their spans and $\det 0=1$. Fix a sufficiently large absolute $\lambda$. Write $B(Y)$ for minus the log collision probability and $\mathsf H(Y)$ for Shannon entropy. Then

~~~math
       C_\lambda(\Lambda)-O(u)\le B(Y)\le\mathsf H(Y)
                                   \le C_\lambda(\Lambda).             \tag{3}
~~~

All constants are absolute. If the ordinary cost is already close to its measure term, separate control of shorter words follows. For $A\ge1$,

~~~math
 \boxed{\displaystyle
      u-NH\le A u/k^2
         \quad\Longrightarrow\quad
           B_j(m)=jm t+O(Au)
               \qquad(1\le j\le k,\ 0\le m\le n).}                    \tag{4}
~~~

These restrictions leave open whether (1) can occur for arbitrarily large $k$.

## One small auxiliary polynomial

Write $F_R(w)$ for the log volume of the fitting shifts of $R$ in width $w\ge\deg R$, and $H_R=\ln M(R)$. The increments of $F_R$ are nonincreasing by projection and shifting, and are at least $H_R$ by Jensen and Parseval on the orthogonalized shifts. We use the [collision bound](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group) that any relation lattice of log determinant $F$ and codimension $d$ gives a collision cost at most $F+d\ln2$.

By identical pairs $t< k\ln2/(k^2-1)$. The [signed estimate (1), (6)](the-quadratic-collision-exponent-to-within-one-integer.md#two-thresholds-after-projection) gives a monic unit polynomial $B$ vanishing in the ordinary reading, with

~~~math
        1\le b=\deg B\ll u/k^2,\qquad
        F_B(N)\le u+O(u/k^2),\qquad NH_B\le u+O(u/k^2).               \tag{5}
~~~

Indeed the larger degree in that proof is $O(u/k^2+N e^{-c/\sqrt t})=O(u/k^2)$ by (1). Its equation (6) gives the volume bound for the smaller polynomial $B$. The last inequality uses $(N-b)H_B\le F_B(N)$ and $b/N\ll t/k^2$. Thus $u\gg k^2$ and $N\gg k^3$.

The [power estimate (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) gives

~~~math
       F_{B^j}(jN)\le j^2(F_B(N)+b/2),\qquad
       F_{B^j}(n)\le jku+O(ju/k)\qquad(1\le j\le k).                 \tag{6}
~~~

For the second inequality multiply the first by $(kN-jb)/(jN-jb)$ using nonincreasing increments. Here the relative error from the width ratio is $O(b/N)$. Since $B^j$ is a relation at order $j$, this proves the upper bound of (2).

In the prime case $x$ is a simple root of $B$ modulo $p$. Otherwise $B^j$ at $j=\lceil k/2\rceil$ is an order-$`k`$ relation, and (6) gives a collision cost at most $(1/2+o(1))k^2u$, contradicting (1). Take the unique monic irreducible factor $P$ of $B$ vanishing at $x$ modulo $p$. It is nontorsion by the [cyclotomic exclusion for this ordinary polynomial](ordinary-constraints-from-all-the-intermediate-collision-orders.md#a-single-factor-at-the-given-multiplier). Indeed a cyclotomic order would be at least $kN$, whereas the fitting shifts of $B$ give log support $o(N)$ at that root. In the integer case $P\mid B$ by the definition of the reading. Thus in both cases (5) implies the assertions about $P$.

## Conditioning on any coarser reading

Let $M$ be the fitting lattice of $B^k$ at width $n$. It is saturated in $\mathbb Z^n$ by monic division and lies in $\Lambda$. Put $D=kb\ll u/k$ and let $\Pi$ be projection off its span. The lattice $\Gamma=\Pi\Lambda$ has rank at most $D$. Write $Z$ for the difference of the two words, conditioned on agreement of $Y$. By the [conditional covariance estimate (3)](the-entropy-of-the-intermediate-sum-in-a-binary-collision.md#conditioning-the-two-words), $Z$ has mean zero and covariance at most the identity. Moreover $\Pi Z$ has largest mass at zero. Indeed, conditioned further on each common reading, this is the difference of independent identically distributed vectors. Each such difference has the asserted property by Cauchy–Schwarz, and so does their mixture.

The event $\Pi Z=0$ means agreement modulo $M$ and implies agreement at order $k$. Thus

~~~math
  B_k(n)-B(Y)\le\mathsf H(\Pi Z)
             \le D+\ln\Theta(\Gamma),
  \qquad \Theta(\Gamma)=\sum_{v\in\Gamma}e^{-\|v\|^2}.
~~~

The entropy upper bound compares with the normalized Gaussian weights and uses $`\mathbb E\|\Pi Z\|^2\le D`$.

Choose a least determinant sublattice $G$ of $\Gamma$ allowing rank zero. It is primitive. Its dual in its span and the orthogonal quotient $\Gamma/G$ are weakly stable, meaning every sublattice has determinant at least one. For the quotient lift any sublattice back with $G$. For the dual use that any orthogonal quotient of $G$ has determinant at most one by testing its kernel. By the [weakly stable Gaussian bound and centering (2)–(3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) and Poisson summation,

~~~math
            \ln\Theta(\Gamma)
                 \le\ln\Theta(G)+\ln\Theta(\Gamma/G)
                 \le-\ln\det G+O(D).
~~~

Lift $G$ to $\Lambda$ with kernel $M$. The resulting trial lattice has log determinant $F_{B^k}(n)+\ln\det G$ and codimension at most $D$. Hence

~~~math
  B(Y)\ge C_\lambda(\Lambda)+B_k(n)-F_{B^k}(n)-O_\lambda(D)
         \ge C_\lambda(\Lambda)-O_\lambda(u)
~~~

by (1) and (6).

For the Shannon upper bound take any trial $L$ of codimension $d$ and saturate it to $L_0$ in $\mathbb Z^n$. Projecting off its span gives a lattice of determinant $1/\det L_0$ generated by the projections of coordinate vectors. Its covering radius is at most $\sqrt d/2$. Indeed take $d$ independent generators of norm at most one and round successively along their Gram–Schmidt directions in reverse order. Add to the projected word independent uniform noise on the centered Voronoi cell. The total covariance trace is at most $d/4+d/4=d/2$. Since translates of the cell are disjoint up to boundaries, the differential entropy bound by a Gaussian gives discrete entropy at most $\ln\det L_0+(d/2)\ln(\pi e)$ for the projected word. Given this projection there are at most $[L_0:L]$ possible values of $Y$. This also works at $d=0$ by omitting the projection bound. Minimize over $L$ to prove (3), using Jensen for $B(Y)\le\mathsf H(Y)$.

## A recurrence from the full width

Fix $1\le j<k$ and write $C(w)$ for the minimum defining $C_\lambda$ for the order-$`j`$ relations in width $w$. By (3) it suffices to prove

~~~math
                  C(n)\ge j^2u+j(k-j)NH-O(ju/k).                     \tag{7}
~~~

The case $j=k$ of (2) already follows from (1). For (7) assume

~~~math
                       C(n)\le j^2u+j(k-j)NH.
~~~

The right side is at most $jku(1+O(k^{-2}))$ by (5), and is strictly less than $n\ln2-\ln2$ for all sufficiently large $k$. Indeed $j\le k-1$, $ku/N\le(\ln2)/(1-k^{-2})$ and $N\gg k^3$.

The costs $C(w)$ are nondecreasing. Intersect a trial lattice with the hyperplane where the last coordinate vanishes. The determinant cannot increase since a nonzero projection on the last coordinate has spacing at least one, and the codimension does not increase either. Choose the greatest rank minimizer at each width. These minimizers are nested under both zero paddings, by the [variational contraction argument](the-quadratic-collision-exponent-to-within-one-integer.md#two-thresholds-after-projection). Both paddings preserve relations since $T$ is invertible in the reading. For $n/2\le w\le n$ the codimensions are at most $C(n)/\lambda\le 2jN/\lambda$ by integrality. The minimizers are nonzero and their ranks increase by at least one at each step since a nonzero span and its shift together have larger dimension. Thus their codimensions do not increase.

They are saturated in $\mathbb Z^w$. Indeed each is primitive within the relations by minimality. In the integer model the reading is torsion free. In the prime model the saturation index is a power of $p$, as the quotient of the saturation by the minimizer injects into a group of exponent $p$. The index is at most the determinant and $C(n)<\ln p$. In particular the codimensions are positive since the reading is nontrivial.

Take the last $w<n$ in the indicated interval where the codimensions stay equal from $w$ to $w+1$. Such a width exists by the codimension bound for large fixed $\lambda$. If the common codimension is $d$, then $n-w\le d+1$. By the [consecutive shift argument](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts), the minimizer at $w$ consists of $w-d$ consecutive shifts of a primitive integer polynomial. Indeed its span and its translate together gain exactly one dimension, so the translate of each vector vanishing at the last active site is in the span. In fact the shift of a vector nonzero there already accounts for the extra dimension. Shifting a nonzero polynomial of least degree and eliminating leading terms generates the span. Saturation and Gauss's lemma give the integral statement.

Remove any initial power of $T$ from this generator to obtain $A$ of degree $a\le d$. It is still an order-$`j`$ relation. The log determinant is the log volume of $w-d$ shifts of $A$, and is at least $(w-d)H_A$. If $H_A\ge\ln2$ this and $\lambda d$ would give $C(n)\ge n\ln2$, since $w-d\ge n-3d$. Thus its two nonzero end coefficients are units. Choose its sign to make it monic. It cannot be constant.

Extending the $w-d$ shifts to $n-a$ shifts costs $O(d)$, since $w-d\ge n-3d\ge n/2$ and the average log increment so far is at most $C(n)/(w-d)\le 2\ln2$. Consequently

~~~math
        a\le d\le 2jN/\lambda,\qquad
        F_A(n)+(\lambda-O(1))d\le C(n).
~~~

Set $`e=\max(0,j-\mathop{\mathrm{ord}}_P A)`$, where the order here is the multiplicity over the integers. Since $H_A\ge(j-e)H$, subtracting the last $(k-j)N$ increments gives

~~~math
       F_A(jN)+(\lambda-O(1))d
                  \le j^2u+e(k-j)NH.                                 \tag{8}
~~~

The integer reading already gives $e=0$. In the prime reading the next two steps control exactly this potential loss of multiplicity.

## Testing the product at order k

We use the [density formula (2)](a-saving-for-products-of-two-different-recurrences.md#comparing-the-two-optimizing-densities). On the circle in turns let $V(y)=-\ln|2\sin(\pi y)|$, with pairing $`[v,w]=\int(V*v)w`$ and $`\|v\|_V^2=[v,v]`$. For a monic unit polynomial $R$ of degree $r$, let $\mu_R$ be the sum of the Poisson probabilities at its root arguments with radii $\exp(-|\ln|z||)$ for the respective roots $z$, using point masses at radius one. At a cap $m$ sufficiently large compared with $r$, the formula gives an optimizing density $\nu_R$ and $h_R\ge0$ with mean $\bar h_R$, satisfying

~~~math
 \begin{aligned}
  \mathcal L_R
    &=\max_{0\le v\le m,\ \int v=r}
        ([\mu_R,v]-\tfrac12\|v\|_V^2)
      =(m-r)\bar h_R+\tfrac12\|\nu_R\|_V^2,
  \\ V*(\mu_R-\nu_R)&=h_R-\bar h_R,
  \\ 0&\le (m-r)H_R+\mathcal L_R-F_R(m)\le r/2 .
 \end{aligned}                                                       \tag{9}
~~~

Use $A,B$ at caps $jN,N$ respectively. Then $H_A+\bar h_A\ll1$ and $H_B+\bar h_B\ll t$ by (5) and $F_A(jN)\le C(n)\le 2jN$. The implicit constants here and in the product estimate below do not grow with the fixed $\lambda$ once it is sufficiently large.

Put $Q=A B^{k-j}$, an order-$`k`$ relation. Write $\theta=j/k$, $\bar d=\theta a/j+(1-\theta)b$ and $v=\nu_Q/k$ at cap $kN$, so that $v$ has mass $\bar d$ and cap $N$. All three degree fractions are small enough for (9). For $R=A,B$ put $s=j,1$ respectively. Expanding the square and using $\int h_R sv\le sN\bar h_R$ gives

~~~math
  [\mu_R/s,v]-\tfrac12\|v\|_V^2
       \le \mathcal L_R/s^2-\tfrac12\|v-\nu_R/s\|_V^2
                           +(r/s-\bar d)\bar h_R/s .
~~~

Average with weights $\theta,1-\theta$ and add the log measure terms. The left side before adding these terms is $\mathcal L_Q/k^2$. By (9) and the weighted variance identity,

~~~math
 \begin{aligned}
  \frac{F_Q(kN)}{k^2}
   &\le \theta\frac{F_A(jN)+a/2}{j^2}
               +(1-\theta)(F_B(N)+b/2)
   \\ &\quad-\frac{\theta(1-\theta)}{2j^2}
                                  \|\nu_A-j\nu_B\|_V^2
   \\ &\quad+\theta(1-\theta)(a/j-b)
      \left(\frac{H_A+\bar h_A}{j}-H_B-\bar h_B\right).
 \end{aligned}
~~~

By (1), the left side exceeds $u-(u+(a+(k-j)b)\ln2)/k^2$. Multiply by $kj$. The last term on the right then costs $O(a+jb)$ since $jt\le1$. Substituting (5) yields

~~~math
       j^2u+\frac{k-j}{2k}\|\nu_A-j\nu_B\|_V^2
                     \le F_A(jN)+O(d+ju/k).                         \tag{10}
~~~

In particular, if $e=0$, using (10) in $C(n)\ge F_A(n)+(\lambda-O(1))d$ and retaining $(k-j)NjH$ from the final increments proves (7). Choose $\lambda$ sufficiently large to absorb the absolute multiples of $d$ here and in (8).

## Paying for a missing multiplicity at the prime

Suppose $e\ge1$. Combining (8) and (10) now gives

~~~math
 \begin{aligned}
       d &\ll ju/k+e(k-j)u,
       \\ \|\nu_A-j\nu_B\|_V^2
         &\ll \frac{k}{k-j}\big(ju/k+e(k-j)u\big)
          \ll e k u .
 \end{aligned}                                                        \tag{11}
~~~

Here $j\nu_B$ is the optimizer for $B^j$ at cap $jN$ by scaling (9), with mean correction $j\bar h_B=O(1)$.

Cancel the monic gcd of $A,B^j$. Both remainders have a root of multiplicity at least $e$ at $x$ modulo $p$, since $B$ has a simple root there and the only factor of $B$ vanishing there is $P$. Thus the Sylvester matrix has nullity at least $e$ modulo $p$, so the absolute resultant is divisible by $p^e$ by integer Smith form. It is nonzero by cancellation.

For the upper bound order the original pair as $D_1,D_2$ so the remainders $I_1,I_2$ have degrees $d_1\ge d_2$. These degrees are at most $d+jb\ll eku$ and the log measures of the remainders are bounded. Apply (9) to $I_1$ with a separate cap $(C+1)d_1$ for a large fixed integer $C$. Write $\rho$ for its optimizer, $\delta$ for the mean correction and $\mathcal L$ for the value. Then $C d_1\delta\le\mathcal L$. By the [folded resultant bound (4)](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#a-volume-estimate-with-all-the-extra-factors-present) and the pointwise potential inequality $`V*\rho\le V*\mu_{I_1}+\delta`$,

~~~math
       [\mu_{I_2},\rho]
         \le O(d_1)+d_2\delta-\ln|\mathop{\mathrm{Res}}(I_1,I_2)|.
~~~

Also $\mu_{I_1}-\mu_{I_2}=\mu_{D_1}-\mu_{D_2}$. Replacing these last two measures by their optimizing densities when testing against $\rho$ costs $O(d_1)$ from above, since $\rho$ has cap $(C+1)d_1$, mass $d_1$ and both mean corrections are bounded. Thus

~~~math
 \begin{aligned}
   \ln|\mathop{\mathrm{Res}}(I_1,I_2)|+(1-1/C)\mathcal L
    &\le [\nu_{D_1}-\nu_{D_2},\rho]-\tfrac12\|\rho\|_V^2+O(d_1)
    \\ &\le \tfrac12\|\nu_A-j\nu_B\|_V^2+O(d_1)\ll eku .
 \end{aligned}
~~~

This contradicts the lower bound $e\ln p$ since $ku/\ln p\ll t\ll1/k$. The factor $e$ is needed on both sides. We have proved (7), hence (2).

## Every order at shorter lengths when the ordinary excess is small

Assume the extra hypothesis of (4). Put $E_B(s)=F_B(s+b)-sH_B$. Since $H_B\ge H$ and $b\ll u/k^2$, (5) implies

~~~math
                     E_B(N-b)\ll Au/k^2 .
~~~

The [comparison across widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives the same bound up to $s=kN$, since $(N-b)/b\gg k^3$ and $E_B$ is nondecreasing. More explicitly, the increase from $N-b$ up to $kN$ is at most

~~~math
              O\left(b+\frac{1+\ln k}{\ln((N-b)/b)}
                                      (E_B(N-b)+b)\right).
~~~

At any $jb<m\le n$, apply the power estimate used in (6) with $\lceil(m-jb)/j\rceil$ shifts of $B$ and $m-jb$ shifts of $B^j$. It gives

~~~math
     B_j(m)\le F_{B^j}(m)+jb\ln2
             \le jm H_B+O(Aj^2u/k^2)
             \le jm t+O(Au).
~~~

Here rounding costs at most $j^2 H_B\ll j^2u/k^2$ since $N\gg k^3$. For $m\le jb$ the identical-pair bound suffices. Finally (2) gives $B_j(n)\ge jnt-O(Au)$. Splitting the word at $m$ and requiring each piece to agree gives $B_j(n)\le B_j(m)+B_j(n-m)$. The upper bound just proved on the second piece yields (4).
