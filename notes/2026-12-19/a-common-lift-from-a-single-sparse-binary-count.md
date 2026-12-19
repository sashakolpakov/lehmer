# A common lift from a single sparse binary count

A low count on even one selection of sites controls all selections at the same prime. We give an absolute cutoff and an error that decreases faster than every power of the rate. An overlap of the selected sites can absorb the whole error. The starting selection needs no lower density bound.

## Statement

Let $n=\lceil\log_2 p\rceil$ at an odd prime $p$, and $y\in\mathbb F_p^\times$ have order at least $n$. For a finite set of sites $J$ use

~~~math
                 S_J(y)=\ln\#\left\{\sum_{j\in J}b_j y^j:
                                             b_j\in\{0,1\}\right\}.
~~~

Suppose some nonempty $I\subseteq[0,n)\cap\mathbb Z$ of size $m$ satisfies $\rho=S_I(y)/m\le u=(\ln2)/68$. There exists a nontorsion algebraic unit $\beta$ reducing to $y$, of degree $d\le n/20$, and a real $t\ge9$ such that, writing $H=\ln M(\beta)$,

~~~math
 \begin{gathered}
      H<\tfrac12\ln(49/48),\qquad t\gg\frac{\ln(1/\rho)}{\rho},
      \\ 0\le S_J(\beta)-S_J(y)\le \epsilon |J|,
                    \qquad \epsilon=40t e^{-2t}<0.000006              \tag{1}
 \end{gathered}
~~~

for **every** $J\subseteq[0,n)\cap\mathbb Z$. For every nonempty such $J$,

~~~math
 \boxed{\displaystyle
         S_J(y)\ \ge\ |J|(H-\epsilon)+0.39 .}                       \tag{2}
~~~

In fact one can replace $0.39$ by the following larger gain. For an integer $v\ge1$ define

~~~math
        U_v=J\cap\bigcup_{j\ge1}(J-jv),\qquad
        r_v=\max_{a\in\mathbb Z}|U_v\cap[a,a+d)|.
~~~

For $|J|\ge2$ one may use the maximum over $v$ of

~~~math
                      r_v\ln(3/2)-H|U_v| .                          \tag{3}
~~~

For example an interval of at least $2d$ sites has gain at least $0.39d$ by choosing $v=|J|-d$. The same conclusion with $d$ replaced by $r$ holds whenever some nonempty $U_v$ has size $r$ and fits in $d$ consecutive sites.

In particular as $\rho\to0$ the rate of the original mask satisfies

~~~math
           \rho\ge H_{\lfloor n/20\rfloor}+\frac{0.39}{m}
                         -\exp(-c\ln(1/\rho)/\rho)                   \tag{4}
~~~

for an absolute $c>0$, where $H_j$ is the least log measure of a nontorsion unit of degree at most $j$. This concerns log support. The [absolute Fourier average estimate](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#statements-for-a-prime-cycle) controls a different, stronger statistic with a larger relative error. The estimate (4) does not give a positive gap at unbounded degree.

## Translating the mask before lifting

Let $C_s(J)$ be the least value of

~~~math
               \ln\det M+s(|J|-\mathop{\rm rank}M)
~~~

over sublattices of the integer kernel of evaluation at $y$ on $J$, with Euclidean covolume in the span. Use the greatest-rank minimizer $M_s(J)$ and write $D_s(J)$ for its codimension. Integer arguments denote initial intervals. The [twenty-two binary layers](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#twenty-two-binary-layers) use only the kernel and the decomposition of each digit, so apply without change on $I$. Thus

~~~math
                C_9(I)\le22 S_I(y)+10^{-5}m<0.225m .                \tag{5}
~~~

The cost is [increasing and submodular](the-probability-of-completing-a-binary-tail-to-a-prescribed-residue.md#the-contribution-of-the-earlier-bits). In the order of the first $w$ sites, each subset costs at least the sum of the full prefix increments on its sites, by diminishing increments. Intersect $[0,w)$ with the translates of $I$ meeting it. Each site is covered $m$ times, and there are at most $w+n-1$ translates. Their individual costs are bounded by $C_s(I)$ by shift invariance and monotonicity. Hence

~~~math
              C_s(w)\le(w+n-1) C_s(I)/m .
~~~

In particular $C_9(n)<0.45n$ and $C_9(2n)<0.675n$. We have $n\ge m\ge68$ since there are at least two readings. Thus $0.675n<\ln p$.

For the sharper estimate when $\rho$ is sufficiently small, set $a=\ln\sqrt2$. The [binary comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives $C_a(I)\le48 S_I(y)$, whence $b=C_a(n)/n\le96\rho$. The [slope estimate (7)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives $D_a(2n)\le 4nb/\ln(1/b)$. Take $t=\ln(1/b)/(16b)$. Testing this minimizer at $t$ gives

~~~math
               C_t(2n)\le 2nb+n/4<\ln p
~~~

by subadditivity on the two halves. Here $b>0$ since the full kernel has index $p$. For all other $\rho$ take $t=9$. With the cutoff for small $\rho$ fixed sufficiently low this proves the asserted bound on $t$.


## One factor for every selection

We recall the [minimizing span properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The lattice $M_t(n)$ contains the padded $M_9(I)$ and $M_9(n)$ by nesting. Its codimension is therefore at most $C_9(n)/9<n/20$. Every shift of $M_t(n)$ fitting in the doubled interval lies in $M_t(2n)$. This latter lattice is saturated in the ambient integers since its saturation index divides $p$ and is bounded by its determinant, which is less than $p$.

The primitive gcd of $M_t(n)$ vanishes at $y$. For the [shift argument](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#a-much-higher-threshold-on-all-classes), divide a basis by the gcd. Modulo a divided row of greatest degree $l$, the remaining divided rows generate the unit ideal over the rationals. Shifts by exponents below $l$ suffice to represent one modulo that row. Subtracting a multiple of that row requires shifts by at most $n$. A nonzero constant row is immediate. Multiply back by the gcd and use saturation in the doubled interval.

Choose a primitive irreducible factor $P$ vanishing at $y$. Its degree $d$ is at most the codimension of $M_t(n)$ by dimension of the space of multiples. All rows of $M_9(I)$ are divisible by $P$. Its rank $r$ exceeds $0.975m$ by (5). Put $H=\ln M(P)$. Then

~~~math
                  rH\le\ln\det M_9(I)<0.225m .
~~~

Indeed order an integral echelon basis by increasing highest position. Each orthogonal residual is divisible by $P$ over the reals. Its leading coefficient is unchanged from the original row, a nonzero multiple of the leading coefficient of $P$ by Gauss's lemma. The quotient thus has leading coefficient of magnitude at least one. The residual's coefficient norm is at least $M(P)$ by Parseval, Jensen and multiplicativity. It follows that $M(P)<2$, so both extreme coefficients have magnitude one since $P$ is not the variable.

A root of unity would have order at least $n$ by reduction. Padding these same rows with zeros to that order would give log determinant at least $r(\ln2)/3$ by the [cycle determinant bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle). This is impossible since $0.975(\ln2)/3>0.225$. Thus any root $\beta$ of $P$ is a nontorsion unit.

In each fiber at $y$ on sites $J$, subtract one fixed word and project off the span of $M_t(n)$. Equal projections imply equal readings at $\beta$. The projected kernel intersected with the projection of the $J$ coordinate space has rank at most $|J|$ and each rank-$`k`$ sublattice has determinant at least $e^{kt}$ by optimality. The differences have norm at most $\sqrt{|J|}$. The [Gaussian projection estimate](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#counting-the-exceptions-to-exact-lifting) gives log count at most

~~~math
             |J|\big(4\pi\mathrm e t e^{-2t}-\ln(1-e^{-2t})\big)
                           \le40|J|t e^{-2t}
~~~

for $t\ge9$. This proves the comparison in (1).

## Transferring the linear rate to arbitrary shapes

Suppose all ordinary intervals of length $w$ at $\beta$ have log support at least $wV$ for every $w$. Then every finite mask $J$ has log support at least $|J|V$. Indeed sample uniformly from the distinct readings on the first $w$ sites and take the lexicographically first representative of each. Its restriction to any subset is lexicographically first for its partial reading by replacement. Its entropy on that subset is therefore bounded by the log support there. It is also at least the sum on the subset of the conditional bit entropies given **all** preceding bits, by the chain rule. Cover by the translates of $J$ as in the cost argument. For $l=\max J-\min J$ we obtain

~~~math
                    |J|wV\le(w+l) S_J(\beta).
~~~

Let $w\to\infty$.

First take $V=I(H)$ from the [triangular Gaussian bound](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff). The function here is denoted by $I(h)$ independently of our selected set. At $h_0=\tfrac12\ln(49/48)$ it satisfies $I(h_0)>u+0.000028$ by the [numerical comparison](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#keeping-the-gain-from-overlapping-windows). But applying the preceding argument to our selected sites gives $I(H)\le\rho+\epsilon$. Monotonicity yields $H<h_0$. Thus we can take $V=H$ by the [binary volume bound](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums).

## Joining copies across all previous overlaps

Take consecutive translates $J,J+v,\ldots,J+(k-1)v$. On adding one more translate, its overlap with their union, after moving back, is contained in $U_v$ and equals $U_v$ once $k$ exceeds the diameter of $J$. Thus the final union of $k$ copies has size $k(|J|-|U_v|)+O_J(1)$.

At each sufficiently late step keep $r_v$ shared sites in a single interval of $d$ positions. Their powers are independent over the rationals. In counting pairs of readings on the old union and the incoming mask, use the [overlap splitting argument](bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#recovering-more-than-the-projection-error-by-overlap) on just those $r_v$ sites. Assign all other shared sites to the old union, fixing zero on the incoming side there. For each representative of a joined reading with bits $b$ on the selected sites, supply extra bits $a$ on them. Distribute each pair in either order. Independence gives $2^{d_H(a,b)}$ different pairs of readings for this $a$, where $d_H$ denotes Hamming distance. A pair together with $a$ recovers the joined reading by subtraction. Summing over $a$ gives a factor $3^{r_v}$ with multiplicity at most $2^{r_v}$. Hence the product of the two counts is at least $(3/2)^{r_v}$ times the joined count.

Apply the linear bound to the union, sum these log gains and divide by $k$. Letting $k$ tend to infinity gives

~~~math
                    S_J(\beta)\ge (|J|-|U_v|)H+r_v\ln(3/2).
~~~

This proves (3) after projection. For a nonsingleton choose $v$ equal to the diameter, giving one shared site and $\ln(3/2)-H>0.39$. A singleton has log count $\ln 2$. This proves (2) and (4).

For a mask with $m\epsilon<0.39$ the estimate already gives $\rho>H$. For larger masks the overlap in (3) can still absorb the error, but we do not know whether this holds for every shape.
