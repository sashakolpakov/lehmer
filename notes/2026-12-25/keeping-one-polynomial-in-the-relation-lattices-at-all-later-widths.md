# Keeping one polynomial in the relation lattices at all later widths

## A constant factor for bounded multiplicity

Let $p>2^{n-1}$ be an odd prime and $x$ have order at least $n$ modulo $p$. Use

~~~math
       S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,
       \qquad
       r=\max\left\{|I|:\ I\subseteq[0,n)\cap\mathbb Z,
                  \ \left|\sum_{i\in I}\{0,x^i\}\right|=2^{|I|}\right\}.
~~~

Use the [multiplicity at a single short prefix](removing-roots-of-unity-by-following-the-multiplicities-under-squaring.md#a-bound-for-the-size-of-a-dissociated-set). Explicitly, at the first $\lceil C_0r\rceil$ positions minimize log covolume plus $\ln\sqrt2$ times codimension over sublattices of the integer relation lattice. In a tie take greatest rank. Write $m$ for the maximum multiplicity of a nontorsion root of the polynomial gcd of the rows. Use one if the prefix does not fit or there is no such root. The absolute constant $C_0$ is chosen sufficiently large.

**Theorem.** With absolute constants,

~~~math
                 \boxed{\displaystyle S\ll m^2r .}                  \tag{1}
~~~

In particular a squarefree nontorsion part gives $r\asymp S$, regardless of the number and multiplicities of cyclotomic factors. We also obtain $S\ll J^2r$ using the relative excess $J$ in the construction at **one** regular width below. This removes the entire dependence on the number of changes of width in the [previous bound (1)](removing-roots-of-unity-by-following-the-multiplicities-under-squaring.md#a-bound-for-the-size-of-a-dissociated-set).

## One polynomial suffices

More generally use a nonzero element $y$ of an abelian group with automorphism $\phi$ and the list $y,\phi y,\ldots,\phi^{n-1}y$. Define $S,r$ as above using this list. Suppose $F\in\mathbb Z[T]$ is monic of degree $d\ge1$, has unit constant coefficient and no root of unity, and satisfies $F(\phi)y=0$. Write $t_w(F)$ for the log Euclidean volume of its $w-d$ fitting coefficient shifts at width $w$. For **any** integer $w$ with

~~~math
                  32768r\le w\le n,\qquad 2d\le w ,
~~~

we prove

~~~math
                 \boxed{\displaystyle S\ll r+t_w(F).}               \tag{2}
~~~

The polynomial may be chosen just once. We do not need to estimate its shift volume at length $n$. The proof requires the shifts of $F$ in all subsequent lattice minimizations. At a width where codimension stabilizes, the resulting polynomial divides $F$. This ensures that every degree is counted by the estimate for nontorsion roots.

To deduce (1), assume $n\ge 4C_0r$, since otherwise $S\le n\ln2$ suffices. Write $B(i)$ for the ordinary minimum at price $u=\ln\sqrt2$ on the first $i$ sites. By [the prefix estimates (9)–(11)](removing-roots-of-unity-by-following-the-multiplicities-under-squaring.md#preparing-the-polynomial-at-the-prime), $B(i)\ll r\ln(\mathrm e i/r)$ for $i\ge r$. There is a width $w$ between $\lceil C_0r\rceil$ and $2\lceil C_0r\rceil$ where the ordinary codimension does not drop at the next step. Indeed the codimension is nonincreasing there and starts at most $B(\lceil C_0r\rceil)/u$, less than half the length of this interval for large $C_0$.

The cited construction at this $w$ gives a monic integral $F$ with unit constant coefficient, no torsion roots and $F(x)=0\bmod p$, satisfying

~~~math
          d\le 2B(w)/u\le w/2,\qquad
          t_w(F)\ll J^2 B(w)\ll J^2r,\qquad J\le m+1 .
~~~

Here $J$ is the maximum of one and $c_z/(c_z-b_z)$ over positions with $c_z>b_z$ in the [odd-order polynomial](removing-roots-of-unity-by-following-the-multiplicities-under-squaring.md#a-polynomial-with-only-odd-torsion-orders) used there. The original and arriving multiplicities are $b_z$ and $c_z=\sum_{a^2=z}b_a$. Apply (2) at this single width with $\phi$ multiplication by $x$.

## Optimization with required rows

For $i\ge w$ let $\Lambda_i$ be the integer relation lattice and $R_i$ the lattice spanned by the fitting shifts of $F$. Write

~~~math
 X_v(i)=\min_{R_i\subseteq A\subseteq\Lambda_i}
          \left(\ln\det A+v(i-\mathop{\mathrm{rank}}A)\right)
~~~

using covolumes in the spans, with the zero lattice of determinant one. Use the same definition for a diagonally scaled pair of lattices. The minimum exists by discreteness of the exterior powers in each rank. Denote the greatest-rank optimizer in the unscaled problem by $N_v(i)$. Define

~~~math
     h=\frac{t_w(F)}{w-d},\qquad v_0=u+h,\qquad
      s=u/2,\qquad X(i)=X_{v_0}(i),\qquad
      k(i)=i-\mathop{\mathrm{rank}}N_{v_0}(i).
~~~

In particular $k(i)\le d$. By the [binary lattice comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), the ordinary minimum at $u$ is at least $S/2$ at length $n$. Thus

~~~math
        S\le 2X(n),\qquad X(w)\le ud+wh\ll t_w(F).                   \tag{3}
~~~

For the last bound, $d\ll t_w(F)$ by the [two triangular minors](../2026-12-24/removing-torsion-by-minimizing-over-marked-divisors.md#a-divisor-at-one-odd-prime).

We record the required form of the [quotient comparison](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). At price $v$ an optimizer $A$ has $\det A/\det A_0\le e^{vj}$ for every sublattice $A_0$ of corank $j$ **containing the required rows**. Every extension of a greatest-rank optimizer by $j>0$ ranks has determinant ratio strictly greater than $e^{vj}$. Also the optimizer is primitive in its ambient relation lattice by saturation.

If a linear contraction maps $A$ into another relation lattice and the required source rows into the required target lattice, the image lies in the greatest-rank target optimizer at price at least $v$. Indeed intersect $A$ with the inverse image of that optimizer to get $A_0$. It contains the required rows. For positive rank drop $j$ the projected image would extend the target optimizer with volume ratio at most $\det A/\det A_0$ by contraction on the orthogonal quotient. Primitivity handles rank drop zero. This argument proves uniqueness and applies also when the source has no required rows. In particular the ordinary optimizer is contained in the constrained one at equal price, and both shifts by $1,T$ send $N_v(i)$ into $N_v(i+1)$.

## The last required row

Write $R_i=R_{i-1}+\mathbb Z\rho_i$ for $i>w$, where $\rho_i=e_i+b_i$ is the last shift of $F$ and $b_i$ is supported on the preceding sites. By orthogonalization the successive log lengths of the shifts are nonincreasing, since translating a previous approximation gives an admissible approximation at the next step. In particular

~~~math
   \ln\mathop{\mathrm{dist}}(\rho_i,\mathop{\mathrm{span}}R_{i-1})
            =t_i(F)-t_{i-1}(F)\le h .                               \tag{4}
~~~

Let $A=N_s(i)$ and $K=A\cap\mathbb R^{i-1}$, with zero padding. For any sublattice $K_0\subset K$ of corank $j\ge1$ containing $R_{i-1}$, the comparison lattice $K_0+\mathbb Z\rho_i$ contains $R_i$. The last coordinate quotient of $A$ has length at least one and $K$ has corank one. Therefore

~~~math
 \det K\le\det A\le e^{sj}\det(K_0+\mathbb Z\rho_i)
             \le e^{sj+h}\det K_0\le e^{v_0j}\det K_0 .              \tag{5}
~~~

It follows by the quotient comparison that for every invertible diagonal contraction $D$ on the first $i-1$ sites, $DK$ lies in the optimizer at $v_0$ for $DR_{i-1}\subseteq D\Lambda_{i-1}$. In that argument $K_0$ is the inverse-image intersection inside $K$, so it does contain $R_{i-1}$. The increase by $h$ in the price is paid on the initial block in (3). It will cancel at every extension.

## One set of weights for all widths

Set $M=8192r$. The [dual sampling estimate (2)](../2026-12-19/a-linear-error-on-the-initial-block-by-dual-sampling.md#a-weight-budget-from-sampling-a-dual-family) supplies nonnegative weights $a_j$ on the $n$ sites with sum at most $M$. For $i>M$ and $z$ perpendicular to the ordinary optimizer at $s$ on the first $i$ sites,

~~~math
                     z_i^2\le\sum_{j\lt i}a_j z_j^2 .
~~~

This applies in particular on $N_s(i)^\perp$ for $i\ge w$. For $w\le l<N\le n$ put $b=\lfloor l/2\rfloor$, $\Delta=M/b$ and $c_j=b^{-1}\sum_{t=0}^{b-1}a_{j-t}$, with zero padding. For $i>l$ delete the first $t$ coordinates of $z$ and apply the ordinary estimate at $i-t>M$. This is legitimate by the ordinary shift inclusions. Averaging gives

~~~math
       z_i^2\le\sum_{j\lt i}c_j z_j^2,\qquad 0\le c_j\le\Delta .
~~~

For every $0<\theta\le1$ we claim

~~~math
 X(N)\le X(l)+\tfrac12 k(l)\ln(1/\theta)
            +\tfrac12\Delta N\theta
            +\tfrac12\sum_{l/2\lt j\le N}a_j .                      \tag{6}
~~~

Here are the details with the required rows. Set $p_j=1$ up to $l$ and $p_j=\theta+c_j/\Delta$ thereafter. Let $D_i$ have diagonal $\sqrt{\theta/p_j}$ up to $i$. It is an invertible contraction. For $i\ge l$ take the minimum at price $v_0$ for the pair $D_iR_i\subseteq D_i\Lambda_i$ and add $\tfrac12\sum_{j\le i}\ln(p_j/\theta)$, calling the result $Y_i$. At $l$ this gives $X_{v_0+\frac12\ln(1/\theta)}(l)$, at most $X(l)+\tfrac12 k(l)\ln(1/\theta)$ by testing the old optimizer. At $N$ we have $Y_N\ge X(N)$ since every subspace volume contracts by a factor at least $\det D_N$ by the minors formula.

At $i>l$ the scaled optimizer on the preceding sites contains $D_{i-1}K$ by (5). If a unit vector $y'$ is perpendicular to that optimizer, put $x'=D_{i-1}y'$. Then $(x',-\langle x',b_i\rangle)$ is perpendicular to $N_s(i)$ since $A=K+\mathbb Z\rho_i$. The averaged inequality and $c_j\le\Delta p_j$ yield $|\langle x',b_i\rangle|^2\le\theta\Delta$. Thus adjoining $D_i\rho_i$ to the preceding optimizer gives an admissible lattice and increases rank by one with squared orthogonal length at most $\theta/p_i+\theta\Delta$. The same length bound holds if the preceding optimizer has full rank. The dimension penalty stays unchanged. Consequently

~~~math
       Y_i-Y_{i-1}\le\tfrac12\ln(1+\Delta p_i)
                          \le\tfrac12(\Delta\theta+c_i).
~~~

Each $a_j$ used in the sum of $c_i$ here has $j>l/2$ and total coefficient at most one. This proves (6).

## Summing the dimension penalties

Set $Q=r+t_w(F)$, so $r+d\ll Q$. First (6) at $l=w$ and $\theta=w/N$ gives the crude bound

~~~math
             X(N)\ll Q+d\ln(N/w)\quad(w\le N\le n).               \tag{7}
~~~

By the two shift inclusions and the highest degree argument, $k(i)$ is nonincreasing. Call $l$ regular if $k(l)=k(l+1)$. Then the [consecutive-width span argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives the span of all fitting multiples of a primitive integral $G$ of degree $k(l)$. Both endpoints are used since the span contains the shifts of $F$. In particular $G\mid F$, so after choosing the sign, $G$ is monic with unit constant term and has no torsion roots. The optimizer is contained in the integer lattice of fitting multiples of $G$ with the same rank. Hence $t_l(G)\le X(l)$, even if the containment is proper.

If $k(l)>0$ and $s_l=X(l)/l$ is sufficiently small, the [estimate for total nontorsion degree](../2026-12-24/the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part) gives

~~~math
                k(l)\ll X(l)\,s_l^{1/3}/\ln(1/s_l) .                 \tag{8}
~~~

Here $2k(l)\le 2d\le w\le l$. The inequality is automatic for $k(l)=0$.

Let $L_i=2^i A$ for a large absolute $A$, and $H=\max(w,Q)$. For each $i\ge0$ with $2H\exp(L_i)\le n$ choose a regular integer $l_i$ in $[H\exp(L_i),2H\exp(L_i))$. This is possible since there are at most $d$ strict drops. Since $d\le w/2$, we have $d\ln(H/w)\le Q/2$. Thus (7) gives $X(N)\ll Q$ throughout $w\le N\le 2H\exp(A)$ within the word. This handles the first chosen width or the whole problem if no width is chosen. More generally (7) gives

~~~math
       X(l_i)\ll Q(1+L_i),\qquad
                  s_{l_i}\ll (1+L_i)e^{-L_i} .
~~~

Take $l=l_i$, $N=l_{i+1}$ or finally $n$ in (6), skipping an empty step. With $\theta=l/(N(i+1)^2)$ we have $\ln(1/\theta)\ll L_i$, since $N/l\le 2e^{L_i}$. Thus (8) gives

~~~math
 X(N)\le(1+O(e^{-L_i/6}))X(l_i)
       +O(r/(i+1)^2)+\tfrac12\sum_{l_i/2\lt j\le N}a_j .
~~~

Successive chosen widths at least double. Each weight occurs at most twice in this iteration. The sum of additive errors is $O(r)$ and the product of multiplicative factors is bounded by an absolute constant. We obtain $X(n)\ll Q$ and (3) proves (2).

This argument leaves open a uniform bound for the cost of the first polynomial. In particular (1) gives no absolute comparison when $m$ grows and the relative excesses used in the proof are unbounded. The positive exponential rate per position remains open.
