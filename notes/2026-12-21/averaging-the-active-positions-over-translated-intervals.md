# Averaging the active positions over translated intervals

## A short interval bound suffices

Use the setting of [linear binary averages at a degree record](linear-binary-averages-at-a-degree-record.md#a-finite-width-at-which-the-degree-term-survives), including condition (3) there. Thus $P$ is the minimal polynomial of a nontorsion algebraic unit $\alpha$, and along a sequence of strict records of degree $d$ we have

~~~math
 \begin{aligned}
 H&=\ln M(P)=H_d\lt H_{d-1},\qquad H\to0,
       & X&=d\ln d,\qquad H_{\lfloor X\rfloor}\ge H/2 .
 \end{aligned}
~~~

Here $H_j$ is the minimum positive log Mahler measure of a nontorsion unit of degree at most $j$. Write $E_P(w)$ for the logarithm of the Euclidean volume of the first $w$ coefficient shifts of $P$, minus $wH$. Fix $0<\kappa\le1$ and a constant $A>\max(8,2/\kappa)$. Set

~~~math
          n=\lceil AX/H\rceil,\qquad E=E_P(n),\qquad v=\sqrt H .
~~~

Work either at $\alpha$ or at any reduction to an $n$-bit prime $p$. For a finite set of positions $I$ starting at zero or later, let $\Lambda_I$ be the integer kernel of the sum on the corresponding powers. Use the [lattice cost](the-lattice-cost-of-a-binary-subset-sum-average.md#a-two-sided-variational-estimate)

~~~math
      C_t(I)=\min_{M\subseteq\Lambda_I}
        \big\{\ln\det M+t(|I|-\mathop{\mathrm{rank}}M)\big\},\qquad t\ge0,
~~~

over all sublattices, with Euclidean covolume in their span and $\det0=1$. Abbreviate an initial interval of length $j$ by $j$ and put

~~~math
                         \omega(j)=C_v(j)-jH .
~~~

**Hypothesis.** For every sufficiently small fixed $\epsilon>0$ we have

~~~math
                  \omega(\lceil\epsilon n\rceil)
                         \ge \kappa X/2-o_\epsilon(X).                \tag{1}
~~~

The error divided by $X$ tends to zero at each fixed $\epsilon$. The condition may be tested at the algebraic unit alone.

**Conclusion.** Uniformly at the indicated readings and for $0\le t\le v$,

~~~math
            \boxed{\displaystyle
                C_t(n)=\min\{nt,nH+E\}+o(X).}                       \tag{2}
~~~

In particular the full correction $E$ in the second branch is retained, even if the known lower bound at small fractions of the width is only part of $E$. The averaging will be applied to the active positions of a lattice after adjoining short shifts. We do not assume those original positions form an interval.

## The interval where the excess reaches its final value

We first record the following facts for $0\le j\le2n$. The excess $\omega$ is nonnegative and nondecreasing, its increments are nonincreasing, and

~~~math
 \begin{aligned}
     0\le E&\le X/2+o(X),\qquad \omega(2n)\le E+o(X),
     \\ L&=\lceil2X/H\rceil,\qquad \omega(L)=E+o(X).
 \end{aligned} \tag{3}
~~~

Here are details, including the change of width from the record calculation. Its [divisibility argument](linear-binary-averages-at-a-degree-record.md#a-common-cost-for-intervals-and-larger-masks) applies on every subset of $[0,2n)$ at $v$ and all smaller thresholds. Indeed a minimizing row and its shifts through $d-1$ belong to the largest-rank minimizer at $v$ on $[0,4n)$ by nesting. The fitting shifts of $P$ there have log covolume $O_A(X)$ and codimension $d$, by [the determinant bound (5)](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width). Adjoining them to the larger minimizer thus gives log covolume $O_A(X)$ by the lattice determinant inequality. A row nonzero modulo $P$ would make the sum full rank by the $d$ shifts and irreducibility, contradicting $\ln p\gg n\gg X$ with $X=o(n)$. Hence the costs coincide with the costs at the unit.

Appending a position at either end of a set increases $C_v$ by at least $H$. For an inactive position in the new minimizer the increase is at least $v$. For an active position intersect the minimizer with the coordinate hyperplane. The rank-one quotient has length at least $e^H$ by Jensen on the orthogonal residual, which is divisible by $P$ and has a nonzero integer extreme coefficient. Translation does not change the cost. These facts give the monotonicity of $\omega$ and $\omega(0)=0$.

For any two sets of positions $I,J$ we have

~~~math
                  C_v(I\cup J)+C_v(I\cap J)\le C_v(I)+C_v(J).
~~~

Indeed use the sum and intersection of padded minimizing lattices. The ranks add to the original total rank, and the product of covolumes does not increase by orthogonal projection. Thus adding a site to a smaller set costs at least as much as adding it to a larger one. In particular the interval increments are nonincreasing. Each is at most $v$ by padding.

The upper bounds in (3) follow from (5)–(6) of the record calculation and the trial with all fitting shifts of $P$. To check the lower bound at $L$, use widths $3L/4\le j\le L$. The greatest-rank minimizers have codimensions $k_j=O_A(X/v)=o(L)$ by the same trial. They are nonzero, and the codimensions are nonincreasing by nesting both shifts at the next width. Thus $k_j=k_{j+1}=k$ somewhere with $j<L$. By [the consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), the lattice at $j$ consists of the fitting multiples of a primitive $G$ of degree $k$, divisible by $P$, with nonzero ends. Its log measure is $O_A(H)$ by Jensen on the successive shifts, so it is monic up to sign with unit constant term. The disjoint block inequality from the same proof gives

~~~math
         (k/2)\ln\lfloor j/k\rfloor
                    \le \ln\det M_j\le C_v(j)=O_A(X),
~~~

where $M_j$ is that lattice. Hence $k=o(X)$. We have

~~~math
     \omega(j)=(v-H)k+(j-k)(\ln M(G)-H)+E_G(j-k)\le E+o(X).
~~~

If $G/P$ has a nontorsion factor its log measure is at least $H/2$ by the record hypothesis at $\lfloor X\rfloor$. This would give $(j-k)H/2\ge(3/4-o(1))X$, too large. Thus $G=PD$ with $D$ cyclotomic, possibly constant. As in the [proof of (12) at the record](linear-binary-averages-at-a-degree-record.md#a-common-cost-for-intervals-and-larger-masks), subadditivity gives $E_G(n)=O_A(X)$ and cyclotomic removal gives $E_D(n)=O_A(X)$. The [comparison (10)](linear-binary-averages-at-a-degree-record.md#removing-the-cyclotomic-part-at-the-required-scale) and the comparison of widths give $E_G(j-k)\ge E-o(X)$. Monotonicity now proves (3).

## Averaging in a set made of long intervals

Fix an integer $K\ge1$. Choose a sufficiently small fixed $\delta_0>0$ so that (1) applies to all $0<\epsilon\le\delta_0$ and $\delta_0<1/A$. Among the lengths

~~~math
            u=\lceil 2^{-i}\delta_0 n\rceil,\qquad 1\le i\le K,
~~~

one satisfies

~~~math
           \omega(2u)-\omega(u)\le (E+o(X))/K+O(v).                  \tag{4}
~~~

Indeed these differences telescope up to one position at each rounding, using (3). For this $u$ put $W=n+u$. All errors below denoted $o_K(X)$ are uniform over the finite list at fixed $K$.

Suppose $U\subseteq[0,W)$ is a union of intervals of length at least $u$. We claim

~~~math
              C_v(U)\ge |U|(H+E/W)-O_A(X/K)-o_K(X).                 \tag{5}
~~~

We may suppose $U$ is nonempty. Write $a_j=\omega(j)-\omega(j-1)\ge0$ for $j\ge1$. For every integer $0\le r\le W-L$ we have

~~~math
 \begin{aligned}
 C_v(U)-H|U|
    &\ge \omega(u)
       +\sum_{i\in U\cap[r,r+L)}a_{i-r+u+1}
       -(\omega(2u)-\omega(u)).
 \end{aligned}                                                       \tag{6}
~~~

If the window meets $U$, take its first such site $i_0$. Start with a length-$`u`$ interval inside $U$ containing $i_0$, of left end $l\ge i_0-u+1$. Its cost in excess of $uH$ is $\omega(u)$. Next adjoin all sites of $U$ to its right in increasing order. For any such site $i$ in the window the cost is at least the cost of adjoining $i$ to the whole interval $[l,i)$ by submodularity. Its excess over $H$ is therefore at least $a_{i-l+1}\ge a_{i-r+u+1}$. Finally adjoin all remaining sites to the left in decreasing order. Every extreme addition has nonnegative excess. At most $u$ terms of the displayed sum were already in the starting interval, with combined weight at most $\sum_{j=u+1}^{2u}a_j$ by monotonicity. This proves (6). For a window missing $U$ start with any length-$`u`$ interval in $U$ and use the extreme additions.

For a full window the weights in (6) sum to $\omega(L+u)-\omega(u)$. On summing over all $r$, each missing site occurs at most once at each offset. Its total weight is thus at most that same quantity. By (3), $\omega(L+u)=E+o(X)$. Averaging (6) gives

~~~math
 C_v(U)-H|U|
       \ge E-\frac{W-|U|}{W-L+1}\big(E-\omega(u)\big)
                  -O_A(X/K)-o_K(X).
~~~

By (1) and (3), $\omega(u)\ge\kappa E-o_K(X)$, while $L/W\le 2/A+o(1)<\kappa$. Consequently $(E-\omega(u))/(W-L+1)\le E/W+o_K(X/n)$. This proves (5).

## Adjoining shifts of a minimizing lattice

For $H\le t\le2H$ let $M$ minimize $C_t(n)$. If $M=0$ the desired lower bound is immediate. Otherwise use the lattice

~~~math
                    N=M+T M+\cdots+T^u M
~~~

on $[0,W)$, where $T$ denotes a shift by one site. Its active set $U$ consists of the positions with a nonzero coefficient in some row. Each original active site supplies a length-$`(u+1)`$ interval, so (5) applies.

Every rank-$`j`$ orthogonal quotient of $M$ by a primitive sublattice has determinant at most $e^{tj}$, by comparing with that sublattice in the minimum. Adding a shifted copy raises log covolume by at most $t$ times the rank increase. Indeed projection of the added lattice off the preceding span factors through such a quotient and a contraction. Any enlargement within the preceding span only decreases covolume there. Thus

~~~math
          \ln\det N\le\ln\det M+t(\mathop{\mathrm{rank}}N-\mathop{\mathrm{rank}}M).
                                                                         \tag{7}
~~~

We also need a bound for $`k=|U|-\mathop{\mathrm{rank}}N`$. At every active site $i$ of $M$ the projection of the coordinate vector onto the span of $M$ has length at least $e^{-t}$. In fact the orthogonal quotient by the kernel of that coordinate has length equal to the positive generator of its integer image divided by this projection length. Use the rank-one quotient bound. Each $i\in U$ inherits the same lower bound for projection onto the span of $N$ from one shifted copy. Summing the squared lengths of the complementary projections in $\mathbb R^U$ gives

~~~math
          k\le(1-e^{-2t})|U|\le 2t W,\qquad kv=o(X).
~~~

The last estimate uses $t\le2H$ and $v=\sqrt H$. Testing $N$ at $v$ on $U$ and using (7), then (5), yields

~~~math
 \begin{aligned}
 C_t(n)
    &\ge C_v(U)+(n-|U|)t-(v-t)k
    \\ &\ge nt+|U|(H+E/W-t)-O_A(X/K)-o_K(X)
    \\ &\ge\min\{nt,nH+E-u(t-H)\}-O_A(X/K)-o_K(X).
 \end{aligned}
~~~

The last line minimizes over $0\le |U|\le W$, allowing the enlarged set to have more than $n$ sites. Here $u(t-H)\le (\delta_0 n+1)H=O_A(\delta_0 X)+o(X)$. First take the large degree limit, then let $K$ increase and $\delta_0$ decrease. This proves the lower bound uniformly on $[H,2H]$.

For $t\le H$ every minimizing row vanishes at $\alpha$. Orthogonalize an integer basis in echelon order, retaining a nonzero integer leading coefficient in each residual. Jensen gives log covolume at least $H$ times the rank, so $C_t(n)=nt$. For $2H\le t\le v$ use monotonicity in $t$ and $nH>E$ from (3). The zero lattice and the fitting shifts of $P$ give the upper bounds throughout. This proves (2).

The [arbitrary-list mask formulas](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-largest-fiber) can now be used at the corrected scale $H+E/n$. The number of readings needed for a fixed positive information rate can still grow as $H$ decreases. The short interval argument by itself gives no absolute lower bound on $H$.
