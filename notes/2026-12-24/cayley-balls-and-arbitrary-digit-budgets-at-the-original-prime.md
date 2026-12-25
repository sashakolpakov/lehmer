# Cayley balls and arbitrary digit budgets at the original prime

## A comparison at every radius

Let $p$ be prime, $x\ne0\bmod p$ and $N\ge1$. Put

~~~math
   A=\sum_{i=0}^{N-1}\{0,x^i\},\qquad
   S(h)=\ln |hA|,\quad S=S(1),\quad s=S/N,\quad L=\ln(1/s).
~~~

For $1\le m\le N$ write $V_m(R)$ for the size of the ball of radius $R$ about zero in the additive Cayley graph of $\mathbb F_p$ with steps $\pm1,\pm x,\ldots,\pm x^{m-1}$. Thus

~~~math
         V_m(R)=\left|\left\{\sum_{i\lt m}z_i x^i:
              z\in\mathbb Z^m,\quad\sum_{i\lt m}|z_i|\le R\right\}\right| .
~~~

Assume $s$ is sufficiently small. **Uniformly for all positive integers $h$**,

~~~math
 \boxed{\displaystyle 0\le\ln V_N(Nh)-S(h)\ll S\frac{\ln L}{L}.}       \tag{1}
~~~

In particular at any sequence of inputs of vanishing binary rate, the ball of radius $N$ has size $|A|^{1+o(1)}$. There is no restriction on the order of $x$ or the size of $p$. This is a comparison at the individual multiplier, supplementing the [minimum over the whole prime range](../2026-12-20/one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-finite-bound).

For a fixed allocation of the steps the error is smaller. For all nonnegative integers $c_i$ with $\sum_{i<m}c_i\le Nh$ set

~~~math
             D_m(c)=\ln\left|\sum_{i\lt m}\{0,1,\ldots,c_i\}x^i\right| .
~~~

There is an absolute constant $C$ such that simultaneously for all these allocations, lengths and caps,

~~~math
 \begin{aligned}
               D_m(c)+(N-m)H&\le S(h)+O(S/L),
           \\ \ln V_m(Nh)+(N-m)H&\le S(h)+O(S\ln L/L).                 \end{aligned} \tag{2}
~~~

The choice $H=0$ always works. If $p>2^{N-1}$ and $x$ has order at least $N$, we can take **one** positive $H$, the log Mahler measure of one marked irreducible factor in the [common lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients), throughout the range $S(h)\le\ln p-C S/L$. This extends the [equal allocation on shorter intervals (9)](the-minimum-over-dilations-and-the-cost-of-consecutive-powers.md#keeping-the-linear-term-at-every-shorter-width). A common translation of all positions does not change the counts.

## A projection for the full power list

Use the integer lattice $\Lambda$ of relations on the first $N$ powers. At price $u$ let $M(u)$ be the greatest-rank minimizer with

~~~math
             B_N(u)=\ln\det M(u)+u(N-\mathrm{rank}\,M(u)).
~~~

For $u=\ln h+(L+\ln L)/2$ we have $B_N(u)=S(h)+O(S/L)$ by [the price estimate (1)](a-larger-price-at-every-digit-cap-by-separating-cyclotomic-directions.md#an-approximation-by-the-lattice-minimum). In the case $H=0$, if $B_N(u)=\ln p$ both estimates in (2) follow immediately. For $H>0$ the stated cutoff guarantees $B_N(u)<\ln p$. Hence in what follows $M=M(u)$ has positive codimension $r$ and is saturated in $\mathbb Z^N$. Indeed the only other possible index in its ambient saturation is $p$ by primitivity inside $\Lambda$, contradicting $\det M<p$.

Take $E$ with $r$ orthonormal rows spanning the orthogonal complement of $M$, with columns $e_i$. Then $D=E\mathbb Z^N$ is a lattice of determinant $1/\det M$ by completion of a basis. Each projected integer reading gives a unique prime reading by saturation.

We use two consequences of the [short recurrence and column estimates (3)–(6)](a-larger-price-at-every-digit-cap-by-separating-cyclotomic-directions.md#a-short-recurrence-for-every-row). There is a monic unit recurrence of degree $a$ whose fitting shifts lie in $M$. For a subspace $Z\subseteq\mathbb R^r$,

~~~math
 \begin{gathered}
          r\le a\ll S/L,\qquad \mathrm{codim}\,Z\ll S s^{1/3}/L,
          \\ \|e_i\|\ll\sqrt s,\qquad
               \|\mathrm{proj}_Z e_i\|\ll\sqrt{s/L}
                               \quad(0\le i\lt N).                       \tag{3}
 \end{gathered}
~~~

To verify the hypotheses directly, at price $\ln\sqrt2$ take the prime kernel on widths between $N/6$ and $N/4$. All costs are at most $48S$ by the [binary comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) and below $\ln p$ by nesting into $M$ and monotonicity of the minimum. Codimensions there are positive, nonincreasing and $O(S)=o(N)$. At an equality of consecutive codimensions the optimizer consists of fitting multiples of a primitive polynomial. Its log shift volume is at most $48S$, hence its log measure is $O(s)$ by Jensen on residuals, giving unit endpoints. All fitting shifts through width $N$ are in $M$ by [isometric inclusion](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). These are exactly the data used in the cited column estimates. Their subspace $Z$ is the part of the row space orthogonal to the shifts of the cyclotomic part of this polynomial. In particular the first $a$ columns of $E$ span $\mathbb R^r$ by the recurrence.

For the option $H>0$ take the largest integer $`h_*`$ satisfying the given cutoff. It exists for small $s$ since $S=o(\ln p)$ and $(p-1)A=\mathbb F_p$. Use the [quotient construction at this cap](a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#finding-a-quotient-with-few-identifications). At a width at least $N$ and price at least $`\ln h_*+(L+\ln L)/2`$ it gives a polynomial with a marked irreducible factor $Q$ dividing the common lift. By inclusion $Q$ divides all rows of $M(u)$ for every eligible $`h\le h_*`$. We have

~~~math
                 H=\ln M(Q)\le s,\qquad
                     d=\deg Q\ll S s^{1/3}/L                         \tag{4}
~~~

by that lift theorem. In the other case use $Q=1$ and $d=0$.

## Accounting for unused positions

Pad $m$ to $m'=\max(m,a)$ with zero digits. We lose at most $aH=O(S/L)$ when using $m'$ in place of $m$ on the left of (2). We construct an invertible map $T$ on $\mathbb R^r$ satisfying

~~~math
            \ln|\det T|\ge(N-m')H-O(S/L),\qquad
                  \|Te_i\|\ll\sqrt{s/L}\quad(i\lt m').                  \tag{5}
~~~

Let $Q_+$ be the monic polynomial on the roots of $Q$ outside the unit circle. It is real by conjugation invariance. The matrix $V$ of powers modulo $Q_+$ in the power basis has rows in the row space of $E$. Thus $V=J E$ with $J$ surjective onto $\mathbb R^{\deg Q_+}$. For $\Pi$ the orthogonal projection onto $(\ker J)^\perp$, the restriction of $J$ there is invertible. Transport multiplication by $X^{N-m'}$ modulo $Q_+$ to this subspace by that restriction and extend by the identity on $\ker J$, obtaining $R$. Then

~~~math
         \ln|\det R|=(N-m')H,\qquad
                R e_i=(I-\Pi)e_i+\Pi e_{i+N-m'}\quad(i\lt m').
~~~

The column identity follows by applying $J$ and using the shift of the corresponding power. Use $R=I$ for $Q_+=1$. The new columns have norm $O(\sqrt s)$ and their projections onto $Z\cap\ker J$ are unchanged. Contract orthogonally to this intersection by a factor $1/\sqrt L$, leaving the intersection fixed. The log determinant cost is at most $`(\mathrm{codim}\,Z+d)\ln L/2=O(S/L)`$ by (3)–(4). Composing after $R$ proves (5).

## Fixed allocations

The image under $E$ of the unit cube on the first $m'$ coordinates contains a measurable fundamental cell of $D$, up to translation. Indeed those columns span, so a real representative can be written on them, and rounding its coefficients reduces it modulo $D$ into the projected centered cube. Choose a representative measurably by partitioning a fundamental parallelepiped using these lattice translates.

Attach copies of the cell to the projected integer readings. They have disjoint interiors up to null sets. Apply $T$ and use the zonotope volume formula and Hadamard. With padded caps zero, this gives

~~~math
 \begin{aligned}
  D_m(c)&\le \ln\det M-\ln|\det T|+
                   \ln\mathrm{vol}\left(\sum_{i\lt m'}[0,c_i+1]Te_i\right)
        \\ &\le \ln\det M-\ln|\det T|
            +r\ln(C_1 Nh\sqrt{s/L}/r).
 \end{aligned}
~~~

Indeed the volume is at most $`(\sum_{i<m'}(c_i+1)\|Te_i\|)^r/r!`$ and $\sum(c_i+1)\le2Nh$. Relative to $ru$ the last logarithmic term has excess at most $r\ln(C_1 S/(r L))\ll S/L$ by maximizing over $r>0$. Now (5) and the formula for $B_N(u)$ prove the first inequality of (2).

## The union of all signed allocations

For the ball the cell argument instead encloses all transformed points and cells inside

~~~math
                 2Nh\,\mathrm{conv}\{0,\pm Te_i:i\lt m'\}.
~~~

To estimate the volume use the following elementary covering bound. The convex hull of at most $2N+1$ vectors of norm at most $b$ in $\mathbb R^r$, $1\le r\le N$, has volume at most

~~~math
              \left(\frac{C_2 b\sqrt{\ln(2\mathrm e N/r)}}{r}\right)^r .
~~~

Put $l=\ln(2\mathrm e N/r)$. If $r< l$, enclosing by the ball of radius $b$ proves this using the unit ball volume bound $(C/\sqrt r)^r$. Otherwise take $j=\lfloor r/l\rfloor$. Every point of the hull is the mean of a probability distribution on the vectors. The empirical average of $j$ independent samples has expected squared error at most $b^2/j$. The possible averages number at most $\binom{2N+j}{j}=\exp(O(r))$ by counting multisets, since $j\asymp r/l$ and $\ln(\mathrm e(2N+j)/j)=O(l)$. Balls about them of radius $b/\sqrt j$ cover the hull, giving the desired volume bound.

Apply this with $b=C\sqrt{s/L}$. The log excess of the enclosing volume over $ru$ is at most

~~~math
           r\ln\frac{C_3 S}{rL}+\frac r2\ln\ln(2\mathrm e N/r)
                         \ll S\ln L/L .
~~~

Indeed the first term was bounded above in the fixed case. For the second use $r\ll S/L$ and monotonicity of $r\ln\ln(2\mathrm e N/r)$ for $r/N$ sufficiently small. This gives the second inequality of (2). Taking $m=N$ and using $hA$ inside the ball proves (1).

Thus at small rates the additional freedom of choosing positions and signs separately for each point changes the binary log count by a lower-order term. A positive absolute lower bound on $\ln V_N(N)/N$ for the eligible multipliers remains open.
