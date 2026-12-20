# A Tauberian estimate for deleting one root at a time

## The endpoint statistic

Let $P$ be the minimal polynomial of an algebraic unit of degree $d\ge2$, with log Mahler measure $H\le1$. Write $\beta_i$ for its roots and put $P_i=P/(X-\beta_i)$. Use the space of complex sequences of length $n+1$ satisfying the recurrence $P(L)z=0$ on all fitting windows, with $L$ the forward shift. For each $i$ take a unit vector in that space orthogonal to all the modes

~~~math
                 (1,\beta_j,\ldots,\beta_j^n),\qquad j\ne i .
~~~

This determines a line. Write $p_i(n)$ for the last diagonal entry of the orthogonal projection onto the span of the other modes. Let $a_i(n)$ be the squared modulus of the last coordinate of the chosen unit vector **divided by** $1-p_i(n)$. Thus $a_i(n)$ is the fraction of the remaining squared distance from the last coordinate vector that is removed by adding this one mode. Define

~~~math
     u_i(n)=-\tfrac12\ln(1-a_i(n)),\qquad h_i=\ln^+|\beta_i|
                    \qquad (n\ge d).
~~~

**Theorem.** At every $n$ we have $u_i(n)\ge h_i$. Moreover if $N\ge8d$ and $T=N/d$, then

~~~math
 \boxed{\displaystyle
 0\le\frac1N\sum_{n=N}^{2N-1}\sum_{i=1}^d\big(u_i(n)-h_i\big)
       \ll \frac{1+\ln(1+TH)+E_P(N)/(d\ln T)}{T}
       \ll \frac{1+\ln T+\ln d/\ln T}{T}.}                           \tag{1}
~~~

Here $D_P(k)$ is the log volume of the first $k$ coefficient shifts of $P$ and $E_P(k)=D_P(k)-kH$. The same error holds if we replace the finite average by the Abel average starting at $N$ with weights $(1-e^{-1/N})e^{-(n-N)/N}$.

Consequently, for $N=\lceil d\ln(ed)\rceil$ the total error is $O(1/\ln\ln d)$ for large $d$. This controls **every choice of a subset of roots simultaneously**, even when the subset is chosen after seeing all the endpoint statistics. It also controls the total error at a single integer $n$ for all but $o(N)$ indices in the interval, at the cost of replacing the error by its square root. The same argument gives vanishing error at any growing ratio $T$ for which $T\ln T/\ln d\to\infty$.

The sum of the limiting entries is $H$. Control of the absolute errors is important here because even a vanishing error for each individual entry could otherwise swamp their sum.

## Exact identities and the signs of the errors

For any monic polynomial $F$ we use the Hermitian Gram determinant for $D_F$. Put

~~~math
 b_i(n)=\min_{\deg A\le n-d,\ A(\beta_i)=1}\|P_i A\|_2
            =\exp\big(D_{P_i}(n-d+1)-D_P(n-d)\big).                   \tag{2}
~~~

To see the equality, inside the span of the $n-d+1$ shifts of $P_i$ use the basis consisting of $P_i$ followed by the $n-d$ shifts of $P$. The change of basis is triangular with unit diagonal. Projecting the first vector off the rest gives the minimum in (2), since $A-1$ is divisible by $X-\beta_i$. Empty volumes are one.

The orthogonal projection onto the solution space of $P$ at length $n+1$ has last diagonal entry

~~~math
        1-\exp\big(-2(D_P(n-d+1)-D_P(n-d))\big).
~~~

Indeed the orthogonal complement is the span of the coefficientwise conjugates of the fitting shifts. Only the last shift reaches the new position, with entry one. Orthogonalizing it against its predecessors gives the formula. The same calculation applies to $P_i$. The difference of the projections is the rank-one projection onto the chosen line. Writing $p(n)$ for the displayed entry, we have $1-a_i(n)=(1-p(n))/(1-p_i(n))>0$.

Taking logarithms and using (2) gives

~~~math
        u_i(n)=\ln b_i(n)-\ln b_i(n+1)\ge h_i.                       \tag{3}
~~~

In fact any candidate $A$ at $n$ can be used again at $n+1$, as can $XA/\beta_i$. Choose the smaller norm. This proves the inequality for each individual summand.

One can identify the error exactly. Define $a_i^{\rm left}(n)$ by the same prescription at the first coordinate and $u_i^{\rm left}(n)$ by the same logarithm. Orthogonalizing the first shift against the later ones introduces the factor $|F(0)|$ for a monic polynomial $F$ in the formula for the square root of the residual diagonal. Since $|P(0)|/|P_i(0)|=|\beta_i|$, this gives

~~~math
 u_i(n)-u_i^{\rm left}(n)=\ln|\beta_i|,\qquad
 u_i(n)-h_i=\min(u_i(n),u_i^{\rm left}(n)).
~~~

Thus (1) bounds the total contribution seen at **both ends**. With both ends one could recover each log modulus by subtraction at any width. The estimate concerns what remains when using just the last coordinate.

## The cancellation over an interval

Put

~~~math
     C(n)=\tfrac d2\ln n-\sum_i\ln b_i(n),\qquad
     w=n-2d+1,\quad r=\lfloor w/2\rfloor,\quad l=\lceil w/2\rceil.
~~~

For $n\ge8d$ we have

~~~math
 \begin{aligned}
  C(n)&=wH+2E_P(n)
   +O\left(d+d\ln(1+nH/d)+\frac{E_P(n)}{\ln(n/d)}\right).
 \end{aligned} \tag{4}
~~~

Here we use the [Gaussian Hankel bounds](a-gaussian-solution-attaining-the-hankel-bound-at-long-widths.md#how-small-the-two-tests-can-be). The upper bound is exactly the [interpolation product estimate (9)](a-gaussian-solution-attaining-the-hankel-bound-at-long-widths.md#a-product-of-interpolation-norms) and the width comparison there. For the lower bound take the projected standard Gaussian solution $z$ from that proof. Its Hankel determinant $I$ satisfies

~~~math
       \mathbb E\ln I=\sum_i\ln b_i(n)+O(d).
~~~

Indeed in [the variance formula (2)](a-gaussian-solution-attaining-the-hankel-bound-at-long-widths.md#the-choice-of-solution) take the real or imaginary part with larger variance for the lower bound and use Jensen for the upper bound. Also $`\mathbb E\ln\|z\|_2=\tfrac12\ln d+O(1)`$ by the arithmetic-geometric mean inequality on its $d$ independent squared normal coordinates and Jensen in the other direction. Hence $C(n)=d(\mathbb E U_n-1)+O(d)$ in the notation there. The rectangular Hankel lower bound gives $C(n)\ge D_P(r)+D_P(l)-O(d)$. Finally, for all $n$ sufficiently large compared with $d$, the [width estimate (10)](a-gaussian-solution-attaining-the-hankel-bound-at-long-widths.md#matching-the-lower-bound) gives

~~~math
      E_P(4n)-E_P(r)\ll d+E_P(n)/\ln(n/d).
~~~

For bounded $n/d\ge8$ subadditivity suffices. This proves (4).

Now (3) gives exactly

~~~math
    \sum_{n=N}^{2N-1}\sum_i u_i(n)
             = C(2N)-C(N)-\tfrac d2\ln2 .
~~~

The term $wH$ contributes $NH$. The two large angular terms in (4) occur with opposite signs. The width estimate at $N$ gives $E_P(2N)-E_P(N)\ll d+E_P(N)/\ln T$, and subadditivity bounds both error terms using $E_P(N)$. This proves the first bound of (1). For the second use the [Vandermonde estimate](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#two-comparisons-for-the-energy)

~~~math
         E_P(N)\le (d/2)\ln(N+d)+dH-\tfrac12\ln|\mathrm{disc}(P)|
                \ll d\ln(N+d).
~~~

For the Abel bound split the sum into intervals $[2^kN,2^{k+1}N)$ for $k\ge0$. The summands are nonnegative by (3), and on each interval the weight is at most $e^{1-2^k}/N$. Apply the first bound of (1) at $2^kN$, use $E_P(2^kN)\le 2^k E_P(N)$ and $\ln(1+2^kTH)\le k\ln2+\ln(1+TH)$, then sum the convergent series. This proves the same two estimates as in (1). Conversely the Abel weights are at least $c/N$ on the first interval, so the Abel error controls the finite average there as well.

## One finite endpoint inequality for the powers in a prime cycle

Use an $n$-bit prime and a multiplier of order at least $n$. As in the [two-count reduction](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#numerical-rigidity-at-every-prime), put $m=\lfloor n/2\rfloor$, $k=\lfloor\sqrt m\rfloor$, $j=m4^k$. Let $M_j$ be the probability of equal sums of powers for two lists of $j$ independent uniform positions among the first $m$. On inputs with $M_j\ge2^{-m/2}$ use the degree and polynomial obtained by [rounding and fixing the last two entries](a-hankel-determinant-test-and-exact-recovery-from-the-two-ends.md#recovering-the-recurrence-from-the-projected-counts). Put $N=\lceil 8d\ln(ed)\rceil$. In the following expression $s$ is a recurrence index.

Uniform exponential growth of ordinary subset sums is equivalent to the existence of an absolute $\epsilon>0$ such that at all sufficiently large such inputs

~~~math
    \boxed{\displaystyle
            \frac1N\sum_{s=N}^{2N-1}\sum_{i=1}^d a_i(s)
                        \ge\epsilon .}                               \tag{5}
~~~

The comparison uses only algebraic numbers and can use rational $\epsilon$. The recurrence windows fit in the original $m$ positions eventually, since $d\le 3\sqrt m/4$. For a version using just one width it suffices to replace the average by the minimum of the $N$ endpoint sums in this interval, with the minimizing width determined by the input.

Indeed we have the two-sided control

~~~math
  1-e^{-2H}\le \sum_i(1-e^{-2h_i})\le\min_{N\le s<2N}\sum_i a_i(s)
        \le \frac1N\sum_{s=N}^{2N-1}\sum_i a_i(s)
        \le 2H+O(1/\ln\ln d)                                       \tag{6}
~~~

as $d\to\infty$. The first bound follows by factoring $e^{-2H}$ and the second by (3). For the last use $1-e^{-2u}\le2u$ and (1). The [exact limiting target](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#the-exact-limiting-target) shows that uniform growth gives a uniform positive lower bound for $H$, and its failure gives qualifying inputs with $H\to0$ and $d\to\infty$. This proves both equivalences.

The estimates recover all the contributions with vanishing total error. They leave open the uniform positive lower bound in (5).

## Relative error and a lower bound for the overlap at the same prime

We can improve the interpretation by taking a longer interval which still fits inside the original word. Put

~~~math
   L_d=\frac{\ln(4d)}{\ln\ln(4d)},\qquad
   N=\lceil 8d L_d^5\rceil,\qquad
   A_i=\frac1N\sum_{s=N}^{2N-1}a_i(s),\quad
   A=\sum_i A_i,\quad B=\max_i A_i .
~~~

On the same prime inputs (1) now gives

~~~math
 \begin{aligned}
  0\le A-\sum_i(1-e^{-2h_i})&\ll L_d^{-4},
  \\ 0\le B-\max_i(1-e^{-2h_i})&\ll L_d^{-4}.
 \end{aligned} \tag{7}
~~~

Indeed $\ln d/\ln(N/d)\ll L_d$ and the exponential map $u\mapsto1-e^{-2u}$ has derivative at most two on the positive axis. The second estimate uses the nonnegativity of every error. The [degree bound](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence) gives $H\gg L_d^{-3}$. In particular, along $H\to0$, we have $A\sim2H$ and

~~~math
                 B/A=\max_i(h_i/H)+o(1).
~~~

This follows from $\sum_i h_i^2\le H^2$. It identifies the fraction carried by the largest expanding mode using only one end of the recurrence.

More generally put $A_0=\min(A,1)$ and define

~~~math
                G=\max\{B,A_0/\ln^{1/3}(e/A_0)\}.
~~~

Choose **any** $b$ positions among the first $n$ powers at the same prime and draw two independent lists of $h$ positions from these $b$ uniformly with replacement. Write $L$ for the number of distinct positions common to both lists. With absolute positive constants, for all sufficiently large inputs as in (5),

~~~math
   \boxed{\displaystyle
      \Pr(L\le c h\mid\text{equal sums modulo the prime})\le e^{-c h}
                      \qquad(1\le h\le c' b G^2).}                    \tag{8}
~~~

In particular the range is proportional to $bA^2$ whenever $B/A$ stays bounded below. No separation assumption on the other conjugates is required.

To prove this, write $g=\max_i h_i$. By (7) and $H\gg L_d^{-3}$,

~~~math
           G\asymp\max\{g,H/\ln^{1/3}(e/H)\}.
~~~

Indeed $A_0\asymp H$ since $H\le\ln2$, and $L_d^{-4}\ll H/\ln^{1/3}(e/H)$. At these large widths all list equalities of lengths $h\le n$ lift to the unit. Otherwise the difference polynomial $F$ would have a nonzero norm at the unit divisible by the prime. Its log is at most

~~~math
              (n-1)H+d\ln(2n)<\ln p .
~~~

For the strict inequality, the [upper estimate for the measure](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#what-the-integer-removes) gives $H\le(\ln2)/2+O(\ln m/m)$ since $M_j\ge 2^{-m/2}$, and $d=O(\sqrt n)$. The converse transfer follows by reduction.

At the unit the [inverse cube estimate (1)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound) gives $\mathcal P(t)\ll t^2$ for $0<t\le c_1H/\ln^{1/3}(e/H)$. Indeed the exponential term can be made smaller than $t^2/H$ by decreasing $c_1$. For $0<t\le c_2g$ the same conclusion follows from the [single projection estimate](finite-translations-and-log-free-overlap-on-a-nearly-complete-grid.md#a-projected-count-sufficient-for-the-bound), using the inverse unit at a root with log modulus $g$. To spell out the scale change, take the embedding itself as projection, so $r_j=e^{-gj}$. In the proof of that estimate replace the scale $H$ throughout by $g$, including in the definitions of $p(\lambda)$ and $T$. The count in (4) there follows from log spacing $g$, with all sites retained and zero error. The character and boundary inequalities are independent of the scale. One may take $\nu=1/2$, $D=\ln^{-2}(e/g)$. This proves the claim for sufficiently small $g$. For $g$ bounded below the first range already includes a fixed multiple of $g$.

Thus $\mathcal P(t)\ll t^2$ through $c_3G$. By convexity the character means for nonzero labels on any finite set are $O(t)$ through half this range. For each insertion at the left boundary the [projection bound (8)](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#feedback-from-the-derivative-of-the-pressure) gives $Q(1)\ll t^2/H$ since no positive power is $\pm1$ and the sum of squared projection coefficients is $O(1/H)$. This bound applies to sets with gaps by monotonicity. As $G\ll H$, the [insertion and marked product calculation](overlap-at-the-critical-fourier-exponent-and-for-two-lists-of-angles.md#from-pressure-to-individual-counts) gives

~~~math
          \ln F_I(t)\le b(t^2/4+Ct^3/G),\qquad
          \Pr(L\le h/2\mid\text{equal sums})
                    \le \left[C(h/(bG^2))^{1/6}\right]^h .
~~~

Here use $t$ a sufficiently small fixed multiple of $(Gh/b)^{1/3}$ in the marked product for $h\le c'bG^2$. This proves (8).

In (8) both the total $A$ and the largest contribution $B$ can be read from the recurrence recovered at the original prime. The lower bound on the length still shrinks relative to $b$ if $A\to0$.
