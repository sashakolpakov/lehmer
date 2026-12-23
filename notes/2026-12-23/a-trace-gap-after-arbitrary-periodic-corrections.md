# A trace gap after arbitrary periodic corrections

For a single period $b\ge2$ one can remove **every multiple of $b$** without changing the order of the lower bound for the squared discrepancy. The constant is independent of $b$, including when it grows with degree. This also holds after arbitrary cyclotomic corrections. We quantify the loss when several periods are removed.

## The result

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit of degree $d$, with no root-of-unity quotient between distinct roots $`z_i`$. Put $H=\ln M(P)$. Choose integers $`b_1,\ldots,b_t\ge2`$ and set

~~~math
       I=\{n\ge1:b_j\nmid n\text{ for all }j\},\qquad
       \kappa(b)=\min_{k\mid b,\ k>1}\frac2k\cot\frac{\pi}{2k},
       \qquad A=\prod_{j=1}^t\frac2{\kappa(b_j)} .
~~~

Empty products are one. We have $1\le\kappa(b)\le4/\pi$, so $A\le2^t$. For distinct prime periods $A\asymp(\pi/2)^t$ with absolute constants, since $\kappa(p)=(4/\pi)(1+O(p^{-2}))$.

Use either $`v_n=\sum_i(z_i/|z_i|)^n`$ or $`v_n=\sum_i(z_i/\max(1,|z_i|)^2)^n`$. Write $`t_n=\sum_i z_i^n`$ and $`R_n=(t_n-v_n)/n`$. The following distance bound holds for both choices.

**Theorem.** There are absolute $`c,c_0,C>0`$ such that if $`A^2 H\le c_0`$, the first $N$ with

~~~math
              \sum_{\substack{n\in I\\n\le N}}|R_n|^2
                            \ge \frac{c^2}{A^2 H}
~~~

exists and satisfies $N\le(Cd^5)^{2^t}$. For every quotient of cyclotomic products let $`u_n`$ be its power sums, counting poles with negative multiplicities. Then

~~~math
 \boxed{\displaystyle
      \sum_{\substack{n\in I\\ n\le N}}\frac{|v_n-u_n|^2}{n^2}
       \ \ge
      \ \sum_{\substack{n\in I\\ n\le N}}
         \left(|R_n|^2+\frac{|t_n-u_n|^2}{2n^2}\right).}             \tag{1}
~~~

The first term on the right is attained by an appropriate correction, since the integer Euler exponents of $P$ through $N$ can be matched by factors $X^m-1$. The [earlier distance bound](../2026-12-22/separating-rational-functions-modulo-cyclotomic-factors.md#why-this-point-of-the-lattice-is-closest) gives a minimizing statement on divisor-closed subsets **at the original stopping time**. That time could leave very little error on the chosen subset. Here the error on $I$ itself triggers the stop.

Let $G$ be the centered discrepancy in the arguments of the roots of $P$ in turns, or the centered logarithm $`\ln|P(e^{2\pi i x})|-H`$. For a quotient of cyclotomic products let $`G_0`$ be its corresponding centered function. The first function counts arguments in $[0,x]$ with multiplicities, subtracts $dx$ and then subtracts its mean, using signed degree for a quotient. For any square-integrable functions $`V_j`$ of periods $`1/b_j`$ on the unit circle, (1) gives

~~~math
           \boxed{\displaystyle
             \left\|G-G_0-\sum_{j=1}^t V_j\right\|_2
                                     \gg \frac1{A\sqrt H}.}          \tag{2}
~~~

Indeed the positive Fourier coefficients of $`G-G_0`$ have magnitudes $`|v_n-u_n|/(2\pi n)`$ or $`|v_n-u_n|/(2n)`$ respectively, and the added functions have zero coefficients on $I$. All norms use probability measure. For $t=1$ the squared lower bound is $\gg1/H$ uniformly over **all** periods, with no assumption on the discriminant.

## Averaging differences over the rotations

Choose independent uniform $`b_j`$th roots of unity $`\xi_j`$. Set

~~~math
        D_n=\prod_{j=1}^t(1-\xi_j^n),\qquad R'_n=D_n R_n .
~~~

Outside $I$ these coefficients vanish. On $I$, each $`\xi_j^n`$ is uniform on a group of order $`k=b_j/\gcd(n,b_j)>1`$. Summing $2\sin(\pi l/k)$ over $`0\le l<k`$ gives

~~~math
      \mathbb E|D_n|\ge 2^t/A,\qquad \mathbb E|D_n|^2=2^t
                         \qquad(n\in I).                            \tag{3}
~~~

Expand $`D_n`$ by subsets. The sequence $R'$ is the trace error of the union of $2^t$ rotated copies of the roots of $P$, each copy carrying the sign of the subset. Rotation commutes with folding and with radial projection. The sum of the positive radial logs, counting all copies without signs, is $h=2^t H\le A^2 H$.

The [recurrence with both signs](../2026-12-22/separating-rational-functions-modulo-cyclotomic-factors.md#the-recurrence-with-both-signs) and [estimate over multiples](../2026-12-22/applying-integer-trace-constraints-before-estimating-the-recurrence.md#the-recurrence-on-multiples-of-an-index) give, for any prefix $m$ and every $q\ge1$,

~~~math
  |R'_m|\ll\sqrt h(1+\|R'_{\lt m}\|_2),\qquad
  \sum_{a\le m/q}\frac{|R'_{aq}|}{a}
                       \ll\sqrt h(1+\|R'_{\le m}\|_2).                \tag{4}
~~~

We detail why these apply to the rotated lists. They need no integrality or absence of cancellation. Form the two products $`C_+,C_-`$ of $(1-zT)/(1-\bar z^{-1}T)$ over the expanding roots on each side. Their boundary moduli are constant and at most $e^h$. The logarithmic derivative of their ratio gives the folded recurrence

~~~math
     R'_m=J_m-\sum_{j+k=m,\ j,k>0}g_j(k/m)R'_k,
     \quad g=C_+C_--1,\quad J'=C_+C_-'-C_-C_+',\quad J(0)=0.
~~~

Parseval and the integral formula for the norm of a primitive give $`\|g\|_2+\|J\|_2\ll\sqrt h`$. For the projected traces the same recurrence has an extra error $O(h)$ by the Fejér estimate at the link, since the absolute radial logs sum to $2h$. For multiples, the bilinear sum with weight $q/(j+k)$ splits into complementary residue classes modulo $q$, with norm at most the Hilbert matrix norm on each pair. The extra error costs $O(h\ln(2/h))$ through $a\le1/h$, and the remaining tail costs $`O(\sqrt h\|R'_{\le m}\|_2)`$ by Cauchy–Schwarz directly on the sequence. These arguments also hold for complex coefficients.

Take expectations in (4). By (3) the expected norm on any prefix is at most $2^{t/2}$ times the norm restricted to $I$. Dividing by $2^t/A$ gives

~~~math
  \begin{aligned}
  \mathbf1_{m\in I}|R_m|
       &\ll A\sqrt H(1+\|R_{I\cap[1,m)}\|_2),
  \\ \sup_q\sum_{\substack{a\le m/q\\aq\in I}}\frac{|R_{aq}|}{a}
       &\ll A\sqrt H(1+\|R_{I\cap[1,m]}\|_2).
  \end{aligned}                                                       \tag{5}
~~~

The original integer traces have been retained. Applying an integral lattice argument directly to a single randomly rotated list would lack that justification.

## Stopping on the surviving indices

Assume for the moment that $N$ exists. By (5) the last jump has magnitude $`O(\sqrt{c_0}+c)`$, so the norm through $N$ is at most $2c/(A\sqrt H)$ on taking $`c_0`$ sufficiently small in terms of $c$. The second bound in (5) is then at most $1/4$ by choosing $c$ small and then $`c_0`$ small enough.

Let $`f_n=(t_n-u_n)/n`$. By the [integer Fourier inequality (2)](../2026-12-22/applying-integer-trace-constraints-before-estimating-the-recurrence.md#an-integer-trace-inequality), $`|f_n|\le\sum_{a\mid n}|f_{n/a}|^2/a`$. The set $I$ is closed under divisors. Hence

~~~math
   \sum_{\substack{n\in I\\n\le N}}|f_nR_n|
     \le \sum_{\substack{q\in I\\q\le N}} |f_q|^2
          \sum_{\substack{a\le N/q\\aq\in I}}\frac{|R_{aq}|}a
     \le \frac14\sum_{\substack{q\in I\\q\le N}}|f_q|^2 .
~~~

Expanding $`|f_n-R_n|^2`$ now proves (1).

## An explicit cutoff independent of the periods

First let $M$ be the product of the periods. The progression $1\bmod M$ lies in $I$. Put $`U=\max_i\ln|z_i|`$, and take a root $w$ of modulus $e^U$. The numbers $`z_i^M`$ are distinct by hypothesis and form the complete root list of a monic irreducible polynomial $`P_M`$ of degree $d$. For $l\ge1$ the Vandermonde interpolation identity at $w^M$ gives

~~~math
   |w|^{1+lM}\le (2e^{MU})^{d^2}
                   \max_{0\le j\lt d}|t_{1+(l+j)M}|.
~~~

Indeed take the coefficients of $`\prod_{z_i\ne w}(T-z_i^M)`$ and divide by $`P_M'(w^M)`$. The sum of absolute coefficients in the numerator is at most $(2e^{MU})^{d-1}$, and the reciprocal denominator is at most $(2e^{MU})^{(d-1)^2}$ since the discriminant is a nonzero integer. Applying this polynomial to the listed traces isolates $w^{1+lM}$.

We have $U\ge H/d\gg d^{-2}$ by the [degree estimate (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md). Taking $`l=\lceil C_1d^5\rceil`$ gives a trace larger in magnitude than $d+(1+(l+d)M)/\sqrt H$ for a sufficiently large absolute $`C_1`$. Indeed the log lower bound after removing the interpolation factor is at least $(l-d^2)MU-d^2\ln2$, which dominates $`\ln M+O(\ln(C_1d))`$ uniformly for $M\ge1$. As $`|v_n|\le d`$, this proves a crossing through $Cd^5M$.

Finally add the periods in increasing order, keeping the threshold for the full list throughout. Suppose the product of those used so far is $M'$. If the next period exceeds $Cd^5 M'$, the existing crossing by this width is unchanged by removing its multiples. No later period changes the prefix either. Otherwise the new product is at most $Cd^5(M')^2$. Starting from one, this proves $N\le (Cd^5)^{2^t}$.

## Sparse representations up to periodic factors

Suppose, as a rational function up to a monomial and constant, that

~~~math
           P(X)=\frac{F(X)}{G(X)}\,Q(X)\prod_{j=1}^t V_j(X^{b_j})
~~~

where $F,G$ are nonzero real Laurent polynomials, $Q$ is a quotient of cyclotomic products and the $`V_j`$ are arbitrary nonzero real rational functions. Put $`k=|\mathop{\mathrm{supp}}F|+|\mathop{\mathrm{supp}}G|-2`$. Then

~~~math
                   \boxed{H\gg\frac{1}{A^2(1+k)^2}.}                \tag{6}
~~~

For $`H>c_0/A^2`$ this is immediate. Otherwise the argument discrepancy of each periodic factor has period $`1/b_j`$ by invariance of its signed root measure, after discarding roots at zero. The [sector count](../2026-12-22/an-inverse-square-bound-in-the-number-of-terms.md#counting-roots-in-sectors) bounds the norm of the discrepancy from $F/G$ by $k/\sqrt{12}$. Apply (2). The individual term counts, degrees and coefficients of all periodic and cyclotomic factors are unrestricted.

For a strict degree record the hypothesis on quotients holds by [the norm to a power field](../2026-12-22/simultaneous-coverage-at-rational-trace-steps.md#the-different-fields-behind-one-word). Thus even allowing these corrections, a bounded number of terms and periods along a sequence of successively smaller records would suffice for a uniform gap. Establishing such representations, or comparable upper bounds for (2), remains open.
