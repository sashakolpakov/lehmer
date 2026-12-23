# All integer patterns on one step at the full logarithmic height

## A single progression in the binary differences

Take an integer $d$, a prime $p$ of $d^3$ bits, and $x$ of order at least $d^3$ modulo $p$. Write

~~~math
       A_j=\sum_{i=0}^{j-1}\{0,x^i\},\qquad
       m=d^2,\qquad D=A_m-A_m,\qquad s=\frac{\ln |A_m|}{m}.
~~~

Suppose two different digit words on $1,x,\ldots,x^d$ with digits $0,\ldots,2^d-1$ give the same value and $s\le1/100$. In particular these inputs pass the [two finite tests (1)](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#one-common-nonzero-difference). Put $`B_d=2^{\lfloor d^2/2\rfloor}`$. Let

* $L$ be the greatest integer $`R\le B_d`$ for which **one** nonzero $w$ has $jw\in D$ for every integer $`|j|\le R`$,
* $U$ be the greatest height $`\max(a,b)\le B_d`$ of **one** reduced fraction $a/b$ with positive numerator and denominator for which $aw,bw\in D$ for some nonzero $w$.

Let $r\le d$ and $H$ be the degree and log Mahler measure of the unit given by the [common algebraic reading](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#a-common-algebraic-reading-from-the-two-tests).

**Theorem.** Uniformly at all sufficiently large $d$,

~~~math
  \boxed{\displaystyle
      \frac{mH}r-O(\ln d)\le\ln L\le\ln U
          \le\frac{mH}r+O(\ln d).}                                    \tag{1}
~~~

Thus finding a *single* ratio of height $R$ guarantees one common progression through $R/d^C$ for an absolute $C$. The step may change. The following lower bounds use only the finite input.

~~~math
    \ln L\ge ds-O(\ln d),\qquad
    \ln L\ge (9/4-o(1))d\left(\frac{\ln\ln d}{\ln d}\right)^3 .        \tag{2}
~~~

This removes the restriction on how many integers can be prescribed in the [list estimate (7)](a-common-step-for-prescribed-integer-patterns-in-binary-differences.md#prescribing-more-coefficients-at-almost-the-full-height). The uniform bound $\ln L\gg d$ remains open.

In fact, for any integer $`1\le R\le B_d`$ there is a set $W$ containing zero such that

~~~math
 \begin{aligned}
       \ln |W|&\ge mH-r\ln R-O(r\ln(2d)),
       \\ \sum_{w\in W}\sum_{i=0}^{r-1} b_{w,i}x^i w &\in D
      \quad\text{for all integers }b_{w,i}\text{ with }
                    \sum_{w,i}|b_{w,i}|\le R .
 \end{aligned}                                                        \tag{3}
~~~

In particular for fixed $`0<\epsilon<1`$ we may choose a single set of at least $`|A_m|^{\epsilon-o(1)}`$ parameters such that **all** their pairwise differences work for **every** integer of magnitude at most $\exp((1-\epsilon)ds)$. Use twice that budget in (3), rounding up. There is also a proper grid of log size $mH-O(r\ln(2d))$ in $D$, with directions $w,xw,\ldots,x^{r-1}w$. Here the representation as a difference of two bit strings may depend on the target. Obtaining a [common translation into the sumset itself](a-common-grid-in-the-differences-at-the-quadratic-width.md#prescribing-bits-after-the-grid-is-fixed) is stronger and is established there under the extra condition $H\ln d\le c$. The [oblique cube argument](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-grid-inside-a-translate-of-the-binary-sums) also gives that translation for $H\le10^{-6}$ with no logarithmic condition.

## Passing the threshold of two

We first evaluate the [tensor covering bound (2)](a-binary-grid-at-slow-rates-by-tensoring-the-rank-comparison.md#a-covering-bound-for-the-relation-lattice). Take $\lambda=0.011$ and $j/m\le0.0001$. The bound on the covering radius is strictly below $1.99$.

Indeed for every $\delta\ge-\lambda$ the quantity $\rho$ there satisfies

~~~math
       0\le\rho\le1,\qquad
       \rho\le 3(\delta+\lambda+j/m)+6\lambda\le 3\delta+0.0993 ,
~~~

by the weighted square inequality. Put $z=3(2\rho-\rho^2)/8$. The tangent to $\ln(1+z)$ at $z=1/8$, with $`\ln(9/8)<0.118`$, gives

~~~math
 \begin{aligned}
     \tfrac23\ln(1+z)-\delta
      &\le \tfrac23(0.118-1/9)+0.0331+\rho/9-2\rho^2/9
      \\ &\le \tfrac23(0.118-1/9)+0.0331+1/72 < 0.052 .
 \end{aligned}
~~~

For an elementary check on the prefactor, use $`\Gamma(4/3)=3\int_0^\infty t^3 e^{-t^3}\,dt`$. Truncate at two and use the odd Taylor polynomial of order 41 in $t^3$. Then

~~~math
 \Gamma(4/3)\ge 3\sum_{a=0}^{41}
             \frac{(-1)^a\,2^{3a+4}}{a!(3a+4)}>0.892 .
~~~

Consequently the bound is at most
$`\pi e^{2/3+0.052}/(2\cdot 6^{1/3}\cdot0.892)<1.99`$.
For example one may use $`\pi<3.1416`$, $6^{1/3}>1.8171$ and the exponential series through order ten with a geometric bound for the tail.

## Applying the covering bound to the common grid

The [first sign and full linear estimates (3)](a-common-step-for-prescribed-integer-patterns-in-binary-differences.md#partition-into-disjoint-masks) show

~~~math
                 H\le s\le H+\frac r m\ln(1+2m).
~~~

In particular $H\le0.01$. Use the [short multiplier construction (4)–(7)](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices) with $\lambda=0.011$ and $`M=\lceil C_0r\ln(2r)/H\rceil`$. The proof there for fixed $\lambda$ works since $\lambda-H\ge0.001$, increasing the absolute constant $`C_0`$ if needed. It gives a multiple $Q=PA$ of the minimal polynomial $P$ of degree $r$, a nonzero short multiplier $G$ divisible by $A$ and not by $P$, and a width $`M\le j<2M`$. The dual determinant and successive shift bounds there are exactly the hypotheses of the tensor covering bound. We have $j/m=o(1)$ uniformly since $1/H\ll\ln^3(2r)$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and finiteness at bounded degree.

Let $V$ have as columns the first $m$ powers modulo $Q$ in the power basis. If $u$ is an integral point of $V[-1/100,1/100]^m$, take an integral preimage using the initial basis columns. Subtract a relation within sup distance $1.99$ of the difference between this preimage and one in the small real box. Every resulting coordinate is integral and has magnitude strictly below two. Thus every such $u$ is represented with digits $-1,0,1$.

This is the entire rounding input needed for the [construction of the steps (9)](a-common-grid-in-the-differences-at-the-quadratic-width.md#constructing-all-steps-and-all-their-combinations), with $\epsilon=1/100$. That construction and its norm checks give (3) and properness. Taking $R=\lfloor\exp(mH/r-C\ln(2d))\rfloor$ with $C$ sufficiently large gives a nonzero step. This choice is within the search limit since $H\le0.01$, and it exceeds $r$ eventually by the degree bound. Using coefficients through $\lfloor R/r\rfloor$ on that step gives the claimed grid.

The upper bound in (1) follows from the [norm obstruction (13)](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#uniform-bounds-for-each-fraction) with $J=1$. The estimates for $s$ and the degree bound give (2), since $r\le d$. This proves the theorem.

## What the Abel limit detects

Define a sequence entirely by the finite tests at the start of this note. Let $`b_d`$ be the minimum of $1/100$ and all values of $(\ln L)/d$ for inputs at size $d$. Use $1/100$ when there are no inputs. Let $`H_*`$ denote the infimum of the log Mahler measures of all nontorsion algebraic units. Then

~~~math
 \boxed{\displaystyle
     \lim_{d\to\infty} b_d
       =\lim_{z\uparrow1}(1-z)\sum_{d\ge1}b_d z^d
       =\min(H_*,1/100).}                                             \tag{4}
~~~

Indeed (1) gives $`b_d\ge\min(H_*,1/100)-O(\ln d/d)`$. If $`H_*<1/100`$, take any fixed unit $\beta$ of log measure $`H<1/100`$ approaching the infimum. The [construction at every sufficiently large size](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#realizing-large-delays-at-every-size) gives an input of unchanged measure and $`r=d-O_\beta(1)`$. It passes the stronger size test $s\le1/100$ by packing. At these inputs (1) gives $`b_d\le H+O_\beta(\ln d/d)`$. This proves ordinary convergence. Summing against $(1-z)z^d$ gives the Abel limit by splitting off any fixed initial segment.

There is a finite-group test even at equality. For fixed $`0<c\le1/100`$ let $`a_d(c)`$ be one if $`db_d\ge cd-(\ln d)^2`$ and zero otherwise. If $`H_*\ge c`$, the lower estimate gives eventual success. If $`H_*<c`$, use one fixed $\beta$ with $`H<c`$ for eventual failure. Thus

~~~math
       \sum_{d\ge1} a_d(c) z^d
          =\frac{\mathbf 1_{\{H_*\ge c\}}}{1-z}
                        +\text{a polynomial}.                         \tag{5}
~~~

The reverse implication from a positive Abel limit to a positive uniform bound here uses the input at **every** large size. A general bounded sequence may have positive Abel limit and infinitely many zero terms. The open step is to prove a positive limit in (4), or a pole in (5) for any one fixed $c>0$. The estimates furnish no finite cutoff on the polynomial in (5).

## Reading the limit inside the original sumset

For a purely binary version replace $1/100$ throughout the input bound and (4)–(5) by $10^{-6}$. For each input let $L'$ be the greatest integer $`1\le R\le B_d`$ for which there are a single $y$ and a single nonzero $w$ such that

~~~math
                  \{y,y+w,\ldots,y+Rw\}\subseteq A_m
~~~

even after prescribing bits arbitrarily at any positions whose pairwise distances are at least $\lceil d(\ln(2d))^5\rceil$. Require the same $y,w$ to work for every prescription, allowing the representing words to depend on it. Use $L'=1$ if there is no such progression.

Then (1) holds with $L'$ in place of $L$, and (4)–(5) hold with this replacement and the new cutoff. Indeed $L'\le L$ by subtracting the first point. Since $H\le s\le10^{-6}$, the [grid with arbitrary local prescriptions](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#a-progression-inside-the-sumset-after-fixing-digits) supplies the lower bound in (1) by the same choice of $R$. The required window there has length $O(d\ln^4(2d))$ and eventually contains at most one prescribed site. The identical argument with the units $\beta$ proves the two limits. Even if we drop all prescriptions the result is unchanged, by the same two bounds.
