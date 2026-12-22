# Charging the decreases of the binary rate

Let $`S_m(\alpha)`$ be the log number of distinct sums of subsets of
$1,\alpha,\ldots,\alpha^{m-1}$. Take the minimum over nontorsion
algebraic units and write

~~~math
   n_j=2^j,\qquad s_j=\frac{1}{n_j}\min_\alpha S_{n_j}(\alpha),
   \qquad T_j=\ln(1/s_j),\qquad b_j=T_j-T_{j-1}.
~~~

We have $`0\le b_j\le\ln2`$ by concatenation and inclusion. For $`s_j`$
sufficiently small let $`d_j`$ be the **largest** degree of a minimizer.
This exists because a collision gives a nonzero polynomial of degree
less than $`n_j`$ with that root. These rates are also the
[ordinary minima in a prime cycle](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths)
at prime bit length $`n_j^2`$ for large $j$.

## An independent polynomial comparison at each level

For a monic integer polynomial $P$ of degree $r$ with unit constant
coefficient let $`H_P=\ln M(P)`$ and let $`E_P(k)`$ be the log Euclidean
volume of the first $k$ coefficient shifts of $P$ less $`kH_P`$. Define

~~~math
   k_r=\lceil r\ln(2r)\rceil,\qquad
   B(t)=\min_{0\lt H_P\le e^{-t}}\big(r+E_P(k_r)\big).
~~~

Products, repeated factors and cyclotomic factors are allowed. The
excess is nonnegative by orthogonalization and Jensen, and an upper
bound for the objective bounds the degree. With bounded degree and
measure there are only finitely many possible polynomials. Use infinity
for an empty minimum. The quantity $B(t)$ makes no reference to the
binary widths.

Give each level $`t\in I_j=(T_{j-1},T_j]`$ to its first crossing $j=j(t)$.
For each sufficiently large real $a$ and any $R>0$,

~~~math
 \boxed{\displaystyle
  \left|\{t\in[a,a+1]\cap\bigcup_j I_j:
          B(t)\le R d_{j(t)}\}\right|
      \ll R\frac{e^{-a/3}}a+e^{-a}.}                                  \tag{1}
~~~

Bars denote length. In particular the part of the total logarithmic
decrease where $`B(t)\le e^{t/3}d_{j(t)}`$ is $O(\ln(2+X))$ up to level
$X$. For each $\epsilon>0$ the part where
$`B(t)\le e^{t/3}d_{j(t)}/(\ln t)^{1+\epsilon}`$ has **finite total
length** above any sufficiently large fixed level. The statement includes crossings during which
the polynomial attaining $B(t)$ changes arbitrarily often.

For a version using degrees alone let $D(t)$ be the least degree of
a nontorsion unit of log measure at most $e^{-t}$. Since
$B(t)\ll D(t)\ln(2D(t))$ as proved below, (1) gives, for $L>0$,

~~~math
 \left|\left\{t\in[a,a+1]\cap\bigcup_j I_j:
   d_{j(t)}\ge L\frac{D(t)\ln(2D(t))}{t e^{t/3}}\right\}\right|
          \ll L^{-1}+e^{-a}.                                        \tag{2}
~~~

For example, on levels with $\ln D(t)\le C t e^{t/3}$ the portion of
each unit interval where the minimizing degree exceeds $M D(t)$ is
$`O_C(1/M+e^{-a})`$. This compares actual binary minimizing degrees with
strict degree records even if they change at different times.

## Testing one polynomial at the preceding width

For $`t\in I_j`$ sufficiently large, $`n=n_j`$, we claim

~~~math
             t-T_{j-1}\ll \frac{B(t)}{n s_j}+j^{-4}.                 \tag{3}
~~~

Choose a polynomial attaining $B(t)$ and take a nontorsion root
$\beta$. Such a polynomial exists since the minimal polynomial of a
binary minimizer has log measure at most $`s_j`$ by the
[small-rate estimates (4)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime).
Put $m=n/2$. When $r\ge m$ the trivial count suffices. Otherwise the
[recurrence bound (8)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space)
gives

~~~math
             m s_{j-1}\le S_m(\beta)
                   \le m H_P+O(r+E_P(m-r)).
~~~

Indeed a remainder modulo $P$ determines the reading at $\beta$.
If $n/r\le j^8$, then $\ln r\asymp j$. For $`m-r\le k_r`$ use monotonicity
of excess. For $`m-r>k_r`$ apply the
[width comparison (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test)
with both shorter parameters equal to $`k_r`$. Its logarithm ratio
is $O(1)$ since $\ln(n/r)\le8\ln j$ and $`\ln(k_r/r)\asymp\ln j`$.
This bounds the error by $`O(r+E_P(k_r))`$.

If $n/r>j^8$, instead pack the readings in the embeddings of $\beta$.
Each coordinate has modulus at most $`m\max(1,|\sigma\beta|)^m`$.
Partition the real axes and complex planes into intervals and squares
of diameter less than one. Each product cell contains at most one
reading by the integral norm of a nonzero difference, giving

~~~math
   S_m(\beta)\le mH_P+O(r\ln(2n))\le mH_P+O(n j^{-7}).
~~~

In all cases use $`s_{j-1}-H_P\ge s_{j-1}-e^{-t}\ge s_j(t-T_{j-1})`$.
Since $`s_j\gg j^{-3}`$ by the
[degree bound (3)](the-second-term-in-the-fourth-root-bound.md)
applied to a minimizing unit, division and minimization give (3).

For the claimed discriminant refinement, test $B(t)$ on the minimal
polynomial $P$ of any eligible unit of degree $r$. The
[remainder determinant bound (8)](the-radial-contribution-and-the-largest-folded-minor.md)
at total width $`k_r+r`$ gives

~~~math
  B(t)\le r+E_P(k_r)
     \le \tfrac12(r\ln r-\ln|\mathop{\mathrm{disc}}P|)
                      +O(r\ln\ln(8r)).
~~~

Thus one may replace $D(t)\ln(2D(t))$ in (2) by the minimum over such
polynomials of $`r\ln\ln(8r)+(r\ln r-\ln|\mathop{\mathrm{disc}}P|)_+`$.

## Charging to the next decrease

At the binary minimizer of degree $`d_j`$ the
[two-block and degree estimates (4), (8)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime)
give

~~~math
        \frac{d_j}{n_j s_j}\ll
          \frac{e^{-T_j/3}}{T_j} b_{j+1}.                            \tag{4}
~~~

In fact their excess $X$ is bounded above by a constant times
$`2n_j(s_j-s_{j+1})`$, and $`d_j\ll X s_j^{1/3}/T_j`$.
By (3) the part of $`I_j`$ counted in (1) lies in an initial segment
of length at most

~~~math
               C R\frac{e^{-T_j/3}}{T_j} b_{j+1}+ C j^{-4}.
~~~

For $`I_j`$ meeting $[a,a+1]$ we have $`a\le T_j\le a+1+\ln2`$.
The sum of the corresponding $`b_{j+1}`$ is at most $1+2\ln2$ by
telescoping. Also $`s_j\gg j^{-3}`$ forces $j\gg e^{a/3}$, so the sum of
the last errors is $O(e^{-a})$. This proves (1).

At the right endpoints one can sum the ratios themselves after
removing an arbitrarily small polynomial error. For any fixed $A>1$,
some $`C_A`$ satisfies

~~~math
 \boxed{\displaystyle
   \sum_{a\le T_j\lt a+1}
      (b_j-C_A j^{-A})_+
      \frac{T_j e^{T_j/3}d_j}{B(T_j)}\ll_A 1.}                      \tag{5}
~~~

Indeed replace the split at $j^8$ in (3) by $j^{A+4}$. The ratio of
logarithms is still $`O_A(1)`$ and packing costs $O(j^{-A})$ after
division. Set $`t=T_j`$ in this estimate and use (4) term by term.

In particular, to bound the sum of the $`b_j`$ it suffices, for any
fixed $\epsilon>0$, to bound it over the indices with

~~~math
        B(T_j)>\frac{e^{T_j/3}}{(\ln T_j)^{1+\epsilon}}d_j
             \qquad(T_j\text{ sufficiently large}).
~~~

Indeed monotonicity of $B$ and $`|I_j|\le\ln2`$ put every omitted interval
in the summable part of (1) with an absolute constant adjustment to
the threshold. The estimate does not control the sum on the retained
indices, which can include minimizers of degree $`D(T_j)`$ itself.
