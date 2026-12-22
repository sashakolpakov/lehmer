# The integer sums of the symmetric difference of two circuits

Let $\alpha$ be a nontorsion algebraic unit, $d$ its degree, $H=\ln M(\alpha)$ and $O$ the ring of integers of $\mathbb Q(\alpha)$. For a finite set $S$ of integers write

~~~math
     jS=\{s_1+\cdots+s_j:s_i\in S\},\qquad 0S=\{0\}.
~~~

These sums use the **exponents themselves**, with repetition. They have no modulus.

A circuit of powers is an inclusion-minimal set of exponents supporting a nonzero signed relation, with coefficients $0,\pm1$. Consider distinct circuits $`C_1,C_2`$ whose symmetric difference $S$ is dissociated at $\alpha$. The [two overlapping equations](two-minimal-relations-whose-symmetric-difference-is-dissociated.md#the-two-overlapping-equations) give

~~~math
                      \sum_{s\in S}\alpha^s\in2O .
~~~

In fact every signing has this divisibility, although none gives zero. We show that this forces the integer sets $jS$ to grow at least as $\exp(c\sqrt j)$ up to a cutoff controlled by the span of the exponents. This gives a quadratic lower bound in the parameter $L$ of the first dissociated failure unless its circuits have large integer sumsets.

## A bound on every integer sumset

More generally let $Q$ be a nonzero Laurent polynomial over $`\mathbb F_p`$ for any prime $p$, with support $S$, and suppose $Q(\alpha)=0$ in $O/pO$. Write

~~~math
    E=\max S-\min S,\qquad \kappa=EH/d,\qquad R_j=|jS|.
~~~

A single monomial cannot vanish since $\alpha$ is a unit. There is an absolute $c>0$ such that for **every** integer $D\ge1$,

~~~math
 \boxed{\displaystyle
      R_D\ge \min\left\{\frac1{128 D^2\kappa},
                     \frac{c}{D+1}\exp(2\sqrt{D\ln2})\right\}.}       \tag{1}
~~~

One consequence for $`s=|S|`$ and $`|S+S|\le K s`$ is

~~~math
          \boxed{\displaystyle
           \kappa\gg_K
            \frac{1}{s\big(\ln(2s)\big)^{2\lfloor K^5\rfloor+4}} .}   \tag{2}
~~~

For example a minimal polynomial of degree $d$ whose nonzero coefficient positions modulo one prime have bounded doubling has a lower bound of this order on $H$ itself. The [earlier estimate for arbitrary supports](../../research/lehmer-mahler-measure/every-fixed-number-of-short-powers-extends-to-an-integral-basis.md) gives $\exp(-O(s\ln(2s)))$. The advantage of (1) is that it depends on the growth of the actual sumsets of positions, even if $s$ is large.

## All the powers of the congruence in one basis

Translate $S$ to start at zero and scale the polynomial to be monic. Lift to a monic polynomial $F$ in $\mathbb Z[X]$ with that same support, so $F(\alpha)\in pO$. Fix $j\ge1$, put $`R=R_j`$ and use the $R$ monomials on $jS$. Let $r$ be the rational rank of their values at $\alpha$. The number of dimensions lost satisfies

~~~math
                              R-r\le64j\kappa R^2.                    \tag{3}
~~~

Indeed in the complex coefficient space project orthogonally onto the polynomials on $jS$ divisible by the minimal polynomial. This space has dimension $R-r$ by rational polynomial division and extension of scalars. A projected coordinate vector with diagonal entry $a>0$ has norm $\sqrt a$, maximum coordinate magnitude at least $a$ and sum of absolute coordinates at most $\sqrt{Ra}$. The [coefficient correlation inequality (1)](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md) applied at degree at most $jE$ gives $j\kappa\ge a/(64R)$. Sum over the diagonal to obtain (3).

For $u\in jS$ let $b(u)$ be the largest number of copies of $E$ in a presentation of $u$ as a sum of $j$ elements of $S$. Replace the monomial $X^u$ by

~~~math
                           X^{u-b(u)E} F(X)^{b(u)} .
~~~

This is a unitriangular integral change of basis. All exponents in the replacement are in $jS$, and the highest exponent is $u$. Moreover

~~~math
       \sum_{u\in jS} b(u)=\sum_{i=0}^{j-1}R_i .                     \tag{4}
~~~

Indeed $b(u)\ge l$ holds exactly on $lE+(j-l)S$, with $lE$ a single integer.

Evaluate the original monomials at all $d$ conjugates. This matrix has rank $r$ since the embedding matrix of the power basis is invertible. Fix a nonzero $r$-row, $r$-column minor $B$ and work in a normal closure. In the new matrix each column $u$ is divisible by $p^{b(u)}$ in its ring of integers. Thus all maximal minors, including $B$ by the integral inverse change of basis, are divisible by at least the power of $p$ with exponent

~~~math
                     V=\max\left(0,\sum_{i=0}^{j-1}R_i-j(R-r)\right).
~~~

At most $R-r$ columns are omitted in any such minor, each costing at most $j$ in (4). This uses all levels of divisibility even when the original columns are dependent.

Take the norm of $B$ and divide its logarithm by the degree of the normal closure. The result is at least $V\ln p$. For the upper bound use the **original** monomials. The row at a conjugate $z$ has norm at most $`\sqrt r\max(1,|z|)^{jE}`$. Each selected row visits all conjugates equally often, so Hadamard gives

~~~math
                      V\ln p\le r\left(\tfrac12\ln r+j\kappa\right).
~~~

Together with (3) this proves

~~~math
     \sum_{i=0}^{j-1}R_i
        \le R_j\left(\frac{\ln R_j}{2\ln2}
                    +\frac{j\kappa}{\ln2}+64j^2\kappa R_j\right).     \tag{5}
~~~

## From cumulative growth to a single coefficient

Suppose $`128D^2\kappa R_D<1`$. Since the sumsets are nested, the last two terms in parentheses in (5) sum to at most one for $1\le j\le D$. With $a=2\ln2$, let $`U_j=\sum_{i=0}^j R_i`$ and $`z_j=\ln U_j+2a`$. Then

~~~math
          U_j/R_j\le z_j/a,\qquad
          z_j-z_{j-1}=-\ln(1-R_j/U_j)\ge a/z_j .
~~~

Consequently

~~~math
       z_j^2-z_{j-1}^2\ge2a-a^2/z_j^2\ge a .
~~~

First use the last bound to get $`z_j^2\ge aj`$. Summing the stronger inequality now gives $`z_D^2\ge 2aD-O(\ln(D+1))`$. Since $`U_D\le(D+1)R_D`$, this proves (1).

## Bounded doubling and different progression strides

For (2) put $B=S-S$. The Plünnecke bounds give $`|B|\le K^2s`$ and $`|3S-2S|\le K^5s`$. To recall the argument, choose $Z\subseteq S$ nonempty minimizing $`|Z+S|/|Z|`$. The [translate argument for (6)](../2026-12-21/the-index-of-a-powered-order-in-ordinary-binary-sums.md#repeated-generating-lists-in-a-finite-abelian-group) gives $`|Z+iS|\le K^i|Z|`$. For each difference $u-v$ in $iS-jS$ fix one pair of representatives. The pairs $(u+z,v+z)$ for $z\in Z$ are disjoint between different differences. Thus $`|iS-jS|\le K^{i+j}|Z|`$.

Choose a maximal disjoint family of translates $y+S$ with $y$ in $2B$, and write $Y$ for their indices. They lie in $3S-2S$, so $`|Y|\le K^5`$. Maximality gives $2B\subseteq Y+B$. Since $0\in S$,

~~~math
          DS\subseteq DB\subseteq (D-1)Y+B,\qquad
          R_D\le D^{\lfloor K^5\rfloor} K^2s .
~~~

Take $`D=\lceil C_K\ln^2(2s)\rceil`$ with $`C_K`$ sufficiently large. The last upper bound is strictly smaller than the second term of (1), proving (2) from the first.

For another application suppose $p=2$ and $S$ is the symmetric difference of $t$ arithmetic progressions in $[0,E]$ with **arbitrary individual strides**. Include singleton errors as progressions of stride one. Then

~~~math
                           \kappa\ge\exp(-O(t\ln(2t))).                \tag{6}
~~~

Indeed multiply $Q$ by the product of $`1-X^{q_i}`$ over the $t$ strides, taken positive. The result is nonzero over $`\mathbb F_2`$ and still vanishes at the reduction of $\alpha$. Its span is at most $(t+1)E$. Each progression contributes only its two boundary monomials after multiplication by its own binomial. Hence every surviving exponent is a boundary exponent plus a subset sum of strides. The $D$-fold sumset has size at most $(D+1)^{3t}$ by counting multiplicities of the $2t$ boundaries and $t$ strides. Apply (1) with $D=\lceil C t^2\ln^2(2t)\rceil$, for a sufficiently large absolute $C$. This proves (6) without charging separately for the exponentially many terms in the product.

## The first dissociated failure

Suppose $m$ is the shortest positive width at which the maximum dissociated size $r$ of the powers of some nontorsion unit satisfies $`Lr<m`$, where $L$ is a positive integer. Let $L\to\infty$ through finite cases. Take any witness $\alpha$. We have $m=rL+1$ and $H\le(\ln3+o(1))/L$ by [the integer crossing and the measure estimate (6)](prime-and-composite-degree-drops-at-the-first-dissociated-failure.md#the-degree-cost-when-there-is-a-saving).

Use only the first $8r+1$ sites. Their maximum dissociated size is at most $r$. They are distinct up to sign. The [two-circuit theorem (1)](two-minimal-relations-whose-symmetric-difference-is-dissociated.md#the-finite-obstruction) gives two circuits of union size at most $r+2$ there with dissociated symmetric difference $S$. Their parity congruence has $\kappa\le8rH/d$. Put $X=dL^2/m$. For this same pair at **all** integers $D\ge1$, (1) gives

~~~math
         \boxed{\displaystyle
            |DS|\gg\min\left(\frac X{D^2},
                        \frac{\exp(2\sqrt{D\ln2})}{D+1}\right).}     \tag{7}
~~~

In particular if $X\to\infty$, taking $D=\lceil(\ln X)^2\rceil$ gives $`|DS|\gg X/(\ln X)^4`$. A maximal dissociated subset of $S$ as a set of **ordinary integers** therefore has size at least

~~~math
                      \left(\tfrac12-o(1)\right)
                         \frac{\ln X}{\ln\ln X} .
~~~

In fact if that size is $b$, every exponent is a signed sum of these $b$ generators by maximality, so $`|DS|\le(2D+1)^b`$. If the differences can always be chosen to have bounded such $b$, or to be symmetric differences of boundedly many progressions as in (6), then $m\gg dL^2$ with a constant depending on the bound. In either case the general [lower estimate (6)](prime-and-composite-degree-drops-at-the-first-dissociated-failure.md#the-degree-cost-when-there-is-a-saving) has power $4/3$ in place of two before this restriction.

## A consequence at each unit without a first failure hypothesis

Let $P$ be the minimal polynomial, and put

~~~math
              B=1+\max\left(0,\ln d-\frac1d\ln|\mathrm{disc}\,P|\right).
~~~

For all sufficiently small $H$ there is a pair as above within the first $\lceil C dB\rceil$ positions, for an absolute $C$. The estimate (7) holds for this pair with $X=1/(BH)$.

Indeed let $w=\lceil C dB\rceil$. In the [power basis volume bound (4)](the-degree-price-of-a-first-drop-in-ordinary-binary-sums.md#counting-with-the-change-of-basis-retained) retain the factor $`|\mathrm{disc}\,P|^{-1/2}`$ from the reciprocal of the absolute Vandermonde determinant. This bounds the log number of ordinary binary sums at width $w$ above by

~~~math
                  wH+d\left(\ln(w/d)+\tfrac12 B+O(1)\right).
~~~

This is less than $w(\ln2)/8$ by taking $C$ large and $H$ small. A dissociated set gives at least two choices per site, so its size is less than $w/8$. Apply the same two-circuit theorem and use $\kappa\le wH/d\ll BH$ in (1).

Thus bounded integer dissociated size for these symmetric differences would force $H\gg1/B$, in particular $H\gg1/\ln(2d)$, with constants depending on that bound. If $H\ln d\to0$ the differences necessarily have unbounded integer dissociated size. The argument leaves open large additive dimension of the differences, as well as widths at which the first term in (7) is small. It gives no uniform gap yet.
