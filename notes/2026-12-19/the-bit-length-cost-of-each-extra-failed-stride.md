# The bit length cost of each extra failed stride

A collection of strides at one multiplier has a cost measured by the first width where a binary word can have small support. For example, if $k$ fails and a second prime $q\in[k/2,k)$ coprime to $k$ also fails, at the thresholds below the bit length must be at least $(1-o(1))q$ times that first width. Before that point there are exponentially many different marked sums on the scale $n/k$. A [separate estimate](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#what-happens-at-a-root) raises this to the scale $n$ at a prime stride. We also compute the exact first width in a finite version with a larger prime and the same explicit bound on the binary count.

The thresholds are selected by a condition on finitely many degrees. If the infimum of positive log Mahler measures is zero, they include arbitrarily long intervals of consecutive integers. The results do not exclude the existence of those intervals.

## Counts at one multiplier

Take integers $k\ge68$ and $n\ge1$, and an odd prime $p$ of bit length at least $n$. Write $u=(\ln 2)/k$. At $x\in\mathbb F_p^\times$ write $y=x^k$ and require that $y$ have order at least $n$. Write $S_m(z)$ for the natural log of the number of binary subset sums on $1,z,\ldots,z^{m-1}$. Put

~~~math
 T_q(x)=\left\{\sum_{i=0}^{n-1} c_{qi}x^{qi}:
       \sum_{j=0}^{qn-1}c_j x^j=0,\quad c_j\in\{-1,0,1\}\right\},
                \qquad \tau_q=\ln|T_q(x)|.
~~~

Failure at stride $q$ means $\tau_q=0$. Assume

~~~math
                              S_n(y)\lt nu .                              \tag{1}
~~~

When $p$ has exactly $n$ bits, failure at $k$ implies (1) by [recovering the classes](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#recovering-all-classes-by-peeling-off-just-the-first-one). In a larger field we impose (1) separately.

Let $v=v_k$ be the least positive $m$ for which some nontorsion algebraic unit $\beta$ satisfies $S_m(\beta)<mu$. Equivalently, for large $k$ this is the [first binary crossing in prime cycles](all-strides-at-the-first-binary-crossing.md#the-unrestricted-width-and-its-realization) tested at primes of $m^2$ bits and order at least $m^2$. We shall show that (1) implies

~~~math
                         v\le (1+o(1))n                              \tag{2}
~~~

uniformly as $k\to\infty$, with no other hypothesis. Thus the first width changes by a factor tending to one if the prime may have **any** bit length at least the tested width, with order at least that width.

For the next statements fix an absolute $B>0$ and use the thresholds $k$ satisfying $v<\infty$ and

~~~math
          H(\gamma)=\ln M(\gamma)\ge(1-Bk^{-1/3})u
          \qquad(\gamma\text{ a nontorsion unit of degree }\le v).    \tag{3}
~~~

If the gap vanishes, the [interval selection argument](all-strides-at-the-first-binary-crossing.md#selecting-entire-intervals-of-thresholds) gives a fixed $B$ and arbitrarily large $K$ for which (3) holds at every integer $K-K^{2/3}\le k\le K$. All subsequent asymptotics are uniform as $k$ tends to infinity subject to (3), with constants allowed to depend on $B$.

## A lower bound even with nonzero answers

Choose a list of additional strides $q_1,\ldots,q_h$ between $k/2$ and $k$ and put

~~~math
 \begin{aligned}
      a&=\min_i q_i,\qquad R_0=1,\qquad
      R_i=\mathop{\mathrm{lcm}}(k,q_1,\ldots,q_i)/k,\qquad R=R_h,
      \\ F&=\sum_{i=1}^h (R_i-R_{i-1})\tau_{q_i}.
 \end{aligned}
~~~

Assume $R>1$ and let $\ell$ be the smallest prime dividing $R$. The list can be put in **any** order.

**Theorem 1.** For some $\epsilon_k\to0$, if $n\le(1-\epsilon_k)Rv$ then

~~~math
       \boxed{\displaystyle
             F\ge (1-O(k^{-1/3}))\,\frac{an}{k}\,
                          \min\{(\ell-1)u,1/200\}.}                   \tag{4}
~~~

For example at one additional prime $q\in[k/2,k)$ coprime to $k$, we have $R=\ell=q$. Thus (4) gives $\tau_q\ge(1-o(1))n/(200k)$ before the indicated length. More generally simultaneous failures require

~~~math
        \mathop{\mathrm{lcm}}(k,q_1,\ldots,q_h)
                            \le (1+o(1))kn/v .                        \tag{5}
~~~

In particular at most $(1+o(1))\ln(n/v)/\ln k$ additional distinct primes coprime to $k$ can fail in this range if $n\ge v$, with an additive $o(1)$ allowed. Taking all strides from $\lceil k/2\rceil$ through $k$ gives the lcm of $1,\ldots,k$ since each has a multiple in the upper half. Thus (5) charges the whole lcm against the first width at the **largest** stride.

## Exact first occurrence in a larger prime field

Use primes of exactly $(kn)^2$ bits, keeping (1). Define $\omega_k$ by linear interpolation between widths $v-1$ and $v$,

~~~math
       \omega_k=v-1+\min_{\beta:\ S_v(\beta)\lt vu}
          \frac{S_{v-1}(\beta)-(v-1)u}
               {u+S_{v-1}(\beta)-S_v(\beta)} .                        \tag{6}
~~~

The minimum is over nontorsion units. This is a finite set of conjugacy classes since a binary collision gives a nonzero signed polynomial of degree below $v$. Every numerator is nonnegative and strictly smaller than its denominator. In particular $v-1\le\omega_k<v$.

**Theorem 2.** For all sufficiently large $k$ satisfying (3) and every list as in Theorem 1, the first integer $n$ admitting (1), failure at $k$ and failure at every listed stride in this larger field test is exactly

~~~math
                       \boxed{\lfloor R\omega_k\rfloor+1.}            \tag{7}
~~~

For a nonempty list, (1) alone gives (4) throughout $n\le R\omega_k$ under (3), without assuming any failures. For the empty list take $R=1$ in (7). For each list the test of $n>R\omega_k$ at either adjacent integer in the interpolation range can be made by comparing integer powers of binary counts. In particular no logarithmic rounding precision assumption is needed.

The upper construction uses the larger prime to preserve the binary partition. It gives no matching upper bound at a prime of $n$ bits.

## Lifting past the first crossing

We give the details of (2), keeping the same lift for later use. We need the following consequences of the [single lift with all masks](simultaneous-failure-of-the-one-class-test-at-a-single-multiplier.md#one-lift-retaining-the-strict-cutoff-and-all-masks). There is a nontorsion algebraic unit $\beta$ reducing to $y$, of log measure $H<u$, with

~~~math
 \begin{aligned}
           S_n(y)&\ge nH+0.38f,\qquad
           S_n(\beta)\le S_n(y)+f\rho,\qquad \rho=S_n(y)/n,
           \\ S_J(\beta)&\le S_J(y)+O(|J|\rho^2\ln(1/\rho))
                                  \qquad(J\subseteq[0,n)).
 \end{aligned}                                                       \tag{8}
~~~

Here $S_J$ uses just the indicated integer positions. The proof uses only $\ln p>(n-1)\ln2$ and the order condition. In detail, take the [polynomial for all shorter words](counting-word-growth-at-all-integer-ratios.md#one-polynomial-for-all-the-shorter-words) at threshold at least $\ln(1/\rho)$ and use its degree $f$. The full remainder count has logarithm at most $S_n(y)+f\rho$ by (10)–(11) there. The overlap bound gives $S_n(y)\ge nH+f(\ln(3/2)-H-\rho)$ as in the single-lift proof. Its last factor exceeds $0.38$ for large $k$. Projection on each mask gives the other bound in (8).

The point is that $f\rho$ can be absorbed even if the crossing in (1) has an arbitrarily small margin. Let $G$ be the gcd of the rows in the native greatest-rank minimizing lattice of width $n$ at $\beta$ and threshold $\ln\sqrt2$, as in the [two-block theorem](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Put $D$ equal to the codimension of that lattice, $H_0=\ln M(G)$ and $X=S_n(\beta)-nH_0$. We have $f\le D$. Indeed the native kernel is contained in the modular kernel, and a greatest-rank minimizer for a smaller kernel is contained in the one for the larger kernel at the same threshold. To see this, take the intersection and sum of the two minimizing lattices, admissible in the smaller and larger kernels respectively. The ranks add, and their log covolumes sum to at most the old sum by projection off the intersection. Both must minimize, so the sum has the same rank as the larger-kernel minimizer and coincides with it by covolume. The construction of $f$ then raises the threshold and increases the width through steps of nonincreasing codimension.

By (8), $S_n(\beta)/n\to0$. The codimension estimate (3) in the two-block theorem gives $D=o(X)$ with $X>0$, so $S_n(\beta)\le nu+o(X)$. By the [later width estimate (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) at this same $G$, uniformly for $n\le j\le 2n$,

~~~math
      S_j(\beta)\le jH_0+X+o(X)
               \le ju-\left(\frac jn-1\right)X+o(X).
~~~

For each fixed $\delta>0$ smaller than one this gives a strict crossing at $j=\lceil(1+\delta)n\rceil$ for all sufficiently large $k$. Thus there is a $j\le(1+o(1))n$ with $S_j(\beta)<ju$, proving (2).

## How the other strides force a small power field

Assume $n\le Rv$. Put $m=\lceil an/k\rceil$ and $z=y^R$. On the first $m$ powers of $y$ refine the positions successively modulo $R_i$. Write $t_j$ for the final class lengths at $0\le j<R$. They are $\lfloor m/R\rfloor$ or $\lceil m/R\rceil$, and are at most $v$ since $m\le Rv$. We have

~~~math
              \sum_{j=0}^{R-1} S_{t_j}(z)\le S_m(y)+F .               \tag{9}
~~~

Indeed each parent class splits into at most $R_i/R_{i-1}$ classes by the residue of the original exponent modulo $q_i$. All original exponents are below $an\le q_i n$. The [successive exposure argument](simultaneous-failure-of-the-one-class-test-at-a-single-multiplier.md#keeping-track-of-possible-nonzero-values) bounds the increase for a parent with $l$ children by $(l-1)\tau_{q_i}$. Fix its total and reveal the child sums in increasing order of the original exponent residues. After the preceding sums have been fixed, subtract the remaining words for two completions, then divide by $x$ to the power of the current residue. The difference in this coordinate after division belongs to $T_{q_i}(x)$. The last child is determined. Summing over at most $R_{i-1}$ parents gives (9), with $S_0=0$.

If $F\ge m/200$ we already have (4). Otherwise set $\gamma=\beta^R$. By (8) on these same classes, with common powers removed,

~~~math
     \sum_{j=0}^{R-1} S_{t_j}(\gamma)
               \le S_m(y)+F+O(m\ln k/k^2)
               \le nu+m/200+O(m\ln k/k^2).                           \tag{10}
~~~

Here $m\ge n/2$. Some positive $t_j$ therefore has rate below $(\ln2)/68$ for all large $k$. A binary collision implies $\deg\gamma<t_j\le v$ and the [Gaussian and binary estimates](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff) imply $S_l(\gamma)\ge lH(\gamma)$ at every length.

Write $E=\mathbb Q(\beta)$, $E'=\mathbb Q(\gamma)$, $e=[E:E']$ and $\eta=N_{E/E'}\beta$. Since $\eta^R=\gamma^e$ and $e H(\gamma)=RH$, grouping the embeddings gives $H(\eta)\le H$ and $\eta$ is nontorsion. Crucially the comparison (3) applies to **every** nontorsion unit in $E'$ even when $[E:\mathbb Q]$ is too large. In particular

~~~math
                  (1-B k^{-1/3})u\le H(\eta)\le H\lt u .
~~~

Also $e\mid R$. Indeed write $g=\gcd(e,R)=ce+bR$ for integers $c,b$. The unit $\alpha=\eta^c\gamma^b\in E'$ satisfies $\alpha^R=\gamma^g$. Its log measure is at most $(g/e)H$, contradicting (3) if $g<e$.

## The cost of any missing dimension

From (8) and the preceding lower bound on $H$ we have $f\ll k^{-1/3}nu$. The [support continuation bound (2)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) gives

~~~math
 \begin{aligned}
       S_m(y)&\le S_m(\beta)\le S_n(\beta)-(n-m)H+\deg(\beta)\ln64
             \\ &\le mH+O(k^{-1/3}nu).
 \end{aligned}
~~~

Here $\deg(\beta)\le f$ and $H<1/100$ for large $k$. If $e<R$ then $R/e$ is an integer at least $\ell$. By (10),

~~~math
             F\ge m(H(\gamma)-H)-O(k^{-1/3}nu)
                  \ge m(\ell-1)H-O(k^{-1/3}nu).
~~~

Since $m\ge n/2$, this proves (4) in this case.

It remains to treat $e=R$. Here $1,\beta,\ldots,\beta^{R-1}$ are independent over $E'$. At the crossing $j\le(1+o(1))n$ from (2), splitting the reading at $\beta$ into classes modulo $R$ gives an exact product. Thus some positive length at most $\lceil j/R\rceil$ crosses at $\gamma$. Hence $j>R(v-1)$. As $v>k$ and the error in (2) is uniform, this case requires $n>(1-\epsilon_k)Rv$ for some $\epsilon_k\to0$. This proves Theorem 1.

## Removing the width error and attaining the interpolation

Take the larger prime in Theorem 2. The lift in (8) preserves **all** binary comparisons through width $n$, since a nonzero signed value there has log absolute norm at most $nH+\deg(\beta)\ln n<\ln p$. Thus $S_n(\beta)<nu$. For the empty list this gives $n\ge v$. Otherwise, to prove (4) up through $R\omega_k$ we only need to revisit $e=R$. Then

~~~math
 S_n(\beta)=(R-i) S_l(\gamma)+i S_{l+1}(\gamma),
                \qquad l=\lfloor n/R\rfloor,\qquad i=n-Rl .
~~~

For $n/R<v$ the strict crossing requires $l=v-1$ and $S_v(\gamma)<vu$. Consequently $n/R$ is strictly above the interpolation point for $\gamma$, and hence above $\omega_k$.

Conversely take $n=\lfloor R\omega_k\rfloor+1$ and a minimizing unit $\delta$ in (6). By (3) its log measure is within $O(k^{-1/3}u)$ of $u$, and $X^b-\delta$ is irreducible over $\mathbb Q(\delta)$ for every positive $b$ by the [root product and Bézout argument](all-strides-at-the-first-binary-crossing.md#the-possible-degrees-of-powers-at-a-first-crossing). Indeed any proper factor gives a nontorsion unit in that field of at most half its log measure.

Choose $\xi^{kR}=\delta$ and set $Y=\xi^k$. We have $[\mathbb Q(Y):\mathbb Q(\delta)]=R$, so interpolation gives $S_n(Y)<nu$, also when $n=Rv$. Every signed zero sum on $kn$ sites at $\xi$ vanishes separately on every class modulo $kR$, by the same independence. In particular it splits modulo each tested stride on its prescribed shorter interval, since each stride divides $kR$.

Finally the field of $\xi$ has degree $D=kR\deg(\delta)\le 2kn$ and $\ln M(\xi)=H(\delta)<u$. Its log discriminant is $O(D\ln(2D))$ by Hadamard on the power basis. Apply the [moving prime estimate (9)](a-uniform-window-for-consecutive-failures-and-moving-strides.md#the-number-of-usable-primes) to the identity extension at bit length $(kn)^2$ to obtain a degree-one reduction with $\delta$ of order greater than $p^{1/3}$. This applies uniformly since $D\ln(2D)=o((kn)^2)$. Every nonzero signed value through width $kn$ at $\xi$ has log absolute norm at most $knH(\delta)+D\ln(kn)<\ln p$. Thus all failures hold at the reduction $x$ of $\xi$, the order condition holds, and (1) follows by reducing $Y$. This proves (7).
