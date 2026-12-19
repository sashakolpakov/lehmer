# Pairing reciprocal branch points and the last positive overlap

There is a uniform exponential bound for binary sums when the lifting unit has no conjugates on the unit circle and its degree times the sum of the squared conjugate logarithms is bounded by any fixed constant. We allow a positive proportion of conjugates on the circle depending on that constant. The proof gives an upper bound on the time of the first zero of the translation overlap even when no single root carries a positive fraction of the log measure.

The gain comes from changing the cuts for an integral square root. Two branch points very close to each other can be joined by a short segment disjoint from an auxiliary disk. The cost in log capacity then has an extra logarithmic denominator.

## A bound using the number of conjugates on the circle

For a reciprocal nontorsion algebraic unit $\beta$ write $d$ for the degree, $s$ for the number of conjugates on the unit circle and

~~~math
   u_i=\ln^+|\beta_i|,\qquad H=\sum_i u_i,\qquad
   Q_2=\sum_i u_i^2,\qquad r=\max_i u_i .
~~~

In particular the sum of squares of **all** the signed logarithms is $2Q_2$. Suppose $0\lt H\le e^{-10}$. Put

~~~math
 \begin{gathered}
  T=\ln(1/H),\qquad
  L=\frac{T-\ln(4T)}{1+4HT},\qquad
  a=1-3H-\frac1{2T},\qquad D=s+\frac{2(d-s)}L .
 \end{gathered}
~~~

**Theorem.** We have

~~~math
                  \boxed{10D H r\ \ge\ 10D Q_2\ \ge\ a^2.}           \tag{1}
~~~

Thus if $s=0$ and $H\to0$,

~~~math
                   d H r\ \ge\ d Q_2
                       \ \ge\ (1/20-o(1))\ln(1/H).                   \tag{2}
~~~

The [disk and radial slit bound](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md#applying-the-integral-series-criterion) gives $10dQ_2\ge(1-3H)^2$ in this range. See also [Ma, Theorems 4 and 5](https://hexagonmath.org/pdf/2612.03175#page=7) for bounds using the house and the fraction of conjugates off the circle. The replacement of $d$ by $D$ in (1) matters when $s=o(d)$.

There is an optional refinement when the conjugate squares are distinct. List the $2s$ marked points $\beta_i^2,\beta_i^4$ from conjugates on the circle, keeping repetitions. Choose any disjoint pairs among these marks, each at Euclidean distance at most $H/d$. In (1) one may use **half the number of unpaired marks** in place of $s$ throughout $D$.

## Two estimates for a single cut

Fix a disk of radius $e^{-t}$ with $t>0$. Scale the whole picture by $e^t$, so the disk becomes the closed unit disk $E$. The cost of an added compact set $J$ in scaled coordinates is $`\ln\mathop{\mathrm{cap}}(E\cup J)`$. By [Renggli's inequality](https://msp.org/pjm/1961/11-1/pjm-v11-n1-p26-p.pdf#page=2) the cost of a union is at most the sum of the costs, since the common disk has capacity one.

A radial segment from the origin to radius $e^v$ with $v\ge0$ costs

~~~math
                2\ln\cosh(v/2)\le v^2/4.                             \tag{3}
~~~

This follows from the [Joukowski map calculation](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md#filling-a-radial-tree-by-a-disk).

For the second estimate suppose $J$ is a nondegenerate segment outside $E$, $b\in J$ and $|b|=e^t$. If on $J$ we have $\ln|z|\le V$ and

~~~math
              g_b(z)=\ln\left|\frac{\bar b z-1}{z-b}\right|\ge B>0,
~~~

then

~~~math
                     \ln\mathop{\mathrm{cap}}(E\cup J)\le t V/B.         \tag{4}
~~~

Indeed $g_b$ vanishes on the unit circle and tends to $t$ at infinity. Compare $\ln|z|-(V/B)g_b(z)$ with the Green function of the exterior of $E\cup J$ with pole at infinity. The former has nonpositive boundary values, tending to minus infinity at $b$. The latter vanishes on both boundary components, which are regular by the disk and segment barriers. Their difference is harmonic at infinity with value $`\ln\mathop{\mathrm{cap}}(E\cup J)-tV/B`$. The maximum principle proves (4).

For a radial segment between radii $e^{t-v}$ and $e^{t+v}$ with $0\lt v\lt t$, take $b$ at radius $e^t$ on this ray. At log radius $t+w$, $|w|\le v$, the ratio inside the log is

~~~math
       \frac{\sinh((2t+w)/2)}{\sinh(|w|/2)}
             \ \ge\ \frac{2t-v}{v}\ \ge\ \frac{t}{v} .
~~~

At $w=0$ use infinity. Thus the cost is at most $t(t+v)/\ln(t/v)$, small compared with $t^2$ when $v/t\to0$.

## The integral series on the complement of the cuts

First assume the conjugate squares are distinct. Use the integral expansion at infinity from [Dimitrov, Proposition 2.2 and the proof of Theorem 1](https://arxiv.org/pdf/1912.12545#page=15),

~~~math
          \Phi(z)=\sqrt{\prod_{i=1}^d
                    (1-\beta_i^2/z)(1-\beta_i^4/z)}
                           \in\mathbb Z[[1/z]] .
~~~

It is nonrational since each square occurs once and no fourth power can equal a square. Indeed the two orbits have different positive absolute logarithmic heights.

For each $u_i>0$ there is a conjugate $1/\overline{\beta_i}$ on the same ray. For each $m=2,4$ join the two marks $\beta_i^m$ and $(1/\overline{\beta_i})^m$ by the radial segment between them. On the circle join any chosen close pairs by straight chords, as in the refinement. Join the remaining marks on the circle to the origin. Add the closed disk of radius $e^{-t}$.

The germ $\Phi$ is single valued on the unbounded component of the complement. Indeed every loop there has the same winding number about both endpoints of each joining segment, and about the origin and each unpaired mark. Counting the factors with their poles at the origin gives even winding for the radicand. Coincident marks can simply be counted twice. Fill in any bounded complementary components, which leaves logarithmic capacity unchanged by the exterior Green function. The resulting compact set has connected complement, as required by [Dimitrov, Corollary 5](https://arxiv.org/pdf/1912.12545#page=15). Its capacity is at least one by integrality and nonrationality. Consequently the total cost after scaling by $e^t$ is at least $t$.

## Optimizing the radius

Write $s_0$ for half the number of unpaired marks on the circle, so $s_0=s$ without the refinement. Put

~~~math
        D_0=s_0+\frac{2(d-s_0)}L,\qquad t=a/D_0 .
~~~

We have $L\ge T/2$ and $a>0.94$ for $T\ge10$, using $\ln(4T)/T\le\ln(40)/10$ and $HT\le10e^{-10}$. In particular $t\ge0.94/d$. Each of the $2s_0$ attached segments costs at most $t^2/4$ by (3).

For a paired chord of positive length in the scaled picture, choose $b$ at one endpoint. All its points satisfy $|z-b|\le e^t H/d$, $|z|\le e^t$ and

~~~math
 \left|\frac{\bar b z-1}{z-b}\right|
      \ge\frac{e^{2t}-1}{|z-b|}-e^t
      \ge\frac{2d\sinh t}{H}-e^t .
~~~

Here $t\le L/(2d)$ since $D_0\ge2d/L$. Thus $e^t\le e^{T/2}=H^{-1/2}$, and the displayed lower bound is at least $1/H$. The chord lies outside the unit disk since the ratio is greater than one. By (4) its cost is at most $t^2/T$. A coincident pair needs no cut.

For $0\lt u_i\le tHT$, each of its two segments has $v=m u_i\le4tHT\lt t$ in the radial case of (4). Each therefore costs at most

~~~math
                t^2\frac{1+4HT}{\ln(1/(4HT))}=\frac{t^2}{L}.
~~~

There are at most $d-s_0$ segments of these two inexpensive types together, counting the chords as well.

For the remaining $u_i>tHT$ enlarge each cut to run all the way to the origin. There are at most $1/(tT)$ such indices because their sum is at most $H$. The two segments of each such index have combined cost at most

~~~math
         \frac{(t+2u_i)^2+(t+4u_i)^2}{4}
                    =t^2/2+3t u_i+5u_i^2 .
~~~

Adding the costs bounds the required $t$ from above,

~~~math
   t\le s_0t^2/2+(d-s_0)t^2/L+t/(2T)+3tH+5Q_2,
       \qquad at\le D_0t^2/2+5Q_2 .
~~~

Inserting $t=a/D_0$ proves (1) and its refinement.

To remove the distinct-squares assumption in (1), replace $\beta$ by $\beta^2$ whenever the degree halves. This preserves reciprocity, $H$ and $T$, divides both $d$ and $s$ by two, and doubles $r$ and $Q_2$. Thus both products in (1) are unchanged. If two conjugate squares coincide, the degree must halve because the extension over the square has degree at most two and the conjugate fibers have equal size. Iteration finishes the proof.

## A uniform binary lower bound in a class of prime cycles

Fix $B>0$. In the class

~~~math
                     dQ_2\le B,\qquad s/d\le1/(20B)                  \tag{5}
~~~

we have $H>e^{-10-200B}$. Indeed if $T\ge10+200B$, then $D\le s+4d/T$, and $10D Q_2\le1/2+40B/T\le0.7$, contradicting (1). The same conclusion holds with the refinement of $s$ when available.

Here is one finite reading of this class. At any odd prime take $n=\lceil\log_2 p\rceil$ and any multiplier $y$ of order at least $n$. Use the [greatest-rank minimizing lattice](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-projection-at-a-small-fixed-threshold) at width $n$ and the fixed threshold $\lambda=10^{-14}$. Its rows are integral polynomials of degree below $n$ vanishing at $y$ modulo $p$. If this lattice is nonzero and its primitive gcd has a reciprocal nontorsion irreducible unit factor vanishing at $y$ and satisfying (5), then the ordinary binary support $B_n(y)$ satisfies

~~~math
          \boxed{\displaystyle
          \ln|B_n(y)|\ge n\min\{\lambda/144,e^{-10-200B}\}.}           \tag{6}
~~~

Indeed the zero-minimizer case at width $\lfloor n/2\rfloor$ already gives $n\lambda/144$. Otherwise the [projected volume argument](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#a-simultaneous-degree-and-measure-bound) gives $nH$ using that factor, since the entire gcd has log measure below $\lambda$. This uses the actual prime-field counts even if some binary equalities fail to lift. For a sequence with $s=o(d)$, a vanishing binary rate consequently forces $dQ_2\to\infty$ for these factors by applying (6) at every fixed $B$.

## An upper bound on how long positive overlap can persist

Now use the [selected return graph](the-perron-root-on-the-states-of-returning-words.md#a-much-smaller-graph-at-the-selected-prime) under failure of uniform growth, with $n=2^j$, lifting unit $\beta$, stationary law $\pi$ and multiplier $y$. The lift is [reciprocal for small log measure](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width). Set

~~~math
           C_k=\sum_x\sqrt{\pi(x)\pi(x+y^k)},\qquad
           R=HD,\qquad
           k_0=\left\lfloor\frac1r\ln\frac{2}{e^r-1}\right\rfloor+1 .
~~~

By (1), $1/r\le10R/a^2$. Thus $R\to\infty$ and

~~~math
       k_0\le(10+o(1))R\ln R,\qquad
       C_k=0\quad(k_0\le k\le M),                                    \tag{7}
~~~

where $M=\lfloor n/(8\rho)\rfloor$ is the graph width with $\rho=\ln|B_n(y)|/n\sim H$. In fact $R\le dH$ and $d\ln n=o(n)$, so $k_0=o(n)$. Each lifted vertex $x$ has a bounded forward trajectory with digits in $`\{-1,0,1\}`$. Telescoping it at an embedding with $|\sigma\beta|=e^r$ gives $|\sigma x|\le1/(e^r-1)$. Two vertices differing by $y^k$ would have lifts differing by $\beta^k$ for $k\le M$, since their signed representations give a difference polynomial of log absolute norm at most $MH+d\ln(2M+1)\lt\ln p$ whenever its value is nonzero. This contradicts $e^{kr}>2/(e^r-1)$ for $k\ge k_0$.

For instance, form the [record Abel polynomial](two-abel-values-for-a-sharp-translation-threshold.md#a-finite-statement-with-no-algebraic-data) through $M$ and call it $\mathcal A$. For every fixed $v>0$ we obtain

~~~math
            \mathcal A\left(\exp\left(-\frac v{R\ln R}\right)\right)
                                      \ge e^{-10v}-o(1).
~~~

Indeed the distribution of its first crossing of a uniform random level is supported on $[0,k_0]$. When $s=0$ this time scale uses $R\sim2dH/\ln(1/H)$. It can still be much larger than $\ln(1/H)/H$, the scale where the two original Abel values can vanish. The argument leaves the uniform gap open for unrestricted $dQ_2$ and $s/d$.
