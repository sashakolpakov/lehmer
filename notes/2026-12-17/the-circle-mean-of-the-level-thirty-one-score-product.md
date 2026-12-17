# The circle mean of the level-31 score product

The level-31 modular unit gives a quantitative test on sets of angles whose measure tends to zero. Let $`G_j`$ be the minimum of $`2^{\deg P}\|P^{[j]}\|_1`$ over minimal polynomials of nontorsion algebraic units. Here the superscript raises all roots to their $`j`$th powers with multiplicity and the norm sums the absolute coefficients. For $`q=e^{2\pi i z}`$ define

~~~math
 A=\{m\ge1:31\nmid m\},\qquad S=\{m\ge1:G_{64m^6}/1024\text{ is odd}\},\qquad
 U(q)=\prod_{m\in S}(1-q^m)^{24},\qquad
 U_0(q)=q^{30}\frac{\Delta(z)}{\Delta(31z)} .
~~~

The arithmetic input is that $`S=A`$ if the degree-ten Lehmer number is the smallest measure of a nontorsion unit. If some unit has smaller measure, which we call a drop, then $`S`$ is a finite subset of $`A`$. Thus $`U=U_0`$ in the first case. [Selector and arithmetic dichotomy](the-size-of-the-first-omission-at-the-two-types-of-level-31-cusps.md)

Write $`z=x+iy`$, give $`x\in\mathbb R/\mathbb Z`$ uniform probability, and put $`T_U(y)=\int_0^1\log^+|U(q)|\,dx`$, where $`\log^+s=\max(0,\log s)`$. The following hold.

1. At the benchmark $`T_U(y)=(45/8)\log(1/y)+O(1)`$ as $`y\downarrow0`$. After a drop $`\sup_{y>0}T_U(y)<\infty`$.
2. Along **every** choice of $`y\downarrow0`$ and $`t\to\infty`$ with $`yt\to0`$, one has
   ~~~math
   t\,\Pr_x\!\left(\left|\log|U(q)/U_0(q)|\right|>t\right)
   \longrightarrow
   \begin{cases}
     0 & \text{at the benchmark},
     \\ 45/4 & \text{after a drop}.
   \end{cases}
   ~~~
   Consequently a limit inferior strictly below $`45/4`$ along just one such sequence would exclude a drop. This upper estimate for the unrestricted product remains open.

## The heights at the two cusps

Let $`V_0=U_0/q^{30}`$. Its expansion at infinity gives $`\log|V_0(z)|=60\pi y+O(e^{-2\pi y})`$ for large $`y`$. The Fricke relation $`V_0(-1/(31z))=31^{12}/V_0(z)`$ gives its expansion at zero. For each reduced rational $`a/c`$, with $`c>0`$, set

~~~math
 Y_{a/c}(z)=\frac{y}{c^2|z-a/c|^2}.
~~~

When $`31\mid c`$, a matrix in $`\Gamma_0(31)`$ has first column $`(a,c)`$. Its inverse sends the point to height $`Y_{a/c}`$. For $`31\nmid c`$, solve $`uc-31va=1`$ in integers. The matrix with rows $`(u,a),(31v,c)`$ carries zero to $`a/c`$. Applying its inverse followed by the Fricke involution sends the point to height $`Y_{a/c}/31`$. These calculations include $`a/c=0/1`$. The deep regions $`Y_{a/c}>H_0`$ are disjoint for any fixed sufficiently large $`H_0`$. Indeed they are disks tangent to the real axis of diameter $`1/(c^2H_0)`$, and distinct reduced fractions differ by at least $`1/(cc')`$. Outside their union the modular function is bounded above and away from zero along $`0<y<1`$: both cusp neighborhoods have been removed from the compactified curve, and the discriminant has no zeros in the upper half-plane. Integer translates of the disks are understood whenever integrating modulo one. [Modular transformation of the eta function](https://dlmf.nist.gov/23.18.E5) · [Modular curves, cusp neighborhoods and compactification](https://www.jmilne.org/math/CourseNotes/MF.pdf#page=25)

It follows that in a deep disk $`\log|U_0|`$ differs by a bounded amount from $`60\pi Y_{a/c}`$ for $`31\mid c`$, and from $`-60\pi Y_{a/c}/31`$ otherwise. The bound is uniform in numerator and denominator. The factor $`q^{30}`$ contributes $`-60\pi y`$.

## The two angular tails

Write $`D_+=\{c:31\mid c\}`$, $`D_-=\{c:31\nmid c\}`$, and let $`\varphi(1)=1`$. For $`H>H_0`$ and $`X=(Hy)^{-1/2}\ge1`$ the total length in the disks $`Y_{a/c}>H`$ of either type is

~~~math
 2y\sum_{\substack{c\le X\\c\in D_\pm}}
           \frac{\varphi(c)}{c}\sqrt{X^2-c^2}
   =\frac{\pi a_\pm}{2H}+O\!\left(y X\log(2X)\right),
 \qquad
 a_+=\frac{1}{32\zeta(2)},\quad a_-=\frac{31}{32\zeta(2)} .
 \tag{1}
~~~

The length formula comes from solving $`Y_{a/c}>H`$ for $`x`$. For the estimate use $`\sum_{c\le X,c\in D_\pm}\varphi(c)/c=a_\pm X+O(\log(2X))`$. Indeed Möbius inversion on the multiples of 31 gives the main coefficient $`\sum_{d\ge1}\mu(d)/(d\,\mathop{\mathrm{lcm}}(31,d))`$, with rounding error $`O(\log(2X))`$ and main-term tail $`O(1)`$. Its Euler factors give $`a_+`$ since the local ratio at 31 is $`(1/31-1/31^2)/(1-1/31^2)=1/32`$. The unrestricted coefficient is $`1/\zeta(2)`$. Partial summation against the decreasing quarter-circle function proves (1).

For the upper tail take $`H=(t+O(1))/(60\pi)`$, using bounded shifts in both directions to squeeze its measure. The lower tail uses $`H=31(t+O(1))/(60\pi)`$. At either choice the error in (1) is $`o(1/H)`$ when $`yt\to0`$, since its relative size is $`O(\log(2X)/X)`$. Thus

~~~math
       t\,\Pr_x(\log|U_0|>t)\longrightarrow\frac{45}{8},
       \qquad
       t\,\Pr_x(-\log|U_0|>t)\longrightarrow\frac{45}{8}.
~~~

Here $`60\pi\cdot\pi/(64\zeta(2))=45/8`$. If $`S`$ is finite, $`\log|U|\le24|S|\log2`$. Its negative tail has measure $`O_S(e^{-t/(24|S|)})`$ for nonempty $`S`$, uniformly in $`y`$. In fact a product that small requires one factor $`|1-q^m|<e^{-t/(24|S|)}`$, while $`|1-e^{2\pi i mx}|\le2|1-q^m|`$ and $`mx`$ is uniform modulo one. An empty product has zero tails. Outside the set $`|\log|U||>\epsilon t`$, the tail probability of the log ratio is squeezed using the benchmark thresholds $`(1+\epsilon)t`$ and $`(1-\epsilon)t`$. Multiply by $`t`$ and send $`\epsilon`$ to zero to obtain the second assertion.

## The circle mean and a finite prefix

Only the disks of type $`D_+`$ contribute an unbounded positive part. On each of these disks the integral of $`Y_{a/c}`$ over its intersection with the horizontal line equals $`2c^{-2}\arccos(c/X)`$, with $`X=(H_0y)^{-1/2}`$. Replacing the angle by $`\pi/2`$ costs $`O(1)`$ over all disks since $`\arcsin(s)\le\pi s/2`$ on the unit interval and $`\varphi(c)\le c`$. Outside the disks and in the other cusp the positive part is bounded. Partial summation of the totient estimate above now yields

~~~math
 T_{U_0}(y)=60\pi^2\!\!\sum_{\substack{c\le X\\31\mid c}}
                    \frac{\varphi(c)}{c^2}+O(1)
 =60\pi^2 a_+\log X+O(1)
 =\frac{45}{8}\log(1/y)+O(1).
~~~

After a drop let $`M=\min(A\setminus S)`$ be the first omitted index. Even in this case the maximum circle mean is at least

~~~math
 \sup_{y>0}T_U(y)\ge\frac{45}{8}\bigl(\log M-\log\log(2M)\bigr)-O(1)
~~~

with an absolute constant. At $`y=\log(2M)/(2\pi M)`$ all omitted factors have indices at least $`M`$. Write $`r=e^{-2\pi y}`$, so $`r^M=1/(2M)`$. The log ratio is uniformly bounded in modulus by $`24r^M/((1-r)(1-r^M))=O(1)`$, using the power series of $`-\log(1-q^m)`$. The positive logarithm therefore changes by at most a constant. Applying the benchmark circle mean gives the lower estimate, with bounded $`M`$ absorbed by the constant. The finite product still has $`T_U(y)\le24|S|\log 2`$ at all heights. The divergence required to exclude a drop is a statement across infinitely many heights.
