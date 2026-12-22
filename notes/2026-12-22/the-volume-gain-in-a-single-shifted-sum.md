# The volume gain in a single shifted sum

## A bound uniform in the degree and the shift

Let $\alpha$ be an algebraic unit of degree $d$, with conjugates $`z_1,\ldots,z_d`$ and log Mahler measure $h$. Write

~~~math
 W=\sum_{a=0}^{n-1}\{0,\alpha^a\},\qquad S=\ln|W|,\qquad
 K=\frac{|W+\alpha^m W|}{|W|},\qquad
 F(m)=\sum_{a=1}^d\ln(1+|z_a|^m).
~~~

Use volume in the real span of the embedded order $\mathbb Z[\alpha]$, normalized to give its fundamental cell volume one. Define

~~~math
 Z=\sum_{a=0}^{n-1}[0,\alpha^a],\qquad
 \Delta=\ln\mathrm{vol}(Z)-S,\qquad J=n-d+1.
~~~

**Theorem.** For $`1\le m<J`$,

~~~math
 \boxed{\displaystyle
    \ln K\ \ge
       \ \max\left\{d\ln2,\ F(m)-\frac{m}{J-m}(\Delta+d\ln2)\right\}
                   -\frac{dS}{J-m}.}                                 \tag{1}
~~~

In particular if $h\le1/100$, then

~~~math
 \ln K\ \ge
   \ mh+\sum_{a=1}^d\ln(1+e^{-m|\ln|z_a||})
    -O\left(\frac{d(S+m\ln(2d))}{n-d+1-m}\right).                    \tag{2}
~~~

Indeed $\Delta\le\tfrac12 d\ln d+O(d)$ by the [folded minor estimate (1)](../2026-12-21/the-radial-contribution-and-the-largest-folded-minor.md#statements) and the nonzero integer discriminant, for nontorsion units. For a root of unity of order $l$ one has $l\le 2d^2$ from $\varphi(l)\ge\sqrt{l/2}$, by checking prime powers with a possible loss of $\sqrt2$ at two. The first $d$ powers occur at least $\lfloor n/l\rfloor$ times each, so $S\ge d\ln(1+\lfloor n/l\rfloor)$. Combined with the elementary volume bound at the end, this gives $\Delta=O(d\ln(2d))$ as required. The right side of (2) retains the radial contribution even if some conjugates have equal $`m`$th powers. Every conjugate on the unit circle contributes $\ln2$.

The product $e^{F(m)}$ is the continuous volume factor for the identity and multiplication by $\alpha^m$. For background see [Conlon and Lim, Theorem 1.7 and the discussion following it](https://arxiv.org/pdf/2508.18586#page=4) on sums of linear transformations. Here the sets of subset sums allow an explicit finite error as the transformation changes. The proof compares two different input sets at each step. Summing the inequalities charges the volume deficit only at the ends.

## Deleting one block of digits

Let $T$ be multiplication by $\alpha$ and $Q$ the half-open unit cube in the power basis. For $`0\le i<J`$ put

~~~math
 W^{(i)}=\sum_{0\le a\lt n,\ a\notin[i,i+d)}\{0,\alpha^a\},\quad
 B_i=W^{(i)}+T^iQ,\quad \delta_i=S-\ln|W^{(i)}|.
~~~

Each $T^iQ$ is a fundamental cell, since $T$ is a lattice automorphism. We have $`B_i\subseteq Z`$ and $`\ln\mathrm{vol}(B_i)=S-\delta_i`$. Also

~~~math
 \sum_{i=0}^{J-1}\delta_i\le dS .                                    \tag{3}
~~~

To see this, take the lexicographically first binary word per element of $W$ and choose one of these words uniformly. The entropy of the bits outside block $i$ is at least the sum over those positions of their conditional entropies given **all** earlier bits, by the chain rule. It is at most $`\ln|W^{(i)}|`$. Indeed every restriction is lexicographically first for its own partial sum, since replacing just those bits by an earlier restriction would improve the whole word. Thus distinct outside words have distinct readings. Each position is deleted at most $d$ times, proving (3).

For each $`0\le i<J-m`$,

~~~math
 B_{i+m}+T^m B_i\ \subseteq\ W+T^mW+T^{i+m}Q,\qquad
 \ln\mathrm{vol}(B_{i+m}+T^m B_i)\le S+\ln K.                         \tag{4}
~~~

Both inputs omit the digits in the same block after shifting. The sum of the two cells is a union of copies of $T^{i+m}Q$ translated by the vertices of that block, and those bits are available in the first input. Ordinary Brunn–Minkowski gives a lower bound of $`d\ln2+S-(\delta_i+\delta_{i+m})/2`$ on the log volume. Sum over $i$ and use (3) for the first bound of (1).

## A comparison in ordered embedding coordinates

Use orthogonal blocks of one real coordinate per real embedding and two per complex pair, rescaling Lebesgue coordinates by a common factor to keep the specified volume. Order blocks by decreasing modulus $`\rho_j`$ of the corresponding conjugate, and let $`r_j`$ be their real dimensions. For a uniform point of a finite union $B$ of full-dimensional parallelepipeds let $`H_j(B)`$ be the conditional differential entropy of block $j$ given earlier blocks. The entropies sum to $\ln\mathrm{vol}(B)$. All prefix projections have bounded densities on bounded sets, hence finite differential entropy.

For two such sets $A,B$ we claim

~~~math
 \ln\mathrm{vol}(A+T^mB)
 \ \ge\ \sum_j r_j\ln\left(
     e^{H_j(A)/r_j}+\rho_j^m e^{H_j(B)/r_j}\right).                   \tag{5}
~~~

Here is a proof. Generate uniform points in $A,T^mB$ successively in real coordinates. At each coordinate use a common fresh uniform random number to sample the two conditional quantiles given their respective pasts. For fixed pasts write these quantiles as $a(u),b(u)$ on $(0,1)$. The entropy of their sum is

~~~math
                   \int_0^1\ln(a'(u)+b'(u))\,du .
~~~

Indeed the quantiles are increasing, piecewise smooth with positive derivative away from finitely many endpoints, by slicing the polytopes. On each piece use the change of variables formula. Jumps only leave gaps in the image. The corresponding individual formulas use $\ln a'$ and $\ln b'$. Expectations of their absolute values are finite by the joint and prefix density bounds. Conditioning on both pasts gives a lower bound for entropy conditional on the past of the sum. Apply Jensen to the convex function $(s,t)\mapsto\ln(e^s+e^t)$ over the quantile variable and the pasts, then again over the coordinates of a block. The block conditional entropy in $T^mB$ is $`H_j(B)+r_j m\ln\rho_j`$ since the within-block orthogonal change preserves entropy. The chain rule and the volume upper bound for entropy give (5).

Put $`p_j=\rho_j^m/(1+\rho_j^m)`$ and $`P(B)=\sum_j p_j H_j(B)`$. The tangent bound for the logarithm of a sum of exponentials at $`(0,m\ln\rho_j)`$ in (5) yields

~~~math
 \ln\mathrm{vol}(A+T^mB)
   \ge F(m)+\ln\mathrm{vol}(A)+P(B)-P(A).                            \tag{6}
~~~

## The two ends of the sum

Let $`\pi_j`$ project to the first $j$ blocks, $`L_j=\ln\mathrm{vol}(\pi_j Z)`$, and put $`p_{s+1}=0`$ for $s$ blocks. Define

~~~math
                  P_*=\sum_{j=1}^s(p_j-p_{j+1})L_j .
~~~

For each $i$,

~~~math
        P_*-(\Delta+d\ln2+\delta_i)\le P(B_i)\le P_* .                \tag{7}
~~~

In fact the entropy of the projection of a uniform point of $`B_i`$ is at most $`L_j`$. Every fiber of $Z$ over $`\pi_j Z`$ has volume at most $`2^d\mathrm{vol}(Z)e^{-L_j}`$. To check this, take midpoints of the fiber with one point over each point in the projection. Convexity puts the resulting half-size fibers in $Z$ over a half-size projection. Integrating gives the stated bound. Subtracting the log fiber bound from $`S-\delta_i`$ proves the matching lower bound $`L_j-(\Delta+d\ln2+\delta_i)`$ for projection entropy. Now use summation by parts and $`p_1\ge\cdots\ge p_s\ge0`$ with $`p_1\le1`$. The error in parentheses is nonnegative since $`B_i\subseteq Z`$.

Combine (4) and (6) to get

~~~math
       \ln K\ge F(m)-\delta_{i+m}+P(B_i)-P(B_{i+m}).
~~~

Upon summation the potential difference is the sum over the first $m$ indices minus the sum over the last $m$, even if the two lists overlap. By (7) it is at least

~~~math
              -m(\Delta+d\ln2)-\sum_{i=0}^{m-1}\delta_i .
~~~

Together with the deleted blocks at $m,\ldots,J-1$ this costs at most $m(\Delta+d\ln2)+dS$, proving (1).

For the elementary version, in the unscaled embedding coordinates the power basis has covolume $`2^{-r}\sqrt{|\mathrm{disc}(\alpha)|}`$ with $r$ complex pairs. Enclose $Z$ in intervals and disks of radii $`n\max(1,|z_a|)^n`$. Thus $\ln\mathrm{vol}(Z)\le nh+d\ln(4n)$. For $h\le1/100$ we have $S\ge nh$ by [binary rounding (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums). This gives $\Delta\le d\ln(4n)$ directly.
