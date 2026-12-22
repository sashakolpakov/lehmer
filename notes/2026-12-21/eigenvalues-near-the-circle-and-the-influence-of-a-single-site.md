# Eigenvalues near the circle and the influence of a single site

Let $\beta$ be an algebraic unit of degree $d\le n$ and let

~~~math
   b=\#\{z:\ z\text{ is a conjugate of }\beta,\quad
                             |\ln|z||\le1/n\}.
~~~

These are the eigenvalues of multiplication by $\beta$ in a narrow
annulus. No angular separation is required. Take any nonempty prescribed
set $D$ of $k$ sites in $[0,n)$, any $L\ge1$ and any mask $U$, even
deterministic. At $\beta$ write $Y$ for the sum of a uniform subset of
$U$ and $`C_U(y)`$ for the number of such subsets of sum $y$. Put

~~~math
   Z=1-\min_{\substack{a\in\mathbb Z^D\\ |a_i|\le L}}
                 \frac{C_U(Y+\sum_{i\in D}a_i\beta^i)}{C_U(Y)} .
~~~

## Lower bounds for every prescribed box

With absolute $c>0$,

~~~math
 \boxed{\displaystyle
     1-\mathbb E Z\le \exp\big(-c\min(R,R^{2/3})\big),
       \qquad R=kL\sqrt{b/n}.}                                      \tag{1}
~~~

In particular $\mathbb E Z^2\gg\min(1,k^2L^2 b/n)$. This applies
even if many directions coincide. The proof takes the minimum in one
direction at a time and charges the loss of mass at every step.

Suppose $x$ is a nonzero residue modulo a prime with **the same labeled
binary partition at length $n$** as $\beta$. This means that two binary
words have equal readings at $x$ if and only if they do at $\beta$.
Let $s$ be the log number of readings divided by $n$. In the
[random mask experiment](the-multiplicities-on-an-entire-box-of-middle-powers.md#a-simultaneous-lower-bound)
at $x$, with retention probability $2q$, $`0<q\le1/2`$, write $`Z_x`$ for
the same statistic using residue sums. For sufficiently small $s$ in
terms of $q$,

~~~math
 \boxed{\displaystyle
  1-\mathbb E Z_x\le
        \exp\big(-c_q\min(R_*,R_*^{2/3})\big)+\exp(-c_q/s),
       \qquad R_*=\min(kL,1/s)\sqrt{b/n}.}                            \tag{2}
~~~

Here $`c_q>0`$ depends only on $q$. We need no transfer of arbitrary
relations of length $\sqrt n$ in coefficient norm. A family of disjoint
changes of the original bits suffices.

## The projection at one site

Write $V$ for the matrix of the first $n$ powers in the power basis of
$\mathbb Z[\beta]$ and $\Pi$ for the orthogonal projection onto its row
space. For **every** site $a$ we have

~~~math
                \boxed{\displaystyle
                  \rho_a=\|\Pi e_a\|^2\gg b/n.}                      \tag{3}
~~~

In fact among polynomials $f$ of degree less than $n$ agreeing with
$T^a$ at all conjugates, the one of smallest coefficient two-norm has
coefficient vector $`\Pi e_a`$. The evaluation constraints describe
$`e_a+\ker V`$ by the invertible Vandermonde matrix of the conjugates.
For this polynomial put

~~~math
        F(w)=\exp(-\mathrm i a w)f(\exp(\mathrm i w)),\qquad
        \|F\|_2^2=\frac1{2\pi}\int_0^{2\pi}|F(t)|^2\,dt=\rho_a .
~~~

The frequencies have absolute value at most $n$. Consequently at height
$h$ the squared norm is at most $`e^{2n|h|}\rho_a`$. For each of the $b$
nodes $`w=\arg z-\mathrm i\ln|z|`$ in the strip $`|\Im w|\le1/n`$ we have
$F(w)=1$.

Assume $b>0$. Let $\delta=1/32$. Partition the strip into $64$ horizontal
layers of height $\delta/n$ and keep one containing at least $b/64$
nodes. Let $h$ be its central height. On the real circle of length
$2\pi$ put an arc of length $\delta/n$ around the real part of each
retained node. While two arcs intersect replace them by one containing
both with length the sum of their lengths, keeping their nodes. This
is possible since the total length is at most $\delta$. The final arcs
are disjoint and each arc $I$ of length $\delta r/n$ carries $r$
distinct complex nodes, whether or not their real parts coincide.

Lift $I$ to the line, choosing corresponding lifts $`w_l`$ of its nodes.
Let $`w_0`$ be the midpoint of $I$ at height $h$, and
$`M_I=\sup_{|w-w_0|\le r/n}|F(w)|`$. For $z\in I+\mathrm i h$ we have

~~~math
                     |F(z)-1|\le 2(3\delta)^r M_I .                 \tag{4}
~~~

Indeed put $`P(w)=\prod_{l=1}^r(w-w_l)`$. Integrate
$F(w)P(z)/((w-z)P(w))$ around $`|w-w_0|=r/n`$ with factor
$1/(2\pi\mathrm i)$. The result is $F(z)-1$ by interpolation at the
nodes, extending the identity to a node by continuity. Each $`w_l`$ and $z$ is
within $\delta r/n$ of $`w_0`$, so each quotient of factors in $P(z)/P(w)$
is bounded by $2\delta/(1-\delta)$. This proves (4).

Submean on disks of radius $1/n$ gives

~~~math
            M_I^2\le\frac{n^2}{\pi}
                    \int_{|w-w_0|\le (r+1)/n}|F(w)|^2\,dA(w).
~~~

For fixed $r$ the enlarged disks have bounded overlap modulo $2\pi$,
since the centers are separated by at least $\delta r/n$ on their
common horizontal circle. The disks lie at heights of absolute value
at most $(r+2)/n$. Integrating the horizontal norm bound gives

~~~math
               \sum_{I:\,|I|=\delta r/n} M_I^2
                        \ll n(r+2)e^{2(r+2)}\rho_a .
~~~

It follows that

~~~math
  \sum_I\int_I |F(t+\mathrm i h)-1|^2\,dt
           \ll \rho_a\sum_{r\ge1}r(r+2)(3\delta e)^{2r}
           \ll \rho_a .
~~~

The analogous sum for $`|F(t+\mathrm i h)|^2`$ is at most
$`2\pi e^2\rho_a`$. The combined length of the arcs is thus $`O(\rho_a)`$,
and it is at least $\delta b/(64n)$. This proves (3).

For a single fair bit $`B_a`$ in the unmasked word this gives a prediction
bound directly. Write $`X_i=2B_i-1`$. The projected signs $\Pi X$ are
determined by the sum, and
$`\mathbb E X_a(\Pi X)_a=\mathbb E(\Pi X)_a^2=\rho_a`$. Hence
$`\mathbb E[\mathbb E(X_a\mid Y)^2]\ge\rho_a`$. This last statement
transfers exactly under equality of the labeled partitions.

## Successive minima of translated probabilities

Identify a native reading with the projection of its binary word by
$\Pi$. This is an additive identification on the group of readings,
since $\ker\Pi=\ker V$. Set $`v_i=\Pi e_i`$. Let $\mu$ be the law of
the projected sum on $U$, and let $`c_U`$ be its mean. For $t\ge0$ and
every unit direction $u$,

~~~math
      \Pr\big(|\langle u,Y-c_U\rangle|\ge t\big)\le 2e^{-2t^2}.
~~~

Indeed $`\sum_{i\in U}\langle u,v_i\rangle^2\le1`$ by orthogonal
projection, so the moment generating function is bounded by
$e^{\lambda^2/8}$ by the elementary bound on $\cosh$.

Order the $k$ sites arbitrarily. Starting with $\mu$, at each site $i$
replace the current nonnegative function $\nu$ by
$`\min_{|l|\le\lfloor L\rfloor}\nu(\,\cdot+l v_i)`$ for integer $l$.
All functions are dominated by $\mu$. The last has mass
$m=1-\mathbb E Z$, since the successive minima give exactly the
minimum over the entire box. Suppose $m>0$ and $b>0$. Put
$A=\sqrt{2\ln(8/m)}$. For any direction $`v_i`$ and translation by a
positive multiple of it of length at least $A$, the overlap mass of
$\mu$ with its translate is at most $4e^{-A^2/2}=m/2$. This follows
by splitting at the hyperplane midway between the translated means and
applying the tail bound at $A/2$.

Write $`h_i=\lfloor L\rfloor\|v_i\|`$. We must have $`h_i<A`$, since the
last function is dominated by $\mu$ and the translate by
$`\lfloor L\rfloor v_i`$. At the step for $i$, let $p$ be the mass
before the step. The half one-norm distance between the current
function and its translate by $`\lceil A/h_i\rceil\lfloor L\rfloor v_i`$
is at least $p-m/2\ge p/2$. By the triangle inequality the distance for
the single translation by $`\lfloor L\rfloor v_i`$ is at least
$`p h_i/(4A)`$. The mass lost at this step is at least this last
distance, by taking just the minimum of these two translates.

Multiplying the remaining fractions and applying (3) gives

~~~math
            \ln(1/m)\sqrt{\ln(8/m)}\gg \sum_{i\in D} h_i
                                      \gg kL\sqrt{b/n}.
~~~

This proves (1), including the second-moment conclusion by Jensen.
The cases $b=0$ or $m=0$ are immediate.

## Transferring the entire box from binary equalities

Use $r=\lfloor q\ln2/(32s)\rfloor$. First take $k\lfloor L\rfloor\le r/4$.
Couple both experiments with the same bits and mask. We claim

~~~math
                     \Pr(Z_x\ne Z)\le k\,2^{-r}.                     \tag{5}
~~~

To see this use the [disjoint changes argument](deletions-and-disjoint-windows.md#a-shared-collection-of-disjoint-changes)
with an extra omitted class. Independently at each site draw one label.
Each of $r$ colors has probability $2q/r$ and the omitted class has
probability $1-2q$. The union of the colors is $U$. Use independent fair bits on
all sites. At a target $i$, for one color take its sites other than $i$
as a mask $M$. Call this color good if both changes by $+x^i,-x^i$ to
the sum on $M$ can be made by changing bits in $M$.

Here are the probability details. For $p'=2q/r$, let $`h_l`$ denote
the expected entropy of the sum on a mask of density $p'$ in an
interval of length $l$, given the mask. We have $`h_l\le ns`$ and
$`h_0=0`$. These entropies depend only on length by rescaling. As in
[the endpoint calculation (4)](deletions-and-disjoint-windows.md#information-from-one-color),
$`h_l-h_{l-1}`$ is $p'$ times the expected information about a fair bit
added at an endpoint to the sum on the remaining masked positions.
This information is nonincreasing in length by adding independent
noise at the opposite end. Taking the longer side from $i$ and then
adding back the other sites shows that the expected information at $i$
in the sum on $M$ with its own fair bit added is at most $2s/p'$.

At fixed $M$ absence of the plus change forces the added bit from the
augmented sum whenever that bit is one. Absence of the minus change
does so whenever the bit is zero. Thus the failure probability is at
most $2/\ln2$ times the information. Averaged over $M$ this is at most
$2rs/(q\ln2)\le1/16$. For any $l$ specified colors the chance that all
fail is at most $16^{-l}$. Indeed at fixed masks their bit sets are
disjoint, and each failure probability decreases under enlarging its
mask. To average the product, expose one site's assignment at a time
with all others fixed. The decreasing factors change from their values
with this site absent by multipliers $`1-a_j\mathbf1_{\{\text{color}=j\}}`$
with $`0\le a_j\le1`$, taking zero factors separately. The mean multiplier
of the product is $`1-p'\sum_j a_j\le\prod_j(1-p'a_j)`$. The separate
averages remain decreasing, so iteration proves the bound even with
the omitted class.

Except with probability $k2^r16^{-\lceil r/2\rceil}\le k2^{-r}$ every
target has at least $r/2$ good colors. Discard the colors meeting $D$.
Assign one distinct remaining good color to each unit of each requested
coefficient, greedily. Each target starts with at least $r/2-k$ choices,
enough for the total number of requests. Every individual change is a
difference of binary readings, supported away from $i$, equal to
$\pm x^i$. By appending the bit at $i$ on the appropriate side, it is a
binary equality at length $n$, so the same change gives $\pm\beta^i$
at the unit. The changes are disjoint and therefore add at both readings.
For every box translation this produces a word on $U$ at both requested
sums. Equality of the full binary partitions implies equality of the
counts at that word on $U$, by padding omitted positions with zeros.
This holds simultaneously over the box and proves (5).

For larger boxes let $B=\lfloor r/4\rfloor$ and use a smaller box with
$\ell=\min(\lfloor L\rfloor,B)$ and $k'=\min(k,\lfloor B/\ell\rfloor)$
of the targets. Then $`k'\ell\gg_q\min(kL,1/s)`$, while
$`k'2^{-r}\le e^{-c_q/s}`$ for small $s$. Enlarging a box only increases
$`Z_x`$. Equations (1) and (5) prove (2).

## Exact transfer for prescribed bits

There is a version with no exponential error and no cutoff on the number of sites. Suppose the labeled partitions agree at length $n$. If $D\cap U=\varnothing$ then for every $L\ge1$ and every center in the support we have **exactly** $`Z_x=Z`$ under the natural coupling. Indeed equality of partitions gives a bijection between the two supports preserving their counts. Two readings on $U$ differ by $x^i$ if and only if the corresponding readings at the unit differ by $\beta^i$, for $i\in D$. Append the site $i$ to the appropriate word and use the partition equality in either direction. If all vertices of the box are present on one side, take paths of unit steps inside the box from the center to every vertex. Each step transfers, so all vertices are present with identical counts on the other side. If either box has a missing vertex both minima are zero. In particular the full bound (1) holds in the prime experiment with all tested sites removed.

There is a second exact statement when the tested sites are **live**. Take $D\subseteq U$, and let $`X_D`$ be the signs of those bits. Put

~~~math
       E_D=1-2^k\min_e\Pr(X_D=e\mid Y).
~~~

At both readings, for every such $U,D$,

~~~math
 \boxed{\displaystyle
      1-\mathbb E E_D
        \le \exp\left(-c\min\{k\sqrt{b/n},(k\sqrt{b/n})^{2/3}\}\right).}
                                                                         \tag{5a}
~~~

Indeed $`E_D`$ is fully determined by the restricted binary partition, so it suffices to prove this at the unit. Let $`\mu_0`$ be the law of the sum on $U\setminus D$. Averaging the least posterior probability cancels the marginal probability of the sum, giving

~~~math
     1-\mathbb E E_D
        =\sum_y\min_{B\subseteq D}
                    \mu_0\left(y-\sum_{i\in B}v_i\right).
~~~

This is the mass after successively taking the minimum with one translate by each $`v_i`$. The proof of (1) uses only the zero and one extreme translation at each step and applies with $`h_i=\|v_i\|`$. In particular for $`k\sqrt{b/n}\ge c_0>0`$ there is a positive probability, bounded below in terms of $`c_0`$ alone, of a fixed fractional deficit for some pattern. The [upper bound for all patterns](prescribed-deletions-and-uniform-patterns-near-the-minimum.md#what-one-learns-after-erasing-specified-positions) controls the very same experiment for any prescribed set of at most $c/s$ additional middle deletions.

## At the critical scale of the dyadic minima

Use $`s_j,T_j`$ from [the larger range (2)](a-larger-range-for-the-box-of-middle-powers.md)
at the original prime sizes, and suppose uniform exponential growth
fails. Outside the exceptional set in [the summation argument](a-larger-range-for-the-box-of-middle-powers.md#summing-at-the-original-minima)
the binary partitions of the minimizing pairs are exactly those of
the native minimizers. For each such pair at $n=2^j$ take $`b_j`$ to
be the largest annulus count $b$ among the native units with its
partition. Their degrees are less than $n$ because there is a binary
collision. Put

~~~math
             W_j=T_j s_j^{-5/6},\qquad
             A_j=W_j^2 b_j/n.
~~~

For **every** choice of the $k$ sites at the pair, if $`kL\ge W_j`$,

~~~math
              \mathbb E Z_x^2\ge c'_q\min(1,A_j)-O_q(e^{-c_q/s_j}).
                                                                         \tag{6}
~~~

Indeed $`s_j W_j\to0`$ and (2) applies, followed by Jensen. Thus
convergence to zero in density at the critical scale, even for one
prescribed site with $`L=W_j`$, would require $`A_j\to0`$ in density for
the chosen minimizing pairs. On any retained subsequence with
$`\liminf A_j>0`$ and $`kL/W_j\to\infty`$, (2) gives $`Z_x\to1`$ in
probability. These conclusions do not assume that such a subsequence
exists.

There is also a sufficient condition for convergence at the critical
scale. Let $`\sigma_j`$ be the minimum rate at units and put
$`P_j=\ln(1/\sigma_j)\sigma_j^{-1/3}`$. For any fixed $M>0$, let $`e_j`$
be the supremum of $`\mathbb E Z_x^2`$ over the minimizing pairs and
all boxes on middle sites with $`kL\le M W_j`$, taking zero for an
empty family or finitely many undefined initial terms. For any sequence
$J\to\infty$ with $`P_{J+1}=o(J)`$ we have

~~~math
                  \frac1J\sum_{j\le J} e_j\longrightarrow 0.         \tag{7}
~~~

In fact on the retained indices the [drop estimate (8)](a-larger-range-for-the-box-of-middle-powers.md#summing-at-the-original-minima)
bounds $`e_j`$ by
$`O_{q,M}(T_j s_j^{-4/3}(\sigma_j-\sigma_{j+1}))+o(1)`$.
Since $`s_j=\sigma_j`$ there, the main term is
$`O_{q,M}(P_{j+1}-P_j)`$ by differentiation. All these increments are
nonnegative, and the exceptional indices have density zero. This proves
(7). For example, $`\,\sigma_j/(\ln j/j)^3\to\infty`$ implies convergence
in density at the critical scale. The case of bounded ratios on some
subsequences is left open.
