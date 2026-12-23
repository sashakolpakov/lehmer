# A common step for prescribed integer patterns in binary differences

## Simultaneous containment at one prime

The [full progression theorem](all-integer-patterns-on-one-step-at-the-full-logarithmic-height.md#a-single-progression-in-the-binary-differences) removes the list length restriction for a single mask at almost the full height. The counting argument here also separates prescribed sums across disjoint masks.

Use the [two tests (1)](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#one-common-nonzero-difference) at size $d$. Thus $p$ has $d^3$ bits, the order of $x$ is at least $d^3$, $q=2^d$, and with $`A_j`$ the binary subset sums on the first $j$ powers starting at one we assume

~~~math
       |(q-1)A_{d+1}|\lt q^{d+1},\qquad |A_{d^2}|^2\le 2^{d^2}.
~~~

Here $kA$ adds $k$ copies of $A$. Put

~~~math
       m=d^2,\qquad D=A_m-A_m,\qquad s=\frac{\ln|A_m|}{m}.
~~~

We work at $s\le 1/100$. On the other inputs the [pair estimate (13)](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#uniform-bounds-for-each-fraction) already gives all rational ratios up to $\exp(c d)$ for an absolute $c>0$. Indeed packing gives $s\le H+O(\ln d/d)$ in the notation below.

**Theorem.** There are absolute constants $c,C>0$ such that for all sufficiently large $d$ the following assertions hold. All step and list indices are integers.

**Prescribed coefficients.** For any $1\le t\le c/s$ and any $t$ lists $`L_i\subseteq[-R,R]\cap\mathbb Z`$ of at most $B$ integers each, with $B,R\ge1$, there is a set $`U\subseteq\mathbb F_p`$ containing zero such that

~~~math
 \boxed{\begin{aligned}
   \ln |U|&\ge \ln |A_m|-d\ln R-C tB d\ln d,
       \\ \sum_{i=1}^t L_i^\pm\cdot(U-U)&\subseteq D,\qquad
              L_i^\pm=L_i\cup(-L_i)\cup\{0\}.
 \end{aligned}}                                                       \tag{1}
~~~

Here the dot denotes the product set modulo $p$. Each summand may use a different pair from $U$, and has its own disjoint set of positions. The sets of positions can be fixed before the lists are specified. One may always take $t=1$.

**Intervals.** In particular there are at least $`|A_m|^{1-o(1)}`$ **nonzero** $v$ such that

~~~math
            \{jv: |j|\le d^{c/s}\}\subseteq D .                       \tag{2}
~~~

The $o(1)$ is uniform. When $s\to0$, the lengths grow faster than every fixed power of $d$, even if $s\ln d\to\infty$.

**Sparse sums.** Put $a=\lfloor d/(\ln d)^9\rfloor$. For any $a$ prescribed integers of absolute value at most

~~~math
                        \exp((1-\epsilon)ds)
~~~

with $`0<\epsilon<1`$ fixed, there are at least $`|A_m|^{\epsilon-o(1)}`$ nonzero steps $v$ for which **all** those integers times $v$ belong to $D$. This remains true simultaneously for every sum of at most $\max(1,\lfloor c/s\rfloor)$ signed terms from that list, with repetitions. This uses one step per list.

The third conclusion gives a pattern at almost the full logarithmic height $ds$. For example, one can take powers of two at prescribed exponents up to $(1-\epsilon)ds/\ln2$. The loss in (1) still limits the number of prescribed exponents.

## Partition into disjoint masks

Use the [common reading](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#a-common-algebraic-reading-from-the-two-tests) at a nontorsion unit $\alpha$ of degree $r\le d$, log Mahler measure $H$, with $O=\mathbb Z[\alpha]$. All binary readings and equalities of differences through length $m$ agree at $\alpha$ and $x$. By the first sign estimate $1-\exp(-2H)\le 2s$, so $`H<\ln(49/48)`$. The [full linear term](equal-steps-in-the-ordinary-counts-at-one-prime.md#a-fixed-number-of-copies) and packing give

~~~math
        H\le s\le H+r\ln(1+2m)/m,\qquad
        s\gg(\ln\ln d/\ln d)^3.                                    \tag{3}
~~~

The last bound uses the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) at $r\le d$, and the positive lower bound at bounded degree.

Choose a power of two $h$ with $`t\le h<2t`$. If $t>1$ take $c$ small enough that $hH\le\tfrac12\ln(49/48)$. By the [dyadic partition (7)](../2026-12-22/a-rank-term-above-the-measure-on-every-slow-mask.md#partitioning-the-remaining-positions), there is a partition of the $m$ positions into $h$ masks with log counts $`S_i`$ at $\alpha$ satisfying

~~~math
                    \sum_{i=1}^h S_i\ge h mH.                       \tag{4}
~~~

For $h=1$ use the whole word and (3).

To recall the construction for $h>1$, at a dyadic stride $Q$ put $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^Q)]$. The quantity $Q/e$ starts at one, stays the same or doubles at each squaring, and tends to infinity. Stop at $Q/e=h$. Powers on one residue class are read at $\alpha^Q$ of log measure $hH$. Group consecutive residues in packets of $e$. The $e$ initial powers in any packet are linearly independent over $\mathbb Q(\alpha^Q)$, so the counts in the packet multiply. Each residue list contributes at least its length times $hH$ to the log count. This proves (4).

## Counting a product modulo one line

Work in the real embedding space of $O$, with one complex coordinate for each conjugate pair. For $y\in\mathbb Q(\alpha)$ view $\sigma y$ as its coordinate at the embedding $\sigma$. Write

~~~math
                  w_\sigma=\max(1,|\sigma\alpha|^m).
~~~

The product over all embeddings, including both of each pair, is $\exp(mH)$. Every masked binary reading has $`|\sigma y|\le m w_\sigma`$.

We may assume $B$ integral by rounding down. Make an array with $B$ entries per mask, padding the lists by zeros and taking only zeros in rows past $t$. If all entries vanish, change the first entry to $1$, which only strengthens the requirement. Flatten this array to an integer vector $\lambda$ of length $k=h B$. Use the finite set $Y\subset O^k$ with one independent masked binary reading for each entry, always from the corresponding mask. In particular

~~~math
                    \ln |Y|=B\sum_i S_i\ge k mH .
~~~

Group tuples that differ by $\lambda v$ for some $v\in O$. Choose one representative per class. For each representative add all $\lambda v$ with

~~~math
                    v\in O,\qquad |\sigma v|\le w_\sigma/R
                               \quad\text{for every }\sigma .
~~~

There are at least $\exp(mH-r\ln R-O(r\ln(2r)))$ such $v$. Indeed the covolume of $O$ is at most $r^{r/2}e^{(r-1)H}$, by the row norm bound on the embedding matrix of the power basis, passing to real and imaginary parts for each complex pair. Translate the half-sized box of intervals and disks to meet at least its volume divided by this covolume in lattice points, by averaging over a fundamental cell. Subtract any one point.

The resulting tuples are distinct across all representatives and all $v$, since $\lambda$ is nonzero. Every coordinate now has embedding sizes at most $`(m+1)w_\sigma`$. There are at most

~~~math
                     (2m+3)^r\exp(mH)
~~~

choices per coordinate, by placing products of open intervals and disks of radius $1/2$ around the lattice points. They are disjoint by the integral norm of the difference.

Dividing the number of tuples in $Y$ by the resulting upper bound on the number of classes, one class has log size at least

~~~math
                  mH-r\ln R-O\big(k r\ln(2m)\big).                  \tag{5}
~~~

Subtract a fixed member of this class to obtain its distinct parameters $v\in O$, including zero. For any two of them and any entry $`\lambda_j`$, the value $`\lambda_j(v-v')`$ belongs to the difference set for its mask. Choose one entry per mask with arbitrary sign or zero, and use a separate pair of parameters in each mask. The resulting sum lies in the full binary difference set by disjointness.

Reduce the parameters to $x$. They stay distinct. If two parameters have the same reduction then all coordinates of the corresponding tuples agree after reduction and hence at $\alpha$, by transfer of binary equalities. This proves (1) by (3) and $`h<2t`$. In fact the proof gives the more precise cost in (5) with the true degree $r$.

## Intervals and sparse sums of a prescribed list

Take $t=\max(1,\lfloor c/s\rfloor)$, first with the constant allowed by the partition. By (3) this gives $t=O((\ln d)^3)$ and $t\gg1/s$. Take $B=\lfloor d/(\ln d)^9\rfloor$ and set

~~~math
             L_i=\{j B^{i-1}:1\le j\lt B\},\qquad R=B^t .
~~~

The signed choices include the integer interval $[-B^t+1,B^t-1]$ by radix expansion. Both $d\ln R$ and $tBd\ln d$ are $o(m s)$ by (3), since $tBd\ln d=O(d^2/(\ln d)^5)$. Taking $`v\in U\setminus\{0\}`$ gives (2) on decreasing the absolute constant $c$. These intervals have length below $p$ for large $d$.

For the last assertion repeat the same prescribed list on all $t$ masks. Now $d\ln R\le(1-\epsilon)ms$ and the second error stays $o(ms)$. This proves the stated bound. It even gives a common set of parameters whose **pairwise differences** all work.

## A large prescribed ratio and many nearby ratios

With the same $t$, use the lists

~~~math
                 L_i=\{j B^{i-1},\,q'j B^{i-1}:1\le j\lt B\}
~~~

with $B$ as above and an integer $1\le q'\le\exp((1-\epsilon)ds)$. This doubles the length cost and adds at most $t\ln B=o(ds)$ to the log height beyond $\ln q'$. It gives $`|U|\ge |A_m|^{\epsilon-o(1)}`$ and, for every $v\in U-U$,

~~~math
             jv,\quad q'jv\ \in D \qquad (|j|\lt B^t).
~~~

Consequently for each $a,b$ from $1$ through $B^t-1$, the ratio $q'a/b$ occurs with any common nonzero step in $U-U$. For the next claim repeat the construction with the list of $j,q'j$ on every mask, omitting the factors $B^{i-1}$, and use the resulting set $U$. There are at least $`(1-o(1))|U|^t`$ ordered tuples $`v_i\in U`$ for which **all** the sums below belong to $D$ and give distinct residues within each of the two grids,

~~~math
              \sum_{i=1}^t j_i v_i,\qquad
              q'\sum_{i=1}^t j_i v_i
                   \qquad (|j_i|\lt B).
~~~

For each nonzero integer vector with entries of modulus less than $2B$, a relation among the $`v_i`$ leaves at most $`|U|^{t-1}`$ choices. The union costs a relative factor at most $`(4B)^t/|U|=o(1)`$. The scalar $q'$ is nonzero modulo $p$.

## One step for a chain of doublings

As a consequence, uniformly under the indicated binary test $s\le1/100$, there is a nonzero $v$ with

~~~math
    2^i v\in D \quad(0\le i\le k),\qquad
    k\ \ge\ \left(\frac{9}{4\ln 2}-o(1)\right)
                   d\left(\frac{\ln\ln d}{\ln d}\right)^3.           \tag{6}
~~~

To see this, split at $`H\ln d=c_0`$ using the small absolute constant of the [common grid estimate (1)](a-common-grid-in-the-differences-at-the-quadratic-width.md#all-the-small-fractions-on-one-step). For $`H\ln d\le c_0`$ the grid gives the whole interval of multiples up to log length $mH/r-O(\ln d)$, hence (6) by the degree bound with coefficient $9/4-o(1)$. For $`H\ln d>c_0`$ take $t=1$ in (1) and the list of powers of two through exponent $`\lfloor c_1 d/(\ln d)^2\rfloor`$. The loss is at most $`O(c_1d^2/\ln d)`$, below half the log count for sufficiently small absolute $`c_1`$. This exponent exceeds the right side of (6) eventually.

The initial two tests alone give (6) with differences of five sums of binary readings, by the common grid estimate. Getting the binary exponent up to a fixed positive multiple of $d$ on the small-rate inputs remains open. Such a bound would give a ratio of exponential height in the [single fraction test (12)](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#choosing-just-one-fraction-among-exponentially-many).

## Prescribing more coefficients at almost the full height

There is an absolute $`c_2>0`$ with the following property. For fixed $`0<\epsilon<1`$ and all sufficiently large $d$, still at $s\le1/100$, take **any** list of

~~~math
          B\le c_2\epsilon\, d/\ln d
~~~

integers of absolute value at most $\exp((1-\epsilon)ds)$. There is a set $U$ with

~~~math
 \boxed{\displaystyle
       |U|\ge |A_m|^{\epsilon/2},\qquad
       a\cdot(U-U)\subseteq D\quad\text{for every listed }a.}         \tag{7}
~~~

Thus every difference of two parameters works for the entire list. Despite the larger number of tests, the exponent loss here is only half the prescribed slack.

Put $`A=A_m`$, $S=ms$ and $R=\lfloor\exp((1-\epsilon)ds)\rfloor$. If $`H\ln d\le c_0`$, take the set of steps of the [common grid (1)](a-common-grid-in-the-differences-at-the-quadratic-width.md#all-the-small-fractions-on-one-step) at budget $2R$ in the binary case. A difference uses at most two coefficients, and the log count is at least $mH-r\ln(2R)-O(r\ln d)\ge(\epsilon-o(1))S$ by (3). In this case there is no restriction on the list length.

Suppose $`H\ln d>c_0`$. We first claim

~~~math
              \ln |A+3D|-\ln|A|\le C_0 d H\ln d                     \tag{8}
~~~

for an absolute $`C_0`$. By (3), $H\le1/100$, so $A+3D$ is a translate of $7A$ by the complement symmetry of $A$. For large $r$ and sufficiently small $H$ the [doubling bound (1)](a-binary-doubling-bound-at-all-small-measures.md) gives

~~~math
              \ln(|2A|/|A|)\ll r(1+H\ln r)\ll_{c_0} d H\ln d.
~~~

The required width $r(\ln r)^{18}$ is smaller than $m=d^2$ eventually. The binary and doubled partitions transfer by the norm test since $`mH+r\ln(2m)<\ln p`$. The Plünnecke inequality $`|7A|\le(|2A|/|A|)^7|A|`$ gives (8). To recall the argument, minimize $`|X+A|/|X|=K`$ over nonempty $X\subseteq A$. Then $`|C+X+A|\le K|C+X|`$ for every nonempty finite $C$. On inserting each translate of $X$, let $X'$ be the part already covered, translated back into $X$. The additional size after adding $A$ is at most $`|X+A|-|X'+A|\le K(|X|-|X'|)`$. Iterate and use $`|7A|\le|X+7A|`$. If $H$ is bounded below or $r$ bounded, packing with digits up to seven gives (8) directly by (3) and finiteness at bounded degree.

Flatten the list to $`\lambda=(a_1,\ldots,a_B)`$, assuming some $`a_i`$ nonzero as the zero case is trivial. Take the grid set $W$ at budget $R$ with $J=3$. It satisfies

~~~math
             a_i\cdot W\subseteq 3D,\qquad
             \ln|W|\ge(\epsilon-o(1))S .
~~~

Partition $A^B$ into classes modulo the line $`\lambda\mathbb F_p`$. Adding $\lambda w$ for each $w\in W$ to one representative per class produces distinct tuples in $(A+3D)^B$. Thus some class has log size at least

~~~math
          \ln|W|-B\big(\ln|A+3D|-\ln|A|\big)
                  \ge(\epsilon-o(1))S-C_0 B d H\ln d
                  \ge \epsilon S/2
~~~

by taking $`c_2`$ small. Subtract one point of that class and use its scalar parameters as $U$. This proves (7).

Taking $\epsilon=1/2$ and prescribing successive powers of two yields a chain of length

~~~math
                       k\gg\min(ds,d/\ln d).
~~~

In particular the second case in the proof of (6) admits $k\gg d/\ln d$. For a list of consecutive powers of two, one step works simultaneously through that length. The argument does not give a bound proportional to $d$ uniformly as $s$ decreases.
