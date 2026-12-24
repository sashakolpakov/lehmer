# The sharp cost of partitioning the powers of a unit

## Two finite tests in a prime cycle

At an odd prime $p$ take $`n=\lceil\log_2 p\rceil`$, $`x\in\mathbb F_p^\times`$ with $`\mathop{\mathrm{ord}}_p(x)\ge n`$, and

~~~math
       A_I=\left\{\sum_{i\in B}x^i:B\subseteq I\right\},
       \quad S_I=\ln|A_I|,\quad S=S_{[0,n)},\quad
       P_r=S-\max_{I_1,\ldots,I_r\ \mathrm{disjoint}}\min_j S_{I_j}.
~~~

Use masks in $[0,n)$ and allow empty masks. The following statements are equivalent.

1. There is an absolute $c>0$ such that $S\ge cn$ for every sufficiently large prime and every eligible $x$.
2. There is a fixed integer $r\ge2$ such that on a density-one set of primes every eligible $x$ satisfies

~~~math
                        \boxed{\displaystyle P_{r^2}<\tfrac32 P_r.}  \tag{1}
~~~

In the second statement it suffices to test $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. Equivalently, put $`K_t=\exp(S-P_t)`$, the largest count attainable on each of $t$ disjoint masks. The inequality is just $`K_r^3<|A_{[0,n)}|K_{r^2}^2`$.

The forward implication uses $`P_r\ge S-n\ln2/r`$ because some part has at most $n/r$ sites. Choose $r>3\ln2/c$ and use $`P_{r^2}\le S`$. The reverse implication will follow from a partition theorem. **The existence of an $r$ in (1) remains open.**

## The partition theorem

Fix a nontorsion algebraic unit $\alpha$ of degree $d$ with sufficiently small positive log Mahler measure $H$. Use the same definitions for the list $1,\alpha,\ldots,\alpha^{n-1}$ and put $`A=A_{[0,n)}`$. For all sufficiently large $n$ depending on $\alpha$,

~~~math
        \boxed{\displaystyle
           \left|P_r-d\ln r\right|\ll dH^{1/40}
                    \qquad(2\le r\le H^{-1/200},\ r\in\mathbb Z).}  \tag{2}
~~~

There is also a comparison with digit enlargement. For every integer $h\ge1$ and $hA$ the sum of $h$ copies of $A$,

~~~math
                  \ln |hA|-S=d\ln h+O(dH^{1/3}).                    \tag{3}
~~~

All implied constants are absolute. The starting length is allowed to depend on the unit even when $r$ is fixed.

For the lower bound in (2), the embedding box of the binary sums gives $`S\le nH+O_\alpha(\ln(2n))`$. Indeed in each embedding $z$ the radius is at most $`n\max(1,|z|)^n`$, and a fixed fundamental cell of $\mathbb Z[\alpha]$ enlarges these radii by a bounded amount. Apply the [disjoint bases inequality (3)](the-cost-of-splitting-a-binary-sumset-at-every-prime.md#spending-one-basis-per-addition) with $\lfloor n/d\rfloor$ blocks to get $`P_r\ge d(\ln r-O(rH))`$ for large $n$.

## Why the two tests suffice

If uniform growth fails, the [all-prime lower bound (1)](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) supplies nontorsion algebraic units of arbitrarily small positive $H$. Fix $r$ and choose one such unit so that (2) holds through $r^2$ with both errors smaller than $d\ln r/10$. Then $`P_{r^2}>\tfrac32P_r`$. Keep this unit fixed as $n$ grows.

The [order estimate for a fixed algebraic source](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#a-fixed-power-gain-for-each-algebraic-source) gives a positive proportion of primes in every sufficiently large dyadic interval with a square reduction $x$ of order greater than $\sqrt p$. Every binary comparison agrees at this reduction. A nonzero difference of readings at the unit has absolute norm at most $`n^d e^{nH}<p`$ for large $n$, since $`H<\ln2`$. Reduction to zero would force divisibility of the norm by $p$. The entire collection of counts therefore agrees, including both optimized costs. This contradicts (1) even in the restricted range of orders.

In fact if uniform growth fails, for every fixed $r\ge2$ the ratio $`P_{r^2}/P_r`$ can be made arbitrarily close to two on a positive proportion of each sufficiently large dyadic interval. The proportion may depend on the tolerance and on $r$.

## Gram matrices at either end

Write $`v_i`$ for the integral power-basis column of $\alpha^i$, defined for all integer $i$. Write $`V_J`$ for the column matrix on $J$ and

~~~math
      G_J=V_JV_J^\top,\qquad Z_J=V_J[-1/2,1/2]^J .
~~~

Volume is in power-basis coordinates. We first construct a partition for a long central interval on which each color can round a small real error to exact binary digits.

Use all embeddings, with conjugate coordinates paired on their real form, and Hermitian transpose in complex notation. For the interval $[a,b]$ of length $m$, scale a row of powers of $z$ by $z^{-a}$ for $`|z|<1`$, by $z^{-b}$ for $`|z|>1`$, and by $z^{-a}/\sqrt m$ for $`|z|=1`$. The Gram matrix in these coordinates converges uniformly in $a$ as $m\to\infty$ to the block diagonal matrix with blocks

~~~math
          C=\sum_{i\ge0} c_i c_i^*,\qquad
          E=\sum_{i\ge0} e_i e_i^*,\qquad \mathrm{Id},
       \qquad c_i=(z^i)_{|z|<1},\quad e_i=(z^{-i})_{|z|>1}.
~~~

The first two blocks are positive definite by Vandermonde independence. Distinct unit roots are orthogonal in the limit by geometric summation. The other cross terms vanish even in absolute sum, by geometric decay from opposite ends or the factor $1/\sqrt m$. Empty blocks are omitted.

For either decaying list $`w_i=c_i`$ or $`e_i`$, with Gram $B$ and shift $T$, one has $`TBT^*=B-w_0w_0^*`$ and $`|\det T|=e^{-H}`$. Thus

~~~math
       w_i^*B^{-1}w_i\le w_0^*B^{-1}w_0=1-e^{-2H},
                 \qquad w_{-1}^*B^{-1}w_{-1}=e^{2H}-1.             \tag{4}
~~~

The inequality follows from contraction in the $B^{-1}$ metric, and the equalities from the determinant lemma. Consequently, for any sufficiently long full interval $J$ and a neighbor $i$ on either side, $`v_i^\top G_J^{-1}v_i\le 3H`$. At one end only the corresponding decaying block contributes to the limit. The same bound holds at every internal site by using the longer of the two adjacent subintervals and Gram monotonicity.

## A periodic partition generating the full lattice

For each $r$ as in (2) we claim a periodic coloring of the integers such that on every sufficiently long full interval $J$, each color $D$ satisfies

~~~math
      G_{J\cap D}\succeq (c_0/r)G_J,
             \qquad \sum_{i\in J\cap D}\mathbb Z v_i=\mathbb Z^d       \tag{5}
~~~

for an absolute $`c_0>0`$. One color also works for $r=1$.

Here and below we use the [simultaneous splitting argument at all cuts](../2026-12-19/disjoint-binary-masks-retaining-the-entire-common-measure.md#a-partition-with-one-of-every-color-per-group). We spell out its scope. On the same sites take a bounded number of ordered lists, possibly with different orders or zero rows. Each starts with a positive definite artificial covariance, then adds a rank-one matrix at each site. Suppose the squared leverage at every site in its inclusive prefix is at most $\rho$. For a power of two $R$ with $R\rho$ sufficiently small, each list can be split by the **same** coloring into $R$ colors, with the covariance of each color through each cut, including $1/R$ of the initial covariance, between $1/(2R)$ and $2/R$ times the original covariance. One may also prescribe groups of $R$ sites to receive distinct colors.

Indeed at the split from $t$ to $2t$ parts, use the linear fit of each list with $1/t$ of its initial covariance, writing the output rows back in the common site order. Under the induction bounds its squared row norms at real sites are $O(t\rho)$ and its operator norm is bounded. As in the cited proof concatenate the rows for all the fits in separate input spaces, pairing sites within the groups if prescribed. Signing and testing on the individual spaces gives the same $O((t\rho)^{1/4})$ relative error through every cut in each ordering. The sum over dyadic $`t<R`$ is $O((R\rho)^{1/4})$. The proof permits zero initial covariance for a list where only the final comparison is required, using the final whitened rows directly.

Take $R$ the least power of two at least $r$, and let $`T_0`$ be the least common multiple of the finite orders among ratios of unit-modulus conjugates, or one if there are none. On a long finite interval of length divisible by $`RT_0`$ apply the splitting to the following two lists.

* In decreasing order include the contracting rows $`(z^i)_{|z|<1}`$ with artificial covariance the sum of the outer products over the infinite tail to the right.
* In increasing order include the expanding rows $`(z^i)_{|z|>1}`$ with the infinite tail to the left.

In each case an inclusive prefix is a translate of the entire decaying list. Its end leverage is at most $2H$ by (4). In each consecutive aligned block of $`RT_0`$ sites require distinct colors on the $R$ sites of each residue modulo $`T_0`$.

Choose $`B_0`$ so large that in each list the tail at indices $`i\ge B_0`$ contributes at most $1/(16R)$ times the infinite Gram. Thus in **every** window of length $`B_0`$ inside the finite interval each color contributes at least $C/(4R)$ from the left in contracting coordinates and $E/(4R)$ from the right in expanding coordinates, after shifting each end to index zero. Indeed the omitted part including the artificial covariance of that color is bounded by the full omitted tail.

Take the original interval sufficiently long to find two aligned interior cuts more than $`2B_0`$ apart with identical color strings on the $`B_0`$ sites on either side. This uses only finitely many strings. Repeat the segment between them periodically. All length-$`B_0`$ windows across a join still meet the two bounds, and the residue requirements persist. Merge excess colors into the first color. The resulting period has each color on at least a fraction $1/R$ of each residue modulo $`T_0`$.

For any such periodic pattern, in the unit-modulus block the off-diagonal terms for ratios of infinite order tend uniformly to zero by geometric summation along periods. Within each class of finite-order ratios the outer products are constant on residues modulo $`T_0`$ in the shifted coordinates. Hence residue fractions at least $`a_0`$ give a limiting lower bound $`a_0\mathrm{Id}`$ there, by comparison with the full sum. This holds uniformly in the starting phase. The two end windows bound the other diagonal blocks below and all cross terms between the three blocks tend uniformly to zero as before. This proves the Gram assertion up to an absolute constant, also if the two window lower bounds and the residue fractions are halved.

It remains to enforce integral generation. For each color the nonnegative sites span a finite-index sublattice $`L_D`$ by the Gram assertion. Preserve an initial segment generating every $`L_D`$. Let $N$ be a common multiple of the indices, and $\ell$ an order of multiplication by $\alpha$ modulo $N\mathbb Z[\alpha]$, taking $\ell=1$ if $N=1$. Take a much longer period, a multiple of both $\ell$ and the old period. Outside the preserved segment, for each color and each $`0\le j<d`$ assign it one site $i\equiv j\bmod\ell$. These $rd$ sites can be taken cyclically more than $`2B_0`$ apart by taking the period large. Leave all other sites as before. The residue fractions are still at least $1/(2R)$ for a long enough period. Each window loses at most one site, of normalized squared norm at most $2H$ by (4), so both window bounds retain at least half their values. The new period contains generators of $`L_D\supseteq N\mathbb Z^d`$ and representatives of the power basis modulo $N$ in each color. It therefore generates $\mathbb Z^d$ in each color. Translating a full period by a multiple of the period acts unimodularly on the columns. This proves (5).

A neighbor in the retained ordering can be several integer steps away. To bound its leverage, extend the full interval up to but excluding that neighbor. No new site of the given color enters. By (5) and the full neighbor bound, the retained leverage is at most $`3rH/c_0`$. Hence the [periodic covering theorem (2)](covering-the-relations-on-a-periodic-set-of-sites.md#two-one-sided-predictions) gives sup norm covering radius at most $1.47$ for the integral relations in the real kernel on each sufficiently long interval of a color. Its hypotheses hold since $rH$ is small and the gaps are bounded.

## Extending the colors and keeping volume

Fix the period and then a length $m$ sufficiently large that all preceding conclusions, including covering, hold for every interval of that length. Only now let $n$ be sufficiently large. Write $I=[0,n)$ and take $\eta=4H$. Use the [volume partition lemma](keeping-the-volume-in-many-colors-with-prescribed-sites.md#a-partition-estimate) with a reciprocal power of two $`p_0`$ between $\eta^{1/10}/2$ and $\eta^{1/10}$. The full leverage bound is at most $\eta$, and $r\le\eta^{-1/100}$. In Lewis coordinates $`v_i`$ becomes $`\omega_i u_i`$ with $`\|u_i\|=1`$ and

~~~math
          C_J'=\sum_{i\in J}\omega_i u_i u_i^\top,\qquad
          C_I'=\mathrm{Id},\qquad \max_i\omega_i\le\eta .
~~~

We keep the original coordinates for $`G_J`$ and volumes. Since $`\sum_i\omega_i=d`$, one of the disjoint length-$`m`$ blocks in the middle half of $I$, say $F$, has $`\sum_{i\in F}\omega_i\le p_0^2`$ once $n$ is large enough. Color $F$ by (5), writing $`F_c`$ for its parts.

Use the simultaneous splitting on $I\setminus F$ into $`1/p_0`$ groups, with the following three comparisons.

* For each of the two sides start at $`G_F`$ and add the sites of that side moving outward, using zero rows on the other side. The full neighbor bound controls every leverage.
* For the last list start at $`C_F'`$ and add the columns $`\sqrt{\omega_i}u_i`$ on the exterior. Here we only need the final comparison, for which the squared row norms in the full system are $`\omega_i\le\eta`$. In each split use the current total including the current share of $`C_F'`$ to whiten the real rows, and halve that share exactly.

Take distinct groups $`J_1,\ldots,J_r`$. For every initial outward segment $U$ on either side and each $c$ we have

~~~math
     p_0G_F+G_{J_c\cap U}\succeq(p_0/2)G_{F\cup U},
       \qquad (p_0/2)\mathrm{Id}\preceq p_0C_F'+C_{J_c}'
                                  \preceq 2p_0\mathrm{Id}.           \tag{6}
~~~

Apply the volume partition lemma (4) with forbidden sites $F$ and prescribed sets $`J_c`$. It partitions the exterior into $`E_c\supseteq J_c`$ with

~~~math
          \ln\mathop{\mathrm{vol}} Z_{E_c}
              =\ln\mathop{\mathrm{vol}} Z_I-d\ln r+O(d\eta^{1/40}).     \tag{7}
~~~

For each color start with $`F_c`$ and add $`E_c`$ in outward order on each side. The matrix $`G_{F_c}`$ dominates $`p_0G_F`$ by (5). Thus just before adding any site $i$, the Gram matrix on the preceding sites $W$ of the color dominates $`(p_0/2)G_{F\cup U}`$, taking $U$ to be **all** exterior sites on that side strictly before $i$. This uses (6) and $`J_c\subseteq E_c`$. In particular

~~~math
                 v_i^\top G_W^{-1}v_i\le 6H/p_0=:\xi.                \tag{8}
~~~

## Rounding and counting

Write $`I_c=F_c\cup E_c`$, $`\mu_c=\tfrac12\sum_{i\in I_c}v_i`$, $\tau=0.01$ and $\beta=1-4.5\xi^{1/3}$. For every integer $h\ge1$,

~~~math
  \mathbb Z^d\cap\big(h\mu_c+h\beta Z_{E_c}+2h\tau Z_{F_c}\big)
                            \subseteq hA_{I_c}.                       \tag{9}
~~~

We give the details since the initial sites need not be consecutive. Use the [one-step body inclusion and initial amplitude](../2026-12-23/rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#an-interval-that-can-absorb-both-rounding-errors). With $`\delta_0=1.5\xi^{1/3}`$ and $`b_0=3\delta_0-2\delta_0^2/3`$, start with $`K=V_{F_c}(-\tau,\tau)^{F_c}`$, which admits the matrix $`(2\tau/\pi)^2 G_{F_c}`$ by projecting the product cosine amplitude. Here admission means that a unit $L^2$ amplitude in $`H^1_0(K)`$ has derivative Gram at most the inverse matrix. The initial matrix dominates $`(b_0/4)G_{F_c}`$ for small $H$.

At each new site perform $h$ steps with $`v=v_i/2`$. The available matrix $M$ dominates $`(b_0/4)G_W`$, so $`v^\top M^{-1}v\le\xi/b_0`$ by (8). The cited inclusion gives a symmetric open convex body $K'$ admitting $`M+b_0 vv^\top`$ with

~~~math
                       K'+[-\beta,\beta]v\subseteq(K-v)\cup(K+v).
~~~

Update $K$ and $M$ at each step. Starting at zero in the last body, read the inclusions backwards, dividing each exterior offset into $h$ equal pieces. This gives exterior digits from zero to $h$ and an error in the initial open body. The remaining target is integral and has a real preimage on $`F_c`$ within $(h+1)\tau$ of the constant $h/2$ in sup norm. By generation and covering it has an integral preimage within $`1.47+(h+1)\tau<1+h/2`$ of the same constant. These coordinates lie in $[0,h]$, proving (9).

On $`F_c`$ the maximum ordinary leverage is at most $`3rH/c_0`$, by (5) and the full internal bound. The [projected cell estimate (7)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) gives a measurable fundamental cell for $\mathbb Z^d$ inside $`2\pi\sqrt{3rH/c_0}\, Z_{F_c}\subseteq 2\tau Z_{F_c}`$. Subtracting the cell from the points of $`h\mu_c+h\beta Z_{E_c}`$ puts them at integer points counted in (9). Conversely adding a full-list cell to the points of $hA$ enlarges the centered zonotope by at most $`2\pi\sqrt{3H}\,Z_I`$. Thus

~~~math
     |hA_{I_c}|\ge(h\beta)^d\mathop{\mathrm{vol}} Z_{E_c},
               \qquad |hA|\le(h+2\pi\sqrt{3H})^d\mathop{\mathrm{vol}} Z_I.
                                                                    \tag{10}
~~~

At $h=1$, (7) and (10) yield the other half of (2), since $\xi^{1/3}\ll H^{3/10}$.

For (3) use a single color and the full interval $F$ as the initial block. We can take $\xi=3H$ directly by the neighbor bound. Choose $F$ among disjoint length-$`m`$ blocks to meet a proportion at most $H^{1/3}$ of the total absolute weight of full minors, once $n$ is large. This is possible since each minor meets at most $d$ blocks. The sum of the absolute minors is the zonotope volume, so $`\mathop{\mathrm{vol}} Z_{I\setminus F}\ge(1-H^{1/3})\mathop{\mathrm{vol}} Z_I`$. The resulting (10) gives

~~~math
           \ln |hA|=d\ln h+\ln\mathop{\mathrm{vol}} Z_I+O(dH^{1/3})
~~~

uniformly in $h$. Subtract the case $h=1$ to obtain (3).
