# Weighted subset masks at several expanding conjugates

Fix $L>1$ and set $z=1/L$, $\lambda=\ln(1+z)$. For a nontorsion algebraic unit $\alpha$, let $b_L(\alpha)$ be the limiting maximum fraction of positions in an initial interval on which every subset-sum fiber has total weight at most one, with a subset $S$ weighted by $z^{|S|}$. The empty subset counts. We obtain a lower bound that **adds the logarithmic radii at several expanding places**, counting a complex pair twice. When those places account for asymptotically all of $\ln M(\alpha)$ this gives the leading constant. [Definition of the limiting density](the-exact-density-of-masks-with-exponentially-bounded-ordinary-subset-fibers.md) · [The real Salem case](the-sharp-weighted-mask-density-at-a-small-salem-number.md)

## Hypotheses and estimate

Consider a sequence of units and select a fixed finite number of their expanding real conjugates and distinct nonreal conjugate pairs. For each place $j$ let $h_j$ be the logarithm of its modulus and let $d_j=1$ or $2$ according as the place is real or complex. Write $h=\max_j h_j\to0$, $`H_*=\sum_j d_jh_j`$. Assume $h_j/h\to c_j$ and that the positive $c_j$ belonging to the **real** places are pairwise distinct. The complex places may have equal limiting ratios. Ignore places with $c_j=0$ in the next hypothesis.

For the remaining complex places, choose one argument $\theta_j$ from each pair and write $\theta$ for the resulting vector. Suppose every fixed nonzero integer vector $v$ of the same length satisfies
```math
             \frac{\mathop{\mathrm{dist}}(v\cdot\theta,\,2\pi\mathbb Z)}{h}
                      \ \longrightarrow\ \infty .                              \tag{1}
```
This condition is vacuous if no complex places remain. It permits integer relations among limiting arguments provided the corresponding distances are asymptotically larger than $h$ along the sequence. Then
```math
                 \liminf \frac{b_L(\alpha)}{H_*}\ \ge\ \frac1\lambda .            \tag{2}
```
For complex places alone one may omit convergence of the individual ratios provided (1) holds on the whole vector. Pass to a subsequence realizing the lower limit and then to a further subsequence on which all ratios converge. The terms with zero limiting ratio contribute $o(h)$ in total, and $`H_*\ge h`$.

Every weighted-good mask of size $k$ puts total mass $(1+z)^k$ on distinct endpoint fibers of mass at most one. The count of all binary endpoints in width $n$ is at most $O_\alpha((1+n)^{\deg\alpha} M(\alpha)^n)$ by the usual archimedean embedding box. Hence $b_L(\alpha)\le\ln M(\alpha)/\lambda$. If $`H_*/\ln M(\alpha)\to1`$, (2) yields $b_L(\alpha)\sim\ln M(\alpha)/\lambda$. This describes the loss of density along such a sequence if units of arbitrarily small measure occur. The existence of a uniform Mahler gap remains open. [Embedding estimate](positive-real-conjugates-bound-the-largest-ordinary-subset-fiber.md#how-close-the-bound-is-at-a-salem-number)

## Constructing one block in the product of the embeddings

Discard the $c_j=0$ places, put $B=\sum_j d_jc_j>0$ and $D=\sum_j d_j$. Identify the product with $\mathbb R^D$, using two real coordinates for each complex place. Independently choose $m$ digits on a curve by sampling $t$ uniformly from $[0,1]$ for each digit. The real place $j$ has coordinate $e^{c_jt}$. At each complex place choose a distinct $\omega_j\in(0,1/4)$ and use $e^{(c_j+i\omega_j)t}$. Thus all digits have bounded modulus and at least one real coordinate stays strictly positive.

Fix $\eta>0$, put $T=m(\lambda+\eta)/B$ and $\epsilon_j=e^{-Tc_j}$. Use axis-parallel boxes with half-width $\epsilon_j$ in each of the $d_j$ corresponding coordinates. For every sufficiently large $m$ some choice of digits has the following property:
```math
 \sum_{S:\,\text{digit sum of }S\text{ lies in }Q}z^{|S|}\le1
                          \quad\text{for every such box } Q.                    \tag{3}
```
The volume scale in (3) is $\prod_j\epsilon_j^{d_j}=e^{-m(\lambda+\eta)}$.

Let $\mu$ be the law on the curve. Some fixed convolution power of $\mu$ has a bounded Lebesgue density. Indeed the derivatives of orders $1,\ldots,D$ of the parametrization span $\mathbb R^D$ at each point. After complexifying, the columns are given by the distinct nonzero exponents $c_j$ for real places and $c_j\pm i\omega_j$ for complex pairs. The determinant is a Vandermonde determinant times nonzero factors. Compactness gives a uniform lower bound on the largest of the first $D$ directional derivatives in any unit direction. Divide $[0,1]$ into a bounded number of short intervals. At the midpoint pick a derivative achieving the lower bound, which persists throughout that interval by the uniform higher derivative bounds. The one-dimensional van der Corput estimate for orders $2$ through $D$, and integration by parts for order one, give $|\widehat\mu(\xi)|\ll (1+|\xi|)^{-1/D}$. Taking $k=D^2+1$ copies makes the Fourier transform integrable and proves the assertion. [Van der Corput estimate, Lemma 2.5](https://www.math.ucla.edu/~tao/247b.1.07w/notes8.pdf#page=5)

For a small fixed $\delta>0$, with probability tending to one no two distinct subsets of size at most $\delta m$ have sums in a common box. For each nonzero signed difference condition on all but one involved digit. A scalar coordinate of that digit is monotone with derivative bounded below in absolute value: use a real exponential if present, or the imaginary part of one complex exponential. The chance of the required interval hit is $O(\epsilon_j)$. There are at most $\sum_{s\le2\delta m}\binom ms2^s$ signed differences. Their exponential rate tends to zero with $\delta$, while $\epsilon_j$ decays exponentially in $m$. Furthermore no nonempty sum can be in a box with the empty sum for large $m$, by the positive real coordinate of every digit.

We next bound the mass of subsets of size greater than $\delta m$ in every box at once. For a fixed integer $r\ge2$, sum the weights $z^{\sum |S_i|}$ of all ordered $r$-tuples of these subsets for which every difference from the first digit sum is within $2\epsilon_j$ in the corresponding real coordinates. If one box has mass $w$ from these subsets, this statistic is at least $w^r$.

The binary incidence columns of a tuple have at most $2^r$ types. Remove all sites whose column occurs fewer than $k$ times, at a cost of at most $k2^r$ sites. Their locations and values can be specified in $m^{O_r(1)}$ ways for fixed $D$. Let $s$ be the rank of the remaining columns after subtracting the first row from all the other rows. Choose $s$ independent difference columns and one corresponding original type for each. From each chosen type use exactly $k$ sites and condition on all digits outside these $ks$ sites. In each chosen group the sum of its $k$ digits has bounded density in $\mathbb R^D$. These $s$ sums are independent. On some $s$ difference rows their coefficient matrix is an invertible integer matrix, with determinant of modulus at least one. The joint density on those rows is bounded by a constant depending on $r$ and the curve. Hence the probability of a close tuple is at most
```math
                    O_{r,\mu}(1)\Big(\prod_j\epsilon_j^{d_j}\Big)^s .            \tag{4}
```
For $s=0$ use the bound one.

Adjoining the all-ones vector to the real span of the remaining original columns gives a space of dimension $d=s+1$. For fixed $r$ there are only finitely many such spaces. Fix one. On it, $d$ suitably chosen row coordinates determine each column. Summing the weights on these determining rows over their possible binary entries costs at most $(1+z)^{dm}$. Each other row contains at least $\delta m-O_r(1)$ occupied sites after the removals, so its weight is at most $z^{\delta m-O_r(1)}$. These estimates and (4) bound the exponential rate of the expected statistic, at this $d$, by
```math
   d\lambda-\delta(r-d)\ln L-(d-1)(\lambda+\eta)
       =\lambda-\delta(r-d)\ln L-(d-1)\eta .
```
Take $r$ fixed and sufficiently large that this is negative for all $1\le d\le r$. Polynomial factors in $m$ have no effect. Markov's inequality now gives mass less than $1-z$ from the large subsets in every box with probability tending to one. A box away from zero contains at most one of the small subsets, of weight at most $z$ if nonempty. Any box containing the empty sum has mass exactly one. This proves (3).

## Selecting the exponents and repeating the block

Fix such a block with its $m$ distinct sampling parameters; distinctness holds almost surely. As $h\to0$, each digit can be approximated arbitrarily closely by an actual power using an even exponent $\ell$ with $h\ell$ near its prescribed $t$. Indeed, on the even integers in a window of length $\gamma/h$, for fixed $\gamma>0$, the average of every nonconstant angular character tends to zero uniformly in the start. The geometric sum is bounded after division by the number of terms by $`O_\gamma(h/\mathop{\mathrm{dist}}(2v\cdot\theta,2\pi\mathbb Z))`$, which tends to zero by (1) applied to $2v$. Trigonometric approximation, or the Weyl criterion, gives a visit to every prescribed open box of angles in that window. Choose disjoint small time windows around the finitely many digits and approximate the desired angles $\omega_jt$. Even exponents also make all real embeddings positive. In particular we can make the sum of the coordinate errors of the approximations over all $m$ digits less than $\epsilon_j/4$ in each coordinate.

Write $c_{\min}=\min_j c_j>0$. Choose an integer period $g$ with
```math
  hg=T+\frac{\ln(100\,e^2m)}{c_{\min}}+o(1)
```
as $h\to0$ at fixed $m$. For large $m$ the period is longer than the width of the chosen block. Repeat the same exponent pattern at all nonnegative translates by $g$. In the coordinates of any latest block, divide each place by its corresponding period power. All earlier terms together have, in the complex modulus or real absolute value at place $j$, size at most $e^2m/(e^{h_jg}-1)<\epsilon_j/4$ for all sufficiently small $h$. Division by a complex power here includes its rotation.

For a fixed target this puts every possible choice on the latest block into one of the boxes in (3) centered at the normalized target, after replacing its digits by the model digits. The earlier blocks for each such choice have weighted mass at most one by induction. Summing over the admissible choices on the latest block therefore preserves the bound one. It holds for all finite unions of periods and for their subsets. Equality of the original algebraic readings implies equality in all the selected embeddings. The resulting mask density is $m/g$, so $b_L(\alpha)\ge m/g$. Take the lower limit along the sequence at fixed $m$, then $m\to\infty$ and $\eta\downarrow0$. Since $`H_*/h\to B`$, this proves (2).

For a fixed source of Mahler measure below two, all binary equalities in the original width $n=\lceil\log_2p\rceil$ persist exactly at every sufficiently large prime-field reduction. A nonzero native binary difference has norm of absolute value at most $n^{\deg\alpha}M(\alpha)^{n-1}<p$. Thus the full weighted mask densities at those primes converge to the native density for each fixed source first. No prime threshold uniform across varying sources is needed in (2).
