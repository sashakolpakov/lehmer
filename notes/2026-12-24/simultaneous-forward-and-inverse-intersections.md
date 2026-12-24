# Simultaneous forward and inverse intersections

## Counting lists of slopes in the original prime group

For an $n$-bit prime $p$ and $x$ of order at least $n$ in its multiplicative group write

~~~math
    A_v=\sum_{i=0}^{v-1}\{0,x^i\},\quad S_v=\ln|A_v|,\quad
    A=A_n,\quad D=A-A,\quad S=S_n,\quad
    s=S/n,\quad L=\ln(1/s),\quad B=2S_{n/2}-S .
~~~

Given an ordered list $`a=(a_1,\ldots,a_k)`$ of nonzero residues, allowing repetitions, put

~~~math
     F_\pm(a)=\#\{z\in D:a_i^{\pm1}z\in D\text{ for all }i\}.
~~~

For $B\le T\le2S$ let $`N_k(T)`$ count the lists satisfying

~~~math
                   F_+(a),F_-(a)\ge2,\qquad
                   F_+(a)F_-(a)\ge\exp(2S-T).                       \tag{1}
~~~

At $T=2S$ only one nonzero witness is needed in each direction. The two witnesses may be different. The same upper bounds apply to common intersections of translates of $A$ with the two lists of dilates. Indeed one can subtract a fixed point of each intersection from all its points to obtain the corresponding witnesses in $D$.

Use the [retained lengths and near-minimizers](independent-binary-readings-at-many-powers-of-one-multiplier.md#a-cartesian-product-inside-the-joint-image). At $n=2^j$ let $`s_j`$ be the minimum of $s$ over all eligible inputs, require $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, and assume $`s\le(1+O(1/j))s_j`$ and $`s_j\to0`$.

**Theorem.** Uniformly for every integer $k\ge1$ and every $B\le T\le2S$,

~~~math
 \boxed{\displaystyle
      \ln\max(1,N_k(T))\le(1+o(1))T
                  \max\left(1,\frac{k\ln2}{\ln(T/B)+L/3}\right).}   \tag{2}
~~~

The stronger denominator $\ln(T/d)$ holds with $d$ the degree of the retained lift. In particular a bounded number of slopes costs at most $(1+o(1))T$ in total. The bound holds even for a number growing up to $(\ln(T/B)+L/3)/\ln2$. The first branch is attained to leading order by distinct slopes from shifts of the same quotient of two ordinary sums at every fixed positive fraction of the full scale, as proved below.

This uses both lists together. The earlier [matrix estimate on a common intersection](../2026-12-23/the-height-of-a-matrix-on-a-common-intersection.md#a-bound-for-all-linear-readings) controls a joint projective height at a winning unit. Here the sum of the two projective heights controls the entire range of valuations at each prime. Counting these ranges gives (2) at the original bit length, including intersections of bounded size.

## Consequences for products and concentration

Let $E$ be a nonempty set of slopes. If a fraction at least $\exp(-\delta T)$ of its ordered $k$-tuples satisfy (1), then

~~~math
   \ln |E|\le (1+o(1))T
        \max\left(\frac1k,\frac{\ln2}{\ln(T/B)+L/3}\right)
                                +\frac{\delta T}{k}.                  \tag{3}
~~~

This is immediate by counting. For instance, take $T=B$ and $k\ge L/(3\ln2)$. If $\delta=o(1)$ then $`\ln|E|\le(3\ln2+o(1))B/L`$. Even a very small fraction of successful lists suffices.

For a test for uniform exponential growth, fix $\eta>0$, $\delta\ge0$ and an integer $k>(1+\delta)/\eta$. It suffices that at one exact minimizer per sufficiently late retained length there exist $T$ in the stated range and $E$ with $`\ln |E|\ge\eta T`$ and a fraction at least $\exp(-\delta T)$ of successful lists. Indeed (3) is incompatible with this along a sequence with $`s_j\to0`$, and such a sequence would follow from failure of growth by the [retained index argument](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). The required lower bound on concentration is open.

At the opposite endpoint one gets a pointwise product bound

~~~math
 \boxed{\displaystyle
   \ln\max_{z\ne0}\#\{(u,v)\in D^2:uv=z\}
          \le (2\ln2+o(1))\frac{S}{\ln(S/d)}.}                       \tag{4}
~~~

Indeed choose one representation $`(u_0,v_0)`$ of a represented $z$. Take $E$ to consist of the ratios $`u/u_0`$ from its representations. Every list from $E$ passes (1) at $T=2S$, with witnesses $`u_0,v_0`$. Apply (3) with the stronger denominator and $k$ arbitrarily large. The same bound therefore applies to a set of possible ratios even when only a fraction $\exp(-o(S))$ of lists of length $k\ge\ln(2S/d)/\ln2$ have witnesses, with no fixed product specified. Compare the [fixed-field estimate for translated subsets](../2026-12-22/the-sharp-scale-for-products-in-a-fixed-number-field.md#an-exact-constant-for-translated-subsets).

## A common graph for each direction

Use the [retained lift and volume estimates (1)–(3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate). Let $\alpha$ lift $x$, $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$, $O=\mathbb Z[\alpha]$, $H$ the log Mahler measure of $\alpha$, and $X=S-nH$. We use

~~~math
   H\sim s,\qquad B\sim X=o(S),\qquad d\ln n=o(S),\qquad
   d\le R:=d+\sqrt{dXsL}+Xs\ll Xs^{1/3}/L .                        \tag{5}
~~~

Here $B\sim X$ follows from the [two losses at retained lengths](../2026-12-23/the-loss-on-both-sides-of-a-retained-length.md#two-counts-from-the-same-multiplier).

Lift each member of $D$ by a difference of binary readings at $\alpha$. All products of two such differences agree before reduction if they agree after reduction. Indeed a nonzero difference of products has log absolute norm at most $`2nH+d\ln(2n^2)<\ln p`$, and reduction to zero would imply divisibility by $p$. This also gives unique lifts of differences by multiplying by one.

If $`F_+\ge2`$, divide each lifted $`a_i z`$ by the lift of a fixed nonzero witness $z$. This gives $`\beta_i\in K^\times`$ independent of the witness by the product test. If $`F_-\ge2`$ the inverse list lifts to $`\beta_i^{-1}`$ by the same test. The lifted tuple determines the original one since the denominators used in its construction are nonzero on reduction.

Put $`\beta_0=1`$. For the forward list let

~~~math
  I=\{u\in O:\beta_i u\in O\text{ for all }i\},\qquad
  \mathcal H(\beta)=\sum_v d_v\ln\max_{0\le i\le k}|\beta_i|_v .
~~~

Use absolute values extending the ordinary ones on $\mathbb Q$ and local degrees $`d_v`$. Thus the archimedean part counts complex embeddings twice per pair. The ideal $I$ has finite index by clearing denominators.

The finite part of $\mathcal H(\beta)$ is at most $\ln[O:I]$. In fact write $`P_i`$ for multiplication by $`\beta_i`$ in the integral power basis and let $U$ be a basis matrix of $I$. For indeterminates $`y_i`$ the determinant

~~~math
        \det\left(\sum_{i=0}^k y_i P_i U\right)
           =\det U\prod_{\sigma:K\hookrightarrow\overline{\mathbb Q}_q}
                        \left(\sum_{i=0}^k y_i\sigma\beta_i\right)
~~~

has integer coefficients. At a rational prime $q$, the maximum absolute value of the coefficients is multiplicative, by scaling each factor to maximum one and reducing over a residue field. Thus $`|\det U|_q\prod_\sigma\max_i|\sigma\beta_i|_q\le1`$. Summing the log inequalities proves the claim, also for a nonmaximal order.

We next prove

~~~math
          \ln F_+\le (S-\mathcal H(\beta))_++O(R+kd).              \tag{6}
~~~

Use the [Lewis matrix and exterior bound](the-affine-overlap-of-steps-from-the-growth-of-two-binary-words.md#counting-pairs-by-a-lattice-of-relations) $M$ for the first $n$ power columns in $O$. In the metric $M^{-1}$, differences of binary readings have norm at most $2\sqrt d$. Also $\ell(M)=\tfrac12\ln\det M\le S+O(R)$ by the normalized volume comparison and the identity case of the cited volume estimate. In this metric the log norm of every exterior power of multiplication by $\alpha$ is at most $O((S+R+d)/n)=O(s)$.

On $I$ take the squared norm

~~~math
       \|u\|_Q^2=\frac1{k+1}\sum_{i=0}^k\|M^{-1/2}P_i u\|_2^2 .
~~~

Its log covolume satisfies

~~~math
     \ln\det_Q I\ \ge\ -\ell(M)+\mathcal H(\beta)-\tfrac d2\ln(k+1).
                                                                         \tag{7}
~~~

To see this normalize coordinates first by $M^{-1/2}$. The new matrices $`M^{-1/2}P_i M^{1/2}`$ have a common complex eigenbasis indexed by embeddings of $K$. Applying Gram–Schmidt to this basis gives simultaneous upper triangular matrices in an orthonormal basis. Stack the matrices vertically. For each diagonal position select the corresponding row from a matrix attaining the largest diagonal modulus there. This minor has modulus $`\prod_\sigma\max_i|\sigma\beta_i|`$ and bounds the column volume from below by Cauchy–Binet. The initial coordinate change costs $\ell(M)$, the averaging costs $d\ln(k+1)/2$, and the index supplies the finite part above.

Multiplication by $\alpha$ preserves $I$ in both directions. Its graph in the $k+1$ copies defining $Q$ is invariant under simultaneous multiplication, so the log exterior bound there is $O((k+1)s)$. More explicitly the map $`u\mapsto(P_i u)_i/\sqrt{k+1}`$ intertwines the two actions and is an isometry. The direct sum bound follows by multiplying the singular values above one.

The minimum log covolume on sublattices of $I$, allowing zero, is at least $`\min(0,\ln\det_Q I)-O(d(k+1)s)`$. Indeed start at a minimizer $`J_0`$ and form $`J_{i+1}=J_0+\alpha J_i`$. By submodularity the new log covolume is at most that of $`\alpha J_i`$, since the intersection $`J_0\cap\alpha J_i`$ costs at least as much as $`J_0`$. The exterior bound therefore limits each increase to $O((k+1)s)$. Within $d$ steps the span is invariant and therefore zero or the entire field by irreducibility. Saturating the final sum can only decrease its covolume.

Every lifted witness belongs to $I$ with $Q$-norm at most $2\sqrt d$. By the [Gaussian bound (13)](deleting-an-interval-from-the-ordinary-subset-sums.md#from-invariant-subspaces-to-every-lattice) at threshold zero and fixed small width, the log count is at most the negative of the minimum log covolume plus $O(d)$. This proves (6) by (7). The same estimate applies to the inverse list.

## Counting valuations in both directions

Put $z=T/d$. By (5), $z\to\infty$ uniformly and $R=o(T)$. First restrict to

~~~math
         1\le k\le k_0=
           \left\lfloor\frac{\ln z-3\ln\ln z}{\ln2}\right\rfloor .
~~~

Every successful list has

~~~math
                  \mathcal H(\beta)+\mathcal H(\beta^{-1})
                                      \le (1+o(1))T .                \tag{8}
~~~

Indeed write $`t_\pm=S-\ln F_\pm`$. These satisfy $`t_++t_-\le T`$, and $`t_\pm\ge-O(R)`$ since $`|D|=|2A|`$ by complementation and the [alphabet estimate (2)](one-saturation-threshold-for-every-ideal-and-every-alphabet.md#counting-every-residue-including-the-largest-fiber). When $`\ln F_+`$ exceeds the error in (6), the forward height is at most $`t_++O(R+kd)`$. Otherwise use the projective coordinates $`z',a_1z',\ldots,a_k z'`$ lifted as differences from a single nonzero witness $z'$. The finite contributions are nonpositive in these coordinates, and the archimedean sum is at most $nH+d\ln n$. The product formula preserves height under the change of coordinates. In this case $S\le T+O(R+kd)$, so $d\ln n=o(T)$ by (5). Thus either way the forward height is at most $`t_++o(T)`$ since $kd=o(T)$. Repeat for the other direction.

Denote the upper bound in (8) by $Y=(1+o(1))T$. At each finite prime ideal $\mathfrak p$ in the maximal order of $K$, the contribution of both heights is

~~~math
    (\max_i v_{\mathfrak p}(\beta_i)-\min_i v_{\mathfrak p}(\beta_i))
                  \ln N\mathfrak p ,
~~~

using integer valuations and including index zero. Decompose the positive entries of the valuation vector into their successive nonempty level sets in $`\{1,\ldots,k\}`$. Do the same for the absolute values of the negative entries. The total number of levels is the displayed range. Record an integral ideal for each nonempty subset and each sign, multiplying it by $\mathfrak p$ for every occurrence of that level set. These $q=2(2^k-1)$ ideals recover all finite valuations, and the product of their norms is at most $e^Y$.

The number of ideal lists has logarithm at most

~~~math
       (1+\delta)Y+qd\ln(1+1/\delta)\qquad(\delta>0).
~~~

Indeed sum the reciprocal norms to power $1+\delta$ and use $`\zeta_K(1+\delta)\le\zeta(1+\delta)^d`$ by comparing Euler factors. With $\delta=1/\ln z$ this is $Y+o(T)$ since $qd\le 2T/(\ln z)^3$.

For each coordinate separately, the sum over embeddings of the absolute logarithms of its moduli is at most $Y$ by (8). Rounding each log down to an integer costs $O(d\ln(2+Y/d))$ nats by counting integer vectors of one-norm at most $Y+d$. With these bins and the finite valuations fixed, divide all candidates for the coordinate by one of them. The resulting units have all conjugates of modulus at most $\mathrm e$. Distinct units are separated by at least one in the maximum embedding norm, by the nonzero integer norm of their difference. Packing thus costs only $O(d)$ more nats. The total extra cost is $O(kd\ln(2+Y/d))=o(T)$. This proves $`\ln\max(1,N_k(T))\le(1+o(1))T`$ through $`k_0`$.

For $`k>k_0`$ every sublist of length $`k_0`$ still satisfies (1). On a uniform successful list, sum the joint entropies of all these sublists. By the chain rule, conditioning each entry only on preceding entries in its sublist, this sum is at least $`\binom{k-1}{k_0-1}\ln N_k(T)`$. Thus $`\ln N_k(T)\le(k/k_0)\ln N_{k_0}(T)`$ whenever the family is nonempty. This proves the stronger form of (2), and (5) gives the stated denominator.

## Sharpness from quotients of shorter words

Fix $`0<\rho<1`$ and take $m=\lfloor\rho n\rfloor$. The [zonotope estimate (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) and [retained bounds (3)](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors) give $`S_v\le vH+O(X)`$ for $v\le n$, using $v\ln2$ below degree $d$. Splitting the full word gives the matching $`S_v\ge S-S_{n-v}\ge vH-O(X)`$. In particular $`S_m\sim\rho S`$. Put $`U=A_m\setminus\{0\}`$. By (4), the product energy of $U$ is at most $`|U|^2\exp(o(S))`$. It equals the quotient energy by cross multiplication. Cauchy–Schwarz now gives

~~~math
                      \ln|U/U|=(2\rho+o(1))S .
~~~

For every $1\le k\le 2\ln(S/d)$ and $u,v\in U$ use the distinct slopes $x^i u/v$ for $`0\le i<k`$. Put $w=n-m-k$ and group triples $`(b,c,f)\in A_w\times A_{n-k}^2`$ by

~~~math
                           (ub-c,\ vb-f).
~~~

The products are in $`m A_{n-k}`$ by convolving the digits, where the integer multiplier denotes repeated addition. By complementation and the alphabet estimate, the log number of labels is at most $`2\ln|(m+1)A|\le 2S+o(S)`$ since $d\ln n=o(S)$. Also $`S_{n-k}\ge S-k\ln2=S-o(S)`$. A largest fiber therefore has log size at least $(1-\rho)S-o(S)$. Its $b$ entries are distinct. Subtract a fixed entry $`b_0`$ from them. Both $`u(b-b_0)`$ and $`v(b-b_0)`$ belong to $`A_{n-k}-A_{n-k}`$.

The values $`v(b-b_0)`$ give forward witnesses for the list. The values $`x^{k-1}u(b-b_0)`$ give inverse witnesses. Every needed shift lies between zero and $k-1$. Thus for some $T=(2\rho+o(1))S$ we have $`\ln N_k(T)\ge (2\rho+o(1))S`$ even counting only lists of distinct slopes. This proves the asserted leading size on the first branch. Taking $\rho$ arbitrarily close to one also proves sharpness there at $T=2S$ by monotonicity.

In fact take $`u,v\in A_{m-k}\setminus\{0\}`$ in the same argument. There are still $\exp((2\rho+o(1))S)$ quotients, and all $k$ shifted slopes now belong to $U/U$. Consequently for $k$ independent uniform draws from the **distinct values** in $U/U$ and $2\le k\le\ln(S/d)$, the same threshold $T$ gives

~~~math
    \ln\Pr\{\text{the slopes are distinct and satisfy (1)}\}
                         =-(2\rho+o(1))(k-1)S .
~~~

The lower bound uses those shifted lists, and the upper bound follows from (2) with denominator $\ln(T/d)$.
