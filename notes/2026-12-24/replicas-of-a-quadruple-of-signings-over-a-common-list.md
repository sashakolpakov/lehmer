# Replicas of a quadruple of signings over a common list

## An exact half moment and a strict bound for the full moment

Use the [four-signing experiment](a-test-using-four-signings-of-the-same-list.md#a-single-probability-in-the-prime-cycle). The prime $p$ has bit length $n$, the multiplier $x$ has order at least $n$, and $I$ ranges over ordered lists of $m$ positions in $[0,n)$ with repetition allowed, with $m$ even. Put

~~~math
  S=\ln\left|\sum_{i\lt n}\{0,x^i\}\right|,\qquad s=S/n.
~~~

Write $`A_I`$ for the signings with zero sum of signs and zero signed sum of powers of $x$ modulo $p$. Put

~~~math
  N_I=|A_I|,\qquad
  E_I=\#\{(a,b,c,d)\in A_I^4:abcd=\mathbf1\},\qquad
  Q_I=E_I/N_I^3 .
~~~

All products of signings are componentwise. Below omit lists with $`N_I=0`$. Use the moments

~~~math
       R_{m,\theta}=\frac{\sum_I N_I Q_I^\theta}{\sum_I N_I},
                         \qquad P_m=R_{m,1}.
~~~

Suppose uniform exponential growth fails and take any minimizing pair on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). For $m/S\to t\ge2$ with $t$ fixed, the [moment formula (2)](the-cube-root-of-the-number-of-four-signing-relations.md#a-maximum-over-four-numbers) extends to every $0\lt\theta\le1/2$,

~~~math
   \boxed{\displaystyle
    \lim\frac{\ln R_{m,\theta}}S
       =\max_{\substack{x_j\ge0\\\sum_{j=1}^4 x_j=1}}
        \left\{t\ln\left(\sum_{j=1}^4 x_j(j/4)^\theta\right)
                -\theta\sum_{j=1}^4 x_j(j-3)\right\}.}              \tag{1}
~~~

At $t=3$ the half moment gives $`-\ln R_{m,1/2}/m\to\frac12\ln(4/3)`$. For the probability itself we obtain a strict improvement over the estimate from $`P_m\le R_{m,1/2}`$,

~~~math
 \boxed{\displaystyle
     \tfrac12\ln(4/3)+4\cdot10^{-8}
       \ \le\ \liminf\frac{-\ln P_m}{m}
       \ \le\ \limsup\frac{-\ln P_m}{m}
       \ \le\ \ln(4/3).}                                             \tag{2}
~~~

The last inequality follows by Jensen since $`P_m\ge R_{m,1/2}^2`$. The first uses a prediction of the common signing by many other signings. We do not determine the exact exponent of $`P_m`$ or establish uniform growth.

## Conditional copies and the entropy estimates

Take a permutation-invariant distribution on lists $I$ with $\mathsf H(I)\ge m\ln n-O(S)$, where all entropies are in nats. Given $I$ draw a uniform quadruple counted by $`E_I`$, and let $a$ be its first signing. Define

~~~math
   L=\mathbb E\ln N_I,\qquad J=\mathbb E\ln E_I,\qquad
   A=\mathsf H(a\mid I),\qquad h=J-A.
~~~

Thus $A\le L$. Given $(I,a)$ take $k$ conditionally independent copies of the remaining triple, denoted by $`(b_\ell,c_\ell,d_\ell)`$ for $1\le\ell\le k$. Here $k$ is arbitrary but fixed before taking limits. Let $`W_k`$ contain all these letters, the common signing and the list. Then

~~~math
           \mathsf H(W_k)=\mathsf H(I)+A+kh,\qquad
           \mathsf H(W_1)=\mathsf H(I)+J,                             \tag{3}
~~~

where $`W_1`$ uses only the first copy.

Within a slot the quadruple is the first sign $\sigma$ times one of the four representatives $(1,u,v,uv)$ with $u,v=\pm1$. Call the choice of representative its color. Write $`C_\ell`$ for the color of copy $\ell$ in this slot. Given the list, the joint letters can thus be expressed using the sign and $k$ colors.

Use the [short block proof (3)](the-threshold-for-intersections-of-zero-subrelation-sums.md#what-a-short-block-costs) with the full word $`W_k`$. As in the [projected entropy bounds](the-cube-root-of-the-number-of-four-signing-relations.md#the-upper-bound), choose a prefix $P$ of length $o(S)$, retaining the full prefix also when estimating $`W_1`$ or $I$. Let $`\nu_i`$ be the conditional probability of position $i$ in the next slot. At $i$ call a sign and color tuple active if its joint probability with $i$ given $P$ is at least $\eta/n$, with $\eta\to0$ sufficiently slowly. The total probability of inactive letters is at most $2\cdot4^k\eta=o(1)$. Write $U$ for the sites having an active tuple.

For clarity, the exchangeable block comparison here requires only the stated entropy lower bound on $I$. The conditional one-letter entropies stay between $`\ln n-O_k(1)`$ and $`\ln n+O_k(1)`$ through a sufficiently short fixed initial fraction. Choose a block of small entropy drop, as in the cited argument. Given the prefix and projected suffix the sum on the projected block is determined, since each signing has zero sum of powers. Subtract its conditional entropy from the separate entropy bounds on the projected block and suffix. The Poisson comparison at the unit uses the full block divergence and the projected value function, and subtracts $s$ times the sum of the active ranks up to $o(S)$. All ranks here are formal ranks of constant vectors over $\mathbb Q$. Recording the other prefix signs costs $o(S)$, and for $I$ we use just subadditivity. These statements hold simultaneously for the two projections and the full word.

In the rational coordinates given by the four representatives, the value vector at the slot for the full word is

~~~math
                \sigma(e_{C_1},\ldots,e_{C_k})\in\mathbb Q^{4k}
~~~

with the signing repeated in the first coordinate of each original quadruple. The four representatives are independent. At $i\in U$ let $`r_{i\ell}`$ be the affine dimension of the active color vectors $`(e_{C_1},\ldots,e_{C_\ell})`$, forgetting the overall sign, and $`r_{i0}=0`$. Set

~~~math
              j_{i\ell}=1+r_{i\ell}-r_{i,\ell-1}\in\{1,2,3,4\}.
~~~

The active rank for the full word is $`1+\sum_\ell(j_{i\ell}-1)`$, since the coordinates of a color vector in each copy sum to one. For the first word it is $`j_{i1}`$. Given the earlier colors, the active options for the next color lie in a translate of a fixed subspace of dimension $`j_{i\ell}-1`$, namely the kernel of projection of the affine direction space onto the preceding copies. Since the four simplex vertices are affinely independent there are at most $`j_{i\ell}`$ options. This remains true when the common sign is given.

For the next slot, condition on $P$, position $i$ and activity. Use this conditional law to define

~~~math
          d_{i\ell}=\ln j_{i\ell}
                 -\mathsf H(C_\ell\mid\sigma,C_1,\ldots,C_{\ell-1})
                         \ \ge0 .
~~~

Both $`j_{i\ell}`$ and $`d_{i\ell}`$ depend on $P$. On inactive sites use $`j_{i\ell}=1`$ and $`d_{i\ell}=0`$. The conditional entropy of the letters other than position is bounded by $`\ln2+\sum_\ell(\ln j_{i\ell}-d_{i\ell})`$ on the active part. Replacing active mass at a site by $`\nu_i`$ in this nonnegative upper bound, and paying $o(1)$ for the activity indicator and all inactive sign and color letters, gives

~~~math
 \begin{aligned}
  \mathsf H(I)&\le m\mathbb E\mathsf H(\nu)+o(S),
  \\ \mathsf H(W_1)&\le m\mathbb E\mathsf H(\nu)
       +\mathbb E\left[m\sum_{i\in U}\nu_i\ln(2j_{i1})
                             -s\sum_{i\in U}j_{i1}\right]+o(S),
  \\ \mathsf H(W_k)&\le m\mathbb E\mathsf H(\nu)+m\ln2
       +\mathbb E\sum_{\ell=1}^k
         \left[m\sum_i\nu_i(\ln j_{i\ell}-d_{i\ell})
                              -s\sum_i(j_{i\ell}-1)\right]+o(S).
 \end{aligned}                                                       \tag{4}
~~~

In the last line we dropped the extra charge $`s|U|`$. The errors tend to zero after division by $S$ at each fixed $k$.

## Extending the range of moments

It suffices to prove (1) for $1/3\le\theta\le1/2$. Take the list law proportional to $`N_I Q_I^\theta`$. Its entropy meets the requirement above, since $`N_I^2\le E_I\le N_I^3`$, each weight is at most $2^m$, and

~~~math
         \ln\sum_I N_I=m\ln(2n)-S+o(S)
~~~

by the [return exponent](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers). The log numerator satisfies

~~~math
 \begin{aligned}
  \mathsf H(I)+\theta J-(3\theta-1)L
   &\le \mathsf H(I)+(1-2\theta)J+(3\theta-1)h
   \\ &\le \left(2\theta-\frac{3\theta-1}{k}\right)\mathsf H(I)
            +(1-2\theta)\mathsf H(W_1)
                  +\frac{3\theta-1}{k}\mathsf H(W_k).
 \end{aligned}                                                       \tag{5}
~~~

The first step uses $A\le L$, the second (3) and $A\ge0$. All three coefficients on the last line are nonnegative.

Substitute (4). At each active site the terms involving the choice of $j$ use the same expression $`m\nu_i\ln j-sj`$ for the first copy and each additional copy, after removing terms independent of $j$. We may maximize this expression once over $j$ for all the copies. Since $(1-2\theta)+(3\theta-1)=\theta$, the resulting bound is

~~~math
  m\mathbb E\mathsf H(\nu)
    +\mathbb E\sum_{i\in U}
      \left[m\nu_i\ln(2(j_i/4)^\theta)-s(1+\theta(j_i-3))\right]
    +\frac{(3\theta-1)m\ln2}{k}+o(S)
~~~

for maximizing choices $`j_i`$. This is [the position optimization (5)](the-cube-root-of-the-number-of-four-signing-relations.md#the-upper-bound) with one extra error proportional to $m/k$. Indeed assigning vanishing weight to inactive sites costs $o(S)$ since their mass tends to zero. If $`x_j`$ is the fraction of sites assigned $j$, the normalized upper bound after subtracting the denominator, apart from these errors, is

~~~math
       1+t\ln D-\sum_j x_j(1+\theta(j-3)),
                  \qquad D=\sum_j x_j(j/4)^\theta .
~~~

The maximizing $D$ stays away from zero. Increasing $`x_4`$ strictly improves the bound if $`\sum_jx_j\lt1`$, since $t/D\ge2>1+\theta$. Letting $k$ tend to infinity after the sequence limit proves the upper bound.

### Signing counts after combining the intervals

Use [the allocation of positions](the-cube-root-of-the-number-of-four-signing-relations.md#allocating-the-positions) at a maximizer. The same proof works here since $j^\theta$ is strictly concave and $2(1-2^{-\theta})>\theta$ through $\theta=1/2$, by concavity of the difference and its endpoint values. Thus at most two consecutive indices $j$ occur, all at least two. With $`y_j=x_j(j/4)^\theta/D`$ and $`t_j=t y_j/x_j`$ we have $`t_j>1/\ln(j/(j-1))`$ by comparison with the predecessor.

Take the [independent interval laws and uniform interleaving](the-cube-root-of-the-number-of-four-signing-relations.md#combining-the-intervals) with interval sizes $`n_j=x_jn+O(1)`$, even slot counts $`m_j=y_jm+O(1)`$ and $`S_j=n_jH`$ at the fitted unit of log measure $H\sim s$. These laws give the position entropy and lower bound on $`\mathbb E\ln E_I`$ in (8) there. We need the reverse bound

~~~math
                    \mathbb E\ln N_I\le m\ln2-S+o(S)                 \tag{6}
~~~

because $1-3\theta$ is now nonpositive.

At an interval boundary $u$ the sum of the signed powers to its left divided by $\alpha^u$ is an algebraic integer for every returning signing, since the lift $\alpha$ is a unit. In embeddings with $`|\alpha|\ge1`$ its modulus is at most $m$ using the left sum. In the other embeddings use the negative right sum, which agrees by the exact lift of the return. By boxing in conjugate coordinates and using the integer norm, at most $\exp(O(\deg(\alpha)\ln(6n)))=\exp(o(S))$ values are possible. These boundary values determine every interval total since both outside boundary sums are zero.

At fixed positions in interval $j$ let $`p_j`$ be the largest probability of any total under independent fair signs. Under the interval position law,

~~~math
                       \mathbb E\ln p_j\le -S_j+o(S).
~~~

Indeed for independent uniform positions on the interval the [deterministic-set sampling estimate (6)](ordinary-support-on-a-predicted-set-and-entropy-on-the-returned-positions.md#lower-bounds-inside-any-deterministic-set) gives exponentially small upper tails beyond $`-S_j+\epsilon S`$ for every fixed $\epsilon>0$, by $`1/t_j\lt\ln2`$. The law used here has divergence $o(S)$ from independent uniform positions by its position entropy. Thus the tail probability tends to zero under this law by the two-event divergence bound. The estimate follows since $`\ln p_j\le0`$.

For a given vector of boundary values at most $`\prod_j 2^{m_j}p_j`$ signings realize the prescribed totals, even ignoring balance. The bound on the number of vectors proves (6). The variational lower bound for the log numerator in (5), evaluated on the interleaved law, now gives the same value $`t\ln D-\theta\sum_j x_j(j-3)`$ after dividing by the denominator and taking normalized logs as in the preceding moment proof. This finishes (1).

## A predictor from the other signings

Fix $t=3$ and put

~~~math
            b=\tfrac12\ln3-\tfrac13,\qquad
            \epsilon=4\cdot10^{-8}.
~~~

For $\theta=1/2$ the maximizing index is three. Indeed the tangent estimate for the square root at three has an exact gap

~~~math
        \frac{j-3}{6}-
            \left(\sqrt{j/3}-1\right)
                   =\frac{(\sqrt j-\sqrt3)^2}{6}
                   \ge\frac1{100}\mathbf1_{j\ne3}                    \tag{7}
~~~

for $j=1,2,3,4$. Applying $\ln v\le v-1$ to the ratio of the weighted average of square roots to $\sqrt3$ proves the claim in (1).

Suppose the lower bound in (2) fails. Pass to a subsequence on which $`-\ln P_m/m\le\frac12\ln(4/3)+\epsilon`$. Take the list law now proportional to $`E_I/N_I^2`$, still permutation invariant and of entropy at least $m\ln n-O(S)$ by the same elementary estimates. Then

~~~math
    \frac{\mathsf H(I)+J-2L}m\ge \ln n+b-\epsilon-o(1),\qquad
    0\le\frac{3L-J}m\le 2\epsilon+o(1).                              \tag{8}
~~~

The second inequality follows by evaluating the variational lower bound for the half moment on the same list law, whose objective exceeds the full moment objective by $(3L-J)/2$ before normalization. Also $J\le3A$ by symmetry since any three signings determine the fourth. Thus

~~~math
       A/m\ge b-\epsilon-o(1),\qquad
       \mathsf H(I)+h/2\ge m(\ln n+b-\epsilon-o(1)).
~~~

For the first use $J-2L\le J/3$ and $\mathsf H(I)\le m\ln n$. For the second use $h/2=(J-A)/2\ge J-2L$ since $A\le L$ and $J\le3L$.

Use $k=10^6$ copies. By (3), the quantity $\mathsf H(I)+h/2$ is at most $`(1-1/(2k))\mathsf H(I)+\mathsf H(W_k)/(2k)`$. For each $\ell$ let

~~~math
          \pi_{\ell,i}=\frac{\sqrt{j_{i\ell}}}{\sum_h\sqrt{j_{h\ell}}}.
~~~

In (4) the position entropy plus $`\frac12\sum_i\nu_i\ln j_{i\ell}`$ is the log of the denominator here minus $`D(\nu\Vert\pi_\ell)`$. Applying (7) and averaging over uniform $\ell$ and the prefix $P$ gives

~~~math
  \mathbb E_{P,\ell}\left[
       D(\nu\Vert\pi_\ell)
      +\frac{\#\{i:j_{i\ell}\ne3\}}{100n}
      +\tfrac12\sum_i\nu_i d_{i\ell}
                    \right]
      \le \epsilon+\frac{\ln2}{2k}+o(1)
      \lt 4\cdot10^{-7}                                               \tag{9}
~~~

eventually. Here $S/m\to1/3$ and the term $-(j-1)/6$ in the site average is exactly the rank penalty in (4) at this scale.

### Orienting the prediction

Consider a slot outside the prefix. Given $P$ and its position $i$ choose an orientation $`\tau_\ell\in\{-1,1\}`$ for each copy. If $`j_{i\ell}=3`$, the possible next simplex vertices, given the earlier colors and the common sign and restricted to activity, lie in translates of one fixed plane. Whenever three vertices occur they form a triangle face. No two such faces are parallel, so **the same face** occurs on every fiber of size three at this site and prefix. On that face the second sign of the quadruple multiplied by the common sign has a majority value among its three vertices, since it takes each sign on two of the four vertices. Use that majority as $`\tau_\ell`$. If there is no such face or $`j_{i\ell}\ne3`$, use an arbitrary orientation.

We predict the first sign $\sigma$ by majority of $`\tau_\ell`$ times the second signs of the $k$ copies, resolving ties arbitrarily. Here are details of the error bound. Write $`Y_\ell`$ for the oriented second sign times $\sigma$. On the active conditional law at fixed prefix and site, let $`M_\ell`$ be its conditional mean given $\sigma$ and the preceding colors. By (9) and $`\pi_{\ell,i}\le2/n`$, the probability of a wrong rank for a random copy at the sampled position is at most

~~~math
          200(4\cdot10^{-7})+\sqrt{(4\cdot10^{-7})/2}
                  \lt 0.00054 ,
~~~

by Pinsker and Cauchy–Schwarz. The total probability of inactivity is $o(1)$. At the correct rank, fibers with fewer than three choices have entropy deficit at least $\ln(3/2)$, so they cost at most $8\cdot10^{-7}/\ln(3/2)$ in probability by (9). On fibers of size three the entropy deficit is the divergence from the uniform triangle law. This law gives mean $1/3$ for $`Y_\ell`$. By Pinsker the mean absolute deviation of $`M_\ell`$ from $1/3$ on these fibers, weighted by their probability, is at most $\sqrt{2(8\cdot10^{-7})}$. In these calculations the weights of active letters are at most $`\nu_i`$, as in (4). Conditioning throughout on activity changes the probability bounds by a factor $1+o(1)$. On the remaining fibers use the bound two for the deviation.

The differences $`Y_\ell-M_\ell`$ are martingale differences for the successive colors under this conditioning. The mean absolute value of their average is at most $1/\sqrt k$ by orthogonality. Thus the error probability outside the prefix is at most

~~~math
    3\left(\frac1{\sqrt k}
           +2\left(0.00054+\frac{8\cdot10^{-7}}{\ln(3/2)}\right)
           +\sqrt{16\cdot10^{-7}}\right)+o(1)
                           \lt 0.012
~~~

since a wrong prediction requires the average of the $`Y_\ell`$ to be nonpositive. Exchangeability of the remaining slots justifies using the same estimate on each of them.

### The information needed for prediction

Write $`\mathcal B=(b_1,\ldots,b_k)`$ for the second signings. Given $I$, revealing the whole prefix adds only $o(S)$ nats because $k$ is fixed. Predict the prefix signs exactly from it. By subadditivity and concavity of binary entropy $`h_2`$, the error bound gives

~~~math
               \mathsf H(a\mid I,\mathcal B)
                    \le m h_2(0.012)+o(S).
~~~

On the other hand conditional independence given $(I,a)$ and the chain rule give

~~~math
       \mathsf I(a;\mathcal B\mid I)
            \le k\,\mathsf I(a;b_1\mid I)
            \le k(3L-J).
~~~

The last inequality uses $`J=\mathsf H(a,b_1,c_1\mid I)`$, with all three marginal entropies at most $L$. Consequently (8) implies

~~~math
             b-\epsilon\le A/m+o(1)
                \le h_2(0.012)+2k\epsilon+o(1).
~~~

This is impossible since the left constant exceeds $0.21$ while the right constant is below $0.15$. This proves (2).
