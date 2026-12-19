# Entropy at shorter widths and disjoint returns at prescribed densities

An endpoint at width $N$ and one partition estimate at width $2N$ force sharpness in a range of [local binary collision tests](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md). This includes the first-crossing setting in the branch where the critical pressure is small. One can realize several prescribed densities by returns on **disjoint** sites. The proof gives a scale below which the tests may still distinguish a primitive return from a union of many returns. The final section shows that even requiring a large gap in every vanishing signed subsum allows this sharpness for a range of gap lengths.

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$, $0\lt a\lt 1/2$, $M=aN$ and $g_i=x^i$. Write $Z_w(z)$ for the sum of $z^{|v|}$ over words in $`\{0,1,-1\}^w`$ with $\sum_i v_i g_i=0$, using $|v|$ for the number of occupied positions. Include the empty return. Use natural logs and put

~~~math
  \theta=\frac{2a}{1+a},\qquad b=\ln(1+a).
~~~

In $[0,w)$ independently keep each site with probability $\theta$. Given the resulting mask $I$, let $H(I)$ be the Shannon entropy of the sum of independent fair bits times the retained powers. Define

~~~math
  h_w=\mathbb E_I H(I),\qquad
  R=1+2(h_N-bN)_{+} +\ln Z_{2N}(a/2).
~~~

## What the scale R controls

For all $1\le w\le N$,

~~~math
                  bw-\ln Z_w(a/2)\le h_w\le bw+R-1.                 \tag{1}
~~~

Suppose $a\to0$, $M\to\infty$ and $R=o(M)$. The latter condition follows from

~~~math
  \ln Z_{2N}(a/2)=o(M),\qquad
  \Pr_\xi\left\{\frac1N\sum_{i\lt N}\cos(2\pi\xi g_i/p)
                                 \ge1-o(1)\right\}\ge e^{-M-o(M)}    \tag{2}
~~~

for uniform $\xi$ in $\mathbb F_p$. We give a finite bound below.

* For every $w\le N$ with $R=o(aw)$ there is a weight $k_w\sim aw$ for which the returns entirely in $[0,w)$ have total weight at activity $a/2$ at least $e^{-o(aw)}$.
* Partition the sites of $[0,N)$ into **any** $m$ masks $J_j$ with $mR=o(M)$. Fix a positive integer $r$ and numbers $u_1,\ldots,u_r\ge0$ with $\sum_c u_c=1$. There is a family of ordered $r$-tuples of signed returns on disjoint supports, with a single array of site counts $k_{cj}$, such that

~~~math
   \boxed{\displaystyle
      \sum_{c,j} \big|k_{cj}-u_c a|J_j|\big|=o(M),\qquad
      \sum_{(v_1,\ldots,v_r)}(a/2)^{\sum_c |v_c|}\ge e^{-o(M)} .}       \tag{3}
~~~

Here $k_{cj}$ is the weight of $v_c$ in $J_j$. The site sets available to each color are fixed in advance. The sums $v_1+\cdots+v_r$ are therefore all distinct. Each has a decomposition into primitive returns, meaning nonempty returns with no nonempty proper vanishing signed subsum, of maximum weight $o(M/m)$.

If the masks are consecutive intervals, we may prescribe **different** proportions $u_{cj}$ in each interval, with $\sum_c u_{cj}=1$ for each $j$.

For a common target $u\in[0,1]$ take the first color in (3) with $r=2$ and proportions $u,1-u$. The possible second words have total critical weight at most $Z_N(a/2)=e^{o(M)}$, so the first words alone have critical weight $e^{-o(M)}$ or larger. By the [local weights theorem](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#the-test), sampling $\lfloor(1+u)a|J_j|\rfloor$ positions uniformly in each mask gives a mean fair collision probability

~~~math
  \exp\left(-M\left[u+(1+u)\ln\frac{2}{1+u}\right]+o(M)\right).
~~~

The analogous sum of local exponents holds with varying targets on consecutive intervals. In particular an order-$`M`$ improvement in the upper exponent for these collisions or for the disjoint pair count requires leaving this range of resolutions.

## Entropy increments and the doubled width

Write $q(I)$ for the probability that two independent fair binary sums on $I$ agree. Shannon entropy dominates collision entropy, so $h_w\ge-\ln\mathbb E q(I)$. At one site the difference of the two sampled bits is zero with probability $1-\theta/2$ and either prescribed nonzero sign with probability $\theta/4$. Thus

~~~math
            \mathbb E q(I)=(1+a)^{-w} Z_w(a/2),
~~~

giving the first inequality in (1).

For fixed sets the entropy $H(I)$ is submodular. Adding a new independent summand increases the entropy by its mutual information with the enlarged sum. Adding more independent terms first can only reduce that information by data processing. Averaging the same set inequality over a common independent mask preserves submodularity. Translation preserves the entropy because it multiplies every output by an invertible scalar. Applying submodularity to adjacent translates of the same interval shows that $h_{j+1}-h_j$ decreases with $j$. Consequently

~~~math
 h_w\le h_N-\frac{N-w}{N}(h_{2N}-h_N)
     \le bw+(2-w/N)(h_N-bN)_{+} +(1-w/N)\ln Z_{2N}(a/2).
~~~

This proves (1). The doubled width supplies the lower bound for the **later** entropy increments. No limiting entropy rate in a finite group is needed.

## An entropy upper bound from a set of characters

Let $E$ be any nonempty set of frequencies of relative size $q_E$. Suppose

~~~math
 \frac1N\sum_{i\lt N}\mathbb E_{\xi\in E}
                       (1-\cos(2\pi\xi g_i/p))\le\epsilon,\qquad
                      0\le\epsilon\le1 .
~~~

Write $h_2(s)=-s\ln s-(1-s)\ln(1-s)$ with the usual zero conventions. Then

~~~math
                  h_N\le-\ln q_E+\theta N h_2(\epsilon/2).           \tag{4}
~~~

Here is a matrix proof using the [Walsh representation of the binary output](ordinary-binary-entropy-from-mean-character-alignment-on-signs.md#the-walsh-basis-and-the-entropy-of-the-actual-output). Fix a mask $I$. On its fair bit cube with probability inner product, let $S$ be the sum and let $f_\xi=\exp(2\pi i\xi S/p)$, a unit vector. Put

~~~math
           A=\mathbb E_\xi f_\xi f_\xi^*,\qquad
           B=\mathbb E_{\xi\in E}f_\xi f_\xi^* .
~~~

In the orthonormal basis of normalized nonempty fiber indicators of $S$, the matrix $A$ is diagonal with entries $p_y=\Pr(S=y)$ by orthogonality. In the same basis $B$ has diagonal $p_y$ as well. Both act on the span of those indicators. On this span $A$ is invertible and $A\succeq q_E B$.

Let $B$ have positive eigenvalues $t_l$ with orthonormal eigenvectors $e_l$. Since $`A\succeq q_E t_l e_l e_l^*`$, conjugating by $A^{-1/2}$ gives $\langle e_l,A^{-1}e_l\rangle\le1/(q_E t_l)$. Scalar Jensen in the eigenbasis of $A$ yields

~~~math
  H(I)=\mathop{\mathrm{tr}}(B\ln A^{-1})
     \le\sum_l t_l\ln\langle e_l,A^{-1}e_l\rangle
     \le-\ln q_E-\sum_l t_l\ln t_l .
~~~

The eigenvalue entropy of $B$ is at most its diagonal entropy in the Walsh basis of the whole cube. Indeed, include the zero eigenvalues and apply concavity to the doubly stochastic matrix of squared basis overlaps. A Walsh label sampled from this diagonal has probability

~~~math
     d_i=\tfrac12\mathbb E_{\xi\in E}(1-\cos(2\pi\xi g_i/p))
~~~

of containing $i$. This follows by taking the squared Walsh coefficients of the product $f_\xi$ and then averaging. Subadditivity bounds the diagonal entropy by $\sum_{i\in I}h_2(d_i)$. Average over masks and use concavity and monotonicity up to $1/2$ to get (4). This proves the assertion following (2).

## From the random mask to a fixed-size sample

On $[0,w)$ take the first $s=\lfloor2aw\rfloor$ sites of a uniform permutation, giving $I_s$. Couple the Bernoulli mask to it by taking the first $K$ sites in the same permutation, where $K$ is independent binomial with parameters $w,\theta$. Adding one binary site increases entropy by at most $\ln2$, so (1) gives

~~~math
  -\ln\mathbb E q(I_s)
     \le\mathbb E H(I_s)
     \le bw+R+(\ln2)(2a^2w+1+\sqrt{2aw}).                            \tag{5}
~~~

If $R=o(aw)$ then $aw\to\infty$ and $\ln Z_w(a/2)\le\ln Z_{2N}(a/2)=o(aw)$. Thus (5) gives the lower bound for the [one-block endpoint test](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#detecting-the-shorter-width-by-an-ordinary-collision-count). Its converse gives the claimed coefficient at $k_w\sim aw$.

## Choosing the colors before the words

Choose an integer $B$ with $m=o(B)$ and $BR=o(M)$. Let $w=\lfloor N/B\rfloor$. Tile the first $Bw$ sites by $B$ consecutive intervals of length $w$, leaving fewer than $B$ sites unused. We have $R=o(aw)$ and $aw=o(M/m)$. On each tile independently place a translate of a return at the weight $k_w$ just proved. The product family has total weight $e^{-o(M)}$ or larger and all words have total weight $Bk_w\sim M$.

For each tile $T$ assign a color independently with probabilities $u_c$. For $D_c$ the union of tiles of color $c$, the variance of $|D_c\cap J_j|$ is at most $w|J_j|$, since each tile contributes at most $w$ sites. By Cauchy–Schwarz the expected sum of absolute discrepancies from $u_c |J_j|$ over all $c,j$ is at most $r\sqrt{mwN}+B=o(N)$, including the omitted sites. Fix a coloring with this property. For interval masks and varying targets, use the given probabilities on each tile contained in an interval and assign the boundary tiles arbitrarily. The additional error is at most $2mw=o(N)$.

To see that these site counts transfer to the actual occupied counts, use the return law at activity $a/2$ on the full width. The probability of simultaneously occupying any $s$ prescribed sites is at most $a^s$. Indeed for each choice of signs the remaining target partition is at most its zero partition by the nonnegative Fourier factors $1+a\cos y$. Restoring sites only increases the zero partition. Hence for the occupied count $K_A$ in any set $A$ and $t>0$,

~~~math
                \mathbb E e^{tK_A}\le\exp(a|A|(e^t-1)).
~~~

An excess $K_A-a|A|>\delta M$ costs $e^{-c_\delta M}$ for fixed $\delta>0$, by taking $t$ small enough. Use all $2^{rm}=e^{o(M)}$ unions of the sets $D_c\cap J_j$. The product family has probability at least $e^{-o(M)}$, and its total count differs from $aBw$ by $o(M)$. Therefore outside a negligible fraction of the family, the sum of absolute discrepancies from $a|D_c\cap J_j|$ is $o(M)$, first taking the union of the sets with positive discrepancy and then letting $\delta$ decrease slowly.

Separate the words by the fixed colors. Each color returns separately, and summation recovers the original word. There are at most $\binom{Bk_w+rm}{rm}=e^{o(M)}$ arrays of counts, so selecting one proves (3). Each tile can be decomposed separately, giving the claimed upper bound on the sizes of the primitive parts in this decomposition.

## Quantitative bounds at the first crossing

Consider $0\lt \gamma\lt \beta\lt 1$ and $z_+=(1+\beta)a/2$. Let $1\le W\lt N$ satisfy

~~~math
      \ln Z_W(z_+)\le\gamma aW,\qquad
      \ln Z_N(z_+)\ge(\beta-\gamma)M.
~~~

These include the [last low width and first crossing](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#the-two-widths). Define

~~~math
 \begin{aligned}
   G&=\theta\ln(1+\beta)
        +(1-\theta)\ln\frac{1-(1+\beta)a}{1-a},
   \\ \epsilon&=\frac{\gamma M+\ln Z_{2N}(a/2)+aM+\ln2}{\beta M}.
 \end{aligned}
~~~

Then

~~~math
                     (G-\gamma a)W\le R-1,                            \tag{6}
~~~

and when $\epsilon\le1$,

~~~math
   R-1\le 2\left(\gamma M+\ln2+(a-b)N+\theta N h_2(\epsilon/2)\right)
                                         +\ln Z_{2N}(a/2).            \tag{7}
~~~

Here $G/a=2\ln(1+\beta)-\beta+O(a\beta)$.

To prove (6), let $Z_I$ be the return partition on a Bernoulli mask in $[0,W)$. For $\kappa>0$ the exact identity

~~~math
 \mathbb E\left[\kappa^{|I|} Z_I(1/2)\right]
   =(1-\theta+\theta\kappa)^W
         Z_W\left(\frac{\theta\kappa}{2(1-\theta+\theta\kappa)}\right)
~~~

follows by summing over masks containing each support. Since $q(I)=2^{-|I|}Z_I(1/2)$, Jensen's inequality gives

~~~math
 h_W\ge W\big[\theta\ln(2\kappa)-\ln(1-\theta+\theta\kappa)\big]
    -\ln Z_W\left(\frac{\theta\kappa}{2(1-\theta+\theta\kappa)}\right).
~~~

Taking $\kappa=(1+\beta)(1-a)/(2(1-(1+\beta)a))$ makes the expression in brackets $b+G$ and the activity $z_+$. Apply (1).

For (7), set $C=N^{-1}\sum_{i\lt N}\cos(2\pi\xi g_i/p)$. Orthogonality and $1+y\le e^y$ give

~~~math
 \mathbb E e^{(1+\beta)MC}\ge Z_N(z_+)\ge e^{(\beta-\gamma)M}.
~~~

On the other hand $e^y\le (1+y)e^{y^2}$ for $|y|\le1/2$ gives $\mathbb E e^{MC}\le e^{aM}Z_N(a/2)$. Thus the contribution to the first expectation from $C\lt 1-\epsilon$ is at most

~~~math
            e^{\beta M(1-\epsilon)+aM} Z_{2N}(a/2)
                                =\tfrac12 e^{(\beta-\gamma)M}.
~~~

The set $C\ge1-\epsilon$ has probability at least $\tfrac12 e^{-(1+\gamma)M}$. Now (4) gives (7).

In particular, take $\beta=\delta^2/32$ and $\gamma=\delta\beta/100$ as in the first-crossing construction. If $\ln Z_{2N}(a/2)=o(M)$ for each fixed $\delta$ with $a\to0$ and $M\to\infty$, then along a sufficiently slow diagonal $\delta\to0$ we get $R=O(\delta\ln(1/\delta) M)$. Thus (3) applies whenever $m\delta\ln(1/\delta)\to0$ on this diagonal. The doubled-width hypothesis holds in the [small-pressure branch of the reduction](primitive-returns-or-complementary-fourier-averages.md#why-the-growing-stride-test-is-available-in-a-reduction). Use exact reductions with enough positions to include $2N$, available by the [slowly growing width choice](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#how-this-applies-without-a-degree-comparison). For the underlying unit $\alpha$, its log measure $H$ satisfies $H\sim a$, the cosine pressure satisfies $P_\alpha(H)=o(H)$ and $P_\alpha$ is 1-Lipschitz. Hence $\ln Z_{2N}(a/2)\le 2N P_\alpha(a)=o(M)$.

## Prescribed erasures and the exclusion of local subsums

The disjoint construction (3) survives both of the following conditions together.

* Forbid any $o(N)$ prescribed sites.
* Within each tile, take disjoint subblocks $J$ and forbid every nonempty vanishing subsum of the chosen signing inside any one subblock, provided

~~~math
                        \sum_J\ln Z_J(a)=o(M)                         \tag{8}
~~~

over the whole tiling. These subblocks are separate from the masks on which the color counts are prescribed.

Here is the modification. Write $P(z)=Z_w(z)^B$ for the partition of words returning separately on each tile, with no condition on weight. For fixed $0\lt s\lt 1$ put $z_s=(1+s)a/2$. The available coefficient at $k_w$ gives

~~~math
                  \ln P(z_s)\ge(\ln(1+s)-o(1))M.
~~~

Deleting a site costs at most $\ln(1+2z_s)$ by the nonnegative Fourier factors, so the first condition costs $o(M)$ in log weight. From each remaining word remove vanishing subsums within subblocks until none remains, using any fixed rule. Each subblock lies in one tile, so the remainder still returns separately on each tile. The remainder and the removed words, one return per subblock, determine the input. Dropping disjointness in the count therefore costs at most (8) in log weight. Write $Q(z)$ for the partition after imposing both conditions. Then

~~~math
          \ln Q(z_s)\ge(\ln(1+s)-o(1))M,\qquad Q(a/2)\le Z_N(a/2).
~~~

For any fixed $\eta>0$ the part of $Q(z_s)$ below weight $(1-\eta)M$ has log weight at most $((1-\eta)\ln(1+s)+o(1))M$. At activity $a/2$ the part above $(1+\eta)M$ has weight at most $e^{-c_\eta M}$ by the occupancy bound for the full return law. At activity $z_s$ this last part is still exponentially small for sufficiently small fixed $s$ in terms of $\eta$. Indeed Cauchy–Schwarz bounds it by

~~~math
       e^{-c_\eta M/2}\left(Z_N(a/2)
                    \exp(M((1+s)^2-1))\right)^{1/2}
~~~

using the occupancy moment bound on the full width. Undo the tilt on the middle window to obtain weight at least $\exp(-(\eta\ln(1+s)+o(1))M)$ at $a/2$. Taking $\eta\to0$ sufficiently slowly, we have total critical weight at least $e^{-o(M)}$ on words of weight $M+o(M)$.

As in the coloring proof, apply the occupancy bound to all unions of tiles. There are $2^B=e^{o(M)}$ choices. The sum of positive excesses above $aw$ per tile is therefore $o(M)$ after discarding a negligible fraction. Delete the entire contents of any tile with more than $2aw$ occupied sites. The total deletion is at most twice that excess. The removed word is itself a return, so the possible removed words cost a factor at most $Z_N(a/2)=e^{o(M)}$ in total critical weight. All retained tiles satisfy both conditions. Now repeat the coloring and profile selection proof, with the bound $2aw=o(M/m)$ on the size of each tile return.

One can also keep just one word per support after fixing the array of counts in (3). Indeed if $r_E$ counts all returning signings on support $E$, then

~~~math
             \sum_E(a/2)^{|E|}r_E^2\le Z_N(a/2)^2.
~~~

Two signings give disjoint returns by taking their half-sum and half-difference, reversibly. The claim follows by Cauchy–Schwarz since all the sums of the colored words are distinct.

## An exponential lower cutoff for every primitive part

In the exact reductions of the small-pressure branch let the underlying unit have degree $d$ and log measure $H\sim a$. Put $L=\ln(1/a)$. Given **any** quantity $U$ with

~~~math
                        U=o((aL)^{-1/3}),\qquad U\to\infty,
~~~

we can arrange (3) so that every nonempty vanishing signed subsum of the combined word contains a gap of length at least $D=\lceil dU/a\rceil$ and has weight greater than $\exp(U/2)$. This can use narrower subblocks than the first-crossing width $W$.

Indeed the [short-interval dissociation estimate](primitive-returns-beyond-an-exponential-weight-cutoff.md#locating-the-first-crossing) gives, for every sufficiently large fixed $K$, a constant $c_K>0$ such that on every interval of length $j$ up to

~~~math
           w_0=\lfloor c_K d\,a^{-4/3} L^{-1/3}\rfloor
~~~

there is a dissociated set of size at least $Kaj$. The same estimate gives $\ln Z_j(a)\le4aj/K$. Choose $K\to\infty$ sufficiently slowly that these estimates hold and $D=o(w_0)$. The exact reductions may be taken long enough to include this interval. The tile width $w$ must exceed $w_0$ eventually, since $\ln Z_w(a)\ge(\ln2-o(1))aw$ by the coefficient at $k_w$.

In each tile split the sites into $\lceil w/w_0\rceil$ intervals as equal as possible, and delete the last $D$ sites in each. This costs at most $2ND/w_0=o(N)$ positions. The remaining subblocks satisfy (8). Thus every primitive part crosses a gap of length at least $D$. Its signed polynomial lifts to a return on the unit by exact reduction, and primitivity persists since every native equality reduces. The [integer norm across the gap](primitive-returns-beyond-an-exponential-weight-cutoff.md#keeping-almost-all-sites-and-requiring-a-large-gap) gives $d\ln t\ge DH$ for its weight $t$, hence $t>\exp(U/2)$ eventually. Any nonempty vanishing subsum contains such a primitive part, and the gap it crosses is empty in the whole word.

Consequently an exponential lower cutoff of this size and disjointness at prescribed coarse densities are compatible with a decomposition into parts of maximum size $o(M/m)$. A strict loss at finer resolutions, or at a larger prescribed gap, is still open.
