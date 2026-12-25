# Packing the last power with one fair sign at each earlier site

Let $`x\ne0`$ in a prime field, and let $`Y_n`$ count the distinct binary subset sums of $`1,x,\ldots,x^{n-1}`$. Assign independent uniform signs $`\sigma_0,\ldots,\sigma_{n-1}`$. Let $`R_n`$ be the largest number of pairwise disjoint subsets $`J\subseteq\{0,\ldots,n-2\}`$ for which

~~~math
              \sum_{j\in J}\sigma_jx^j=-\sigma_{n-1}x^{n-1}.
~~~

The signs are assigned once before any subsets are chosen. Write $`H_2(X)`$ for the **Shannon entropy in bits** of the sum $`X`$ with independent fair binary digits. For every integer $`k\ge1`$ put $`C_1=1`$ and $`C_k=4(k-1)`$ for $`k\ge2`$. At every width and every prime,

~~~math
        \log_2Y_n\ \ge\ H_2(X)
        \ge\ \frac{n}{C_k}\Pr(R_n\lt k).                                    \tag{1}
~~~

In particular, a probability bounded below at one fixed $`k`$ would give the required exponential rate at any family of multipliers where it holds. If the rate vanishes, the random packing at the last power tends to infinity in probability. The bound even allows $`k`$ to grow. With $`g=(\ln Y_n)/n`$ one has $`\Pr(R_n\lt k)\le C_k g/\ln2`$. The first-fit packing bound allows free choice of signs in each representation. Equation (1) also controls failure after a fair assignment of the signs. A [full-cycle counterexample](#a-counterexample-to-uniform-failure-on-the-full-word) below rules out a positive lower bound on this probability at any fixed threshold over all eligible inputs. [First-fit packing for one prescribed power](../2026-12-13/disjoint-one-sided-representations-of-one-in-a-slow-power-list.md)

## Switches at one fixed word in a prescribed fiber

Let $`F\subseteq\{0,1\}^m`$ be nonempty, let $`U`$ be uniform on $`F`$, and put $`E=m-\log_2|F|`$. For each site $`i`$ a switch is a word of $`F`$ differing from $`U`$ at $`i`$ and agreeing at every site after $`i`$. Its petal consists of its other changed sites, all before $`i`$. Color the sites independently and uniformly in $`b\ge k`$ colors. A color succeeds at $`i`$ if a switch exists with all of its petal in that color. Different colors give disjoint petals. For a fiber of an additive sum of nonzero weights, every petal is nonempty.

Fix a color. Condition first on the coloring, let $`J`$ be its sites, and expose $`U`$ outside $`J`$. Then reveal $`U_J`$ in decreasing site order. The sum of the expected conditional entropies of these bits is $`H_2(U_J\mid U_{J^c})\ge|J|-E`$ because $`H_2(U)=m-E`$. Whenever there is no alternative value for the current bit its conditional entropy is zero. Every conditional entropy is at most one. The expected number of such determined bits is therefore at most $`E`$. At $`i\in J`$ this determination is exactly failure of the color at $`i`$. The existence of a petal in the color uses only the colors of sites other than $`i`$, so it is independent of the color of $`i`$. Averaging the count over the coloring gives

~~~math
     \sum_i\Pr(\text{the fixed color fails at }i)\le bE .
~~~

Summing over the colors bounds the expected total number of failures by $`b^2E`$. A site with fewer than $`k`$ successful colors contributes at least $`b-k+1`$ failures. Take $`b=1`$ for $`k=1`$ and $`b=2k-2`$ otherwise. The expected number of such sites is at most $`C_k E`$. In particular one anchor and one coloring achieve this simultaneously for all but $`C_k E`$ of the sites. For an additive endpoint fiber, on each successful color the switched bits sum to zero with the signs $`\sigma_j=1-2U_j`$. One may retain just a minimal vanishing subsum containing $`i`$ by decomposing the switch into disjoint minimal subsums. Flipping this part still gives a word of the same endpoint fiber.

To get (1) take $`F`$ to be the actual fiber of a fair random endpoint and remove the conditioning on the endpoint. The averaged deficit equals $`H_2(X)`$. The probability that the maximal one-sided packing has size below $`k`$ at site $`i`$ is no greater than the color failure probability just bounded in aggregate. Its distribution there uses only the first $`i+1`$ signs. Translating those powers to the last $`i+1`$ sites rescales all weights by one nonzero field element, and adding the other earlier sites can only enlarge the packing. Thus each failure probability is at least $`\Pr(R_n\lt k)`$, proving (1). The case of general ordered lists gives the sum of the individual failure probabilities in place of $`n\Pr(R_n\lt k)`$.

One can impose additional integer moment constraints on each switch. Refine the endpoint by the readings $`\sum_j j^t U_j`$ for $`0\le t<s`$, interpreting $`j^0=1`$. The proof remains valid for the resulting simultaneous switches. Each extra reading has at most $`1+n^{t+1}`$ values. Let $`R_n^{(s)}`$ require in addition $`\sum_{j\in J}\sigma_j j^t=-\sigma_{n-1}(n-1)^t`$ at every $`t<s`$. Then

~~~math
       \log_2 Y_n\ge \frac{n}{C_k}\Pr(R_n^{(s)}\lt k)
                    -\sum_{t\lt s}\log_2(1+n^{t+1}).
~~~

The full collection of lower moments makes the condition invariant under translating exponents by the binomial theorem. At fixed $`s`$ the cost is $`O_s(\ln n)`$ and at $`s^2\ln n=o(n)`$ it is $`o(n)`$.

## Integral isolation by the literal masks of one fiber

For words $`u,v`$ put $`M(u,v)_j=|u_j-v_j|`$. In any nonempty family $`F`$ with deficit $`E`$, at all but $`4E`$ sites one common anchor $`U`$ has two switches $`V,W`$ with disjoint petals. Even a zero petal gives the following identity. Coordinate by coordinate,

~~~math
                M(U,V)+M(U,W)-M(V,W)=2e_i .                           \tag{2}
~~~

All coefficients are fixed and all three masks come from the prescribed family, without shifts of their positions. The following sharper exceptional count applies if arbitrary integral combinations are allowed. Set $`L=\langle M(u,v):u,v\in F\rangle_{\mathbb Z}`$. Then

~~~math
           |\{i:2e_i\notin L\}|\le 2E.                                \tag{3}
~~~

Write $`A=\mathbb Z^m/L`$ and $`c_i=2e_i\bmod L`$. For a fixed anchor $`a\in F`$ and differences $`y=u-a,z=v-a`$, subtracting the masks on $`y,z,y-z`$ gives $`\sum_i c_i y_i z_i=0`$. This identity also applies on every section fixing any sites, with an anchor from that section.

Start with all sites having $`c_i\ne0`$. In the subgroup they generate choose a nonzero homomorphism to some prime field as an additive group. Such a homomorphism exists for any nonzero finitely generated abelian group. Let $`J`$ be the nonempty set of generator sites on which it is nonzero. On these coordinates the projected differences span a totally isotropic space for the diagonal bilinear form with entries the images of $`c_i`$. The form is nondegenerate, so the dimension is at most $`\lfloor|J|/2\rfloor`$, including in characteristic two. Projection to pivot coordinates bounds the number of binary patterns on $`J`$ by $`2^{|J|/2}`$. Condition on each such pattern. The corresponding $`y_i,z_i`$ vanish on $`J`$, so repeat using the subgroup generated by the remaining nonzero $`c_i`$. The successive sets can be chosen independently of the conditioning values. If $`h`$ sites in total have nonzero $`c_i`$, the number of words is at most $`2^{h/2}2^{m-h}`$. This proves (3). Families obtained by duplicating pairs of coordinates of otherwise unrestricted binary words give equality. [Earlier polynomial ideal of occupied sites after shifts](../2026-12-15/every-odd-modulus-for-the-occupied-positions-of-a-binary-collision.md)

There is a local refinement. In a set of allowed sites $`I`$, define the lattice using only masks of actual word pairs from $`F`$ whose differences are contained in $`I`$ and have weight at most an integer $`s>2E`$. At most $`\lfloor2E\rfloor`$ sites of $`I`$ lack $`2e_i`$ in this lattice, for every choice of $`I`$. Otherwise take $`\lfloor2E\rfloor+1`$ failing sites. Some section on those sites has relative density at least $`2^{-E}`$ by averaging over the other coordinates. Its pairs satisfy both restrictions, but (3) gives at least one isolated site, a contradiction.

## Many prescribed changes with exponentially small failure probability

Let $B=(B_0,\ldots,B_{n-1})$ be a fair binary word and $X=\sum_{i<n} B_i x^i$. Use **nats** in the rest of this note and put

~~~math
      s=\frac{\mathsf H(X)}n,\qquad k=\left\lfloor\frac{1}{256s}\right\rfloor .
~~~

Here $s\le(\ln Y_n)/n$. The results below hold for any prime and nonzero $x$, without any restriction on the order. We state them for $k\ge 1024$. A fiber means all words with a specified sum. The random fiber is sampled by drawing a fair word and observing its sum, so larger fibers are more likely.

**One end of the word.** With the signs in (1),

~~~math
                 \boxed{\Pr(R_n< k/4)\le e^{-k/32}.}                 \tag{4}
~~~

The lower bound on the ordinary count depends logarithmically on the reciprocal of the failure probability. For any integer $a\ge1$, writing $\delta=\Pr(R_n<a)>0$, one has

~~~math
                    \ln Y_n\gg\frac{n}{a+\ln(1/\delta)} .             \tag{5}
~~~

Indeed (4) gives $k\le32\ln(1/\delta)$ if $k\ge\max(1024,4a)$. In the other case $k=O(a)$. Now use the definition of $k$. In particular (5) improves the dependence on $\delta$ in (1).

**Many requests.** Assign fair independent signs $\sigma_j$ at all positions. Except with probability at most $2e^{-k/64}$ there is a set $G$ of positions with

~~~math
                      |[0,n)\setminus G|\le 2n e^{-k/64} .           \tag{6}
~~~

The following holds simultaneously for all lists of $r$ requests $\eta_l x^{i_l}$, with $i_l\in G$ and $`\eta_l\in\{-1,1\}`$, and all sets of $d$ forbidden positions, provided $2r+d\le k/4$. Both the list and the forbidden positions may be chosen after seeing the signs. Repetitions are allowed. There exist pairwise disjoint subsets $J_l$ avoiding every requested and forbidden position with

~~~math
         \boxed{\displaystyle
               \sum_{j\in J_l}\sigma_j x^j=\eta_l x^{i_l},
                  \qquad |J_l|\le 8n/k .}                            \tag{7}
~~~

Each subset can be taken on the longer side of its target, with ties resolved in advance. In particular take $\sigma_j=1-2B_j$ and distinct targets with $\eta_l=-\sigma_{i_l}$. Toggling the bits at $`J_l\cup\{i_l\}`$ preserves the sum. Through the sampled word there are $2^r$ words in its fiber obtained by performing arbitrary subcollections of these changes. They realize all assignments on the targets while preserving all forbidden bits outside the targets.

**A statement conditional on the sum alone.** For any integer $1\le h\le k/1024$, except for a set of sums of probability at most $2e^{-h/2}$ there exists a set $G_y$ depending only on the sum $y$ with

~~~math
                         |[0,n)\setminus G_y|\le 2n e^{-h/2}.
~~~

Every assignment to at most $h$ of these positions occurs in the fiber. Moreover for any such assignment on $I\subseteq G_y$ and any $i\in G_y\setminus I$,

~~~math
   \boxed{\displaystyle
      \left|\Pr(B_i=1\mid X=y,\ B_I=b_I)-\frac12\right|
                   \le \frac52\sqrt{h/k}.}                           \tag{8}
~~~

This is uniform over the choices inside **one** fiber. In particular positions may be queried successively, with each choice depending on the sum and all previous answers. For a fixed list of $r\le h$ distinct positions in $G_y$, every pattern occurs between

~~~math
           |\mathcal F_y|\,2^{-r}(1-5\sqrt{h/k})^r
             \quad\text{and}\quad
           |\mathcal F_y|\,2^{-r}(1+5\sqrt{h/k})^r
~~~

times, where $\mathcal F_y$ denotes the fiber. If $2n e^{-h/2}<1$ then $G_y$ contains every position. For example if $s\ln n\to0$ one may take $h=\lceil4\ln n\rceil$ for large $n$. With probability $1-O(n^{-2})$ the conditional bias in (8) is then $o(1)$ uniformly on **all** choices of the sites and the answers. The proof does not sum error probabilities over the possible histories.

## Finding a common partition

### The overlap from one side

Fix position $i$ and let $J$ be any set of other positions. Let $\mu_J$ be the distribution of a fair binary sum on $J$ and put

~~~math
       \rho_i(J)=\sum_z\min\{\mu_J(z),\mu_J(z+x^i)\}.
~~~

This is one minus the total variation distance to the translate, hence is nondecreasing when positions are added, by convolution. As in the [disjoint matching argument](../../research/lehmer-mahler-measure/when-disjoint-repairs-force-slow-growth-of-binary-sums.md#extracting-independent-copies-of-the-same-jump), match as many words of sum $z$ as possible to distinct words of sum $z+x^i$, for each $z$. This is a partial bijection between two copies of the words on $J$, of domain and image fractions both equal to $\rho_i(J)$. A word in the domain can increase its sum by $x^i$, and a word in the image can decrease its sum by $x^i$.

Take the longer side of $i$, including $i$ as the starting point, of length $m\ge n/2$. Scale by $x^{-i}$ and use the multiplier $x$ or $x^{-1}$ in that direction. Retain each position apart from the starting point with probability $p=1/k$, independently. If $J$ is this random set, we claim

~~~math
                      \mathbb E(1-\rho_i(J))\le 2\sqrt{ks}\le1/8.      \tag{9}
~~~

For a list of length $j$ in the same direction let $\beta_j$ be the mutual information in nats between its first fair bit and the sum, with all later sites retained independently at rate $p$ and their mask revealed. This is nonincreasing in $j$ by addition of independent noise. On the $m$-site list also sample the first position at rate $p$. Apply the entropy chain rule to the retained bits, from the starting end. Each retained bit, given earlier bits, faces exactly the remaining masked list after scaling. Thus the mean entropy of the masked sum at fixed mask equals $p\sum_{j=1}^m\beta_j$. Each such sum is a scaled independent summand of the full reading, so

~~~math
                  pm\beta_m\le p\sum_{j=1}^m\beta_j\le ns.
~~~

For fixed $J$ the two output laws given the first bit have total variation distance $1-\rho_i(J)$. Both are at half this distance from their equal mixture. Pinsker's inequality gives $\mathbb E[(1-\rho_i(J))^2]\le2\beta_m$, where the expectation is of the squared distance. This proves (9).

### Choosing the colors before the signs

Color all positions independently and uniformly with $k$ colors. For each $i$ intersect color $j$ with the chosen side, excluding $i$, to obtain $J_{ij}$. Then

~~~math
              \Pr\left(\sum_j \rho_i(J_{ij})\lt k/2\right)
                        \le e^{-k/4}.                                 \tag{10}
~~~

Here are details of the dependence between colors. For one position, the indicators of its colors are negatively associated. Indeed two increasing functions on disjoint groups of indicators are constants plus nonnegative linear combinations of the respective indicators because exactly one indicator equals one. The two nonconstant parts have product zero. Negative association is preserved under independent products, by conditioning on one factor, applying the covariance inequality in the other and then applying it to the two conditional means. It applies to decreasing functions as well by negation. Repeated application bounds the expectation of a product of nonnegative decreasing functions on disjoint groups by the product of their expectations.

For each color use the decreasing function $\exp(1-\rho_i(J_{ij}))$ of its indicators. Its expectation is at most $1+(\mathrm e-1)/8$ by (9) and the chord of the exponential on $[0,1]$. Markov's inequality bounds the probability in (10) by $\exp(-k/2+k(\mathrm e-1)/8)\le e^{-k/4}$.

Fix a coloring for which (10)'s exceptional sites number at most $n e^{-k/4}$. Drop the colors of size greater than $8n/k$. There are at most $k/8$ of them. For every remaining target outside the exceptional set the sum over undropped colors satisfies

~~~math
                     b_i=\sum_j\rho_i(J_{ij})\ge3k/8.                 \tag{11}
~~~

Dropping a color only excludes it from use for corrections. It does not exclude its positions as targets. For any one preassigned target we may instead choose a coloring for it alone satisfying (11), since the failure probability in (10) is below one.

## Independent changes for a single word

For each target satisfying (11) fix the partial matchings described above. With $B_j=(1-\sigma_j)/2$, flipping a subset of bits adds the signed sum on that subset. For each of the two orientations count the colors on which the sampled word lies in the required domain or image. For fixed target and orientation these are sums of independent indicators, since each color uses a disjoint set of bits. The mean is $b_i$. By Hoeffding's inequality the probability of having fewer than $k/4$ choices is at most $\exp(-2(k/8)^2/k)=e^{-k/32}$.

For the final site, use a coloring chosen for that site and condition on its sign to specify the orientation. All the corrections lie on earlier sites and are disjoint, giving (4). For the common coloring the expected number of positions excluded by (10) or failing in either orientation is at most $n(e^{-k/4}+2e^{-k/32})$. Markov's inequality gives (6) with the stated failure bound.

Now exclude all colors meeting the requested or forbidden positions. This removes at most $r+d$ choices for any request. Assign the requests distinct available colors greedily, since at every step fewer than $2r+d$ colors have been lost. On each assigned color take the positions differing between the word and its match. This proves (7).

## Conditional balance after seeing the total

For this part we may use a separate partition for each $i$, so (11) holds at every position. Define $G_i(B)$ to count the colors allowing the change that compensates for flipping bit $i$. If $B_i=1$ the compensating change is $+x^i$ and if $B_i=0$ it is $-x^i$. In either case, conditional on $B_i$, this is a sum of independent indicators with mean $b_i$. In particular

~~~math
 \Pr\{|G_i-b_i|\ge z\}\le 2\exp(-2z^2/k),\qquad
 M_i(y)=\mathbb E\left[\exp((G_i-b_i)^2/k)\mid X=y\right],
 \qquad \mathbb E M_i(X)\le3 .                                       \tag{12}
~~~

The last bound follows by integrating the tail $2u^{-2}$ for $u\ge1$ of the exponential.

Fix $y$ and a condition $E$ prescribing $r$ bits outside $i$, of conditional probability $a>0$ given $X=y$. Discard from $G_i$ all colors touching the prescribed sites. The remaining count $G_i'$ satisfies

~~~math
               \mathbb E[(2B_i-1)G_i'\mid X=y,E]=0.
~~~

Indeed in each remaining color, flipping bit $i$ and using the matching in the required direction pairs the contributing words by an involution preserving $E$ and the total. Its paired signs at $i$ cancel. Since at most $r$ colors were discarded, Jensen's inequality gives the following finite estimate even for an atypical sum,

~~~math
   \boxed{\displaystyle
      b_i\,|\mathbb E[2B_i-1\mid X=y,E]|
        \le r+\mathbb E[|G_i-b_i|\mid X=y,E]
        \le r+\sqrt{k\ln(M_i(y)/a)}.}                                 \tag{13}
~~~

Set $`G_y=\{i:M_i(y)\le e^h\}`$. The expected fraction outside is at most $3e^{-h}$ by (12), so Markov gives the exceptional probability claimed for (8). In fact any fixed site fails membership with probability at most $3e^{-h}$.

Induct on the number $r\le h$ of prescribed bits in $G_y$. At step $r$ every pattern has conditional probability at least $4^{-r}$ by the preceding steps, starting at one. For any further $i\in G_y$ inequality (13) gives

~~~math
  |\mathbb E[2B_i-1\mid X=y,E]|
   \le \frac{8}{3k}\left(h+\sqrt{k h(1+\ln4)}\right)
   \le 5\sqrt{h/k} .
~~~

Since this is below $1/2$, both answers have probability at least $1/4$, which continues the induction. This proves (8) and the pattern bounds.

### A lower bound using a single prescribed direction

Even without further conditioning, (12)–(13) give a quantitative entropy bound. For a fixed $i$ and $0<\lambda\le1$, let $\delta>0$ be the probability over the sum that the absolute posterior mean of $2B_i-1$ is at least $\lambda$. Then

~~~math
       \boxed{\displaystyle
               \ln Y_n\ge\mathsf H(X)
                         \gg \frac{n\lambda^2}{\ln(3/\delta)} .}       \tag{14}
~~~

Indeed at such a sum, (13) with $a=1,r=0$ forces $M_i(y)\ge\exp(9k\lambda^2/64)$. Apply (12) and the definition of $k$. As in (5), the conclusion holds also for $k<1024$ by decreasing the absolute constant.

This estimate requires no restriction on how the sums with bias are selected.

## All short strides with the same signs

Here the requests can specify the spacing of their corrections, even when the spacings differ. We first work at any width $v\ge1$ and write

~~~math
        S_v=\ln Y_v,\qquad \sigma=S_v/v,\qquad K=1/(2048\sigma).
~~~

Take positive integers $t\le K/64$ and $R\le K/16$. Give each site in $[t,v)$ one independent fair sign $\sigma_j$. Except with probability at most

~~~math
                   \boxed{\displaystyle 3tR\exp(-K/(64R))} ,          \tag{15}
~~~

the following holds for **every** list of triples $(i_l,q_l,\eta_l)$ with

~~~math
    0\le i_l\lt t,\qquad 1\le q_l\le R,\qquad
    \eta_l\in\{-1,1\},\qquad \sum_l q_l\le K/16 .
~~~

There exist disjoint sets $J_l$ satisfying

~~~math
  \boxed{\begin{aligned}
       J_l &\subseteq \{j:t\le j\lt v,\ j\equiv i_l\bmod q_l\},
       & |J_l|&\le64v/K ,
       \\ \sum_{j\in J_l}\sigma_j x^j&=\eta_l x^{i_l}.
  \end{aligned}}                                                      \tag{16}
~~~

The list can depend on the signs and may repeat a triple. For example set $t=\lfloor K/64\rfloor$ and $R=\lfloor\sqrt K/4\rfloor$. As $K$ grows, one can make one request at each stride $1,\ldots,R$, with arbitrary target indices and orientations, with failure probability at most $\exp(-c\sqrt K)$ for an absolute $c>0$.

### Assigning intervals to the requests

Give each site an independent uniform label in $[0,1)$. For stride $q$ divide this interval into $k_q$ equal parts, where $k_q$ is the largest power of two at most $K/q$. Thus

~~~math
                   K/(2q)\lt k_q\le K/q .
~~~

For target $i$ use the progression starting at $i$ with stride $q$, of length $m=\lceil(v-i)/q\rceil$. This is at least $v/(2q)$ because $K\le v/(2048\ln2)$. Its entropy is at most $S_v$ since the powers are a sublist of the full list. For its first site and a random color on the later sites, the proof of (9) bounds the mean missing fraction by

~~~math
                 \sqrt{2 k_q S_v/m}\le\sqrt{4K\sigma}<1/8.
~~~

Apply (10) on this progression. Except with probability at most $e^{-k_q/4}$ in the labels, the sum of the overlaps is at least $k_q/2$. As before, discard colors using more than $8m/k_q$ later sites in this progression. The surviving corrections have size at most $8m/k_q\le64v/K$, since $q\le v$.

Temporarily assign signs to the initial positions as well. For both orientations, the number of successful colors among those left is at least $k_q/4$ except with probability at most $2e^{-k_q/32}$ by the same independent matching argument as for (7). Remove any color that meets the initial block on a **later** site of the progression. This removes at most $t/q\le k_q/32$ colors. All remaining successes use only signs from $[t,v)$.

A union bound over $tR$ pairs gives (15), since $k_q>K/(2R)$. The conclusion will only require existence of an assignment, so the random labels and temporary signs can be forgotten after the construction.

Process the requests in order of decreasing stride. Each available color corresponds to an interval of length $1/k_q$. Earlier chosen intervals are unions of whole intervals of the current subdivision because the sizes are powers of two. They occupy a total length at most

~~~math
                        \sum_l 1/k_{q_l}\le 2\sum_l q_l/K\le1/8 .
~~~

The successful colors still occupy at least $1/4-1/32>1/8$. Choose a successful interval disjoint from all earlier choices. Distinct chosen intervals use disjoint sites, proving (16).

### A lower bound from failed requests

For arbitrary positive integers $t<v$, $R\le B$, let $\delta$ be the probability that **some** list with targets below $t$, strides at most $R$ and total stride at most $B$ has no disjoint representations as in (16), even without the size limit. If $\delta>0$ then

~~~math
              \boxed{\displaystyle
                 \ln Y_v\gg\frac{v}{t+B+R\ln(3tR/\delta)}.}           \tag{17}
~~~

Indeed if $K<\max(64t,16B)$ the result follows from its definition. Otherwise (15) bounds $\delta$ and gives $K\le64R\ln(3tR/\delta)$. Thus on any family of inputs with bounded $t,B,R$, a failure probability bounded below by a positive absolute constant implies a uniform positive rate. The list need not be fixed in advance.

### A shorter interval at the original prime

Now let $n$ be the bit length of the prime, take $x$ of order at least $n$, and put

~~~math
        \alpha=S_n/n,\quad Q=2S_n-S_{2n},\quad
        v=\lceil Q/\alpha\rceil.
~~~

When $\alpha$ is sufficiently small, $Q\gg\ln(1/\alpha)$, $v\le n$ and the [short-width chord bound](../2026-12-24/ordinary-binary-words-on-many-separated-blocks.md#what-happens-on-very-short-blocks) gives

~~~math
        S_v\le v(S_{2n}-S_n)/n+Q+O(Q/\ln(1/\alpha))\le3Q .
~~~

Thus at this width $K\gg1/\alpha$ and each correction in (16) uses $O(Q)$ sites. For example one can prescribe all the first $\lfloor c/\alpha\rfloor$ bits of a fair word independently while preserving its sum, except with probability $\exp(-\Omega(1/\alpha))$. Use stride one, the signs $1-2B_j$ on the suffix and one request for each initial bit. The corrections for the different bits are disjoint. They are all in the first $\lceil Q/\alpha\rceil$ positions, so later positions are unchanged. Here $c>0$ is a sufficiently small absolute constant.

These estimates force many exact coincidences if the rate tends to zero. The next example shows why the position and stride restrictions matter.

## A counterexample to uniform failure on the full word

For every fixed positive integer $a$, the proposed bound $\Pr(R_n\lt a)\ge c_a>0$ is false over all primes and multipliers of order at least the bit length. For (17) with stride one on the full word and fixed $t,B$, the failure probability can likewise tend to zero. The examples have exponential subset growth.

Let $q_i$ be the $`i`$th prime, $n_i=\prod_{h=1}^i q_h$, $j\ge 11$, $n=n_j$, and $M=2^{j-10}$. Take any field element $x$ of order $n$. Assign one independent fair sign to each of the $n$ sites of the cycle. **With probability at least $1-2^{-39M}$, the following holds simultaneously** for every set $D$ of forbidden sites and every list of $b$ requests with

~~~math
                         |D|+b\le M/2.
~~~

Each request specifies a target $\eta x^v$, with $\eta=\pm1$ and $0\le v<n$. Repetitions are allowed. The requests have pairwise disjoint representations by subsets of the signed sites outside $D$. In particular, forbid the last site and ask repeatedly for $-\sigma_{n-1}x^{n-1}$. Then

~~~math
                   \Pr(R_n\lt 2^{j-11}-1)\le 2^{-39M}.               \tag{18}
~~~

### The first ten coordinates

Index the powers by a product of cyclic groups of sizes $q_1,\ldots,q_j$, writing each power uniquely as a product of powers of $x^{n/q_i}$. Every coordinate line has sum zero. A target in a slice can therefore be replaced by the opposite targets at the corresponding points of all other slices along one coordinate. This changes the requests only. All available signs stay fixed.

Fix the coordinates after $i$. Let $f_i$ be the maximum probability that a single specified target in this slice has no representation there, allowing even its own site. Split along coordinate $i$. One may use the home slice of the target or use all other slices with reversed orientation. The slices are independent. Hence

~~~math
          f_0=\tfrac12,\qquad
          f_i\le f_{i-1}\big(1-(1-f_{i-1})^{q_i-1}\big)
              \le (q_i-1)f_{i-1}^2.
~~~

The first bound gives $f_1\le1/4$, $f_2\le7/64$. The second gives

~~~math
    f_7\le(7/64)^{32}\cdot4^{16}\cdot6^8\cdot10^4\cdot12^2\cdot16<2^{-25},
    \qquad f_8<2^{-45},\quad f_9<2^{-85},\quad f_{10}<2^{-165}.
~~~

Give each slice of the first ten coordinates capacity one if it can serve any one request in it, and zero otherwise. Since $2n_{10}<2^{34}$, the probability of zero capacity is at most $2n_{10} f_{10}<2^{-128}$. Capacities of distinct such slices are independent.

### Combining slices with unequal capacities

For each $i>10$, assign an $i$-coordinate slice capacity equal to the sum of its two smallest child capacities, splitting along coordinate $i$. This guarantees disjoint representations for every list up to that size. Indeed write $c_h,d_h$ for the capacity and number of requests in child $h$. Their total demand is at most $c_h+c_l$ for every pair of distinct children. At most one child can be overloaded. If $d_h=c_h+e$ with $e>0$, then $d_l+e\le c_l$ for every $l\ne h$. Replace the $e$ excess requests by their opposite copies in every other child. Serve the resulting lists recursively and unite the pieces for each original request. This preserves disjointness.

The final capacity is the minimum over trees selecting two distinct children at every split. Each tree has $M$ distinct bottom slices. By Bertrand's postulate $q_i\le2^i$, so the logarithm to base two of the number of trees is at most

~~~math
       \sum_{i=11}^j 2^{j-i}\log_2\binom{q_i}{2}
       \le M\sum_{u\ge1}2^{-u}2(10+u)=24M.
~~~

For a fixed tree the probability that at least half its bottom slices have capacity zero is at most $2^M(2^{-128})^{M/2}$. The union bound gives the stated exception probability. Now set to zero the capacity of every bottom slice meeting $D$. Every tree loses at most $|D|$, even when $D$ is chosen after seeing the signs. This proves the simultaneous assertion.

### Actual primes and the size of the failure probability

Take $2^{n-1}<p<2^n$ with $p\equiv1\pmod n$. Such primes exist for every sufficiently large $j$ by [Siegel–Walfisz, Theorem 10.11](https://kskedlaya.org/ant/chap-errorbounds2.html), since the modulus is logarithmic in the endpoint. The group of nonzero residues has an element of order $n$. For every such element the [original-width estimate](../2026-12-16/original-width-binary-subset-sums-at-primorial-orders.md) gives $\ln Y_n\ge(1/5-o(1))n$. Thus even the ability to meet the entire family of requests above is compatible with a positive rate.

For a proportion tending to one of the primes in this progression and interval, uniformly over their order-$`n`$ elements, one also has

~~~math
                  2^{1-2^j}\le\Pr(R_n=0)\le 2^{-39M}
                  \qquad (j\ge12).                                    \tag{19}
~~~

Indeed the same original-width result says every binary equality at such a prime lifts to the complex primitive root of unity. Any signed zero sum on distinct sites is a binary equality by splitting its positive and negative terms. Choose two values in each coordinate, including the value of the last site. The [tensor product of the coordinate functionals](../2026-12-18/the-exact-ball-in-the-signed-difference-set-at-primorial-orders.md#two-points-outside-the-complex-difference-set) gives a rational linear functional taking values $\pm1$ on the resulting box of $2^j$ sites and zero elsewhere. Each factor takes opposite signs on its two chosen powers and vanishes off them, respecting the unique prime-cycle relation. Choose the overall sign to give value one at the last site. Conditional on the last sign, with probability $2^{1-2^j}$ every other signed site in the box has the same functional value as the signed last site. No sum containing that site can vanish. This proves (19).

These examples use the full cycle. They leave open a failure bound restricted to orders greater than $\sqrt p$, as well as the uniform exponential growth problem.
