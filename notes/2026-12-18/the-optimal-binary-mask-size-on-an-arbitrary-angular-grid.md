# The optimal binary mask size on an arbitrary angular grid

At an odd prime take $x\ne0$ and $g_j=x^j$ for $0\le j<N$. On a mask $I$ let $Y_I$ count binary sums and $q(I)$ be the probability that two independent fair binary sums agree. Suppose $r$ distinct contracting conjugates of a unit $\alpha$, closed under conjugation, have the form

~~~math
 z_i=\exp(-2\pi\mathrm i k_i/m)\exp(-(a_i+\mathrm i w_i)h/r),
 \quad k_i\in\mathbb Z,\quad w_i\in\mathbb R,\quad
 a_i>0,\quad \sum_i a_i=r.
~~~

Here $h=-\sum_i\ln|z_i|\to0$, $m$ is a positive integer and

~~~math
 \Delta=mh/r\to0,\qquad Y=\ln(1/\Delta),\quad M=Nh,\quad L=\ln2 .
~~~

Assume $rY=o(M)$ and for some $C\ge1$,

~~~math
 \max_{b\bmod m}\sum_{i:k_i\equiv b\bmod m}a_i\le C,\qquad
 C^2\ln Y+C\ln(2+\max_i|w_i|)=o(Y).                                  \tag{1}
~~~

The lifting assumption is

~~~math
 \#\left\{\sum_{j\lt N}v_j\alpha^j:
 v\in\{0,\pm1\}^N,\ \sum_{j\lt N}v_jx^j=0\right\}\le e^{o(M)}.           \tag{2}
~~~

For expanding conjugates reverse the word and invert the unit. For sums in $\mathbb Z[\alpha]$ itself (2) is automatic. There is no upper bound on $r$ in terms of $h$.


**Theorem.** For the first $s$ sites $I_s$ of a uniform random permutation, simultaneously for $0\le s\le N$, with probability at least $1-e^{-c_\epsilon M}$ for each fixed $\epsilon>0$,

~~~math
      \boxed{\ln Y_{I_s}\ge-\ln q(I_s)\ge\min(s\ln2,M)-\epsilon M.}     \tag{3}
~~~

In particular the exponent $M$ is attained up to $o(M)$ at the earliest possible size to that accuracy. If the full log count is $M+o(M)$ this identifies the entire growth curve. Even without that upper bound, the [finite interpolation](a-finite-interpolation-from-biased-bits-to-random-masks.md) gives the lower bound $\sum_i\min(\mu_i,h)-o(M)$ for expected output collision entropy with independent random input biases of mean collision entropies $\mu_i$. Indeed (3) at $\lfloor M/L\rfloor$ gives mean entropy $M+o(M)$, and passing to binomial size of mean $M/L$ changes it by $O(\sqrt M+1)$ by the one-bit bound.

The [earlier argument](strict-local-collisions-from-a-growing-list-at-arbitrary-angles.md) controls all count profiles on a predetermined partition. Its number of classes grows with dimension. Here the sample itself supplies the counting estimate. A vanishing fraction of the positions describes the test set and the remaining positions measure its size.

## Scales and sampling with replacement

We first work with binary sums at $\alpha$ and assume $a_i\ge c_0/C$ for fixed $c_0>0$. In the [grid coordinates](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#coordinates-and-poisson-points) a site at time $s=jh/r$ in channel $b=j\bmod m$ contributes $v_j A^{-1}e^{-sA}u_b$. The real dimension is $r$, $`\|u_b\|=1`$ and $`B=(A+A^*)/2=(r/m)\sum_b u_bu_b^*`$ has trace $r$ and norm at most $C$. Use the scales

~~~math
 D_0=\frac{Y}{10(C+1)},\quad K=\left\lfloor\sqrt{\frac{CD_0}{\ln D_0}}\right\rfloor,
 \quad T=\Delta\lceil D_0/(K\Delta)\rceil,\quad D=KT,\quad R=rD.
~~~

Then $D\sim D_0\to\infty$, $\ln D=o(T)$, $CT=o(D)$, $`\ln(2+\|A\|)=o(D)`$ and $R=o(M)$. Partition into full time blocks of length $D$, ignoring the remainder. Each contains $R/h$ sites and consists of $K$ chunks of length $T$. Cells of length $\Delta$ align with the boundaries and contain one site per channel.

In each full block sample $l=\lfloor R/L\rfloor$ independent slots. A slot is a uniform time in the block and an independent uniform channel. Its cell and channel determine a uniform discrete site. Let $\mu$ be $r/m$ times Lebesgue time measure in each channel, so the slot law is $\mu/R$. Allow repeats, use independence between blocks, and give each slot an independent bit. Its difference between two copies is zero with probability $1/2$ and each sign with probability $1/4$.

## A test on the sites before seeing the bits

Call a block good when it satisfies both of the following conditions on the time and channel data alone.

* By removing at most $J=\lceil4R/\ln D\rceil$ slots the remaining columns satisfy $`\|\sum u_bu_b^*\|\le(1+40C)D^3`$, counting each remaining slot. The [column bound by successive deletions](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#keeping-a-bounded-operator-after-discarding-few-events) shows failure has probability $o(1)$. Its conditional argument applies directly since $l\le10R$ and the channels are independent and uniform.
* For **each** choice of at most $3rK$ witness slots form the set $\mathcal T$ in [the witness construction](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#certifying-the-allowed-unselected-events). The number of all slots outside $\mathcal T$ must be at least

~~~math
            l\left(1-\frac{\mu(\mathcal T)}R\right)-o(R).             \tag{4}
~~~

Use a common deterministic error as specified below.

In detail, in a chunk starting at $a$ use $x=e^{-(s-a)A}u_b$ for a candidate point $(s,b)$ with time relative to the block. Put $C_1=C+1$, $\xi=e^{-5C_1T}$ and $\zeta=e^{-2C_1T}$. Form $`U=\xi^2 I+\sum xx^*`$ from witnesses in that chunk. Membership in $\mathcal T$ means $`x^*U^{-1}x\le(\zeta/\xi)^2`$. This rule uses no signs or selected times.

For a fixed subset of witness labels, condition on their data. The count outside among the remaining slots is binomial of parameters $l-l'$ and $1-\mu(\mathcal T)/R$, where $l'$ is the witness count. There are at most

~~~math
         \sum_{j\le3rK}\binom lj\le\exp(O(R\ln(2T)/T))=e^{o(R)}
~~~

choices. Taking error $3rK+R(\ln(2T)/T)^{1/4}=o(R)$ in (4), the binomial deviation bound and a union bound prove goodness with probability tending to one. This test includes the slots where the bits will agree.

## Paying for the entire block

Freeze all slots in bad blocks and choose at most $J$ frozen slots to certify the first condition in each good block. Freeze locations and digits. For the probability bound we take a union over labels, without assuming they were chosen independently of the data.

A collision at $\alpha$ forces equality in the grid coordinates. In a good block, after the frozen contributions and earlier good blocks are fixed, the [block estimate (6)–(8)](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#the-box-containing-one-block) gives the necessary condition

~~~math
       \sum_{\rm unfrozen} v_j p(s_j)u_{b_j}
              \in y+\mathcal B(0,W\sqrt r),\qquad \ln W=o(D).         \tag{5}
~~~

The index runs over slots. The operator polynomial $p$ has log degree $o(D)$ and approximates $A^{-1}e^{(D-s)A}$ and its derivative to error $e^{-4D}$. The center $y$ only uses the fixed data. In detail, the column norm and count bounds control any signed sum of columns by $O(D^2\sqrt{Cr})$. Integrating a matrix derivative gives the same estimate multiplied by the initial norm plus total variation of a matrix weight. For all later good blocks combined, the decaying exponential bounds their contribution by $D^{O(1)}\sqrt r$ in the current end coordinates. Moving current times from the discrete locations within their cells costs $o(\sqrt r)$, as does the polynomial replacement. Zero differences and repeated locations are allowed.

Use the [derivative selection](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#selecting-times-and-measuring-their-volume) on the **nonzero** unfrozen differences. The selection and witness estimates (10) and (11) there give disjoint lists of at most $r$ selected slots and at most $3rK$ witnesses with the following properties.

* Every nonzero unfrozen difference outside the two lists has its slot in $\mathcal T$.
* The derivative columns $v_jp'(s_j)u_{b_j}$ of the selected slots have volume at least $\exp(\mu(\mathcal T)-o(R))$.

Indeed the transported volume is at least $\exp(G-20(C+1)Tr)$ for $G$ the integrated trace of $B$ on the transported selected span. The witness bound is $\mu(\mathcal T)\le G+o(R)$ and $CTr=o(R)$. These are deterministic statements using $\mu$ as a reference measure.

Fix labels for the frozen, selected and witness lists. In a good block (4) requires at least $l(1-\mu(\mathcal T)/R)-o(R)$ slots outside $\mathcal T$ even **after omitting all three lists**, since their combined size is $o(R)$. This weaker condition can be tested without the selected times. Fix witness data and locations of the unlisted slots. Unless the condition holds the contribution vanishes. Otherwise the chance that every one of these outside slots has difference zero is at most

~~~math
                    \exp(-R+\mu(\mathcal T)+o(R)),                    \tag{6}
~~~

since $lL=R+O(1)$. Fix the unlisted digits as well. For fixed channels and nonzero signs of the selected slots, their times are still to be integrated with the original independent uniform laws. Retain only (5) and the derivative volume bound for that integral. It is at most

~~~math
                       \exp(-\mu(\mathcal T)+o(R)).                   \tag{7}
~~~

For $k\le r$ selected columns some $k$ rows give a minor at least $\binom rk^{-1/2}$ times their volume. Project (5) onto these rows. The image ball has volume at most $(C' W\sqrt{r/k})^k=e^{o(R)}$ for $k>0$. The [polynomial multiplicity bound](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#integrating-the-selected-times) gives at most $(1+\deg p)^k=e^{o(R)}$ nonsingular preimages. Change of variables, summation over the at most $2^r$ minors and division by $D^k$ give (7). At $k=0$ the volume bound already requires $\mu(\mathcal T)\le o(R)$.

The costs (6) and (7) multiply to $\exp(-R+o(R))$ uniformly in the witness data and center. For a fixed frozen list this estimate is integrated against the original law on its complement. All uses of goodness and the selection rule were replaced by necessary conditions before integrating the selected variables. Summing over the three lists costs $e^{o(R)}$ since each is a subset of $o(R)$ of the $l$ labels.

## From the sample to a uniform mask

Let $b=\lfloor M/R\rfloor$. With probability tending to one at most $o(b)$ blocks are bad, with a deterministic tolerance tending to zero by Markov's inequality. For each pattern with that property integrate first against fixed data on the bad blocks and fixed frozen labels and data on the good blocks. Each good block must pass the local tests above with center determined by previously exposed data and the frozen data. Their bounds therefore multiply by iterated conditioning. The union over patterns costs at most $2^b=e^{o(M)}$ and the list choices cost $e^{o(M)}$ in all. Dropping the bad-block restrictions for the integral over their data, the joint probability of a collision at the unit and at most the allowed number of bad blocks is at most

~~~math
                       \exp(-M+o(M)).
~~~

Goodness concerns only the slots. If $q_\alpha$ is the collision probability at the unit conditional on the slots, Markov's inequality on this typical event gives $-\ln q_\alpha\ge M-o(M)$ with probability tending to one. In particular its expectation is at least $M-o(M)$.


Delete repeated sites within each block. The expected number deleted is at most $b\binom l2 h/R=O(Mh)=o(M)$. Conditional on their sizes the resulting sets are independent uniform subsets of their blocks. Couple to a uniform mask of size $`s_*=\lfloor M/L\rfloor`$ by drawing its block counts and using common random orderings within blocks, including the remainder. In each full block the new count has mean $R/L+O(1)$ and variance $O(R)$ by sampling without replacement. The expected count on the remainder is $O(R)$. The expected number of insertions and deletions, including the repeated sites, is therefore $O(Mh+b\sqrt R+R)=o(M)$. A single insertion or deletion changes collision entropy by at most $L$, by expanding the squared norm after averaging a probability mass function with its translate. Thus the mean collision entropy of the uniform mask at the unit is at least $M-o(M)$.

For distinct sites the difference digits are in $`\{0,\pm1\}`$. A collision modulo the prime requires one of the readings in (2) at the unit. Each such target has probability at most that of zero by Cauchy–Schwarz for the autocorrelation of the sum distribution. This costs $o(M)$ in log probability. Hence $`\mathbb E[-\ln q(I_{s_*})]\ge M-o(M)`$. Exposing the first $`s_*`$ entries of a uniform permutation gives martingale differences bounded by $L$, since different next choices couple by a swap, and the two masks differ by at most one exchange. Concentration gives an exponentially small failure probability at any fixed positive tolerance times $M$. For smaller masks in the same ordering subtract at most $L$ per lost bit, and for larger masks use monotonicity. This proves (3).

Finally discard indices with $a_i<\delta$ for fixed $0<\delta<1/2$. The remaining mass $h'$ is at least $(1-\delta)h$ and the count $r'$ at least $(1-\delta)r/C$. Renormalizing the rates and errors multiplies them by $(r'/r)(h/h')$. The new cap is at most $2C$, the new minimum rate at least $\delta(1-\delta)/C$ and the new $\Delta$ is between $(1-\delta)\Delta$ and $C\Delta/(1-\delta)$. Conditions (1), (2) and the width bound persist since $\ln(2C)=o(Y)$. Apply the result just proved and choose $\delta$ small compared to the tolerance.

The result still requires the grid approximation. The proof does not produce an absolute lower bound on $h$.
