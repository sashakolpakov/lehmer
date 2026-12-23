# Additive energy and memory in an optimizing state set

At a range of the [large jumps in the Perron minimum](a-finite-perron-minimum-and-its-abel-sum.md#only-jumps-approaching-a-square), the optimizing graph must have almost maximal additive energy. The same conclusion holds in **every subset of positive stationary mass**. In fact almost all stationary mass lies on a set with [controlled growth under sums of shifts](#sums-of-shifts-of-almost-all-the-stationary-mass). We give a finite inequality that tests this directly in the prime cycle. We also sharpen the degree estimate at the fastest scale.

## A finite inequality

Work in the additive group of the prime field with multiplier $x\ne0$, or in $\mathbb Z[x]$ for an algebraic unit $x$. Take a finite set $C$ of size $k$ containing zero, with irreducible transition matrix

~~~math
       T(y,z)=\Pr(y-xz=B-B'),\qquad y,z\in C ,
~~~

where $B,B'$ are independent fair bits. Write $\rho=e^{-\delta}$ for its Perron root and $b=\ln k$. With independent digits at all positions put

~~~math
 p_s(v)=\Pr\left(\sum_{i\lt s}(B_i-B'_i)x^i=v\right),\qquad
 R_s=-\ln p_s(0),\qquad z_s=b+s\delta-R_s .
~~~

The maximum of $`p_s`$ is at zero by Cauchy–Schwarz. The endpoints prescribe the sum, so $`T^s(y,z)\le p_s(y-x^s z)\le e^{-R_s}`$. In particular $`z_s\ge0`$ by the maximum row sum bound. For a subset $A$ use

~~~math
    \mathsf E(A)=\#\{(a,b',c,d)\in A^4:a-b'=c-d\}.
~~~

Then for every $s\ge1$,

~~~math
          \boxed{\mathsf E(C)\ge k^3\exp(-6z_s-z_{2s}).}              \tag{1}
~~~

To show this, for two endpoints $y,z$ put

~~~math
              L_A(y,z)=\sum_{u\in A}T^s(y,u)T^s(u,z).
~~~

The kernel $`p_s`$ is positive definite, being the autocorrelation of the probability function of one binary reading. Use the product kernel on pairs of group elements. Pair the vector at $(y,x^s z)$ with the sum of the vectors at $(x^s u,u)$ for $u\in A$. Their inner product is at least $`L_A(y,z)`$ by the endpoint bound. The squared norm of the first vector is $`e^{-2R_s}`$. Thus with $`g(v)=p_s(v)p_s(x^s v)`$ we have

~~~math
      e^{2R_s}L_A(y,z)^2
        \le\sum_{u,v\in A}g(u-v)
        \le \sqrt{\mathsf E(A)}\,e^{-R_s-R_{2s}/2}.
~~~

The last step uses $`\sum_v g(v)=p_{2s}(0)`$ by splitting a return into two blocks, and $`\max g=e^{-2R_s}`$. In particular

~~~math
                 \mathsf E(A)\ge e^{6R_s+R_{2s}}L_A(y,z)^4 .        \tag{2}
~~~

For $A=C$ some entry $`L_C(y,z)`$ is at least $\rho^{2s}/k$. This proves (1).

## Subsets carrying stationary mass

Let $r$ be a strictly positive right Perron vector. Use the stationary Markov chain $`Y_i`$ with transition probabilities $P(y,z)=T(y,z)r(z)/(\rho r(y))$ and stationary distribution $\pi$. The endpoint bound gives

~~~math
       P^s(y,z)\le e^{-b+z_s}r(z)/r(y),\qquad
       \mathsf H(Y_s\mid Y_0)\ge b-z_s .                             \tag{3}
~~~

Indeed the log ratio of the two Perron coordinates has mean zero by stationarity. In particular the mutual information of the two states is at most $`z_s`$. It cannot increase at later times by the Markov property.

For $`0<\eta\le1`$ and $\pi(A)\ge\eta$ we have

~~~math
   \boxed{\displaystyle
       \mathsf E(A)\ge
         (\eta/2)^4 k^3\exp\left(-6z_s-z_{2s}
                              -8(z_{2s}+1)/\eta\right).}             \tag{4}
~~~

In fact $`U=\ln(r(Y_{2s})/r(Y_0))`$ satisfies $`\Pr(U\le-t)\le\exp(z_{2s}-t)`$ by the first inequality in (3), summing over the $k$ terminal states. Hence $`\mathbb E U_+=\mathbb E(-U)_+\le z_{2s}+1`$. With probability at least $\eta/2$ the middle state is in $A$ and $`U\le 2(z_{2s}+1)/\eta`$. For some starting state $y$ and terminal state $z$ in this range the conditional probability given the start of reaching $z$ via $A$ is at least $\eta/(2k)$. Undoing the Perron ratios gives

~~~math
       L_A(y,z)\ge \rho^{2s}\frac{\eta}{2k}
                                  \exp(-2(z_{2s}+1)/\eta).
~~~

Apply (2).

## Which optimizers have small errors

Use the [finite Perron minimum and its common set of graph competitors](a-finite-perron-minimum-and-its-abel-sum.md#the-same-graphs-at-every-larger-cutoff). For $m=2^j$ take any smallest optimizer. Write

~~~math
       W(m)=\ln k(m)+m\delta,\qquad b=\ln k(m),\qquad
       w=w_j=W(m)/m,\qquad a=a_j=b/W(m).
~~~

Thus $b=maw$ and $\delta=(1-a)w$. In the estimates below $j$ tends to infinity along the indicated indices. Let $`\lambda_j=\ln j/j`$.

**Theorem.** For a sufficiently small absolute $`c>0`$, suppose

~~~math
          w\le c/\ln j,\qquad a\ge j^{-2}.                            \tag{5}
~~~

Assume at least one of the following three conditions.

1. For some fixed $`0<\epsilon<1/2`$,
   $`w_{j+\lceil6\log_2 j\rceil}\ge(1/2+\epsilon)w_j`$.
2. $a\le c\ln(1/w)/j$.
3. For a fixed $`K>0`$, $`w\le K\lambda_j^3`$ and $`a\le c_K`$ for a sufficiently small positive $`c_K`$.

Then, uniformly over the optimizers,

~~~math
   \boxed{\begin{aligned}
          z_m+z_{2m}&=o(b),
          \\ \mathsf H(\pi)&=b-o(b),\qquad
                \sup_{s\ge m}\mathsf I(Y_0;Y_s)=o(b),
          \\ \mathsf E(A)&\ge k(m)^{3-o(1)}
                     \qquad(\pi(A)\ge\eta)
   \end{aligned}}                                                     \tag{6}
~~~

for each fixed $`\eta>0`$. The statement applies to the optimizer in the prime cycle as well as to **any** of its realizations by a nontorsion unit $\alpha$. In each such realization,

~~~math
                    \delta=\ln M(\alpha)+o(b/m).                      \tag{7}
~~~

The first line of (6) implies the others by (3)–(4). To transfer that first line, the binary partitions through length $2m$ agree between the prime graph and its lift using the norm test in the cited proof. Indeed the lifted degree is at most $k\le2^m$, its measure has log at most $(\ln k)/2$, and $`d\ln(2m)+2m\ln M(\alpha)<\ln p`$ in the prime window for this lift. The argument below applies separately to every algebraic realization, so no uniqueness of the lift is needed.

## A degree cost at every small rate

Write $d$ for the degree of a nontorsion unit $\alpha$ and $H=\ln M(\alpha)$. For **every** such graph at $\alpha$ with sufficiently small $\delta$,

~~~math
              \boxed{\displaystyle
                    b\gg d\,\delta^{-1/3}\ln(1/\delta).}             \tag{8}
~~~

The rate is positive. Otherwise the endpoint bound would give bounded collision entropies at every length, and hence bounded log supports by the [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). The singletons alone have distinct readings in arbitrarily large numbers.

In fact if $`S_N`$ is log support then $`S_N\le96R_N\le96(b+N\delta)`$. Thus $H\le96\delta$ by taking $N$ large in the [fitted measure bound (5)](the-state-cost-of-surviving-every-binary-mask.md#sharpness-at-a-low-rate). The fitted polynomial contains the minimal polynomial. Now take

~~~math
             N=\left\lceil t\,d\,\delta^{-4/3}\ln(1/\delta)\right\rceil
~~~

with $t\in(0,1)$ small and fixed. By the [additive gain (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md),

~~~math
       b+N\delta\ge R_N\ge S_N/96
                    \gg t^{1/4}d\,\delta^{-1/3}\ln(1/\delta).
~~~

Indeed both $(N/d)^{1/4}\ln^{3/4}(N/d)$ and $H^{-1/3}\ln(1/H)$ have this lower bound with an absolute constant once $\delta$ is sufficiently small depending on $t$. Choose $t$ small to absorb $N\delta$. This proves (8). For an explicit leading constant and second term see the [state charge estimate (5)](the-discriminant-and-close-root-pairs-in-the-cost-of-a-finite-carry-graph.md#the-state-charge-of-an-optimizer), whose lower bound also uses only the endpoint inequality.

In the other direction, the [confinement competitor used in (6)](a-finite-perron-minimum-and-its-abel-sum.md#the-degree-must-change-at-these-jumps) at any nontorsion unit of degree $d'$ and log measure $H'$ gives, for every $u\ge2$,

~~~math
             W(u)\le uH'+O(d'\ln(2u)).                                \tag{9}
~~~

Here the collision rate of a fixed unit is at most its log measure by the embedding count at arbitrarily large lengths. The common envelope permits all finite graph sizes in (9).

## Fitting at a slightly shorter length

By the [lower bound preceding the record argument](a-finite-perron-minimum-and-its-abel-sum.md#only-jumps-approaching-a-square), $`w\gg\lambda_j^3`$ under (5). Indeed $`w_j\to0`$ along a subsequence implies failure of uniform growth. In particular $b\to\infty$.

For any fixed $M\ge2$, at lengths $m/2\le N\le Mm$ use the fitted polynomial $`F_N`$ for the ordinary reading at the graph's own unit $\alpha$, of degree $`f_N`$, log measure $`H_N`$, and shift excess $`E_N=J_{F_N}(N)`$. The [fitted bounds (3) and (18)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-full-coefficient-for-the-peak-and-shannon-entropy) apply since $`S_N/N\le192w`$. In particular

~~~math
 \begin{aligned}
       H\le H_N&\le 192w,\qquad f_N\ln(1/w)\ll E_N,
       \\ NH_N+E_N &\le R_N+o(E_N+b)\le b+N\delta+o(E_N+b).
 \end{aligned} \tag{10}
~~~

The exponential error $`O(NH_N e^{-c'/H_N})`$ in that estimate is $o(b)$ by (5) if its absolute constant $c$ is sufficiently small.

Each fit also gives

~~~math
                    b+m\delta\le m H_N+E_N+o(E_N+b).                \tag{11}
~~~

Indeed the [state construction (7)](the-state-cost-of-surviving-every-binary-mask.md#sharpness-at-a-low-rate) supplies a graph of log size at most $`E_N+o(E_N)`$ and rate at most $`H_N+o(E_N/N)+O(e^{-c'' f_N})`$. Its cost can be evaluated at $m$ since the set of competitors is the same. The term $`m e^{-c'' f_N}`$ is $o(b)$ by $`1/H_N=o(f_N)`$ from that construction, $`H_N\le192w`$ and (5). The stronger use of (5) here follows from $`w\gg\lambda_j^3`$ and $a\ge j^{-2}$, which give $m/b\ll j^5$.

One further inequality follows at length $N'=mj^3$. Since $`S_{N'}/N'\le96(\delta+b/N')\le96w`$, the same collision lower bound, dropping the nonnegative excess after its relative error, gives

~~~math
                   H\le\delta+o(b/m).                               \tag{12}
~~~

In detail the log measure of this fit is at most $96w$, and the exponential error per position is $o(b/m)$ by the same choice in (5). Use $`R_{N'}/N'\le\delta+b/N'`$.

Fix $`1/2<\tau<1`$ and use $N=\lfloor\tau m\rfloor$. Subtracting (10) from (11) in the sense of comparing the two bounds yields

~~~math
       (m-N)(\delta-H_N)\le o(E_N+b),\qquad
                     E_N\le b+o(E_N+b).
~~~

Consequently $`E_N\le b+o(b)`$ and $`\delta\le H_N+o(b/m)`$. It remains to exclude additional nontorsion factors of $`F_N`$ at one such shorter length.

## Why one of the three conditions suffices

Under the first condition take $\tau=1/(1+\epsilon)$. Every nontorsion factor of $`F_N`$ has degree at most $m$. Apply (9) at $`u=2^{j+\lceil6\log_2 j\rceil}`$ to each factor to see that its log measure is at least

~~~math
       w_{j+\lceil6\log_2 j\rceil}-O(j^{-5})
                            \ge (1/2+\epsilon-o(1))w .
~~~

But $`H_N\le\delta+b/N+o(b/m)\le (1+\epsilon+o(1))w`$ by (10). Two such factors, counted with multiplicity, are impossible.

Under the second condition take $\tau=4/5$. By (10), $`f_N\ll b/\ln(1/w)`$. Using (9) at $u=m$ instead, every nontorsion factor has log measure at least

~~~math
                   w-O\left(\frac{b j}{m\ln(1/w)}\right)
                       \ge (4/5)w
~~~

by decreasing the absolute constant in the second condition. Again $`H_N\le(5/4+o(1))w`$ excludes two.

Under the third condition take $\tau=4/5$ as well. From (8) and $\delta\le w$ we have $`d\ll_K b/j`$. Applying (9) to the original unit gives $`\delta\le H+O_K(b/m)`$. Hence (10) gives $`H_N-H\ll_K b/m`$. Any extra nontorsion factor of degree at most $m$ has log measure $`\gg\lambda_j^3`$ by the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), using finiteness below bounded degree and bounded measure. This is $`\gg_K w`$, impossible if $`c_K`$ is sufficiently small.

Thus $`H_N=H`$ at the selected shorter length. The bound for $\delta$ there and (12) prove (7). Returning to (10) uniformly for $m\le s\le Mm$ gives $`E_s\le b+o(b)`$ since $`H_s\ge H`$. At all these lengths,

~~~math
 \begin{aligned}
     R_s &\ge sH_s+E_s-o(b)
         \\ &\ge b+m\delta+(s-m)H_s-o(b)
          \ge b+s\delta-o(b)
 \end{aligned}
~~~

by (10)–(12) and (7). This proves (6). It also gives $`z_s=o(b)`$ uniformly in the displayed range. The same norm test as for length $2m$ transfers all these partitions to the graph in the prime cycle.

## Sums of shifts of almost all the stationary mass

Under the hypotheses of (6) there is a single set $A\subseteq C$ with $\pi(A)=1-o(1)$ such that the following holds. For $0\le L=O(m)$ put

~~~math
             U_L(A)=\bigcup_{h=0}^L \big(x^h A\cup(-x^h A)\big).
~~~

For each fixed positive integer $r$ write $`rU_L(A)`$ for the sum of $r$ copies of this set. Then

~~~math
       \boxed{\displaystyle
         b-o(b)\le\ln |rU_L(A)|\le b+L\delta+o(b).}                  \tag{13}
~~~

In particular $`|A-A|=|A|^{1+o(1)}`$. Even the union over all shifts through $L=o(b/\delta)$ has that same growth exponent for every fixed number of summands.

There is also an entropy version. Let $Z$ have any law supported on $`rU_L(A)`$ and let $`V_L`$ be an independent ordinary reading of $L$ fair bits, with $`V_0=0`$. Then

~~~math
          \mathsf H(Z+V_L)\le b+L\delta+o(b).
~~~

For $m\le L=O(m)$ this gives $`\mathsf I(Z;Z+V_L)=o(b)`$, since $`\mathsf H(V_L)\ge R_L=b+L\delta-o(b)`$. Thus adding the independent ordinary reading hides all but $o(b)$ nats about any such input.

### Covering the likely states

Use $`\mu_s`$ for the law of $`V_s`$. The [peak estimate (18)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-full-coefficient-for-the-peak-and-shannon-entropy) and (10) give

~~~math
                 -\ln\max_v\mu_m(v)=R_m+o(b).                        \tag{14}
~~~

Indeed $`E_m\le b+o(b)`$, so both the relative error in the excess and the exponential error are $o(b)$.

Put $`u=\sqrt{b(1+z_m)}=o(b)`$ and define symmetric sets

~~~math
       P=\{v:p_m(v)\ge e^{-R_m-u}\},\qquad
       D=(P-P)\cap x^{-m}(P-P).
~~~

By the endpoint estimate and the Perron transformation,

~~~math
       \mathbb E[-\ln p_m(Y_0-x^mY_m)]
                \le m\delta+\mathsf H(Y_m\mid Y_0)\le R_m+z_m .
~~~

The variable on the left is at least $`R_m`$. Thus the differences on both consecutive length-$`m`$ blocks belong to $P$ with probability $1-o(1)$. Given endpoints $y,z$, all middle states $v$ with $y-x^m v$ and $v-x^m z$ in $P$ lie in one translate of $D$ by subtracting these two tests for any two middle states.

By the Markov property and (3),

~~~math
        \mathsf H(Y_m\mid Y_0,Y_{2m})
          =2\mathsf H(Y_m\mid Y_0)-\mathsf H(Y_{2m}\mid Y_0)
          \ge b-2z_m .
~~~

Hence the mutual information of the middle state with the two endpoints is at most $`2z_m`$. For all but $o(1)$ of the middle-state mass, the conditional law of the endpoints has relative entropy at most $u$ with respect to their unconditional law, and assigns probability at least $1/2$ to the two successful tests. This follows by averaging and Markov's inequality. By restricting relative entropy to the two outcomes of success or failure, the unconditional law of the endpoints gives those same successes for that state probability at least $\exp(-2u-2\ln2)$.

Sample $\lceil e^{3u}\rceil$ independent endpoint pairs with this unconditional law. The expected mass missed by all the corresponding successful sets tends to zero. Some choice therefore covers a subset $A$ of stationary mass $1-o(1)$ by $\exp(o(b))$ translates of $D$. Since $\mathsf H(\pi)\ge b-o(b)$, splitting the entropy according to membership in $A$ gives $`\ln|A|\ge b-o(b)`$. This proves the lower bound in (13).

### Entropy of several readings with a prescribed difference

For any $v\in P$ sample two independent binary words of length $m$ conditional on the difference of their readings being $v$. Each individual word in this pair has probability at most

~~~math
                2^{-m}\frac{\max_y\mu_m(y)}{p_m(v)}
                                \le 2^{-m}\exp(o(b))                 \tag{15}
~~~

by (14). Use a fixed number of such pairs chosen independently given their prescribed differences.

Put $s=m+L$. Consider a sum of one reading from each pair placed in prescribed intervals of length $m$ inside $[0,s)$, together with a bounded number of unrestricted independent binary words on intervals in the same range. Signs may be prescribed. This sum has entropy at most

~~~math
                               R_s+o(b).                              \tag{16}
~~~

This holds uniformly over the prescribed differences and continues to hold if those differences are mixed with any probabilities while keeping the intervals and signs fixed. The unrestricted words are sampled independently of the differences.

Here is the verification. Evaluate all words first in the power basis modulo $`F_s`$, which determines the required reading since the minimal polynomial divides $`F_s`$. For a prime graph use its lift reducing to $x$. Write $`f=f_s`$, let $`v_i`$ be the power basis columns and $`G=\sum_{i<s}v_i v_i^{\mathsf T}\succeq I`$. Under the unrestricted law, let $c$ be the mean of the resulting integer vector $Y$. Each coordinate position of the word occurs a bounded number of times with independent bits. Thus the [net estimate for the Gram normalization](the-state-cost-of-surviving-every-binary-mask.md#a-short-record-even-for-very-long-words) yields

~~~math
          \Pr(\|G^{-1/2}(Y-c)\|>t)\le 2\cdot 5^f e^{-c_1 t^2}
~~~

for some $`c_1>0`$ depending only on the number of words. Under the changed law the bound increases by a factor $\exp(o(b))$ by (15), uniformly also under the mixture. Integrating the tail capped at one gives $`\mathbb E\|G^{-1/2}(Y-c)\|^2=o(b)`$ since $f=o(b)$ by (10). Add independent uniform noise on the unit cube before applying $G^{-1/2}$. Its expected squared norm after this linear map is at most $f/12$. The transformed differential entropy is at most $O(f)+o(b)$ by comparison with the standard normal law. Undo the map and use disjointness of the unit cubes. By [the Gram identity (2)](the-state-cost-of-surviving-every-binary-mask.md#the-intersection-of-two-ellipsoids),

~~~math
       \mathsf H(Y)\le \tfrac12\ln\det G+o(b)
                \le s H_s+E_s+o(b)\le R_s+o(b),
~~~

as claimed.

### Two overlapping intervals

First take an arbitrary random $Z$ supported on $`\sum_{i=1}^r x^{h_i} D`$ with fixed $`0\le h_i\le L`$. Select one such representation for each possible value. Since $D\subseteq P-P$ and $-x^mD\subseteq P-P$, we can write both $Z$ and $-x^m Z$ as sums of $2r$ shifted differences from $P$, using each $`h_i`$ twice. Use symmetry to take all signs positive.

Conditional on $Z$ realize these prescribed differences independently by (15). Add one further independent reading of length $s$ to both sides of the first difference, and another independent reading of length $s$ to both sides of the second. We obtain four random readings $`A_1,A_2,B_1,B_2`$ satisfying

~~~math
       A_1-A_2=Z,\qquad B_1-B_2=-x^m Z,\qquad
                  T=x^m A_1+B_1=x^m A_2+B_2.
~~~

The same construction works with $`Z+V_L`$ in both difference identities by adding $`V_L`$ to $`A_1`$ and subtracting $`x^m V_L`$ from $`B_1`$. The two modifications cancel in $T$, and each lies inside its length-$`s`$ interval. Call the target in either construction $Z'$.

Each of the four marginal entropies is at most $`R_s+o(b)`$ by (16). Conditional on all randomness except the two extra length-$`s`$ readings, the pair $`(A_1,B_1)`$ has entropy at least $`2R_s`$, and $Z'$ is fixed. Also $`\mathsf H(T)\ge R_{2m+L}`$. Indeed the two extra readings in $T$ occupy $[0,s)$ and $[m,m+s)$, which cover $[0,2m+L)$. Retain one independent bit at each position and condition on the other bits and the earlier randomness. Since $T$ is a common function of $`(A_1,B_1)`$ and $`(A_2,B_2)`$, we obtain

~~~math
 \begin{aligned}
      \mathsf H(Z')+2R_s
         &\le\mathsf H(A_1,A_2,B_1,B_2)
         \\ &\le 4R_s-\mathsf H(T)+o(b)
          \le 4R_s-R_{2m+L}+o(b).
 \end{aligned}
~~~

Consequently $`\mathsf H(Z')\le 2R_s-R_{2m+L}+o(b)=b+L\delta+o(b)`$ by the uniform error bounds already proved.

For the original set $A$, choose the covering translates, shifts and signs of a representation of $Z$ by a fixed rule. The description of these choices costs $o(b)$ since $r$ is fixed, $\ln(m+1)=o(b)$ and there are $\exp(o(b))$ translates. Given the choices subtract the fixed translation and apply the preceding estimate. For (13) take $Z$ uniform on the sumset and use the version without $`V_L`$. This proves both assertions.

## How much information the labels must carry at the sharp scale

Suppose along a sequence of indices that

~~~math
            w_j\sim\frac9{4(\ln2)^3}\frac{(\ln j)^3}{j^3}.             \tag{17}
~~~

We impose no lower bound on the state fraction $`a_j`$. Use the stationary Perron chain of any smallest optimizer. Let $p$ be the law of the difference of the two fair bits and let

~~~math
    \Xi_h=(Y_i-xY_{i+1})_{0\le i\lt h},\qquad
                 S_h=\sum_{i\lt h}x^i(\Xi_h)_i=Y_0-x^h Y_h .
~~~

Then **uniformly over all integers** $h\ge0$,

~~~math
 \boxed{\begin{aligned}
  \mathsf H(Y_0,Y_h\mid\Xi_h)&=(b-h\delta)_++o(b),
  \\ D_{\rm KL}(\mathcal L(\Xi_h)\Vert p^h)&=(h\delta-b)_++o(b).
 \end{aligned}}                                                       \tag{18}
~~~

For $0\le h\le m$ the first equality also holds with $`S_h`$ in place of $`\Xi_h`$. Thus at $`h=\lfloor b/\delta\rfloor`$ even the total reveals both states up to $o(b)$ nats of uncertainty, while the whole label word has divergence $o(b)$ from independent labels. Two successive words of this length have mutual information $b+o(b)$. More generally two adjacent words of equal length $h$ have mutual information

~~~math
                     (2h\delta-b)_+-2(h\delta-b)_++o(b)
~~~

by subtracting the two marginal divergences from the joint divergence.

### An exact entropy identity

For every stationary Perron chain in the setup above, without (17), the conditional probability of any allowed word given the starting state is its reference probability times
$`e^{h\delta}r(Y_h)/r(Y_0)`$. This follows by telescoping since its starting state and labels specify the path. Taking logs and using stationarity gives the identity

~~~math
        h\delta=D_{\rm KL}(\mathcal L(\Xi_h)\Vert p^h)
                                +\mathsf I(Y_0;\Xi_h).               \tag{19}
~~~

For each given word, the two endpoints determine each other. Consequently

~~~math
 \mathsf H(Y_0,Y_h\mid S_h)
    \ge\mathsf H(Y_0,Y_h\mid\Xi_h)
    =\mathsf H(Y_0\mid\Xi_h)\ge(\mathsf H(\pi)-h\delta)_+ .
~~~

### Packing the states of a graph with no path length cutoff

By the [sharp state charge (7)](the-discriminant-and-close-root-pairs-in-the-cost-of-a-finite-carry-graph.md#near-the-known-lower-bound), $`b\sim\tfrac12d\ln m`$, $`\delta\sim w_j`$ and $`a_j=o(1)`$. In particular the third condition of our theorem holds. The lower cutoff $`a_j\ge j^{-2}`$ in (5) can be dropped here. Indeed $b\to\infty$, and the errors $`m e^{-c'/H_N}`$ and $`m e^{-c'' f_N}`$ in its proof are even $o(1)$, since $`1/w_j\gg j^3/(\ln j)^3`$ and $`f_N\gg1/w_j`$. This proves (6)–(7) and gives $`H\sim\delta`$. The [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) then forces $`\ln d\sim\ln m`$ since $`d<m`$. In particular $`\ln m=o(b)`$, so (13) and its covering argument apply as well.

Apply [the common ellipsoid argument (7)](when-a-block-determines-both-endpoint-states.md#a-common-ellipsoid-from-the-discriminant) to the set $D$ in the covering argument. Its only requirements on the elements are satisfied. Each has both a positive and a negative power representation over the exponents $-m,\ldots,-1$ and $0,\ldots,m-1$, with integer coefficients bounded by two, by the definition of $P-P$ and $x^{-m}(P-P)$. Work at a lift of the graph. The equalities giving these representations transfer as in the norm test above. The ellipsoid has sum of log radii at most $`\tfrac12 d\ln m+o(b)=b+o(b)`$. It follows by [packing the intersections](when-a-block-determines-both-endpoint-states.md#counting-inside-stretched-and-intersected-ellipsoids) that

~~~math
    \ln\max_z\#\{(u,v)\in A^2:u-x^h v=z\}
                     \le (b-h\delta)_++o(b),\qquad 0\le h\le m .     \tag{20}
~~~

Indeed for each pair of covering translates the differences of possible first coordinates lie both in $D-D$ and in $`x^h(D-D)`$. The intersected ellipsoid has sum of log radii at most $b-hH+o(b)$. There are only $\exp(o(b))$ pairs of translates. In the prime case the pertinent difference equalities have exponents in $[-m,2m]$ and bounded coefficients, so reduction preserves them. The replacement of $H$ by $\delta$ in the positive part costs $o(b)$ uniformly by $`H\sim\delta`$.

By stationarity both endpoints belong to $A$ with probability $1-o(1)$. Outside this event the log pair count is at most $2b$. Decomposing conditional entropy according to the event, (20) and (19) prove (18) through $h=m$ since $\mathsf H(\pi)=b-o(b)$. At larger delays use the monotone decrease of $`\mathsf H(Y_0\mid\Xi_h)`$, already $o(b)$ at $h=m$ since $`b=o(m\delta)`$. This proves (18) for all lengths.

Combining (20) with (13) also gives

~~~math
                    \ln|A-x^h A|=b+\min(h\delta,b)+o(b)
                            \qquad(0\le h\le m).
~~~

More generally for every fixed $r$ and every $`0\le h_1\le\cdots\le h_r\le m`$,

~~~math
       \ln\left|\sum_{i=1}^r x^{h_i}A\right|
                =b+\sum_{i=2}^r\min((h_i-h_{i-1})\delta,b)+o(b).
~~~

For the upper bound split at each gap times $\delta$ exceeding $b$ and use (13) on each part. For the lower bound take a single covering translate containing $\exp(b-o(b))$ elements of $A$. Subtract its translation and apply the [successive intersection argument for ordered delays](when-a-block-determines-both-endpoint-states.md#adding-an-arbitrary-list-of-delays) to that subset of $D$. All the tests in this argument fit the same prime norm bound for fixed $r$. It is important that these conclusions concern one set of stationary mass tending to one in a graph where the lengths of paths to zero may be much larger than $m$.

## Consequences near the records

Suppose $`w_j\le K\lambda_j^3`$ for all sufficiently large $j$. At each large [record (5)](a-finite-perron-minimum-and-its-abel-sum.md#only-jumps-approaching-a-square), some index $i$ with $`j\le i\le j+O_K(1)`$ satisfies all of (6)–(7). Indeed $`a_j\gg_K1/j`$ at the record and $`\sum_{h=j}^{2j}a_h=O_K(1)`$ by the telescoping comparison (1) there and the matching lower bound for $`w_{2j+1}`$. Some such $i$ therefore has $`a_i\le c_K`$. Monotonicity of $`b_i`$ and decrease of $`w_i`$ give $`a_i\ge2^{j-i}a_j\gg_K 1/j`$. This proves the assertion by the third condition.

In this same regime, (8) and the [confinement upper bound (6)](a-finite-perron-minimum-and-its-abel-sum.md#the-degree-must-change-at-these-jumps) give

~~~math
                    d_j\asymp_K b_j/j
~~~

for every optimizing degree, with $`b_j=\ln k(2^j)`$. Thus for any fixed $r\ge1$ and large record $j$,

~~~math
                    d_{j-r}/d_j\ll_K 2^{-r}
~~~

by the strict comparisons in that record. The implicit constant is independent of $r$ for $j\ge2r+6$. In particular the algebraic source must change within a bounded number of scales at these records. This sharpens the earlier logarithmic window in this regime.

More generally assume $`w_j=o(1/\ln j)`$. Every large record $j$ has an index $i$ with

~~~math
               j\le i\le j+O((\ln j)^2)
~~~

at which (6)–(7) hold. Indeed a record has $`a_j\gg \lambda_j^3/j`$ from its size and the bound $`w_j\le\ln2`$. For this last assertion one may replace $j^{-2}$ in (5) by $j^{-5}$ throughout the proof, since $`w_j=o(1/\ln j)`$ absorbs every fixed power of $j$ in the exponential errors.

Start at the record. At any current index $h$ where $`w_{h+L}<3w_h/4`$ with $`L=\lceil6\log_2 h\rceil`$, we have $`\sum_{h<u\le h+L}a_u>\ln(4/3)`$ by (1) of the Abel note. Move to the last index $u$ in this interval with $`a_u\ge\ln(4/3)/(2L)`$. The sum through $u$ in this interval is at least $\tfrac12\ln(4/3)$. Thus after every two moves $w$ falls by at least a fixed factor by the other side of that same telescoping comparison. As $`w_h\gg\lambda_h^3`$, at most $O(\ln j)$ moves are possible before $2j$, and their total length is $O((\ln j)^2)$. The process must stop before $2j$. Apply the first condition at the stopping index with $\epsilon=1/4$.

These restrictions do not exclude all the possible jumps. It remains open whether graphs with the stated additive and entropy properties can optimize at all the required scales when the rates tend to zero.
