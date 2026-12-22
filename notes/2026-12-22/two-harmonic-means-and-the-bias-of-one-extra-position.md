# Two harmonic means and the bias of one extra position

There is a version of the [inverse moment threshold](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#the-prime-cycle-inequality) that uses only the first inverse power. Its critical parameter is now the fraction of the sample used in the inner average,

~~~math
                       \theta_*=\frac1{\ln2}-1 .
~~~

After comparing two sampling fractions, the long normalizing word disappears entirely.

## A test on the first powers

Take any $n$-bit prime $p$ and any $x$ of order at least $n$. Put $`m=\lfloor\log_2 n\rfloor`$, fix an integer $D\ge2$, and use positions in $[0,W)$ with $W=2Dm$. Write $`Y_A`$ for the number of distinct ordinary binary sums on $A$. Define for $m\le j\le W$,

~~~math
       Z(T)=\binom jm^{-1}\sum_{A\subseteq T,\ |A|=m}Y_A ,
       \qquad
       R_j=\mathbb E_{|T|=j}\frac1{Z(T)} .
~~~

Here the average over $T$ is uniform. The reciprocal $`1/R_j`$ is the harmonic mean of $Z(T)$. Set $`s=\lceil m/\theta_*\rceil`$ and

~~~math
        L_D(n)=\max_{p,x}\frac1{2m}\ln\frac{R_{2m}}{R_s}.
~~~

This statistic is nonnegative. Under uniform exponential growth, $`\limsup_D\limsup_n L_D(n)=0`$. If growth fails, then

~~~math
      \boxed{\displaystyle
       \liminf_{D\to\infty}\liminf_{n\to\infty} L_D(n)\ge\Lambda(1)
             \ge\ln(29/30)+(\ln2)/20>0.}                             \tag{1}
~~~

The constant $\Lambda(1)$ is given by the [moment maximum (2)](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#the-law), also computed by [one real maximization](strict-convexity-and-the-unique-prefix-in-the-half-sample-rate.md#a-single-maximum). It suffices to prove a strict upper bound below $\Lambda(1)$ on the two lower limits. This bound is open.

## The unconditional range for a harmonic mean

Put $`B=\min(2^m,Y_{[0,W^2)}^{1/W})`$. For every fixed $`0<\theta\le\theta_*`$, with $j=\lceil m/\theta\rceil$, we have

~~~math
    \boxed{\displaystyle
       \limsup_{D\to\infty}\limsup_{n\to\infty}
          \max_{p,x}\frac1j\ln(B R_j)=0.}                            \tag{2}
~~~

Use only $D$ large enough that $j\le W$. Extending (2) to **any** fixed $`\theta_*<\theta\le1/2`$ would prove uniform growth.

Here are details of the extension of the [block argument](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#from-a-long-list-to-shorter-blocks) to different sampling fractions. Write $L=\ln2$, $\vartheta=m/j\to\theta$. The upper bound proof in that note through the normalized block estimate (4) uses $WH\asymp m$, with $H$ the log measure of the lifting unit, and does not use the outer sample size. The cases $DH\to0$ and $DH\to\infty$ are also unchanged. In the latter case averaging the inverse count on uniform $m$-sets gives an upper bound by Jensen for every $j$. Under uniform growth this same argument works at every fixed fraction.

In the remaining case take independent outer samples of size $j$ per block. The same union bound works since $j=O(m)$. Minimax now uses $`\sum p_i=m`$ per block of $j$ sites and $\ln\binom jm=j S(\vartheta)+o(j)$, with $S$ binary entropy in nats. For a block profile $F$ the normalized upper bound from the entropy calculation is

~~~math
   S(\vartheta)+\vartheta\lambda'
      -\vartheta L\bar F-\left\langle\ln(1+e^{\lambda'-LF})\right\rangle_T .
~~~

Bars denote population averages within the block and angle brackets averages on the sample. Put $\lambda'=\ln(\vartheta/(1-\vartheta))+\lambda$. As before a multiplier with $0\le\lambda\le L$ sets the correct expected size. With $`t_i=LF_i-\lambda`$ the bound becomes

~~~math
           \langle\ln G_\vartheta(t)\rangle_T-\vartheta\bar t,
      \qquad G_\theta(t)=\frac1{1-\theta+\theta e^{-t}}.              \tag{3}
~~~

The deterministic list approximation is unchanged, since $`\ln G_\vartheta`$ is uniformly Lipschitz. Replacing $\vartheta$ by $\theta$ costs $o(1)$ on this compact interval. As in the block proof, sampling with replacement bounds the normalized log moment at exponent one by

~~~math
              \ln\overline{G_\theta(t)}-\theta\bar t+o(1).
~~~

For $-L\le t\le L$ and $`\theta\le\theta_*`$,

~~~math
                       G_\theta(t)\le 1+\theta t .                   \tag{4}
~~~

Indeed the second derivative has the sign of $\theta e^{-t}-(1-\theta)$. The graph lies below the tangent on the concave part containing zero. On the convex part it suffices to check the left endpoint, where $1/(1+\theta)\le1-\theta L$ is exactly $`\theta\le\theta_*`$. Thus (3) has normalized log moment at most $o(1)$ after sampling. Summing over the list and taking the block root proves (2), with the reverse inequality supplied by $x=2$.

## A lower bound above the threshold

If growth fails, use the [attaining inputs](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#attaining-the-bound-if-growth-fails) along arbitrarily large fixed $D$ followed by sufficiently large bit lengths. Thus $WH\sim mL$, $d\ln(6W^2)=o(m)$ and $\ln B=mL+o(m)$. For any fixed $`0<\delta<1`$, the first $\lfloor(1-\delta)W\rfloor$ powers have log count at most $(1-\delta)mL+o(m)$ by the embedding estimate.

If $T$ has $l$ sites outside this prefix, a uniform $m$-subset of $T$ uses some number $J$ of these $l$ positions. The expected value of $2^J$ is at most $(1+\vartheta)^l$ by expanding over subsets of the $l$ positions, since any fixed $a$ of them are included with probability at most $\vartheta^a$. Hence

~~~math
       Z(T)\le e^{(1-\delta)mL+o(m)}(1+\vartheta)^l .
~~~

Averaging the reciprocal on $j$-sets gives

~~~math
       \frac1j\ln(B R_j)\ge
              \theta L\delta+\ln\left(1-\frac{\theta\delta}{1+\theta}\right)
                      -o(1).                                        \tag{5}
~~~

Indeed the hypergeometric probabilities for $l$ have the same log values up to $o(j)$ as the binomial probabilities with parameter $\delta$, uniformly by falling factorials since $j=o(W)$. The derivative at $\delta=0$ in (5) is positive exactly for $`\theta>\theta_*`$. This proves the assertion about any extension of (2). In particular one choice with $j=2m$ is $\delta=1/10$.

For the sharper first inequality in (1), choose the bit lengths following the inner lower limits for $`L_D(n)`$. At the attaining inputs the normalized log of $`BR_{2m}`$ tends to $\Lambda(1)$ by the exact moment formula. By (2) the normalized log of $`BR_s`$ has upper limit at most zero. Subtract at the same input, using that $s/(2m)$ stays bounded. This proves (1). Under growth $Z(T)\le2^m$ implies $`R_s\ge2^{-m}`$, and the [above-critical estimate (6)](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#above-the-critical-rate) gives the claimed zero upper rate for the ratio.

## Reading the comparison one position at a time

For $`2m<j\le s`$ and each $T$ of size $j$, draw an $m$-element set $A\subset T$ with probability proportional to $`Y_A`$. Equivalently draw a pair of an $m$-subset and one of its distinct sums uniformly. Put

~~~math
     p_i(T)=\frac{\sum_{A\subseteq T,\ |A|=m,\ i\in A}Y_A}
                  {\sum_{A\subseteq T,\ |A|=m}Y_A},\qquad
       \vartheta=m/j .
~~~

Choose $T$ with probabilities proportional to $1/Z(T)$ on the $`j`$th layer, writing $`\mathbb E^*_j`$ for this law. Then

~~~math
 \boxed{\displaystyle
       \frac{R_{j-1}}{R_j}=1+V_j,\qquad
         V_j=\mathbb E_j^*\frac1j\sum_{i\in T}
           \frac{(p_i(T)-\vartheta)^2}{(1-\vartheta)(1-p_i(T))}.}    \tag{6}
~~~

Indeed $`Z(T-i)/Z(T)=(1-p_i(T))/(1-\vartheta)`$. Deleting a uniform site from a uniform $j$-set gives a uniform $(j-1)$-set. When expanding $`(1-\vartheta)/(1-p_i)`$ around $`p_i=\vartheta`$ the linear term sums to zero since $`\sum p_i=m`$. This proves (6) and nonnegativity of $`L_D(n)`$.

In particular, for

~~~math
           A_D(n)=\max_{p,x}\frac1{s-2m}
             \sum_{j=2m+1}^s\mathbb E_j^*
                   \frac1j\sum_{i\in T}(p_i(T)-m/j)^2
~~~

we have the following sufficient condition for uniform growth,

~~~math
         \liminf_D\liminf_n A_D(n)
                <\frac{2\Lambda(1)}{6(1/\theta_*-2)}.               \tag{7}
~~~

To check the constant, exchanging a selected site for an unselected one changes $`Y_A`$ by a factor between $1/2$ and $2$. Counting swaps that remove $i$ gives $`(j-m)p_i\le2m(1-p_i)`$, so $`p_i\le2/3`$ and $`(1-\vartheta)(1-p_i)\ge1/6`$. Thus $`\ln(1+V_j)\le V_j`$ is bounded by six times the corresponding mean square bias. Sum (6) in logs and apply (1). Conversely, uniform growth gives a zero limit for this mean square since $`V_j`$ is bounded, dominates that mean square and is at most a constant times $`\ln(1+V_j)`$. Proving (7) remains open.

## How far the mean square bound already goes

Here is a version with a single short collision condition. Use the same $m,W,s$, and in this section take the maximum over eligible inputs with **at least one binary collision among the first $\lfloor\sqrt m\rfloor$ powers**. Use zero for an empty maximum. No test using $W^2$ is needed in the statement.

For $0\le q\le1$, use the law proportional to $Z(T)^{-q}$ on uniform $j$-sets. Write

~~~math
   V_{j,q}^{\,0}=\mathbb E_{j,q}
             \frac1j\sum_{i\in T}\left(p_i(T)-\frac mj\right)^2,
   \qquad
   A_D(n,q)=\max_{p,x}\frac1{s-2m}\sum_{j=2m+1}^{s}V_{j,q}^{\,0}.
~~~

Let $`q_*`$ solve $`(2/3)^{q_*}=1-q_* L/2`$ with $`q_*>0`$. The following mean square estimate holds unconditionally,

~~~math
   \boxed{\displaystyle
     \limsup_{D\to\infty}\limsup_{n\to\infty}
       \max_{p,x}\ \max_{\substack{2m\le j\le W\\0\le q\le q_*}}
                              V_{j,q}^{\,0}=0.}                     \tag{8}
~~~

In contrast, if uniform growth fails, then for **every** fixed $`q_*<q\le1`$,

~~~math
   \boxed{\displaystyle
     \liminf_{D\to\infty}\liminf_{n\to\infty} A_D(n,q)
        \ \ge\ \frac{2\Lambda(q)}{6q(1/\theta_*-2)}>0.}             \tag{9}
~~~

Thus any extension of (8) to one such fixed exponent, even just in the average in (9), would suffice. Under uniform growth (8) holds all the way through $q=1$, without requiring a short collision.

### Upper bound including the endpoint

Take a diagonal with $D\to\infty$ and bit lengths arbitrarily large at each fixed $D$, so in particular $m\ge D$. The [short-interval transfer](a-weighted-sauer-bound-and-a-uniform-range-for-the-doubling-test.md#exact-transfer-on-the-shorter-interval) gives a lifting unit of degree $d\le\sqrt m$ and log measure $H$. Indeed use the short collision to choose the irreducible factor in that proof. Its measure is at most $\sqrt W$, so the norm bound there still works on all of $[0,W)$. Thus with $`B_0=\min(2^m,e^{WH})`$ we have

~~~math
       \max_{|A|=m}\ln Y_A\le \ln B_0+o(m),\qquad
       \limsup\frac1{2m}\ln\mathbb E_{2m}
                     (B_0/Z(T))^a\le\Lambda(a)\quad(a>0).
~~~

The first bound uses $d\ln(6W)=o(m)$. For the second apply the [block bound (3)](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#from-a-long-list-to-shorter-blocks) and the two other regimes of its proof, which give the upper bound directly with $`B_0`$. Under uniform growth the two bounds hold instead with $`B_0=2^m`$ and upper rate zero at every positive $a$, for every eligible input.

At each $j\ge2m$ the same upper moment bound holds uniformly by Jensen, since $Z(T)$ is the average of the statistic on its $2m$-subsets. The function $`f_j(a)=(2m)^{-1}\ln\mathbb E_j (B_0/Z(T))^a`$ is convex, with $`f_j(q_*)\ge-o(1)`$ by the first bound. Hence at any $`0\le q\le q_*`$ and fixed $\epsilon>0$,

~~~math
       f_j'(q)=\frac1{2m}\mathbb E_{j,q}\ln(B_0/Z(T))
          \le\frac{\Lambda(q_*+\epsilon)}{\epsilon}+o(1).
~~~

The right side tends to zero in successive limits because [the right derivative at the threshold vanishes](strict-convexity-and-the-unique-prefix-in-the-half-sample-rate.md#recovering-the-rate-from-the-moments). Under uniform growth take the secant from one to two.

For each $T$ let $\pi$ be the inner law proportional to $`Y_A`$, and $U$ uniform on its $m$-sets. Relative entropy satisfies

~~~math
  2\sum_{i\in T}(p_i(T)-m/j)^2
       \le D(\pi\Vert U)+\ln(j+1)
       \le \ln(B_0/Z(T))+o(m).
~~~

Indeed compare first to the product of Bernoulli variables of mean $m/j$. The prescribed size is a mode and has probability at least $1/(j+1)$. Subadditivity of entropy and the binary Pinsker inequality give the lower bound. For the upper bound use $`D(\pi\Vert U)=\mathbb E_\pi\ln Y_A-\ln Z(T)`$ and $\ln W=o(m)$. Taking expectations proves (8).

### The positive obstruction beyond the endpoint

Write $`R_{j,q}=\mathbb E_j Z(T)^{-q}`$. On the attaining sequence above the short collision condition holds automatically. At each fixed unit of log measure $`H<L`$, the embedding estimate $`e^{lH}(6l)^d<2^l`$ for sufficiently large $l$ forces a collision, and we can take $l=\lfloor\sqrt m\rfloor$ by choosing the bit lengths sufficiently large. These collisions are preserved on reduction.

At $2m$ the exact moment rate is $\Lambda(q)$ with numerator $B$, while at $s$ it is at most zero by (2) and Jensen for $q\le1$. Dividing the two moments cancels $B^q$. The same deletion identity as (6), followed by concavity of the $`q`$th power, gives

~~~math
    \frac{R_{j-1,q}}{R_{j,q}}
      =\mathbb E_{j,q}\frac1j\sum_{i\in T}
                  \left(\frac{1-m/j}{1-p_i(T)}\right)^q
      \le (1+6V_{j,q}^{\,0})^q.
~~~

Summing logarithms and taking bit lengths following the lower limits proves (9).
