# Two adjacent powers at the critical sample size

Take a uniform random permutation of the exponents $1,\ldots,n-1$. For its first $k$ sites $`A_k`$ let $`\mu_{A_k}`$ be the law of the sum of a fair subset of the corresponding powers of $x$. Keep the sites visible. Write

~~~math
 d_A(y)=\|\mu_A-\tau_y\mu_A\|_{\rm TV},\qquad
 \tau_y\mu(E)=\mu(E-y),\qquad D_k(y)=\mathbb E d_{A_k}(y).
~~~

Total variation is the supremum over events. The overlap $`1-d_A(y)`$ counts the fraction of subsets that can be paired injectively with subsets whose sums are higher by $y$. Adding sites can only decrease $`d_A(y)`$, by convolution.

## Two translations on the same mask

Suppose a sequence of nontorsion algebraic units $\beta$ of degree $d$ has a positive real conjugate $a=e^{-h}$ with

~~~math
   H=\ln M(\beta)\longrightarrow0,\qquad h/H\longrightarrow1,
        \qquad nH\longrightarrow\infty,\qquad d\ln(6n)=o(nH).
~~~

This includes a hypothetical sequence of Salem numbers tending to one, with the inverse as the contracting conjugate. Use $x=\beta$, or take any $n$-bit prime at which the minimal polynomial has a root and use such a root $x$ in the prime field. Put $L=nH/\ln2$.

**Theorem.** For every nonzero fixed $P\in\mathbb Z[T]$ with $P(1)=0$,

~~~math
  \boxed{\displaystyle
    D_k(P(x))\longrightarrow
    \begin{cases}
      1 & k/L\to v,\quad 0\le v<1,
      \\ 0 & k/L\to v,\quad 1\lt v<\infty.
    \end{cases}}                                                     \tag{1}
~~~

In contrast $`D_k(1)\to1`$ even at $k/L\to1$. In particular, there are deterministic $k\sim L$ for which, in probability on the **same** mask,

~~~math
           d_{A_k}(1)\longrightarrow1,\qquad
           d_{A_k}(1-x)\longrightarrow0.                              \tag{2}
~~~

The second conclusion holds at once for any fixed finite list of such polynomials. It also holds with $1-x$ replaced by $1-x^j$ for a prescribed sequence of integers $1\le j=o(1/H)$. The result at $v>1$ uses the locations of the sites in the limit. Averaging out those locations before computing variation would change the experiment.

For a negative real conjugate apply the result to $-\beta$, replacing $P(1)=0$ by $P(-1)=0$. Changing the signs of the weights at odd sites just translates the conditional law, by complementing their bits.

## A series with visible positions

Let $`0<T_1<T_2<\cdots`$ be the arrivals of a Poisson process $\mathcal T$ of rate $t>0$. Let $`B,B_1,B_2,\ldots`$ be independent fair bits independent of the process. Write

~~~math
         Z=\sum_{j\ge1} B_j e^{-T_j},\qquad
         \nu_{\mathcal T}=\mathcal L(Z\mid\mathcal T),\qquad
         t_c=1/\ln2.
~~~

The sum of the weights has mean $t$. In nats we claim

~~~math
            I(B;B+Z\mid\mathcal T)=\min(\ln2,1/t).                    \tag{3}
~~~

First take $`t>t_c`$. We prove that $`\nu_{\mathcal T}`$ almost surely has a square-integrable density $`f_{\mathcal T}`$ with $`\mathbb E\ln^+\|f_{\mathcal T}\|_2^2<\infty`$. Fix $`1/t<\gamma<\ln2`$ and let

~~~math
                 E_b=\{T_j\le b+\gamma j\text{ for all }j\ge1\}.
~~~

For $b\ge0$ we have $`\Pr(E_b^c)\le C e^{-cb}`$. Indeed each gap is exponential of rate $t$, so for sufficiently small $c>0$ the ratio $e^{-c\gamma}t/(t-c)$ is less than one. Apply exponential Markov and sum over $j$.

Take two copies $Z,Z'$ independent conditional on the same process. Their first differing bit is $j$ with probability $2^{-j}$. Conditional on this event and the arrivals through $`T_j`$, their difference times $`e^{T_j}`$ is

~~~math
                     \pm1+e^{-G}R ,
~~~

where $`G=T_{j+1}-T_j`$ has exponential density bounded by $t$ and is independent of the sign and $R$, since $R$ uses only the subsequent bits and gaps after $`T_{j+1}`$. For any fixed sign and $R$ the probability of absolute value at most $u$ is at most $`C_t u`$. For $`u<1/2`$ the allowed interval of $G$ has length at most $\ln((1+u)/(1-u))$. Use only the bound on $`T_j`$ from $`E_b`$ before integrating in $G$. This gives

~~~math
 \Pr(E_b,\ |Z-Z'|\le\delta)
       \le C_t\delta e^b\sum_{j\ge1} 2^{-j}e^{\gamma j}
       \ll_{t,\gamma}\delta e^b.                                      \tag{4}
~~~

Spread the mass of each dyadic interval of length $\delta=2^{-m}$ uniformly on that interval. The squared $L^2$ norm is the conditional probability of the copies landing in the same interval divided by $\delta$. These norms increase under refinement. On $`E_b`$ their squared limit has integral at most $C e^b$ by (4). For each process with bounded norms the successive density differences are orthogonal in $L^2$, giving an $L^2$ limit with the prescribed masses on all dyadic intervals. Since $`\bigcup_{b\in\mathbb N}E_b`$ has probability one, the density exists almost surely. Taking $b=u/2$ and bounding the probability that its squared norm exceeds $e^u$ gives an exponential tail in $u$.

The differential entropy of this density is bounded below by $`-\ln\|f_{\mathcal T}\|_2^2`$ by Jensen and above by the log of the support interval length $`\sum_j e^{-T_j}`$. Thus it is integrable. The same holds for the conditional law of $B+Z$, a mixture of two translates. After division by $`e^{-T_1}`$, the law of $Z$ given the process is the law of a fresh initial bit plus the series with arrivals measured from $`T_1`$. The latter process has the original law. The difference of the two expected differential entropies, that of $B+Z$ minus that of $Z$, is therefore $`\mathbb E T_1=1/t`$. This proves (3) for $`t>t_c`$. For $`t\le t_c`$, superpose an independent process to reach any rate $`t'>t_c`$. Given both site lists this adds independent noise, and once their union is known the labels do not affect the experiment. Hence the information is at least $1/t'$ for every such $t'$. Let $t'$ decrease to $`t_c`$.

## How the finite experiment recovers the limit

Every comparison between two binary sums, also with a bounded number of extra signed powers of degree below $n$, agrees at $\beta$, at $a$, and at the indicated prime. Indeed any nonzero difference at $\beta$ has absolute norm at most

~~~math
                (C n)^d e^{nH}=\exp(o(n))\lt p
~~~

by multiplying the bounds at its conjugates. Reduction to zero would make this integer divisible by $p$. This proves also that $x$ has order at least $n$ in the prime field, by comparing powers. A fixed nonzero $P$ is eventually nonzero at $a$ since $`a<1`$ tends to one. We can therefore use the exact real sums throughout the proof.

We recall an observation about limits of experiments with a fixed finite set of possible messages. Suppose the message $F$ has a fixed law and the joint distribution of $F$ and the observation $`Y_n`$ converges weakly to that of $F,Y$ in a separable complete metric space. Then

~~~math
               \liminf I(F;Y_n)\ge I(F;Y).
~~~

If equality holds with a limit, the posterior vector given $`Y_n`$ converges jointly with the observation to the posterior vector given $Y$. Indeed compactness of the simplex gives joint tightness. In any further weak limit including the posterior vector $\pi$, testing against bounded continuous functions shows that $\mathbb E(\pi\mid Y)$ is the posterior for $Y$. Concavity of Shannon entropy gives the inequality. Strict concavity makes $\pi$ equal to that conditional mean in the equality case. This proves the assertion along the whole sequence.

Retain each position independently with probability $q$ where $q/H\to t>0$. On a word of length $m\sim n$, $m\le n$, let $`J_m`$ be the information on forcing a fresh fair bit at position zero, given the sum and all the retained positions among $1,\ldots,m-1$. The latter sites, multiplied by $h$, converge to $\mathcal T$. Their successive spacings are independent geometric spacings until the cutoff, and the rescaled spacings converge to the exponential gaps. Use the ordered lists padded by infinity with the product topology. The rescaled list and the exact sum at $a$ converge jointly with the first bit to $\mathcal T,B+Z,B$. Indeed beyond scaled position $R$ the expected total weight is $`O_t(e^{-R})`$, uniformly in the cutoff. Thus (3) gives the lower bound on $`J_m`$.

For the upper bound let $`F_m`$ be the expected entropy given the sites on a word of length $m$ with no bit forced. Conditioning on the presence of the first bit gives $`F_m-F_{m-1}=qJ_m`$, since a common shift of the powers is invertible. The $`J_m`$ decrease by addition of independent noise. Hence

~~~math
             J_m\le\min\left(\ln2,\frac{F_m}{mq}\right),
        \qquad F_m\le mH+O(d\ln(6m)).
~~~

For the last bound, put the values at each conjugate into intervals of length $1/4$ in each real coordinate, using two for a complex value. In any common box two distinct sums would have difference of absolute norm less than one. The bound on a coordinate at $z$ is $`m\max(1,|z|)^m`$. Counting boxes, using just one of each complex pair, gives the estimate. Consequently

~~~math
                        J_m\longrightarrow\min(\ln2,1/t).              \tag{5}
~~~

This step uses only the upper count bound and the real observation. In particular the finite posterior for the first bit has the limiting law given by (3). For a fair bit the expected absolute value of twice its posterior probability minus one is the variation distance of the two observation laws. At $`t\le t_c`$ this tends to one because the limiting bit is determined by the observation.

## A fixed number of random sites in front of the noise

Let $b$ and $N$ be integers with $hb\to K>0$ and $N\sim n$, $N\le n$. The independent mask on $[0,N)$ gives a prefix on $[0,b)$ and an independent tail $A$ on $[b,N)$. From now on let $`t>t_c`$. We first prove a limit for the tail law tested at a signed sum of a fixed number $r$ of **random** prefix powers. Take $`i_1,\ldots,i_r`$ uniformly without replacement in the prefix. For fixed signs $`c_l\in\{-1,1\}`$,

~~~math
 \mathbb E\,d_A\left(\sum_{l=1}^r c_l x^{i_l}\right)
       \longrightarrow
 \mathbb E\,g_t\left(e^K\sum_{l=1}^r c_l e^{-U_l}\right),\qquad
 g_t(w)=\mathbb E\|\nu_{\mathcal T}-\tau_w\nu_{\mathcal T}\|_{\rm TV}, \tag{6}
~~~

where the $`U_l`$ are independent uniform on $[0,K]$. This holds also conditional on the $`hi_l`$ falling in specified subintervals with limiting endpoints and positive limiting lengths, with the corresponding conditioning on the $`U_l`$.

To prove it, use the retained prefix bits as the message, conditional on the positions. The mean information about them in the total sum is exactly

~~~math
                       q\sum_{i=0}^{b-1}J_{N-i}\longrightarrow K.
~~~

In fact, use the chain rule from left to right, subtract the contributions of the preceding bits, and average over all later sites. Equation (5) is uniform on this range by the sequential statement. For the Poisson experiment the expected information about all bits with $`T_j<K`$ is also $K$. In the same chain rule, condition on the arrivals through $`T_j`$ and average over the future. After rescaling at $`T_j`$ the future is independent with the original law, giving $1/t$ by (3) for each contributing term. The expected number of terms is $tK$.

Condition on exactly $r$ prefix sites and label them in a uniformly random order known to the observer. The conditional experiment converges jointly in sites, bits and total sum by the uniform sampling law and independent tail convergence. The finite-message argument gives the lower limit inequality for each $r$. The probabilities converge to the Poisson probabilities, each positive, and the total expected informations converge to the same number. By nonnegativity and Fatou on all other counts there is equality for every fixed $r$. Hence the prefix posteriors converge jointly with the sites. The interval restrictions in (6) have null boundaries and positive limiting probability, so also preserve that convergence.

Finally choose two messages $`u,v\in\{0,1\}^r`$ with $`u-v=(c_l)_l`$. Given the positions, their two output laws have variation distance $`2^{r-1}\mathbb E|\pi_u-\pi_v|`$, with expectation over the mixture output. This follows by taking densities relative to the mixture. The distance on the finite side is exactly the left hand statistic in (6). In the limit, the tail weights are $e^{-K}$ times those of a fresh process. This gives (6).

## Removing the randomness in the test powers

The function $`g_t`$ is continuous for $`t>t_c`$ by translation continuity of $L^1$ densities and dominated convergence. We show that for **deterministic** $`0\le i,j<b`$ with $`h|i-j|\to0`$,

~~~math
                        \mathbb E d_A(x^i-x^j)\longrightarrow0.       \tag{7}
~~~

Pass to a subsequence on which $hi,hj\to u$. Fix a small constant $\eta>0$ and put $D=\lfloor\eta/h\rfloor$. Multiply all the powers, including the translation, by $x^s$ for a uniform integer $0\le s\le D$. This leaves variation unchanged. The shifted tail lies on $[b+s,N+s)$, which contains the common interval $[b+D,N)$. Retain just the noise in that interval to obtain an upper bound. Call this new mask $A'$. It is independent of $s$. Now choose independently a uniform integer $l\in[i,i+D]$. The triangle inequality bounds the left side of (7) by

~~~math
             \mathbb E d_{A'}(x^{i+s}-x^l)
                       +\mathbb E d_{A'}(x^{j+s}-x^l).
~~~

In each term separately the two indices are independent uniform on specified intervals of the enlarged prefix. Coincidences have probability at most $1/(D+1)$. Apply (6) with scaled prefix length $K+\eta$. Both limiting intervals are $[u,u+\eta]$. Thus the upper limit is at most

~~~math
               2\sup_{|w|\le e^{K+\eta}\eta}g_t(w).
~~~

Sending $\eta$ to zero proves (7). The insertion of $l$ matters because (6) alone gives no control on a prescribed diagonal of pairs.

More generally, for deterministic $`0\le i_l<b`$ with $`hi_l\to u_l`$ and fixed integer coefficients $`c_l`$, there is the exact limit

~~~math
 \boxed{\displaystyle
 \mathbb E d_A\left(\sum_l c_l x^{i_l}\right)
         \longrightarrow g_t\left(e^K\sum_l c_l e^{-u_l}\right).}     \tag{8}
~~~

Repeat a site to reduce to signs. Replace the prescribed sites by distinct uniform sites within scaled distance $\eta$ of them in the prefix. Apply (6) at fixed $\eta$, then send $\eta$ to zero. By the triangle inequality the error is bounded by the sum of the expected distances for the individual replacements. Their upper limits go to zero by (7), since otherwise a diagonal sequence of deterministic pairs would contradict (7). This proves (8).

## At and below the transition

For $`0<t\le t_c`$ the random compact set of all sums of the series has Lebesgue measure zero almost surely. After $r$ bits its length is at most

~~~math
                    2^r e^{-T_r} W_r,\qquad
     W_r=\sum_{j>r}e^{-(T_j-T_r)}.
~~~

Here $`W_r`$ has the fixed distribution of the total weight. For $`t<t_c`$ the bound tends to zero in probability. At equality, for each fixed $\delta>0$, the probability that the bound is below $\delta$ has lower limit at least $1/2$. Indeed $`T_r-r\ln2`$ has centered normal fluctuations on the scale $\sqrt r$ by the central limit theorem and $`\ln W_r`$ is tight. Thus with probability at least $1/2$ the set has length zero. This is a tail event of the independent gaps, since removing finitely many initial bits changes the set to a finite union of translates of a scaled copy of the remaining set. The zero-one law finishes the proof.

For each fixed $w\ne0$ this gives $`g_t(w)=1`$ at these rates. Divide by $`e^{-T_1}`$ and condition on all gaps after the first. The scaled sum has a fixed law supported on a null set. Almost every translate of that law gives the set mass zero by Fubini. The translation $`e^{T_1}w`$ has an independent density. This proves the claim.

In particular, whenever $k/(nH)\to t\in(0,\infty)$ and $`y=\sum_l c_l x^{i_l}`$ with fixed integer coefficients and $`hi_l\to0`$, put $`w=\sum_l c_l`$. Then

~~~math
   \boxed{\displaystyle
     D_k(y)\longrightarrow g_t(w)
               \quad\text{if }t>t_c\text{ or }w\ne0.}                 \tag{9}
~~~

For the lower bound project to the real observation with the sites. On every bounded scaled interval the counts for the uniform sample tend jointly to independent Poisson counts on disjoint intervals. For example for disjoint sets of lengths $`m_l`$ in lattice sites, their mixed falling factorial moments of orders $`a_l`$, with $`a_*=\sum a_l`$, equal

~~~math
         \frac{(k)_{a_*}}{(n-1)_{a_*}}\prod_l(m_l)_{a_l},
~~~

which tend to the Poisson moments when $`hm_l`$ have finite limits. The same exponential tail estimate for the expected weight as before holds by linearity. The joint laws of the sites and the two sums therefore converge weakly to those of $\mathcal T,Z$ and $\mathcal T,Z+w$. Variation is lower semicontinuous under this convergence, by testing bounded continuous functions, and the limiting variation is $`g_t(w)`$ because the sites are included. This proves (9) when $`t\le t_c`$ and $w\ne0$.

For the opposite bound when $`t>t_c`$, sample independently on $[1,n)$ at $q=(k-k^{2/3})/(n-1)$. Its size exceeds $k$ with probability $o(1)$, and conditional on size the set is uniform. Coupling by a common random ordering bounds $`D_k(y)`$ above by the mean distance at this independent mask plus $o(1)$. Keeping only its tail starting at $b=\lfloor K/h\rfloor$ for any fixed $K>0$ can only increase the distance. All the test sites lie in the prefix eventually. By (8) the upper limit is at most $`g_t(e^K w)`$. Send $K$ to zero using continuity in the translation. This proves (9) without exchanging limits in $t$.

For $w=0$ and $`t<t_c`$, including $t=0$, we need a separate argument because the limiting real displacement vanishes. Apply the [subcritical bound for every prescribed nonzero translation](../2026-12-21/overlap-at-every-prescribed-translation-below-the-mask-threshold.md#uniformity-in-a-fixed-translation) to $\beta$ with $\sigma=H$ and length $n$, whenever $y\ne0$. Excluding the first site changes the sampling law by at most $k/n=o(1)$. The norm comparison transfers the result to the prime field. This gives (1) under its stated hypotheses. Taking $k=\lceil(1+1/j)L\rceil$ for fixed $j$ and then increasing $j$ sufficiently slowly yields (2) by (9) and Markov's inequality.

## The associated Abel polynomial

For a nonzero translation $y$ as in (1) define the polynomial

~~~math
       B_y(z)=(1-z)\sum_{k=0}^{n-1} D_k(y)z^k.
~~~

For every $u>0$ we have

~~~math
 \boxed{\displaystyle
      B_y(e^{-u/L})\longrightarrow1-e^{-u},\qquad
      \liminf B_1(e^{-u/L})
          \ge 1-e^{-u}+u\int_1^\infty e^{-uv}\frac{dv}{v}.}           \tag{10}
~~~

Indeed (1) gives the first integral by Riemann summation with geometric tails. For the second, at rate $t=v/\ln2$, (3) gives $`g_t(1)\ge\min(1,1/v)`$, since the information for a fair bit is at most $\ln2$ times the variation distance by the chord bound for binary entropy. Use (9) in the same integral. Thus even a single radius separates the two translations by a fixed positive amount.
