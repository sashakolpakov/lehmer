# Coefficients and variances at a fixed unit

For a fixed nontorsion algebraic unit $\beta$, one can take the width to infinity before asking how the answer depends on the unit. We prove an error of $`O_\beta(\ln k)`$ in extracting the middle coefficient, uniformly in all placements of the $k$ positions. We also give two variance tests. When the outer size is random, any sequence with log Mahler measure tending to zero forces a jump at the number **six**. Its size determines an exact limiting measure for the excess variance.

Put $H=\ln M(\beta)>0$, $L=\ln2$ and $h=L/2$. For $T\subseteq[0,W)$ and $0\le v\le h$ use

~~~math
   Y_A=\#\left\{\sum_{i\in J}\beta^i:J\subseteq A\right\},\qquad
   F_v(T)=\sum_{A\subseteq T}(e^{2v}/2)^{|A|}Y_A .
~~~

The inner law $`\pi_{v,T}`$ of $A$ is proportional to the summand. All results for a finite word also apply to its reductions preserving the binary equality partition.

## Cutting a word at a fixed unit

Let $`d_0`$ be the number of conjugates of $\beta$ of modulus one. There is $`C_\beta\ge1`$ such that, for any cut into consecutive intervals with $`A_1,A_2`$ the two parts of $A$ and $`|A|\le k`$,

~~~math
      Y_A\le Y_{A_1}Y_{A_2}\le B_\beta(k)Y_A,\qquad
      B_\beta(k)=C_\beta(1+k)^{d_0}.                                  \tag{1}
~~~

Indeed at a cut before position $n$ write a reading as $x+\beta^n y$. For each fixed total, compare to one representation $`x_0+\beta^n y_0`$. At an embedding with $`|\sigma(\beta)|=r`$, the algebraic integer $`y-y_0`$ has modulus at most

* $1/(r-1)$ when $r>1$, by using $`\beta^{-n}(x_0-x)`$,
* $1/(1-r)$ when $`r<1`$, by summing the possible differences on the right,
* $k$ when $r=1$.

Cover the real intervals and one disk per complex pair by cells of diameter less than one. There are at most $`B_\beta(k)`$ product cells after fixing the constant. Each contains at most one difference by the nonzero integer norm. Given the difference, both readings are fixed. This proves (1). Summation gives the same two inequalities for $`F_v`$ on the two parts of $T$.

## The middle coefficient

For $`|T|=k=2m`$ put

~~~math
    Z(T)=\binom km^{-1}\sum_{A\subseteq T,\ |A|=m}Y_A,\qquad
    X(T)=\frac1k\ln\frac{2^m}{Z(T)},\qquad
    x_v(T)=L+v-\frac1k\ln F_v(T).
~~~

Uniformly for every such $T$,

~~~math
          \boxed{\displaystyle
             kX(T)=\max_{0\le v\le h} k x_v(T)+O_\beta(\ln(k+1)).}    \tag{2}
~~~

Under $`\pi_{v,T}`$ the odds of including one site given the others lie between $e^{2v}/2$ and $e^{2v}$, since adding a site multiplies a count by a number in $[1,2]$. Thus the mean inner size goes from at most $m$ to at least $m$ as $v$ goes from zero to $h$. Choose $v$ giving mean $m$. This maximizes $`x_v`$ by differentiating the log sum. We claim that at this choice,

~~~math
            \pi_{v,T}\{|A|=m\}\ \ge\ (k+1)^{-3} B_\beta(k)^{-2}.      \tag{3}
~~~

Take independent draws $A,B$ from the inner law. Each of $`\Pr(|A|\le m)`$ and $`\Pr(|B|\ge m)`$ is at least $1/(k+1)$ by the integer size and its mean. On that joint event, exchange prefixes of $A,B$ in the ordering of $T$ until the first set has size $m$. Its size starts at $`|A|`$, ends at $`|B|`$ and changes by at most one at each step. The product of weights after the exchange is at least $`B_\beta(k)^{-2}`$ times its initial value. This follows by (1) since the four separate factors and the total number of occupied positions are unchanged. The output and the cut recover both inputs, with at most $k+1$ choices of cut. Summing the weights proves (3).

Now the probability in (3) equals $`(e^{2v}/2)^m\binom km Z(T)/F_v(T)`$. Taking logs and using $\ln\binom km=kL+O(\ln(k+1))$ gives (2).

## The fixed-unit limits

Let $U$ be uniform on $k$-sets. For every $q>0$ and density $`0<\rho<1`$ the limits as $W\to\infty$, $k/W\to\rho$ exist and satisfy

~~~math
 \begin{aligned}
   P_{\beta,\rho}(q,v)
        &=\lim\frac1k\ln\mathbb E_U e^{qk x_v(T)},
   \\ P_{\beta,\rho}(q)
        &=\lim\frac1k\ln\mathbb E_U e^{qk X(T)}
           =\max_{0\le v\le h}P_{\beta,\rho}(q,v).
 \end{aligned}                                                        \tag{4}
~~~

Use even $k$ in the second line. For the first line let

~~~math
                 B(W,k)=\sum_{|T|=k}F_v(T)^{-q}.
~~~

Concatenation and the left inequality of (1) give $B(W+W',k+k')\ge B(W,k)B(W',k')$. The quantity $W^{-1}\ln B(W,k)$ is bounded in absolute value since $`1\le F_v(T)\le3^k`$. Form the upper concave envelope on $[0,1]$ by taking the supremum of all finite convex combinations of these values at a given mean density. Continuity in the interior gives the upper bound by the envelope at $\rho$.

For the lower bound take any such finite combination at $\rho$ with weights $`w_i`$ and pairs $`(W_i,k_i)`$. For fixed $`0<\epsilon<1`$ concatenate $`\lfloor (1-\epsilon)W w_i/W_i\rfloor`$ copies of each. The remaining positions have required density tending to $\rho$, so filling them costs at most $`O_q(\epsilon W)+o(W)`$ in log weight. Let $\epsilon$ decrease to zero and take the supremum. This proves convergence for $B$ and hence the first line of (4) by Stirling's formula. The normalized log moments are uniformly Lipschitz in $v$ since $`|\partial_v x_v|\le1`$. Thus convergence is uniform there. In (2) a mesh of spacing $1/k$ changes $`kx_v`$ by at most one. Taking moments and summing over the mesh gives the second line of (4), with the reverse bound by any one mesh point.

For a random outer size use the **unnormalized** sum, with $\lambda>0$,

~~~math
  \mathcal Z_W(\lambda;v,q)=
       \sum_{T\subseteq[0,W)}\frac{(\lambda H)^{|T|}}{F_v(T)^q},
 \qquad
  Q_\beta(\lambda;v,q)=\lim_{W\to\infty}\frac{\ln\mathcal Z_W}{WH}.
                                                                        \tag{5}
~~~

The limit exists at every fixed unit by superadditivity of $`\ln\mathcal Z_W`$ under concatenation and the upper bound $(1+\lambda H)^W$ for the sum.

## The pressure with random outer size

For any sequence of these units with $H\to0$,

~~~math
 \boxed{\displaystyle
    \lim Q_\beta(\lambda;v,q)=
       \max_{0\le f\le1}\{\lambda a_v(f)-qf\},\qquad
       a_v(f)=(1+e^{2v}2^{-f})^{-q}.}                                \tag{6}
~~~

The same formula holds directly for $`(WH)^{-1}\ln\mathcal Z_W`$ if $M=WH\to\infty$ and $d\ln(6W)=o(M)$, where $d$ is the degree. We prove this latter version first. It implies (6) by choosing the widths arbitrarily large at each fixed unit, making the errors in (5) tend to zero.

For the lower bound interpolate between $`\ln Y_A\le L|A|`$ and the [embedding estimate](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) $`\ln Y_A\le M+o(M)`$. For every $0\le f\le1$ this gives

~~~math
    F_v(T)\le e^{fM+o(M)}(1+e^{2v}2^{-f})^{|T|}.
~~~

Summation gives the lower bound $`-qf+H^{-1}\ln(1+\lambda H a_v(f))-o(1)`$.

For the upper bound fix $C>e\lambda+1$. The contribution from $`|T|>CM`$ is at most $\exp((e\lambda-C)M)$ by inserting $`e^{|T|-CM}`$. For all remaining $T$, except for total weight $\exp(-\omega(M))$ with $\omega(M)/M\to\infty$, a deterministic list $\mathcal F\subset[0,1]^W$ of size $\exp(o(M))$ gives, simultaneously for all $A\subseteq T$,

~~~math
      \ln Y_A\ge L|A|+
       \min_{f\in\mathcal F}\left(H\sum_i f_i-L\sum_{i\in A}f_i\right)-o(M).
                                                                        \tag{7}
~~~

Here are the details of the change of law in the [simultaneous list proof](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#a-list-that-works-simultaneously-on-the-inner-samples). Use independent retention of odds $H$ as reference law $\pi$ for $A$. On any collection with $`|A|\le CM`$ and $\pi$-mass at least $e^{-BM}$, conditioning costs at most $BM$ in relative entropy. The [deletion estimate](../2026-12-20/fractional-moments-of-balanced-signings-on-a-random-set.md#a-deletion-estimate-for-laws-on-sets) and the [short description inequality](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#what-needs-to-be-proved) therefore give the mean estimate in that proof, with the costs bounded by $`O_C(M)`$. Fixing the seed and successively covering a fixed fraction of the remaining mass works for $\pi$ as there. Taking $B$ to infinity and the tolerance to zero sufficiently slowly leaves a collection of bad $A$ of $\pi$-mass $\exp(-\omega(M))$. The weight of all $T$ containing any such $A$ is at most

~~~math
 (1+\lambda H)^W\sum_{A\ {\rm bad}}(\lambda H)^{|A|}
   \le (1+\lambda H)^W(1+H)^W\max(1,\lambda)^{CM}
                  \pi\{A\ {\rm bad}\}.
~~~

This proves (7).

On a good $T$ choose independent inner probabilities $`p_i`$ and write $S(p)=-p\ln p-(1-p)\ln(1-p)$. Bounding the log sum by expected log weight plus entropy and using (7) gives

~~~math
 \ln F_v(T)\ge
   \max_p\min_{f\in\mathop{\rm conv}\mathcal F}
       \left\{H\sum_i f_i+\sum_{i\in T}(S(p_i)+(2v-L f_i)p_i)\right\}-o(M).
~~~

Indeed the expected maximum deviation of the selected sums of $`f_i`$ from their means is $o(M)$ by Hoeffding and the list size. The compact convex minimax theorem interchanges the optimizations. Maximizing each $`p_i`$ gives

~~~math
  \ln F_v(T)\ge
    \min_f\left\{H\sum_i f_i+
                 \sum_{i\in T}\ln(1+e^{2v}2^{-f_i})\right\}-o(M).
~~~

The minimum can use a deterministic list of size $\exp(o(M))$ again. Approximate a convex combination by $b$ independent list entries averaged together. Its expected sum of absolute errors with weights $`H+\mathbf1_T(i)`$ is at most $`(M+|T|)/\sqrt b`$. The logarithmic term is Lipschitz. Take all averages with $b\to\infty$ slowly enough that $`b\ln|\mathcal F|=o(M)`$. Summing the inverse powers over this list and all $T$ gives, up to factors $\exp(o(M))$, the upper bound

~~~math
       \max_f\prod_{i=0}^{W-1} e^{-qH f_i}
                           \big(1+\lambda H a_v(f_i)\big).
~~~

Use $\ln(1+y)\le y$ to finish (6).

## A jump at six

Specialize (5) to $v=h$, $q=1$, so $`F_h(T)=\sum_{A\subseteq T}Y_A`$. Now $`a_h(f)=1/(1+2^{1-f})`$ is convex on $[0,1]$, since its second derivative has the sign of $`1-2a_h(f)`$. Thus (6) gives

~~~math
           \boxed{\displaystyle
              \lim Q_\beta(\lambda;h,1)=\max(\lambda/3,\lambda/2-1).}    \tag{8}
~~~

Let the law of $T$ be proportional to $`(\lambda H)^{|T|}/F_h(T)`$ and write $`K=|T|`$. For $t=\ln\lambda$ define

~~~math
     R_{\beta,W}(t)=\frac{\mathop{\rm Var} K}{\mathbb E K}.
~~~

Along any sequence with $H\to0$, $M\to\infty$ and $d\ln(6W)=o(M)$, the signed measures on the line satisfy

~~~math
     \boxed{\displaystyle
          (R_{\beta,W}(t)-1)\,dt
                \ \longrightarrow\ \ln(3/2)\,\delta_{\ln 6}.}          \tag{9}
~~~

Convergence is against continuous compactly supported functions and on every bounded interval whose endpoints differ from $\ln6$. In particular, for any $`0<a<6<b`$,

~~~math
       \lim_{H\to0}\liminf_{W\to\infty}
          \max_{a\le\lambda\le b} R_{\beta,W}(\ln\lambda)=+\infty .    \tag{10}
~~~

The outer limit in (10) is along any sequence of nontorsion units with $H\to0$. Thus a constant bound in place of this divergence, even for arbitrarily large widths at each sufficiently small fixed unit, would prove the positive gap. Establishing such a bound is open.

Indeed $`M^{-1}\ln\mathcal Z_W`$ is convex in $t$, with derivative $\mathbb E K/M$. Squeezing derivatives between secants of (8) gives

~~~math
      \frac{\mathbb E K}{\lambda M}\longrightarrow
        \begin{cases}
          1/3 &\lambda<6,
          \\ 1/2 &\lambda>6 .
        \end{cases}
~~~

On a finite word we have the exact identity

~~~math
    \int_{\ln a}^{\ln b}(R_{\beta,W}(t)-1)\,dt
       =\ln\frac{\mathbb E_b K/b}{\mathbb E_a K/a}
~~~

for any $`0<a<b`$, by differentiating $\ln\mathbb E K$. This proves the interval assertion. Since $`R_{\beta,W}`$ is nonnegative, its integral on each compact interval stays bounded by enlarging the interval a little. Approximation by step functions proves (9). Shrinking the interval around $\ln6$ forces the supremum on every fixed neighborhood to diverge. If (10) failed we could choose a sequence of units and arbitrarily large widths at each satisfying the degree condition and violating that divergence.

There is a direct counting interpretation of the mass $\ln(3/2)$. At each missing site $i$, the factor $`F_h(T+i)/F_h(T)`$ lies in $[2,3]$, where $`T+i=T\cup\{i\}`$. Summing over insertions gives

~~~math
   \frac{\mathbb E K}{\lambda M}
        =\frac1W\mathbb E\sum_{i\notin T}\frac{F_h(T)}{F_h(T+i)},
      \qquad
   \frac1{3+\lambda H}\le\frac{\mathbb E K}{\lambda M}
                        \le\frac1{2+\lambda H}.
~~~

Thus (9) exhausts the entire available increase in the log of this normalized mean. For each fixed $`\lambda<6`$ the factor at a uniformly random missing site tends to three in probability. For $\lambda>6$ it tends to two. Indeed $K/W\to0$ in probability by the upper bound, and a bounded variable with mean approaching an endpoint concentrates there.

## A variance test with the outer size fixed

For $`|T|=k`$ write $`\nu_{q,v}`$ for the law proportional to $`e^{qk x_v(T)}`$ against $U$. Write $`m_v(T)`$ and $`s_v^2(T)`$ for the mean and variance of $`|A|`$ under $`\pi_{v,T}`$. Define

~~~math
   V_W(v)=\frac1k\left(q\mathop{\rm Var}_{\nu_{q,v}}m_v(T)
                              -\mathbb E_{\nu_{q,v}} s_v^2(T)\right).
~~~

Let $`q_*<q\le1`$, $`q_*`$ being the positive root of $(2/3)^q=1-qh$. Use the [critical factor and its two profiles](the-two-maximizers-at-the-critical-width.md#the-transition-and-uniqueness) at $`\alpha=\alpha_c(q)`$. Write $`v_*>0`$ for the parameter of the nonzero profile. Put $c=\alpha h$ and define for probability measures $\mu$ on $[0,1]$

~~~math
    J(v)=q(L+v)+\max_\mu
                 \left\{\ln\int a_v(f)\,d\mu-qc\int f\,d\mu\right\}.
~~~

This is exactly the objective of that note maximized at fixed $v$, by $y=hf-v$ and $g(y)=L-\ln(1+e^{-2y})$. Thus $`J(0)=J(v_*)=0`$ and $`\Delta=-J(v_*/2)>0`$. Then along any sequence of units with $H\to0$,

~~~math
      \boxed{\displaystyle
        \liminf_{H\to0}\ \liminf_{\substack{W\to\infty,\ k/W\to H/c\\ k\ {\rm even}}}
           \max_{0\le v\le v_*}V_W(v)\ \ge\ \frac{2\Delta}{qv_*^2}>0.} \tag{11}
~~~

In particular concavity in $v$ of $`P_{\beta,H/c}(q,v)`$ at every sufficiently small fixed unit would suffice for the gap. This concavity remains unproved.

To see the connection to (6), first put $\rho=H/c$ at each small fixed unit. For every fixed $\lambda>0$, retaining the $`k`$th layer of (5) and using (4) gives

~~~math
   P_{\beta,\rho}(q,v)
       \le q(L+v)+cQ_\beta(\lambda;v,q)
                    -\ln(\lambda H)-S(\rho)/\rho .
~~~

As $H\to0$ the last two terms sum to $-\ln(\lambda c)-1+o(1)$. Choose a maximizer $\mu$ in $J(v)$ and set $`A=\int a_v\,d\mu`$, $\lambda=1/(cA)$. Perturbing $\mu$ toward any point mass gives

~~~math
        (a_v(f)-A)/A\le qc\left(f-\int f\,d\mu\right).
~~~

Therefore $`\max_f(\lambda a_v(f)-q f)=1/c-q\int f\,d\mu`$, with equality on the support of $\mu$. Using (6) proves

~~~math
              \limsup_{H\to0}P_{\beta,H/c}(q,v)\le J(v).
~~~

At zero we have $`x_0\ge0`$. At $`v_*`$ take the maximizing two-point profile with population and tilted masses $z,r$ at its upper point. On the event that the first $\lfloor zW\rfloor$ sites contain the nearest integer to $rk$ sampled positions, the [prefix argument](the-two-maximizers-at-the-critical-width.md#the-pressure-at-a-moving-width) applies directly to $`F_{v_*}(T)`$. Indeed with $R$ this prefix,

~~~math
   F_{v_*}(T)\le
     e^{zWH+o(k)}(1+e^{2v_*})^{|T\setminus R|}
                      (1+e^{2v_*-L})^{|T\cap R|},
~~~

by bounding each $`Y_A`$ by $`Y_R 2^{|A\setminus R|}`$. The event costs $kD(r\Vert z)+o(k)$ in negative log probability when $k/W\to0$. These estimates hold on a diagonal taking $W$ arbitrarily large at each unit with $WH/k\to c$ and $d\ln(6W)=o(k)$. We may choose this diagonal to approach (4) at each fixed unit. Thus the lower limit at $`v_*`$ is at least $`J(v_*)=0`$ by the two-point tilting identity. Consequently in the small-measure limit the midpoint value falls below the chord by at least $\Delta$.

Finally the finite function $`p_W(v)=k^{-1}\ln\mathbb E_U e^{qk x_v}`$ has

~~~math
                      p_W''(v)=4q V_W(v)
~~~

by differentiating the two finite sums. Any twice differentiable function on $`[0,v_*]`$ with second derivative at most $B$ lies at the midpoint at least at its chord minus $`Bv_*^2/8`$, by subtracting $Bv^2/2$. Use (4) at the three arguments and then the preceding bounds to obtain (11).
