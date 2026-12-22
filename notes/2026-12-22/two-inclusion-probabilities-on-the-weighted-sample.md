# Two inclusion probabilities on the weighted sample

The [mean square bias at one size](the-mean-square-bias-at-one-sample-size.md#a-finite-experiment) has an exact limit on the inputs attaining the inverse moment law. The individual inclusion probabilities concentrate at two explicit values. In addition, most exchanges between the two classes change a binary count by almost the largest possible factor. This gives a sufficient rational cutoff of $1/236$ for the prime cycle test.

## The experiment and the limit

Use the [setting of the half-sample law](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#the-law). Thus $\beta$ runs through nontorsion algebraic units with degree $d$ and log Mahler measure $H\to0$. Take positions $[0,W)$, with $d\ln(6W)=o(WH)$, $WH\to\infty$, $k=2m$ and $WH\sim mL$, where $L=\ln 2$ and $h=L/2$. The conclusions hold also on reductions preserving the binary equality partition. Write

~~~math
      Y_A=\#\left\{\sum_{i\in J}\beta^i:J\subseteq A\right\},
         \qquad
      Z(T)=\binom km^{-1}\sum_{A\subseteq T,\ |A|=m}Y_A.
~~~

Let $`U_k`$ be uniform on the $k$-sets. Draw $T$ from the law $\nu$ proportional to $Z(T)^{-q}$ against $`U_k`$. Given $T$, draw an $m$-set $A\subset T$ under the law $`\pi_T`$ proportional to $`Y_A`$. Put

~~~math
       p_i(T)=\Pr_{\pi_T}(i\in A),\qquad
       V_{k,q}=\mathbb E_\nu\frac1k\sum_{i\in T}(p_i(T)-1/2)^2.
~~~

Let $`q_*`$ be the positive solution of $(2/3)^q=1-qh$. Fix any $`q>q_*`$. Take $r,z$ and $v,w$ from the [unique optimizer](strict-convexity-and-the-unique-prefix-in-the-half-sample-rate.md#why-the-entire-width-is-used) of

~~~math
    \Lambda(q)=\max_{\substack{0\le z\le r\le1
                             \\ v,w\ge0,\ v+w\le h}}
       \left[q\big((r-z)(v+w)-(1-r)\ln\cosh v-r\ln\cosh w\big)
                   -D(r\Vert z)\right],
~~~

where $D$ is binary relative entropy in nats. We have $`0<z<r<1`$, $v,w>0$ and $v+w=h$. Define

~~~math
       u=\frac{1+\tanh v}{2},\qquad a=\frac{1-\tanh w}{2}.
~~~

The minimizing split of the two log hyperbolic cosines has $(1-r)\tanh v=r\tanh w$. Together with $e^{2(v+w)}=2$ this gives

~~~math
            (1-r)u+ra=1/2,\qquad u(1-a)=2a(1-u).                    \tag{1}
~~~

**Theorem.** After revealing only a uniform subsample of $o(k)$ positions of $T$, one can select a subset $R$ of the entire population. Put $C=T\cap R$ and $B=T\setminus R$. In probability over $T$ and the subsample,

~~~math
   \frac{|R|}{W}\to z,\qquad \frac{|C|}{k}\to r,\qquad
     \boxed{\displaystyle
       \frac1k\left(\sum_{i\in C}|p_i(T)-a|
                        +\sum_{i\in B}|p_i(T)-u|\right)\to0.}        \tag{2}
~~~

Consequently,

~~~math
     \boxed{\displaystyle
        V_{2m,q}\longrightarrow r(1-r)(u-a)^2
                    =\frac{r(1-r)}{(3+\sqrt{9-4r(1-r)})^2}.}         \tag{3}
~~~

For the last expression use $\tanh v=2r(u-a)$, $\tanh w=2(1-r)(u-a)$ and $\tanh(v+w)=1/3$. The two classes can also be recovered up to $o(k)$ mistakes by thresholding the $`p_i(T)`$ at $1/2$, since $`a<1/2<u`$. We make no assertion that $R$ itself is an interval.

## Locating the two classes before exchanging positions

Put $g(t)=t-\ln\cosh t$ and $G(t)=e^{qg(t)}$. The normalization and the [deterministic list bound (4)](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#taking-the-average-inside-the-logarithm) give

~~~math
  \begin{aligned}
        X(T)&=k^{-1}\ln(2^m/Z(T)),\qquad
        \ln\mathbb E_{U_k}e^{qkX(T)}=k\Lambda(q)+o(k),
        \\ X(T)&\le\max_{t\in\mathcal L}
              \left(\frac1k\sum_{i\in T}g(t_i)-\bar t\right)+o(1),
            \qquad \bar t=W^{-1}\sum_{i\lt W}t_i .
  \end{aligned}                                                       \tag{4}
~~~

The second bound holds except with probability $\exp(-\omega(k))$ under $`U_k`$, meaning the $`k`$th root tends to zero. It therefore holds with probability tending to one under $\nu$, since $0\le X\le h$. The deterministic list has size $\exp(o(k))$, and each vector takes values in some $[-s,h-s]$ with $0\le s\le h$.

For a probability measure $\mu$ supported on such an interval set

~~~math
              \Phi(\mu)=\ln\int G\,d\mu-q\int t\,d\mu,
            \qquad d\xi_\mu=G\,d\mu\big/\int G\,d\mu.
~~~

Over the union of these classes the unique maximizing measure is

~~~math
            \mu_*=(1-z)\delta_{-v}+z\delta_w,\qquad
            \Phi(\mu_*)=\Lambda(q),\qquad
            \xi_{\mu_*}=(1-r)\delta_{-v}+r\delta_w.                  \tag{5}
~~~

Indeed on each fixed interval the [two-point optimization](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#why-two-proportions-suffice-for-the-upper-bound) gives either a single atom of nonpositive objective or two points with the smaller at the left endpoint. Two strictly negative points can be translated toward zero to improve the objective until the larger reaches zero, since $g'(t)>1$ for $`t<0`$. The translated pair is still admissible in the union of the intervals. For two points straddling zero, maximizing over the tilted mass gives precisely $\Phi$ in the formula for $\Lambda$, and that maximum has the unique proportions and split above. This proves (5). In particular,

~~~math
          \frac{r(1-z)}{z(1-r)}=\frac{G(w)}{G(-v)}
                 =\left(\frac{1-a}{1-u}\right)^q
                 =(1-u/2)^{-q}.                                    \tag{6}
~~~

Choose an integer $\ell\to\infty$ with $\ell=o(k)$ and $`\ln|\mathcal L|=o(\ell)`$. Draw $P$ uniformly among the $\ell$-subsets of $T$. For each vector in (4) replace the average over $T$ by its average over $P$. Choose a maximizing vector by a fixed tie rule and take $`R=\{i:t_i>0\}`$ for this vector. This uses only $P$. Conditional on every $T$, the sampled averages approximate all the averages over $T$ within $o(1)$ with probability tending to one, by the bounded sampling inequality and a union bound. Hence with joint probability tending to one the chosen vector has score at least $X(T)-o(1)$ in (4), using deterministic errors tending to zero.

To check the two proportions in (2), fix any positive tolerance. For a fixed vector of empirical population law $\mu$, weighting the uniform sample by the exponential of $qk$ times its score costs at most $e^{k\Phi(\mu)+o(k)}$ in total mass. More precisely, the same bound times the probability of any event on the draws under independent $G$-weighted sampling bounds the mass of that event. This follows by first sampling with replacement, then requiring distinct positions. The conditioning cost under the uniform law is $\exp(O(k^2/W))=\exp(o(k))$, since $k=o(W)$. The values under the weighted draws have law $`\xi_\mu`$.

The set of admissible population laws is compact by also keeping the interval parameter $s$. By (5) all measures with $\Phi(\mu)$ sufficiently close to $\Lambda(q)$ have $\mu((0,\infty))$ close to $z$ and $`\xi_\mu((0,\infty))`$ close to $r$, since the limiting law has no atom at zero. For these vectors the probability of a deviation of the sample proportion by the fixed tolerance is exponentially small under independent weighted sampling. For the other vectors the total mass already loses a fixed amount in the exponent. On the event of successful approximation by $P$, dominate $e^{qkX(T)}$ by the exponential of the chosen score times $e^{o(k)}$. Summing over the list and dividing by the normalization in (4) makes the probability of either deviation tend to zero. This proves the two proportion statements.

## The exchange identity

Write $`b=|B|`$, $`c=|C|`$ and $f(y)=(1-y/2)^{-q}$. For $i\in B\setminus P$ and $j\in R\setminus T$ put $T'=T-i+j$, denoting replacement of $i$ by $j$. For every $A$ containing $i$,

~~~math
            Y_{A-i+j}\ge Y_{A-i}\ge Y_A/2 .
~~~

The other $m$-sets are unaffected. It follows that

~~~math
           (Z(T')/Z(T))^{-q}\le f(p_i(T)).
~~~

Given $P$, the conditional law of $T$ is proportional to $Z(T)^{-q}$ on all $k$-sets containing $P$, and the set $R$ is fixed. Reversing each exchange therefore gives the exact identity

~~~math
 \mathbb E\sum_{i\in B\setminus P}\sum_{j\in R\setminus T}
             (Z(T-i+j)/Z(T))^{-q}
           =\mathbb E\,|C\setminus P|\,(W-|R|-b).                   \tag{7}
~~~

Here and below the expectations include $P$. Divide by $kW$ and use (2) for the proportions, $\ell=o(k)$ and $k=o(W)$. All terms after normalization are bounded, and $f$ is bounded on $[0,1]$. Thus (6) gives

~~~math
             \liminf\mathbb E\frac1b\sum_{i\in B} f(p_i(T))
                          \ge\frac{r(1-z)}{(1-r)z}=f(u).             \tag{8}
~~~

Averages over empty classes can be set to zero. Such classes occur with probability tending to zero.

## Restrictions on the inner marginals

We give deterministic estimates for sequences of $T,P$ with $c/k\to r$. In this section all probabilities and expectations are under $`\pi_T`$. Put $`X_B=|A\cap B|`$ and

~~~math
             u_T=\mathbb E_{\pi_T}X_B/b,\qquad
             a_T=(m-bu_T)/c,\qquad \Delta=u-u_T.
~~~

The distribution of $`X_B`$ is stochastically dominated by the law with masses proportional to

~~~math
                   \binom bl\binom c{m-l}2^l .
~~~

Indeed, among $m$-sets with $l$ sites in $B$, there are $(b-l)(m-l)$ swaps raising the count. Each resulting set has $(l+1)(c-m+l+1)$ reverse swaps, and a swap increases $`Y_A`$ by at most a factor of two. Thus the ratio of the true mass to the displayed comparison mass is nonincreasing in $l$, proving the domination by a single crossing of the normalized masses. The comparison law concentrates at $l=bu+o(k)$ in probability. Its successive ratio is

~~~math
              \frac{2(b-l)(m-l)}{(l+1)(c-m+l+1)} .
~~~

It decreases, and has limiting value one at $l/k\to(1-r)u$ by (1). At every fixed positive distance in $l/k$ on either side in the support it is bounded strictly away from one in the corresponding direction. Geometric summation starting at half that distance gives the concentration. In particular,

~~~math
       \mathbb E_{\pi_T}(X_B-bu)_+=o(k),\qquad
           \Delta\ge-o(1),\qquad a_T=a+(b/c)\Delta+o(1).            \tag{9}
~~~

Write $`p_{ij}=\Pr_{\pi_T}(i,j\in A)`$ and abbreviate $`p_i=p_i(T)`$. Counting exchanges between any two distinct positions gives

~~~math
             p_i-p_{ij}\le2(p_j-p_{ij}),
          \qquad\text{hence}\quad p_i+p_{ij}\le 2p_j .             \tag{10}
~~~

Also $`1/3\le p_i\le2/3`$ by counting all swaps removing $i$ and using both bounds on the change of $`Y_A`$ at $k=2m$. For $i\in B$ sum (10) over $j\in C$. We have

~~~math
       \sum_{j\in C}p_{ij}
          =\mathbb E_{\pi_T}\mathbf1_{\{i\in A\}}(m-X_B)
          \ge ca p_i-o(k)
~~~

by (9) and $m-bu=ca+o(k)$. Thus uniformly on $B$,

~~~math
            p_i\le u+K\Delta+o(1),\qquad
                    K=\frac{2(1-r)}{r(1+a)}.                       \tag{11}
~~~

The bound (9) alone controls the class mean. Bound (11) controls the possible upward fluctuations when the mean is too small.

## A strict bound on the chord slopes

For the increasing convex function $f$ of (8) put

~~~math
           d_-=\frac{f(u)-f(1/3)}{u-1/3},
                 \qquad d_+=f'(2/3).
~~~

We need

~~~math
                    K(d_+/d_- -1)<1.                              \tag{12}
~~~

We prove this at every fixed $`q>q_*`$. First $r>1/2$. Indeed the [one-variable objective](strict-convexity-and-the-unique-prefix-in-the-half-sample-rate.md#a-single-maximum) has derivative that can only increase and then decrease, allowing either phase to be empty. At $1/2$ its derivative is $p-\ln((1-y)/y)$ where $p=qh$ and $y+py(1-y)=1/2$ with $`0<y<1/2`$. This is positive since $p=\sinh(\ln((1-y)/y))$. Its interior maximum is therefore to the right of $1/2$.

By (1), $u\ge2-\sqrt2$, since at $r=1/2$ equality holds and the equation $(1-r)u+ru/(2-u)=1/2$ requires larger $u$ as $r$ increases. Hence $1+a=1/(1-u/2)\ge\sqrt2$. Write $E=(1+a)^q$ so that $e^p\le E\le(3/2)^q$. Stationarity in the population mass $z$ after maximizing over the tilted mass yields

~~~math
           \frac{E-1}{1+z(E-1)}=p,\qquad
           r=\frac{zE}{1+z(E-1)}
             =\frac{E(E-1-p)}{(E-1)^2}.                             \tag{13}
~~~

Indeed the part of the objective depending on $z$ is $\ln(1+z(E-1))-pz$. At fixed $p$ the last expression for $r$ is increasing in $E$ on this range. Its derivative has numerator $(p-1)E+1+p$ over $(E-1)^3$. For $`p<1`$ use $E\le e^{2p}\le(1+p)/(1-p)$, and for $p\ge1$ the sign is immediate. Substituting $e^p$ gives

~~~math
    \frac r{1-r}\ge
          \frac{e^p-1-p}{p-1+e^{-p}}
       =\frac{\int_0^1(1-s)e^{ps}\,ds}{\int_0^1(1-s)e^{-ps}\,ds}
       \ge e^{2p/3}=2^{q/3}.                                       \tag{14}
~~~

For the last inequality the density $2(1-s)$ has mean $1/3$. After centering, the density at $t$ minus that at $-t$, for positive $t$, is negative up to $1/3$ and nonnegative thereafter. Its integral against $t$ is zero by centering. Multiplying this integrand by the increasing function $\sinh(pt)/t$ gives a nonnegative integral, proving (14).

Now $f'$ is convex, so $`d_-\ge f'((u+1/3)/2)`$ by averaging. Consequently

~~~math
     \frac{d_+}{d_-}
          \le\left(\frac{2-(u+1/3)/2}{4/3}\right)^{q+1}
          \le\left(\frac{5+3\sqrt2}{8}\right)^{q+1}
          \le\frac{29}{25}x^2,\qquad x=2^{q/9},
~~~

since $`(5+3\sqrt2)/8<29/25`$ and $`(29/25)^9<4`$. By (14), $K\le\sqrt2/x^3$. Finally $x^3/\sqrt2+1\ge 3x^2/2$ by the arithmetic–geometric mean inequality on $x^3/(2\sqrt2),x^3/(2\sqrt2),1$. This proves (12).

## Equality forces both classes

By convexity, for every $1/3\le y\le 2/3$,

~~~math
       f(y)\le f(u)+d_-(y-u)+(d_+-d_-)(y-u)_+ .
~~~

Apply this pointwise on $B$ and use (9), (11). We get

~~~math
     \frac1b\sum_{i\in B} f(p_i)
          \le f(u)-\big(d_- - K(d_+-d_-)\big)\Delta+o(1).           \tag{15}
~~~

The coefficient in parentheses is strictly positive by (12). These deterministic estimates, proved along every sequence with $c/k\to r$, apply in probability by the proportion result. The quantities are bounded, so (8), (9) and (15) give $`\mathbb E|\Delta|\to0`$ and equality in the limit in (8). By (11), the positive parts of $`p_i-u`$ on $B$ have mean tending to zero, and the signed mean is $-\Delta$. Thus the mean absolute discrepancy on $B$ tends to zero.

By (9) we now also have $`\mathbb E_{\pi_T}|X_B-bu|=o(k)`$ in probability over $T,P$. For $j\in C$ sum (10) over $i\in B$. Since $`\sum_{i\in B}p_{ij}=\mathbb E_{\pi_T}\mathbf 1_{\{j\in A\}}X_B`$, we get

~~~math
                        2p_j\ge u+up_j-o(1)
~~~

uniformly over $j\in C$ in probability. This gives $`p_j\ge a-o(1)`$ by (1). The mean $`a_T`$ approaches $a$, proving (2) on $C$ as well. Boundedness permits taking expectations for the mean squares, proving (3).

## Almost maximal changes under an exchange

The same experiment gives two further conclusions in probability.

* Draw $i$ uniformly from $B\setminus P$ and $j$ uniformly from $R\setminus T$, independently given $T,P$. Then

~~~math
                     \frac{Z(T-i+j)}{Z(T)}\longrightarrow 1-u/2.
~~~

* Draw $A$ under $`\pi_T`$, then draw $i$ uniformly from $A\cap B$ and $j$ uniformly from $C\setminus A$, independently given $T,P,A$. Then

~~~math
       \boxed{\displaystyle
             \frac{Y_{A-i+j}}{Y_A}\to\frac12,\qquad
             \frac{Y_A}{Y_{A-i}}\to2,\qquad
             \frac{Y_{A-i+j}}{Y_{A-i}}\to1 .}                       \tag{16}
~~~

All the sets sampled from here are nonempty with probability tending to one. In fact the first conclusion follows because the nonnegative gap in (7) between the summand and its upper bound $`f(p_i)`$ has mean tending to zero after summation and division by $kW$, by equality in (8). The number of pairs divided by $kW$ tends to $(1-r)z>0$, and (2) gives $`p_i\to u`$ on this draw.

For the second conclusion reverse the inner swaps in the weighted sum over $A$. Exactly,

~~~math
  \mathbb E_{\pi_T}\!
       \sum_{i\in A\cap B,\ j\in C\setminus A}
             \left(\frac{Y_{A-i+j}}{Y_A}-\frac12\right)
    =\mathbb E_{\pi_T}\!
       \left[(b-X_B)(m-X_B)-\tfrac12 X_B(c-m+X_B)\right].
~~~

After division by $bc$ the right side tends to $(1-u)a-u(1-a)/2=0$ in probability, since $`X_B/b\to u`$ and $`(m-X_B)/c\to a`$ in the joint experiment, with bounded variables. The number of pairs divided by $bc$ tends to $u(1-a)>0$. The summands are nonnegative and bounded. This proves the first assertion of (16), and the other two follow by $`Y_{A-i+j}\ge Y_{A-i}\ge Y_A/2`$.

## A rational cutoff at the first inverse power

At $q=1$ we have $`0.81<r<0.82`$ by the [rational sign check](the-mean-square-bias-at-one-sample-size.md#checking-the-rational-cutoff). Hence $r(1-r)>0.1476$ and $`\sqrt{9-4r(1-r)}<2.9`$. Formula (3) gives

~~~math
                 \lim V_{2m,1}>\frac{0.1476}{5.9^2}>\frac1{236}.
~~~

For the [finite prime experiment](the-mean-square-bias-at-one-sample-size.md#a-finite-experiment) take $`m=\lfloor\log_2 n\rfloor`$, $W=2Dm$, and the maximum over $n$-bit primes and multipliers of order at least $n$. Then

~~~math
        \boxed{\displaystyle
           \liminf_{D\to\infty}\liminf_{n\to\infty}
                  \max_{p,x} V_{2m,1}\le\frac1{236}
                       \quad\Longrightarrow\quad
                    \text{uniform exponential growth}.}           \tag{17}
~~~

One may also restrict this maximum to inputs having a binary collision among the first $\lfloor\sqrt m\rfloor$ powers, using zero for an empty maximum. Indeed if uniform growth fails, follow the two lower limits with $D\to\infty$ and arbitrarily large bit lengths at each fixed $D$. The [attaining reductions](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#attaining-the-bound-if-growth-fails) can be taken at those bit lengths with $WH\sim mL$, $d\ln(6W)=o(m)$ and the [short collision](two-harmonic-means-and-the-bias-of-one-extra-position.md#the-positive-obstruction-beyond-the-endpoint). These inputs satisfy the hypotheses of (3). Thus their limit, strictly above $1/236$, is a lower bound for the two lower limits of the maxima. Under uniform growth the corresponding upper limits are zero by the single-size estimate. The sufficient inequality in (17) remains open.
