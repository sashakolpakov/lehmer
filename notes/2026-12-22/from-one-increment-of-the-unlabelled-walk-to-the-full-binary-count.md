# From one increment of the unlabelled walk to the full binary count

Let $p$ be an $n$-bit prime and $x$ of order at least $n$. Use bits for all entropies, including the log count

~~~math
        S_2=\log_2\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|.
~~~

Let $`Z_j`$ be the sum of $j$ independent uniform draws from $1,x,\ldots,x^{n-1}$, with repetitions and **no labels revealed**. Write $`\mu_j`$ for its law and $`V_j`$ for its entropy. Define

~~~math
          K=\min\{j\ge1:V_j\le j\},\qquad
          g=V_{K+1}-V_K,\qquad A=1+Kg .
~~~

The increments are nonnegative and nonincreasing by data processing. Thus $K$ exists, $`\log_2 n\le K\le n`$ and $g\le1$. The [Abel comparison (10)](hiding-the-positions-of-an-ordinary-subset-sum-at-the-abel-transition.md#a-single-increment-with-no-labels) gives $K=b\ln2+O(bW)$ and $g=O(W)$ for small variance $W$. Here we work directly with the walk.

## Bounds

For all sufficiently large $n$ we have

~~~math
  \boxed{\displaystyle cK\le S_2\le K+C A\ln(en/A).}                \tag{1}
~~~

When $K/n$ is sufficiently small, the lower bound improves to

~~~math
                         S_2\ge K-O(1).                             \tag{2}
~~~

For instance if $K/n\to0$ and $g\ln(n/K)\to0$, then $`S_2\sim K`$. The bounds are uniform over the prime and the multiplier. Small $K/n$ still permits both sides of (1) to be sublinear. The [remaining one-step bound](hiding-the-positions-of-an-ordinary-subset-sum-at-the-abel-transition.md#a-single-increment-with-no-labels) asks for $g$ bounded below when $K/n$ is small.

The same increment gives one [explicit unit vector](#one-vector-for-all-the-translations) in the prime cycle whose squared displacement by **each** of the original powers is $O(g+1/K)$. Its squared displacement under multiplication by $x$ is $O(K/n)$.

## Replacing a Poisson digit by one bit

Take a direction $v$ and independent noise of law $P$ in a finite abelian group. Denote the information about a Bernoulli digit of mean $t$ in the noisy sum by $`I_t(v;P)`$. Write

~~~math
 d^2(P,Q)=\sum_y(\sqrt{P(y)}-\sqrt{Q(y)})^2,\qquad
 R(v;P)=\sum_y\frac{(P(y-v)-P(y))^2}{2(P(y-v)+P(y))}.
~~~

Write $`P_v=P(\cdot-v)`$. Then $`d^2(P,P_v)/2\le R(v;P)\le d^2(P,P_v)`$ by factoring differences of squares. The [rare bit inequality (3)](hiding-the-positions-of-an-ordinary-subset-sum-at-the-abel-transition.md#a-convolution-inequality-for-a-rare-bit) with the second noise zero gives $`I_t(v;P)\le C h_2(t)R(v;P)`$ for $t\le1/2$, with $`h_2`$ binary entropy. Also $`I_{1/2}\ge R/(2\ln2)`$.

There is an absolute $`q_0>0`$ such that for $`0<q\le q_0`$, a Poisson variable $D$ of mean $q$, an independent Bernoulli variable $B$ of mean $2q$ and independent noise $Y$ of law $P$ satisfy

~~~math
               \mathsf H(Y+vD)\le\mathsf H(Y+vB).                   \tag{3}
~~~

To see this, first truncate $D$ by conditioning on $D\le j$. Write $`L_j`$ for the information on the digit from the noisy sum in this law. Then $`L_1=I_{q/(1+q)}(v;P)`$. For $j\ge2$ separate the event that the digit equals $j$, of probability $`t_j\le q^j/j!`$. To bound the information about this flag, generate a digit $l$ conditioned on $`D<j`$ independently of the flag, and use it on flag zero. Revealing $l$ can only increase the information on the flag, and leaves a binary test with direction $(j-l)v$. By translation invariance and the triangle inequality for $d$,

~~~math
   R((j-l)v;P)\le 2j^2 R(v;P),\qquad
   L_j\le L_{j-1}+C j^2 h_2(t_j) R(v;P).
~~~

Summing and taking the limit on the finite output alphabet costs at most $Cq^2\ln(1/q)R(v;P)$ beyond $`L_1`$, by $`h_2(t)\le t\log_2(e/t)`$. On the other hand $`I_t`$ is concave in $t$, being the entropy of a mixture minus a constant. Its chord from $t=q/(1+q)$ to $1/2$ gives

~~~math
               I_{2q}-I_{q/(1+q)}\ge c q R(v;P)
~~~

for small $q$, by the upper estimate at $q/(1+q)$ and lower estimate at $1/2$. This proves (3).

Let $`P_\lambda`$ now denote the law of $`Z_T`$ with independent Poisson count $T$ of mean $\lambda$. Equivalently each of the $n$ positions has an independent Poisson digit of mean $\lambda/n$. Take $\lambda=2K$ when $`2K/n\le q_0`$. Conditioning on $T$ gives

~~~math
       \mathsf H(P_{2K})\ge \Pr(T\ge K-1)V_{K-1}\ge K-O(1)
~~~

by the definition of $K$ and Chebyshev's inequality. Apply (3) independently at each site, keeping the other digits as noise. The final law is supported on the binary sums, proving (2). When $`2K/n>q_0`$ take $`\lambda=q_0 n`$ instead. With probability tending to one $`T\ge\lfloor q_0 n/4\rfloor`$, where the latter count is below $K$. This gives $`S_2\gg n`$, finishing the lower bound of (1).

## Averaging the score over the powers

Take $\lambda=16K$. For this proof write $`P=P_\lambda`$, $`y_i=x^i`$ and $`r_i=R(y_i;P)`$. We have

~~~math
            \mathsf H(P)\le K+O(Kg+\ln(2K)),\qquad
                  \frac1n\sum_i r_i\ll g+1/K .                     \tag{4}
~~~

Indeed $`V_j\le K+jg`$ for every $j$, and revealing $T$ costs $O(\ln(2K))$ by the geometric maximum entropy bound at fixed mean. For the second estimate, let $`p_j`$ be the probabilities of $T$, and compare the joint laws of the count and sum before and after appending $`y_i`$, updating the count too. Discarding the count decreases $d^2$ by Cauchy–Schwarz. Insert the intermediate law using the new count distribution and the old conditional laws $`\mu_j`$. Then

~~~math
 d^2(P,\tau_{y_i}P)\le
    2\sum_{j\ge0}(\sqrt{p_j}-\sqrt{p_{j-1}})^2
      +2\sum_{j\ge0}p_j d^2((\mu_j)_{y_i},\mu_{j+1}),              \tag{5}
~~~

where $`p_{-1}=0`$ and $`\tau_{y_i}P`$ in (5) denotes translation of $P$. The first sum without its factor two is $\mathbb E(1-\sqrt{T/\lambda})^2\le1/\lambda$. For $j\ge K$, the second squared distance averaged over $i$ is bounded by $`(\ln2)(V_{j+1}-V_j)\le(\ln2)g`$. Indeed $d^2$ is at most relative entropy in nats by $-\ln u\ge1-u$ applied to the square root of the likelihood ratio, and the average divergence gives the information on the appended summand. For $`j<K`$ use $d^2\le2$ and $`\Pr(T<K)=O(1/K)`$. This proves (4).

For $g$ sufficiently small and $n$ large, we also have $`r_i\le1/2`$ at every site. Generate $P$ by drawing a Poisson number $L$ of positions of mean $2\lambda$ and using fair bits there. Revealing all these labels only increases the information of a fresh fair bit. Write $`H_j`$ for the mean entropy given the $j$ positions. The [long side bound (5)](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#every-position-has-a-long-side) gives

~~~math
 \frac{r_i}{2\ln2}\le I_{1/2}(y_i;P)
      \le\Pr(L<\lambda)+\frac2\lambda\mathbb E H_{L+1}
      \le O(1/K)+\frac2\lambda(\mathsf H(P)+1).
~~~

The last inequality uses $`H_{j+1}\le H_j+1`$ and conditioning on the labels. Now use (4).

## Doubling the count

Keep $g$ small. For $m\ge1$ let $`r_i(m)`$ be the score against $m$ independent copies of $P$ added together, with law $`P_{m\lambda}`$. By the [reciprocal prediction inequality (1)](../2026-12-19/a-discrete-stam-inequality-for-one-bit-prediction.md#adding-independent-noises),

~~~math
     r_i(m)\le\frac{r_i}{m-(m-1)r_i}\le 2r_i/m,\qquad
                \frac1n\sum_i r_i(m)\ll A/(mK).
~~~

Apply the [insertion estimate (4)](hiding-the-positions-of-an-ordinary-subset-sum-at-the-abel-transition.md#inserting-sites-in-order-of-distance) with this law for both the independent noise and the inserted Poisson digits. Since $`\mathsf H(P_{m\lambda})\le m\mathsf H(P)\ll mK`$, we obtain a bound at **every** doubling,

~~~math
      \mathsf H(P_{2m\lambda})-\mathsf H(P_{m\lambda})\ll A .          \tag{6}
~~~

To pass to the whole binary support use the [binomial smoothing proof (7)–(8)](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#bounding-the-whole-support-from-one-increment). For any noise law $Q$ and integer $a\ge1$, adding $a$ fair bits per site costs at most $`a\sum_i I_{1/2}(y_i;Q)`$ in entropy. With these binomial digits the information on any independent binary input vector is at most $n/(a\ln2)$ by the single-coordinate divergence bound there. Taking one representative per binary sum with equal probability and conditioning on the noises gives

~~~math
     S_2\le\mathsf H(Q)+a\sum_i R(y_i;Q)+n/(a\ln2).
~~~

Take $m$ the least power of two at least $`\max\{1,(n/A)^2\}`$, $`Q=P_{m\lambda}`$ and $a=\lceil\sqrt{mK/A}\rceil$. The two extra terms are $O(A)$, since $n\sqrt{A/(mK)}\le A\sqrt{A/K}$ and $A\le K+1$. Summing (6) from (4) proves the upper bound of (1), using $\ln(2K)\ll A\ln(en/A)$.

For completeness the upper bound also holds for $g$ bounded below by a fixed positive constant. If $r$ is the largest number of positions having distinct binary sums, the [rotation inequality (3)](the-abel-gain-of-signed-pairs-and-the-variance-of-the-ordinary-transition.md#the-prime-cycle) gives $`H_{2K}\ge 2K-4K^2/r`$. On the other hand

~~~math
                  H_{2K}\le\log_2(2K+1)+V_K .
~~~

Drop the position labels and then disclose the binomial number of ones. Use concavity of $`V_j`$ and the fact that given the count, the sum has the corresponding unlabelled law. It follows that $r\ll K$. The [binary shattering bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support) gives $`S_2\ll r\ln(en/r)\ll K\ln(en/K)`$, as required since $A\asymp K$ in this case.

## One vector for all the translations

Let $\nu$ be the law of

~~~math
                \sum_{j=-n}^{2n-1} D_j x^j,\qquad
             D_j\text{ independent Poisson of mean }16K/n .
~~~

Put $f(y)=\sqrt{\nu(y)}$, so $`\|f\|_2=1`$ in counting measure. Write $`\tau_v f(y)=f(y-v)`$ and $Uf(y)=f(x^{-1}y)$. Then

~~~math
 \boxed{\displaystyle
 \mathsf H(\nu)\ll K,\qquad
 \max_{0\le i\lt n}\|\tau_{x^i} f-f\|_2^2\ll g+1/K,\qquad
                     \|Uf-f\|_2^2\ll K/n .}                         \tag{7}
~~~

Indeed $\nu$ is the convolution of three scaled copies of $P$, giving the entropy estimate by (4). The average squared displacement under the original powers for the vector $\sqrt P$ is $O(g+1/K)$ by (5). Choose one index $j$ no worse than this average. For **every** $i$ in the indicated interval the $n$ sites starting at $i-j$ are available in the enlarged interval. Their law is $P$ scaled by $x^{i-j}$, carrying the good shift $x^j$ to $x^i$. Convolution with the remaining sites decreases the squared distance. Finally multiplication by $x$ moves the window by one. Couple the two words to agree on their intersection. The probability of any contribution on the two unmatched sites is at most $32K/n$, and $d^2$ is at most twice the total variation distance.

Thus each translation in the original interval is tested on the **same** explicit vector. The vector has small entropy relative to $n$ when $K=o(n)$. Its component on the constant unit vector then tends to zero. Indeed for any $t>0$ the set $`\{y:\nu(y)\ge 2^{-t}\}`$ has size at most $2^t$ and omitted mass at most $\mathsf H(\nu)/t$. Cauchy–Schwarz on the two pieces bounds the component by $\sqrt{2^t/p}+\sqrt{\mathsf H(\nu)/t}$. Take $t=n/2$.

In particular, a uniform lower bound on the maximum translation displacement in (7) when $K/n$ is small would suffice for ordinary exponential growth. The estimates construct the candidate almost invariant vector under failure. They leave open whether such small displacements can occur.

## A single Abel value with no extra term

The walk also gives a positive polynomial using just the coefficients up to $K$. Put

~~~math
        P(z)=\frac{1}{V_K}\sum_{j=1}^K(V_j-V_{j-1})z^j,
           \qquad D=1-P(e^{-1/K}).
~~~

Then **uniform exponential growth is equivalent to $D\ge c$** for an absolute $c>0$ at every sufficiently large input. One can restrict the test to multipliers of order greater than $p^{1/3}$. Neither $K/n$ nor a second evaluation point is needed in the inequality. We obtain unconditionally

~~~math
 \boxed{\displaystyle
          D\gg \frac{1}{\ln(en/K)}\gg\frac{1}{\ln\ln n}.}            \tag{8}
~~~

More precisely along any sequence with $D\to0$,

~~~math
          \liminf D\ln(n/S_2)\ge \tfrac12\ln2 .                     \tag{9}
~~~

In particular (9) and the all-prime estimate used below give

~~~math
                    \liminf_{n\to\infty} D\ln\ln n\ge(\ln2)/6
~~~

along every sequence of eligible inputs. Indeed on any subsequence with bounded product we have $D\to0$ and $`\ln(n/S_2)\le 3\ln\ln n+O(1)`$ by the bound on $r$ below. The logarithm in (8) is still unbounded. The open step is to separate $P(e^{-1/K})$ from one by a fixed amount.

### The Tauberian direction

The coefficients of $P$ are probabilities. Let $J$ have these probabilities, so $`\Pr(J>j)=1-V_j/V_K`$ for $0\le j\le K$. For $z=e^{-1/K}$,

~~~math
     D=(1-z)\sum_{j=0}^{K-1}z^j(1-V_j/V_K),\qquad
     1-\frac{V_{\lfloor tK\rfloor}}{V_K}\le
                    \frac{D}{1-e^{-t}}\quad (0\lt t<1).                 \tag{10}
~~~

The identity is summation by parts. The inequality follows since $1-e^{-J/K}\ge1-e^{-t}$ on $J>tK$. In particular small $D$ forces almost all the entropy at every fixed positive fraction of the crossing count. It also gives $g\ll D$, since all increments through $K$ are at least $g$ and $`\sum_{j=1}^K(1-z^j)\gg K`$.

We have $`K-1<V_K\le K`$. Counting unordered samples with repetition gives, for $j\ge1$,

~~~math
                 V_j\le\log_2\binom{n+j-1}{j}
                         \le j\log_2(e(n+j)/j).                     \tag{11}
~~~

Write $L=\ln(en/K)$. For $`1\le j\le c_0 K/L`$ this last expression is at most $K/3$ if $`c_0`$ is a sufficiently small absolute constant. Indeed the bound increases in $j$ and at $`c_0 K/L`$ its ratio to $K$ is at most $`c_0(L+\ln(2L/c_0))/(L\ln2)`$. Include $j=0$ and sum in (10) to get $D\gg 1/L$.

To obtain the last bound in (8), the [all-prime bound on distinct sums](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime) gives $r/n\gg(\ln\ln n/\ln n)^3$ for the largest number $r$ of positions with distinct binary sums. The argument following (6) gives $r\ll K$ without any restriction on $g$. In particular $K/L\to\infty$.

If $D\to0$ then $L\to\infty$. For $j=\lfloor u K/L\rfloor$ and fixed $`0<u\le\ln2`$, (11) gives $`\limsup V_j/V_K\le u/\ln2`$. Restrict (10) to these indices, where $z^j=1-o(1)$. Integrating the resulting step functions and using Fatou gives

~~~math
       \liminf LD\ge\int_0^{\ln2}(1-u/\ln2)\,du=(\ln2)/2 .
~~~

By (1), $`cK\le S_2\ll K L`$, since $A\le K+1$. Thus $`\ln(n/S_2)=L+O(\ln(2L))`$, proving (9). In particular uniform growth implies a fixed margin for $D$.

### The Abelian direction

Suppose uniform growth fails. Use the [long reductions of order greater than the cube root](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth) of units of degree $d$ and log measure $H\to0$, with $d\ln(20n)=o(nH)$ and $Q=nH/\ln2\to\infty$. For every fixed $t>0$ the [sparse sum theorem (2)](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#statement) with replacement gives

~~~math
                            V_{\lfloor tQ\rfloor}/Q\longrightarrow1 .
~~~

Indeed all equalities at the unit are preserved and reflected upon reduction. A nonzero difference of two such sums has absolute norm at most $`e^{nH}(2n)^d<p`$ eventually by bounding each conjugate, since $\lfloor tQ\rfloor\le n$. The quoted theorem uses nats, hence the division by $\ln2$ in $Q$.

Bracketing $K$ between the counts at $1-\epsilon$ and $1+\epsilon$ times $Q$ gives $K/Q\to1$, since $`V_j/j`$ is nonincreasing. Monotonicity gives $`V_{\lfloor tK\rfloor}/V_K\to1`$ for each fixed $`0<t<1`$. Finally

~~~math
               D\le 1-e^{-t}+1-V_{\lfloor tK\rfloor}/V_K .
~~~

Let the input tend along the sequence and then let $t$ decrease to zero. This proves $D\to0$, completing the equivalence. The step that uses long reductions is the selection of a sequence under failure. The quantitative bounds (1)–(10) hold directly for the walk at the given prime.
