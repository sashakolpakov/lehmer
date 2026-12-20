# One step of growth forces uniform digits after adaptive revelations

Consider the binary subset sums $A$ of a list $x_1,\ldots,x_n$ in an abelian group. Write

~~~math
             g_m=\ln\frac{|(m+1)A|}{|mA|}\qquad(m\ge2).
~~~

For each sum in $mA$ choose the digit vector $`u\in\{0,\ldots,m\}^n`$ representing it with largest $w\cdot u$, for an arbitrary real $w$ with rationally independent entries. Use the same objective at every cap. Denote the set of representatives by $R_m$. Choose $U$ uniformly in $R_m$, so the **sum** is uniform.

Fix $1\le a\le m/2$, set $`I=\{a,\ldots,m-a\}`$, $s=|I|$, and take an integer $K$ such that no representative has more than $K$ entries in $I$. One can always take

~~~math
                    K=\left\lfloor\frac{\ln|aA|}{\ln(a+1)}\right\rfloor .
~~~

Indeed the entire digit box with digits from zero through $a$ on those entries is injective by the [linear representative argument (4)](an-individual-upper-bound-by-deleting-one-bit-vector.md#representatives-that-survive-deletion). A collision would allow moving $u$ in both directions along a nonzero integer relation, improving the objective in one direction.

## The finite inequality

Read the entries of $U$ one by one. At each step the choice of the next unread position may depend on **all earlier positions and their values**. For the value $Z_i$ read on step $i$ let

~~~math
       p_i(j)=\Pr(Z_i=j\mid\mathcal F_{i-1}),\qquad
       q_i=\min_{j\in I}p_i(j),\qquad
       \mu_i=\sum_{j\in I}p_i(j),
~~~

where $\mathcal F_{i-1}$ is the history through the preceding step. Put $G=K\ln(1+1/s)$.

**Theorem.** Uniformly over all objectives and all such policies,

~~~math
       \boxed{\displaystyle
             0\le K-s\sum_{i=1}^n\mathbb E q_i
                        \le (K+s+1)(1-\exp(g_m-G)).}                  \tag{1}
~~~

The left side is the sum of two nonnegative losses,

~~~math
        K-\mathbb E\#\{i:Z_i\in I\}
                          +\sum_i\mathbb E(\mu_i-s q_i).              \tag{2}
~~~

The second counts the mass left over after extracting the largest uniform component on $I$ from each conditional law. Even a **single missing value** in the interval costs the full conditional probability $\mu_i$ at that history. The [unconditional deletion estimate (6)](an-individual-upper-bound-by-deleting-one-bit-vector.md#many-coordinates-with-independent-large-digits) controls the first loss. To control both, we choose the deletion probabilities as the output is produced.

## A deletion depending on earlier outputs

Start with one unit of mass at each $v\in R_{m+1}$. Reveal the output $u$ in the order prescribed by the policy on the output history, subtracting zero or one from each input digit. At a given step use a probability $f(j)$ of subtracting one at input digit $j$. We allow this function to depend on the earlier output, and require $f(0)=0$, $f(m+1)=1$. All outputs lie in $R_m$, because a better representative could be lifted by adding the deleted bit vector.

For fixed output $u$, the history at every stage is now fixed. Sum over all possible deleted bit vectors, including those whose input was absent from $R_{m+1}$. The total mass arriving at $u$ is at most

~~~math
                \prod_{i=1}^n\big(1+f_i(Z_i+1)-f_i(Z_i)\big),         \tag{3}
~~~

where the values and functions follow this path. Indeed for each coordinate the two incoming weights are $1-f_i(Z_i)$ and $f_i(Z_i+1)$. Taking the expectation of (3) at $U$ gives an upper bound for $\exp(g_m)$. It suffices to prove the claim for deterministic policies, since one can fix any independent random seed before starting.

At each history choose a least likely value $j_i\in I$ attaining $q_i$, breaking ties by the least index. On impossible histories choose arbitrarily. Write $T_i$ for the number of outputs in $I$ through step $i$, and $H_i$ for the number equal to their respective $j_l$ through step $i$. Put $T_0=H_0=0$. Choose the increments of $f_i$ from

~~~math
    \begin{aligned}
       \theta_i&=\frac{s+1}{s+1+K+sH_{i-1}-T_{i-1}},
       \\ f_i(j+1)-f_i(j)&=(1-\theta_i)\frac{1_{j\in I}}s
                                      +\theta_i 1_{j=j_i}.
    \end{aligned}                                                     \tag{4}
~~~

Along every possible path $T_{i-1}\le K$, so $0<\theta_i\le1$ and these increments define a valid probability function starting at zero. Use any valid function on an impossible history.

The product in (3) through step $i$ is exactly

~~~math
          (1+1/s)^{T_i}
                  \frac{s+1+K+sH_i-T_i}{s+1+K}.                       \tag{5}
~~~

For an output outside $I$ both factors stay unchanged. For an output inside $I$, after dividing the new factor in (3) by $1+1/s$, the multiplier is

~~~math
              1+\frac{s 1_{Z_i=j_i}-1}{s+1+K+sH_{i-1}-T_{i-1}} .
~~~

This proves (5) by induction. For fixed $H_i$ the expression in (5) is nondecreasing in the integer $T_i\le K$. Indeed increasing $T_i$ by one multiplies the first factor by $1+1/s$ and subtracts one from a numerator at least $s+1$. We may therefore replace $T_n$ by $K$. Since $\mathbb E H_n=\sum_i\mathbb E q_i$, the expected final product is at most

~~~math
                e^G\left(1-\frac{K-s\sum_i\mathbb E q_i}{K+s+1}\right).
~~~

This proves (1). The compensation in (4) makes the final estimate linear in the number of least likely values observed. No independence of the revealed digits is required.

## What near equality requires at an individual step

Now suppose that $p$ is an $n$-bit prime and the list is in $\mathbb F_p$. Let $m\to\infty$ with $\ln m=o(n)$ and write

~~~math
       D=\frac{\ln p}{\ln m},\qquad B=\frac Dm=O(1),\qquad
       a=\lfloor m/\ln m\rfloor,\qquad
       K=\lfloor\ln p/\ln(a+1)\rfloor .
~~~

If $g_m\ge(1-\delta)B$ for $0\le\delta\le1$, (1) gives

~~~math
             K-s\sum_i\mathbb E q_i
                \ll D\left(\delta+\frac{\ln\ln m}{\ln m}\right) .     \tag{6}
~~~

Indeed $K/D\to1$ since $D\to\infty$, and $K\le D(1+O((\ln\ln m)/\ln m))$ by discarding the floor. For the upper estimate of $G$ we may discard the floor. Then $G\le B(1+O((\ln\ln m)/\ln m))$ and $1-e^{g_m-G}\le G-g_m$. The implied constant in (6) can depend on the bound for $B$.

Consequently when $g_m/B\to1$, at all but $o(D)$ of the observed interior digits in expectation the history predicts every value in $I$ with conditional probability at least $(1-o(1))/s$ **given that the digit lies in $I$**. Indeed for each $\eta>0$ the expected number of interior digits with $s q_i<(1-\eta)\mu_i$ is at most the right side of (6) divided by $\eta$. One may let $\eta$ tend to zero slowly. In particular the entire interval must be possible at almost every interior step.

Equivalently one can sample the representative in this adaptive order, first deciding from the history whether to use a fresh uniform digit of $I$ with probability $s q_i$. Otherwise use the residual law, with masses proportional to $p_i(j)-q_i1_{j\in I}$. A zero residual never needs to be sampled. The expected number of fresh uniform choices is $K-o(D)$. The positions may depend on past outcomes. This gives no independence assertion after conditioning on all the chosen positions.

## A test using integer relations

Let $\Lambda$ be the kernel of the list and fix a representative $u$. At a coordinate $i$ with $u_i\in I$, consider nonzero $v\in\Lambda$ such that

~~~math
       w\cdot v>0,\qquad |v_i|\le m-a,\qquad
       0\le u_l+v_l\le m\quad(l\ne i).
~~~

Define $k_i(u)$ as the minimum size of the support of such a $v$, or infinity if none exists. Necessarily $v_i\ne0$ by maximality of $u$. If all other positions of that support are read before $i$, at least one symbol of $I$ is impossible there. Indeed some $j\in I$ satisfies $0\le j+v_i\le m$. For any completion with digit $j$, adding $v$ would improve the score.

Choose one witness of minimum size when it exists, then use a uniform random permutation independent of $U$. For each fixed $u,i$ the chance that $i$ is last on the chosen support is $1/k_i(u)$. The corresponding $q$ is zero. By (1)–(2), averaging first over $U$ and the permutation gives

~~~math
          \boxed{\displaystyle
           \mathbb E\sum_{i:U_i\in I}\frac1{k_i(U)}
                \le (K+s+1)(1-e^{g_m-G}) .}                           \tag{7}
~~~

Use $1/\infty=0$. The same bound holds for the expected number of interior digits blocked by **any** previously read support in one prescribed adaptive order. In (7) the cost of a witness depends on how many positions it uses. Its coefficients may be large.

## Consequence of a maximal Abel average

For the first $n$ powers of a multiplier of order at least $n$ in the prime field, suppose a sequence with $b\to\infty$, $\ln b=o(n)$ and $n/(b\ln b)=O(1)$ satisfies

~~~math
       \frac{\ln b}{n\ln2}\sum_{j\ge1}(j/b)e^{-j/b}g_j\to1 .
~~~

Then $h=0$ by the [sharp Abel maximum](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime). By the [same-scale converse (1)](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#a-converse-at-the-original-scale), uniformly on every fixed interval $c b\le m\le C b$ with $0<c<C$,

~~~math
       g_m\ge\min_{\varnothing\ne Y\subseteq mA}
                     \ln\frac{|Y+A|}{|Y|}\ge (1-o(1))\frac{\ln p}{m\ln m}.
~~~

The [individual upper bound (2)](an-individual-upper-bound-by-deleting-one-bit-vector.md#a-bound-from-any-earlier-count) gives the reverse inequality up to the same relative error. Thus **every** whole-set increment on the interval has the predicted asymptotic, including any chosen exceptional indices. The upper and lower bounds on $g_m$ here hold even without $n/(b\ln b)=O(1)$. With that assumption the adaptive conclusions (6)–(7) apply on the entire interval.

For example take $b=n/\ln n$. If the uniform exponential bound for binary sums fails, at every sufficiently large bit length one can choose a maximizing input, with the above conclusions along that sequence. It would therefore suffice to find, at some $m$ between $b/2$ and $2b$ on each input, an objective and a reading policy forcing a loss of order $D$ in (2) with a fixed positive constant. Establishing such a loss remains open.
