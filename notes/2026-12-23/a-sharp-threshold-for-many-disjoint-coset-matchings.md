# A sharp threshold for many disjoint coset matchings

## The experiment and its scale

Use all $N$-bit odd primes $p$ and all multipliers $x$ of order at least $N$ modulo $p$. For $`V=\{0,\ldots,N-1\}`$ put

~~~math
   s_x=\frac1N\ln\#\left\{\sum_{j\in A}x^j:A\subseteq V\right\},
   \qquad s=s_N=\min_{p,x}s_x,\qquad
   \lambda=\lambda_N=\min(1/256,s^{3/4}).
~~~

The parameter $\lambda$ is fixed by the ordinary counts before drawing a permutation. Use the [common binary space version of the permutation test](a-fixed-radius-test-with-one-permutation-for-all-primes-of-a-given-length.md#a-common-binary-space-on-all-the-passing-blocks), changing the dimension to $\lfloor\lambda b\rfloor$.

In detail, reserve $i=\lfloor N/2\rfloor$ and permute the $n=N-1$ other positions uniformly. For each $1\le b\le n$ take $K=\lfloor n/b\rfloor$ disjoint consecutive blocks of size $b$, discarding the remainder. In a block $J$ identify subsets with binary words by increasing site order and put $`S_J(u)=\sum_{j\in J}u_jx^j`$. Seek one pair $(p,x)$ and one binary linear space $`C\subseteq\mathbb F_2^b`$ of dimension $t=\lfloor\lambda b\rfloor$. Its nonzero words must have weights within $b/16$ of $b/2$. At least half the blocks must have the following property for **every** coset $D$ of $C$. At least $(15/16)2^b$ words $u$ admit an injective pairing to words $v$ with

~~~math
                    S_J(u)-S_J(v)=x^i,\qquad u+v\in D.
~~~

The second operation is binary addition. The input and space may be chosen after the permutation, and each block and coset may use its own pairing. Let $`B_N`$ be the least passing $b$, with default $N$, and define $`a_N=\mathbb E\,2^{-B_N}`$. This note uses these symbols for the variable-dimension experiment throughout.

For $M\ge2$ let $`h_M`$ be the least log Mahler measure of a nontorsion algebraic unit of degree at most $M$. This is a minimum by finiteness at bounded degree and measure. Put

~~~math
              h=h_N,\qquad h^+=h_{\lfloor N/\ln^6 N\rfloor},
       \qquad b_0=\frac{nh}{\lambda\ln2},\qquad
              b_+=\left\lceil\frac{Ns+10\ln N}{\lambda\ln2}\right\rceil .
~~~

**Theorem.** As $s\to0$, uniformly at these lengths,

~~~math
 \boxed{\begin{aligned}
    &\Pr\{B_N\le b\}\le
             \exp\{-c N\lambda^{1/4}(1-b/b_0)\}
                       &&(1\le b\le(1-\sqrt s)b_0),
    \\ &\Pr\{B_N>b_+\}=o(1),
    \\ &\frac{h}{\lambda}(1-O(\sqrt s))
            \le\frac{-\ln a_N}{N}
            \le\frac{s}{\lambda}+O\!\left(\frac{\ln N}{N\lambda}\right).
 \end{aligned}}                                                        \tag{1}
~~~

In the other direction, whenever $h^+$ is sufficiently small,

~~~math
                         s\le h^+ + O(\ln^{-5}N).                      \tag{2}
~~~

Thus the two block sizes in (1) are asymptotic when $h^+/h\to1$ and $h\to0$. The probability estimate uses the size of a fiber at its **actual** multiplier. In particular, the proof controls the search over all the prime inputs even when the exponent on the right of the probability bound is $o(N)$.

## Comparing the three ordinary rates

Here and below the [unconditional dimension and measure bounds](../2026-12-20/linear-additive-dimension-in-an-ordinary-power-window.md#one-algebraic-lift-controls-all-choices-of-positions) give

~~~math
           h_N\gg (\ln\ln N/\ln N)^3,\qquad
           m_*(N)\gg N\min(1,h_N),
~~~

where $`m_*(N)`$ is the minimum over the inputs of the maximum size of a dissociated set. Dissociated means that distinct subsets have distinct sums. In particular $`Ns\ge m_*(N)\ln2`$. Fixed powers of $\ln N$ and $1/s$ therefore cost $N^{o(1)}$.

For any sufficiently small $`s_x`$, the [common lift](large-prime-strides-at-the-original-multiplier.md#the-same-prime-and-the-same-length) supplies a nontorsion unit $\beta$ reducing to $x$ with degree at most $N$ and log measure $`H\ll s_x`$. For

~~~math
                   \xi_x=\exp(-c\ln(1/s_x)/s_x)
~~~

each binary fiber at $x$ gives at most $`\exp(N\xi_x)`$ readings at $\beta$. This is the projection estimate in the proof of (5) there. It applies to an arbitrary sublist by padding with zeros. In particular the log support on the full interval at $\beta$ is at most $`N(s_x+\xi_x)`$. It is at least $NH$ by the [binary volume bound](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) for small measure. Taking an input attaining $s$ gives

~~~math
                 h\le s+\exp(-c\ln(1/s)/s).                           \tag{3}
~~~

For (2) take a unit of degree $d\le N/\ln^6 N$ attaining $h^+$. The [degree-one prime estimate at the original bit length](the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide) applies since $d\ln(2d)=o(N)$. The reduction has order at least $N$ for large $N$ and small $h^+$, since each norm of a difference of two powers on this list is nonzero and at most $`2^d\exp(Nh^+)<p`$. At the unit the ordinary count has log at most $Nh^++d\ln(1+2N)$. Indeed the sum at a conjugate $z$ has modulus at most $`N\max(1,|z|)^N`$, and distinct sums differ by at least one in maximum embedding norm by the integer norm bound. Pack disjoint open balls of radius $1/2$ in this norm, counting complex coordinates twice. Reduction cannot increase the count. This proves (2).

## Many allowed supports require large collision probabilities

For a block $J$ let $`P_z(J)`$ be the probability that two independent uniform subsets have equal sums at $z$. If the block passes, averaging the number of permitted edges over the $2^{b-t}$ cosets gives

~~~math
                         P_x(J)\ge(15/16)2^{-t}.                       \tag{4}
~~~

Indeed write $\mu$ for the law of one sum. Each pair with the target difference is permitted in one coset. The average edge count is $`2^{b+t}\sum_y\mu(y)\mu(y-x^i)`$, which is at most $`2^{b+t}P_x(J)`$ by Cauchy–Schwarz. This proves (4). For a lift as above the bound on every fiber gives $`P_x(J)\le e^{N\xi_x}P_\beta(J)`$ by Cauchy–Schwarz within each fiber.

For $`0<p'<1`$ let $`C_\beta(p')`$ be the mean of $`P_\beta(J)`$ when the $n$ positions off $i$ are selected independently at density $p'$. Let $`J_1,\ldots,J_l`$ be any $l$ prescribed disjoint blocks of size $b$ of the random permutation. For every positive integer $M$, with $p'=b/(nM)$ in $(0,1)$, we have

~~~math
          \boxed{\displaystyle
           \mathbb E\prod_{a=1}^l P_\beta(J_a)^M
                       \le (n+1)^l C_\beta(p')^{lM}.}                \tag{5}
~~~

To see this, independently at each position choose one of $l$ colors, with probability $b/n$ each, or leave the position unused. Conditioning on size $b$ in each color gives the specified blocks. The conditioning event has probability at least $(n+1)^{-l}$. Indeed conditional on the preceding colors having the desired sizes, the next count is binomial with integer mean $b$, hence has a mode at $b$.

Independently split every used color into $M$ equally likely subcolors. Collision probability decreases on adding independent summands by contraction in the Euclidean norm of the probabilities. The $M$-th power on a color is therefore at most the product of the collision probabilities on its subcolors. Before conditioning on sizes, assign independent Haar characters $`\chi_v`$ of the additive group $\mathbb Z[\beta]$ to the $lM$ subcolors. Fourier inversion for each collision uses the factors

~~~math
             1-d_{j,v}=\left|\frac{1+\chi_v(\beta^j)}2\right|^2 .
~~~

After averaging the subcolor assignment, each position contributes

~~~math
           1-p'\sum_v d_{j,v}\ \le\ \prod_v(1-p'd_{j,v}).
~~~

Both sides are nonnegative. The right hand side separates over characters, giving $`C_\beta(p')^{lM}`$ after integration. This proves (5).

## The cost of searching over inputs

Fix $`b\le(1-\sqrt s)b_0`$. We can suppose $`b\ge c_0Nh`$ for a sufficiently small absolute $`c_0>0`$. Below this range the [original permutation bound (1)](a-fixed-radius-test-with-one-permutation-for-all-primes-of-a-given-length.md#one-integer-from-a-permutation) already gives $e^{-cN}$, since a pass implies the original weaker test. The [exposure argument (3)](a-fixed-radius-test-with-one-permutation-for-all-primes-of-a-given-length.md#exposing-a-chosen-collection-of-blocks-first) also gives probability at most $e^{-cN}$ for any pass at this size at an input of dissociated dimension greater than $`C_0b`$, for a sufficiently large absolute $`C_0`$. It allows the union over all such inputs.

For all remaining inputs, the [binary Sauer bound](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail) gives

~~~math
         s_x\ll q\ln(1/q),\qquad q=b/n\ll h/\lambda\ll h^{1/4},
~~~

where the last inequality uses (3). Thus $`\xi_x\le h^{10}`$ eventually, uniformly. Take one lift $\beta$ per input and let $\mathcal B$ denote the set of distinct lifts. Its cardinality is $\exp(o(N))$ at most. Indeed all these units have full log support $o(N)$ uniformly, so on the first $o(N)$ positions already two binary words must have the same reading. They give a nonzero signed polynomial of degree $o(N)$ vanishing at that unit, and the number of such polynomials times their maximum degree is $\exp(o(N))$.

We need a sharper estimate for lifts with large collision probability. Set $M=\lceil\lambda^{-3/4}\rceil$ and $p'=q/M$. Under the independent mask two uniform subsets coincide as words with probability $`P_0=(1-p'/2)^n`$. For every realization with distinct words their polynomial difference has at most $N$ complex roots. Hence

~~~math
               \sum_{\beta\in\mathcal B}(C_\beta(p')-P_0)\le N .       \tag{6}
~~~

For each lift $H\ge h$. We claim that

~~~math
    -\ln C_\beta(p')\ge D,\qquad
       D=\min\left\{(1-\sqrt s/10)nh,
                            \ \frac{b\lambda^{1/8}}{3M}\right\}.         \tag{7}
~~~

For $`p_0=H\lambda^{-1/8}`$ we have $`p_0=o(1)`$ since $H\ll q\ln(1/q)$ and $q\ll s^{1/4}$. The [weighted binary atom estimate (1)](weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) on the $n$ positions off $i$ gives

~~~math
          -\ln C_\beta(p_0)\ge (1-C e^{-c\lambda^{-1/8}})nH .
~~~

Indeed the collision probability is at most the largest atom, and the weight ratio there is one. For $`p'\ge p_0`$ this proves (7) by monotonicity. For smaller densities the function $`-\ln C_\beta(1-e^{-u})`$ is concave in $u\ge0$ and zero at zero. The same Fourier factors as in (5) give a polynomial with nonnegative coefficients in $e^{-u}$ before taking the negative logarithm. Log convexity of that sum in $u$ follows by Hölder. The chord to $`-\ln(1-p_0)`$ and $-\ln(1-p')\ge p'$ now give (7), since $`-\ln(1-p_0)\sim p_0`$.

Apply (5) with $l=\lfloor K/2\rfloor$ and put $U=lM$. By (6) and (7),

~~~math
       \sum_{\beta\in\mathcal B} C_\beta(p')^U
          \le 2N e^{-(U-1)D}+|\mathcal B|(2P_0)^U .                  \tag{8}
~~~

Indeed above $`2P_0`$ the sum of the first powers is at most $2N$. The second term is $\exp(-cN)$ at most, since $`U\ln(2P_0)\le U\ln2-lb/2`$, $lb\ge n/6$ and $U=N^{o(1)}$ by the lower bounds for $b,h,s$.

For any one choice of $l$ passing blocks, (4) forces their collision product raised to power $M$ at the corresponding lift to be at least

~~~math
          \exp\{-U(\lambda b\ln2+\ln(16/15)+Nh^{10})\}.
~~~

This event at a lift is independent of which prime input produced the lift in the sense that the test inside this last bound uses only $\beta$ and the blocks. We can therefore sum over distinct lifts. Markov, (5) and (8), allowing all choices of passing blocks, give an upper bound on the probability of a pass in this range of inputs of

~~~math
       2^K(n+1)^l
       \exp\{U(\lambda b\ln2+\ln(16/15)+Nh^{10})\}
       \left(2N e^{-(U-1)D}+e^{-cN}\right).
~~~

Write $`\Delta=1-b/b_0\ge\sqrt s`$. The definition of $D$ gives

~~~math
                       D-\lambda b\ln2\gg\lambda b\Delta .
~~~

For the first entry use $`nh=\lambda b_0\ln2`$ and for the second use $\lambda^{1/8}/M\gg\lambda^{7/8}$. Thus the saving in the first term is at least a constant times $N\lambda^{1/4}\Delta$. The lost $D\le Nh=O(Ns)$ is smaller in order, since $\lambda^{1/4}\Delta\ge s^{11/16}$. Also $UNh^{10}\ll NMh^9=o(Ns)$ by $b\gg Nh$. The other logarithmic losses are $N^{o(1)}$. In the second term $U\lambda b=O(N\lambda^{1/4})=o(N)$, so its exponential saving persists. Summing over all block sizes up to $b$ proves the first line of (1).

## A single space above the threshold

At an input attaining $s$ take $`b=b_+`$, which is below $n$ for small enough $s$ since $`b_+/N\sim s^{1/4}/\ln2`$. For a uniform block off $i$, the [entropy increment bound (3)](every-coset-and-many-targets-with-simultaneous-hasse-readings.md#small-joint-support-and-all-targets) for just the ordinary sum gives

~~~math
             \mathbb E_J\|\mu_J-\tau_{x^i}\mu_J\|_{\rm TV}
                      \ll\sqrt{Ns/b}=o(1).
~~~

Independently take one uniform space of dimension $t$ to use in every block. The [joint quotient estimate (4) and simultaneous comparison (5)](matching-with-a-small-binary-space-of-allowed-changes.md#a-single-random-space-works-for-all-cosets) show that the expected maximum unmatched fraction over cosets in one block is at most

~~~math
                 O(\sqrt{Ns/b})+\sqrt{e^{Ns}2^{-t}}=o(1).
~~~

We used that the number of readings on any block is at most $e^{Ns}$. The weight condition fails with probability at most $2^{t+2}\exp(-2b/256)=o(1)$. The expected fraction of failing blocks tends to zero by Markov on each marginal, so Markov again shows that at least half pass with probability tending to one. Existence of a space follows. This proves the second line of (1).

It gives $`a_N\ge(1-o(1))2^{-b_+}`$. For the other side let $`b_-=\lfloor(1-\sqrt s)b_0\rfloor`$. Since

~~~math
                   b_0\ll Ns^{1/4}=o(N\lambda^{1/4}),
~~~

the first line of (1) bounds $`\Pr(B_N=b)`$ by $`2^{-2(b_0-b)}`$ for $`b\le b_-`$. Consequently

~~~math
              a_N\le 2^{-b_-}
                   +\sum_{b=1}^{b_-}2^{-b-2(b_0-b)}
                   \le 3\cdot 2^{-b_-}.
~~~

Taking logarithms proves the final line of (1).

## Pointwise binomial means on most scales

Use these $`a_N`$ in the [binomial mean](a-fixed-radius-test-with-one-permutation-for-all-primes-of-a-given-length.md#a-linear-cutoff-and-a-finite-inequality-for-the-mean), explicitly

~~~math
         G_j=\frac{\sum_{N=j}^{2j}(2j-N)\binom{2j}{N-j}a_N}
                    {j\sum_{N=j}^{2j}\binom{2j}{N-j}a_N}.
~~~

**Corollary.** Suppose uniform exponential growth fails. There is a set $\mathcal E$ of positive integers with

~~~math
              |\mathcal E\cap[1,R]|\ll R^{3/4}\ln^2(2R)
~~~

such that uniformly for $`2^r\le j<2^{r+1}`$ as $r\to\infty$ outside $\mathcal E$,

~~~math
    \boxed{\displaystyle
         G_j\sim \tfrac12 s_j^{1/4}
             \ \gg\ \left(\frac{\ln\ln j}{\ln j}\right)^{3/4}.}        \tag{9}
~~~

In the same ranges $`B_j/(j s_j^{1/4})\to1/\ln2`$ in probability, and $`-\ln a_j\sim j s_j^{1/4}`$. Here the exponent $1/4$ comes from the choice of the dimension of the allowed space.

Indeed failure implies $`s_N\to0`$ through all lengths by the [all-length dimension comparison](../2026-12-20/the-abel-limit-of-additive-dimensions-at-finite-primes.md#upper-bounds-at-every-large-bit-length) and the binary Sauer bound. Thus also $`h_N\to0`$ by (3). For large integers $r$ put

~~~math
        H_r=h_{2^{r+2}},\qquad
        d_r=\ln\left(\frac{h_{\lfloor2^r/(r+2)^6\rfloor}}{H_r}\right).
~~~

On $[2^r,2^{r+2}]$ both $`h_N`$ and $h^+$ lie between $`H_r`$ and $`e^{d_r}H_r`$. Moreover

~~~math
                         \sum_{r_0\le r\le R}d_r\ll\ln^2(2R).
~~~

To see this, each $`d_r`$ is bounded by the sum of the logarithmic drops of $`h_{2^v}`$ across at most $C\ln(2R)$ consecutive dyadic steps ending at $r+2$. Each step is used at most $C\ln(2R)$ times, and the total of all drops up to $R+2$ is $O(\ln(2R))$ by the unconditional lower bound on $`h_N`$. Include in $\mathcal E$ the initial indices and those with $`d_r>r^{-3/4}`$. This gives the asserted count. Elsewhere $`d_r=o(H_r^{1/4})`$ since $`H_r\gg(\ln r/r)^3`$.

Combining (2) and (3) now gives $`s_N=H_r(1+o(H_r^{1/4}))`$ uniformly on this doubled range. Here $`\ln^{-5}N=o(H_r^{5/4})`$, and (2) first gives $`s_N\le2H_r`$, so the error in (3) is also negligible. It follows from (1) that

~~~math
                     -\frac{\ln a_N}N=H_r^{1/4}+o(H_r^{1/2}) .        \tag{10}
~~~

The probability statement follows from the first two lines of (1).

Write $`v=H_r^{1/4}`$ and $`p_0=1/(1+e^v)`$. Replacing $`a_N`$ by $e^{-vN}$ in the weights gives the law of $N-j$ under $`\mathrm{Bin}(2j,p_0)`$ restricted to $N-j\le j$, up to normalization. By (10), this replacement changes every weight by a factor between $e^{-o(jv^2)}$ and $e^{o(jv^2)}$. The binomial restriction has probability at least $1/2$. Outside $`|(N-j)/j-2p_0|\le\epsilon v`$, the original binomial probability is at most $2e^{-\epsilon^2 jv^2}$ for every fixed $\epsilon>0$ by the binomial tail bound. Even after the change of weights this tail is $o(v)$, since $jv^2\gg\ln j$. Consequently

~~~math
                      G_j=1-2p_0+o(v)=v/2+o(v).
~~~

This proves (9). It uses the permutation experiment with a dimension determined by the ordinary rate. It does not give a fixed positive margin for the original binomial means. In the failure regime the right side of (9) tends to zero.
