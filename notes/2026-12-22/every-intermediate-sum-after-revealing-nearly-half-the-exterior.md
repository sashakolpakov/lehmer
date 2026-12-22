# Every intermediate sum after revealing nearly half the exterior

For a binary sum close to equality in the [peak split](the-sharp-abel-bound-for-splitting-ordinary-binary-sums.md#two-statistics-using-the-same-subsets), sample a word uniformly inside one largest fiber. Reveal a random set of slightly fewer than half its digits. We ask how much information about the **intermediate sum** of a block is supplied by each additional digit in the block.

There is a common set of sites of nearly full size on which the answer is nearly one bit for **every** block, through a range of block sizes quadratic in the reciprocal relative deficit. The blocks can be arbitrary subsets. In particular one can take an interval between any two cuts in the surviving sites. The intermediate sum still needs many bits to specify, even given the exterior information and almost half the block itself.

## The finite estimate

Use any list in an abelian group. Fix a set $V$ of $2m$ positions. Write $N(A)$ for the maximum size of any binary sum fiber on $A$. Take $U$ uniform of size $m$ in $V$, and use bits for entropy. Put

~~~math
 g=m-\log_2 N(V)+\mathbb E\big[\log_2 N(U)+\log_2 N(V\setminus U)\big].
~~~

When $V$ is itself a uniform sample, $\mathbb E g=\Gamma/\ln 2$ in the [block fluctuation bound](block-count-fluctuations-at-the-critical-peak-split.md#a-finite-inequality-on-any-list). Work throughout with any one largest fiber on $V$ and $X$ uniform in that fiber.

Take $1\le K\le m$, $z\ge1$ and $`0<\delta<1/4`$. There is a set $`V_0\subseteq V`$ with

~~~math
        \boxed{\quad |V\setminus V_0|
               \le C e^{Cz^2}\frac{\sqrt K}{\delta}\,g .\quad}       \tag{1}
~~~

For every $`I\subseteq V_0`$ of size $k$ satisfying $`C_0 z^2\le k\le K`$, put

~~~math
 \begin{gathered}
    b=\lfloor k/2\rfloor,\quad h=\lfloor z\sqrt k\rfloor,\quad
    a=b-h,\quad c=b+h,\qquad
    \ell=\left\lfloor (1/2-64 z/\sqrt k)(2m-k)\right\rfloor .
 \end{gathered}
~~~

The constants are absolute, with $`C_0`$ sufficiently large. Write $`Z_I`$ for the reading on $I$ in the word $X$. Independently of $X$, choose $L$ uniformly of size $\ell$ from $V\setminus I$ and an independent uniform ordering $\pi$ of $I$. Write $`R_j`$ for the first $j$ sites in the ordering, and

~~~math
            A_j=(L,\pi,X_L,X_{R_j}).
~~~

Then at **every** step $`a\le j<c`$,

~~~math
  \boxed{\qquad
   \mathsf I(X_{\pi(j+1)};Z_I\mid A_j)\ge 1-\delta .
  \qquad}                                                           \tag{2}
~~~

Thus even the strongest prediction of this bit using $`A_j`$ alone has mean success probability at most $1/2+O(\sqrt{\delta})$, while adding $`Z_I`$ permits mean error at most $\delta/2$. These follow from Pinsker and the binary entropy chord, respectively.

The chain rule gives $`\mathsf H(Z_I\mid A_a)\ge 2h(1-\delta)`$. Moreover, any list of at most $2^h$ possible readings chosen after seeing $`A_a`$ satisfies

~~~math
       \Pr(Z_I\text{ lies in the list})
            \le 4\delta+\frac{2}{h}\log_2(1+2^{-h/2}).               \tag{3}
~~~

The deletion in (1) depends on the distribution in the chosen fiber. It is performed before choosing any block or sampling any digits. All the statements about prediction and lists average over the indicated random experiment for each fixed block.

## Two costs of exposing half the digits

For fixed sets $T\subseteq V$ put $`D(T)=|T|-\mathsf H(X_T)`$. Then

~~~math
       \mathbb E D(U)\le g,\qquad \mathbb E\log_2 N(V\setminus U)\le g .
                                                                        \tag{4}
~~~

Indeed the number of completions of $`X_U`$ is at most $N(V\setminus U)$ and the full word has entropy $`\log_2 N(V)`$. Also $N(V)\le 2^m N(U)$ for every $U$. The key is to use the first bound of (4) with **overlapping exterior observations** for many disjoint blocks.

For each candidate block, let

~~~math
  d_j(I)=1-\mathsf H(X_{\pi(j+1)}\mid A_j),\qquad
  f_j(I)=\mathsf H(X_{\pi(j+1)}\mid Z_I,\pi,X_{R_j}).
~~~

Both numbers are nonnegative. The first increases weakly with $j$ and the second decreases weakly, by conditioning and symmetry of the uniform ordering. The first also increases with the number $\ell$ observed outside. Conditional on $`Z_I`$, the inside and outside words are independent, since the fiber then factors as a product. Consequently the loss in (2) is exactly $`d_j(I)+f_j(I)`$.

Fix any disjoint family $\mathcal B$ of blocks with $`C_0z^2\le k\le m`$ and $`s/2<k\le s`$ for a common $s\le m$. We will prove

~~~math
       \sum_{I\in\mathcal B}
               h\big(d_{c-1}(I)+f_a(I)\big)
                         \le C e^{Cz^2}g ,                            \tag{5}
~~~

where $a,c,h$ use the individual block sizes.

For $`r=|U\cap I|`$, we use the elementary estimates

~~~math
  \Pr(b+2h\le r\le b+3h),\quad
  \Pr(b-3h\le r\le b-2h)
                         \ \ge\ C^{-1} e^{-Cz^2}.                    \tag{6}
~~~

To check both, view $r$ as a fair binomial on $k$ sites conditioned on a total of $m$ successes on $2m$ sites. The probability at a single indicated integer is at least $`c_1 e^{-Cz^2}/\sqrt{k}`$. Indeed on each of the two groups of sizes $k$ and $2m-k\ge k$, the deviation from half is at most $4z\sqrt{k}$. Stirling's inequalities give a lower bound of $`c_2 e^{-Cz^2}`$ divided by the square root of that group's size, since the proportions stay in $[1/4,3/4]$ and the binary entropy loss there is at most a constant times the squared deviation in proportion. The probability of the conditioning total is $O(m^{-1/2})$. Summing proves (6).

First use small $r$. Conditional on $r$, the mean of $`\log_2 N(I\setminus U)`$ dominates

~~~math
             \mathsf H(X_I\mid Z_I,\pi,X_{R_r})
                              =\sum_{j=r}^{k-1} f_j(I).
~~~

Indeed after fixing those digits and the block sum, the remaining digits have prescribed sum. For $r\le b-2h$ the right side is at least $`h f_a(I)`$. The sum of $`\log_2 N(I\setminus U)`$ over the disjoint blocks is at most $`\log_2 N(V\setminus U)`$, by combining maximizing words. This gives the $f$ term of (5) by (4) and (6).

## A single exterior sample for all the blocks

Independently retain each position of $U$ with probability $1-32 z/\sqrt s$ to obtain $E$. By the entropy chain rule, for every $E\subseteq U$,

~~~math
   D(U)\ge
       \sum_{I\in\mathcal B}
        \left(|(U\setminus E)\cap I|-
              \mathsf H(X_{(U\setminus E)\cap I}\mid X_E)\right).   \tag{7}
~~~

The entropies here are for fixed masks. This follows by first exposing $`X_E`$, then bounding the remaining entropy by the sum of conditional block entropies and the number of uncovered digits. Each summand is nonnegative.

For each individual block, with probability at least $C^{-1}e^{-Cz^2}$ we have

~~~math
       b+2h\le r\le b+3h,\qquad
         |E\cap I|\le a,\qquad |E\setminus I|\ge\ell .               \tag{8}
~~~

In fact conditional on any $r$ in that interval the mean inside count is at most

~~~math
        b+3h-16zk/\sqrt s\le b-8h
~~~

since $r\ge k/2$ and $k>s/2$. The mean exterior count is at least

~~~math
    (2m-k)/2-3h-16z(2m-k)/\sqrt s
                         \ge \ell+40 z(2m-k)/\sqrt k
~~~

using $2m-k\ge k$. The variances are at most $k/4$ and $(2m-k)/4$, respectively. Chebyshev and (6) give (8).

Conditional on the three counts, the inner sets $E\cap I\subseteq U\cap I$ are two prefixes in a uniform ordering, independent of the uniform exterior set $E\setminus I$. Thus the expected summand of (7) is the sum of the $`d_j`$ from $`j=|E\cap I|`$ to $r-1$, computed with exterior size $`|E\setminus I|`$. On (8) this dominates $`h d_{c-1}(I)`$ by monotonicity in both parameters. Averaging (7) and applying (4) proves the remaining term of (5).

For each dyadic range $`K/2^{i+1}<k\le K/2^i`$, take a maximal disjoint family violating (2). Each member satisfies $`d_{c-1}+f_a>\delta`$. Since $k/h\le 2\sqrt{k}$, (5) bounds the total number of sites in this family by

~~~math
                    C e^{Cz^2}g\sqrt{K/2^i}/\delta .
~~~

Delete the union over all ranges. Maximality and the convergent geometric sum give (1) and (2). This selection can use the full list and the actual fiber.

## Lists of intermediate sums and common differences

Write $B$ for the $2h$ digits exposed between steps $a$ and $c$ in their sampled order. By (2), $`\mathsf I(B;Z_I\mid A_a)\ge 2h(1-\delta)`$. Let $p$ be the success probability of a list as in (3). Announce success or failure, at a cost at most the binary entropy $`H_2(p)`$. On success the reading has at most $h$ bits of uncertainty, and on failure $B$ has at most $2h$. Hence

~~~math
        2h(1-\delta)
              \le H_2(p)+p h+(1-p)2h .
~~~

Use $`H_2(p)\le ph/2+\log_2(1+2^{-h/2})`$, by comparison with the two probabilities proportional to $1,2^{-h/2}$. This proves (3).

For a set $T$, put $`\Delta(T)=Y_T-Y_T`$ where $`Y_T`$ is its support of binary sums. For every block covered by (2),

~~~math
 \Pr_{L,\pi}\!\left(
   \left|\Delta(I\setminus R_a)\cap
                \Delta(V\setminus(I\cup L))\right|\le 2^h\right)
                \le 4\delta+\frac2h\log_2(1+2^{-h/2}).               \tag{9}
~~~

Indeed given $`A_a`$, subtract one possible reading from each possibility for $`Z_I`$. The differences come from the unrevealed sites on either side since the total is fixed. On the indicated event a list covers every possibility.

In particular if $\Gamma/m\to0$, take $K\to\infty$ with $K\le m$ and $`\sqrt K\,\Gamma/m\to0`$. For any fixed $z\ge1$ one can let $\delta\downarrow0$ slowly so the mean number removed is $o(m)$. This holds even when the largest fiber is chosen adversarially after seeing $V$. For every remaining block with $k\to\infty$, (9) requires at least $2^{\lfloor z\sqrt{k}\rfloor}$ common differences with probability tending to one, after the two partial revelations. Equation (2) also gives the information of the individual digits producing that many possibilities.

Conversely, if at least $u$ sites must be removed to make (2) true, the conditional split cost is at least $c e^{-Cz^2}\delta u/\sqrt K$. The same lower bound holds if there are disjoint blocks violating (2) whose union has size $u$, directly by summing the bound from (5) over the dyadic ranges. A uniform positive fraction of necessary removals at any fixed parameters in the [prime experiment](the-sharp-abel-bound-for-splitting-ordinary-binary-sums.md#the-two-implications-for-powers) would therefore suffice for a uniform margin. Establishing those removals for consecutive powers remains open.

## Complete freedom on shorter blocks

One can prescribe **all** bits on every sufficiently short block. In this version take $1\le K\le m/2$, $`0<\tau,\eta\le1/4`$ and $\tau m\ge 2K$. There is a possibly different $`V_1\subseteq V`$ with

~~~math
         |V\setminus V_1|
                  \le \frac{2K}{\eta}(8/\tau)^K g .                 \tag{10}
~~~

For every $`I\subseteq V_1`$ of size $1\le k\le K$, sample $L$ uniformly from $V\setminus I$ with $`|L|=\lfloor (1/2-\tau)(2m-k)\rfloor`$. With probability at least $1-\eta$ over $L$ and the word $X$ on the largest fiber, **every** assignment on $I$ extends to that same fiber while fixing $`X_L`$.

Indeed thin $U$ at retention $1-\tau$, still using (7). The event $I\subseteq U$ has probability at least $4^{-k}$ by exposing its sites successively. Conditional on that event, the probability $E\cap I=\varnothing$ is $\tau^k$, independently of the exterior count. That count has mean $(m-k)(1-\tau)$, exceeding the specified $`|L|`$ by at least $\tau m-k/2$. Its variance is at most $\tau m$, so Chebyshev gives probability at least $1/2$ of reaching $`|L|`$ when $\tau m\ge4$. For $`2\le\tau m<4`$ one may instead use the one-sided variance bound $`\Pr(W-\mathbb EW\le -v)\le\mathop{\mathrm{Var}}(W)/(\mathop{\mathrm{Var}}(W)+v^2)`$ at $v=3\tau m/4$, which follows by applying Markov to the square after a constant shift. Thus (7) gives for every disjoint family of such blocks

~~~math
        \sum_I \big(k-\mathsf H(X_I\mid L,X_L)\big)
                             \le 2(4/\tau)^K g .
~~~

Failure of complete freedom for fixed $`L,X_L`$ costs at least $`k-\log_2(2^k-1)\ge 2^{-k}`$ bits of deficiency. Remove a maximal disjoint family with failure probability greater than $\eta$ to obtain (10).

Equivalently on success the exterior sumset $`Y_{V\setminus(I\cup L)}`$ contains a translate of $`-Y_I`$, with the translate specified by the total and $`X_L`$. Moreover all $2^k$ sums on every surviving block can be required distinct. Indeed for any disjoint family with $N(I)\ge2$, use the event $I\subseteq V\setminus U$ in the second bound of (4). The family has at most $4^K g$ members. Deleting a maximal one costs at most $K4^K g$ additional sites.

In the limit $\Gamma/m\to0$, one may take any $K\to\infty$ with $K=o(\ln(m/\Gamma))$ and $K=o(m)$, and let $\eta,\tau\to0$ sufficiently slowly. The total deletions are then $o(m)$ in mean. The exterior set available for extensions has just $m+o(m)$ sites. The probability concerns each prescribed block separately, after the common deletion.
