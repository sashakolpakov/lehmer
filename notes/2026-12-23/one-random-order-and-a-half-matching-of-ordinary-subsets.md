# One random order and a half matching of ordinary subsets

## A counting question with no size restriction

Let $p$ be prime, $`N=\lceil\log_2 p\rceil`$, and $x$ have order at least $N$ modulo $p$. Randomly order the $N$ positions, with all permutations equally likely. Reserve the first position $i$ and put $a=x^i$.

Read the remaining positions in order. For a block $J$ of positions let $`r_J(y)`$ count its subsets with sum $y$ in the prime cycle. Call $J$ successful if

~~~math
                  \boxed{\displaystyle
       2\sum_{y\bmod p}\min(r_J(y),r_J(y-a))\ge 2^{|J|}.}            \tag{1}
~~~

This pairs at least half the subsets in one copy of the block with distinct subsets in another copy whose sums differ by $a$. Stop a block at the first successful prefix, discard that block and begin again, always with the same $a$. Let $L$ count the completed blocks. There are no signs to choose and the entire experiment uses the first $N$ powers.

**Theorem.** The ordinary subset sums have size at least $e^{cN}$ for some absolute $c>0$ at every sufficiently large eligible input if and only if there are a fixed integer $r\ge1$ and a constant $\delta>0$ such that at every sufficiently large eligible input

~~~math
                       \boxed{\Pr(L\lt r)\ge\delta .}                    \tag{2}
~~~

In fact one can fix the middle target $i=\lfloor N/2\rfloor$ before shuffling the other positions and use $\delta=1/2$ if $r$ is allowed to change. The lower bound (2) is open. The theorem applies without a preliminary restriction to inputs with small support.

One may also just ask whether the positions **before** $i$ fail (1), with $i$ chosen uniformly and independently of a fresh uniform ordering of all $N$ positions. A fixed positive lower bound on this probability is equivalent as well.

## Finite bounds for arbitrary lists

Let $`a_1,\ldots,a_N`$ be any nonzero elements of an abelian group. Let $A$ be their subset sums and $Y$ the sum selected by independent fair bits. Use the same rules with $`a=a_i`$. Write

~~~math
          t=\frac{\log_2|A|}{N},\qquad
          s=\frac{\mathsf H_{\rm bits}(Y)}N,\qquad
          P_r=\Pr(L\lt r).
~~~

For target $i$ and $J$ off $i$ put $`m_i(J)=2^{-|J|}\sum_y\min(r_J(y),r_J(y-a_i))`$. This is one minus the total variation distance between the word law and its translate by $`a_i`$, so it increases under enlargement of $J$ by convolution. Use the [permutation cost](matching-by-moving-the-initial-blocks-of-a-permutation.md#one-cost-for-a-family-of-subsets) of the successful sets,

~~~math
      d_i=\int_0^1\Pr(m_i(J_q)<1/2)\,dq,\qquad
      D=\frac1N\sum_i d_i ,
~~~

where $`J_q`$ retains each other site independently with probability $q$. The marker interpretation gives the stated test with positions before $i$.

Set $\Psi(0)=0$ and $\Psi(u)=v(1+\ln(1/v))$ with $v=\min(1,8u)$ at $u>0$. Then

~~~math
 \boxed{\begin{aligned}
       &\frac{P_r}{r}\le D\le P_r+\frac6{r+1},
       \\ &\frac{D}{8\ln2}\le s\le\Psi(D),
       \\ &s\le t\le j s+2^{-j}\qquad(j=1,2,\ldots).
 \end{aligned}}                                                       \tag{3}
~~~

We will also obtain $`\mathbb E[L+1\mid i]\le6/d_i`$. Hence if $D$ is bounded below then some positive fraction of targets have bounded conditional mean. For a uniform median statement it is important to address possible variation between targets in a geometric progression. We give this argument below.

## From the random ordering to the cost

Fix the target. Insert an independent marker in the permutation of the remaining sites. If $`L<r`$ the prefix before the marker also has fewer than $r$ completed blocks. Moving those blocks to immediately after the marker in order gives a permutation with a failing prefix. Given the number of moved blocks, the map is injective by [greedy parsing after the marker](matching-by-moving-the-initial-blocks-of-a-permutation.md#moving-the-greedy-blocks). There are $r$ possible numbers, hence $`\Pr(L<r\mid i)\le r d_i`$.

For the other direction partition $[0,1]$ into $`m=\lceil2/d_i\rceil`$ equal intervals. Use independent uniform labels to order the sites. Write $`g(q)=\Pr(m_i(J_q)<1/2)`$. By monotonicity

~~~math
                 d_i\le\frac1m+g(1/m).
~~~

We need a lower bound on $g(1/m)$ independent of $`d_i`$. To get it, color each site independently into two disjoint samples of probabilities $u,v$ or neither. Failure of the union implies failure on both samples. Conditional on the first sample, the second is an independent thinning of its complement, so its failure probability is increasing under enlargement of the first sample, while failure of the first is decreasing. The two quantities have nonpositive covariance by conditioning on independent flags one at a time. Hence $g(u+v)\le g(u)g(v)$ if $u+v\le1$. Integrating $g$ on the $m$ consecutive intervals yields

~~~math
                d_i\le\frac{1}{m(1-g(1/m))}.
~~~

This proves $g(1/m)\ge1/2$, also valid when $g(1/m)=1$.

In one interval the positions are sampled independently at probability $1/m$. The probability of $l$ disjoint successful subsets within it is at most $(1-g(1/m))^l\le2^{-l}$ by the disjoint occurrence inequality for increasing events. For completeness here is the short proof in the range we use. At site probability $q\le1/2$, let $`\mathcal A_0,\mathcal A_1`$ be the sections of an increasing event on the last coordinate, with probabilities $`a_0,a_1`$, and similarly for $\mathcal B$. The event of disjoint occurrence has zero section $`\mathcal A_0\square\mathcal B_0`$. Its one section is the union of $`\mathcal A_1\square\mathcal B_0`$ and $`\mathcal A_0\square\mathcal B_1`$, whose intersection contains the zero section. By induction on the number of sites the probability is at most

~~~math
     (1-2q)a_0b_0+q(a_1 b_0+a_0 b_1)
        =\Pr(\mathcal A)\Pr(\mathcal B)-q^2(a_1-a_0)(b_1-b_0)
        \le\Pr(\mathcal A)\Pr(\mathcal B).
~~~

The empty ground set starts the induction. Iteration gives the bound for $l$ events. This is the product-measure [van den Berg–Kesten inequality](https://arxiv.org/abs/1105.3862).

The expected maximum number of disjoint successes within one interval is thus at most $`\sum_{l\ge1}2^{-l}=1`$. At most $m-1$ completed blocks can cross interval boundaries. It follows that $`\mathbb E[L+1\mid i]\le 2m\le6/d_i`$. Now $`d_i\Pr(L\ge r\mid i)\le6/(r+1)`$. Average to finish the first line of (3).

## From the cost to entropy

For $J$ omitting $i$ let $`Z_J`$ be the sum of independent fair bits on $J$ and let $B$ be an independent fair bit. Put

~~~math
        I_i(J)=\mathsf I_{\rm bits}(B;Z_J+B a_i),\qquad
        L_i(q)=\mathbb E I_i(J_q).
~~~

This is the gain in entropy on adding bit $i$. On failure of (1), the conditional laws given the two values of $B$ have total variation distance greater than $1/2$. This distance equals the expected absolute posterior mean of $2B-1$. Its posterior divergence in bits at mean $u$ is

~~~math
    \frac{(1+u)\ln(1+u)+(1-u)\ln(1-u)}{2\ln2}
                         \in [u^2/(2\ln2),u^2].
~~~

Both bounds follow by expanding in even powers with nonnegative coefficients. Thus $`I_i(J)>1/(8\ln2)`$ on failure by Jensen. Integrating $`L_i(q)`$ and summing over $i$ counts the entropy increments in a uniform order, proving the lower bound on $s$.

For the upper bound we claim

~~~math
              L_i(q)\le\min\{1,8d_i/q\}\qquad (0\lt q\le1).              \tag{4}
~~~

If $`q\ge2d_i`$, set $`m=\lfloor q/(2d_i)\rfloor`$. Assign each site off $i$ independently to one of $m$ colors of probability $q/m$ each or leave it blank. Then $`J_q`$ is the union of the color classes. Each class passes (1) with probability at least $1/2$, since $`g(q/m)\le d_i/(q/m)\le1/2`$.

A successful class with sum law $\mu$ can supply an independent fair step of size $`a_i`$ with probability at least $1/2$. In detail put $`w(y)=\min(\mu(y),\mu(y+a_i))`$. With mass $w(y)$ draw uniformly from the pair $`y,y+a_i`$. This uses mass $`(w(y)+w(y-a_i))/2\le\mu(y)`$ at each $y$, so the remaining mass can be sampled separately. The total probability of using a pair is the overlap in (1). Thin this to exactly $1/2$ on success and use no pair on failure. Make these choices independently across classes given their sites.

Disclose the coloring, the pair choices, the base point in each pair and the other sums, leaving the fair steps hidden. These auxiliary data are independent of $B$. Given that $K$ pairs were used, the resulting observation is a function of $`B+\mathop{\mathrm{Bin}}(K,1/2)`$ and the disclosed data. Even observing the integer itself gives at most $1/(K+1)$ bits. Indeed the posterior probability of $B=1$ is the integer divided by $K+1$, and the expected squared posterior sign mean is $1/(K+1)$. This proves

~~~math
          L_i(q)\le\mathbb E\frac1{K+1}
                      =\int_0^1\mathbb E z^K\,dz .
~~~

For $z\in[0,1]$, after averaging the independent pair choices, the integrand is the expectation of a product of $m$ nonnegative decreasing functions of their respective color classes. This is at most the product of their expectations. To see it, condition on the first class. The expectation of the product over the other classes increases when the first class is enlarged, since this removes sites from those remaining. Use the same opposite-monotonicity argument as above and induct on the number of classes. Each factor has expectation at most $1-(1-z)/4$. Consequently

~~~math
           L_i(q)\le\int_0^1 (1-(1-z)/4)^m\,dz
                       \le\frac4{m+1}\le\frac{8d_i}q .
~~~

This proves (4), using the trivial bound of one for smaller $q$. Integrate the minimum to get $`\int_0^1 L_i(q)\,dq\le\Psi(d_i)`$. Summation and concavity give $s\le\Psi(D)$.

## Passing to the number of distinct sums

Choose a random binary vector $U$ by taking one representative of each distinct sum and choosing uniformly among these representatives. Denote the sum map by $S$. Let $W$ be an independent vector with independent entries uniform on the integers from $0$ to $2^j-1$. By decomposing $W$ into binary planes,

~~~math
     Nt\le\mathsf H_{\rm bits}(S(U+W))
          =\mathsf H_{\rm bits}(S(W))+
                   \mathsf I_{\rm bits}(U;S(U+W))
          \le jNs+\mathsf I_{\rm bits}(U;U+W).
~~~

The first inequality conditions on $W$. By entropy subadditivity the last information is bounded by the sum of the single-coordinate informations. In a coordinate the interior outputs $1,\ldots,2^j-1$ reveal nothing about the input bit. With probability $2^{-j}$ an endpoint reveals it exactly. This proves the last line of (3), without independence assumptions on the bits of $U$.

## Fixing just the middle position

For powers $`a_j=x^j`$ number positions from zero. Let $`P_r(i)`$ denote the probability of fewer than $r$ greedy successes with a prescribed target. In fact the following estimates hold at **every** position, with $m=1+\min(i,N-1-i)$.

~~~math
       \boxed{\displaystyle
          \frac{s^2}{64}\le d_i\le 8\ln2\,\frac Nm s,\qquad
          \frac{P_r(i)}r\le d_i,\qquad
          \mathbb E[L+1\mid i]\le\frac6{d_i}.}                       \tag{5}
~~~

For the upper bound on $`d_i`$, restrict to each of the $m$ blocks of length $m$ containing $i$. This can only increase the cost. By invertible scaling the average of the restricted costs is the mean cost for the list of the first $m$ powers. Apply (3) and bound that block's entropy by $Ns$ since the other bits supply independent noise.

For the lower bound take an independent random set $J$ in the interval $[-i,2N-2-i]$ of length $2N-1$, retaining each site with probability $q$. Add its fair sum to an independent ordinary word of length $N$. Compute entropy at each fixed mask before averaging. It is at least $Ns$ by conditioning on the added sum. On the other hand, starting with the sum on $J$ costs at most $(2N-1)q$ bits on average. Add the ordinary bits one at a time. At each step $j$, keep just the mask noise on the translated list

~~~math
                j-i+\big(\{0,\ldots,N-1\}\setminus\{i\}\big).
~~~

Dropping the other independent noise can only increase the information about the new bit. Scaling back by $x^{i-j}$ bounds the mean increment by $`L_i(q)`$. Therefore by (4)

~~~math
                    s\le 2q+8d_i/q .
~~~

Take $q=s/4$ to get $`d_i\ge s^2/64`$. The remaining estimates were proved in the random-order argument.

In particular, with $i=\lfloor N/2\rfloor$,

~~~math
         \boxed{\displaystyle
         \frac{P_r(i)}{16r\ln2}\le s,\qquad
                    \mathbb E[L+1\mid i]\le\frac{384}{s^2}.}         \tag{6}
~~~

Consequently uniform exponential growth is equivalent to **any** of the following statements, with all bounds uniform over the eligible prime cycles for sufficiently large $N$.

* The expected greedy count with the middle target is bounded.
* For one fixed $r$, the middle-target count stops before $r$ with probability at least $1/2$.
* The probability that a uniform prefix before a random marker fails the half matching at the middle target is bounded below by a positive constant.

Indeed a positive lower bound on $t$ gives one on $s$ by fixing $j$ in (3) with $2^{-j}$ smaller than half that bound. Then (5) bounds the expected count at every position, giving the median version by Markov, also for a uniform target. Either lower probability bound at the middle gives a lower bound on $s$ by (5) or (6), hence on $t$. For a uniform target use the first two lines of (3) instead.

All three lower-growth implications are quantitative. What remains open is a bound on this greedy count for the powers in the question.

## Recovering the full support at one target up to logarithms

There is a stronger quantitative upper bound for $t$ at any fixed target position $i$. For every integer $h\ge1$,

~~~math
       \boxed{\displaystyle
          t\le (2h+1)2^{-h}+40h^2d_i .}                              \tag{7}
~~~

In particular $`t\ll d_i\ln^2(e/d_i)`$ and hence $`d_i\gg t/\ln^2(e/t)`$. To see the second assertion, the first gives $`t\ll\sqrt{d_i}`$, so $`\ln(e/d_i)\ll\ln(e/t)`$, and we substitute back. Together with (5) this gives

~~~math
             \mathbb E[L+1\mid i]\ll \frac{\ln^2(e/t)}t
~~~

uniformly in the position, group size and length.

To prove (7), use the nested intervals

~~~math
       F_l=[-li,\ N-1+l(N-1-i)]\cap\mathbb Z,\qquad
                    |F_l|\le(l+1)N .
~~~

For every $`j\in F_l`$ the translate $j-i+[0,N-1]$ lies in $`F_{l+1}`$. Use independent fair bits throughout. Negative powers are allowed since $x$ is invertible.

First build a complete word on $`F_{h-1}`$. For $h-1\le l\le 2h-1$ let $`K_l`$ be the mean entropy, after the mask has been disclosed, of a binary word on $`F_l`$ retained at density $`q_l=2^{h-1-l}`$. For $`l<2h-1`$,

~~~math
                 K_l\le K_{l+1}+16 d_i |F_l| .                        \tag{8}
~~~

Indeed add an independent masked word on $`F_{l+1}`$ at density $`q_l/2`$ to the word on $`F_l`$. Conditional on the masks the result has entropy at least that of the latter word. Starting with the former word, each active site $j$ of the latter costs at most $`L_i(q_l/2)`$ on average by keeping the noise on the translated list off $j$. The mean cost per potential site is at most $`q_l L_i(q_l/2)\le16d_i`$ by (4). This uses independent words even where the two masks overlap. Since $`K_{2h-1}\le2hN2^{-h}`$, iteration gives

~~~math
       K_{h-1}\le 2hN2^{-h}
                  +16Nd_i \sum_{l=h-1}^{2h-2}(l+1).
~~~

Next, for $a=1,\ldots,h-1$ add a complete word on $`F_{h-1-a}`$ with its weights multiplied by $2^a$. Each such site costs at most $`32d_i`$ in entropy. The previous layer supplies a full translated word at scale $2^{a-1}$. Keeping only the corresponding noise off the site, a step of size $2^{a-1}x^j$ costs at most $`L_i(1)\le8d_i`$. A doubled step costs at most four times as much. For any noise $Z$ and independent fair bits $`B_1,B_2`$, the information about the two bits in $`Z+(B_1+B_2)u`$ is at most twice the cost of one step $u$, by adding the bits successively. On the other hand, reveal first the indicator of $`B_1=B_2`$ in the information chain rule. The term conditional on equality has weight $1/2$ and measures exactly the cost of one step $2u$. All other terms are nonnegative. This proves the factor four.

The contribution of these layers is bounded by $`32Nd_i\sum_{l=0}^{h-2}(l+1)`$. Their sum together with the initial word includes $h$ independent binary planes on $`F_0`$, plus independent noise. Its entropy is at least the entropy of the sum with digits uniform on $0,\ldots,2^h-1$ on $`F_0`$. As in the support comparison in (3), this last entropy is at least $N(t-2^{-h})$. Finally

~~~math
          16\sum_{l=h-1}^{2h-2}(l+1)+32\sum_{l=0}^{h-2}(l+1)
                         =40h^2-24h .
~~~

Combining the bounds proves (7).

## A single prescribed sample size

The following is another equivalent open inequality. Choose **one** integer $K\ge2$. For each eligible prime and multiplier fix $i=\lfloor N/2\rfloor$. Among the $(N-1)$ other positions, draw exactly $b=\lfloor N/K\rfloor$ uniformly without replacement. For every sufficiently large eligible input, prove

~~~math
         \boxed{\displaystyle
          \Pr_J\left(2\sum_y\min\{r_J(y),r_J(y-x^i)\}
                                  < 2^b\right)\ge\frac12 .}            \tag{9}
~~~

All that is counted inside the probability is ordinary subsets of the sampled list. This removes the search for blocks and the choice of the target.

Indeed put $`g_j`$ equal to the failure probability at size $j$. It decreases with $j$ by coupling the initial segments of one uniform order. Since $`d_i=N^{-1}\sum_{j=0}^{N-1}g_j`$, (9) gives $`d_i\ge (b+1)/(2N)\ge1/(2K)`$. Equation (5) at the middle gives the explicit conclusion

~~~math
                              |A|\ge e^{N/(32K)} .
~~~

Conversely, uniform growth implies $`d_i\ge c_0>0`$ by (3) and (5). The submultiplicative inequality for $g$ gives $`d_i\le q+g(q)d_i`$ by splitting the integral at $q$. Thus $`g(c_0/4)\ge3/4`$. Choose $`K>8/c_0`$. At density $`c_0/4`$ the probability of sampling fewer than $b$ sites tends to zero by the binomial variance bound. Monotonicity gives $`g_b\ge3/4-o(1)`$, proving the converse.

In particular, if growth fails along a sequence with $t\to0$, then for each fixed $K$ the probability in (9) tends to zero, since $`g_b\le N d_i/(b+1)\le16K(\ln2)t`$. The main missing step is a uniform obstruction to these large matchings on sparse samples.
