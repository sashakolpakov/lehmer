# One endpoint on a uniform set of fixed size

Let $p$ be an odd prime, $`x\in\mathbb F_p^\times`$, $n\ge2$ and $`F=\{0,\ldots,n-1\}`$. Write $`Y_A`$ for the set of subset sums of the powers on $A$, and set

```math
 S=\ln|Y_F|,\qquad
 r=\max\{|A|:A\subseteq F,\ |Y_A|=2^{|A|}\}.
```

For each $k=0,\ldots,n-1$ take a uniform $k$-element set $A$ in $`\{1,\ldots,n-1\}`$. Let $`c_A(y)`$ be the number of its subsets with sum $y$. Define

```math
       d_k=1-\mathbb E_A\,2^{-k}\sum_y\min(c_A(y),c_A(y+1)).
```

Thus $`d_k`$ is the mean fraction that cannot be matched under the **single step $1$**, without using exponent zero. Define $`j_k`$ to be the mean information in **bits** about a fresh fair bit added to the sum of fair bits on $A$, given the sum with that extra bit included and the mask. More explicitly with $`\mu_A=2^{-k}c_A`$, $`j_k`$ is the average over $A$ of

```math
   \mathsf H_2((\mu_A+\mu_A(\cdot-1))/2)-\mathsf H_2(\mu_A),
```

where $`\mathsf H_2`$ denotes Shannon entropy with base two. Both sequences start at one and are nonincreasing by coupling the masks in a random order and adding independent noise. By the [binary information inequalities](a-common-set-of-positions-for-matching-every-power.md#the-two-entropy-estimates) and Jensen,

```math
                   d_k^2/(2\ln2)\le j_k\le d_k .
```

## The fixed-size estimate

Put $m=k+1$. At every input,

```math
 \boxed{\displaystyle
   1-\frac{2m}{r}\le j_k
       \le\min\left\{1,\frac{S}{m\ln2},
                  \frac{r}{m}\log_2\!\left(\frac{em}{r}\right)
                          \ \text{if }m\ge r\right\}.}                \tag{1}
```

In particular the matched fraction is at most $2m/r$. The step at the other end, $x^{n-1}$ with that position omitted, has the same bounds by reversal. No order or bit length assumptions enter (1).

For the ordinary problem let $`n=\lceil\log_2 p\rceil`$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Uniform exponential growth is equivalent to the existence of an absolute $c\in(0,1)$ such that, for all sufficiently large eligible inputs, with $k=\lfloor cn\rfloor$,

```math
 \boxed{\displaystyle
    \sum_{|A|=k,\ A\subseteq F\setminus\{0\}}
       \sum_{y\bmod p} \min(c_A(y),c_A(y+1))
                     \le 2^{k-1}\binom{n-1}k .}                     \tag{2}
```

Indeed (2) gives $S\ge m/8$. Conversely $S\gg n$ implies $r\gg n$ by $S\le r\ln(en/r)$, and (1) gives (2). Any fixed fraction strictly between zero and one could replace one half. The test uses subsets of a known set, so its counts differ from the [ordered sums with repetition](../2026-12-20/one-forced-endpoint-and-the-entropy-of-all-the-powers.md#a-test-using-only-the-original-list).

There is an unconditional range. The [ordinary power window estimate (2)](../2026-12-20/linear-additive-dimension-in-an-ordinary-power-window.md#one-algebraic-lift-controls-all-choices-of-positions) at width $n$ gives $r\gg n(\ln\ln n/\ln n)^3$. Indeed in its minimum, degrees at least $n$ suffice on their own. For smaller degrees use the log measure bound stated there and positivity at bounded degree. Thus uniformly at all eligible inputs,

~~~math
        1-d_k\ll \frac{k+1}{n}\left(\frac{\ln n}{\ln\ln n}\right)^3.
~~~

In particular (2) holds at $`k=\lfloor c_0 n(\ln\ln n/\ln n)^3\rfloor`$ for some absolute $`c_0>0`$. Below this scale by a factor tending to infinity, almost no subset can be matched on average.

### Extending a uniform mask periodically

For the upper bound in (1) let $U$ be uniform of size $m$ on $F$. The expected entropy in bits of the sum on $U$ is at least $`m j_k`$. Indeed insert the selected bits from right to left. Conditional on $i\in U$, the other $k$ indices minus $i$ taken modulo $n$ are uniform in $`\{1,\ldots,n-1\}`$. Multiply the sum by $x^{-i}$ and add the missing noise at the wrapped offsets. This only decreases information and gives exactly the experiment defining $`j_k`$. Wrapping concerns the positions alone. No identity $x^n=1$ is used. Bound the entropy above by the log support and use the [binary shattering bound](a-common-set-of-positions-for-matching-every-power.md#the-two-entropy-estimates) on $U$ when $m\ge r$.

For the reverse bound take a fixed set $D\subseteq F$ of size $r$ with distinct subset sums. Start with the sites $n+U$ and insert $U\cup D$ in decreasing order, using independent fair bits at all positions, including separate bits at the two copies of each selected offset. The starting entropy is at most $m$ bits. At each insertion $i$ the next $n-1$ positions include all selected offsets of the periodic repetition of $U$ in that window. Conditional on $i\in U$ these give a uniform $k$-set after reindexing. Conditional on $i\notin U$ they give a uniform $m$-set whenever this event is possible. In either case further noise only decreases the information, so the expected increment given insertion is at most $`j_k`$. Indeed for $i\notin D$ insertion just conditions on $i\in U$, and for $i\in D$ both cases are allowed.

The final entropy is at least $r$ by conditioning on all bits outside $D$. Averaging given the mask yields

```math
                r\le m+(r+m-rm/n)j_k .
```

This proves (1). In particular a large matching fraction in **one direction** controls the size of every dissociated subset, even when the order is exactly $n$.

## A rational Abel average and its converse

Extend the sequences by zero from $n$ onwards. For any real $L\ge1$ put $z=1-1/L$ and

```math
      A_L=(1-z)\sum_{k=0}^{n-1}z^k d_k^3,\qquad
      B_L=(1-z)\sum_{k=0}^{n-1}z^k j_k^2.
```

Then with absolute constants,

```math
       \boxed{\displaystyle
          A_L\asymp B_L\asymp \min(1,r/L).}                            \tag{3}
```

In particular $`A_n`$ is a single rational number calculated by finite counts. To see the lower bound use $`j_k\ge1/2`$ for $k+1\le r/4$ together with $`j_0=1`$ for small $r$. The first $\max(1,\lfloor r/4\rfloor)$ weights sum to at least a constant times $\min(1,r/L)$. For the upper bound each sum is at most one. On $`2^a r\le m<2^{a+1} r`$, $a\ge0$, (1) gives $`j_k\ll (1+a)2^{-a}`$. Hence the unweighted sum of either sequence of powers is $O(r)$, using $`d_k^3\ll j_k^{3/2}`$. This proves (3).

One can pass directly back to an individual coefficient without finding $r$. For $`0\le k<n`$,

```math
           d_k^3\ge A_n-(1-(1-1/n)^k)\ge A_n-k/n .                    \tag{4}
```

This follows by splitting the average at $k$ and using monotonicity. Thus a fixed lower bound on $`A_n`$ gives a fixed positive fraction unmatched at a linear index. Conversely such a fraction gives a positive lower bound on $`A_n`$ by summing through that index. By (1) and (3), a uniform positive lower bound on $`A_n`$ would prove exponential growth. The cubic power in $`A_L`$ makes the bound by the dissociated size summable without a logarithmic loss.

## The sharp profile near the minimum

Now take ordinary inputs with $s=S/n\to0$ and $`s/h_n\to1`$, where $`h_n`$ denotes the least positive log Mahler measure of a unit of degree at most $n$. Put $b=S/\ln2$. Then **uniformly** over all $`0\le k<n`$,

```math
      \boxed{\displaystyle j_k=(1+o(1))\min\{1,b/(k+1)\}.}             \tag{5}
```

In addition, whenever $(k+1)/b\to\infty$,

```math
               d_k=(2/\sqrt\pi+o(1))\sqrt{S/(k+1)} .                  \tag{6}
```

These give three different leading terms at the same Abel radius $z=1-1/n$,

```math
 \boxed{\begin{aligned}
      B_n &\sim 2s/\ln2,
      \\ (1-z)\sum_{k=0}^{n-1}z^k d_k^2 &\sim (4/\pi)s\ln(1/s),
      \\ (1-z)\sum_{k=0}^{n-1}z^k d_k &\sim 2\mathop{\mathrm{erf}}(1)\sqrt s .
 \end{aligned}}                                                       \tag{7}
```

Here $`\mathop{\mathrm{erf}}(1)=(2/\sqrt\pi)\int_0^1 e^{-u^2}\,du`$. These conclusions are conditional on the specified input regime.

### Passing from independent retention to a fixed size

For a binomial count $N$ on $n-1$ sites with mean $a=(n-1)/q$ the [endpoint information formula (3)](the-optimal-size-of-a-common-matching-set-near-the-minimum.md#sharp-size-under-random-deletions) gives

```math
          \mathbb E j_N=(1+o(1))\min(1,qs/\ln2).
```

Indeed for $qs\to0$ the relative estimate follows directly by dividing the length increment $(1+o(1))s$ by the retention probability and by $\ln2$. The increment proof applies to real $q\ge1$. When $qs\to0$ the [Gaussian endpoint law (1)](the-sharp-unmatched-fraction-at-an-endpoint.md#matching-one-step-or-a-whole-interval) also gives $`\mathbb E d_N\sim 2\sqrt{qs/\pi}`$.

For $k\ge b/2$ sandwich each coefficient between the corresponding means with $a=(1\pm\epsilon)k$, capping the larger mean at $n-1$. For fixed $`0<\epsilon<1/2`$ the additive error is at most $`\exp(-c_\epsilon k)`$ by monotonicity and binomial concentration, with no error for the capped deterministic count. For example the larger mean gives a lower bound after subtracting $`\Pr(N<k)`$. Since $b\to\infty$, the errors are $o(\min(1,b/k))$ uniformly. Let $\epsilon$ tend to zero. This gives (5) on that range and (6) when $k/b\to\infty$. For smaller $k$ use monotonicity and $`j_{\lceil b/2\rceil}\to1`$.

### Summing at the Abel radius

In $`B_n`$ rescale $m=k+1$ by $b$. Since $b/n\to0$, on compact ranges of $m/b$ the weights $z^k$ approach one, and the tail is bounded by the sum of $(b/m)^2$. The integral of $\min(1,u^{-2})$ on the positive half-line is two, giving the first line of (7).

For the second split at $m=b\sqrt{\ln(1/s)}$. The initial part contributes $o(s\ln(1/s))$. Use (6) uniformly in the rest, where $\sum z^{m-1}/m\sim\ln(1/s)$ because removing the weights changes the sum by at most one. For the last line use the variable $u=m/n$. The bound $`d_k\le\sqrt{2S/m}`$ from (1) gives an integrable majorant after division by $\sqrt{s}$. The limiting integral is

```math
                  \frac2{\sqrt\pi}\int_0^1 e^{-u}u^{-1/2}\,du
                             =2\mathop{\mathrm{erf}}(1).
```

Thus the square of the unmatched fraction carries a logarithmic factor near a hypothetical failure, while the cube in (3) measures the rank proportion up to constants at every input. The remaining lower bound in (2) on the unmatched fraction at a fixed linear index is open.
