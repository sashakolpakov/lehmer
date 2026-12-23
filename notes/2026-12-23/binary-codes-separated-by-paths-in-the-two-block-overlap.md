# Binary codes separated by paths in the two-block overlap

At a prime $p$ put $`n=\lceil\log_2p\rceil`$ and take $x$ of multiplicative order at least $n$. Define

~~~math
    A_t=\sum_{i=0}^{t-1}\{0,x^i\},\qquad S_t=\ln|A_t|,\qquad
    D=(A_n-A_n)\cap x^{-n}(A_n-A_n),\quad k=|D|,\quad b=\ln k .
~~~

Draw the directed graph on $D$ with edge label $y-xz$ from $y$ to $z$ whenever that label is $-1,0$ or $1$. For two binary words $u,v$ of length $l$ let $N(u,v)$ count the initial vertices from which the whole word $u-v$ can be read. Explicitly count solutions in $D$ of

~~~math
          y_i-xy_{i+1}=u_i-v_i\qquad(0\le i\lt l).
~~~

A starting vertex determines the entire path. The count is symmetric since $D=-D$. Write $`K_l`$ for the largest size of a binary code with $N(u,v)=0$ between distinct codewords.

## A test at a fixed multiple of the logarithm of the number of states

**Theorem.** The following statements are equivalent.

1. There is an absolute $c>0$ with $`S_n\ge cn`$ at every sufficiently large prime for all the indicated multipliers.
2. There is an absolute $C>0$ such that, at every sufficiently large prime and all the indicated multipliers with $k\ge 3$ and $l=\lceil C\ln k\rceil\le n/2$, one can choose **$`k`$ binary words** of length $l$ with **no path** for any difference of distinct words.
3. The same holds if the requirement on each pair is weakened to **fewer than $\sqrt k$ starting vertices**.

In fact the forward implication works on **any** symmetric $k$-element set containing zero in the prime cycle. In the reverse implication it suffices to use the single specified $D$. One may replace the exponent $1/2$ in statement 3 by any fixed number strictly between zero and one. The existence of such a $C$ is open.

## An inequality for every distribution of words

For any probability law $\mu$ on binary words of length $l$, draw $U,V$ independently from $\mu$. The bits within a word can be completely dependent. Put

~~~math
  W_l=\min_\mu\mathbb E_\mu N(U,V),\qquad
       I_l=\bigcap_{i=0}^l x^{-i}D .
~~~

For $0\le l\le n$, the following exact bounds hold.

~~~math
 \boxed{\begin{aligned}
       e^{2S_{n-l}-S_{2n-l}}
           &\le W_l\le \frac{|I_l|}{K_l},
       \\ K_l &\ge \max(1,e^{S_l-2b}).
 \end{aligned}}                                                       \tag{1}
~~~

For the first inequality let $t=n-l$. For each draw form

~~~math
                a+x^t\sum_{i\lt l}x^i U_i+x^n c
~~~

with $a,c$ independent and uniform on **distinct values** of $`A_t`$, independently of $U$. The support is in $`A_{2n-l}`$. A second independent draw using $a',V,c'$ agrees with probability at least $`e^{-S_{2n-l}}`$ by Cauchy–Schwarz.

On agreement take $`y_0=-x^{-t}(a-a')`$ and follow the recurrence above. Then $`y_l=c-c'`$. At each cut $i$, looking back gives a signed representation of $`y_i`$ on the preceding $t+i$ powers, and looking forward gives a signed representation on the next $t+l-i$ powers. The representations are relative to that cut. Both lengths are at most $n$, so the path lies entirely in $D$. For each fixed $U,V$ and start, both differences $a-a'$ and $c-c'$ are fixed, giving at most $`|A_t|^2`$ choices of the four outer values. The conditional agreement probability is therefore at most $`N(U,V)e^{-2S_t}`$. This proves the lower bound.

Every diagonal count equals $`|I_l|`$, by parameterizing the zero-label path by its **last** state. Use the uniform law on a largest code to obtain the upper bound on $`W_l`$.

Finally a path forces the difference of the two ordinary readings to lie in $D-x^lD$. Start with one word for each reading and select greedily. Each selection removes at most $k^2$ readings, including itself, proving the lower bound on $`K_l`$. This last argument applies with any symmetric set containing zero.

## Proof of the equivalence

Assume statement 1. For $1\le l\le n$ subadditivity gives $`S_n\le\lceil n/l\rceil S_l`$, so $`S_l\ge cl/2`$. Taking $C\ge6/c$ gives $`K_l\ge k`$ by (1). Statement 2 implies statement 3.

If statement 1 fails take a sequence with $`s=S_n/n\to0`$. By the [common orbit theorem and its gapped count (6)](a-common-orbit-in-the-two-block-overlap-at-every-prime.md#a-gap-that-works-for-every-shift-at-once), $b\to\infty$, $`b\le(1+o(1))S_n`$, and for any fixed $C>0$ at $l=\lceil Cb\rceil$ we have $l=o(n)$ and

~~~math
                 2S_{n-l}-S_{2n-l}\ge b-2ls-o(b)=b-o(b).
~~~

Thus **every** law of the words gives expected path count at least $k^{1-o(1)}$. On $k$ words satisfying statement 3 the uniform law gives at most $1+\sqrt k$, since the diagonal contributes at most one. This contradiction proves the equivalence, including the variant with any fixed exponent below one.

More generally when $ls=o(b)$ the same lower bound $k^{1-o(1)}$ holds. One can even choose a list of $k^{o(1)}$ words such that **every binary word** has a difference with some word in the list readable from at least $`\tfrac12 e^{2S_{n-l}-S_{2n-l}}`$ starting states. Take a maximal list with every off-diagonal count below that threshold. By (1) its size is at most $`2k e^{S_{2n-l}-2S_{n-l}}`$. Each listed word covers itself by the diagonal bound in (1), and maximality covers the others.

## The code size at the leading constant

Suppose along some sequence that $s\sim(9/4)(\ln\ln n/\ln n)^3$. Uniformly at $ls=O(b)$,

~~~math
  \boxed{\begin{aligned}
        \ln K_l&=(ls-b)_++o(b),
        \\ \ln W_l&=b-ls+o(b).
  \end{aligned}}                                                       \tag{2}
~~~

The second line concerns an average that can be smaller than one. To see both assertions, the [sharper increment and intersection estimates (2)–(3)](a-common-orbit-in-the-two-block-overlap-at-every-prime.md#no-assumed-speed-of-decay) and their proof give

~~~math
            2S_{n-l}-S_{2n-l}\ge b-ls-o(b),\qquad
            \ln|I_l|=(b-ls)_++o(b).
~~~

Here $l=o(n)$ because $`b=o(S_n)`$. By (1) we have the required lower bound on $`\ln W_l`$ and upper bound on $`\ln K_l`$. For $ls\le b$ use $`K_l\ge1`$. For $ls\ge b$ the [native count at the lifted unit](the-first-injective-shift-of-ordinary-subset-sum-differences.md#the-native-count-fixes-the-logarithmic-size) gives

~~~math
                         S_l\ge ls+b-o(b).
~~~

Indeed its threshold $`L_0`$ satisfies $`L_0 s\sim b/3`$, its measure parameter $H$ satisfies $H\sim s$, and the width-$`n`$ norm test applies at all shorter lengths. The term $l(s-H)$ is $o(b)$ in the stated range. Now use the second line of (1) for the lower bound on $`\ln K_l`$ and return to the first line for the upper bound on $`\ln W_l`$.

For $ls\ge(1+\epsilon)b$ in this range, every count $N(u,v)$ is zero or one by [injectivity on endpoint pairs](the-first-injective-shift-of-ordinary-subset-sum-differences.md#a-threshold-in-one-prime-cycle). Thus (2) also gives the least possible probability of a readable difference to leading order on the logarithmic scale. Whether the assumed sequence can occur is unknown.
