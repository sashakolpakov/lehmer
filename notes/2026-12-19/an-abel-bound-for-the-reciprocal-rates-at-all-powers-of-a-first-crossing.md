# An Abel bound for the reciprocal rates at all powers of a first crossing

At the first crossing described below, an arbitrarily large fraction of the first $k$ powers have **exponential growth with a rate independent of $k$**. Prime and composite exponents are both counted with weight one. The Abel mean of inverse powers of the rates has a transition at moment one.

## The finite counts and the Abel mean

Let $S_n(z)$ be the log number of distinct subset sums of $1,z,\ldots,z^{n-1}$ in the prime field. Fix an integer $k\ge68$ and write $u=(\ln2)/k$. At a prime $p$ of at least $n$ bits take $y$ of order at least $n$ such that

~~~math
                          S_n(y)\lt nu .                                 \tag{1}
~~~

Write $v_k$ for the first width $m$ with a crossing as in (1) for some prime of exactly $m^2$ bits and multiplier of order at least $m^2$. Assume either of the following.

* The width $n$ is at most $3v_k/2$.
* The width $n$ is at most $k^{4/3} v_k$, and there is no crossing on fewer sites at **any positive power of $y$** in this field with order at least the number of sites tested.

Use the ordinary rates and their Abel mean

~~~math
    r_q=\frac{S_n(y^q)}{n},\qquad
    F_s(t)=(1-e^{-t})\sum_{q\ge1} e^{-(q-1)t} r_q^{-s}
                            \qquad (s,t>0).
~~~

The series always converges since $r_q\ge(\ln2)/n$.

**Theorem.** If uniform exponential growth fails, there are arbitrarily large $K$ such that for every integer $K-K^{2/3}\le k\le K$ the following holds at every input above. For any $1\le M\le k$ sort $r_1,\ldots,r_M$ into nondecreasing order $r_{(1)},\ldots,r_{(M)}$, keeping repetitions. Then for some absolute $c>0$,

~~~math
                 \boxed{\displaystyle
              c\,\frac{j}{k}\le r_{(j)}\le(\ln2)\frac{j}{k}
                        \qquad(1\le j\le M).}                         \tag{2}
~~~

In particular for every $\epsilon>0$ at least $(1-\epsilon)k$ of the first $k$ exponents yield at least $\exp(c\epsilon n)$ ordinary subset sums. The upper bound means the linear dependence on $\epsilon$ in the rate cannot be improved in order as $\epsilon\downarrow0$.

Both the finite and the Abel averages have a sharp transition. For fixed $s>0$ put $B_s(V)=\sum_{1\le j\le V}j^{-s}$. Uniformly over these inputs,

~~~math
 \boxed{\begin{aligned}
     \frac1M\sum_{q=1}^M r_q^{-s}&\asymp_s \frac{k^s}{M} B_s(M)
                                      &&(1\le M\le k),
     \\ F_s(t)&\asymp_s tk^s B_s(1/t)     &&(1/k\le t\le1).
 \end{aligned}}                                                       \tag{3}
~~~

Thus at $t=1/k$ the mean has order one for $0<s<1$, order $\ln k$ for $s=1$, and order $k^{s-1}$ for $s>1$.

The estimates hold unconditionally for sufficiently large $k$ satisfying a single finite degree comparison. Writing $h_d$ for the minimum positive log Mahler measure among algebraic units of degree at most $d$, this comparison is

~~~math
                  h_{\lceil n/k^{4/3}\rceil}>u/2 .                    \tag{4}
~~~

Under failure of uniform growth the [selection of intervals](all-strides-at-the-first-binary-crossing.md#selecting-entire-intervals-of-thresholds) gives (4) throughout the range above, since the degree cutoff is at most $v_k$. There are inputs at $n=v_k$ for every such $k$.


## From the relative degrees to the sorted rates

Apply the [lift through the full length](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) at (1). It gives one unit $\beta$ of degree $d\le\lceil n/k^{4/3}\rceil$ with log Mahler measure $H(\beta)<u$. Indeed its strict crossing at a later width gives this by the [Gaussian and binary bounds](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff). Thus $u/2<H(\beta)<2h_d$ by (4). The exponent gcd is one by the [bounds (4) and (8) for that integer](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#the-integer-controlling-all-exceptions). In the first case it is at most $3/2+o(1)$, and in the second it is at most $1+o(1)$.

Put $e_q=[\mathbb Q(\beta):\mathbb Q(\beta^q)]$. We may therefore use the [linear count for one unit](a-linear-count-of-powers-of-small-measure-at-one-unit.md), which gives with absolute constants

~~~math
      \#\{q\ge1:q/e_q\le T\}\ll T,\qquad
              \sum_{q\le Y} e_q\ll Y
                  \qquad(T,Y\ge1).                                   \tag{5}
~~~

For every integer $q\ge1$ let $`m_q=\min\{n,\lceil kn/q\rceil\}`$. Summing over embeddings gives $H(\beta^q)=q H(\beta)/e_q$. On the $m_q$ sites of step $q$ we get

~~~math
   n r_q\ge S_{m_q}(\beta^q)-O(m_q k^{-4})
       \ge m_q\left(\min\{qH(\beta)/e_q,(\ln2)/68\}-O(k^{-4})\right).
~~~

Here we used the lift and the same binary bound at $\beta^q$. The error is absorbed uniformly because $e_q\le q$. Consequently

~~~math
        r_q^{-1}\ll
        \begin{cases}
             k e_q/q & q\le k,
             \\ e_q+q/k & q>k .
        \end{cases}                                                   \tag{6}
~~~

If $r_q\le R$ and $q\le k$, then $q/e_q\le C kR$. There are $O(kR)$ such indices by (5), including zero indices when $C kR<1$. Taking $R=r_{(j)}$ proves the lower bound of (2). For the upper bound the first $j$ exponents each have rate at most $ju$, since $S_n(y^q)\le S_{qn}(y)\le q S_n(y)$ by concatenation. This proves (2) and the first assertion of (3).

## The Abel estimate including the entire tail

The first $M=\lfloor1/t\rfloor$ Abel weights are at least a constant times $t$. Applying the first part of (3) gives the lower estimate. For the upper estimate sort the first $k$ reciprocal powers in decreasing order. Since the weights decrease, this can only increase their contribution. Thus by (2) their contribution is at most

~~~math
             C_s tk^s\sum_{j\ge1} e^{-tj}j^{-s}
                                 \ll_s tk^s B_s(1/t).
~~~

For the last bound, group into successive intervals of $M$ terms. Each has unweighted sum at most $B_s(M)$ and $tM\ge1/2$.

For $q>k$, split into dyadic intervals $Y<q\le2Y$ with $Y=2^i k$, $i\ge0$. By (5) the sum of $e_q^s$ on an interval is $O_s(Y)$ if $s\le1$, and $O_s(Y^s)$ otherwise by $e_q\le2Y$. The second part of (6) bounds the tail by

~~~math
     C_s t\sum_{i\ge0} e^{-tY}
               \big(Y^{\max(1,s)}+Y(Y/k)^s\big)
                    \ll_s t k^{\max(1,s)} e^{-tk/2}.
~~~

Here $tk\ge1$. For $s\ge1$ this is $O_s(tk^s)$, and for $s<1$ it is bounded while $tk^s B_s(1/t)\gg_s (kt)^s\ge1$. This proves (3).

## What a converse would need

In one direction, a bounded Abel mean at $1/k$ bounds the ordinary average up to $k$ by positivity. In the other direction, bounding the ordinary average alone at $k$ need not control the later powers. Here the second line of (6) controls the entire tail.

For a test involving only finite prime fields one can take $n=v_k$ and the prime of $n^2$ bits in its definition. For any fixed $0<s<1$, it would suffice to prove that whenever these tests exist for every large $k$, at each such $k$ **some** crossing input has $k^{-1}\sum_{q\le k}r_q^{-s}$ larger than a function tending to infinity. This would contradict (3) on the selected intervals. The contribution of $q=1$ there is only of order $k^{s-1}$. Exponential growth at almost all the other powers leaves this converse open.
