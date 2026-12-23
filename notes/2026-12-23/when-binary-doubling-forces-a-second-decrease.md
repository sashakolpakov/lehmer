# When binary doubling forces a second decrease

The [binary minimum](a-pole-test-with-one-binary-set-and-its-double.md#two-counts-per-input) has a sharp restriction on the indices that need attention. We prove a pointwise test and a series test. We also show that a particular source of loss in estimating ordinary binary doubling disappears on both sets of indices.

## Two tests on restricted indices

Recall that at each $k$ we take $`a=\lceil\log_2 k\rceil`$, integers $m\ge2$ in $[k/a^2,ka^2]$ and $n=m^3$. At an $n$-bit prime and an element of order at least $n$, let $A$ be the distinct sums of subsets of its first $n$ powers, starting at one. Use the minimum

~~~math
       V_k=\min\left\{\gamma,
           \ \frac{\ln |A|}{m^3}
                 +\frac{k/m+m/k}{k^2}\ln\frac{|A+A|}{|A|}\right\}
~~~

over the inputs and $\gamma=2^{-20}\ln2$. For any winner write

~~~math
 K_k=\ln\frac{|A+A|}{|A|},\quad
 D_k=\left(\frac{k^2}{3m_k}+m_k\right)K_k,\quad
 w_k=(k^{-3}-(k+1)^{-3})D_k .
~~~

Use $`m_k=k`$, $`K_k=0`$ for the constant. Set

~~~math
      b_k=\sum_{l=1}^k\frac1l,\quad G_k=b_k^3 V_k,\quad
      L(k)=\left(\frac{\ln\ln k}{\ln k}\right)^3,\quad
                       \lambda(k)=\frac{L(k)}{\ln k}.
~~~

In particular $`G_k\to\infty`$ by [the lower bound (6)](a-pole-test-with-one-binary-set-and-its-double.md#moving-the-word-length).

**Pointwise test.** Keep the indices passing the finite comparison

~~~math
                  G_i\ge G_k\qquad(k\lt i\le k^2).                       \tag{1}
~~~

Under failure of uniform exponential growth of binary sums, for every choice of winners,

~~~math
       \boxed{\displaystyle
       \limsup_{k\ \mathrm{passing}\ (1)}
                    \frac{K_k}{k^2\lambda(k)}\ \ge\ \frac{27}{128}.}  \tag{2}
~~~

Thus an upper bound $`K_k\le k^2\lambda(k)/5`$ for some winner at every sufficiently large retained index would suffice. The comparison (1) can be strengthened to **every** $i>k$ in (2). It can also be weakened to just $`V_{k^2}\ge V_k/8`$ since $`b_{k^2}\le2b_k`$ by summing the terms after $k$ in blocks of size $k$. We use the harmonic numbers so (1) needs only integer comparisons of powers of the two counts.

**Series test.** For any fixed $C>1$ retain the indices satisfying

~~~math
                  G_i\ge G_k/C\qquad(k\lt i\le k^2).                    \tag{3}
~~~

Then

~~~math
        \boxed{\displaystyle
           \sum_{k\ \mathrm{passing}\ (3)} w_k/V_k <\infty}          \tag{4}
~~~

is equivalent to uniform exponential growth. Again one can impose the comparisons for all future $i$, or keep just $`V_{k^2}\ge V_k/(8C)`$. Even $C$ arbitrarily close to one suffices. We have no proof of (4) or of the sufficient bound following (2).

## A record propagates backwards under a small doubling bound

Assume growth fails, so $`V_k\to0`$. Call $k$ a record if $`G_k\le G_i`$ for all $i>k$. There are arbitrarily late records since $`G_k\to\infty`$. We prove (2) just on these records. Use the [tangent inequalities (7)](a-pole-test-with-one-binary-set-and-its-double.md#tangents-of-the-minimum)

~~~math
       (k^{-3}-(k+1)^{-3})D_k\le V_k-V_{k+1}
                         \le(k^{-3}-(k+1)^{-3})D_{k+1}.             \tag{5}
~~~

Suppose for some $`M<27/128`$ that $`K_k\le M k^2\lambda(k)`$ at all sufficiently late records. We show that there is a fixed $\delta>0$ such that at every such record

~~~math
             \frac{D_k\ln k}{k^3 V_k}\le1-\delta.                    \tag{6}
~~~

Let the [lift of the winner](a-pole-test-with-one-binary-set-and-its-double.md#moving-the-word-length) have degree $d$ and log measure $H$. Eventually the clip loses. We have $`H\le V_k`$, $`d\ll K_k\ll k^2`$ and $d\to\infty$ by finiteness in bounded degree. The radius bound (5) in that proof gives $`D_k\ll k K_k\ln k`$. If $H>(\ln k)^{-3/2}$, the left hand side of (6) is

~~~math
                 O\left(\frac{(\ln\ln k)^3}{\sqrt{\ln k}}\right)=o(1).
~~~

For smaller $H$ we have $H\ln d\to0$. At both $`m=m_k`$ and $m=k$ the width $m^3$ exceeds $d(\ln d)^6$, so the [uniform estimate (1)](the-doubling-cost-at-all-later-widths-and-alphabets.md#uniform-bounds) gives $K=(\ln 2+o(1))d$ for the same unit. The score at the central width is at most

~~~math
                 H+O(d\ln k/k^3)+(2\ln2+o(1))d/k^2
~~~

by packing and prime realization. The actual winner has score at least $`H+(k/m_k+m_k/k)K_k/k^2`$. Thus $`m_k/k\to1`$ in this range, giving $`D_k=(4/3+o(1))kK_k`$. Since $`V_k\ge(9/32-o(1))L(k)`$, the left hand side of (6) is at most $`128M/27+o(1)<1`$, as claimed.

Use (5) at $k-1$. At a sufficiently large record satisfying (6),

~~~math
    \frac{V_{k-1}}{V_k}
      \le 1+\frac{3(1-\delta)+o(1)}{k\ln k}
      <\left(\frac{b_k}{b_{k-1}}\right)^3 .
~~~

It follows that $`G_{k-1}<G_k`$, so $k-1$ is a record as well. Starting at arbitrarily late records and iterating proves that **every sufficiently large index is a record**.

The hypothesized bound on $`K_k`$ now holds everywhere on a tail. First use $`D_k\ll k K_k\ln k`$ in (5) and sum to infinity. This gives

~~~math
                   V_k\ll \sum_{i\ge k} L(i)/i\ll L(k)\ln k.
~~~

In particular $H\ln d\to0$ everywhere on this tail. The central width comparison above gives $`D_k=(4/3+o(1))kK_k`$ throughout. A second summation gives

~~~math
           V_k\le(4M+o(1))\sum_{i\ge k}\lambda(i)/i
                      =(4M/3+o(1))L(k).
~~~

The last asymptotic follows by differentiating $L$. This contradicts $`V_k\ge(9/32-o(1))L(k)`$ and proves (2). In particular the conclusion holds when one always selects a winner of smallest $`K_k`$.

## The last part of a decrease

For (4) it suffices to treat failure and the strongest filter, namely $`G_i\ge G_k/C`$ for every $i>k$. If only finitely many indices fail this filter, use [the full sum (2)](a-pole-test-with-one-binary-set-and-its-double.md#two-counts-per-input). Otherwise start at an arbitrarily late failed index $j$. Choose $t\ge j$ minimizing $`G_i`$ over $i\ge j$. Then $`G_t<G_j/C`$ and $`V_t<V_j/C`$.

Let $l$ be the first index from $j$ to $t$ with $`V_l\le C V_t`$. For $l\le k\le t$ we have $`G_k\le C G_t`$, hence every such $k$ passes the strongest filter. The [one-step bound (8)](a-pole-test-with-one-binary-set-and-its-double.md#tangents-of-the-minimum) gives $`V_l/V_t=C+o(1)`$ as $j\to\infty$. The normalized tail formula (2) there gives

~~~math
                \sum_{l\le k\lt t}w_k/V_k=\ln C+o(1).
~~~

These intervals can be chosen disjointly by starting the next one after $t$. This proves divergence. Under growth the entire sum converges, which proves the other direction.

## An estimate on the retained winners

Assume growth fails. At each late index take the lift of a winner and multiply the conjugates in one class for the relation of having root-of-unity quotient. The [class product](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree) is a unit of the same log measure $H$ and some degree $f\le d$. Its positive powers all preserve degree. We have $f\to\infty$ since $H\to0$.

For **every** fixed $\eta>0$, at all sufficiently late indices satisfying $`V_{k^2}\ge\eta V_k`$,

~~~math
  \boxed{\displaystyle
      (k/m_k+m_k/k)K_k
         \ll f\big(1+H^3\ln f\,\ln(1/H)\big).}                       \tag{7}
~~~

The implicit constant can be taken absolute once the starting index is large enough in terms of $\eta$. In particular this applies throughout both finite filters. Since $`d\ll K_k`$, the right side also controls the unreduced degree.

Here are the details. Put $`L_f=\ln f`$. When $`H<L_f^{-1/2}`$, use the [longer width estimate (1)](a-longer-starting-width-for-doubling-at-small-measure.md#the-bound) on the class product. Its condition $`H^3 L_f\ln L_f\to0`$ holds. With $T$ a sufficiently large constant times $`\max(\ln L_f,1,\sqrt{H L_f\ln L_f})`$ we have $HT\to0$ and $f e^{2T}=f^{1+o(1)}\le k^3$ eventually since $f=O(k^2)$. Thus the central choice for the class product has log doubling $O(f)$.

For $`H\ge L_f^{-1/2}`$ use the [conditional estimate (1a)](a-binary-doubling-bound-at-all-small-measures.md#a-conditional-estimate-at-a-longer-width) on the class product. The degree condition is automatic. The width required there is again $f^{1+o(1)}$. We check the condition on the auxiliary polynomial using the **later minimum**. If any nontorsion unit of degree at most $`f L_f^6`$ had log measure below $\exp(-c/(2H))$, testing that unit at index $k^2$ by [the competitor bound (4)](a-pole-test-with-one-binary-set-and-its-double.md#moving-the-word-length) would give

~~~math
     V_{k^2}\le e^{-c/(2H)}+O(f L_f^6\ln k/k^4)=o(V_k).
~~~

Indeed $`H\le V_k\to0`$, $f=O(k^2)$ and $`V_k\gg L(k)`$. This contradicts the retained comparison. Therefore all the extra roots in that construction are roots of unity. It gives log doubling $`O(f(1+H^3 L_f\ln(1/H)))`$ at the central choice. In either case the central score is at most $H+O(f\ln k/k^3)$ plus twice the central log doubling divided by $k^2$. Comparison with the actual winner proves (7).

## What a violation would require

At indices passing (1), comparison with $k+1$ and the left inequality in (5) imply

~~~math
        D_k\le(1+o(1))k^3 V_k/\ln k,\qquad
        (k/m_k+m_k/k)K_k\le 3D_k/k .
~~~

Also $`0\le(\ln|A|)/m_k^3-H\ll d\ln k/m_k^3`$ by packing and lifting. Thus $`H=V_k(1+O(1/\ln k))`$. From (2) one can choose infinitely many such indices on which **every** winner satisfies

~~~math
        K_k\ge(27/128-o(1))k^2\lambda(k),\qquad
        \ln f\sim\ln d\sim 2\ln k .
~~~

For the degree assertion combine (7) with the lower bound on $`K_k`$, using that the parenthesis on the right of (7) is $O(\ln k)$ and $f\le d\ll k^2$. The same conclusion holds with the infinite filter in (1). The remaining task is to exclude these large ordinary doubling costs where the normalized minimum is below all its later values.
