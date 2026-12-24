# Repeating a single binary word on disjoint progressions

## A code inside the ordinary subset sums

For an $n$-bit prime $p$ and $x$ of order at least $n$ modulo $p$ write

~~~math
       A_n(x)=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
       S=\ln|A_n(x)|,\qquad s=S/n,\qquad J=\ln n,\qquad L=\ln(1/s).
~~~

At $n=2^j$ let $`s_j`$ be the minimum of $s$ over these pairs. Use
[retained lengths](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#a-question-with-integer-comparisons),
those with $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$. Take any exact minimizer and suppose $`s=s_j\to0`$.
Write $H$ for the log Mahler measure of its
[retained lift](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors)
and $X=S-nH$. In particular $`0<X\ll S/J`$.

**Theorem.** There are absolute constants $C>0$ and $c>0$ with the following property. Put

~~~math
       m=\lceil CS\rceil,\qquad
       2\le r\le c/\sqrt s,\qquad rX=o(S),\qquad
       T=\left\lfloor\frac{n}{rm}\right\rfloor .
~~~

Take integers $h\ge1$, $a,b\ge0$ with

~~~math
          h\le c/\sqrt s,\qquad hX=o(S),\qquad a=o(r),\qquad bL=o(S).
~~~

There are $r$ distinct integer strides $`t_j\in[T/2,3T/2]`$ with $`\sum_j t_j=rT`$ and a set $`\mathcal C\subseteq\{0,1\}^m`$ satisfying

~~~math
   \boxed{\displaystyle
           \ln|\mathcal C|=(1-o(1))S,\qquad
           \sum_{i=0}^{m-1}e_i x^{ti}=y_t\quad
                 (e\in\mathcal C,\ 1\le t\le h)}                  \tag{1}
~~~

for fixed residues $`y_t`$. Each word in $\mathcal C$ can be read from **one ordinary subset sum** in $`A_n(x)`$ by the following procedure.

* Omit up to $a$ rows of your choice. For the remaining rows choose arbitrary pairwise disjoint intervals $`[u_j,u_j+mt_j)`$ in $[0,n)$. Even all the intervals fit since $mrT\le n$.
* In row $j$ place the same word $e$ on sites $`u_j+i t_j`$ for $`0\le i<m`$. Each row may independently use the complement $1-e$ instead. Set all other bits to zero.
* Change up to $b$ of the resulting $n$ bits, then sum the corresponding powers of $x$.

The sets of possible answers for distinct source words are disjoint. Thus even the choices of intervals, omissions, complements and changed bits need not be known to distinguish the words. The same code works for all these choices.

Write $`H_t`$ for the log Mahler measure of the $`t`$th power of the lift. At least $`\exp(m\sum_{t\le h} H_t-o(S))`$ different tuples $`(y_1,\ldots,y_h)`$ admit such a code. The strides are common to these tuples. The code may depend on the tuple.

For an example free of $X$, take $r=h=\lfloor\min(s^{-1/3},\sqrt J)\rfloor$. These parameters tend to infinity. Without changes to individual bits the total number of occupied or available sites is at most $rm=o(n)$, while the number of source bits is only $O(S)$. The
[earlier sparse subset](../2026-12-23/keeping-the-ordinary-count-on-a-sparse-binary-subset.md#no-increase-of-the-alphabet)
and [separated blocks](ordinary-binary-words-on-many-separated-blocks.md#the-transition-at-the-leading-rate)
use freely chosen bits at retained positions. Here every row repeats one word whose original reading at $x$ is fixed. The size in (1) is relative to $S$. The theorem does not establish $S\gg n$.

## Selecting rows of the required total length

Let $\alpha$ be the lift and $`e_t=[\mathbb Q(\alpha):\mathbb Q(\alpha^t)]`$. Call $t$ good if $`e_t=1`$. The
[exact-minimum argument](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-entire-initial-interval-at-exact-minima)
verifies the assumptions of the
[interval sieve (8)](../2026-12-23/how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#counting-the-powers-and-their-entropies).
Among $v$ consecutive integers in $[1,2T]$ at most $3v/8+O(\sqrt T)$ are bad.

Choose $C$ sufficiently large for the joint estimate below, then $c$ sufficiently small. We have $T\to\infty$ and $r/T\le 2C c^2$ eventually. Among $1\le q\le T/2$ there are at least $T/8-O(\sqrt T)$ with both $T-q,T+q$ good, by adding the two bounds for bad members. These pairs suffice for even $r$.

For odd $r$ first take one triple. Choose a positive $v\le T/10$ with $T-v$ good. For some $T/5\le w\le T/4$ both $T-w,T+v+w$ are good, by the same two interval bounds. These three distinct strides sum to $3T$ and lie in the required interval. Discard any pairs meeting this triple, then fill out the list with pairs. This proves the selection for all $r$.

## Cutting the word at the common source length

Put $`I=\{1,\ldots,h\}\cup\{t_1,\ldots,t_r\}`$, a disjoint union since $h/T\le2Cc^2$ eventually. For a length $v$ let $B(v)$ be the log number of tuples

~~~math
             \left(\sum_{i=0}^{v-1} e_i x^{ti}\right)_{t\in I}
                         \qquad (e\in\{0,1\}^v).
~~~

We have $`H_t=tH/e_t`$, so $`H_{t_j}=t_jH`$. Write $`U=m\sum_{t\le h}H_t`$. Then $`H_*=\sum_{t\in I}H_t=rTH+U/m\le 1/C+O(c^2)`$ is below the budget of the
[fixed-list theorem (1)–(2)](independent-binary-readings-at-many-powers-of-one-multiplier.md#a-cartesian-product-inside-the-joint-image).
The weights there are bounded since $t\ll1/s$ for all $t\in I$, and their sum is $O(r+h)$. Summing the log sizes in that theorem gives

~~~math
                      B(n)\ge nH_*-O((r+h)^{3/2}X).                 \tag{2}
~~~

Indeed the common degree loss there is $O((r+h)X)$ and multiplies $`H_*=O(1)`$. A block of $m$ bits starting later contributes a coordinatewise dilation of the same tuple set, and one can pad a last short block by zeros. Thus $B(n)\le\lceil n/m\rceil B(m)$. It follows that

~~~math
 \begin{aligned}
           B(m)&\ge mH_*-O(m^2/n+(m/n)(r+h)^{3/2}X)
               \\ &\ge S+U-O(X+rsS).
 \end{aligned} \tag{3}
~~~

Here $m/n\asymp s$, $s(r+h)^{3/2}=O(1)$ and $`0\le n-mrT<mr`$. This step uses only a cut of the full joint image. No estimate for a minimizing input at the shorter length is needed.

For every $t\in I$ the short reading at $x^t$ has log size at most $`mH_t+O(X)`$. Indeed each singleton meets the same budget and the
[powered excess bound (5)](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors)
for a singleton gives $`E_{P_t}(n)\ll X`$ for the minimal polynomial $`P_t`$ of $\alpha^t$. Its degree is at most $d=\deg\alpha=o(S)$, so we can use the
[zonotope upper bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width)
at $m$, by monotonicity of the excess.

Choose one length-$`m`$ word for each tuple counted in (3) and group them by the first $h$ readings. There are at most $\exp(U+O(hX))$ groups, each of size at most $\exp(S+O(rX))$ by the separate row bounds. Groups smaller than $\exp(B(m)-U-O(hX))/2$ account for at most half the words, using the same error as in the group count. Thus at least $\exp(U-o(S))$ groups $\mathcal B$ consist of words having distinct row tuples and satisfying the equalities in (1), with

~~~math
                            \ln|\mathcal B|\ge S-o(S).               \tag{4}
~~~

## Distinguishing the words across all placements

First fix the retained rows, intervals and complement choices. For a given ordinary sum before individual changes, the number of possible tuples of values on the retained intervals is at most $\exp(O(rX))$ by the
[block fiber bound (1)](ordinary-binary-words-on-many-separated-blocks.md#the-cost-of-each-gap).
This applies to arbitrary binary positions within the intervals, including our sparse rows. Complementing a row subtracts its original value from a fixed sum, so each interval value determines the corresponding reading at $`x^{t_j}`$.

The omitted rows have at most $\exp(O(a(S/r+X)))$ possible tuples, since $`mt_jH\ll S/r`$ and the short reading bound applies. All row readings together determine the word in $\mathcal B$. Hence for each fixed placement and each prescribed sum the log number of source words is at most

~~~math
                          O(rX+aS/r)=o(S).                            \tag{5}
~~~

The possible adjustments of a sum on changing at most $b$ bits belong to a set of size at most $`\sum_{i=0}^b 2^i\binom ni=\exp(o(S))`$. For $b\ge1$ the log size is $O(b\ln(2\mathrm e n/b))=o(S)$ since $bL=o(S)$ and $b\ln(S/b)=o(S)$. There are at most $(1+2n)^r=\exp(o(S))$ placements including omissions and complements. For the last equality use $s\gg(\ln J/J)^3$ from the
[degree estimate at retained lengths](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors)
and $r\ll s^{-1/2}$.

Each word therefore has at most $\exp(o(S))$ possible answers, and by (5) each answer arises from at most $\exp(o(S))$ words. Select a word and delete every word sharing one of its possible answers. Repeating until the family is exhausted gives a set $\mathcal C$ of log size at least $S-o(S)$ by (4). Since every answer lies in $`A_n(x)`$, this proves (1).
