# Many integer dilates from one residue class loss

For a set $Y$ in an additive abelian group write $`aY=\{ay:y\in Y\}`$ for **scalar multiplication** by an integer. Take the binary sums $Y$ on the first $n$ powers of a multiplier $x$ at a prime. For $2\le q\le n$ put

~~~math
      S=\ln |Y|,\qquad
      T=S-\ln|Y_{\lceil n/q\rceil}(x^q)|,
~~~

where $`Y_w(y)`$ denotes the binary sums on $1,y,\ldots,y^{w-1}$. We assume $x\ne0$. All constants are absolute unless marked.

## A lower bound for the loss

For every integer $A\ge2$ the loss at this one stride satisfies

~~~math
 \boxed{\displaystyle
   T+\ln 2\gg
     \frac{\ln(2+\min(q,\ln A))}{\ln A}
     \max_{|a|,|b|\le A}\ln\frac{|aY+bY|}{|Y|}.}                       \tag{1}
~~~

The factor in the numerator comes from multiplying by a large radix in many consecutive steps at once. In particular if $\ln A$ has order $\ln n$, this gives a growing gain over binary digit expansion whenever $q\to\infty$.

Here is the version for many dilates. Let $h=2^b$ with $b\ge1$ an integer, $3h\le q$, $1\le m\le h/(2b)$, and let $l\ge1$ be an integer. For **every** list of $m$ signed integers $`|a_i|<h^{lh}`$ we have

~~~math
    \boxed{\displaystyle
     \ln |a_1Y+\cdots+a_mY|\le S+O(lh(T+\ln 2)).}                   \tag{2}
~~~

For each list there are also a set $V\subseteq Y^m$ and a translate $c+Y$ with

~~~math
     \ln|V|\ge m S-(2mb+1+2lh)(T+\ln2),\qquad
       \{\textstyle\sum_i a_i v_i : v\in V\}\subseteq c+Y.           \tag{3}
~~~

Only one record per auxiliary variable is needed, even though the radix can grow. The same $q$ rows can be reused indefinitely. This differs from the [recurrence on disjoint sets of positions](long-progressions-in-the-binary-sums-from-disjoint-masks.md#the-recurrence-on-disjoint-sets-of-positions), where the aim is to keep one common set through every intermediate scalar. In (3) the set can depend on the entire list of prescribed coefficients.

## The additive input

More generally take nonempty finite sets $`Y_1,\ldots,Y_q`$ in an abelian group, each containing zero, with $`Y=Y_1+\cdots+Y_q`$. Put $`R=\max_i(S-\ln|Y_i|)`$. For the residue classes of the original word, multiplication by $x$ is invertible and row lengths differ by at most one, so $R\le T+\ln 2$. We prove (1) and (2) with $R$ in place of $T+\ln2$. For (3) we additionally assume each $`-Y_i`$ is a translate of $`Y_i`$, as holds for binary rows.

First,

~~~math
        \ln |Y-Y|\le S+9R.                                            \tag{4}
~~~

To see this write $Y=A+B$ with $`A=Y_1`$ and $B$ the sum of the others. Both sets have size at least $e^{S-R}$. Write $B^{(+u)}$ for a sum of $u$ copies with independent choices, using $`\{0\}`$ for $u=0$. If $`|A+B|\le K|A|`$ then

~~~math
         |B^{(+u)}-B^{(+v)}|\le K^{u+v}|A|.
~~~

Indeed the [minimal expansion argument following (6)](../2026-12-21/the-index-of-a-powered-order-in-ordinary-binary-sums.md#repeated-generating-lists-in-a-finite-abelian-group) gives a nonempty $A'\subseteq A$ with $`|A'+B^{(+u)}|\le K^u|A'|`$ for every $u$. Apply the triangle inequality $`|P-Q||D|\le |P-D||D-Q|`$ with $D=-A'$. The triangle inequality follows by choosing one representation of each difference and inserting an arbitrary intermediate element of $D$.

Taking $K=e^R$ gives $`|B-B^{(+2)}|\le e^{S+3R}`$. Inserting $-B$ between $A$ and $-B^{(+2)}$ gives $`|Y+B|\le e^{S+4R}`$. Inserting $-B$ between two copies of $Y$ proves (4). Applying the same expansion argument to $Y$ and $-Y$, any signed sum of a bounded number of copies of $Y$ has log size at most $S+O(R)$.

## Recording a matrix of signs

Take independent choices in some of the sets $`Y_i`$, reusing a set if desired. A record is a sum with coefficients in $`\{-1,0,1\}`$ of the choices. For the binary rows a record using each row at most once has at most $e^S$ possible values, since negating the subset sums in a row just translates them.

The same count holds under the translation assumption. Without it, split the positive and negative terms to see that a record using distinct rows takes values in $Y-Y$. This only changes the absolute constant in (1) and (2).

Choose a matrix $H$ with $h$ rows and columns, entries $\pm1$ and $H^{\mathsf T}H=hI$. Start from $(1)$ and iterate the construction with block rows $(H,H)$ and $(H,-H)$.

First make $2mb$ choices $`X_{i,r},X'_{i,r}`$, $1\le i\le m$, $`0\le r<b`$, from distinct rows. Record all differences $`X'_{i,r}-X_{i,r}`$ and, for $r\ge1$, the expressions

~~~math
         X_{i,r}-X_{i,r-1}-X'_{i,r-1}.
~~~

In one fiber of the records let $\Delta$ denote change from any fixed representative. For $`u_i=\Delta X_{i,0}`$ this forces $`\Delta X_{i,r}=2^r u_i`$. Write the signed base-$`h`$ digits of $`a_i`$ from most to least significant, padding to $lh$ positions and using the same sign for all digits of each coefficient. Each digit has the form $`\sum_{r<b}\epsilon_{i,r}2^r`$ with $`\epsilon_{i,r}\in\{-1,0,1\}`$, depending on the digit position.

Take one more choice $`Z_0`$ and record its value. Process the digits in $l$ blocks of $h$ consecutive positions. In one block make $2h$ fresh choices $`Z_1,\ldots,Z_h,W_0,\ldots,W_{h-1}`$, and record the $h$ coordinates of

~~~math
                   W-H(Z_0,\ldots,Z_{h-1})^{\mathsf T}
~~~

as well as the $h$ values

~~~math
            Z_{j+1}-(H^{\mathsf T}W)_j-
                      \sum_{i,r}\epsilon_{i,r,j}X_{i,r}
                     \qquad(0\le j\lt h),
~~~

using the digits for this block. Use $h$ rows for the $W$ variables and another $h$ rows for $`Z_1,\ldots,Z_h`$, all distinct from the first $2mb$ rows. The starting $`Z_0`$ uses the same row as $`Z_h`$, since they never occur together in a single record. For the next block let its starting variable be the previous $`Z_h`$, then repeat the row assignments. Thus a single record never repeats a row, even with more than $q$ variables over all blocks.

Taking differences inside a fiber of all records now gives

~~~math
          \Delta Z_{j+1}=h\Delta Z_j+
                        \sum_{i,r}\epsilon_{i,r,j}2^r u_i .
~~~

The initial difference is zero, so the last output difference is $`\sum_i a_i u_i`$. Every difference of variables is determined by the $m$ initial differences. This uses the two matrix identities in order, with no division in the abelian group.

There are $N=2mb+1+2lh$ choices and $N-m$ records. Some fiber has at least $\exp(N(S-R)-(N-m)S)$ tuples under the translation assumption. Its projection to the $m$ initial variables $`X_{i,0}`$ is injective by the difference calculation. Call that projection $V$. The final variable belongs to $Y$, proving (3). Without the translation assumption use (4) for each record, losing at most another $9NR$ in the logarithm.

## From a large fiber to the full sum

Write $`f(v)=\sum_i a_i v_i`$. For each $y\in f(Y^m)$ choose one preimage $`w_y\in Y^m`$. The map

~~~math
           (y,v)\longmapsto (w_y-v,f(v))
                   \quad (v\in V)
~~~

is injective, since the two outputs recover $y$ and hence $`w_y`$ and $v$. The image lies in $(Y-Y)^m\times(c+Y)$. Thus (4) and the fiber bound give (2).

To deduce (1), take $m=2$ and $h$ the largest power of two at most $\min(q/3,\sqrt{\ln A})$ whenever this gives $h\ge16$. Use $l=\lceil\ln(A+1)/(h\ln h)\rceil$. Then $2mb\le h$ and

~~~math
             lh\ll \frac{\ln A}{\ln(2+\min(q,\ln A))}.
~~~

For the remaining cases the denominator on the right is bounded. Use the same calculation with $h=2$, $m=2$, $l=O(\ln A)$ and reuse any one row for all choices. Every record has bounded length so its log count is $S+O(R)$ or less by (4) and the expansion argument. This gives the claimed bound also in those cases.

The $\ln q$ gain in (1) is optimal up to a constant for general rows when $q\le\ln A$. Indeed take every $`Y_i=\{0,\ldots,N\}`$ in the integers with $N\ge A$. Then $R=\ln((qN+1)/(N+1))\asymp\ln q$, and $Y+AY$ fills $`\{0,\ldots,(A+1)qN\}`$, giving log expansion comparable to $\ln A$. The argument also works in a prime cycle of size above $(A+1)qN$.

## Consequence at the dyadic minima

Use the notation and the prime range in the [capped loss theorem (1)–(3)](a-logarithmic-bound-for-capped-losses-at-odd-prime-strides.md). Suppose uniform growth fails. Write $n=2^j$, $`S_j=ns_j`$, $`J_j=\ln(1/s_j)`$. For all sufficiently large $j$ choose an odd prime $`q_j`$ in $`[c/(2s_j),c/s_j]`$ by Bertrand's postulate, with $c$ as in that theorem. Take $`h_j`$ to be the largest power of two at most $`\min(q_j/3,\sqrt j)`$ and put

~~~math
     m_j=\left\lfloor\frac{h_j}{2\log_2 h_j}\right\rfloor .
~~~

Both $`h_j,m_j`$ tend to infinity. Fix $A>0$. In each minimizing word define

~~~math
  Z_j=\bigcup_{a\in\mathbb Z^{m_j},\ \|a\|_\infty\le n^A}
                         (a_1Y+\cdots+a_{m_j}Y),\qquad
  E_j=\max_{\rm ties}\frac{\ln(|Z_j|/|Y|)}{S_j}.
~~~

Then

~~~math
             \boxed{\displaystyle
              \sum_{j\le T}\frac{\min(1,E_j)}j\ll_A 1+\ln\ln(3+T).}    \tag{5}
~~~

One may omit the finitely many initial indices where the parameters are undefined. In particular a fixed positive fractional log expansion on a set of positive upper logarithmic density is impossible under failure. The sets $`Z_j`$ include every listed dilate sum, with independent elements of $Y$ at every position.

Indeed $`s_j\gg j^{-3}`$ by the [degree and prime comparison](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#pointwise-bound-in-the-original-prime). Hence $`\ln h_j\asymp J_j`$ and (2) applies with $`l h_j\ll_A j/J_j`$. The number of coefficient vectors costs only $`O_A(jm_j)`$ in log size. The pointwise lower bound on loss implicit in (2) therefore reads

~~~math
       E_j\ll_A \frac j{J_j}\left(L_j(q_j)+\frac1{S_j}\right)
                              +\frac{jm_j}{S_j},
~~~

with the maximum over ties on the right. The terms involving $`1/S_j`$ are summable since $`S_j\gg 2^j/j^3`$. By the cited capped loss proof, outside a set of finite reciprocal sum we have $`s_j=t_j`$ for the nonincreasing native minima and $`L_j(q_j)\ll(t_j-t_{j+1})/t_j`$. For $`J_j\ge1`$ on these indices,

~~~math
   \frac{t_j-t_{j+1}}{t_j\ln(1/t_j)}
          \le 2\ln\left(\frac{\ln(1/t_{j+1})}{\ln(1/t_j)}\right).
~~~

This follows by bounding $1-e^{-v}$ by $\min(1,v)$ for $`v=\ln(t_j/t_{j+1})`$. Sum the nonnegative right side over all sufficiently late indices and use $`t_j\gg j^{-3}`$. On the exceptional indices use the cap of one. This proves (5).

The estimate does not force such expansion at the minimizing words. A positive lower bound for their simultaneous dilate growth sufficient to contradict (5) remains open.
