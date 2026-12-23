# The cost of a sparse polynomial dilate at the second power

## A projection with one repeated input

Let $p$ be an odd prime, $y\ne0$ modulo $p$ and $N\ge2$. Write

~~~math
 A_m=\sum_{0\le i\lt m}\{0,y^i\},\qquad A=A_N,\qquad
 C_t=\left|\sum_{0\le i\lt N}\{0,y^{ti}\}\right|,\qquad
 S=\ln C_1,\quad s=S/N,\quad D=2S-\ln C_2 .
~~~

Always $0\le D\le 2S$ since the second list is contained in a word of length $2N$. Throughout, the implied constants are absolute.

Take a nonempty Laurent polynomial $`f(X)=\sum_i c_i X^i`$ with integral coefficients, writing only the nonzero terms. Set

~~~math
  k=\#\{i:c_i\ne0\},\quad B=\ln\left(2\sum_i|c_i|\right),\qquad
  -a=\min(\{0\}\cup\{i:c_i\ne0\}),\quad
   b=\max(\{0\}\cup\{i:c_i\ne0\}),\quad r=a+b .
~~~

Suppose $r\le N$. Require that the sum of all terms with exponents at least $i$ is nonzero at $y$ for each positive exponent $i$ in the support. Require the same for the sum of terms at most $i$ at each negative exponent $i$. These conditions can always be enforced by deleting vanishing end sums before defining the parameters. A zero polynomial after deletion gives a zero dilate.

**Theorem.** For $\lambda=f(y)$ let $U(\lambda)$ be the largest fiber of $(u,v)\mapsto u+\lambda v$ on $A^2$. Then

~~~math
 \boxed{\begin{aligned}
     \ln|A+\lambda A|&=S+rs+O(E),
     \\ \ln U(\lambda)&=S-rs+O(E),
            \\ E&=S\min\{1,(BD/S)^{1/k}\}.
 \end{aligned}}                                                       \tag{1}
~~~

Here $\lambda A$ denotes scalar multiplication. The same estimate as for log support holds for every Rényi entropy of nonnegative order when $u,v$ are independent and uniform on the distinct values in $A$. In particular $v$ is **one common input** to all the terms in $f$. This dependence distinguishes (1) from the [counts on independent shifted columns](one-power-loss-controls-every-shifted-graph-on-the-binary-rows.md#measuring-a-discrepancy-on-a-graph).

The error is $o(S)$ whenever $BD/S\to0$ and $k=o(\ln(S/(BD)))$. If the largest positive exponent and the most negative exponent, when present, each have distance at least $\epsilon N$ from the next exponent towards zero, counting zero itself, one can take $E=BD/\epsilon$ for $`0<\epsilon\le1`$. No separation of the other exponents is necessary. For [two terms of equal coefficient magnitude](#a-sharp-bound-for-two-terms), the error is $O(BD)$ regardless of the gap. A [product estimate](#products-of-signed-binomials) handles certain dense polynomials as well.

For example, a single discrepancy of size $\delta S$ in either log count forces $D/S\ge(c\delta)^k/B$, with an absolute $`c>0`$. In the separated case it forces $D/S\gg\epsilon\delta/B$. For any $`q>0`$ with $`C_1^q\le p`$, we have

~~~math
                  2-\frac{q\ln C_2}{\ln p}\ge\frac DS .             \tag{2}
~~~

Thus either discrepancy gives a saving in the [two-count test](equal-steps-in-the-ordinary-counts-at-one-prime.md#keeping-just-the-first-two-strides). The proof below also gives a saving from a gap in a single signed relation.

## What a cut determines

Use the [scalar and cut bounds (2)–(3)](one-power-loss-controls-every-shifted-graph-on-the-binary-rows.md#two-scalar-consequences-of-the-power-loss) at power two, where the loss in that note is $D/2$. They give

~~~math
         \ln |A_m|=ms+O(D),\qquad
         \ln|A_m+A_m|-\ln |A_m|\ll D
                           \qquad(0\le m\le 2N).                     \tag{3}
~~~

In particular $`D>0`$, since equality of sumset and set size would make $A$ the entire prime field, giving $`D\ge S>0`$.

For $`X=A_m`$ or a nonzero scalar multiple thereof let $M\cdot X$ denote an $M$-fold sum. Write $`K=|X+X|/|X|`$. Then for every integer $M\ge1$,

~~~math
    \boxed{\displaystyle
         |M\cdot X|\le K^{7\lfloor\log_2 M\rfloor+3}|X|.}             \tag{4}
~~~

This gives the [earlier logarithmic cost of enlarging the digits (4)](frequency-boxes-after-keeping-either-parity-on-each-interval.md#counting-on-masks-that-change-parity) directly from the doubling bound. To see this, write $`j=\lfloor\log_2 M\rfloor`$. In an $M$-fold sum each coefficient of the word is an integer between zero and $M$. Expand **each coefficient** in binary to get

~~~math
            M\cdot X\subseteq X+2X+\cdots+2^j X ,
~~~

where the powers of two act by scalar multiplication. To bound the right side put $P=X+X-X$. Since $-X$ is a translate of $X$, we have $`|P|\le K^3|X|`$ and $`|X+2P|\le K^7 |X|`$ by [the minimum expansion argument](../2026-12-20/linear-growth-on-all-subintervals-of-a-binary-word.md#three-strides-suffice-for-the-support), using $2P\subseteq P+P$. A maximal disjoint family of translates of $X$ by elements of $2P$ covers $2P$ by at most $K^7$ translates of $X-X$ after taking differences. Thus $X+2P$ lies in that many translates of $P$. Starting from $X\subseteq P$, induction gives a cover of $X+2X+\cdots+2^j X$ by at most $K^{7j}$ translates of $P$. This proves (4).

Consider a word interval of length $m\le2N$ cut into two consecutive subintervals of lengths $`m_1,m_2`$. Write $`X_1,X_2`$ for their shifted binary sets. Enlarge either side to $`Z_i=M\cdot(X_i-X_i)`$, allowing all integer coefficients of magnitude at most $M$. For each fixed total, the number of possible pairs of side values in $`Z_1\times Z_2`$ is at most

~~~math
                         \exp(O(D\ln(2M))).                           \tag{5}
~~~

Indeed add one representative pair of every member of $`X_1+X_2`$ to each such pair. The new total recovers the representative and therefore both original side values. By (3) and (4), using that $`X_i+Z_i`$ is a translate of $`(2M+1)\cdot X_i`$,

~~~math
   \#\{\text{pairs in the fiber}\}
            \le\frac{|X_1+Z_1|\,|X_2+Z_2|}{|X_1+X_2|}
            \le\exp(O(D\ln(2M))).
~~~

All intervals can be translated since $y\ne0$. In particular (5) applies to a sum of shifted copies with integral coefficients of the same binary word. One can take $M$ equal to the sum of the absolute coefficients, since at a cut every position receives at most that total weight.

## Recovering blocks of the common input

The output support in (1) lies in the sum of one copy and all the scalar copies with coefficients $`c_i`$ of the binary set on $[-a,N+b)$. By (3) and (4) its log size is at most $S+rs+O(BD)$. To bound the largest fiber fix the output $z=u+\lambda v$. Each value of $v$ determines $u$.

Take first $`b>0`$. Choose $`0\le h<g\le b`$ so that the terms of $f$ with exponents strictly above $b-g$ have exponents at least $b-h$. Their sum evaluated at $y$ is a nonzero scalar $`\lambda_+`$ by the hypothesis. We will recover the last $b$ positions of a representative of $v$, in the sense of bounding the number of possible lists of block values, by paying at most

~~~math
                          O\left(\left\lceil\frac bg\right\rceil
                                  (BD+hs)\right)                      \tag{6}
~~~

in log count.

Partition $[N-b,N)$ into successive intervals of length $g$ starting on the left, shortening the final one if needed. In each such interval $[l,l+w)$ first record the binary value of the initial $\min(h,w)$ positions, with the original powers as weights. This costs at most $hs+O(D)$ per interval by (3). For each block value use a fixed representative word. One may always change a representative within an interval without changing $v$ or the total.

Process the intervals from right to left. When $`w>h`$, cut the entire output at exponent $l+b\ge N$, putting that exponent on the right side. By (5) there are at most $\exp(O(BD))$ possibilities for the value on the right. All terms involving $u$ and all terms from input sites strictly below $l$ lie to the left. Terms from positions at least $l+w$ and from the recorded initial part are known. On the remaining positions $[l+h,l+w)$, a shift by at least $b-h$ lands on the right, while a shift by at most $b-g$ lands on the left. Thus after subtracting the known terms, the right side is precisely $`\lambda_+`$ times the value of these remaining positions. The scalar is invertible. Recording that value now lets us fix its representative for the next step. This proves (6).

The first $a$ positions are treated by the same argument with $y$ inverted and $f(X)$ replaced by $f(X^{-1})$. Indeed reversing the input words multiplies the old values by $y^{1-N}$, and the reversed multiplier has the same $S,D$. The two recovered portions are disjoint. The middle portion costs at most $(N-r)s+O(D)$ by (3). This proves the fiber upper bound with the two costs (6). The separated case follows by choosing $h=0$ on both sides and taking $g$ equal to the indicated distance.

For the general case put $L=BD/s$. We can assume $`L<N`$ since otherwise (1) is trivial. Form the increasing list

~~~math
       0=h_1\lt h_2<\cdots\lt h_j\lt h_{j+1}=b
~~~

of the distances from $b$ to the positive exponents, followed by $b$ itself. Here $j\le k$. Some consecutive pair $h,g$ satisfies

~~~math
                  \frac{L+g}{L+h}\ge(1+b/L)^{1/j}=R .
~~~

This pair meets the required condition on the leading terms. If $R\ge2$, (6) is $O(bs/R)$ since $(L+h)/g\le1/(R-1)$. If $`R<2`$ use the whole final portion at cost $`\ln|A_b|\le bs+O(D)`$. In both cases the cost is $O(E)$ since

~~~math
          b/R\le b(L/b)^{1/j}\le N(L/N)^{1/k}.
~~~

For the last inequality use $L\le N$ and $b\le N$. Apply the same estimate at the other end, omitting empty portions. This proves $\ln U(\lambda)\le S-rs+O(E)$. The output count times the maximum fiber size is at least $e^{2S}$, so the reverse bounds follow as well. For the probability assertion use the negative log peak $2S-\ln U(\lambda)$ and the log support as lower and upper bounds.

## A sharp bound for two terms

For two nonzero terms of equal absolute coefficient the error in (1) is $O(BD)$, even if the two exponents are arbitrarily close. This also holds upon adding a constant term of any size, charging it in $B$. Here we assume the two exponents are both nonzero. With one nonconstant term the bound already follows by taking $h=0$ and $g$ equal to the absolute exponent in (6). With two exponents of opposite signs, use that argument at each end.

By reversal it remains to handle

~~~math
          f(X)=c X^{r-g}(X^g+\eta)+d,\qquad
          0\lt g\lt r\le N,\quad \eta\in\{-1,1\},\quad p\nmid c .
~~~

Fix $u+f(y)v=z$ with $u,v\in A$. We may replace $u+dv$ by a single word $u'$ with integer digits of magnitude at most $`1+|d|`$. It suffices to count possible values of $v$. First record the value of its initial $N-r$ positions at cost $(N-r)s+O(D)$ in logs. Subtract their contribution under the two nonconstant terms. The remaining unknown part of $v$ is $y^{N-r}V$ with $`V\in A_r`$, and contributes only from position $N-g$ onwards. At the cut before this position, (5) gives at most $\exp(O(BD))$ possible low values of $u'$. Fix one, subtract it and divide by $y^{N-g}$. We now have a fixed total

~~~math
                   U+c(y^g+\eta)V=z',
~~~

where $U$ has length $g$ and digits bounded by $`1+|d|`$ in magnitude.

Put $J=\lfloor r/g\rfloor$. Multiply by the value at $y$ of the polynomial

~~~math
     Q(X)=\frac{X^{Jg}-(-\eta)^J}{X^g+\eta}
              =\sum_{i=0}^{J-1}(-\eta)^{J-1-i}X^{ig}.
~~~

The copies of $U$ in $Q(y)U$ occupy disjoint intervals through position $Jg-1$. The entire equation has width $r+Jg\le 2N$ and digits bounded by $`1+|d|+2|c|`$. At the cut before position $r$, only the term $cy^{Jg}V$ reaches the right side. Thus (5) determines the value of the last $Jg$ positions of $V$ up to $\exp(O(BD))$ possibilities. No inverse of $Q(y)$ is needed. Subtract their contribution in the original equation for $z'$. The remaining portion of $V$ has length $`r-Jg<g`$. A cut at $g$ now isolates its entire shift by $g$, at another cost $O(BD)$.

This gives $\ln U(f(y))\le (N-r)s+O(BD)$. The support upper bound in the proof of (1) already has error $O(BD)$, so both estimates follow. For instance, if $r=N$ and $f(X)=X^N-X^{N-g}$, **every** fiber has size at most $\exp(O(D))$ uniformly for $`1\le g<N`$.

## Products of signed binomials

Here is a class of dilates where no sparsity assumption is needed. Fix $1\le w\le r\le N$, a polynomial $F\in\mathbb Z[X]$ of degree $w$ and integers $c,d$ with $p\nmid c$. Suppose there is a polynomial $G\in\mathbb Z[X]$ such that

~~~math
          F(X)G(X)=\prod_{i=1}^{h}(X^{g_i}+\eta_i),\qquad
          \eta_i=\pm1,\quad g_i\ge1,\quad
          w'= \sum_i g_i\le 2N-r .
~~~

Then both estimates (1) hold for $\lambda=d+c y^{r-w}F(y)$, with error

~~~math
           O\left(D\big(\ln(2+|c|+|d|+\|F\|_1)
                   +h(h+\ln(2+|c|+|d|+\|G\|_1))\big)\right).           \tag{7}
~~~

Here $`\|\cdot\|_1`$ is the sum of absolute coefficients. In particular for $G=1$, $c=1$, $d=0$ the error is $O(h^2 D)$ even when the product has $2^h$ distinct terms. The endpoint nonvanishing tests of (1) are unnecessary here.

For the fiber bound, record the first $N-r$ sites of $v$ by their value as above. After removing their contribution the equation has the form

~~~math
           u'+c y^{N-w} F(y) V=z_0
~~~

with $u'$ of length $N$ and digit bound $`1+|d|`$, and $V$ binary of length $r$. Cut at $N-w$, using (5) at digit bound $`1+|d|+|c|\|F\|_1`$. The initial part of $u'$ costs at most the first logarithmic term in (7) times $O(D)$. Fix its value and remove it. Normalize by $y^{N-w}$ and multiply by $G(y)$ to obtain

~~~math
             U+c\prod_{i=1}^{h}(y^{g_i}+\eta_i)V=z_1 .
~~~

The word $U$ has length $w'$ and digit bound $`(1+|d|)\|G\|_1`$. No inverse of $G(y)$ is required.

It suffices to remove one binomial at a time. Write the remaining polynomial including $c$ as $(X^g+\eta)P(X)$ with $\deg P=t$. We have a fixed total

~~~math
            U_0+(y^g+\eta)Y,\qquad Y=P(y)V,
~~~

where $`U_0`$ has length $g+t$ and $Y$ has length $t+r$. Both have digits bounded in magnitude by $`M=(1+|d|)\|G\|_1+2^h |c|`$. Split $`Y=Y_0+y^tY_1`$ at $t$. The cut there in the entire equation costs $O(D\ln(2M))$ by (5), since $g+t+r\le w'+r\le 2N$. Its right side, divided by $y^t$, is

~~~math
                    U_1+(y^g+\eta)Y_1
~~~

where $`U_1`$ has length $g$ and digit bound $3M$. Indeed the part of $`(y^g+\eta)Y_0`$ reaching the right side extends at most $g$ positions into it. The preceding telescoping argument uses only that $`Y_1`$ has length $r$ and bounded digits. It determines $`Y_1`$ at cost $O(D\ln(2M))$, allowing digit bound $5M$ after multiplication. If $`g>r`$ a direct cut at $g$ suffices. Thus for each possible value $`Y_1`$ we have a fixed total

~~~math
                     -Y_0+P(y)V=y^t Y_1 ,
~~~

of the same form with one fewer factor, and $`-Y_0`$ has the required digit bound $M$. At the last step the constant polynomial $c$ determines $V$ exactly. This proves the fiber bound in (7), and (4) gives the support upper bound with the same error.

For example take $F(X)=1+X^g+\cdots+X^{(m-1)g}$ with $m\ge2$ and $mg\le r$. Use $G(X)=X^g-1$ and $h=1$. For $c=1,d=0$, (7) gives error $O(D\ln(2m))$ for the sum of $m$ successive powers at step $g$ ending at $r$.

## A saving from a gap in one relation

Take any relation $`\sum_{i\in I} c_i y^i=0`$ with $`k=|I|\ge2`$ distinct integer exponents and nonzero integer coefficients. Suppose there are consecutive exponents $`i_0<i_1`$ across which the part up to $`i_0`$ has nonzero value $v$. This holds at every gap of a primitive relation, meaning one with no proper nonempty vanishing part. Suppose the exponent span is less than $2N$. Take any integer

~~~math
        1\le g\le\min\{i_1-i_0,\ 2N-(\max I-\min I)\}.
~~~

Write $`M(g)=\max_l\sum_{i\in I\cap[l,l+g)} |c_i|`$. Then

~~~math
                  \boxed{g s\ll D\ln(2M(g)).}                        \tag{8}
~~~

Multiply the split relation by a binary sum from $`A_g`$. The two parts remain disjoint and the combined width is at most $2N$. At the cut before $`i_1`$ the left value is $v$ times the chosen sum and the total is zero. Distinct sums give distinct left values. Each new coefficient has magnitude at most $M(g)$. Thus (5) gives $`\ln|A_g|\ll D\ln(2M(g))`$ and (3) proves (8).

In particular for signed relations on a span at most $N$, take $g$ to be the full gap. Then $M(g)\le\min(g,k)$. Every primitive signed relation there has span $O(k\ln(2k)D/s)$. If any gap is at least $\epsilon N$, (2) and (8) give a saving $\gg\epsilon/\ln(2k)$ in the two-count test. If no interval of $g$ sites has more than $m$ terms, the saving is $\gg\epsilon/\ln(2m)$ irrespective of the total number of terms.

More generally if all coefficients have magnitude at most $R\ge1$, every such gap satisfies

~~~math
                g\ll (D/s)\ln(2+R D/s).
~~~

Indeed with $t=gs/D$ we have $t\ll\ln(2RDt/s)$ by (8), so the claim follows by absorbing $\ln t$ for large $t$. In particular a gap of size $\epsilon N$ is impossible if $D\ln(2RN)=o(S)$ at fixed $`\epsilon>0`$, even in a relation with a linear number of terms.

The estimates restrict all near-maximizers of the two-count test. They do not force a discrepancy in (1) or a relation with a sufficiently large gap in (8).
