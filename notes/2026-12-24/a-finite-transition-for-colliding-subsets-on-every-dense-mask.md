# A finite transition for colliding subsets on every dense mask

## A bound from the binary count and the possible prefix readings

Take any ordered list $`x_1,\ldots,x_m`$ in an abelian group. Suppose the number of distinct subset sums is at most $\exp(mh)$. We can use any such upper bound. For each $r$ group its $r$-subsets by sum and write $`b_i`$ for the nonempty class sizes. Let

~~~math
          P_r=\sum_i b_i^2,\qquad
          R_r=\frac{P_r}{\binom mr}.
~~~

Thus $`R_r`$ is the mean size of the class containing a uniform subset. A uniform ordered pair $(A,B)$ counted by $`P_r`$ samples each class with probability $`b_i^2/P_r`$. Put $`J=|A\setminus B|`$.

For each cut $0\le l\le m$ count the possible sums $`\sum_{i\le l} v_i x_i`$ where $`v_i\in\{0,\pm1\}`$ and $`\sum_{i\le m}v_i x_i=0`$. Let $K$ be the largest of these counts. Define

~~~math
         \boxed{\displaystyle
         \rho(h)=\frac{1-\sqrt{1-(e^h-1)^2}}2
                  =\frac{h^2}4\left(1+h+\frac56 h^2+O(h^3)\right).} \tag{1}
~~~

**Theorem.** Suppose $h\to0$ and take any $\delta>0$ tending to zero such that

~~~math
         \ln(2mK)=o(m h^2\delta^2).
~~~

For fixed real $c$, let $r/m=\rho(h)(1+c\delta+o(\delta))$. Then

~~~math
       \boxed{\begin{aligned}
             \liminf\frac{\ln R_r}{r\delta^2}&\ge\frac12(c_+)^2,
             \\ \limsup\frac{\ln\Pr(J\le b\delta r)}{r\delta^2}
                            &\le-\frac12(c-b)_+^2\qquad(b\ge0).
       \end{aligned}}                                                 \tag{2}
~~~

Here $b$ is fixed and $`y_+=\max(y,0)`$. The upper bound at $b=0$ restates the first line. These are one-sided bounds. They locate a scale by which large classes and substantial changes are forced. An earlier transition is still possible.

In particular, for $c>0$, $`0<a<c^2/2`$ and $`0\le b<c`$, all but an exponentially small fraction of the pairs, on scale $r\delta^2$, have **both** $`b_i\ge\exp(a r\delta^2)`$ for their class and $J>b\delta r$. Indeed the fraction in smaller classes is at most $`\exp(a r\delta^2)/R_r`$.

The formula differs from the [window for ordered lists with repetitions](primitive-returns-at-several-expanding-conjugates.md#inside-a-window-of-relative-width-h). Here there are no repeated sites on either side. There is no lower restriction on the relative width $\delta$ other than the error in terms of $K,m$. The key combinatorial step is an entropy bound for the intersection of two independent supports.

## Two cuts give concavity to finite accuracy

For any integers $0\le i\le j\le k\le m$, $`i<k`$, we have

~~~math
       \ln P_j \ge
         \frac{k-j}{k-i}\ln P_i+\frac{j-i}{k-i}\ln P_k
                         -C\ln(2mK).                                \tag{3}
~~~

We first prove this at an integer midpoint. Take two returning pairs of subsets, one of size $i$ on each side and the other of size $k$ on each side. Arrange the four indicator rows in two layers, each layer containing a left and a right row. At each position form the vector in $\mathbb R^2$ of second layer minus first layer bits, componentwise for left and right. Extend it constantly over the corresponding unit interval in $[0,m]$. We can choose a single interval on which the integral is exactly half the full vector integral.

Here is a direct proof of the last fact. Write $F(t)$ for the cumulative integral and $w=F(m)/2$. If $w=0$ use an empty interval. Otherwise consider $F(v)-F(u)-w$ on the triangle $0\le u\le v\le m$. On the side $u=0$ the path runs from $-w$ to $w$, and on the side $v=m$ it traces the negative of that path from $w$ to $-w$. The diagonal is constant. If the map never vanished, the boundary would have odd winding number around zero, since the first path changes argument by an odd multiple of $\pi$. It would also have winding number zero by contracting inside the triangle. This contradiction proves the assertion.

Exchange the two layers on the full columns inside this interval. At the at most two boundary columns we can choose the exchanges separately in the left and right rows. For each row the remaining desired transfer is an integer obtained as a fractional sum of the boundary differences, which belong to $`\{0,\pm1\}`$. Every integer in that range is attained by a subset of them. Thus the output has $j=(i+k)/2$ sites on each side of each layer.

Record the integer boundaries, the original bits and the exchanges at the boundary columns. This gives polynomially many choices in $m$. Also record the signed prefix readings of each original layer at both ends of the full columns, costing at most $K^4$. These data determine each output layer's left sum minus right sum, because each input layer had difference zero. At a fixed difference the number of ordered pairs of $j$-subsets is at most $`P_j`$ by Cauchy–Schwarz applied to the class sizes and their translate. The exchange is reversible given its data. This proves $`P_iP_k\le (2mK)^C P_j^2`$.

For general $j$, subtract the linear interpolant on $[i,k]$ and take a site of maximal deficit $D$ below that line. If interior it is the midpoint of the nearer endpoint and an integer in the same interval. The midpoint estimate gives $2D\le D+C\ln(2mK)$, proving (3).

## The common tangent

Use the binary entropy $B(v)=-v\ln v-(1-v)\ln(1-v)$ with endpoint values zero. The diagonal and Cauchy–Schwarz bounds give, at $v=j/m$,

~~~math
              \ln P_j\ge m\max(B(v),2B(v)-h)-O(\ln(2m)).
~~~

For $`0<h<\ln2`$ let $t$ be the unique number in $(0,1)$ satisfying

~~~math
         2\ln(1+t)-\ln(1+t^2)=h.
~~~

The derivative on this interval is positive. The curves $B(v)$ and $2B(v)-h$ have a common tangent $T(v)$ at the respective densities

~~~math
          \rho=\frac{t^2}{1+t^2},\qquad y=\frac{t}{1+t},
          \qquad
          T(v)=\ln(1+t^2)-2v\ln t.
~~~

Indeed $2\sqrt{\rho(1-\rho)}=e^h-1$, giving (1). In particular $y\sim h/2$. Let $l$ and $k$ be the nearest integers to $m\rho$ and $my$. The two lower bounds at those sites give

~~~math
        \ln P_l\ge mT(l/m)-O(\ln(2m)),\qquad
        \ln P_k\ge mT(k/m)-O(\ln(2m)).                                \tag{4}
~~~

The integer rounding costs $O(1)$ by $B''(v)=-1/(v(1-v))$ and $m\rho\to\infty$. Apply (3) between them. If $c>0$ then $`l<r<k`$ eventually, and at $v=r/m$,

~~~math
 \begin{aligned}
     \ln R_r
       &\ge m[T(v)-B(v)]-O(\ln(2mK))
       \\ &=\left(\frac{c^2}2+o(1)\right)r\delta^2 .
 \end{aligned}
~~~

The expansion follows from the same second derivative on the interval between $\rho$ and $v$. For $c\le0$ use $`R_r\ge1`$. This proves the first line of (2).

## An entropy inequality for signed returns

Let $`W_j`$ count signed returns having $j$ positive and $j$ negative sites, all distinct. Include $`W_0=1`$. For an absolute constant $C$,

~~~math
                 W_j^2\le e^{Cj}\sum_{a\le2j} W_a .                  \tag{5}
~~~

To see this, color the sites independently with two equally likely signs. Keep the returns whose signs agree with the colors at every occupied site. There is a coloring keeping at least $`4^{-j}W_j`$ returns. Fix it and take two retained returns independently and uniformly, the case of zero count being trivial. Their difference is again a signed return, since each site admits just one sign before subtraction. It is balanced and has at most $2j$ positive sites.

The difference and the intersection of the two supports determine both returns in their original order, since the colors are fixed. If $`p_i`$ is the occupancy probability at site $i$, the intersection has entropy at most

~~~math
                   \sum_i B(p_i^2)\le C\sum_i p_i=2Cj.
~~~

Indeed $B(x^2)/x$ stays bounded on $(0,1]$. Entropy subadditivity for the difference and the intersection proves (5). In particular there is no factor of $\ln(m/j)$ in the cost of recording the intersection.

Write $`C_{r,j}`$ for the contribution to $`R_r`$ of pairs with $J=j$. For $r\le m/4$,

~~~math
       C_{r,j}=W_j w_{r,j},\qquad
         w_{r,j}=\frac{\binom{m-2j}{r-j}}{\binom mr}
                     =\frac{(r)_j(m-r)_j}{(m)_{2j}}
                                      \qquad(0\le j\le r).            \tag{6}
~~~

The falling factorial counts follow by choosing the common positions off the signed return. We have $`w_{r,j}\le(r/m)^j`$ by replacing $m-2j$ by $m-j$ in the numerator. Also $`w_{r,a}\ge(r/(4m))^a`$ for $a\le r/2$. Thus for $0\le j\le r/4$,

~~~math
                   C_{r,j}^2\le e^{C'j} R_r .                        \tag{7}
~~~

Indeed multiply (5) by $(r/m)^{2j}$ and use the lower bound in (6) for each $a\le2j$. This estimate uses only the additive group and the list. It does not use $K$.

## The probability of nearly complete agreement

We need only the case $d=c-b>0$. If $`\ln R_r\ge r\delta/\sqrt h`$, (7) gives

~~~math
      \Pr(J\le b\delta r)\le (r+1)\exp(C b\delta r-\tfrac12\ln R_r).
~~~

The log divided by $r\delta^2$ then tends to $-\infty$. This deals with classes much larger than the diagonal prediction, even when $\delta$ is extremely small.

Otherwise put $s=r-\lfloor d\delta r\rfloor$ and $v=r/m$. We have

~~~math
                 \ln P_r\le m T(v)+r\delta/\sqrt h
~~~

since $T$ is tangent from above to $B$. Use (3) on $[s,k]$ at $r$, where $k$ is the high-density contact in (4). Rearranging gives

~~~math
 \begin{aligned}
          \frac{\ln P_r-\ln P_s}{r-s}
            &\ge \frac{\ln P_k-\ln P_r}{k-r}
                  - O\left(\frac{\ln(2mK)}{r-s}\right)
            \\ &\ge -2\ln t-o(\delta).
 \end{aligned}
~~~

Here $r/(k-r)=O(h)$ makes the loss from $r\delta/\sqrt h$ only $O(\delta\sqrt h)$ in the slope. The finite errors are $o(\delta)$ by hypothesis. On the other hand, uniformly between $s/m$ and $r/m$ the second derivative of $B$ is $-(1+o(1))/\rho$. Using $B'(\rho)=-2\ln t$ and the two densities $\rho(1+(c-d)\delta+o(\delta))$ and $\rho(1+c\delta+o(\delta))$ gives

~~~math
          \frac{\ln\binom mr-\ln\binom ms}{r-s}
                    =-2\ln t-(c-d/2)\delta+o(\delta).
~~~

Consequently $`\ln(R_s/R_r)\le(-cd+d^2/2+o(1))r\delta^2`$. For every $j\le b\delta r$ the weights in (6) satisfy

~~~math
             \frac{w_{r,j}}{w_{s,j}}
                    \le\frac{(r)_j}{(s)_j}
                    \le \exp\big((bd+o(1))r\delta^2\big)
~~~

by summing $\ln(1+(r-s)/(s-i))$ over $`0\le i<j`$. Multiply by $`C_{s,j}`$ and sum over these $j$. Division by $`R_r`$ gives the second line of (2), since $-cd+d^2/2+bd=-d^2/2$.

## The prime cycle on every dense mask

Let $p$ be an odd prime, $`n=\lceil\log_2p\rceil`$ and $x$ of order at least $n$ modulo $p$. Let $S$ be the natural logarithm of the total number of distinct binary sums on the first $n$ powers. Take any subset of $m\ge\eta n$ sites for fixed $\eta>0$, in increasing order, and use $h=S/m$. The preceding arguments now use only finite quantities defined from the prime and the multiplier. The mask's own log count divided by $m$ is also admissible in place of $h$.

If uniform growth fails, the [arbitrarily long reductions](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list) yield sequences on which (2) holds simultaneously on **every** such mask with $\delta=h^a$ for any fixed $a>0$. Indeed these reductions have $S/n\sim H\to0$ at units of degree $D$, and the widths may be taken so large that $D\ln(20n)=o(nH^{2+2a})$. One sequence can accommodate every fixed $a$ by diagonal choice.

To check the prefix condition, each signed return lifts to a zero at the unit, by the integer norm bound on these reductions. At a cut at original exponent $l$, shift the signed prefix back by the unit to the power $-l$. This is an algebraic integer. On each conjugate of modulus at least one use the shifted prefix to bound its modulus by $n$. On each other conjugate use the negative of the shifted suffix instead, with the same bound. Subdividing real coordinates and the real and imaginary components for one member of each complex pair into intervals of length $1/4$ gives at most $(20n)^D$ possible readings by the norm lower bound. Hence $\ln(2mK)\ll D\ln(20n)$ uniformly, as required. The mask's own log count divided by $m$ also works on these reductions. To check the lower bound, work at the unit and take a much longer width $N$ with $N/n\to\infty$ and binary log count $(1+o(1))NH$, using the same arbitrarily long reductions at the given units. Choose a uniform word among the lexicographically first representatives of its sums, one for each sum. On any coordinate subset its possible restrictions have distinct sums. Otherwise replacing a later restriction inside its own representative by an earlier one would make that representative lexicographically smaller. Apply this to each intersection of a translated mask with $[0,N)$. Its restriction entropy is at most the mask's log count since translation scales the reading. Every coordinate occurs in $m$ intersections and at most $N+n$ translations meet the interval. By the entropy chain rule the sum of the restriction entropies is at least $m$ times the entropy of the full word, since restricting earlier coordinates only decreases the conditioning information. Hence the mask's log count per site is at least $(1-o(1))H$. The original reduction preserves its sums exactly.

For example, **uniform exponential growth is equivalent** to the following assertion. There exists $`0<\eta<1/4`$ such that at every sufficiently large eligible input with $S\le\eta^2 n$, some mask of size $m\ge\eta n$ satisfies

~~~math
     R_r\le \exp(r h^2/4),\qquad
        h=S/m,\qquad r=\lfloor m\rho(h)(1+h)\rfloor                   \tag{8}
~~~

whenever $r\ge1$. In place of the bound on $`R_r`$, one can require $\Pr(J\le hr/2)\ge\exp(-r h^2/10)$ under the uniform pair law. Uniform growth allows a smaller $\eta$ making the premise empty. Under failure, the long reductions with $\delta=h$ have $r h^2\to\infty$ uniformly on all the allowed masks, and the two bounds in (2) give constants $1/2$ and $-1/8$ at $c=1,b=1/2$, contradicting either test. Establishing either test remains open.

## The same window for every fixed integer order

Here $d$ denotes a fixed integer at least two, independent of the temporary slope parameter $c-b$ above. Count ordered $d$-tuples of equal-sum $r$-subsets, with no exclusions, and put

~~~math
       P_r=\sum_i b_i^d,\qquad R_r=P_r/\binom mr,\qquad
                    J=r-\left|\bigcap_{i=1}^d A_i\right|
~~~

under the uniform tuple law. Replace $\rho$ in (1) by

~~~math
 \boxed{\displaystyle
    \rho_d(h)=\frac{t^d}{1+t^d},\qquad
         d\ln(1+t)-\ln(1+t^d)=(d-1)h,\qquad 0\lt t<1 .}                 \tag{9}
~~~

Then **both bounds in (2) hold unchanged** at $`r/m=\rho_d(h)(1+c\delta+o(\delta))`$ provided $\ln(2mK)=o(mh^d\delta^2)$. In particular $`\rho_d(h)\sim((d-1)/d)^d h^d`$. For $d\ge3$ the relative correction is $`(d-1)h/2+O_d(h^2)`$ by expanding (9). The function on its left increases strictly from zero to $(d-1)\ln2$. This gives a one-sided finite counterpart to the [integer-order transition under tightness](several-subsets-with-the-same-sum-and-the-critical-rank.md). The width choice on long prime reductions can again accommodate every fixed $d$ and $\delta=h^a$ simultaneously.

For (3) the two layers now have $d$ rows each. At most $d$ cuts suffice. Indeed for the vector of bit differences, take $z$ on the unit sphere in $\mathbb R^{d+1}$ and integrate on consecutive intervals of lengths $`m z_i^2`$, multiplying each integral by the sign of $`z_i`$. This gives a continuous odd map to $\mathbb R^d$, which has a zero by Borsuk–Ulam. Swap the layers on the positive intervals, rounding the at most $d$ cut columns independently in each row as before. Each row has an integer transfer left over that lies between the sums of all negative and all positive boundary differences, so it can be achieved. Record the cut data, the boundary bits and the prefix readings of the $d-1$ signed differences from the first row of each layer. This costs $`\exp(O_d(\ln(2mK)))`$ possibilities. At any prescribed vector of differences of the row sums the number of $d$-tuples of $j$-subsets is at most $`P_j`$, by Hölder applied to $d$ translates of the class-size function. This proves (3) with constants depending on $d$.

The two elementary lower curves are now $B(v)$ and $dB(v)-(d-1)h$. The common tangent is $\ln(1+t^d)-dv\ln t$ with contacts $`\rho_d(h)`$ and $t/(1+t)$. The argument for (4) and the first bound in (2) is unchanged.

### Doubling residual tuples without a loss from the row sizes

A residual tuple consists of $d$ equal-sum $j$-subsets with empty total intersection. Let $`W_j`$ count them. If its union has size $u$ then its contribution to $`C_{r,j}`$ is

~~~math
          w_{r,j,u}=\frac{\binom{m-u}{r-j}}{\binom mr}
                 =\frac{(r)_j(m-r)_{u-j}}{(m)_u}
                 \le (r/m)^j ,
                        \qquad j\le u\le dj .
~~~

For $r\le m/(8d)$ and $j\le r/4$ we claim

~~~math
                       C_{r,j}^2\le e^{O_d(j)}R_r .                 \tag{10}
~~~

Take two independent uniform residual tuples when $`W_j>0`$. Call a site occupied when it appears in at least one row of a tuple. At sites occupied by **both** tuples record their locations and the full patterns of both tuples, then delete those sites from both. If $`p_i`$ is the occupation probability of a site then $`\sum_i p_i\le dj`$. The record has entropy at most

~~~math
          \sum_i \big(B(p_i^2)+2d(\ln2)p_i^2\big)=O_d(j).
~~~

Combine the surviving tuples row by row by union. The supports of the two survivors are disjoint, so the combined tuple still has empty total intersection. Given the record and the combined tuple, the input can be specified by choosing the source tuple at each remaining occupied site, costing at most $2dj$ bits. Thus the conditional entropy of the combined tuple given the record is at least $`2\ln W_j-O_d(j)`$. Some fixed record therefore admits at least $`W_j^2 e^{-O_d(j)}`$ different combined tuples.

For this record, the row sizes $`2j-h_i`$ and the differences of the row sums are fixed, since all deleted locations and row memberships are known. To equalize the sizes, choose **one fixed collection** of pairwise disjoint padding sets of sizes $`h_i`$ avoiding the union of each tuple we retain. Such a collection preserves a fraction at least $`e^{-O_d(j)}`$ of the tuples. Indeed a uniformly random collection has at most $2dj$ sites to place and each tuple has at most $2dj$ forbidden sites, so successive draws avoid those sites with probability at least $1/2$ each. Average over this choice. The padding is fixed thereafter, so the new differences are still prescribed, and all sizes are exactly $2j$. The total intersection is still empty.

Now add any $r-2j$ common sites off the padded support. The common sites are recovered by intersecting all rows and the padding is known. This construction is injective in the combined tuple and the common sites. Apply Hölder, with every row of size $r$ and with just one prescribed difference vector. We obtain

~~~math
       P_r\ge W_j^2 e^{-O_d(j)}\binom{m-2dj}{r-2j}.
~~~

The binomial factor divided by $\binom mr$ is at least $`e^{-O_d(j)}(r/m)^{2j}`$ by the falling factorial formula. This proves (10).

Finally $`w_{r,j,u}/w_{s,j,u}\le(r)_j/(s)_j`$ for $`j\le s<r`$ in the relevant range. The proof of the second bound in (2) therefore applies termwise, using (10) in place of (7). In the slope comparison $`r/(k-r)=O_d(h^{d-1})=O_d(h)`$, so the same split at $`\ln R_r=r\delta/\sqrt h`$ suffices. No asymmetry of row sizes enters the estimate.
