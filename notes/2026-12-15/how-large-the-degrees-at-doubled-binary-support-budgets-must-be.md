# How large the degrees at doubled binary support budgets must be

Let $`Y_t(\alpha)`$ count the distinct sums of subsets of $`1,\alpha,\ldots,\alpha^{t-1}`$ for a nontorsion algebraic unit $`\alpha`$. For each integer $`j\ge1`$, let $`L_j`$ be the largest width $`t`$ at which some unit has $`Y_t(\alpha)\le2^j`$. At $`j=2^m`$ write $`d_m`$ for the least degree of a unit meeting the budget at width $`L_{2^m}`$. Every one of these numbers has a finite exact calculation.

An unbounded sequence of degrees can suffice for a uniform positive rate. More precisely,

~~~math
 \sum_{m\ge1}\frac{(m+1)d_m}{2^m}<\infty
 \quad\Longrightarrow\quad
 \inf_\alpha\inf_{t\ge1}\frac{\log Y_t(\alpha)}t>0 .
 \tag{1}
~~~

The infimum here runs over the specified units and positive integer widths. For example, a bound $`d_m\le C 2^m/m^{2+\epsilon}`$ for any fixed $`C,\epsilon>0`$ suffices. If the uniform rate vanishes, then for every $`\epsilon>0`$ the ratios $`d_m m^2(\log m)^{1+\epsilon}/2^m`$ are unbounded. The estimate in (1) for the unrestricted maximizers remains open.

There is an effective version using one budget calculation. Suppose a proof gives $`M\ge1`$ and $`0\le E\le1/2`$ such that

~~~math
                 \sum_{m\ge M}\frac{(4m+7)d_{m+1}}{2^m}\le E .
 \tag{2}
~~~

Compute $`L_{2^M}`$ by the procedure below and set

~~~math
             c=\frac{2^M\log2}{L_{2^M}}\exp(-2E-2^{1-M}).
 \tag{3}
~~~

Then $`Y_t(\alpha)\ge e^{ct}`$ for every unit and every width, and $`M(\alpha)\ge e^c`$ for their Mahler measures. Here $`M`$ in (2) is a budget index. A majorant with an effective summable tail gives (2) by increasing this index. The nonnegative degree sum can absorb occasional larger degrees according to the total cost they incur. [Ordinary support rate and its upper bound by log measure](a-finite-degree-test-from-binomial-differences-of-subset-sum-minima.md#the-integer-sequence-and-its-lower-growth)

## Computing the widths

One has $`j\le L_j\le 2^j-1`$. The lower bound follows from the number of words. For the upper bound, adjoining a nonzero power grows the support by at least one because translation by that power cannot preserve a finite set in characteristic zero. If a unit attains any width above $`j`$, it already has a pair of coincident words in its first $`j+1`$ sites. Thus its minimal polynomial is a factor of a nonzero signed polynomial of degree at most $`j`$. Strip initial monomials and factor these polynomials over the integers. Retain the monic irreducible noncyclotomic factors. Their constant coefficients have absolute value one. For each factor start at the singleton zero, append one power at a time using polynomial remainders, and stop the first time more than $`2^j`$ endpoints occur. The largest preceding width among the factors and the fallback width $`j`$ gives $`L_j`$. If $`L_j>j`$, retain the least degree among all factors that pass there. If $`L_j=j`$, a quadratic nontorsion unit attains it and no smaller degree is possible. This procedure needs at most $`2^j`$ stored endpoints per factor before the last update.

For example, the exact minima through width 48 give $`(L_1,L_2,L_4,L_8,L_{16})=(1,2,4,10,28)`$. The minimum counts at widths 10 and 11 are 196 and 282, and at widths 28 and 29 they are 56,171 and 74,970. Thus the integer excesses $`L_{2j}-2L_j`$ at the first four doubled budgets are $`0,0,2,8`$. [Certified width minima](binary-subset-sum-minima-through-width-48.md)

## The exact sum of the width increases

Put $`s(\alpha)=\inf_{t\ge1}t^{-1}\log Y_t(\alpha)`$ and $`s_*=\inf_\alpha s(\alpha)`$. Concatenation and subadditivity give $`t^{-1}\log Y_t(\alpha)\to s(\alpha)`$. If a unit meets budget $`j`$ at width $`L_j`$, it meets budget $`qj`$ at width $`qL_j`$ for every positive integer $`q`$. Consequently $`L_k\ge\lfloor k/j\rfloor L_j`$, and $`L_k/k`$ tends to $`\sup_j L_j/j`$. This supremum equals $`\log2/s_*`$, interpreted as infinity at zero. Indeed $`s_*L_j\le j\log2`$, while every fixed source meets budget $`j`$ at width $`\lfloor j\log2/(s(\alpha)+\delta)\rfloor`$ for every $`\delta>0`$ and all sufficiently large $`j`$. Taking the limits gives the reverse inequality. Telescoping along the powers of two yields

~~~math
 \frac{\log2}{s_*}=
      L_1+\sum_{m\ge0}2^{-m-1}\big(L_{2^{m+1}}-2L_{2^m}\big).
 \tag{4}
~~~

All summands are nonnegative. To obtain (1) we bound the *relative* increases in (4) by the degrees of the units that attain the larger widths.

## The finite-width cost of joining two blocks

For every algebraic unit of degree $`d`$ and every $`t\ge1`$,

~~~math
     0\le\log Y_t(\alpha)-t s(\alpha)\le d\log(6t).
 \tag{5}
~~~

Write $`A_t`$ for its endpoint set. In a fiber of $`(u,v)\mapsto u+\alpha^t v`$ on $`A_t\times A_t`$ fix $`(u_0,v_0)`$. The carry $`h=\alpha^{-t}(u-u_0)=v_0-v`$ determines the pair. It is an algebraic integer all of whose conjugate moduli are at most $`t`$. At an expanding embedding use the difference on the first block divided by $`\alpha^t`$, a sum of $`t`$ signed negative powers. At every other embedding use the difference on the second block. Distinct such integers differ by a nonzero algebraic integer and hence by at least one in the maximum norm of the Minkowski embedding, by the integral norm. The disjoint interiors of their translates of the half unit ball fit in the ball of radius $`t+1/2`$. Volumes in real dimension $`d`$ give at most $`(2t+1)^d`$ choices. Thus $`Y_{2t}\ge Y_t^2/(2t+1)^d`$. At the widths $`2^it`$, sum the resulting logarithmic inequalities with weights $`2^{-i-1}`$. Since $`2^{i+1}t+1\le 3t2^i`$ and $`\sum_{i\ge0}i2^{-i-1}=1`$, the total normalized cost is at most $`d\log(6t)`$. The dyadic limit gives (5).

Take $`j=2^m`$, $`N=L_{2j}`$, $`t=L_j+1`$, and let $`\alpha`$ be a witness of degree $`d_{m+1}`$ at $`N`$. The width $`t`$ exceeds the smaller budget at this unit, while $`s(\alpha)\le 2j\log2/N`$. Therefore (5) gives the finite inequality

~~~math
      d_{m+1}\log_2(6t)>j\left(1-\frac{2t}{N}\right).
 \tag{6}
~~~

In particular, two finite budget widths bound the degree of **every** witness at the larger width from below if $`N>2(L_j+1)`$.

## An absolute bound for the logarithm in (6)

For $`j\ge2`$ we have

~~~math
            L_j\le 2j\log2\left(1+\frac{\log^3(3j)}4\right).
 \tag{7}
~~~

If $`L_j>j`$ use a witness of degree $`d\le j`$. Put $`H=\log M(\alpha)`$. Voutier gives $`H>2/\log^3(3d)`$, and the native largest-atom estimate gives $`\log Y_t\ge t(1-e^{-2H})/2`$ at every width. Since $`1/(1-e^{-x})\le1+1/x`$ for $`x>0`$, inserting the budget gives (7). The case $`L_j=j`$ satisfies (7) directly. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) · [Native largest-atom inequality](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision)

For $`m\ge1`$ we have $`t=L_j+1\le L_{2j}`$ since $`L_{2j}\ge2L_j`$. Also $`\log(6j)<2(m+1)`$ for $`j=2^m`$. Equation (7) therefore gives $`6t\le 6L_{2j}< 102\,2^m(m+1)^3`$. Taking binary logarithms and using $`m+1\le2^m`$ proves $`\log_2(6t)\le4m+7`$.

Put $`X_m=L_{2^m}/2^m`$ and $`a_m=(4m+7)d_{m+1}/2^m`$. Equation (6) yields $`(1-a_m)X_{m+1}\le X_m+2^{-m}`$. Since $`X_m\ge1`$, whenever $`a_m\le1/2`$,

~~~math
        \log X_{m+1}-\log X_m\le 2^{-m}+2a_m.
~~~

In (1) the sum of the $`a_m`$ converges by shifting indices, hence the $`X_m`$ have bounded logarithms and (4) gives $`s_*>0`$. Under (2) each tail term is at most $`1/2`$, and summing gives $`\log2/s_*\le X_M\exp(2E+2^{1-M})`$. This proves (3).

## One real singularity of the degree generating function

Consider the ordinary generating function

~~~math
                    D(z)=\sum_{m\ge1}d_m z^m .
~~~

It converges for $`|z|<1/2`$ because $`d_m\le2^m`$ for $`m\ge1`$. If the uniform binary growth rate vanishes, this series has both boundary properties

~~~math
          \lim_{r\uparrow1/2}(1-2r)D(r)=0,\qquad
          \lim_{r\uparrow1/2}D'(r)=+\infty.                         \tag{8}
~~~

Thus proving that $`D`$ is meromorphic in a neighborhood of the single real point $`1/2`$ would suffice for a uniform positive gap. This permits a pole there. The first limit rules out any such pole under failure of the gap, and the second rules out a regular point. In particular any proved constant-coefficient linear recurrence for the $`d_m`$ beyond a specified index would suffice. Establishing this continuation or an appropriate real-axis bound is open.

To see the first property, put $`j=2^m`$, $`d=d_m`$, $`N=L_j`$. The list of powers contains $`\lfloor N/d\rfloor`$ disjoint rational bases. Their binary support has at least $`(1+\lfloor N/d\rfloor)^d`$ points. Indeed the number of distinct subset sums dominates the number of independent sublists by deletion and contraction along a nonzero vector. At rank $`i`$, each unused basis direction outside the span extends an independent selection, giving at least $`\lfloor N/d\rfloor(d-i)`$ choices. Counting the resulting unordered sublists and summing over their cardinalities proves the bound. Hence

~~~math
               d\log_2(1+\lfloor N/d\rfloor)\le j .
~~~

If $`s_*=0`$, then $`N/j\to\infty`$ by (4) and $`d\le j`$, so $`d_m/2^m\to0`$. Abel averaging proves the first limit in (8). By (1) the nonnegative series $`\sum m d_m/2^m`$ must diverge. Taking radial limits in the derivative gives the second limit. [Disjoint-basis support bound and deletion proof](an-explicit-all-prime-bound-for-ordinary-binary-words.md)

A measured positive pole amplitude gives a quantitative alternative to (2). If $`\limsup_{r\uparrow1/2}(1-2r)D(r)\ge\eta>0`$, then $`\limsup_m d_m/2^m\ge\eta`$ by the same geometric averaging. Necessarily $`\eta\le1`$. Along a subsequence where $`d/j\ge\eta-o(1)`$, the basis bound gives $`N/j<(d/j)2^{j/d}\le2^{1/(\eta-o(1))}`$. Since $`L_j/j`$ has a limit, this proves $`s_*\ge 2^{-1/\eta}\log2`$.

For a proved recurrence with rational coefficients that are constant in $`m`$, compute the reduced rational function $`D`$ from the recurrence and its finite initial values. A pole at $`1/2`$ is necessarily simple since $`0\le D(r)\le(1-2r)^{-1}`$ on the positive radius. Its amplitude is the positive rational $`\eta=\lim_{r\uparrow1/2}(1-2r)D(r)`$, so the preceding bound applies. In the regular case positivity and radial limits give the exact total

~~~math
        \sum_{m\ge1}\frac{(4m+7)d_{m+1}}{2^m}
                    =4D'(1/2)+6D(1/2)-7d_1.
~~~

Subtract computed terms successively until the remaining rational tail is at most $`1/2`$. The procedure terminates and supplies $`M,E`$ for (3).

A finite second derivative gives a stopping index directly. More generally suppose the values $`D(1/2)`$, $`D'(1/2)`$ and $`D''(1/2)`$ are given as certified finite radial limits, for instance by a proved algebraic generating function and its specified branch. Positivity and termwise differentiation before taking the radial limits give

~~~math
 T=2D''(1/2)+3D'(1/2)-6D(1/2)
   =\sum_{m\ge1}\frac{m(4m+7)d_{m+1}}{2^m}.
~~~

Indeed $`m(4m+7)=4n(n-1)+3n-3`$ at $`n=m+1`$, and the term at $`n=1`$ vanishes. Set $`M=\max(1,\lceil 2T\rceil)`$. The tail in (2) is at most $`T/M\le1/2`$. Any certified finite upper bound on $`T`$ can replace $`T`$ in the choice of $`M`$. One finite budget calculation in (3), with $`E=1/2`$, now gives the margin.
