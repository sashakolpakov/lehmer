# A dyadic summability test using five and ten copies

Only two fixed digit ranges and one minimum at each dyadic scale are needed. We prove an upper bound for every tail of the doubling costs and a matching lower bound after subtracting the limiting rate. This gives convergence with every power weight below one. The exponent one is the open case.

## The two sets

For each integer $j\ge7$ set $k=2^j$ and $n=k^3$. At each $n$-bit prime $p$ take each $x$ of order at least $n$. Form the distinct binary subset sums and then two sets in the same prime cycle,

~~~math
       A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad B=5A,\qquad B+B=10A .
~~~

These are sums of copies. Thus $B$ uses digits zero through five. Minimize

~~~math
                |B|\left(\frac{|B+B|}{|B|}\right)^{k^2}             \tag{1}
~~~

over all inputs, with the extra constant candidate $2^{n/2^{20}}$. This comparison uses integers after clearing denominators. Choose any winner, including either choice in a tie. Put

~~~math
        S_j=\ln|B|,\quad K_j=\ln\frac{|B+B|}{|B|},\quad
        u_j=\frac{K_j}{2^j},\qquad W_j=\frac{S_j}{n}+u_j .
~~~

For the constant candidate use $`K_j=0`$ and $`S_j=n\gamma`$, where $\gamma=2^{-20}\ln2$. The log minimum divided by $n$ is $`W_j`$.

**Theorem.** The positive numbers $`W_j`$ tend to a limit $h\ge0$. With absolute constants, for all sufficiently large $J$ and all choices of winners,

~~~math
          \boxed{\displaystyle
              \sum_{j\ge J}u_j\asymp W_J-h .}                       \tag{2}
~~~

Both sides can vanish. In particular $`\sum u_j`$ is finite without any assumption on the limit. For every real $`0\le s<1`$,

~~~math
           \sum_{j\ge J}\frac{u_j}{W_j^s}
                      \asymp\frac{W_J^{1-s}-h^{1-s}}{1-s}.                    \tag{3}
~~~

The following are equivalent.

1. For some absolute $\epsilon>0$ the original binary set $A$ has at least $e^{\epsilon n}$ elements at all sufficiently large bit lengths $n$, for every prime of that length and every multiplier of order at least $n$.
2. $h>0$.
3. The series $`\sum_j u_j/W_j`$ converges.
4. We have $`\liminf_{s\uparrow1}(1-s)\sum_j u_j/W_j^s=0`$.

Consequently a bound of $o(1/(1-s))$ for the sum along **any** sequence $s\uparrow1$ would suffice. Under failure, the normalized sum stays bounded away from zero. Even deleting the terms through $J=J(s)\to\infty$ with $(1-s)\ln J\to0$ leaves this lower bound under failure. Indeed (5) below and the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md) imply $`W_J\gg(\ln J/J)^3`$, so $`W_J^{1-s}\to1`$ in this range.

For assertion 3 one can equivalently ask that the Abel sums $`\sum_j z^j u_j/W_j`$ stay bounded as $z$ increases to one. The coefficients are nonnegative. In the nonconstant case they are the fractions of the log score (1) due to doubling. The upper bound in (3) grows as $s$ tends to one and leaves this equivalence unresolved.

There is also a pointwise test. If at each sufficiently large $j$ some winner satisfies

~~~math
 \boxed{\displaystyle
       |B+B|\le 2^{\lceil 9\cdot 2^j\lceil\log_2 j\rceil^3/j^4\rceil}
                          |B|,}                                    \tag{4}
~~~

then assertion 1 follows. Count the constant candidate as satisfying (4) whenever it wins.

## What a small score forces

Write $H=\ln M(\theta)$ and $d=\deg\theta$ for nontorsion algebraic units. Define

~~~math
               h=\inf\big(\{\gamma\}\cup\{H\}\big).
~~~

The equivalence of the first two assertions for this value is the [fixed unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit). We first establish two comparisons at all sufficiently large indices.

**Lifting the winner.** For every nonconstant winner there is such a unit with

~~~math
                H\le S_j/n,\qquad d\ll K_j .                        \tag{5}
~~~

Indeed $`K_j\le\gamma k`$ and $`S_j\le\gamma n`$. Use the [digit estimate (3)](../2026-12-22/the-entire-digit-alphabet-without-an-additive-error.md#a-doubling-estimate-on-a-mask) with the centrally symmetric set $B$. Its proof gives

~~~math
        \ln\left|\sum_{i=0}^{r-1} 2^i\mathbin{\cdot} B\right|
                    \le S_j+4r K_j ,
~~~

where the dot indicates scalar multiplication. In detail put $`D_r=\sum_{i<r}2^i\mathbin{\cdot} B`$ including $`D_0=\{0\}`$. The triangle inequality for difference sets with intermediate set $-2\mathbin{\cdot} B$ gives
$`|B+D_{r+1}|\le |B+B+2\mathbin{\cdot}B|\,|B-D_r|/|B|`$.
The first factor is at most $`|B|e^{4K_j}`$ by the [minimal expansion argument](../2026-12-22/many-integer-dilates-from-one-residue-class-loss.md#the-additive-input), and $`-D_r`$ is a translate of $`D_r`$. Iteration proves the bound.

Take $`r=\lfloor n/(100(1+K_j))\rfloor`$, so $r\gg k^2$. The cap $q=2^r-1$ on all $n$ positions gives a set contained in $`D_r`$ since $A\subseteq B$. Its size has log at most $(\gamma+0.04)n$, so its square is less than $p$. Apply the [shifted gcd argument](the-integer-jumps-of-one-minimum-in-prime-cycles.md#recovering-the-slopes-to-less-than-one-integer) to this cap. It gives an algebraic unit with the same digit equalities through $Q=\lfloor q/(4n)\rfloor$. Independence of the first $d$ powers for digits up to $Q$ gives

~~~math
              d\ln(Q+1)\le(\gamma+0.04)n,\qquad
                             d\ll1+K_j .
~~~

The degree bound excludes torsion since the order upon reduction is at least $n$, whose required cyclotomic degree is at least $`n/(1+\log_2 n)`$. Also $`K_j\ge\ln(3/2)`$ since addition of $B$ to itself has size at least $`2|B|-1`$ by Cauchy–Davenport and $`2\le|B|\le\exp(\gamma n)`$. The binary count lifts, so the [small binary count inequality (10)](../2026-12-19/ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) gives $`nH\le\ln|A|\le S_j`$. This proves (5).

**Testing a competitor.** For each fixed $`C_0`$ and all sufficiently large $j$, every unit with $`d\le C_0 k`$ and $H\le\gamma$ gives

~~~math
                       W_j\le H+C d/k                               \tag{6}
~~~

with an absolute $C$. The [realization at many primes](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) applies with $n=k^3$ since $n/(k\ln k)\to\infty$ and the same exclusion of small orders works. The norm inequality $`nH+d\ln(10n)<\ln p`$ transfers both sets. At the unit, [norm packing (4)](../2026-12-22/from-the-first-covering-alphabet-to-a-summable-expansion-bound.md#interpolation-up-to-the-first-norm-obstruction) bounds $`\ln|B|`$ by $nH+O(d\ln n)$, and [doubling at five copies (2)](the-doubling-cost-at-all-later-widths-and-alphabets.md#uniform-bounds) gives $K=O(d)$ for growing degrees since $n\ge d\exp(2(\ln d)^{3/4})$ eventually.

Here is a direct justification of the last estimate for bounded degrees. There are only finitely many units to consider up to conjugacy. For any such unit, by [the two-endpoint comparison (1)](../2026-12-21/two-endpoint-volumes-and-the-binary-count-at-every-later-width.md#transfer-of-the-volume-ratio), the binary count at every sufficiently large width is at least a positive constant depending on the unit times the full zonotope volume. Its early smallness hypothesis follows from the packing estimate at large fixed width since $H\le\gamma$. Ten copies have at most $11^d$ times that volume by attaching a fundamental cell on the first $d$ powers. This proves (6), absorbing the finitely many constants. For the constant candidate use $H=\gamma$, $d=0$.

## Charging a doubling cost to a later decrease

By (5), $`W_j\ge h+u_j`$. Testing each fixed unit below the clip in (6) gives $`W_j\to h`$. Denote the selected heights by $`H_j`$. For $i\ge j$ one may use the winner at $j$ as a competitor at $i$, since its degree is $O(2^j)$ by (5). Taking $`C_1`$ absolute, for all sufficiently large $j$,

~~~math
          W_i\le H_j+C_1\,2^{j-i}u_j
                     \le W_j-u_j+C_1\,2^{j-i}u_j .                  \tag{7}
~~~

Fix an integer $b\ge1$ with $`C_1 2^{-b}\le1/2`$. Then

~~~math
       u_j/2\le W_j-W_{j+b},\qquad
                     W_j-W_{j+1}\le C_2 u_{j+1}.                    \tag{8}
~~~

The second comparison tests the winner at $j+1$ back at $j$ using its degree $O(2^{j+1})$. Both comparisons include the constant candidate.

Sum the first bound along the $b$ residue classes starting at $J,\ldots,J+b-1$. Each starting value minus $h$ is $`O(W_J-h)`$ by (7) and $`u_J\le W_J-h`$. This proves the upper half of (2). Summing the second bound over consecutive $j$ proves the lower half. Likewise

~~~math
     \frac{u_j}{W_j^s}\le 2\int_{W_{j+b}}^{W_j}\frac{dt}{t^s}.
~~~

Summation proves the upper half of (3). To check uniformity in $s$, for each starting value $`W_i`$ in the $b$ classes we have $`W_i-h\le C(W_J-h)`$ with a fixed $C\ge1$. Since $t^{-s}$ decreases weakly, the integral from $h$ to $`W_i`$ is at most $C$ times the integral from $h$ to $`W_J`$. For the lower half use the second comparison of (8). For $`0\le s<1`$,

~~~math
        \frac{W_j^{1-s}-W_{j+1}^{1-s}}{1-s}
                     \le C_2\frac{u_{j+1}}{W_{j+1}^s}.
~~~

This holds also for an increase of $W$ since the left side is then negative. Sum to infinity to finish (3). At a fixed large $J$ this proves the equivalence between assertions 2 and 4. At $s=1$ it gives convergence if $h>0$. Conversely the second bound in (8) gives

~~~math
             \ln(W_J/W_{M})\le C_2\sum_{j=J+1}^{M}u_j/W_j .
~~~

If $h=0$ this diverges with $M$, proving the equivalence. In particular the endpoint partial sums then have size comparable to $`\ln(1/W_M)`$ up to an additive constant, by using the integral bound at $s=1$ through index $M-b$ and bounding the final $b$ terms by one each.

## A sufficient pointwise margin

Suppose $h=0$. Put $L(x)=(\ln\ln x/\ln x)^3$ and $\lambda(x)=L(x)/\ln x$. We claim

~~~math
          \limsup_{j\to\infty}\frac{u_j}{\lambda(2^j)}
                                  \ge\frac{27}4\ln2 .                \tag{9}
~~~

Assume the upper limit $M$ is finite. Then (2) gives $`W_j=O(L(2^j))`$, since

~~~math
           \sum_{i>j}\lambda(2^i)\sim L(2^j)/(3\ln2)
~~~

by integral comparison. Thus $`H_j\ln(2^j)\to0`$ and $`d_j\to\infty`$ by finiteness in bounded degree. At the current and previous widths [the sharp doubling estimate (1)](the-doubling-cost-at-all-later-widths-and-alphabets.md#uniform-bounds) gives $`K=(\ln2+o(1))d_j`$ for that same unit. The discrepancy of $`\ln|B|/n`$ from $`H_j`$ is bounded by $`O(d_j\ln n/n)=o(d_j/2^j)`$ by packing and (5). Therefore (6) applied with these sharper estimates gives

~~~math
               W_{j-1}-W_j\le (1+o(1))u_j .
~~~

Sum from index $j+1$ to infinity. By the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md) and $`d_j=O(2^j)`$,

~~~math
       (9/4-o(1))L(2^j)\le W_j
                          \le (M/(3\ln2)+o(1))L(2^j).
~~~

This proves (9). The upper limit allowed by (4) is $`9(\ln2)^2<(27/4)\ln2`$, proving that implication. Thus failure would require violations at every winner on infinitely many dyadic scales. Proving the pointwise margin or convergence at the endpoint remains open.
