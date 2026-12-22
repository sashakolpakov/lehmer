# The doubling test at small rank of the signed relations

For a list $T$ of $k$ weights $`y_i`$ in an abelian group let $`Y_A`$ be the number of distinct binary sums on the positions $A\subseteq T$. Write

~~~math
      U_s=\binom ks^{-1}
           \sum_{|S|=s}\ \sum_{A\subseteq S}(-1)^{s-|A|}Y_A ,
      \qquad
      r=\dim_{\mathbb R}\mathop{\mathrm{span}}
          \left\{v\in\{0,1,-1\}^T:\sum_i v_i y_i=0\right\}.
~~~

The dimension is computed on the **coefficient vectors**, even for a list in a finite group. We prove that an absolute $\delta>0$ suffices for the following assertion. Whenever $r\le\delta k$ and $k$ is sufficiently large, the list passes both versions of the [doubling test](a-doubling-test-on-a-prescribed-number-of-random-powers.md). This applies to the list itself without deleting any positions. The number of relations can be exponential in $k$.

More precisely, fix $`0<\tau<1`$ and $`0<\varepsilon\le 1`$. Among all consecutive sizes $`0\le s<s+1\le \tau k`$, at most

~~~math
             O_\tau\!\left(\frac{1+r\ln(\mathrm e k/r)}{\varepsilon}\right)
                                                                        \tag{1}
~~~

fail to have $`U_s,U_{s+1}`$ of the same nonzero sign with

~~~math
                 e^{-\varepsilon}\le U_{s+1}/U_s\le e^\varepsilon .
~~~

Interpret the term involving $r$ as zero for $r=0$. Taking $\tau=9/10$, $\varepsilon=\ln2$ and $\delta$ sufficiently small leaves at least $k/20$ successful pairs with $`4k/5\le s<s+1\le 9k/10`$. For random samples the probability of either passing event is therefore at least the probability of $r\le\delta k$. A sufficient uniform lower bound for the passing probability in the prime problem remains open.

## Representing the coefficients by compatible partial words

Order the positions and orient each nonzero signed relation by making its first nonzero entry positive. Each oriented row forbids exactly one partial word on its support, with bit one at entries $+1$ and bit zero at entries $-1$. Use the set of **all** such rows. A word on $A$ is the lexicographically first in its fiber precisely when it contains no forbidden pattern supported in $A$. Indeed subtracting a matching row produces a smaller word in the same fiber, and conversely the difference from a smaller word gives such a row.

Call a family $\mathcal F$ of rows compatible if the prescribed bits agree at each shared position. Write $V(\mathcal F)$ for the union of their supports. Inclusion–exclusion gives

~~~math
       Y_A=\sum_{\substack{\mathcal F\ \mathrm{compatible}
                            \\ V(\mathcal F)\subseteq A}}
                (-1)^{|\mathcal F|}\,2^{|A|-|V(\mathcal F)|}.
~~~

In the alternating sum on $S$ each family with union $V\subseteq S$ has a factor $`(2-1)^{|S\setminus V|}=1`$. Taking the mean over $S$ yields

~~~math
        U_s=\sum_{i=0}^s c_i\frac{\binom si}{\binom ki},\qquad
        c_i=\sum_{\substack{\mathcal F\ \mathrm{compatible}
                                \\ |V(\mathcal F)|=i}}
                              (-1)^{|\mathcal F|}.                    \tag{2}
~~~

The empty family gives $`c_0=1`$. The useful estimate is

~~~math
  \boxed{\displaystyle
         \sum_i|c_i|\le
                 \left(\sum_{j=0}^r2^j\binom kj\right)
                 \left(\sum_{j=0}^r\binom kj\right).}                \tag{3}
~~~

### Counting the possible patterns of a union

Each compatible family gives a sign vector in $`\{0,1,-1\}^T`$, with zeros outside its union and the common signs on the union. It is the sign vector of the sum of its rows, a point of the real span in the definition of $r$. The sum need not itself have coefficients of magnitude at most one.

The number of sign vectors of $k$ real linear forms in dimension $r$ is at most $`\sum_{j\le r}2^j\binom kj`$. For a proof add the last form to the first $k-1$. Each previous sign pattern is realized on a convex set. It gives at most one new pattern unless that set meets the kernel of the last form, in which case it gives at most three. For a nonzero last form the number meeting its kernel is bounded by the count for $k-1$ forms in dimension $r-1$. A zero last form gives no increase. The bound follows by induction from the count one at $k=0$ or $r=0$. Apply this to the coordinate restrictions on the row span.

### Cancellation for a fixed pattern

Fix one such sign vector with support $V$. Let $\mathcal R$ consist of all oriented rows supported in $V$ and matching its signs wherever nonzero. Every subfamily is compatible. Its union is $V$ precisely when no coordinate of $V$ is missed. The total contribution of this sign vector to (2) is

~~~math
 \begin{aligned}
     \sum_{\mathcal F\subseteq\mathcal R:\ V(\mathcal F)=V}
                           (-1)^{|\mathcal F|}
       &=\sum_{Z\subseteq V}(-1)^{|Z|}
                  \sum_{\substack{\mathcal F\subseteq\mathcal R
                                 \\ V(\mathcal F)\cap Z=\varnothing}}
                            (-1)^{|\mathcal F|}
       \\ &=\sum_{Z\subseteq V}(-1)^{|Z|}
                   \mathbf 1\{\text{no row of }\mathcal R
                                           \text{ vanishes on } Z\}.
 \end{aligned}                                                       \tag{4}
~~~

Indeed the inner sum vanishes when at least one row avoids $Z$ and equals one otherwise. This includes the empty pattern.

Let $`f_i`$ denote the $`i`$th coordinate functional on the row span. The indicator depends only on the span of the $`f_i`$ for $i\in Z$. Whenever there is an $i\in V$ for which $`f_i`$ belongs to the span of the $`f_j`$ with $j\in Z$, $`j<i`$, take the first such $i$ and toggle its membership in $Z$. This preserves the first such index and the total span, while reversing the sign in (4). Every surviving $Z$ is independent, since a dependence would make its last participating functional eligible. Thus the absolute contribution of each sign vector is at most $`\sum_{j\le r}\binom kj`$. Together with the pattern count this proves (3).

## Interpolating from the empty sample

Set $B=1+r\ln(\mathrm e k/r)$. The upper bound in (3) is at most $\exp(CB)$ with an absolute $C$, by $`\sum_{j\le r}\binom kj\le(\mathrm e k/r)^r`$ for $r>0$. Consider the polynomial

~~~math
        F(z)=\sum_{i\le\tau k} c_i P_i(z),\qquad
        P_i(z)=\frac{\binom{kz}i}{\binom ki}
                    =\prod_{j=0}^{i-1}\frac{z-j/k}{1-j/k}.
~~~

By (2) we have $`F(s/k)=U_s`$ for all $0\le s\le\tau k$ and $F(0)=1$. Truncation works here because $\binom si=0$ for integers $`0\le s<i`$.

On a fixed complex neighborhood of $[0,\tau]$, depending only on $\tau$, we have $`|P_i(z)|\le C_\tau`$ for all $i\le\tau k$. To verify this take $x\in[0,\tau]$ with $`|z-x|\le\eta`$ and put $u=i/k$. For $`u\le u_0=(1-\tau)/4`$ each factor is bounded by $`(\max(\tau,u_0)+\eta)/(1-u_0)<1`$ for sufficiently small $\eta$. For $`u_0\le u\le\tau`$ use

~~~math
       \frac1k\ln|P_i(z)|
       \le \int_0^u\ln\frac{|x-t|+\eta}{1-t}\,dt+O_{\eta,\tau}(1/k).
~~~

The error follows from a Lipschitz bound on the integrand at fixed $\eta>0$. Replacing $`|x-t|+\eta`$ by $`|x-t|`$ changes the integral by at most $`2\int_0^1\ln(1+\eta/v)\,dv=o_{\eta\downarrow0}(1)`$. The resulting integral is at most $u\ln\tau$ for $x\ge u$. For $x\le u$ use

~~~math
       \int_0^u\ln|x-t|\,dt
          =x\ln x+(u-x)\ln(u-x)-u\le u\ln u-u .
~~~

This gives an upper bound $u\ln u+(1-u)\ln(1-u)$. Both bounds are strictly negative uniformly on $`[u_0,\tau]`$ when this interval is nonempty. Choosing $\eta$ small and then $k$ large proves the claim, and bounded $k$ can be absorbed into $`C_\tau`$.

It follows that $`|F|\le M=\exp(C_\tau B)`$ throughout the neighborhood, enlarging the constant if needed. On every fixed nondegenerate subinterval $J$ of $[0,\tau]$ we have

~~~math
                          \max_J|F|\ge \exp(-C_{\tau,J}B).           \tag{5}
~~~

Here is one proof of the transfer to a real segment. Take a radius $a>0$ small enough that $[t-a,t+a]\subseteq J$ for its midpoint $t$ and all disks of radius $4a$ centered on $[0,\tau]$ lie in the bounded neighborhood. Move the center from $0$ to $t$ in finitely many steps of length at most $a$. At the initial center the maximum on the closed disk of radius $a$ is at least one. At each new center the disk of radius $2a$ contains the preceding disk of radius $a$. The three-circles inequality at radii $a,2a,4a$ therefore gives a new lower bound equal to the square of the previous lower bound divided by $M$. At the last disk of radius $a$ the resulting bound is at least $e^{-C' B}$.

Interpolate at $N\ge2$ equally spaced real points of $[t-a,t+a]$, including its endpoints. Anywhere in the last disk of radius $a$ the sum of the absolute Lagrange coefficients is bounded by
$\big(2(N-1)\big)^{N-1}/(N-1)!\le(2\mathrm e)^{N-1}$. The Cauchy interpolation remainder on the circle of radius $4a$ is bounded by $(4/3)M(2/3)^N$, since each ratio of distances to one interpolation node is at most $2a/(3a)$. Taking $N=\lceil C'' B\rceil$ for a sufficiently large fixed $C''$ makes the remainder at most half the lower bound on the disk. This proves (5).

Finally apply the [local log derivative argument (8)–(9)](alternating-differences-at-almost-every-sample-size.md#the-ratio-on-adjacent-sizes) to $F/M$ on a fixed partition of $[0,\tau]$ into sufficiently short closed intervals. It uses only a holomorphic upper bound one in a neighborhood, reality on the segment, and a lower bound $`e^{-O_\tau(B)}`$ somewhere on each interval. These follow from the preceding estimates since the partition is fixed in terms of $\tau$. The grid spacing is $1/k$. Thus the adjacent ratios lie in $[e^{-\varepsilon},e^\varepsilon]$ outside $`O_\tau(B/\varepsilon)`$ steps, counting zeros as exceptions. This proves (1).

## Reducing the rank and averaging over restrictions

Two refinements allow more general tests.

First, for the assertion through $s\le \tau k$ keep only the forbidden patterns of size at most $\tau k$. Discard any pattern containing a smaller forbidden pattern with matching bits, since it adds no new obstruction. Independently replace each nonzero entry of each remaining row by **any real number of the same sign**. In (1) one may take $r$ to be the rank of this new matrix, minimizing also over the ordering of the positions. Indeed for every $A$ of size at most $\tau k$ the avoidance condition for the original words is unchanged. The proof of (3) requires only signs and zeros of the rows, both in forming compatible sums and in testing the indicator in (4). The replacement rows need not give additive relations. The new expansion agrees with (2) through the required sizes, which suffices for the truncated interpolation.

Second, fix $`\tau<\sigma\le1`$ and an integer $t$ with $\sigma k\le t\le k$. Take a uniform $t$-subset $S$ of $T$. Let $`r_S`$ be the rank for $S$, allowing the preceding choices separately for each $S$ and discarding patterns of size greater than $\tau k$. Write

~~~math
   B_t(T)=1+\ln\mathbb E_{S\mid T}
              \left[\left(\sum_{j\le r_S}2^j\binom tj\right)
                    \left(\sum_{j\le r_S}\binom tj\right)\right].
~~~

The exceptional count in (1) is at most $`O_{\tau,\sigma}(B_t(T)/\varepsilon)`$. Indeed the mean of $`U_s(S)`$ is exactly $`U_s(T)`$ whenever $s\le t$, by sampling in two stages. Use (2) separately on each $S$ and average the interpolating polynomials

~~~math
                 \sum_{i\le\tau k} c_i(S)\frac{\binom{kz}i}{\binom ti}.
~~~

Each basis function is bounded uniformly near $[0,\tau]$ by the preceding proof at scale $t$ in the variable $kz/t$, since $`\tau k/t\le\tau/\sigma<1`$. By (3) the logarithm of the absolute upper bound for the average is $`O_{\tau,\sigma}(B_t(T))`$. Its value at zero is still one. The rest of the argument is identical.

In particular take $\tau=9/10$ and any fixed $\sigma>9/10$. If $T$ is a uniform $k$-sample from a larger population, the unconditional $S$ is a uniform $t$-sample of that population. Suppose the unconditional expectation of the product in the definition of $`B_t(T)`$ is at most $e^{\eta k}$. Then $`B_t(T)\le1+2\eta k`$ except with probability at most $e^{-\eta k}$ by Markov's inequality. For any sufficiently small fixed $\eta>0$ depending on $\sigma$, this gives a probability at least $1-e^{-\eta k}$ of passing both tests for all large $k$.
