# Recovering the sign of a boundary edge after any suffix shift

Consider an $n$-bit prime $p$ and $x$ of order at least $n$ modulo $p$. Write $A_j$ for the ordinary subset sums of the first $j$ powers, starting at $1$. Take $m\to\infty$, $L=\ln m=o(n)$ and $D=\ln p/L$. Split the powers into a prefix and a suffix as follows,

~~~math
       r=\lceil 2D\rceil,\qquad q=n-r,\qquad
       Y=mA_q,\qquad S=x^q(mA_r),\qquad Y+S=mA_n .
~~~

At large $n$ we have $1\le r<n$. Use the prefix directions only. The boundary consists of all pairs $(i,y)$ with $0\le i<q$ such that

~~~math
       d_i(y)=1_Y(y+x^i)-1_Y(y)\ne0.
~~~

Call $d_i(y)$ the sign of the pair. The two signs occur equally often. When the boundary is nonempty, sample a pair uniformly. The only information revealed is $(i,y+z)$, where the added $z\in S$ is unknown.

## One rule for all shifts

Suppose the normalized Abel average on the full list tends to its universal upper constant,

~~~math
     \frac1D\sum_{j\ge1}(j/m)e^{-j/m}
                       \ln\frac{|(j+1)A_n|}{|jA_n|}\to1 .             \tag{1}
~~~

Then $Y$ is proper for large $n$ and

~~~math
      \boxed{\displaystyle
       |S|=p^{1-o(1)},\qquad
       \min_{\chi}\max_{z\in S}
          \Pr_{i,y}\{\chi(i,y+z)\ne d_i(y)\}=o(1).}                   \tag{2}
~~~

The minimum is over functions into $`\{-1,1\}`$. One function works simultaneously for **all** the suffix shifts. A shift is fixed before drawing the pair. The exceptional pairs can depend on it.

## A finite inequality by mixing shifts

Use any generating list in a finite abelian group, with binary sums $A$, and any nonempty sets $Y,S$. Suppose the outgoing edge count of $Y$ divided by its size is $P>0$. Define $d_i$ and sample as above, using that list. For every positive integer $j$ put

~~~math
       F_j(Y)=\min_{\varnothing\ne W\subseteq Y}
                          \ln\frac{|W+jA|}{|W|}.
~~~

Then the error in (2) satisfies

~~~math
       \boxed{\displaystyle
       \min_{\chi}\max_{z\in S}
                 \Pr_{i,y}\{\chi(i,y+z)\ne d_i(y)\}
          \le\frac{\ln(|Y+S|/|Y|)+jP-F_j(Y)}{jP}.}                   \tag{3}
~~~

For any probability on $S$ take $Z$ of this law independent of the sample. If $U$ is uniform on $Y$ independent of $Z$, then $H(U+Z)-H(U)\le\ln(|Y+S|/|Y|)$. By the [entropy bound for a noisy edge (6)](an-entropy-price-for-reducing-the-edge-boundary.md#an-exact-test-with-a-noisy-boundary-edge), for this shift law the smallest average error among all rules is at most half the right side of (3).

Apply finite minimax to the matrix of errors with rows the rules and columns the shifts. There is a probability on rules with that same bound against every shift separately. At each observation choose the majority sign under this probability, breaking ties deterministically. Any error by this majority implies a probability of error of at least $1/2$ for the mixed rule at this observation and true sign. Thus the deterministic rule at most doubles the bound for each shift. This proves (3).

## Applying the inequality to the prefix

The [width comparison (12)–(13)](removing-directions-and-comparing-neighboring-power-lists.md#transferring-the-maximal-average-to-shorter-lists) gives

~~~math
       \ln(|Y+S|/|Y|)=o(D),\qquad P\sim D/m .
~~~

In particular $Y$ is proper. The normalized Abel average remains maximal on the prefix, padded with zeros to length $n$. The [general list bound (2)](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#a-quantitative-estimate-for-any-generating-list) then gives minimum log expansion by $A_q$ at least $(1-o(1))D/l$ on every $lA_q$ for $m\le l\le 2m$. For $j=\lfloor tm\rfloor$, $0<t\le1$ fixed, apply these bounds successively to $W+l'A_q$ for $0\le l'<j$. This gives $F_j(Y)\ge D\ln(1+t)-o(D)$. The upper limit in (3) is at most $1-\ln(1+t)/t$. Let $t$ tend to zero to obtain the error assertion of (2).

## How many shifts are allowed

Take $t_0=L-10\ln L$ and write $B(w)$ for the minimum of $`\ln\det M+t_0(w-\mathop{\mathrm{rank}}M)`$ over sublattices of the integer kernel at width $w$. Let $d_w$ be the codimension of the greatest-rank minimizer. By the [width argument following (7)](removing-directions-and-comparing-neighboring-power-lists.md#comparing-widths-by-a-lattice-projection), $d_n\sim D$ and $d_w$ is nonincreasing beyond $\ln p/t_0$. Since $r$ exceeds that threshold,

~~~math
              B(r)\ge t_0d_r\ge t_0d_n=(1-o(1))\ln p .
~~~

Use the [rounding lemma (3)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#a-probability-distribution-on-a-finite-quotient) at width $r$. It gives a random integer word of expected $\ell^1$ norm $O(r e^{t_0})=o(rm)$ with no sum of probability greater than $e^{-B(r)}$. Thus words of norm at most $rm$ give at least $e^{B(r)}/2$ distinct readings for large $n$.

Writing each digit as $(m+1)a_i+b_i$ with $0\le b_i\le m$, one has $\sum|a_i|\le 2r$ on these words. There are at most $2^r\binom{3r}{r}=\exp(O(r))$ choices of the quotient vector by counting absolute values and signs. The readings are therefore covered by that many translates of $mA_r$. Since $r=o(\ln p)$, we have $|S|=|mA_r|=p^{1-o(1)}$ as claimed.

## A finite obstruction that would suffice

Set $m=\lfloor n/\ln n\rfloor$. If [uniform exponential growth](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) fails, the [Abel maximum](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime) supplies inputs satisfying (1) at every sufficiently large bit length. Thus it would suffice to find a constant $c>0$ such that at infinitely many bit lengths every eligible input with nonempty boundary and $|S|\ge p^{1-c}$ has the following property.

> For every sign rule there is a suffix shift on which the rule misclassifies at least a fraction $c$ of the boundary pairs.

The shift may depend on the rule but must be the same for all sampled pairs. The estimate (2) gives a necessary condition for a maximal sequence. The stated obstruction remains open.
