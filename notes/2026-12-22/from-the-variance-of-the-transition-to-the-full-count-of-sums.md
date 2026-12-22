# From the variance of the transition to the full count of sums

At an $n$-bit prime $p$ take the first $n$ powers $`y_i=x^i`$ of an element of order at least $n$. All sums are modulo $p$. Write

~~~math
        S_D=\ln\left|\left\{\sum_{i=0}^{n-1} a_i y_i:
                             a_i\in\{0,\ldots,D\}\right\}\right|,
                         \qquad S=S_1 .
~~~

We estimate these log support sizes from a polynomial of degree $n$ built with ordinary fair bits on randomly chosen powers. No information on the larger alphabets goes into the polynomial.

## The bound

Take $k$ independent uniform positions, each with an independent fair bit. Let $`H_k`$ be the entropy in **bits** of the sum given these positions, averaged over the positions. The positions can repeat. Put $`J_k=H_{k+1}-H_k`$. Use the [finite generating polynomial](the-abel-gain-of-signed-pairs-and-the-variance-of-the-ordinary-transition.md#two-finite-polynomials-at-the-same-argument) and its half level

~~~math
 \begin{gathered}
      A_n(t)=1-(1-t)\sum_{k=0}^{n-1}J_k t^k,\qquad
      0\lt s<1,\qquad A_n(s)=1/2,
      \\ b=1/\ln(1/s),\qquad W=A_n(s^2)-1/4 .
 \end{gathered}
~~~

For all sufficiently large inputs,

~~~math
  \boxed{\displaystyle W\gg S/n .}                                  \tag{1}
~~~

More precisely for sufficiently small $W$ and every integer $D\ge1$,

~~~math
  \boxed{\displaystyle
       b(\ln2)^2-C b W\le S\le S_D
               \le b(\ln2)^2+C b W\ln(2Dn/b).}                     \tag{2}
~~~

In particular if $S\ge(1+\epsilon)b(\ln2)^2$ for fixed $\epsilon>0$ then $`W\gg_\epsilon1/\ln(2n/b)`$, hence $`W\gg_\epsilon1/\ln\ln n`$ at large inputs. If $W\ln(n/b)\to0$ and $b=o(n)$ then $S\sim b(\ln2)^2$, and the same conclusion holds simultaneously for all alphabets with $\ln D=o(1/W)$.

The previous lower bound for $W$ uses the maximum number of positions with distinct binary sums. Estimate (1) uses the logarithm of the full number of sums, even when no single set of positions of comparable size is known to have distinct sums. The proof of (2) uses the orbit structure to control **every** fresh position. Adding an independent binomial sum at each site then controls even the least likely sums.

## The entropy immediately after the transition

The increments $`J_k`$ are nonincreasing by data processing, with $`J_0=1`$. Thus $`A_n(t)=\mathbb E t^Y`$ where $1\le Y\le n$ has $`\Pr(Y>k)=J_k`$ for $`0\le k<n`$. In particular $`H_k=\mathbb E\min(k,Y)`$ for $k\le n$. We use the [bounds from the finite comparison](the-abel-gain-of-signed-pairs-and-the-variance-of-the-ordinary-transition.md#two-finite-polynomials-at-the-same-argument)

~~~math
       W=\mathop{\mathrm{Var}}(e^{-Y/b})\gg b/n,\qquad
       b/n\gg(\ln\ln n/\ln n)^3 .                                   \tag{3}
~~~

Take $K=\lceil 16 b\rceil$. For sufficiently small $W$ and large $n$, $`K+1<n`$ and $bW\gg1$. Then

~~~math
         H_K=b\ln2+O(bW),\qquad J_K\ll W .                           \tag{4}
~~~

In fact for $z\in[0,1]$ and $16\le u\le18$,

~~~math
      \left|\min(u,-\ln z)-\ln2+2(z-1/2)\right|
                                       \ll (z-1/2)^2 .
~~~

Use the limiting convention at zero. This is Taylor's theorem near $1/2$ and boundedness elsewhere. Apply it with $z=e^{-Y/b}$ and $u=K/b$. The linear term has mean zero, giving the error proportional to the variance. Also $Y>K$ implies $`z<e^{-16}`$, proving the second assertion. To obtain the lower bound for $S$, keep the first occurrence at each sampled position and disclose the remaining bits. There are at most $\binom K2/n$ such bits in expectation, by counting equal pairs. What remains has entropy at most $S/\ln2$. Equations (3) and (4) give $S\ge b(\ln2)^2-O(bW)$.

## Every position has a long side

For a fresh independent fair bit in fixed direction $`y_i`$, let $`I_i(k)`$ be its information in bits from the enlarged sum and the labels of $k$ ordinary noise bits. Write $`R_i(k)`$ for the mean square of its posterior sign mean in the same experiment. We have

~~~math
    J_k=\frac1n\sum_i I_i(k),\qquad
       \frac{R_i(k)}{2\ln2}\le I_i(k)\le R_i(k).
~~~

Indeed information is the entropy increment. The other bounds follow by expanding $`1-h_2((1-v)/2)`$ in even powers of the posterior sign mean $v$. The quadratic coefficient is $1/(2\ln2)$ and the nonnegative coefficients sum to one.

For all positions and all $k\ge0$,

~~~math
       \boxed{\displaystyle
          I_i(k)\le\frac{n}{\max(i+1,n-i)}\frac{H_{k+1}}{k+1}
                    \le\frac{2H_{k+1}}{k+1}.}                       \tag{5}
~~~

Sort the $k+1$ sampled positions in increasing order, breaking ties by the original slot labels. Add the bits in this order. At fixed positions each increase in entropy is the information about the bit just added against precisely the preceding noise. Focus on any slot conditional on its position $j\le i$. All preceding positions are in $[0,j]$. Translate those and the current position by $i-j$, multiplying their weights by the same invertible scalar. They now lie in $[0,n)$ and the current position is $i$. To couple to $k$ ordinary noise positions, rotate all other slot positions by $i-j$ modulo $n$. None of the preceding positions wraps. Restoring every omitted noise slot can only decrease information. Averaging the rotated list gives $`I_i(k)`$, since conditional on the original slot at $j$ all the others were independent uniform. Sum over the slots to obtain $`H_{k+1}\ge(k+1)(i+1)I_i(k)/n`$. Sort in decreasing order and take $j\ge i$ for the other bound.

It follows from (4) and (5) that $`R_i(K)\le1/2`$ simultaneously at all sites for sufficiently small $W$. For $l\ge K$ put $a=\lfloor l/K\rfloor$. Divide the first $aK$ noise draws into $a$ independent blocks. The [reciprocal prediction inequality](../2026-12-19/a-discrete-stam-inequality-for-one-bit-prediction.md#adding-independent-noises) gives

~~~math
     R_i(l)\le\frac{R_i(K)}{a-(a-1)R_i(K)}\le\frac{2R_i(K)}a .
~~~

For completeness, keep the same hidden sign $X$ in all block tests, and write $`U_j`$ for the posterior sign mean from block $j$ with its labels and $U$ for the posterior sign mean with all $l$ draws. Put $`\rho=R_i(K)`$ and $`r=R_i(l)`$. Then $`\mathbb E[U_j\mid X]=\rho X`$ and $`\mathbb E[U_j U]=r`$, because the block observation together with the other noises determines the full observation. Thus the $`U_j-\rho X`$ are mutually orthogonal, each with squared norm $\rho(1-\rho)$ and inner product $r(1-\rho)$ with $U-rX$. Bessel's inequality gives the claim, with zero scores handled by monotonicity.

Averaging and summing the increments gives the tail bounds

~~~math
 \boxed{\displaystyle
      J_l\ll\frac{b W}{l},\qquad
      H_l\le b\ln2+C bW(1+\ln(l/b))\qquad (l\ge K).}                \tag{6}
~~~

These bounds continue beyond $n$ even though the defining polynomial stops at $n$.

## Bounding the whole support from one increment

This part works with any list in a finite abelian group. For all $l\ge0$ we have

~~~math
          \boxed{\displaystyle
                S_D\le (\ln2)H_l+C D n\sqrt{J_l}.}                    \tag{7}
~~~

Use nats in the proof. We first show that for $Z$ binomial of parameters $a,1/2$ with $a\ge1$ and any independent random integer $U\in[0,D]$,

~~~math
                 \mathsf I(U;U+Z)\le\frac{D(D+1)}{2a}.               \tag{8}
~~~

Take as reference law $\nu$ a binomial of parameters $a+D,1/2$. For every integer $u\in[0,D]$,

~~~math
 \begin{aligned}
  \mathsf D(\mathcal L(u+Z)\Vert\nu)
    &=D\ln2+\mathbb E\ln\frac{\binom aZ}{\binom{a+D}{Z+u}}
    \\ &\le D\ln2+\sum_{j=1}^u\ln(a/2+j)+\sum_{j=1}^{D-u}\ln(a/2+j)
                         -\sum_{j=1}^D\ln(a+j)
    \\ &\le\sum_{j=1}^D\ln\left(1+\frac j{a+j}\right)
                    \le \frac{D(D+1)}{2a}.
 \end{aligned}
~~~

The first inequality expands the factorials and applies Jensen to $Z+j$ and $a-Z+j$. The next uses that the sequence $\ln(a/2+j)$ increases. Averaging the divergence over $u$ gives the information plus the nonnegative divergence of the output law from $\nu$, proving (8).

Let $F$ be the homomorphism from $\mathbb Z^n$ defined by the list. Choose one vector in $`\{0,\ldots,D\}^n`$ representing each possible sum and take $U$ uniform on these representatives. Independently take a vector $Z$ with independent binomial coordinates of parameters $a,1/2$. Then

~~~math
 \begin{aligned}
       S_D=\mathsf H(F(U))&\le\mathsf H(F(U+Z))
          \\ &=\mathsf H(F(Z))+\mathsf I(U;F(U+Z))
          \\ &\le\mathsf H(F(Z))+\frac{nD(D+1)}{2a}.
 \end{aligned}
~~~

The first inequality conditions on $Z$. The last uses data processing and $`\mathsf I(U;U+Z)\le\sum_i\mathsf I(U_i;U_i+Z_i)`$ by independence of the noise coordinates and subadditivity of output entropy.

Add $F(Z)$ to the independent ordinary sum of $l$ draws. The entropy given the drawn positions is at least $\mathsf H(F(Z))$ by conditioning on the ordinary bits. Starting with the ordinary sum, append the $an$ fair bits of $F(Z)$ one by one. Each bit at position $i$ increases mean entropy by at most $`(\ln2)I_i(l)`$ since previous bits only add independent noise. Thus

~~~math
              S_D\le(\ln2)(H_l+anJ_l)+\frac{nD(D+1)}{2a}.
~~~

Take $`a=\lceil D/\sqrt{J_l}\rceil`$ when $`J_l>0`$, and let $a\to\infty$ otherwise. This proves (7). One may also choose $a$ separately at each position, giving the stronger error $`C D\sum_i\sqrt{I_i(l)}`$ by the same proof.

## The full digit range

Apply (7) with

~~~math
                 l=\left\lceil\frac{D^2 n^2}{b W}\right\rceil .
~~~

This is at least $K$ for small $W$. Now $`Dn\sqrt{J_l}\ll bW`$ by (6), and $\ln(l/b)\ll\ln(2Dn/b)$ by (3). Substituting (6) in (7) proves (2). For $D=1$, divide by $n$ and use $b/n\ll W$ and boundedness of $(b/n)\ln(2n/b)$. This proves (1) for small $W$, and otherwise $S\le n\ln2$ suffices.

The result gives a necessary shape for a particularly small variance. For example along inputs with $W\to0$ and $W=O(S/n)$ we have $W\ln(2n/b)\to0$. Indeed (2) in this case gives $1\ll b/(nW)+(b/n)\ln(2n/b)$, whence $W\asymp b/n$. The entire range of alphabets with $\ln D=o(n/b)$ then satisfies $`S_D\sim b(\ln2)^2`$. What remains is to exclude concentration even when this simultaneous count is possible. The lower bound in (1) alone cannot establish a fixed positive variance when $S=o(n)$.
