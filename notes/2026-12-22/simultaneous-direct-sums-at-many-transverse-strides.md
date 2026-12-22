# Simultaneous direct sums at many transverse strides

## Two multipliers at one prime

Let $p$ be prime, $`N=\lceil\log_2p\rceil`$, and put

~~~math
               W_n(x)=\sum_{a=0}^{n-1}\{0,x^a\}\subseteq\mathbb F_p .
~~~

Suppose the [uniform exponential bound](a-single-sum-of-two-dilates-at-the-bit-length-of-the-count.md#one-fixed-shift-rule) for $`W_N(x)`$ at order at least $N$ fails. Fix $`0<\delta<1`$ and an arbitrarily small $\epsilon>0$.

**Theorem.** There are arbitrarily large integers $b$, a choice $`\nu\in\{1,2\}`$ and a number $`0<\rho<\epsilon`$ such that a positive proportion of primes in every sufficiently large dyadic interval have the following properties. The proportion may depend on the choices. There are $b$ distinct multipliers $`x_i`$ with

~~~math
                \sqrt p<\mathrm{ord}_p(x_i)\le(p-1)/2 .
~~~

Take $B=\nu(b-1)$. For each multiplier choose the **largest** $n\le N$ for which $`|W_n(x_i)|^B\le p^{1-\delta}`$. The width is the same for all $i$, tends to infinity and is below $N/2$. All the binary words at this width have the same equality partition for every $`x_i`$. Write $`W_i=W_n(x_i)`$ in the remainder of this note, $`M=|W_i|`$ and $`m=\lceil\log_2 M\rceil`$. Then

~~~math
          M^B=p^{1-\delta+o(1)},\qquad
          |W_i+x_i^m W_i|=M^{1+\rho+o(1)}.                           \tag{1}
~~~

For every ordered pair $i\ne j$ and every integer $`|k|\le U`$, consider the map

~~~math
   \boxed{\displaystyle
       W_i^B\longrightarrow\mathbb F_p,\qquad
       (w_a)_{0\le a\lt B}\longmapsto
                     \sum_{a=0}^{B-1}(x_i^k x_j^q)^a w_a .}          \tag{2}
~~~

It is injective simultaneously at the strides described below. The cutoffs are

~~~math
      U=\exp((\ln\ln p)^2),\qquad
      T=p^\delta\exp(-\sqrt{\ln p}).
~~~

* Every integer $1\le q\le\sqrt T$ works. This includes the actual shift $m$.
* For every $1\le Q\le T$, at most $Q\exp(-\sqrt{\ln p}/4)$ positive integers $q\le Q$ fail. This is one exceptional set across all the pairs and twists.
* For any fixed $`0<c\le a`$ with $`2a+c<\delta`$, one can also impose (2) at **all** $1\le q\le p^a$ and $`|k|\le p^c`$.
* With any fixed bound on $`|k|`$, all strides through $`c_0 p^{\delta/2}`$ work for some $`c_0>0`$ independent of $p$.

In particular at the same shift $m$, the mixed sum $`W_i+x_j^m W_i`$ has size exactly $M^2$. Its higher sums in (2) fill the prescribed logarithmic fraction $1-\delta$ of the prime field. One can take that fraction arbitrarily close to one. The second assertion about $Q$ gives density one of good strides through $p^{\delta-o(1)}$. It leaves open whether every stride up to that scale works.

Thus to prove uniform exponential growth it suffices to rule out arbitrarily small diagonal exponents in (1) **under** the simultaneous direct sum conditions (2), even at one fixed $\delta$ and on a density-one set of primes. The parameters $B,n,m$ used in this restriction require only finite counts and the chosen integers $b,\nu$.

## A change at exactly the same number of summands

For the strides and twists for which (2) is injective, there is an additional restriction. For $`y=x_i^k x_j^q`$ in (2) put $`A_l=\sum_{a=0}^{l-1} y^a W_i`$. There is a constant $C$ independent of the prime, the length and the parameters $q,k$ such that

~~~math
 \begin{aligned}
             |A_l|&=M^l &&(1\le l\le B),
       \\ M^B\le |A_l|&\le M^B \exp(C l(q+|k|)) &&(l\ge B).
 \end{aligned}                                                       \tag{3}
~~~

In particular for $`y=x_j`$ the first $B$ additions each give the full factor $M$, starting at $`\{0\}`$. At the very next addition the factor is bounded independently of $p$. The count stays $M^{B+o(1)}$ even for any growing $l=o(n)$. The constant in (3) can depend on the chosen family.

## More than two directions

One may impose the following conditions at the same primes and with the same multipliers. For $2\le r\le b-2$ put

~~~math
        D_j=\nu(b-j)\quad(1\le j\lt r),\qquad
        B_r=\prod_{j=1}^{r-1}D_j,\qquad
        E_r=\prod_{j=1}^{r-1}\{0,\ldots,D_j-1\}.
~~~

Choose the width as before with $`B_r`$ in place of $B$, separately for each $r$. All of (1) holds with this replacement and the same $\rho$. For any ordered tuple of distinct indices $`i_0,\ldots,i_{r-1}`$ set

~~~math
       y_j=x_{i_j}^{q_j}\prod_{l\lt j}x_{i_l}^{k_{jl}}
                              \quad(1\le j\lt r).
~~~

With the common stride $`q_j=q`$ and arbitrary $`|k_{jl}|\le U`$, we have

~~~math
  \boxed{\displaystyle
    \left|\sum_{e\in E_r}\left(\prod_{j=1}^{r-1}y_j^{e_j}\right)
                          W_{i_0}\right|=M^{B_r}.}                    \tag{4}
~~~

The same every-stride and density-one ranges apply, with a common exceptional set even across the values of $r$. For independent strides $`1\le q_j\le p^a`$ and twists $`|k_{jl}|\le p^c`$, one can impose (4) simultaneously whenever

~~~math
       (r-1)a+\binom r2 c+\max(a,c)<\delta .                          \tag{5}
~~~

Here the nonnegative exponents are fixed before taking the primes. The third assertion for pairs is a special case.

## A tower of fields with the exact dimensions

By the [unit characterization](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima) the failure supplies nontorsion algebraic units of arbitrarily small positive log Mahler measure. Take a strict degree record $\alpha$ of degree $d$ and log measure $h$ with $h$ sufficiently small. This means no nontorsion unit of smaller degree has log measure at most $h$. Such records exist by taking the least degree attaining the minimum through each degree cutoff. Bounded degree and measure give only finitely many minimal polynomials.

Use the [alternating blocks and the two sign possibilities at strict records](../2026-12-19/coefficient-relations-beyond-one-expanding-pair.md#why-these-cases-suffice-at-strict-degree-records). All powers of $\alpha$ of positive exponent generate the same field. The polynomial is reciprocal. On one block of $b\gg d/(\ln d)^{212}$ inverse pairs choose oriented conjugates $`\alpha_1,\ldots,\alpha_b`$. The Galois action contains the ordinary alternating permutations of these labels. In one case it contains all even sets of inversions on this block. Put $\nu=2$ then. In the other case the two oriented halves are preserved or exchanged by the block stabilizer. Put $\nu=1$ then.

For a tuple as above set $`K_j=\mathbb Q(\alpha_{i_0},\ldots,\alpha_{i_j})`$. We have

~~~math
               [K_j:K_{j-1}]=D_j,\qquad [K_{r-1}:\mathbb Q]=dB_r .
~~~

Indeed the group fixing the preceding labels must stabilize their block. It can move the next pair to any of the remaining $b-j\ge3$ positions by an even permutation. In the first case it can reverse that position together with an unused one. In the second it preserves the oriented half because it fixes the first label. These are exactly the possible images.

Replace the $`x_i`$ in $`y_j`$ by $`\alpha_i`$ to get $`\beta_j`$. For every $`q_j\ge1`$ and all integer twists, $`K_j=K_{j-1}(\beta_j)`$ by the power property and the nonzero multiplier in $`K_{j-1}`$. Hence

~~~math
                  \left\{\prod_{j=1}^{r-1}\beta_j^{e_j}:e\in E_r\right\}
~~~

is a basis of $`K_{r-1}`$ over $`K_0`$ by successive power bases. This proves directness before reduction for arbitrary coefficients in $`K_0`$.

## Selecting the widths and the primes

Fix this record from now on. We take $`h<1/400`$ and $`\rho=h/\ln2<\epsilon`$. Also $`B_2 h`$ can be taken arbitrarily large by the [degree bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) and the lower bound on $b$.

In $(X,2X]$ keep primes splitting completely in the splitting field of $P(T^2)$, where $P$ is the minimal polynomial. These have positive proportion by Chebotarev. Use one prime of that field over each such $p$ to reduce all the $`\alpha_i`$ together. Apart from finitely many primes their reductions are distinct, and they are squares. We can impose the lower order bound on all roots by the [split-prime order estimate](../2026-12-14/quadratically-many-slow-multipliers-at-the-natural-prime-width.md#splitting-simultaneously-for-all-the-powers). In brief, orders through $\sqrt X/\ln X$ are excluded outside $o(X/\ln X)$ primes by the product of the resultants with $T^j-1$. For the remaining orders through $\sqrt{2X}$ use the shifted-prime divisor estimate at that link for $p-1$. These exclusions leave a positive proportion.

Let $u$ count the conjugates of modulus one and let $`M_*(v)`$ be the native binary count for any conjugate. The [fixed-unit count (3)](../2026-12-20/a-factor-of-two-in-four-ordinary-subset-counts.md#one-fixed-sequence-of-counts-under-failure) gives $`M_*(v)\asymp_\alpha e^{vh}v^u`$, and [binary rounding (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $`M_*(v)\ge e^{vh}`$. The same upper bound holds for the difference set and the digits through two. Indeed at each conjugate $z$ the readings have modulus at most $`O_\alpha(R_z(v))`$, where $`R_z(v)`$ is $v$ on the unit circle and $`\max(1,|z|)^v`$ elsewhere by geometric summation. A nonzero difference has a nonzero integer norm, so the points are one-separated in the maximum of the embedding moduli. Pack balls of radius $1/2$, counting complex pairs in two dimensions.

For each $r$ put

~~~math
          v_*=\left\lfloor\frac{(1-\delta)\ln(2X)}{B_r h}\right\rfloor+1 .
~~~

All comparisons of words of length at most $`2v_*`$ with differences of coefficients bounded by two transfer exactly. A nonzero difference has absolute norm at most $`(4v_*)^d e^{2v_*h}<X`$, since $`B_r\ge b-1>2`$. The count at $`v_*`$ exceeds the budget $`p^{(1-\delta)/B_r}`$. Thus the maximizing width in the statement is common to the conjugates and lies below $`v_*<N/2`$. The binary count grows by at most two per added site, so

~~~math
           \ln M=\frac{(1-\delta)\ln p}{B_r}+O(1)
                     =nh+O_\alpha(\ln(2n)).
~~~

Between the ordinary binary count at length $n+m$ and the count with digits through two at that length lies $`|W_i+x_i^m W_i|`$. The same packing bound applies to the latter alphabet, and all counts transfer. Since $1\le (n+m)/n\le2$, we have $`\ln(|W_i+x_i^m W_i|/M)=mh+O_\alpha(1)`$. This proves (1) at every indicated width.

## The cost of simultaneous reductions

For each rank let $v$ be the largest integer with $`M_*(v)^{B_r}\le(2X)^{1-\delta}`$. All the selected widths in this dyad are at most $`v<v_*`$. For any fixed tuple and parameters every collision in (4) would make a prime divide the absolute norm of a nonzero integer of $`K_{r-1}`$ of the form

~~~math
                    \sum_{e\in E_r} c_e\prod_j\beta_j^{e_j},
        \qquad
       c_e\in W_v(\alpha_{i_0})-W_v(\alpha_{i_0}) .
~~~

Here at least one $`c_e`$ is nonzero, so nonvanishing follows from the basis. Negative twists are allowed because the conjugates are units. For fixed parameters the number of candidate differences is at most

~~~math
                O_\alpha(M_*(v)^{B_r})=O_\alpha(X^{1-\delta}).
~~~

Counting differences directly avoids squaring the number of input tuples. If $H$ is the largest absolute parameter, the log norm of each nonzero difference is $`O_\alpha(v+H)`$ by the triangle inequality at every embedding. Thus it costs $`O_\alpha(1+H/\ln X)`$ primes of the dyad. The number of tuples and ranks is fixed once the record is chosen. These bounds give (5) by summing over the parameter boxes, since the resulting count of excluded primes is $o(X/\ln X)$.

For fixed twist bound $K$ and common strides through $Q$, the number of exclusions is $`O_{\alpha,K}(X^{1-\delta}(Q+Q^2/\ln X))`$. At $`Q=c_0(2X)^{\delta/2}`$ choose $`c_0`$ sufficiently small that this costs at most half the primes available after the splitting and order conditions.

For the common stride, put $s=\sqrt{\ln X}$ and allow twists up to $\exp((\ln\ln(2X))^2)$. Through any $1\le Q\le 4X^\delta e^{-s}$ the number of bad pairs $(p,q)$, summed over all tuples and twists, is at most

~~~math
                        X^{1-\delta} e^{o(s)} Q^2 .                   \tag{6}
~~~

The twist count and all powers of logarithms fit in the displayed error. At $Q=2X^{\delta/2}e^{-s/2}$ this is $o(X/\ln X)$, proving the full short range. At each power of two $Q\le4X^\delta e^{-s}$, exclude primes having more than $Qe^{-s/3}$ bad strides up to $Q$. By (6) at most $X\exp(-2s/3+o(s))$ primes are excluded per power of two. Summing over $O(\ln X)$ choices still loses $o(X/\ln X)$ primes. Rounding any desired cutoff up to the next power of two and using $2e^{-s/3}\le\exp(-\sqrt{\ln p}/4)$ eventually proves the remaining assertion.

## Counting past the basis

For (3) use (2) up to $B$, and retain the first $B$ columns thereafter. For the upper bound work before reduction in the degree-$`dB`$ field $`\mathbb Q(\alpha_i,\alpha_j)`$. At each embedding $\sigma$ write $`z=\sigma\alpha_i`$, $`w=\sigma\alpha_j`$. A reading has modulus at most

~~~math
      C_\alpha\,l R_z(n)\max(1,|z^k w^q|)^{l-1}.
~~~

The product of $`R_z(n)`$ over these embeddings is $`(e^{nh}n^u)^B\ll_\alpha M^B`$. The sum of $`\ln^+|z^k w^q|`$ over them is at most $`Bh(|k|+q)`$ since the two units and their inverses have log measure $h$. The same norm packing therefore bounds the native count by

~~~math
                  O_\alpha\big(M^B l^{dB} e^{Bh(l-1)(|k|+q)}\big).
~~~

Reduction only decreases the count. This proves (3).

The near-full direct sums occur simultaneously with the small diagonal exponents. The argument supplies no positive absolute lower bound on those exponents.
