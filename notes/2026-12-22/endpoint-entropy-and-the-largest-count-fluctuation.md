# Endpoint entropy and the largest count fluctuation

Use a list $`y_i=T^i y_0`$ in a finite abelian group, for an automorphism $T$ and $`y_0\ne0`$. The case of interest is $`y_i=x^i`$ in a prime field. Use bits throughout for entropy, natural logs in estimates.

## A bound for a single translation on the original interval

Choose $A\subseteq[1,n)$ by retaining each site independently with probability $q$. Given the mask, let $`\mu_A`$ be the law of the sum $`X_A`$ of a fair subset of its sites. Write

~~~math
    F_i=\mathbb E_A\sum_v\min\{\mu_A(v),\mu_A(v-y_i)\},
       \qquad e=\mathsf H_2(B\mid A,B y_0+X_A),
~~~

with an independent fair bit $B$. Thus $`F_i`$ is twice the least error probability on testing a new bit at $`y_i`$. The target is eligible for selection in $A$ if $i>0$. In particular $`F_0\le e\le h_2(F_0/2)`$ with $`h_2`$ binary entropy.

For $`1\le j<n`$ the following bounds hold with absolute constants,

~~~math
 \boxed{\begin{aligned}
         q+e+1-F_j &\gg j^{-1/3},
         \\ q+F_0+1-F_j &\gg \frac1{j^{1/3}\ln^{2/3}(2+j)} .
 \end{aligned}}                                                      \tag{1}
~~~

This improves the [inverse square root bound](decoding-the-first-error-at-a-fixed-position.md#two-values-of-a-polynomial) with exactly the same window for both translations, also for targets beyond the midpoint. The [prefix tilt](tilting-the-prefix-to-keep-a-bit-detectable.md#a-finite-estimate) gives stronger logarithmic factors when the first bit can use extra sites or the other translation can be averaged over a block.

For $n$-bit primes, multipliers of order greater than $p^{1/3}$ and $j\le n/2$, a fixed positive constant in either line of (1) would give uniform exponential growth. This is the [first-error equivalence](decoding-the-first-error-at-a-fixed-position.md#why-the-uniform-version-would-suffice), since $`F_0\to0`$ and $e\to0$ are equivalent.

## An identity on one mask

For nonnegative integers $l,b$ let $U(l,b)$ denote the conditional entropy of a fresh bit at zero given the sum and the retained sites, with $l$ sites before it and $b$ sites after, each retained with probability $q$. For negative indices use $T^{-1}$. Set $b=n-1-j$. Use the **same** mask $A$ throughout and define the random variables

~~~math
 \begin{aligned}
       H_k&=\mathsf H_2(B\mid B y_0 +X_{A\cap[1,k]})
                         &&\text{with the mask held fixed},
       \\ \xi_i&=1_{\{i\in A\}},\qquad
       Z_l=\sum_{i=l}^j(\xi_i-q),\qquad
       H_0=0.
 \end{aligned}
~~~

Then $`H_k`$ is nondecreasing in $k$ by independent addition, with $`\mathbb E H_{n-1}=e`$. For $`0<q<1`$,

~~~math
 \boxed{\displaystyle
   U(j,b)-U(0,b)
       =\frac1{1-q}\mathbb E\left[
          H_{b+1} Z_1+\sum_{l=2}^j (H_{b+l}-H_{b+l-1}) Z_l\right].}  \tag{2}
~~~

To see this, in $U(l,b)-U(l-1,b)$ the site $-l$ matters only on inclusion. Given all other sites, write $C$ for the fresh bit there and $Y$ for the total with both $B,C$ present. With $C$ revealed we may subtract it, so the gain of conditional entropy from including this bit is $I(B;C\mid Y)$ in bits. By symmetry this is also the gain in uncertainty about $C$ from including $B$. Shift everything up by $l$. Now $C$ is the first bit and $B$ is at site $l$. Thus

~~~math
  U(l,b)-U(l-1,b)
   =q\big(\mathbb E[H_{b+l}\mid\xi_l=1]
                 -\mathbb E[H_{b+l}\mid\xi_l=0]\big)
   =\frac{\mathbb E[(\xi_l-q)H_{b+l}]}{1-q}.
~~~

Sum by parts to get (2). In particular all the coefficients of the centered counts on the right are nonnegative for each mask and their sum is $`H_{n-1}`$.

## The count fluctuation under the entropy weight

Put $`M=\max(0,Z_1,\ldots,Z_j)`$. The actual experiment for $`F_j`$ uses sites $1,\ldots,n-1$, whereas $U(j,b)$ after shifting uses $[0,n)$ with $j$ forced. Conditioning on omission of $j$ from $A$ and then adding site zero only increases the error for that conditional experiment. The binary entropy chord bounds twice the error by the conditional entropy. Hence

~~~math
            F_j\le q+(1-q)U(j,b)
                  \le q+(1-q)e+\mathbb E[H_{n-1}M].                 \tag{3}
~~~

An estimate of $`\mathbb E[H_{n-1} M]`$ using only the tail of $M$ and the mean $e$ would cost a logarithm. We can avoid that loss by retaining the signs of the individual fluctuations in (2).

## Two ways to tilt the mask

Set $`A_1=H_{b+1}`$ and $`A_l=H_{b+l}-H_{b+l-1}`$ for $2\le l\le j$. On a second probability space take independent retention flags of probability $q$ indexed by the nonzero integers, denoted by $`\zeta_i`$. Write $`U_l^*`$ for the entropy of the bit at zero at these **fixed** flags on $`[-l,b]\setminus\{0\}`$. Set $`D_l=U_l^*-U_{l-1}^*`$. Then $`D_l\ge0`$ and $`\sum_{l=1}^j D_l\le1`$ on every realization.

For a real parameter $t$, define

~~~math
    L_l(t)=\prod_{k=l}^j (1+t(\xi_k-q)),\qquad
    W_r(t)=\prod_{k=1}^r (1+t(\zeta_k-q)).
~~~

Empty products are one. There is an exact polynomial identity

~~~math
  \boxed{\displaystyle
    \mathbb E\sum_{l=1}^j A_l L_l(t)
       = e+t(1-q)\mathbb E\sum_{l=1}^j D_l W_{j-l}(t).}             \tag{4}
~~~

Indeed summing by parts on the left gives $e$ plus

~~~math
             t\sum_{l=1}^j\mathbb E[
                        H_{b+l}(\xi_l-q)L_{l+1}(t)] .
~~~

Repeat the two-bit calculation in (2) conditional on the flags other than the one at the exchanged site. The increment from including the site $-l$ on the second space is zero if $`\zeta_{-l}=0`$ and otherwise equals the conditional mutual information of the two bits. Averaging over $`\zeta_{-l}`$ gives the factor $q$. On the first space centering the inclusion at $l$ gives $q(1-q)$ times the same conditional mutual information. Under translation the flags at $l+1,\ldots,j$ become the flags at $1,\ldots,j-l$. Any beyond $b$ in the second space just integrate out. This proves (4), including when $j>b$.

Now take $t=-u$ with $`0<u\le1`$. The entire left side of (4) is nonnegative. On the right $`W_r(-u)`$ is a mean-one martingale in its positive-index flags. Although the $`D_l`$ need not be adapted to that martingale, their nonnegativity and the pathwise sum bound give

~~~math
 \begin{aligned}
     U(j,b)-U(0,b)
        &=\mathbb E\sum_l D_l
        \\ &\le \frac{e}{u(1-q)}
                    +\mathbb E\max_{0\le r\le j}|W_r(-u)-1|
        \\ &\le \frac{e}{u(1-q)}
                    +2\sqrt{(1+q(1-q)u^2)^j-1}.
 \end{aligned}                                                       \tag{5}
~~~

In the last step use Doob's $L^2$ inequality and the product second moment. Together with (3) this gives for every $`0<u\le1`$

~~~math
     F_j\le q+(1-q)e+e/u+
                     2(1-q)\sqrt{\exp(jq(1-q)u^2)-1}.                \tag{6}
~~~

In particular whenever $q\le1/8$ and $`F_j\ge1/2`$ we have

~~~math
                        e\ge\frac{1}{80\sqrt{1+jq}}.                 \tag{7}
~~~

Indeed take $u=1/(16\sqrt{1+jq})$. The last term of (6) is at most $`2\sqrt{\exp(1/256)-1}<0.13`$ and the coefficient of $e$ is at most $17\sqrt{1+jq}$.

To prove the first line of (1), assume its left side $w$ is sufficiently small. By (7), $w^2(1+jw)\ge 1/6400$, so $jw^3\gg1$. For the second line let $w$ be that left side and use $`e\le h_2(w/2)\ll w\ln(2/w)`$. Thus $jw^3\ln^2(2/w)\gg1$ for small $w$. Inverting this increasing function of $w$ near zero proves the second assertion. The cases $q=0,1$ are immediate.

## A necessary correlation

For each mask choose $v$ uniformly in $[0,1]$, independently of $A$, and take $\tau$ to be the first $k\ge b+1$ with $`H_k\ge v`$, or infinity if none through $n-1$. Identity (2) becomes

~~~math
             \mathbb E[1_{\{\tau<\infty\}}Z_{\tau-b}]
                           =(1-q)(U(j,b)-U(0,b)),                   \tag{8}
~~~

with the integrand set to zero at infinity. On any sequence with $`q+F_0+1-F_j\to0`$, the right side tends to one by (3) and $U(0,b)\le e$. Yet $`\Pr(\tau<\infty)=e\to0`$. The needed positive margin would follow if this expectation stayed uniformly below one when both $q$ and $e$ are small. Formula (7) forces $jq e^2$ to be bounded below, but still allows it to grow without bound.
