# How many sites can belong to a minimum deletion?

For $n$ weights in an abelian group let $\Sigma(I)$ denote the set of ordinary subset sums on positions $I\subseteq[0,n)$. A deletion $D\subseteq I$ is feasible if all subset sums on $I\setminus D$ are distinct. Write

~~~math
        L(I)=\min_{D\ {\rm feasible}} |D|,\qquad
        P(I)=\bigcup_{\substack{D\ {\rm feasible}\\ |D|=L(I)}} D .
~~~

Thus $P(I)$ lists the positions that occur in **at least one** minimum deletion. A position in this union can be deleted at no extra cost if one is allowed to choose the other deletions afresh.

For a uniform $b$-set $`I_b`$ put

~~~math
        \ell_b=\mathbb E L(I_b),\qquad d_b=\ell_b/b,\qquad
        g_b=\ln(1/d_b)\quad (b\ge1).
~~~

Use $`g_b=+\infty`$ if $`d_b=0`$. Write $`s=(\log_2|\Sigma([0,n))|)/n>0`$ and $m=\lfloor\ln(1/s)\rfloor$. For large $m$ define

~~~math
        b_0=\lfloor n e^{-m}/m^6\rfloor,\qquad
        b_1=\lceil 2n e^{-m}\rceil .
~~~

## The number of choices under failure of growth

Suppose there is no uniform exponential lower bound on the number of subset sums of $1,x,\ldots,x^{n-1}$ over all sufficiently large $n$-bit primes $p$ and multipliers of order at least $n$. Then **every sufficiently large fixed integer band** $m$ admits arbitrarily large inputs with multiplier order above $p^{1/3}$ and one sample size $b$ satisfying

~~~math
 \begin{gathered}
       b_0\lt b\le b_1,\qquad \ln m\le g_b\le m^6/\ln m,
       \\ \boxed{\displaystyle
         \mathbb E |P(I_b)|\ \ge
                  \ \ell_b+(1-o(1))g_b\ell_b .}
 \end{gathered}                                                     \tag{1}
~~~

Here and below the errors tend to zero as $m\to\infty$ with $n$ taken sufficiently large depending on $m$. At fixed $m$ both $b$ and $`\ell_b`$ are bounded below by positive multiples of $n$.

Consequently it would suffice for uniform growth to prove the **upper bound** $`\mathbb E |P(I_b)|\le \ell_b+(1-\epsilon)g_b\ell_b`$ for any fixed $\epsilon>0$ in this range of sample sizes and losses on arbitrarily large integer bands, for all sufficiently large widths in each band and all inputs there of order above $p^{1/3}$. A [version counting only distant alternatives](#distant-alternatives-to-any-chosen-minimum) permits one to choose the initial minimum deletion after seeing the sample. These upper bounds remain open.

## One-site identity and a general transfer

The following deterministic implication for lists uses no assumption on the weights beyond their support size. Suppose for fixed $c,\kappa>0$ that

~~~math
                        d_{b_0}\le \exp(-c m^\kappa).                 \tag{2}
~~~

Then for all sufficiently large $m$ and $n$ sufficiently large depending on $m$ there is a $`b_0<b\le b_1`$ with

~~~math
 \boxed{\begin{aligned}
      \ln m&\le g_b\le m^\kappa/\ln m,
       \\ \mathbb E |P(I_b)|&\ge
         \ell_b+\big(\kappa/6-o(1)\big)g_b\ell_b.
 \end{aligned}}                                                     \tag{3}
~~~

Indeed removing a single site from $I$ decreases $L$ by at most one, because a feasible deletion on the smaller set can be extended by deleting that site. It decreases $L$ by one precisely at the sites in $P(I)$. Removing a uniform site of $`I_b`$ leaves a uniform $(b-1)$-set. Therefore, with $`\ell_0=0`$,

~~~math
       \mathbb E |P(I_b)|= b(\ell_b-\ell_{b-1}),\qquad
       \mathbb E |P(I_b)|-\ell_b=b(b-1)(d_b-d_{b-1})                \tag{4}
~~~

where the second identity uses $b\ge2$. In particular $`d_b`$ is nondecreasing since $`|P(I)|\ge L(I)`$. At $`b_1`$ a surviving set has size at most $`sn\le b_1/2`$, so $`g_{b_1}\le\ln2`$.

Set $M=m^\kappa/\ln m$, $a=\ln m$. Take $u$ to be the first index after $`b_0`$ with $`g_u\le M`$, and $v$ the last through $`b_1`$ with $`g_v\ge a`$. For $`b_0<b\le b_1`$ with $`g_b\le M`$ one has $`\ell_b\ge b_0 e^{-M}`$ and

~~~math
     0\le 1-d_{b-1}/d_b\le 1/\ell_b=O_m(1/n),
~~~

by (4) and $`|P(I_b)|\le b`$. Thus both crossings have vanishing overshoot. In detail, apply this estimate at $u$ and at $v+1$ and take logarithms. This gives $`g_u=M+O_m(1/n)`$ and $`g_v=a+O_m(1/n)`$, so $`u<v`$ eventually.

For $`u<b\le v`$ let $`A_b=(\mathbb E |P(I_b)|-\ell_b)/(g_b\ell_b)`$. By (4),

~~~math
    \ln(g_{b-1}/g_b)
       \le\frac{-\ln(d_{b-1}/d_b)}{g_b}
       \le(1+O_m(1/n))\frac{A_b}{b-1}.
~~~

The sum on the left is $`\kappa\ln m-2\ln\ln m+O_m(1/n)`$. The sum of the weights $1/(b-1)$ is at most $`6\ln m+\ln2+O_m(1/n)`$. Some $`A_b`$ is therefore at least $\kappa/6-o(1)$, giving (3).

## The two exponents

The [two-sided contour estimate applied to deletions](the-fraction-of-a-random-set-lost-to-subset-collisions.md#a-finite-test-with-ordinary-subset-sums) supplies (2) with $\kappa=3$ on the indicated inputs under failure of growth, absorbing the fixed prefactor by decreasing $c$. Thus it gives coefficient $1/2-o(1)$ in (3).

For $\kappa=6$ take the [independent choice of support band and excluded cost](a-fixed-band-test-at-linear-word-lengths.md#simultaneous-estimates-under-failure). With $h=e^{-m}$ we can require the list to be an exact reduction for signed binary relations of a unit $\beta$ with $h/4\le H=\ln M(\beta)\le h$ and no relation of cost below $`K=\lfloor c_2 m^6\rfloor`$ for a small absolute $`c_2>0`$. Write $W(z)$ for the sum of $`z^{|c|}`$ over signed binary relations at $\beta$, including zero, with $`|c|`$ the number of nonzero entries.

Set $`q=b_0/n\le h/m^6`$. The [packing bound](the-fraction-of-a-random-set-lost-to-subset-collisions.md#an-exponential-moment-by-packing-relations) and the [estimate merging several neighbors](merging-several-neighbors-at-once-in-the-return-polynomial.md) give

~~~math
      \ell_{b_0}\le\ln\mathbb E e^{L(I_{b_0})}
                    \le\ln W(e q)
                    \le C n e q (C K e q/H)^{K-1}.
~~~

Indeed a maximal disjoint family of relation supports in the sample gives one signed return of size at least $L$, and every prescribed support of size $r$ is sampled with probability at most $q^r$. Since $`K e q/H\le4e c_2`$, we can meet the radius requirement and make the base of the power at most $1/2$. This proves (2) with $\kappa=6$. Equation (3) now gives (1).

## Distant alternatives to any chosen minimum

Fix $\delta>0$ and $\tau>2\delta$ with

~~~math
                \tau\ln\frac{\tau}{2\delta}-\tau+2\delta>1.          \tag{5}
~~~

At the same $b$ as in (3) let $q=b/n$, $`g=g_b`$ and $R=\lfloor\delta g/q\rfloor$. For any minimum deletion $D$ of $`I_b`$ let $`P_R(I_b,D)`$ comprise those $`i\in P(I_b)`$ satisfying $`|i-j|>R`$ for all $j\in D$. Distance is in the **original exponent order**. We claim

~~~math
   \boxed{\displaystyle
       \mathbb E\min_D |P_R(I_b,D)|
                   \ge(\kappa/6-\tau-o(1))g\ell_b.}                \tag{6}
~~~

In particular $\delta=1/512$ and $\tau=1/3$ satisfy (5). For $\kappa=6$ this leaves at least $`(2/3-o(1))g\ell_b`$ alternatives in expectation. Even a uniform upper bound of $`g\ell_b/2`$ for this minimum in the range of (1) would suffice for growth.

To prove it, conditional on $`i\in I_b`$, write $`Y_i`$ for the number of other sampled sites within distance $R$ of $i$. For $z\ge1$, expansion over subsets of the at most $2R$ neighbors gives

~~~math
        \mathbb E[z^{Y_i}\mid i\in I_b]\le\exp(2\delta g(z-1)).
~~~

Indeed each $r$-set is present with conditional probability at most $((b-1)/(n-1))^r\le q^r$. The same expansion, with nonnegative coefficients in $z-1$, bounds $`\mathbb E[Y_i z^{Y_i}\mid i\in I_b]`$ by $2\delta gz\exp(2\delta g(z-1))$ by termwise differentiation. Put $z=\tau/(2\delta)$. By (5) there is a fixed $\eta>0$ with

~~~math
  \mathbb E\sum_{i\in I_b}(1+Y_i)\mathbf1_{\{Y_i>\tau g\}}
      \le b(1+\tau g)e^{-(1+\eta)g}=o(g\ell_b).
~~~

Here $`\ell_b=b e^{-g}`$ and $g\ge\ln m$. For any $D$, at most $`(1+\tau g)L(I_b)`$ sampled sites lie in the neighborhoods of its members satisfying $`Y_i\le\tau g`$. All other neighborhoods together cost at most the exceptional sum just estimated. These bounds hold simultaneously for every minimum deletion. Subtracting from (3) proves (6).

There is also a separation statement among the alternatives themselves. Let $`M_R(I_b,D)`$ be the largest size of a subset of $`P_R(I_b,D)`$ whose sites have pairwise distances greater than $R$. Then

~~~math
          \mathbb E\min_D M_R(I_b,D)
                    \ge\big(\kappa/(6\tau)-1-o(1)\big)\ell_b.        \tag{7}
~~~

Indeed the radius-$`R`$ neighborhoods of a maximum such subset together with those of $D$ cover all of $`P(I_b)`$ by maximality. Apply the same simultaneous neighborhood estimate to these centers. For $\kappa=6$ and the numerical parameters above this gives $`(2-o(1))\ell_b`$ separated sites. Each site can occur in some minimum deletion. Equation (7) makes no assertion that all occur in one minimum deletion.
