# The first crossing of a positive Cayley walk and disjoint equal sums

## One ordinary graph

At a prime $p$ of bit length $n$ choose $x$ of order at least $n$ and put $g_i=x^i$ for $0\le i<n$. Start at zero and at each step add $g_I-g_J$ for two independent uniform positions. Take fresh positions at every step. Write

~~~math
    K f(y)=\frac1{n^2}\sum_{i,j\lt n} f(y+g_i-g_j),\qquad
    M_h=K^h(0,0),\qquad
    r=\min\{h\ge1:4^h M_h\ge1\}.
~~~

This Cayley graph has loops and counts all ordered choices with multiplicity. The operator is positive semidefinite. Its eigenvalues are $R(a)^2$, where

~~~math
     R(a)=\left|\frac1n\sum_{i\lt n}e^{2\pi\mathrm i a g_i/p}\right|,
     \qquad M_h=\mathbb E_{a\bmod p}R(a)^{2h}.
~~~

Thus $r$ is always finite by the eigenvalue one. It tends to infinity since $M_h\le M_1=1/n$ for $h\ge1$. Let $D_h$ be the probability of equal sums of **disjoint** $h$-sets sampled uniformly, and $l$ the corresponding first crossing of $4^{-h}$, using infinity if absent. Write $S$ for the log number of ordinary subset sums.

**Theorem.** The three conditions $r=o(n)$, $l=o(n)$ and $S=o(n)$ are equivalent along arbitrary sequences. Whenever one holds, eventually

~~~math
    \boxed{\displaystyle
          r-1\le l\le r+C\left(1+\frac{r^2}{n}\ln\frac{en}{r}\right).}  \tag{1}
~~~

Thus the ordinary return probabilities locate the first crossing with relative error tending to zero, even if the probability of sampling distinct positions tends to zero.

Uniform exponential growth of the ordinary subset sums is equivalent to the following single test. For some absolute $\delta>0$ at every sufficiently large eligible input,

~~~math
           \boxed{\displaystyle
                     r\le\delta n\ \Longrightarrow
                              \ 2 M_{r+1}\le M_r .}                     \tag{2}
~~~

Any fixed factor below one in the upper bound for $M_{r+1}/M_r$ works. The condition concerns the **average eigenvalue weighted by its $r$-th power**. If growth fails, some sequence must have $r\sim S/\ln4$, $r=o(n)$ and $M_{r+1}/M_r\to1$. A fixed drop in (2) remains open.

## Paying for disjointness at the same size

Uniformly at $h\to\infty$, $h=o(n)$,

~~~math
      e^{-C_0 h^2/n}M_h-O(e^{-5h})\le D_h\le M_h+O(e^{-5h}).           \tag{3}
~~~

To see this take $j=2h$ and let $f_j$ be the normalized elementary symmetric polynomial of the cosines of the $n$ phases at $a$ after adding a common uniform angle $\phi$. The absolute mean of the cosines is $v=R(a)|\cos\psi|$ with $\psi$ a translate of $\phi$. As in the [coefficient comparison (8)](the-degree-of-the-common-real-recurrence-from-the-poisson-return-probability.md#a-bound-at-every-sparse-first-crossing),

~~~math
             \mathbb E_{a,\phi}f_j=\beta_jD_h,\qquad
             \mathbb E_{a,\phi}v^j=\beta_j M_h,\qquad
             \beta_j=2^{-j}\binom j{j/2}\asymp j^{-1/2}.
~~~

On $v\ge e^{-12}$ orient the cosines to have positive mean. The [consecutive ratios for elementary symmetric functions](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#an-elementary-symmetric-polynomial-at-adjacent-degrees) are positive through $j$ and are at least $v-O(j/n)$. They are at most $v$ by Newton's inequalities for the real-rooted polynomial $\prod_i(T+c_i)$ with the oriented cosines $c_i$. Indeed normalized coefficients satisfy $f_i^2\ge f_{i-1}f_{i+1}$, so their positive successive ratios are nonincreasing from $f_1=v$. Hence $v^j e^{-O(j^2/n)}\le f_j\le v^j$. On $v<e^{-12}$ the circle estimate at the same link gives $|f_j|\le e^{-9j}$, and $v^j\le e^{-12j}$. Averaging proves (3).

## A lower bound on the increase of the normalized moments

For all sufficiently large inputs,

~~~math
              \Pr_a(R(a)\ge1/4)
                    \le\exp\left(-c\,S/\ln(en/S)\right).              \tag{4}
~~~

Let $w=\lfloor n/32\rfloor$. The first $w$ positions have log support at least $S/34$ by partitioning into at most 34 blocks, each a dilated prefix. Among them choose a set $I$ of maximum size $b$ on which all binary sums are distinct. Then

~~~math
                  S/34\le\ln\sum_{i\le b}\binom wi
                                \le b\ln(ew/b).
~~~

Indeed keep the lexicographically first word for each sum. On a shattered set two distinct binary patterns cannot give the same sum, since the later pattern could be replaced by the earlier one with the complement unchanged. The Sauer–Shelah bound gives the first inequality. Therefore $b\gg S/\ln(en/S)$, and $b\to\infty$ also follows from $w\le3^b$ by maximality, since every remaining power must be a signed sum of the chosen ones.

If $R(a)\ge1/4$, average the complex means on $I+j$ over $0\le j<n-w$. The result differs from the full mean by at most $2w/n$ since this holds for the average of each fixed position over these shifts. Thus a fixed fraction of shifts has modulus at least $1/8$. For each shift the distribution over $a$ is unchanged. For any fixed orientation the exponential moment of the sum of the $b$ real parts is at most $e^{bt^2}$ at $0<t\le1/2$. Indeed $e^{tu}\le e^{t^2}(1+tu)$ for $|u|\le1$ and the linear factors have product mean one by the absence of signed relations. A fixed small $t$ and the four coordinate directions give probability $O(e^{-c'b})$ of modulus at least $1/8$ for the mean. This proves (4).

Suppose $h\to\infty$ and $4^h M_h\ge1/2$. For every positive integer $t$ put $\rho=\Pr(R\ge1/4)$. Jensen's inequality on this event gives

~~~math
    4^{h+t} M_{h+t}
       \ge (4^h M_h-4^{-h})^{1+t/h}\rho^{-t/h}.                        \tag{5}
~~~

Indeed the part of $4^hM_h$ below this cutoff contributes at most $4^{-h}$. The factor $\rho^{-t/h}$ supplies the increase needed to offset the loss in (3).

## Locating the two first crossings

For $h=o(n)$ we have

~~~math
                   M_h\ge \left(\frac{(n)_h}{n^h}\right)^2 e^{-S}.
                                                                         \tag{6}
~~~

Indeed in each of the two independent lists of length $h$ require distinct sites within that list. The resulting sums both have the uniform $h$-subset law, whose collision probability is at least $e^{-S}$. Thus $S=o(n)$ implies $r=o(n)$ by taking $h=\lceil2S\rceil$. Conversely, if $r=o(n)$, (4) and $4^{-r}\le M_r\le \rho+16^{-r}$ imply $S=o(n)$. Taking $h=r-1$ in (6) gives

~~~math
            S\ge(r-1)\ln4-O(r^2/n)\gg r .
~~~

It follows from (4) that $\ln(1/\rho)\gg r/\ln(en/r)$. Also $\rho\le16/n$ by $M_1=1/n$.

Set $t=\lceil C_4 r^2\ln(en/r)/n\rceil$ with $C_4$ a sufficiently large absolute constant. Since $r=o(n)$, $t=o(r)$. Equations (5) and (3) give

~~~math
  4^{r+t}D_{r+t}
     \ge \exp\left(\frac{t}{r}\ln(1/\rho)
              -C_0(r+t)^2/n-O(4^{-r})\right)-O(e^{-3r}).
~~~

Half the positive term absorbs the term with $C_0$ by the choice of $C_4$. The remaining half is at least $1/(2r)$ eventually, so $l\le r+t$.

Conversely if $l=o(n)$, then $l\to\infty$ by distinctness of the powers. Equation (3) gives $4^l M_l\ge1-O(e^{-3l})$. Taking $h=l$, $t=1$ in (5) now gives $4^{l+1}M_{l+1}>1$, since $\ln(1/\rho)\ge1$ eventually. Thus $r\le l+1$. This completes the proof of (1) and of the equivalence of the three smallness conditions.

## The return ratio

If uniform exponential growth holds, $r$ is bounded below by a positive multiple of $n$ by the preceding equivalence, so (2) holds for sufficiently small $\delta$. Suppose growth fails. Take the [sequence for the first disjoint crossing](the-first-size-at-which-disjoint-equal-sums-beat-four-to-the-minus-size.md#locating-the-first-crossing), with $S=o(n)$ and $l\sim S/\ln4$. Thus $r\sim S/\ln4$. Set $h=\lfloor 3r/4\rfloor$. Then $2h/S\to3/(2\ln4)>1$, so the [Tauberian coefficient estimate (1)](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#the-statement-in-the-prime-cycle) gives $\ln D_h=-S+o(S)$. By (3), $\ln M_h\le-S+o(S)$ since $h^2/n=o(S)$ and $5h>S$ eventually with a fixed proportional margin.

The moments $M_j$ are log convex by Cauchy–Schwarz. Since $\ln M_r\ge-r\ln4=-S+o(S)$, we have

~~~math
     0\ge\ln(M_{r+1}/M_r)
             \ge\frac{\ln M_r-\ln M_h}{r-h}\ge-o(1).
~~~

This contradicts (2). In terms of the graph, for every fixed $0<\eta<1$ the eigenvalues above $1-\eta$ must carry a fraction tending to one of the trace of $K^r$ on this sequence.

## The integral degree bound at the graph crossing

There is also a version of the [integral degree bound (7)](the-degree-of-the-common-real-recurrence-from-the-poisson-return-probability.md#a-bound-at-every-sparse-first-crossing) using only the graph crossing. Keep the notation $s=S/n$, $`B_*=\gamma/s`$, $d_B$ and $C_{\rm bin}$ of that proof. At every $r=o(n)$,

~~~math
        S\ge C_{\rm bin}\ge (r-1)\ln4
              +\frac{\ln2}{2}d_{B_*}
              +\frac12\int_1^{B_*}d_B\,\frac{dB}{B}-o(1).
~~~

Indeed for $R\ge1/2$ we have $-\ln R\le(2\ln2)(1-R)$. As $S\ge(r-1)\ln4-O(r^2/n)$, the integrand of $e^{-F(4s)}$ there is at most $R^{2(r-1)}$. Below $1/2$ it is at most $e^{-2S}=o(4^{-r})$. Hence $e^{-F(4s)}\le M_{r-1}+o(4^{-r})\le(1+o(1))4^{-(r-1)}$. Apply the bound on $C_{\rm bin}-F(4s)$ at the same link.
