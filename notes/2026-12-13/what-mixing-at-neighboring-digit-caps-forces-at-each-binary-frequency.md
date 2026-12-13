# What mixing at neighboring digit caps forces at each binary frequency

Let $x\ne0$ in $\mathbb F_p$. Write $\mu_j$ for the law of the ordinary fair binary sum on $1,x,\ldots,x^{j-1}$, and $\nu_{j,N}$ for the law on these same sites when the digits are independent uniform integers from 0 through $N-1$. Suppose that for every integer $B\le N<2B$ the wide law $\nu_{m,N}$ is mixed with relative pointwise error at most $\epsilon<1$. At **every** $h\ne0$,

```math
 -\ln|\widehat\mu_n(h)|\gg
       \left\lfloor\frac n m\right\rfloor
       \frac{\min(B,\ln(1/\epsilon))}{B^2}.                                \tag{1}
```

A moment comparison uses only the averaged normalized squared error

```math
       D_B=\frac1B\sum_{N=B}^{2B-1}\sum_{h\ne0}
                             |\widehat\nu_{m,N}(h)|^2.
```

For absolute $C,c>0$ and $q=\lceil CB^2\rceil$, the actual fair binary walk on consecutive powers obeys

```math
      \max_v|p\mu_{mq}(v)-1|\le C D_B+p\exp(-c B).                       \tag{2}
```

In particular if $B/\ln p\to\infty$ and $D_B\to0$, pointwise mixing of the original fair-bit walk takes at most $O(m B^2)$ steps. The comparison rescales the individual frequencies at consecutive block starts by the actual multipliers $x^{jm}$. At the counting width $m\sim\ln p/\ln B$ this time scale may exceed $\lceil\log_2p\rceil$ substantially. [Wide-digit cutoff at growing radicals](exact-coverage-at-the-counting-threshold-for-growing-digit-alphabets.md)

## Choosing an alphabet away from the numerator zeros

For phases $t_i$ in turns let $`d_i=\|t_i\|_{\mathbb R/\mathbb Z}`$ and set $V=B^2\sum_i d_i^2$. With the continuous value at zero, put

```math
       K_N(t)=\left|\frac{\sin(\pi Nt)}{N\sin(\pi t)}\right|.
```

There are absolute constants $c_0,c_1,C_0>0$ such that if $B\ge2$ and $V\le c_0 B$, at least $c_1B$ integers $N\in[B,2B)$ satisfy

```math
                    \prod_i K_N(t_i)\ge\exp(-C_0 V).                      \tag{3}
```

For $a_i=Bd_i\le1/8$, the sinc bound $\sin(\pi u)/(\pi u)\ge\exp(-C u^2)$ on $|u|\le1/4$ gives $-\ln K_N(t_i)\le C a_i^2$ for every cap. For $a_i>1/8$, exclude all $N$ whose $Nd_i$ lies within $2d_i$ of an integer. There are $O(1+a_i)$ relevant integers, and at most five such $N$ per integer. The number excluded over all these sites is $O(\sum_{a_i>1/8}(1+a_i))=O(V)$. With $c_0$ sufficiently small at least $3B/4$ caps remain.

For one large site, the average over its allowed caps of the negative logarithm has total at most $C B a_i^2$ before division by $B$. Indeed the term $\ln(N|\sin(\pi t_i)|)$ is at most $\ln^+(2\pi a_i)$. For the numerator use $`|\sin(\pi u)|\ge2\|u\|`$. On either side of any integer nearest to $Nd_i$, the successive distances to that integer are separated by at least $d_i$ and at most $1/2$. Retained distances exceed $2d_i$. The sum of $\ln(1/(2v))$ over these distances is at most $`d_i^{-1}\int_0^{1/2}\ln(1/(2v))\,dv`$, by placing disjoint length-$`d_i`$ intervals immediately to their left. There are $O(1+a_i)$ choices of nearest integer. The resulting contribution is $O(B(1+1/a_i))=O(B)$, since $a_i>1/8$. All $-\ln K_N$ are nonnegative. Summing on the common retained caps now gives total $O(BV)$ from all sites. Markov's inequality gives (3), including the case $V=0$ directly.

For a single cap $N=B$ one may take just one phase $t=1/B$. Then $K_B(t)=0$ while $`B^2\|t\|^2=1`$. The same factor can be arbitrarily small on odd prime grids by approaching this phase. Using neighboring integer caps prevents a single accidental numerator zero from giving a large logarithmic loss in (3).

## Applying the comparison to consecutive powers

For $t_i=h x^i/p$, $0\le i<m$, the product in (3) is $|\widehat\nu_{m,N}(h)|$. Pointwise error at most $\epsilon$ implies this magnitude is at most $\epsilon$ for $h\ne0$. Therefore $V\gg\min(B,\ln(1/\epsilon))$. Since $`|\cos(\pi t)|\le\exp(-c\|t\|^2)`$, this pays the stated binary loss on one block. Apply the same bound at $x^{jm}h$ on every disjoint complete block of length $m$ inside the original $n$ positions. Their Fourier magnitudes multiply, proving (1).

Increase the absolute constant in $q=\lceil C B^2\rceil$ if needed. When $V\le c_0 B$, the cosine bound and (3) imply

```math
     |\widehat\mu_m(h)|^q\le
               C\frac1B\sum_{N=B}^{2B-1}|\widehat\nu_{m,N}(h)|^2 .
```

For $V>c_0 B$, the left side is at most $\exp(-cB)$. Sum over $h\ne0$. Hölder's inequality and multiplication by the nonzero scalars $x^{jm}$ give

```math
    \sum_{h\ne0}|\widehat\mu_{mq}(h)|
       =\sum_{h\ne0}\prod_{j=0}^{q-1}|\widehat\mu_m(x^{jm}h)|
       \le\sum_{h\ne0}|\widehat\mu_m(h)|^q .
```

Fourier inversion proves (2). If the pointwise hypothesis of (1) holds, then $D_B\le\epsilon^2$ by Parseval. For $B\le\ln p$ and arbitrary $J>0$, increasing the number of blocks to $q'=\lceil C_J B\ln p\rceil$ keeps the first contribution and bounds the second by $p^{-J}$ after summation. No independence of frequencies or randomization of the multiplier is used.

## A test at the ordinary width on a short multiplicative interval

There is a separate exact statement at one dyadic alphabet $B=2^k$. For any $h\ne0$, set $t=\lfloor n/m\rfloor\ge1$. Factoring each uniform digit into its $k$ independent bit positions gives

```math
    \prod_{a=0}^{k-1}|\widehat\mu_n(2^a h)|
       \le\prod_{j=0}^{t-1}|\widehat\nu_{m,B}(x^{jm}h)|.
```

If $\nu_{m,B}$ has relative pointwise error at most $\epsilon$, at least one of the $k$ **actual binary** Fourier coefficients on the left has magnitude at most $\epsilon^{t/k}$. This conclusion holds in every length-$`k`$ multiplicative interval under doubling, taking $h$ at its first member. At $n=\lceil\log_2p\rceil$ and $m\sim\ln p/\ln B$ with $k\to\infty$, the exponent $t/k$ tends to one. A pointwise result along each such interval still permits exceptional individual binary frequencies. The conclusion of a fixed exponential ordinary support exponent remains open.
