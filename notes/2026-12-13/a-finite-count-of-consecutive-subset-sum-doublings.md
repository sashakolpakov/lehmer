# How often can two consecutive blocks of powers keep almost all their subset sums?

Work in the additive group of the field with $p$ elements, for $p$ an odd prime. For $x\ne0$ and $m\ge1$, put
```math
 S_m(x)=\left\{\sum_{i=0}^{m-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\},
 \qquad Y_m(x)=|S_m(x)|,\qquad n=\lceil\log_2p\rceil.
```
The empty sum is included. The first and second halves of a word of length $2m$ give the exact identity
```math
 S_{2m}(x)=S_m(x)+x^m S_m(x).
```
There are $Y_m(x)^2$ possible ordered pairs of subtotals. Say that width $m$ passes if $Y_{2m}(x)\le Y_m(x)^{3/2}$. Equivalently the integer counts satisfy $Y_{2m}(x)^2\le Y_m(x)^3$.

## The open problem

Find an integer $J\ge1$ and a real $D>0$, both absolute. For each prime let $N_J(p)$ count the distinct multipliers $x$ of multiplicative order greater than $\sqrt p$ which fail **every** width
```math
              n,\ 2n,\ 4n,\ \ldots,\ 2^{J-1}n .
```
Prove that for some sequence $X_i\to\infty$ the proportion of primes $X_i<p\le2X_i$ with $N_J(p)>D\ln p$ tends to zero. The same $J,D$ must work along that sequence. For each $p,x$, the passing width may depend on both.

This is equivalent to the original short-list question. Set $a=\lfloor\log_2 n\rfloor$. Does there exist $c>0$ such that, for every sufficiently large prime and every $x$ of order at least $n$, one can retain at least $ca$ of the first $a$ powers with total weight at most one at each residue? Each nonempty subset of $k$ retained positions ending at that residue contributes $2^{-k}$, including at the zero residue.

## What is proved

- A slowly growing number of comparisons suffices at **every** sufficiently large prime and every multiplier of order at least $n$. The first passing index $j$, with $m=2^j n$, is at most $3(\ln\ln n-\ln\ln\ln n)/\ln(3/2)+O(1)$. Indeed $\ln Y_n(x)\ge c_0 n(\ln\ln n/\ln n)^3$ at this order. Failure at the first $j$ widths forces $(3/2)^j\ln Y_n(x)\le\ln p$.
- **Two comparisons are insufficient.** For every fixed $D>0$, a positive proportion of the primes in each sufficiently large dyadic interval have more than $D\ln p$ distinct multipliers of order greater than $\sqrt p$ failing both $m=n$ and $m=2n$. The proportion may depend on $D$. This holds even if the exponent $3/2$ is replaced by any fixed exponent strictly below two and above one.
- **The loss of a fixed power matters.** A collision in the addition of two subtotals gives at most $Y_{2m}\le Y_m^2-1$. Passing requires the stronger inequality $Y_{2m}^2\le Y_m^3$. An isolated prime or a single failing multiplier cannot settle the count in the open problem.

## An exact example

At $p=100019$, the multiplier $x=73392$ has order $100018$ and $n=17$. The counts at widths $17,34,68$ are $2094,100019,100019$. The first comparison fails, because $100019^2>2094^3$. The second passes. They can be computed by starting with $`\{0\}`$ and adjoining the translate by $x^j$ at each step $j$. The interval tests above all use this same multiplier as the width changes.
