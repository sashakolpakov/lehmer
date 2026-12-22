# A Tauberian test at one odd frequency for the original binary counts

Use only the number of distinct ordinary subset sums. The number of powers equals the bit length of the prime. There is no rank computation, no second multiplier and no condition beyond the order lower bound on the first multiplier.

## One integer per length

For $j\ge2$ put $n=2^j$. At each $n$-bit prime $p$ and each $x$ of order at least $n$ in its multiplicative group count the elements of

```math
     \left\{\sum_{i=0}^{n-1}\epsilon_i x^i\bmod p:
                           \epsilon_i\in\{0,1\}\right\}.
```

Let $`W_j`$ be the smallest count over these inputs and set

```math
     b_j=\min\{2^j,300\lceil\log_2 W_j\rceil\},\qquad
     R_j=\frac{2^j}{b_j},\qquad u_j=\ln R_j.
```

Set $`R_1=1`$ and $`u_0=u_1=0`$. For $N\ge2$ define the real number

```math
  A_N(q)=\frac12\Re\left[(1-z)\sum_{j=1}^N u_j z^j\right],
          \qquad z=\exp\left(\frac{\pi i q}{N+1}\right).
```

Write $h$ for the infimum of the positive log Mahler measures of algebraic units, $\rho=(\ln 2)/300$ and $`V=\ln(\rho/\min\{\rho,h\})`$, allowing $+\infty$.

**Theorem.** Uniformly over all the indicated choices, including a different choice at every $N$,

```math
 \boxed{\displaystyle
   A_N(q)\longrightarrow V,\qquad
     1\le q\le\frac{N+1}{\ln^2(2N)},\quad q\text{ odd}.}             \tag{1}
```

The weights of the $`u_j`$ are $\sin(\theta/2)\sin((j+1/2)\theta)$ where $\theta=\pi q/(N+1)$. They change sign many times for growing $q$. **Just an upper bound on one such signed sum along any subsequence suffices for uniform exponential growth.** If the gap fails, even the minimum in (1) tends to positive infinity.

There is an alternative using only integer comparisons. Let $N=rL$ for positive integers $r,L$ with $r$ odd and $L\ge\ln^2(2N)$. Then as $N\to\infty$,

```math
 \boxed{\displaystyle
     \frac1L\ln
       \frac{\prod_{\lfloor(j-1)/L\rfloor\ {\rm even}}R_j}
            {\prod_{\lfloor(j-1)/L\rfloor\ {\rm odd}}R_j}
                 \longrightarrow V.}                               \tag{2}
```

Both products run over $1\le j\le N$. In particular it suffices that this ratio be at most $C^L$ for one fixed integer $C$ along **any** infinite sequence of such choices. One may clear all denominators. For instance one may use $L=k^2$ and $r$ the largest odd integer below $2^k$ for all sufficiently large $k$. The number of factors on each side can thus be exponentially large in $\sqrt L$. The upper bound remains unproved.

## Comparison with a monotone sequence

For $j\ge2$ let $`g_j`$ be the minimum of $\rho$ and the positive log measures of nontorsion algebraic units of degree at most $2^j$. Write $`v_j=\ln(\rho/g_j)`$ and $`v_0=v_1=0`$. The sequence $`v_j`$ increases weakly to $V$. The [degree bound (3)](the-second-term-in-the-fourth-root-bound.md) and finiteness in bounded degree give

```math
       g_j\gg (\ln(2j)/j)^3,\qquad 0\le v_j\le3\ln j+O(1).
```

We claim that $`0\le u_j\le v_j`$ and

```math
          \boxed{\displaystyle
          \sum_{j=1}^J(v_j-u_j)\ll 1+\ln(2J)\, v_J .}               \tag{3}
```

Indeed put $`c_j=\rho b_j/2^j`$, so $`u_j=\ln(\rho/c_j)`$. When $`c_j<\rho`$, the [finite inverse estimate (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a unit of degree at most $n/40$ with log measure at most $`(\ln W_j)/n\le c_j`$. Hence $`c_j\ge g_j`$ in either case.

For the opposite comparison put $`l(j)=\lceil 8\log_2 j\rceil`$. At large $j$,

```math
                     c_j\le g_{j-l(j)}+O(j^{-7}).                    \tag{4}
```

It is immediate when $`g_{j-l(j)}=\rho`$. Otherwise choose an attaining unit $\alpha$ of degree $d\le n/j^8$. The [large order reductions argument](one-short-word-for-every-simultaneous-list-of-slow-prime-strides.md#large-order-reductions) applies at this bit length. In detail, if $\Delta$ is the absolute discriminant of $\mathbb Q(\alpha)$, then $\ln(\Delta d^d)\ll d\ln(2d)\ll n/j^7=o(n)$. Thus the two relative errors for the prime ideal count tend to zero, and any exceptional zero has distance at least $\exp(-o(n))$ from one. As in the linked argument, subtracting the endpoints leaves $2^{n-o(n)}$ degree-one primes, even after discarding primes of order at most $2^{n/3}$. In particular a reduction of order at least $n$ exists. Reduction can only decrease the number of sums. The [norm packing upper bound](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#one-length-and-one-rank-per-degree) and rounding now give

```math
            c_j\le g_{j-l(j)}+\frac{d\ln(8n)+\ln2}{n}.
```

This proves (4). Dividing by $`g_{j-l(j)}\gg j^{-3}`$ gives

```math
                  v_{j-l(j)}-O(j^{-4})\le u_j\le v_j .
```

In the sum up to $J$, replace the lag by $l(J)$, extending $`v_j`$ by zero for negative indices. The differences then telescope to at most $`l(J)v_J`$, proving (3). We have not assumed monotonicity of the finite prime counts. The same sandwich gives $`u_j\to V`$, with the extended interpretation. Positivity of $h$ is equivalent to [uniform exponential growth at all bit lengths](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) by the lower bound there and reduction of a fixed small unit as in (4).

## The endpoint and the sign changes

Put $`d_j=v_j-v_{j-1}\ge0`$. With $v$ in place of $u$, summation by parts and $z^{N+1}=-1$ give the exact identity

```math
  \frac12\Re\left[(1-z)\sum_{j=1}^N v_j z^j\right]
          =\sum_{j=1}^N d_j\frac{1+\cos(j\theta)}2 .                \tag{5}
```

All weights on the right belong to $[0,1]$ and tend to one at every fixed $j$, uniformly in (1). For finite $V$ the sum tends to $V$ by summability. For infinite $V$ keep any fixed initial segment to get arbitrarily large lower bounds. By (3) the error from replacing $v$ by $u$ is

```math
       O\!\left(\theta(1+\ln(2N)v_N)\right)
                      =O\!\left(\frac{1+v_N}{\ln(2N)}\right).
```

It tends to zero for finite $V$ and is bounded absolutely in the other case. This proves (1). In particular the lower bound from (5) at finite $N$ is $`\tfrac12 v_{\lfloor(N+1)/(2q)\rfloor}`$ before subtracting the error.

For (2) replace the Fourier weights by $(-1)^{\lfloor(j-1)/L\rfloor}/L$. Every suffix sum of these weights lies in $[0,1]$, since the last block is positive and whole blocks cancel in pairs. For every fixed starting index the suffix sum tends to one, since the first block is positive and $L\to\infty$. After summation by parts these suffix sums are exactly the weights on $`d_j`$. The error in (3) divided by $L$ again tends to zero for finite $V$ and is bounded otherwise. This proves (2).

## The Abel and Dirichlet series

Define the two functions

```math
   F(z)=(1-z)\sum_{j\ge1}u_j z^j,\qquad
   D(s)=\sum_{j\ge1}(u_j-u_{j-1})j^{-s}.
```

The first converges for $`|z|<1`$, the second for $\Re s>0$ by summation by parts. Estimate (3) gives

```math
 \begin{aligned}
     F(z)&=\sum_{j\ge1}d_j z^j+
        O\left(|1-z|\ln^2\frac{e}{1-|z|}\right),
     \\ D(s)&=\sum_{j\ge1}d_j j^{-s}+E(s),\qquad
       E\ \text{holomorphic on }\Re s>-1,\quad E(0)=0 .
 \end{aligned} \tag{6}
```

Indeed the accumulated absolute discrepancy through $J$ is $O(\ln^2(2J))$. Summing this against $`(1-|z|)|z|^J`$ gives the radial error factor, by splitting into blocks of length $`\lceil 1/(1-|z|)\rceil`$. The other error is

```math
             E(s)=\sum_{j\ge1}(u_j-v_j)
                              \big(j^{-s}-(j+1)^{-s}\big).
```

On a compact set in the indicated half-plane the difference is $O(j^{-\epsilon})$ for some $\epsilon>0$, so (3) gives local uniform absolute convergence by dyadic grouping. Every term vanishes at zero. This continues the error alone.

Thus along the real axes

```math
             \lim_{z\uparrow1}F(z)=
             \lim_{s\downarrow0}D(s)=\sum_{j\ge1}d_j=V .
```

The forward limits are Abelian. The estimate (3) is what permits a converse from a single signed finite sum in (1) or (2). The unconditional bound for either normalized sum is $O(\ln(2N))$. No uniform upper bound along a subsequence is known here.
