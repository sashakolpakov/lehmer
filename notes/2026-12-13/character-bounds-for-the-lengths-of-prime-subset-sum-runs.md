# Character bounds for the lengths of prime subset-sum runs

Let $`p`$ be an odd prime. Let $`\nu`$ be the law of $`Y=\sum_{j=1}^m B_j a_j`$ on $`C_p`$, with independent fair bits and arbitrary jumps. Suppose its support omits at least one residue. This holds at the binary width $`m=\lceil\log_2p\rceil-1`$. At each height $`v>0`$, take the consecutive intervals in $`\{y:\nu(y)\ge v\}`$. Give each interval $`I`$ mass $`|I|\,dv`$, and write $`L`$ for the length of the sampled interval. A uniform site in that interval has law $`\nu`$. The longest interval length is $`T`$, and the weighted common overlap $`A`$ satisfies

```math
 1+6A=\mathbb E L^2,\qquad
 A=\sum_{l\ge1}l\sum_y\min_{0\le i\le l}\nu(y+i).
```

Indeed a run of $`k`$ sites contains $`(k-l)_+`$ segments of $`l`$ edges. Summing their contributions gives the identity. [Consecutive primitive matches](the-weighted-count-of-consecutive-primitive-matches.md)

## A character at the scale of the interval

For $`h\ne0`$ put $`s=\|h/p\|`$, where the norm is distance to the nearest integer. Let $`u_j`$ be the centered representative of $`ha_j/p`$ modulo one and put $`E(h)=\sum_j u_j^2`$. For any real $`t\ge 3`$ and any character with $`ts\ge1`$,

```math
 \Pr(L\ge t)\le 12\exp[-1/(72E(h))].                                    \tag{1}
```

The exponential is zero when its energy denominator is zero. To prove (1), center the character phase at $`c=\sum_j u_j/2`$. The random phase of the endpoint is $`c+Z`$ modulo one, with $`Z=\sum_j (B_j-1/2)u_j`$. Hence

```math
 \Pr(\|hY/p-c\|\ge w)\le 2\exp[-2w^2/E(h)].
```

On an interval of $`k\ge t`$ sites the character average has modulus at most $`1/(k|\sin(\pi s)|)\le1/(2ks)\le 1/2`$ by summing a geometric progression. If a fraction $`q`$ of the interval lies outside the central arc of radius $`1/12`$, its centered average has real part at least $`(1-q)\cos(\pi/6)-q`$. Thus $`q\ge(\cos(\pi/6)-1/2)/(1+\cos(\pi/6))>1/6`$. Integrate over the long intervals and apply the tail estimate at $`w=1/12`$.

Take $`E(t)=\min_{h:\,t\|h/p\|\ge1} E(h)`$. For every dyadic integer $`a\ge4`$,

```math
 1+6A\le a^2+48\sum_{a\le t\le T,\ t\ {\rm dyadic}}
                          t^2\exp[-1/(72E(t))].                           \tag{2}
```

Partition the possible lengths at $`a,2a,4a,\ldots`$ and use (1) at the lower endpoint of each bin. Consequently $`E(t)\le\kappa/\ln t`$ on these scales for some fixed $`\kappa<1/144`$ gives an absolute bound on $`A`$ depending only on $`a,\kappa`$. Conversely, whenever $`A\ge16`$ there is a dyadic scale $`\sqrt A\le t\le T`$ at which **every** character with $`t\|h/p\|\ge1`$ has $`E(h)>1/(288\ln t)`$. Indeed choose $`a`$ as the least power of two at least $`\sqrt A`$. Failure of this conclusion would make the right side of (2) at most $`4A+64/a^2<1+6A`$.

## Allowing concentrated exceptional jumps

Split the jumps into two sets $`J,D`$ and fix a nonzero character. Suppose the phase of $`\sum_{j\in D}B_j a_j`$ takes values in some set of $`K`$ phases with probability at least $`1-\epsilon`$. Let $`U=\sum_{j\in J}u_j^2`$. For $`1/t\le s\le1/(100K)`$,

```math
 \Pr(L\ge t)\le 2\epsilon+4\exp[-1/(5000K^2U)].                          \tag{3}
```

Center the $`J`$-sum at its mean phase. Except on a set of probability at most $`\epsilon+2\exp[-1/(5000K^2U)]`$, the full endpoint phase belongs to a union of $`K`$ arcs of radius $`w=1/(100K)`$. Consider any interval of $`k\ge t`$ sites. After possibly reversing the interval, its unwrapped phases have successive difference $`s`$ and span at most $`ks`$. Each target arc lifts to intervals of length $`2w`$ spaced one unit apart. At most $`ks+2`$ such intervals meet the span, and each contains at most $`2w/s+1`$ sites. The covered fraction is at most

```math
 K(ks+2)(2w/s+1)/k\le 3K(2w+s)\le 9/100.
```

Thus at least half of every long interval lies outside the arcs. Averaging yields (3). The character, the exceptional sites and their phase set may all vary with the scale. In particular, at most $`b`$ arbitrary exceptional jumps cost $`K\le 2^b`$, regardless of their sizes. The dyadic second-moment sum converges uniformly if $`\epsilon=O(t^{-2-\delta})`$ and $`K^2U\le1/[5000(2+\delta)\ln t]`$ at every dyadic scale above a fixed threshold, for fixed $`\delta>0`$ and a uniform implied constant.

## The coefficient in a single-character second-moment bound

There is also a direct estimate preserving the coefficient of the real phase variance,

```math
 A\le \frac{E(h)}{2s^2}+\frac{T^3}{3}\exp[-1/(8E(h))].                 \tag{4}
```

Let $`f(y)`$ be the principal representative of $`hy/p-c`$. Since $`|f(Y)|\le|Z|`$, one has $`\mathbb E f(Y)^2\le E(h)/4`$. On any interval where this representative advances by the signed initial phase at every step, its conditional variance is $`s^2(L^2-1)/12`$. On every other interval a crossing of the principal cut has adjacent values separated by $`1-s`$. At least one site then has $`|f|\ge(1-s)/2\ge1/4`$. Since $`L\le T`$, the mass of crossing intervals is at most $`T\Pr(|f(Y)|\ge1/4)\le2T\exp[-1/(8E(h))]`$. Use the second moment on the first set of intervals and $`L^2-1\le T^2`$ on the second to get (4).

For the retained power lists $`a_j=x^j`$ at all sufficiently large primes one may put $`T\le n=\lceil\log_2p\rceil`$. Their adjacent endpoint comparisons lift to a nontorsion algebraic unit $`\alpha`$. Walking along a run therefore lifts its two extremes to native binary endpoints differing by $`T-1`$. At a contracting conjugate $`\beta`$ their difference has modulus at most $`\sum_{j=1}^{n-1}|\beta|^j<n-1`$. In particular a sequence of these lists has $`A\le C/2+o(1)`$ whenever it admits characters with $`E(h)/s^2\le C`$ and $`E(h)\ln n\to0`$. These finite tests do not supply the requisite characters for all retained multipliers. [Retention and faithful adjacent comparisons](primitive-switches-preserve-the-binary-fiber-marginals.md#an-exact-path-cover-on-the-tail-cube)
