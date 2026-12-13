# How many intervals can contain a small binary power sumset?

Let $`S_n(x)=\{\sum_{i<n} e_i x^i:e_i\in\{0,1\}\}`$ inside $`\mathbb F_p`$, where $`x\ne0`$ and $`p`$ is an odd prime. There are two recursions for the same set:

```math
 S_{n+1}=S_n+\{0,x^n\}=xS_n+\{0,1\}.
```

Consequently the number of new sums equals both the number of runs of $`S_n`$ in step $`x^n`$ and the number in step $`x^{-1}`$, as long as $`S_n`$ is a proper nonempty set. Here a run is a maximal uninterrupted string around the cycle in the indicated step. Translating by one step adds precisely one site at the end of each run.

If $`S_n`$ is an arithmetic progression with any nonzero step $`d`$ and $`x^{n+1}\ne\pm1`$, then

```math
                      |S_{n+1}|=\min(2|S_n|,p).                       \qquad (1)
```

Indeed an interval of length $`m`$ in step $`d`$ gains exactly $`\min(m,p-m,\|h/d\|_p)`$ sites under union with its translate by $`h`$, where the last term is the least absolute integer representative. If the equal gains in directions $`x^n`$ and $`x^{-1}`$ fall below $`\min(m,p-m)`$, their least absolute representatives after division by $`d`$ agree in magnitude. Thus $`x^n=\pm x^{-1}`$. This proves (1), including the case where the sumset fills the group.

## Intersections of short progressions

The interval calculation has a robust version. For $`z\ne0`$ write
```math
             H(z)=\min_{b\equiv za\bmod p,\ (a,b)\ne(0,0)}
                                     \max(|a|,|b|).
```
Take a union $`B`$ of $`k`$ disjoint intervals in any common nonzero step, of total size $`M`$. If $`2M^2<p`$, then for every translation $`t`$,
```math
                        |B\cap(zB+t)|\le k^2+\frac{kM}{H(z)}.          \qquad (2)
```

To see this, divide by the common step. For each ordered pair of intervals of lengths $`L,L'`$, choose consecutive integer representatives, even if they cross zero modulo $`p`$. Overlap points correspond to integer pairs in this rectangle on the congruence $`v=zu+t'`$. Any two solutions have difference $`(a,b)`$ with $`b\equiv za\bmod p`$ and both coordinates of absolute value less than $`M`$. If every rectangle has at most one solution, (2) follows. Otherwise $`H(z)<M`$. Choose a shortest vector $`(a_0,b_0)`$. Both entries are nonzero, and their greatest common divisor is one, since any common divisor less than $`p`$ can be divided out of the congruence. Every rectangle difference is parallel to this vector: the determinant is a multiple of $`p`$ of absolute value at most $`2M^2<p`$. The integral differences are therefore integral multiples of $`(a_0,b_0)`$. If $`|a_0|=H(z)`$, a rectangle contains at most $`1+L/H(z)`$ solutions. Summing over pairs gives (2). If $`|b_0|=H(z)`$, use $`L'`$ instead.

Write $`A=S_n(x)`$, $`m=|A|`$ and $`E=|A\setminus B|`$. For $`h\ge1`$, $`A\subseteq S_{n+h}=x^h A+S_h`$. A point of $`A`$ missed by $`B`$ costs one omission, and a missed point used as an input can supply at most $`|S_h|`$ outputs. It follows from (2) that
```math
         m\le(1+|S_h|)E+|S_h|\left(k^2+\frac{kM}{H(x^h)}\right).     \qquad (3)
```

As a first consequence, suppose $`m`$ tends to infinity, $`m^2=o(p)`$, and $`A`$ differs from a single arithmetic progression in $`o(m)`$ sites. Then necessarily $`H(x)\le2`$ for all large $`p`$: otherwise (3) with $`h=k=1`$ would give $`m\le(2/3+o(1))m`$. The only such nonzero multipliers are $`\pm1,\pm2,\pm1/2`$. For the latter four, $`|S_j|=\min(2^j,p)`$ at every length. This follows from the usual base-two interval, changing the sign of alternate bits by complementing them when passing from $`x`$ to $`-x`$, and reversing all positions and rescaling when passing to $`x^{-1}`$.

## A power lower bound on the number of runs

Suppose $`16m^2<p`$. Outside the six multipliers just listed, the number $`k`$ of runs of $`S_n(x)`$ in **every** nonzero direction satisfies, with an absolute $`c>0`$,

```math
             k\ge c\,m^{\,\log(3/2)/\log(9/2)}.                       \qquad (4)
```

Use $`B=A`$ with its given run decomposition, so $`M=m`$ and $`E=0`$ in (3). Set $`h_0=\lfloor\log_2(m/(2k^2))\rfloor`$. If $`h_0<1`$ we already have $`k>\sqrt m/2`$. Otherwise for every $`1\le j\le h_0`$, (3) with $`|S_j|\le2^j`$ implies
```math
                           H(x^j)\le 2^{j+1}k .                         \qquad (5)
```

Choose reduced rational representatives $`r_j`$ of $`x^j`$ of these heights (numerator and denominator are both nonzero). The congruence $`r_1r_{j-1}\equiv r_j\bmod p`$ for $`2\le j\le h_0`$ is an equality of rationals. After clearing denominators its cross-difference has magnitude at most
```math
       2H(x)H(x^{j-1})H(x^j)\le 16\cdot4^{h_0}k^3
           \le 4m^2/k < p .
```
Thus $`r_j=r_1^j`$ and $`H(x^j)=H(x)^j`$, since powers of a reduced fraction are reduced. In particular $`(3/2)^{h_0}\le2k`$ by (5), since $`H(x)\ge3`$. With $`a=\log_2(3/2)`$, we get $`(m/(4k^2))^a\le2k`$. Solving gives (4), with exponent $`a/(1+2a)>1/4`$.

For $`n=\lceil C\log p\rceil`$, suppose $`x`$ has multiplicative order at least $`(\log_2 p)^2`$. Its first $`n`$ powers are distinct and contain no opposite pair for large $`p`$. Balandraud's subset-sum theorem gives $`m\ge\min(p,1+n(n+1)/2)`$. Thus if $`0<\delta<\min(1/2,C\log2)`$ and $`m\le p^\delta`$, the four signed dyadic choices are excluded by their exact sizes and the two order-one or order-two choices are ineligible. By (4), in any cyclic ordering such a support has more than any fixed multiple of $`\sqrt{\log p}`$ runs for large $`p`$. This rules out the interval explanation for slow growth. A uniform exponential lower bound on the remaining supports remains open. [Balandraud, Theorem 5](https://arxiv.org/pdf/0907.3492).
