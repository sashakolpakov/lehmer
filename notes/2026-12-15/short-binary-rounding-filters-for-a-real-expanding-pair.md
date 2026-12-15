# Short binary rounding filters for a real expanding pair

Let $u,v$ be real numbers with $|u|,|v|\ge1$ and $1.17628\le|uv|\le1.177$. Write $p(z)=(1-uz)(1-vz)$ and define the coefficient tail of a polynomial by $L(Q)=\sum_{j\ge1}|[z^j]Q|$. All decimal constants below are exact rationals.

**Theorem.** For every phase $\zeta$ on the corresponding unit-circle arc below there is a real polynomial $Q$ of degree at most $12$, with $Q(0)=1$, $p\mid Q$, $Q(\zeta)=0$, $p(\zeta)\ne0$, and $L(Q)<1.952$. The three arcs are given by

- $`-2\le2\mathop{\mathrm{Re}}\zeta\le-1.99`$ for $u,v>0$,
- $`1.99\le2\mathop{\mathrm{Re}}\zeta\le2`$ for $u,v<0$,
- $`|2\mathop{\mathrm{Re}}\zeta|\le0.1`$ for $uv<0$.

Each nonreal phase is a simple zero of the prescribed quadratic factor. The construction allows $u=v$ and $|u|=1$ or $|v|=1$.

## Equal signs

For $u,v>0$, put $a=u+v$, $b=uv$, and $`c=-2\mathop{\mathrm{Re}}\zeta`$. The inequalities $2\sqrt{b}\le a\le1+b$ give $2.168\le a\le2.177$. The proposed filter is

```math
Q(z)=(1-az+bz^2)(1+cz+z^2)H(z),
```

where the coefficients of $1000H$ in ascending order are

```math
(1000,50,876,77,718,83,522,60,287).
```

The second factor vanishes at $\zeta$ and $\bar\zeta$. Every zero of the first factor is positive real. Each coefficient of $Q$ depends affinely on each variable $a,b,c$ separately, so $L(Q)$ is convex along each coordinate line. Its maximum on the box $[2.168,2.177]\times[1.17628,1.177]\times[1.99,2]$ is attained at a corner. Here are the corner values in integer arithmetic.

| $a$ | $b$ | $10^{10}L(Q)$ at $c=1.99$ | $10^{10}L(Q)$ at $c=2$ |
| --- | --- | ---: | ---: |
| $2.168$ | $1.17628$ | 19452912356 | 19445752000 |
| $2.168$ | $1.177$ | 19514654300 | 19510280000 |
| $2.177$ | $1.17628$ | 19514588920 | 19519407200 |
| $2.177$ | $1.177$ | 19515693600 | 19498320000 |

For example, each entry is the sum of absolute coefficients of positive degree in the product of the integer polynomials with coefficient lists $(100000,-100000a,100000b)$, $(100,100c,100)$, and the displayed list for $1000H$. The maximum is $`19\,519\,407\,200`$, giving $L(Q)\le1.95194072$. For $u,v<0$ apply the positive case to $-u,-v$ and $-\zeta$, then substitute $-z$.

## Opposite signs

Write $t=|uv|$ and again set $a=u+v$, $b=uv=-t$, $`c=-2\mathop{\mathrm{Re}}\zeta`$. Take $Q=p(1+cz+z^2)$. The phase is nonreal, so $p(\zeta)\ne0$. Since $|a|\le t-1$, direct multiplication gives

```math
L\bigl(p(1+z^2)\bigr)=2|a|+|1-t|+t\le4t-3.
```

The correction $czp$ contributes at most $|c|(1+|a|+t)\le0.2t$. Thus $L(Q)\le4.2t-3\le1.9434$ on the full arc.
