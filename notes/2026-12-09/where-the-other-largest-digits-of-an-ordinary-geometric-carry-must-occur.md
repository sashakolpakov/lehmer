# Where the other largest digits of an ordinary geometric carry must occur

Let $\beta$ be a fixed Salem number, put $h=\log\beta$, and take $b=2$ or $3$. For all sufficiently small $h>0$, set
```math
 g=\left\lceil\frac{\log b}{h}\right\rceil+4,\qquad
 \gamma=\beta^g,\qquad L=\frac{\log(\gamma/(\gamma-b))}{\log\gamma}.
```
Thus $4h\le\log(\gamma/b)<5h$ (with a non-strict upper bound also sufficient) and $L=O(\log(1/h))$. There is an absolute $c>0$. At every sufficiently large original width $n$ (depending on $\beta$) and every site $n/3\le t\le2n/3$, there is a nonzero integer return supported on sites $t+jg\in[0,n)$ with the following properties.

* Its coefficient at $t$ is $b$. Every other coefficient of magnitude $b$ lies strictly to the left of $t-cg/h$. At least one such other coefficient occurs. All remaining coefficients have absolute value at most $b-1$.
* Its last nonzero coefficient is at $t+sg$ for an integer $1\le s<L$. Its coefficients on the successive stride sites from $t$ to this last site are exactly $b,b-1,\ldots,b-1,-1$, with $s-1$ entries equal to $b-1$.
* There is also a return reflected about $t$ with the reversed orientation. More generally a fixed set $F$ of up to $\lfloor c/h\rfloor$ other original sites may be prescribed, and both returns can be chosen so that no site of $F$ carries magnitude $b$.

The returns vanish at the original $\beta$ and at every modular root $y$ of its minimal polynomial. When $n=\lfloor\log_2 p\rfloor$ at a reducing prime, the corresponding impossibility of an isolated single magnitude-$`b`$ digit holds over that prime as well, for all sufficiently large $p$. For $b=2$ the other digits lie in the ordinary signed alphabet outside the distant exceptional positions. The short termination distance is $O(\log(1/h)/h)$ original sites, whereas another largest digit is required at distance at least $c'/h^2$ in the opposite direction.

## Greedy enlargement in the order of the original powers

Take $m=\lfloor n/(4g)\rfloor$. At $1,\gamma,\ldots,\gamma^{m-1}$ the $b$-digit box with alphabet $0,\ldots,b-1$ is proper. In any difference, the largest nonzero weight exceeds the sum of all smaller possible magnitudes because $\gamma>b$. The $(b+1)$-digit box has at most $C_\beta(2m)^{d-2}\gamma^m$ values for $d=\deg\beta$: the expanding real interval has length $O_\beta(\gamma^m)$, the contracting coordinate stays bounded, and the unit-circle coordinates are $O(m)$. Norm separation gives the stated bound. The degree of $\gamma$ is $d$, since the only conjugate of $\beta$ whose $`g`$th power is $\beta^g$ is $\beta$ itself.

Try a $`(b+1)`$st digit at sites $0,1,\ldots,m-1$ in order, permanently retaining it only when the resulting mixed box stays proper. Write $J$ for the set of retained sites. Counting the final mixed box shows
```math
   |J|\log(1+1/b)\le m\log(\gamma/b)+O_\beta(\log(2m)).
```
In particular $|J|\le C h m$ with an absolute $C$ for the two stated radices, for all sufficiently large $m$ at each source. For every rejected $i$, the failed test supplies a relation in these $m$ stride positions. Its coefficient at $i$ must be $\pm b$ since otherwise that relation would already violate the injective mixed box before the test. Choose the sign to make it $+b$. All other maximum-height entries occur at earlier members of $J$; the support can include smaller digits on either side. This directed property is the reason for performing the enlargement in the stated order. [Mixed-box argument on a common ordinary progression](a-full-signed-box-around-a-typical-ordinary-prime-endpoint.md#one-fixed-progression-at-many-ordinary-centers)

For each such $i$ translate the physical sites by $t-gi$. The full support lies in $[0,n)$ for the stated $t$ since its width is at most $gm\le n/4$. To clear the $\lfloor c/h\rfloor$ preceding stride positions, discard $i$ if $i-j$ is in $J$ for $0\le j\le\lfloor c/h\rfloor$. To clear $F$ as well, observe that each prescribed site $v$ rules out at most $|J|$ candidate shifts, since $v=t+g(j-i)$ with $j\in J$ uniquely determines $i$ for each $j$. Taking $c$ sufficiently small leaves at least one candidate. To reflect its polynomial, reverse the stride sites about $t$. This preserves vanishing by the reciprocal conjugacy $\beta\leftrightarrow\beta^{-1}$. To clear $F$ in both orientations at once, include the reflected forbidden sites in the same count, reducing $c$ if needed.

## The last-largest-digit identity and the necessity of a remote carry

Let $A(T)=\sum_{j=0}^D a_jT^j$ vanish at $\gamma$, with $|a_j|\le b$ and $a_D\ne0$. The upper bound $b/(\gamma-1)<2$ on the normalized sum of all earlier absolute magnitudes forces $|a_D|=1$. Normalize it to $-1$. For the highest index $i$ with $|a_i|=b$ one has $i<D$ and
```math
   \sum_{j\lt D}(a_j-(b-1))\gamma^j
           =\frac{(\gamma-b)\gamma^D+(b-1)}{\gamma-1}>0.
```
Positive contributions come only from digits $+b$. If $a_i=-b$, the cost there exceeds all possible positive contributions below $i$. Thus $a_i=+b$. If any intervening digit at $i<j<D$ were below $b-1$, it would cost at least $\gamma^{i+1}$, while the total positive contributions are at most $\gamma^{i+1}/(\gamma-1)<\gamma^{i+1}$. This proves the forced terminal pattern. The same bound in the displayed identity gives $D-i<L$. Consequently the normalized small-digit part strictly below the peak satisfies the exact identity
```math
    \sum_{j\lt i} a_j\gamma^{j-i}=(\gamma-b)(1+\gamma+\cdots+\gamma^{D-i-1}).
```

Suppose only one magnitude-$`b`$ digit were present. Dropping leading zero positions, apply the upper endpoint bound at both $\gamma$ and its reciprocal via reversal. The polynomial would have degree strictly below $2L$. On the other hand the integer $|N(\beta-1)|\ge1$ gives
```math
      1\le (\beta-1)^2\beta^{-1}2^{d-2},\qquad
      d\ge 2+\frac{\log(\beta/(\beta-1)^2)}{\log 2}.
```
For $h$ small, $\beta-1\le2h$ and consequently $d\ge2\log_2(1/h)$. Also $\gamma/(\gamma-b)=1/(1-e^{-\log(\gamma/b)})\le1/(2h)$ for small $h$, since $\log(\gamma/b)\ge4h$. As $\gamma>b\ge2$, this gives $2L<2\log_2(1/h)\le d$. This contradicts the minimal degree of $\gamma$. In the constructed left-directed relation the required further magnitude-$`b`$ entry can therefore occur only beyond the cleared gap.

For the modular impossibility at the natural width, a proposed stride return on original positions, after removing an initial power, is a polynomial at $\beta$ of degree below $n$ and coefficient height at most $b$. A nonzero native value has absolute norm at most $C_\beta(2n)^{d-2}\beta^n<p$ eventually, since $\beta<2$. Every modular return of this form therefore lifts. The construction locates the other largest digits and gives an exact terminal word; obtaining an integer residue in the annulus required for a uniform ordinary growth exponent remains open.

## An instance at Lehmer's number

At $\tau=1.176280818\ldots$ use $b=3,g=7$ and $\gamma=\tau^7$. Substitution of the rational bounds $1.17628<\tau<1.17629$ gives $(\gamma/3)^7<4/3$ and $\gamma^2(\gamma-3)>1$. Thus the limiting upper bound on $|J|/m$ is strictly below $1/7$, and $L<3$. At all sufficiently large widths some rejected $i$ has none of $i-6,\ldots,i$ in $J$. Translating, every central site supports a carry with coefficient $3$, a terminating $-1$ at distance $7$ or $14$ to the right, and at least one further coefficient of magnitude three at distance at least $49$ to its left. The exclusion of a single spike follows from $2L<6<10=\deg\tau^7$. At $b=2,g=5$, the inequalities $(\tau^5/2)^3<3/2$ and $(\tau^5)^2(\tau^5-2)>1$ give a terminating $-1$ within ten positions right and a required second magnitude-two digit at least fifteen positions left. [Root isolation for Lehmer's number](the-positive-first-and-second-readings-at-lehmers-number-have-full-growth.md#a-rational-rectangle-covered-by-signed-prefixes-of-varying-lengths)

The two largest digits can actually be placed arbitrarily far apart in this example. The following signed polynomial $R$ is given by its ascending coefficient list:

```text
1,0,0,-1,0,-1,-1,0,0,1,0,-1,1,1,0,1,-1,1,-1,1,1,-1,0,1,1,0,1,0,0,-1
```

At $\gamma=\tau^5$ one has $R(\gamma)=2\gamma(1-\gamma^{27})$. Indeed the remainder of $R(X^5)-2X^5+2X^{140}$ on division by $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ is zero. The support of $R$ and every distinct translate by a multiple of 27 are disjoint: among sites $0,1,2$ only site zero is occupied, and among sites $27,28,29$ only site 29 is occupied. Consequently for every $y$ reducing $\tau$ and every signed polynomial $V$ of width $k$,
```math
       2y^5(1-y^{135})V(y^{135})
       = R(y^5)V(y^{135})\ \in\ S_{135k+11}(y)-S_{135k+11}(y).
```
Taking $V=1+T+\cdots+T^{k-1}$ gives an ordinary signed representation of $2y^5(1-y^{135k})$. Subtracting the two indicated boundary terms gives a return with exactly two magnitude-two digits at physical distance $135k$. Every digit of this representation uses the stride-five list, which is binary-independent natively since $\tau^5>2$ and on which a single isolated magnitude-two digit is impossible.

At $\gamma=\tau^7$ take the following polynomial $A$, again in ascending coefficient order:

```text
-1,3,1,-2,0,0,1,-2,-1,1,-1,-2,-1,1,-1,-2,1,0,0,-2,1,3,-1
```

The same Lehmer polynomial divides $A(X^7)$ exactly. For any $k\ge1$ multiply $A(T)$ by $\sum_{j<k}(-1)^j T^{20j}$. Adjacent copies overlap on three sites, where the resulting coefficients are $2,0,-2$ up to a common sign. The two surviving magnitude-three digits are at stride indices $1$ and $1+20k$, a physical distance of $140k$. All other digits have magnitude at most two, including on the joins. This gives the distance for every $k$ by multiplying one certified polynomial.
