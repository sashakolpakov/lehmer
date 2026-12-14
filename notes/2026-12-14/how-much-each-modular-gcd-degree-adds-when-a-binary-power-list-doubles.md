# How much each modular gcd degree adds when a binary power list doubles

Fix a prime $p$ and $x\in\mathbb F_p^\times$. Write $Y_t$ for the number of distinct subset sums of $1,x,\ldots,x^{t-1}$, and $s_t=\ln Y_t$. If a nonzero signed polynomial of degree below $t$ vanishes at $x$, let $d_t$ be the degree of the monic gcd over $\mathbb F_p$ of **all** such polynomials. Signed means that the integer coefficients belong to $`\{-1,0,1\}`$. If there is no return, set $d_t=t$.

For $m\ge1$ set $d=\min(m,d_{2m})$ and $q=\lfloor m/d\rfloor$. Then

```math
 Y_{2m}\ \ge\ \min\!\left(p,\;
 Y_m\left[1+\max\left(\frac12,Y_m^{-1/(qd)}\right)\right]^d\right).
 \tag{1}
```

This is a bound at the specified prime and multiplier. It measures the gcd in the same characteristic as the subset sums, including its multiplicities. On every sequence with $Y_{2m}<p$ and $s_m/m\to0$, it gives

```math
                  s_{2m}-s_m\ \ge\ (\ln 2-o(1))d_{2m}.
                  \tag{2}
```

For a sequence of doublings $m_j=2^jb$ ending at $n=m_k$, even the unconditional estimate

```math
       Y_n\ \ge\ \min\!\left(p,\,2^{\,d_b+\frac12\sum_{j\lt k}d_{2m_j}}\right)
       \tag{3}
```

keeps a contribution from **every** modular gcd degree, including free widths under the stated convention. Thus a sum of degrees at least $\delta n$ gives at least $2^{\delta n/2}$ original endpoints when $p\ge2^n$. The factor $1/2$ is sharp on free words. Before saturation on a chain with $s_n=o(b)$, (2) improves the factor to $1-o(1)$.

The coefficient $\ln 2$ is sharp for this general finite-group statement. Earlier results bound rank from the terminal cardinality and extract $\ln(3/2)$ times the rational rank from a single doubling. Here (1) charges the modular gcd at each doubling and improves the factor per degree towards two at small growth. [Earlier modular rank bounds](../../research/lehmer-mahler-measure/the-rank-of-binary-relations-for-consecutive-powers-in-a-prime-field.md) · [Earlier doubling bound](../2026-12-12/how-much-ordinary-growth-the-ranks-at-all-dyadic-widths-can-explain.md)

## A binary cube in characteristic $p$

Let $`C=\{0,1\}v_1+\cdots+\{0,1\}v_d`$, where $v_1,\ldots,v_d$ are linearly independent over $\mathbb F_p$. For any finite nonempty sets $U,V$ in the same vector space,

```math
             |U+V+C|\ \ge\ \min\!\left(p,(|U|^{1/d}+|V|^{1/d})^d\right).
             \tag{4}
```

First work in the span of the cube, in its given basis. Compress a set in coordinate $i$ by replacing every nonempty fiber by the interval starting at zero of the same size, using representatives $0,\ldots,p-1$. Compressing $U,V,C$ together cannot increase the cardinality of their sum. In each fiber of the original sum, any three nonempty input fibers of sizes $u,v,c$ whose base coordinates add correctly give at least $\min(p,u+v+c-2)$ points by two applications of Cauchy–Davenport. The corresponding compressed sum fibers are all initial intervals, so their union has the size of the largest. The cube itself stays fixed. Successive coordinate compressions preserve downward closure in each previously compressed coordinate, since it amounts to inclusions of fibers and compression preserves inclusions. [Cauchy–Davenport theorem](https://arxiv.org/abs/1202.1816)

After all compressions, if some ordinary coordinate of a sum reaches $p-1$ or higher, varying only that coordinate downwards gives a complete fiber of length $p$. Otherwise the compressed sum is the image of an ordinary lattice sum with no wrap, and reduction is injective there. Thicken $U,V\subset\mathbb Z^d$ by $[0,1)^d$. The Minkowski sum of the two thickenings is exactly the disjoint unit-box thickening of $`U+V+\{0,1\}^d`$. Its volume is that cardinality, and Brunn–Minkowski proves (4). [Brunn–Minkowski inequality](https://sites.stat.washington.edu/jaw/COURSES/520s/523/HO.523.20/Gardner.BullAMS.02.pdf#page=8)

In a larger space, assume the final sum has fewer than $p$ points. Write $`u_*,v_*`$ for the largest sizes of individual cosets of the cube span in $U,V$. Add one largest $V$-coset to every $U$-coset and the cube. Their output cosets are distinct. The result in the span gives at least $`|U|(1+(v_*/u_*)^{1/d})^d`$ points. Exchanging $U,V$ gives $`|V|(1+(u_*/v_*)^{1/d})^d`$. The first proves (4) when $`v_*/u_*\ge |V|/|U|`$, and the second proves it in the other case.

## Choosing which basis to reserve

Consider a finite list of vectors with endpoint set $A$ of size $a$. Suppose $q$ pairwise disjoint sets of sites each carry an independent binary cube of rank $d$. At least one of these cubes has complementary endpoint set $A'$ satisfying

```math
                       |A'|\ge\max(a/2^d,a^{1-1/q}).
                       \tag{5}
```

The first bound holds for every cube. For the second, partition the sites into $q$ groups by placing any extra sites in one of the groups. Order each group's distinct endpoints. For every full endpoint keep its lexicographically first tuple of group endpoints, giving $a$ tuples. In the projection which omits group $i$, distinct retained tuples of the remaining coordinates have distinct sums. Indeed, if two such partial tuples had the same sum, then replacing the larger by the smaller in its original full tuple while keeping coordinate $i$ would improve the representative. The discrete Loomis–Whitney inequality gives $a^{q-1}\le\prod_i |A_{-i}|$, where $A_{-i}$ is the sumset after deleting group $i$. For $q=1$ the same assertion reads $1\le1$. Deleting only the cube in the selected group retains at least as many endpoints. This is the sumset projection argument of Gyarmati, Matolcsi and Ruzsa. [Sumset submultiplicativity, Theorem 1.2](https://arxiv.org/abs/0707.2707)

When there is a return, take the gcd $D$ at width $2m$ in $\mathbb F_p[T]$. It has nonzero constant term because a nonzero return can be divided by its initial power of $T$. It is divisible by $T-x$. Two binary words of length $2m$ agree in $B=\mathbb F_p[T]/(D)$ exactly when they agree at $x$. One direction uses the definition of $D$ and the other uses $D(x)=0$. Multiplication by $T$ in $B$ is invertible, and every $d$ consecutive powers are independent. The second $m$-site block thus contains $q$ candidate cubes. Its total endpoint count is $Y_m$. Apply (5) to it and (4) to the full first block, the second block with the selected cube removed, and that cube. This gives (1). In the absence of any return $Y_{2m}=2^{2m}$, which implies (1) directly.

Independence gives $d\le s_m/\ln 2$. Hence $s_m/m\to0$ forces $d=d_{2m}=o(m)$, and $qd>m-d$ gives $s_m/(qd)=o(1)$. This proves (2). More precisely, when $s_m/m\le\eta<\ln 2$ and $Y_{2m}<p$, the log gain per degree is at least

```math
 c(\eta)=\ln\!\left(1+\max\left(\frac12,
             \exp\!\left[-\frac{\eta}{1-\eta/\ln 2}\right]\right)\right)
         =\ln 2-\frac{\eta}{2}+O(\eta^2)\quad(\eta\to0).
 \tag{6}
```

## Keeping the gains across scales

Fix $m_j=2^jb$, $0\le j\le k$, and $n=m_k$. Set $t_j=\min(m_j,d_{2m_j})$ and $q_j=\lfloor m_j/t_j\rfloor$. The gcd degrees alone give a lower bound on the number of distinct endpoints at the single terminal width. Start at $L_0=d_b\ln 2$, and iterate

```math
 L_{j+1}=\min\!\left(\ln p,
 \ L_j+t_j\ln\left[1+\max\left(\tfrac12,
            \exp(-L_j/(q_jt_j))\right)\right]\right).
 \tag{7}
```

Then $s_n\ge L_k$. The initial bound follows from independence through $d_b$ in the width-$`b`$ quotient, including the no-return convention. The update is increasing in $L_j$. On the exponential branch the derivative is $1-1/[q_j(1+\exp(L_j/(q_jt_j)))]>0$. Iteration of (1) therefore proves (7), also when an iterate reaches $\ln p$.

For the raw degree sum (3), assume $Y_n<p$. At any step with $d_{2m}\le m$, (1) yields $s_{2m}-s_m\ge d_{2m}\ln(3/2)$. If there is no return, $d_{2m}=2m$ and $s_{2m}-s_m=m\ln 2$. For the remaining case $m<d_{2m}<2m$, let $U,V$ now denote the *linear spans* of the two blocks in the modular quotient. Both have dimension $m$, their sum has dimension $d_{2m}$, and $J=U\cap V$ has dimension $r=2m-d_{2m}$. From each block select $m-r$ columns projecting to a basis of its span modulo $J$. Their combined set $E$ is independent, its two spans are complementary modulo $J$, and $\mathrm{span}(E)\cap J=0$. Modulo $\mathrm{span}(E)$ the remaining $r$ columns from each block form a basis. For example a relation in the first projected block would lie in the span of its own chosen columns, since the chosen columns from the second block are independent modulo $U$.

The two remaining cubes in this quotient have together at least $\min(p,3^r)$ endpoints by (4), using the first cube as the full set of size $2^r$, the singleton for the second set, and the other cube as the reserved cube. Choose one representative per projected endpoint and adjoin the $2^{2(m-r)}$ distinct sums from $E$. All of these are distinct in the full quotient. Since $Y_m=2^m$ and $Y_{2m}<p$, we obtain

```math
 s_{2m}-s_m\ \ge\ (2m-d_{2m})\ln(3/2)+(d_{2m}-m)\ln 2
          \ \ge\ \tfrac12 d_{2m}\ln 2.
```

The last inequality uses $3/2>\sqrt2$. The same lower bound holds in all three cases. Telescoping proves (3). An interval of free widths saturates the coefficient $1/2$ exactly.

If $s_n/b\le\eta<\ln 2$, then $s_{m_j}/m_j\le\eta$ on the entire chain. With $Y_n<p$, summing (6) gives

```math
             s_n\ \ge\ s_b+c(\eta)\sum_{j=0}^{k-1}d_{2m_j}.
             \tag{8}
```

The coefficient tends uniformly to $\ln 2$ whenever $s_n=o(b)$, allowing the number of doublings to grow. The terminal count can still have small exponential rate if the gcd degrees on these scales are small.

## Unequal ratios between successive widths

For an integer $h\ge2$ write $t=\min(m,d_{hm})$, $q=\lfloor m/t\rfloor$, and $u=\min(\ln 2,s_m/(qt))$. Then

```math
          Y_{hm}\ \ge\ \min\!\left(p,\,
                    Y_m[1+(h-1)e^{-u}]^t\right).
          \tag{9}
```

Use the modular gcd at $hm$. In every block after the first, (5) supplies a reserved cube with complementary size at least $Y_m e^{-tu}$. Each application of (4) adds at least $Y_m^{1/t}e^{-u}$ to the $t$-th root of the accumulated count, unless saturation already occurred. With no return, the free count implies (9) since $2^{h-1}\ge h$. In particular, at *arbitrary growing ratios* the logarithmic gain per retained degree is at least $\ln h-u$ before saturation, since $1+(h-1)e^{-u}\ge he^{-u}$. Each step loses at most $\ln 2$ per retained degree, and at most $\eta/(1-\eta/\ln 2)$ when $s_m/m\le\eta<\ln 2$. These estimates sum along any chain of integer width ratios.

## An example at a primitive multiplier

At $p=257$, the residue $x=3$ has order $256$. At widths four, six and eight, the actual support sizes are $16,62,185$. At width six the modular gcd has degree five and the rational gcd is $T^5+T^3-T^2-T-1$. At width eight the rational gcd is one and the modular gcd is exactly $T-3$. The following PARI/GP check enumerates the binary endpoints and every signed return.

```gp
endpoint_count(p,w,n)=#Set(vector(2^n,k,sum(i=0,n-1,bittest(k-1,i)*Mod(w,p)^i)));
gcd_pair(p,w,n)={
  my(D=0,Q=0);
  for(k=0,3^n-1,
    my(F=Polrev(vector(n,i,(k\3^(i-1))%3-1)));
    if(F!=0 && subst(F,x,Mod(w,p))==0,
      D=gcd(D,Mod(1,p)*F); Q=gcd(Q,F)));
  [D/pollead(D),Q/pollead(Q)]
};
if(znorder(Mod(3,257))!=256,error("order"));
if(vector(3,i,endpoint_count(257,3,2*i+2))!=[16,62,185],error("supports"));
F=x^5+x^3-x^2-x-1;
if(gcd_pair(257,3,6)!=[Mod(1,257)*F,F],error("first gcd"));
if(gcd_pair(257,3,8)!=[Mod(1,257)*(x-3),1],error("second gcd"));
```

## Sharpness for the degree contribution

Choose a power of two $d\ge1$, an integer $q\ge1$, and a prime $p\equiv1\pmod {2d}$ with $p>(2qd)^d$. Take $x$ of exact order $2d$. In characteristic zero a primitive $2d$-th root $z$ has minimal polynomial $T^d+1$. The $d$ rows of exponents modulo $d$ alternate signs in separate basis directions, so $Y_{qd}(z)=(q+1)^d$ and $Y_{2qd}(z)=(2q+1)^d$.

Two distinct endpoints at width $2qd$ differ by $F(z)=\sum_{j<d}a_j z^j$ with $|a_j|\le2q$. Every conjugate has absolute value at most $2qd$, so the nonzero norm of $F(z)$ has absolute value less than $p$. Reduction gives exactly the same counts. All signed returns through width $2qd$ are multiples of $T^d+1$ in characteristic zero, and $1+T^d$ itself is such a return. The degree of the modular gcd is exactly $d$. Consequently

```math
           \frac{s_{2qd}-s_{qd}}{d}
             =\ln\frac{2q+1}{q+1}\longrightarrow\ln 2 .
```

Primes $1\bmod 2d$ can be chosen arbitrarily large for each $q,d$, also with $p>2^{2qd}$. The example allows growing order $2d$. It gives sharpness in the unrestricted order range of (1).
