# Three simultaneous energies after the same shift

At an odd $n$-bit prime $p$ let $x$ have order at least $n$. Count each binary sum once and put

~~~math
 S=\left\{\sum_{j=0}^{n-1} b_j x^j:b_j\in\{0,1\}\right\},\qquad
 s=|S|,\qquad
 c_y=s^{-3}\#\{(a,b,c,d)\in S^4:a-b=y(c-d)\ne0\}.
~~~

For $`z\in\mathbb F_p\setminus\{0,-1\}`$ use the three slopes

~~~math
 (g_1,g_2,g_3)(z)=\left(z,\frac1{1+z},\frac{1+z}{z}\right),\qquad
 T_m(z)=\left(\prod_{i=1}^3 c_{x^m g_i(z)}\right)^{1/3}.
~~~

Their product before shifting is one. For an integer $0\le m\le n$ and $X\ge1$ define

~~~math
 N_m(X)=\#\{z:\min_i c_{x^m g_i(z)}\ge1/X\},\qquad
 G_m(X)=\#\{z:T_m(z)\ge1/X\}.
~~~

## Decay at a fixed unit

Fix a nontorsion algebraic unit $\beta$ with $H=\ln M(\beta)\le1/100$. For all sufficiently large $n$ and every reduction $x$ of $\beta$, uniformly in $m,X$, we have

~~~math
 \boxed{\begin{aligned}
 N_m(X)&\le G_m(X)\ll_\beta e^{-2mH}\min(X,s)^2,
 \\ N_m(X)&\asymp_\beta G_m(X)\asymp_\beta e^{-2mH} X^2
                  &&(C_\beta e^{mH}\le X\le s).
 \end{aligned}}                                                       \tag{1}
~~~

In particular $\max_z T_m(z)\ll_\beta e^{-mH}$. When $s e^{-mH}\ge C_\beta$ this order is attained already at $z=1$. For a single energy, multiplying every slope by $x^m$ simply permutes the slopes. Requiring three related slopes makes the shift visible.

Taking $X=s$ in the lower bound and letting $X$ tend to infinity in the upper bound also gives

~~~math
      \#\{z:T_m(z)>0\}\asymp_\beta s^2 e^{-2mH}
                          \qquad(s e^{-mH}\ge C_\beta).
~~~

In particular, if $b>0$ conjugates have modulus one, at the full shift $m=n$ the number of surviving triples is of order $n^{2b}$.

Whenever $s e^{-mH}\ge C_\beta$ with $C_\beta$ large enough, the critical moment satisfies

~~~math
 \sum_z \left(\prod_{i=1}^3 c_{x^m g_i(z)}\right)^{2/3}
    \asymp_\beta e^{-2mH}\big(1+\ln(s e^{-mH})\big).                   \tag{2}
~~~

Indeed the sum equals $`2\int_1^\infty G_m(X)X^{-3}\,dX`$. The integer count vanishes for $X<c_\beta e^{mH}$ by (1), and the tail past $s$ costs $O_\beta(e^{-2mH})$. Use the second line of (1) for the lower bound, increasing the threshold in (2) by a factor of two.

## Counting three norms

Let $K$ be any number field of degree $d$ with ring of integers $O$. For $`z=u/w\in K\setminus\{0,-1\}`$ write $J=uO+wO$ and put

~~~math
 B(z)=\frac{\prod_\sigma\max(|\sigma u|,|\sigma w|)}{\mathrm N J},
 \qquad D(z)=\frac{|\mathrm N_{K/\mathbb Q}(uw(u+w))|}{(\mathrm N J)^3}.
~~~

Both are invariant under common scaling. The product runs over all embeddings. Each of the three principal ideals lies in $J$, so $D(z)$ is a positive integer. We claim, with an absolute constant $C$, that

~~~math
                 \#\{z:D(z)\le Y^3\}\le C^d Y^2
                       \qquad(Y\ge1).                                \tag{3}
~~~

At each infinite place $v$ use the ordinary modulus, with multiplicity $d_v=1$ or $2$. Write

~~~math
 M_v=\max(|u|_v,|w|_v),\qquad
 \rho_v=\min(|u|_v,|w|_v,|u+w|_v)/M_v,\qquad
 A=\prod_{v\mid\infty}\rho_v^{d_v}.
~~~

Besides the smallest entry, one entry is at least $M_v$ and the other at least $M_v/2$. Hence $B^3 A\le 2^d D$. Distinct points satisfy

~~~math
 \prod_{v\mid\infty}
 \left(\frac{|uw'-wu'|_v}{M_v M'_v}\right)^{d_v}\ge\frac1{B B'}        \tag{4}
~~~

since the nonzero determinant belongs to $JJ'$.

First suppose $A>B^{-5/2}$. Then $B\le2^{2d}Y^6$. At each place fix a minimizing entry and choose $r_v=2^{-k_v}$, $k_v\ge0$, with $r_v/2<\rho_v\le r_v$. Write $R=\prod_v r_v^{d_v}$. Thus

~~~math
                 R\ge2^{-5d}Y^{-15},\qquad B\le 2^{2d/3}Y R^{-1/3}.
~~~

For a minimum at $u$ or $w$, respectively use the coordinate $u/w$ or $w/u$, of modulus at most $r_v$. For a minimum at $u+w$, use $u/w$ within $2r_v$ of $-1$, since $|w|_v\ge M_v/2$. In either chart coordinate distance dominates the local fraction in (4). Divide each enclosing interval or square into $L$ equal parts per real coordinate. Inside one product cell the left side of (4) is at most $(6/L)^d R$. Taking

~~~math
                 L=\left\lceil 20(Y^2 R^{1/3})^{1/d}\right\rceil
~~~

leaves at most one point per cell. Thus each choice costs at most $C^d(1+Y^2 R^{1/3})$ points, allowing $C$ to increase. The sum of $R^\theta$ over all choices is at most $(3/(1-2^{-\theta}))^d$ for $\theta>0$. Use $1\le(2^{5d}Y^{15}R)^{1/10}$ to sum the constant term. This proves (3) in this range.

For $A\le B^{-5/2}$ we show that only $C^d$ points occur even without the norm cutoff. The points with $B\le2^{8d}$ satisfy this bound by (4), choosing a chart of modulus at most one at each place and subdividing with $L=20\cdot2^{16}$. Otherwise put $F=B^{1/d}>2^8$ and

~~~math
 t_v=-\frac{\ln(\rho_v^{d_v/d})}{\ln F},\qquad \sum_v t_v\ge5/2 .
~~~

Choose integers $0\le n_v\le 8d t_v$ summing to $18d$. Rounding the upper bounds down loses at most $d$ in total. Set $a_v=n_v/(8d)$. For $\xi=(u,w)$ choose independent forms $L_{1v},L_{2v}$ among $X_1,X_2,X_1+X_2$ giving the minimum and a coordinate of modulus $M_v$ respectively, resolving ties to keep the forms distinct.

Apply [Evertse and Ferretti, Theorem 1.1](https://math.leidenuniv.nl/reports/files/2010-17.pdf#page=4) in two variables at the infinite places, with $\delta=1/9$, $Q=F^{9/8}>2^9$ and $c_{1v}=-4a_v/9$, $c_{2v}=4a_v/9$. These weights sum to zero locally and $\sum_v\max_i c_{iv}=1$. With $`\|b\|_v=|b|_v^{d_v/d}`$ at infinity, each local maximum is at most $M_v^{d_v/d}F^{-a_v/2}$ since $a_v\le t_v$. Thus the twisted height of their equation (1.3) satisfies

~~~math
  (\mathrm N J)^{-1/d}
    \prod_{v\mid\infty}\max_i\left(\|L_{iv}(\xi)\|_v Q^{-c_{iv}}\right)
       \le F^{1-\sum_v a_v/2}=F^{-1/8}=Q^{-1/9}.
~~~

For each fixed choice the theorem covers all such vectors, over all these $Q$, by an absolutely bounded number of proper subspaces, each giving at most one projective point. There are at most $6^d\binom{19d}{d}$ choices of forms and weights. This completes (3).

## From lifts to actual energies

Now let $K=\mathbb Q(\beta)$. By [the one-slope bounds (6) and (7)](the-critical-moment-of-ratios-of-binary-differences.md#one-slope-and-all-its-collisions), $s\asymp_\beta n^b e^{nH}$ where $b$ counts conjugates of modulus one. Each $c_y>0$ lifts to $a\in K^\times$ reducing to $y$ with $B(a)\ll_\beta s$ and $c_y\ll_\beta 1/B(a)$. Conversely every $a\in K^\times$ of height at most $s$ reduces to a nonzero slope with $c_{\bar a}\ge c_\beta/B(a)-1/s$.

Suppose $T_m(z)>0$ and lift the three shifted slopes to $a_i$. Put $z_0=\beta^{-m}a_1$, reducing to $z$. Since $B(\beta^{\pm m})=e^{mH}\ll_\beta s$ and $B(g_i(z_0))\le2^d B(z_0)$, we get $B(z_0)\ll_\beta s^2$ and $B(\beta^m g_i(z_0))\ll_\beta s^3$. Distinct points with equal projective reduction satisfy $p\le2^d B B'$ by (4) with an extra factor $p$ on the right. Indeed the determinant then belongs to $\mathfrak p JJ'$ at the reducing prime ideal of norm $p$, by local normalization. Since $s^4=o(p)$, necessarily $a_i=\beta^m g_i(z_0)$.

Writing $z_0=u/w$, the three representing pairs are $(\beta^m u,w)$, $(\beta^m w,u+w)$ and $(\beta^m(u+w),u)$. All generate $J$. At expanding embeddings keep the three numerators in the height product, and elsewhere keep the denominators. This gives

~~~math
               e^{3mH}D(z_0)\le \prod_i B(a_i)
                     \ll_\beta\min(X,s)^3
                      \qquad(T_m(z)\ge1/X).
~~~

Distinct $z$ give distinct lifts. Apply (3), using $D\ge1$ if the resulting cutoff is below one. This proves the upper bound.

Conversely take every $z_0\ne0,-1$ with $B(z_0)\le c X e^{-mH}$ for sufficiently small $c>0$ depending on $\beta$. For $X\le s$ all three shifted heights are at most $\min(1,c_\beta/2)X$, so their energies are at least $2/X-1/s\ge1/X$. Reductions are distinct and avoid $0,-1$ by the determinant bound. The [projective count](the-critical-moment-of-ratios-of-binary-differences.md#a-projective-count-with-constants) gives $\gg_\beta X^2 e^{-2mH}$ such points when $X e^{-mH}$ is sufficiently large. These points include $1$, proving the assertions.

## A finite-field test

Take $m=\lfloor\sqrt n\rfloor$ and $X=\sqrt s$. At every fixed unit above,

~~~math
                  \lim_{n\to\infty}\left(\frac{N_m(\sqrt s)}s\right)^{1/m}
                      = e^{-2H}.
~~~

Fix an integer $D\ge100$. Suppose along an unbounded sequence of bit lengths, for all but a proportion tending to zero of primes at each length, every eligible $x$ with $p^{1/(D+1)}\lt s\lt p^{1/D}$ satisfies

~~~math
                        N_m(\sqrt s)\le s\,2^{-2m/D}.
~~~

Then the infimum of positive log Mahler measures of algebraic units is at least $(\ln 2)/(D(D+1))$. Otherwise [the fixed-unit selection argument](the-critical-moment-of-ratios-of-binary-differences.md#what-a-small-unit-forces) gives $(\ln 2)/(D+1)\lt H\lt (\ln 2)/D$ with eligible reductions in this band at a positive proportion of primes at every sufficiently large bit length. Their limit exceeds $2^{-2/D}$. The stated finite-field estimate remains open.

## A bound uniform in the prime and degree

There is an all-prime version for the large energies, using the loss on doubling the word. Put

~~~math
 S_0=\ln s,\quad Q=2 S_0-\ln|S+x^n S|,\quad
 t=\ln(n/S_0),\quad E=\frac{\ln(2+t)}{1+t}.
~~~

When $S_0/n$ is sufficiently small, the [single-intersection theorem](../2026-12-19/the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#the-height-bound) gives **one** nontorsion unit $\beta$ reducing to $x$, of degree $d\ll Q/t$ and log measure $H\le S_0/n$. With this unit there is an absolute $C$ such that

~~~math
    \boxed{\displaystyle
      N_m(X)\le X^2\exp(-2mH+CEQ)
      \quad\left(1\le X\le s e^{-CQ/t},\quad 0\le mH\le(\ln p)/8\right).}   \tag{5}
~~~

Here the definition of $N_m$ by the same slopes extends to all integer $m\ge0$. The estimate for $G_m(X)$ also holds if $X^3\le s e^{-CQ/t}$.

Indeed let $U(y)$ be the maximum multiplicity in $S+yS$. The full additive energy of $S,yS$ is at most $s^2 U(y)$, so $U(y)\ge s c_y$. Every slope entering the stated counts has $\ln U(y)$ above the threshold of the single-intersection theorem, increasing $C$ if necessary. For $G_m$ use $c_y\le1$ to get $c_y\ge X^{-3}$ for each of its three slopes. It follows that each slope has a lift $a_i\in K=\mathbb Q(\beta)$ at the same reduction prime with

~~~math
                      B(a_i)\le c_{x^m g_i(z)}^{-1}\exp(O(EQ)).
~~~

The lifts satisfy $a_i=\beta^m g_i(\beta^{-m}a_1)$. Indeed the height of the proposed right side is at most $2^d e^{2mH}B(a_1)$ by the three explicit maps. Its projective reduction agrees with that of $a_i$. The determinant test used above applies also if the residue field at the marked prime is larger than the prime field, since its norm is at least $p$. A discrepancy would force

~~~math
              \ln p\le 2mH+2S_0+O(EQ+d)<\ln p ,
~~~

as $Q\le S_0$ and $S_0/n$ is sufficiently small. Thus $D(\beta^{-m}a_1)\le X^3 e^{-3mH+O(EQ)}$. Distinct $z$ give distinct points, so (3) proves (5) after absorbing $O(d)$ in $O(EQ)$. If the norm cutoff is below one there are no points at all.

This gives a uniform upper estimate in terms of the marked measure. The finite-field test needs decay from the observed size band alone, which (5) does not provide.
