# The critical moment of ratios of binary differences

At an odd $n$-bit prime $p$ and $x$ of order at least $n$, put

~~~math
 S=\left\{\sum_{i=0}^{n-1}b_i x^i:b_i\in\{0,1\}\right\},\qquad
 s=|S|,\qquad
 c_y=\frac1{s^3}\#\{(a,b,c,d)\in S^4:a-b=y(c-d)\ne0\}
 \quad(y\in\mathbb F_p^\times).
~~~

Each **value** in $S$ counts once. Then $0\le c_y\le1$. Write
$`N(L)=\#\{y:c_y\ge 1/L\}`$ and $Z(u)=\sum_y c_y^{2+u}$ for $u\ge0$.
The numbers $c_y$ are normalized off-diagonal additive energies of a set and its dilates. For the general finite-field setup see [Petridis, Section 2](https://arxiv.org/pdf/1602.02142#page=3).

## One equation in the prime field

Fix an integer $D\ge 100$ and consider inputs in the band

~~~math
               p^{1/(D+1)}\lt s\lt p^{1/D}.                            \tag{1}
~~~

Let $E$ count the solutions in $S^8$ of

~~~math
            (a-b)(g-h)=(c-d)(e-f)\ne0 .
~~~

Thus $E=s^6 Z(0)$. There is an absolute quantitative implication. Suppose that at an unbounded sequence of bit lengths, for all but a proportion tending to zero of the primes at each length, **every** input in (1) satisfies

~~~math
                          E=o(s^6\ln s)                               \tag{2}
~~~

uniformly along that sequence. Then the infimum $h$ of the positive log Mahler measures of algebraic units satisfies

~~~math
                   h\ge\frac{\ln2}{D(D+1)}.                            \tag{3}
~~~

In particular this gives $s>p^{1/(D(D+1))}$ at **every** eligible input by the [one in sixty-eight bound](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime). Conversely if $h>0$, (1) is empty at all sufficiently large fixed $D$ by the same bound. Proving (2) for any one $D$ remains open.

Two alternative tests give the same conclusion. In (2) one can replace the estimate on $E$ by either of the following.

* For each input there is **one** $L$ in $[g(n),s]$ with $N(L)=o(L^2)$, where $g(n)$ is any function tending to infinity.
* For each input there is **one** $u\in[0,1]$ with $(u+1/\ln s) Z(u)=o(1)$.

Here and below the little-oh bounds are uniform over the indicated inputs. The first test permits the scale to be selected separately at each multiplier. For instance it can be selected from the powers of two between $\ln n$ and $\sqrt{s}$.

## What a small unit forces

Fix a nontorsion algebraic unit $\beta$ with $H=\ln M(\beta)\le 1/100$. Write $K=\mathbb Q(\beta)$, $d=[K:\mathbb Q]$ and $b$ for the number of conjugates of modulus one. Consider all reductions of $\beta$ to $x$ at $n$-bit primes, with $n$ sufficiently large depending on $\beta$. Constants in the following estimates may depend on $\beta$. We prove

~~~math
 \boxed{\begin{aligned}
     s&\asymp n^b e^{nH},
     \\ N(L)&\asymp L^2 &&(C_\beta\le L\le s),
     \\ Z(u)&\asymp \frac{1}{u+1/\ln s} &&(0\le u\le1).
 \end{aligned}}                                                       \tag{4}
~~~

In particular the undamped moment is of order $\ln s$. The estimate for the damped moment is a two-sided order bound. It makes no assertion of a limiting residue.

If (3) fails, take a unit of log measure strictly between zero and $(\ln 2)/(D(D+1))$. By [removing torsion quotients and taking a power](the-last-independent-dilate-at-a-small-unit.md#choosing-a-power-in-a-narrow-interval), arrange

~~~math
                 \frac{\ln2}{D+1}\lt H<\frac{\ln2}D .
~~~

The interval has width greater than the initial log measure. This fixed unit admits reductions of order greater than $2n^2$ at a positive proportion of the primes at every sufficiently large bit length. Indeed one can take completely split primes in its fixed normal closure by Chebotarev. Only polynomially many primes in $n$ divide a norm of $\beta^j-1$ for $1\le j\le2n^2$, by summing the log norm bounds $d\ln 2+jH$. Now (4) gives (1) and contradicts each of the three tests. This proves the implications conditional only on (4).

## A projective count with constants

Use the ring of integers $O$ of $K$. For a nonzero vector $v\in K^m$ define its multiplicative height

~~~math
        B(v)=\frac{\prod_\sigma\max_i|\sigma v_i|}
                           {\mathrm N(\sum_i v_i O)} .
~~~

All embeddings occur, including both in each complex pair. The denominator uses the absolute ideal norm, extended to fractional ideals. This is invariant under common rescaling and at least one by considering a single nonzero entry. Write $B(z)=B(1,z)$ for scalars.

Here are the elementary estimates we need. In an embedding box with radii $R_\sigma$ equal on conjugate pairs and product $V$, a translate of a fractional ideal $I$ has

~~~math
                        O_K(1+V/\mathrm N I)                           \tag{5}
~~~

points. Divide by the radii in the real embedding space, using one complex coordinate per pair. Distinct points then have distance in the maximum norm at least $(\mathrm N I/V)^{1/d}$, by taking the norm of their difference. Packing gives (5).

For fixed $m\ge2$, the number of projective points in $K^m$ with $B(v)\le X$ is comparable to $X^m$ for $X\ge 2$. For the upper bound take $J=\sum_i v_i O$. By the convex body theorem the ideal $J^{-1}$ contains a nonzero $a$ with

~~~math
              |\sigma a|\le C_K X^{1/d}/\max_i|\sigma v_i| .
~~~

Indeed the product of these radii is at least $C_K^d/\mathrm N J$, a sufficiently large multiple of the covolume. Thus $av$ is integral in a box giving $O_{K,m}(X^m)$ choices by (5).

For the lower bound count all nonzero integral vectors with each embedding coordinate at most $X^{1/d}$ in modulus. There are $\gg_{K,m}X^m$ for large $X$ by a fixed fundamental domain. A given direction $v$ contributes $O_K(1+X/B(v))$ by applying (5) to the allowable scalars in $J^{-1}$. Summing this over $B(v)\le\delta X$ in dyadic ranges with the upper bound just proved gives $O_{K,m}(\delta^{m-1}X^m)$. Choose $\delta>0$ small. Each remaining direction accounts for a bounded number and has height at most $X$. This proves the lower bound, also for nonzero scalar slopes when $m=2$ after discarding zero and infinity and adjusting constants.

## One slope and all its collisions

Write $A$ for the same binary sums at $\beta$ in $K$. At each embedding set

~~~math
             R_\sigma=
             \begin{cases}
               |\sigma\beta|^n & |\sigma\beta|>1,
               \\ n & |\sigma\beta|=1,
               \\ 1 & |\sigma\beta|<1 .
             \end{cases}
~~~

Then $A-A$ lies in the box of radii $O_\beta(R_\sigma)$, with $\prod_\sigma R_\sigma=V=n^b e^{nH}$. By [the binary count in embedding boxes](the-first-covering-integer-at-a-prescribed-root.md#counting-in-the-embedding-boxes) we have $|A|\asymp V$. For all sufficiently large $n$ reduction is at a prime ideal $\mathfrak p$ of norm $p$ in $O$, since the primes dividing $[O:\mathbb Z[\beta]]$ are fixed. Reduction is injective on $A$ by $O_\beta(V)<p$ for the absolute norms of nonzero differences. Thus $s\asymp V$.

Every $y$ with $c_y>0$ is the reduction of a ratio $z$ of two nonzero differences in $A$. It has $B(z)\ll_\beta s$ by the box bound on its two coordinates. Distinct projective pairs of height at most $C s$ have distinct projective reductions for large $n$, for any fixed $C$. Indeed take the integral representatives of the preceding proof. Their nonzero determinant has absolute norm $O_{K,C}(s^2)<p$. The same bound on each nonzero coordinate ensures that it survives reduction. Thus **every** quadruple counted at that slope has the same lifted ratio.

Write $I=O\cap z^{-1}O$, so $B(z)=\mathrm N I\prod_\sigma\max(1,|\sigma z|)$ by the prime ideal valuations. A quadruple at $y$ has denominator difference $w$ in $I$, with

~~~math
           |\sigma w|\ll_\beta R_\sigma/\max(1,|\sigma z|).
~~~

There are $O_\beta(1+s/B(z))$ possibilities by (5). Each allows at most $s^2$ quadruples. Since $B(z)\ll_\beta s$, we obtain

~~~math
                  c_y\ll_\beta 1/B(z).                                \tag{6}
~~~

For the converse take any $z\in K^\times$ with $B(z)\le s$. The set $A+zA$ lies in $O+zO=I^{-1}$, with radii $O_\beta(R_\sigma\max(1,|\sigma z|))$. Therefore

~~~math
       |S+yS|\le |A+zA|\ll_\beta s B(z),\qquad
       c_y\ge\frac{s}{|S+yS|}-\frac1s
              \ge\frac{c_\beta}{B(z)}-\frac1s .                       \tag{7}
~~~

Here the first lower bound counts collisions by Cauchy–Schwarz and removes the $s^2$ diagonal pairs. For $L\le s$, every $B(z)\le c_\beta L/2$ therefore gives $c_y\ge1/L$. The projective count, distinct reductions and (6) give the two-sided bound on $N(L)$ in (4). They also give $N(L)\ll_\beta\min(L^2,s^2)$ for every $L\ge1$.

## Abelian averaging and recovery on one scale

For any finite input, integration of each term from $1/c_y$ to infinity gives the exact identity

~~~math
     Z(u)=(2+u)\int_1^\infty \frac{N(L)}{L^2} L^{-u}\,\frac{dL}L .
                                                                         \tag{8}
~~~

Zero terms contribute nothing. With $L=e^v$ this is a Laplace transform. For the fixed unit, the interval $[C_\beta,s]$ contributes an amount comparable to $\min(\ln s,1/u)$ for $0\le u\le1$, with $1/0=\infty$. The two discarded tails are bounded using the upper bound on $N$. This proves the last line of (4).

In the other direction, for every input and $1\le A<B$ there is an $L\in[A,B]$ with

~~~math
               \frac{N(L)}{L^2}\le\frac{Z(0)}{2\ln(B/A)} .
~~~

For example (2) gives the single-scale test on $[s^{1/4},s^{1/2}]$. On the fixed-unit examples the uniform lower bound survives **every** such choice. A lower bound on an integral by itself would give no such conclusion.

## Cancelling the unknown constants

For $j\ge2$ let $F_j$ be the number of ordered lists of $j$ quadruples in $S^4$ giving the same nonzero ratio of differences, with both differences nonzero in each quadruple. Thus $F_2=E$ and $F_j=s^{3j}Z(j-2)$. For the fixed-unit examples,

~~~math
        \ln\frac{s^3 F_2}{F_3}=\ln\ln s+O_\beta(1),
        \qquad
        \lim_{n\to\infty}\frac{\ln(s^3 F_2/F_3)}{\ln\ln s}=1 .         \tag{9}
~~~

Hence an alternative sufficient bound in the same band and with the prime quantifiers of (2) is

~~~math
                   s^3 F_2\le (\ln s)^{1-\epsilon} F_3                \tag{10}
~~~

for any fixed $\epsilon>0$. No estimate on $F_3$ is needed to use this test. The ratio $s^3F_2/F_3$ is the reciprocal of the mean of $c_y$ when one samples a uniform solution counted by $E$ and reads its common slope. It is always at least one.

There is also a test with arbitrarily weak damping. For any $m=m(n)\to\infty$ with $m\le\ln s$, the fixed-unit examples satisfy

~~~math
      \ln Z(1/m)-\ln Z(1)=\ln m+O_\beta(1).
~~~

This follows uniformly from (4). One can even use the particular choice $m=\ln\ln n$ for large $n$. Either an upper or a lower estimate separating the ratio of the last display's left side to $\ln m$ from one by a fixed amount throughout (1), under the same prime quantifiers, gives (3). The arithmetic input still needed is a reason why this growth of the moments cannot persist for the specified binary powers.
