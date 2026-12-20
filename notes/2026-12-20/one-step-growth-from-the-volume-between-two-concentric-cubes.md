# One step of growth from the volume between two concentric cubes

Let $p$ be an $n$-bit prime. Take the subset sums $A$ of $1,x,\ldots,x^{n-1}$ modulo $p$, with $x$ of order at least $n$. Put

~~~math
       g_m=\ln\frac{|(m+1)A|}{|mA|},\qquad
       H_P=\ln M(P),\qquad h=\inf_P H_P ,
~~~

where $P$ ranges over minimal polynomials of nontorsion algebraic units and $M(P)$ is Mahler measure. All logarithms are natural.

## A sharp limit at a specified integer

For any sequence of positive integers $m=m(n)$ with $L=\ln m=o(n)$ and $\ln n=o(L)$,

~~~math
      \boxed{\displaystyle
          \lim_{n\to\infty}\max_{p,x}\frac{mL}n g_m=\ln2-h .}          \tag{1}
~~~

The maximum uses all eligible inputs. The index $m$ is specified before the input is chosen. No averaging over neighboring indices or minimization over subsets is needed. For instance one can take $m=n^{\lceil\ln n\rceil}$. A fixed saving from $\ln2$ along even a subsequence for this one adjacent ratio would suffice for uniform exponential growth.

We obtain a quantitative pointwise bound. There is an absolute $C$ such that whenever $L$ is sufficiently large, $L=o(n)$ and $L\ge2\ln n$,

~~~math
    \boxed{\displaystyle
       \frac{\ln|A|}{n}+\frac{mL}{n}g_m
                              \le\ln2+C\frac{\ln n}{L}.}               \tag{2}
~~~

Moreover for some absolute $c,C_0>0$ one has the unconditional strict saving

~~~math
        \frac{mL}{n}g_m\le\ln2-c\left(\frac{\ln L}{L}\right)^{3/4}
             \qquad\text{if } L(\ln L)^3\ge C_0(\ln n)^4.              \tag{3}
~~~

Here (3) continues to assume $L=o(n)$. The saving still goes to zero. At smaller caps the [deletion estimate](an-individual-upper-bound-by-deleting-one-bit-vector.md#a-bound-from-any-earlier-count) always gives the leading upper constant $\ln2$.

## A comparison at a single step

Use any generating list of $n$ elements of the prime group and let $\Lambda$ be the integer kernel of the list. Let $M\subseteq\Lambda$ be a sublattice of codimension $r$ and span $E$ with $\Lambda\cap E=M$. Suppose every point of $E$ is within sup distance $R/2$ of $M$. We may enlarge $R$ so $R\ge1$. When $m/(nR)$ is sufficiently large,

~~~math
       \boxed{\displaystyle
              m g_m\le r\left(1+O(\sqrt{nR/m})\right).}                \tag{4}
~~~

For $w>0$ let $V(w)$ be the volume of the image of $[-w/2,w/2]^n$ in $\mathbb R^n/\Lambda$, with Lebesgue volume on a fundamental domain. Write $\pi$ for projection onto $E^\perp$ and $U(w)$ for the volume of the projected cube modulo $\pi\Lambda$ in this subspace. The [cube and fiber comparisons](the-largest-doubling-of-repeated-ordinary-subset-sums.md#one-lattice-for-the-full-doubling) give

~~~math
       V(j+1)=|jA|,\qquad
       (\det M)U(w-R)\le V(w)\le(\det M)U(w)
                         \quad(w>R).                                 \tag{5}
~~~

Indeed the integer unit cells of distinct residue classes have disjoint interiors modulo $\Lambda$. The fibers over the smaller projected cube are filled by the larger cube by the covering assumption. Also $U(v)/U(u)\le(v/u)^r$ for $v\ge u>0$ by contracting a star-shaped domain of closest representatives in the norm of the projected cube.

The needed estimate for an individual layer is

~~~math
        \frac{V(w+1)-V(w)}{(w+1)^n-w^n}
                   \le\frac{V(w)-V(w-k)}{w^n-(w-k)^n}
                                    \qquad (0\lt k\lt w).                   \tag{6}
~~~

To see this, take the domain of closest representatives for $\Lambda$ in the sup norm, choosing the lexicographically first representative in a tie. This domain is star-shaped about zero. If $z$ is chosen and $0<a<1$, an improvement of $az$ by a lattice translation, including an earlier tie, would improve $z$ by the same translation by the triangle inequality. Intersect this domain with each cube to measure $V$. In polar coordinates the proportion of each concentric surface retained in the domain, using the radial measure from the cube, is nonincreasing with radius. More explicitly along each ray the fraction of the outer radial interval retained, weighted by the radius to power $n-1$, is at most the corresponding fraction of the inner radial interval. Averaging with the same angular measure gives (6).

Put $w=m+1$ and $k=\sqrt{mR/n}$. Then $nk/w=O(\sqrt{nR/m})$ and $R/k=\sqrt{nR/m}$. The ratio of the two denominators in (6), outer over inner, is at most

~~~math
          \frac1k\left(\frac{w+1}{w-k}\right)^{n-1}
                       =\frac{1+O(\sqrt{nR/m})}k .
~~~

Using (5),

~~~math
  1-\frac{V(w-k)}{V(w)}
       \le 1-\left(1-\frac{k+R}w\right)^r
       \le \frac{r(k+R)}w .
~~~

Combine these bounds with $g_m\le V(w+1)/V(w)-1$ to prove (4). The cost $R$ of passing to filled fibers is divided by $k$, while the change in the radial weight costs order $nk/m$.

## Choosing the lattice

Set $t=L-\ln n-4\ln L$. Take $M$ to be a greatest-rank minimizer of

~~~math
       B_t=\min_{M\subseteq\Lambda}
                      (\ln\det M+t(n-\mathop{\mathrm{rank}}M)),
                     \qquad\det0=1 .
~~~

This gives $\Lambda\cap E=M$ by minimality, $B_t\le\ln p$ and $r\le(\ln p)/t$. By the [coordinate tails for the minimizing lattice](the-largest-doubling-of-repeated-ordinary-subset-sums.md#a-small-exceptional-set-of-coordinates-in-each-fiber), there is a vector $X$ uniform modulo $M$ in $E$ with

~~~math
                   \Pr(|X_i|>u)\le2\exp(-c u^2e^{-2t})
~~~

for each ambient coordinate. Hence the image modulo $M$ of the sup ball in $E$ of radius $C e^t\sqrt{\ln(3n)}$ has normalized volume greater than $1/2$ by a union bound. Its difference set fills $E/M$ since the image intersects every translate of itself. Thus we can take $R=4C e^t\sqrt{\ln(3n)}$. In particular for $L\ge2\ln n$,

~~~math
             \sqrt{nR/m}\ll L^{-7/4},\qquad
                   m g_m\le r(1+O(L^{-7/4})).                         \tag{7}
~~~

For the original powers the [degree bound (9)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#comparing-the-two-caps-and-all-earlier-ones) gives $r(t-2h)\le\ln p-nh$. This proves the upper limit in (1). The lower limit follows by testing $Y=mA$ in the [sharp minimum expansion theorem (1)](two-disjoint-choices-after-adding-one-copy.md#sharp-thresholds).

For (2), the [projected unit cell estimate (5)–(6)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#one-lattice-for-the-full-doubling) at cap one gives

~~~math
       \ln|A|\le\ln\det M+r\ln2+\tfrac12\ln\binom nr
                    \le\ln p-rt+O(n(\ln L)/L).
~~~

Use (7), $r\ll n/L$ and $L-t=O(\ln n)$ to conclude. This part applies to any generating list. In particular along any sequence approaching the limit (1), $\limsup\ln|A|/n\le h$. If $h=0$ this forces subexponential binary growth at those same inputs.

Finally the [strict dimension saving (3)](a-strict-saving-before-the-matching-threshold.md#the-dimension-that-can-survive-to-a-large-scale) gives

~~~math
                 tr\le\ln p-c_2 n\left(\frac{\ln L}L\right)^{3/4}
~~~

for an absolute $c_2>0$, since $t\asymp L$ and $t\ge(\ln n)/2$ eventually. The loss in replacing $tr$ by $mL g_m$ in (7) is at most $C n(\ln n)/L$. This is absorbed by half the saving for large enough $C_0$ in (3).

## An integer read from one ratio

At a fixed nontorsion unit polynomial $P$ of degree $d$, whenever $P(x)=0\bmod p$, use for $M$ the shifts of $P$ of degree below $n$. They generate the integer kernel at a complex root of $P$ by monic division, hence $M$ is saturated. Its rank is $n-d$. Rounding in the shift basis gives $`R=\|P\|_1`$ since a coordinate in the rounding error costs at most half the coefficient one-norm. By (4) we obtain

~~~math
          m g_m\le d(1+O_P(\sqrt{n/m}))\qquad(m/n\to\infty).          \tag{8}
~~~

If $H_P<\ln2$, let $s_P$ be the number of conjugates of modulus one, and put

~~~math
       R_P=(p e^{-nH_P}n^{-s_P})^{1/d}.
~~~

The [digit transfer and saturation bounds](the-integer-abel-limit-and-the-roots-on-the-unit-circle.md#saturation-of-a-digit-cube-at-a-fixed-unit) give constants $c_P,C_P>0$ for which

~~~math
       n=o(m),\quad m\le c_P R_P
                   \quad\Longrightarrow\quad
         m g_m=d+O_P(\sqrt{n/m}),\qquad
       m\ge C_P R_P\quad\Longrightarrow\quad g_m=0 .                  \tag{9}
~~~

Indeed after decreasing $c_P$, the counts through $m+1$ agree with those at the algebraic unit. The [free rank dilation bound (3)](two-disjoint-choices-after-adding-one-copy.md#expansion-of-every-subset-under-dilation) gives $g_m\ge d\ln(1+1/(m+1))$ there.

Consequently at each fixed $u>0$,

~~~math
  \boxed{\begin{aligned}
   \lim_{n\to\infty}\max_{p,x} m g_m
          &=\max\{d_P:H_P+u d_P<\ln2\}
                               &&(m=\lfloor ne^{un}\rfloor),
   \\ \lim_{n\to\infty}\max_{p,x} m g_m
          &=\max\{d_P:H_P+u d_P\le\ln2\}
                               &&(m=\lfloor e^{un}/n\rfloor).
  \end{aligned}}                                                       \tag{10}
~~~

Empty maxima on the right are zero. In fact the [finite polynomial argument](the-integer-abel-limit-and-the-roots-on-the-unit-circle.md#why-only-finitely-many-polynomials-enter) applies whenever $g_m>0$, since the group is still unfilled at cap $m$. It supplies a polynomial in a fixed finite list satisfying $H_P+ud_P\le\ln2$. In the strict case $m/R_P\to0$ at both scales. In a tie $m/R_P\to\infty$ at the first and $m/R_P\to0$ at the second, since $s_P<d_P$. Every polynomial on the right has eligible reductions at each sufficiently large bit length, so (9) gives both limits. The same proof works at $m=\lfloor e^{un}n^v\rfloor$ if no tie has $v=-s_P/d_P$, including exactly the ties with $v<-s_P/d_P$.

Thus a single coefficient of the generating polynomial $\sum_{m\ge1}g_m z^m$ has the same integer limits as its Abel averages at these scales. Showing that the first right side in (10), multiplied by $u$, stays below $\ln2$ by a fixed amount as $u$ decreases to zero remains open.
