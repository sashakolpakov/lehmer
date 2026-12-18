# Matrix ranks from the deficit at the square

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x$ of order at least $n$ in $\mathbb F_p$. Write $U_w$ for the subset sums of the first $w$ powers of $x$, starting with one, and $Y_2$ for the number of subset sums of the first $n$ powers of $x^2$. Set
~~~math
 S=\ln|U_n|,\qquad a=S/n,\qquad
 \delta=S-\tfrac12\ln Y_2,\qquad \eta=\delta/S.
~~~
The elementary bound $Y_2\le |U_n|^2$ gives $\eta\ge0$. We prove a consequence of a small $\eta$ for matrices of **arbitrary dimension**. All ranks below refer to ordinary linear algebra. The argument uses only finite sumsets and polynomial multiplication.

Take a rectangular integer polynomial matrix $M(T)$ of degree at most $D$. In each row let the sum of the absolute values of all integer coefficients in all entries be at most $h\ge1$. Put $b=\lceil\log_2(2h+1)\rceil$, and write
~~~math
 r=\mathrm{rank}_{\mathbb F_p(T)} M(T),\qquad
 s=\mathrm{rank}_{\mathbb F_p} M(x^g).
~~~
Here $g$ is a positive integer spacing, and coefficients are reduced modulo $p$ in both ranks. When $g$ divides $n$ and $Dg<n$, we have
~~~math
 \boxed{\displaystyle
    0\le r-s\le r\left(\frac{Dg}{n}
                    + 120 b\,\eta\frac ng\right).}                   \tag{1}
~~~
For arbitrary $g$ with $(D+1)g\le n$ the same bound holds with $D+1$ in place of $D$. The error has no dependence on the number of columns, rows, or minors.

For example, take $K\ge64$ and suppose the [two-count test (5a)](one-abel-value-at-a-prescribed-ordinary-binary-growth-rate.md#just-the-original-multiplier-and-its-square) fails at this pair, so
~~~math
     Y_1^K\le2^n\le Y_1^{2K},\qquad
     Y_2^{\,2^{2K}}>Y_1^{\,2^{2K+1}-1},\qquad Y_1=|U_n|.
~~~
Then $\eta<2^{-2K-1}$. At the **same spacing** $g=\lfloor n/2^K\rfloor$ every such matrix satisfies
~~~math
                        s\ge(1-2^{-K}(D+1+120b))r .                 \tag{2}
~~~
In particular if $M(T)=TI-A$ for any square integer matrix $A$ of size $m$ and row absolute sums at most $h-1$, the dimension of the $x^g$ eigenspace modulo $p$ is at most $(2+120b)2^{-K}m$. There is no assumption of diagonalizability, real contraction, or a bound on $m$. More generally (2) gives exact preservation when $r(D+1+120b)<2^K$.

## Controlling copies on short intervals

Use $mU_w$ for the sum of $m$ copies of $U_w$, allowing repetitions, and put $f(w)=\ln|U_w|$. We use two elementary sumset bounds from [the doubling and block estimates (6), (6a)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#small-sums-of-copies-of-the-whole-support):
~~~math
 \ln|mU_n|\le S+20\lceil\log_2(m+1)\rceil\delta,
                  \qquad f(w)\le aw+10\delta\quad(0\le w\le n).
~~~
Here $f(0)=0$. Since $S\le f(w)+f(n-w)$, also $f(w)\ge aw-10\delta$.

For $1\le w\le n$, $m\ge1$ integral, $c_m=\lceil\log_2(m+1)\rceil$, we claim
~~~math
              aw-10\delta\le\ln|mU_w|\le aw+60c_m\delta.              \tag{3}
~~~
For the upper bound use the sum map on
$X=mU_w\times x^w U_{n-w}$. Scale by $x^{n-w}$ and embed $X$ into $Z=mU_n\times x^n U_n$ using zero padding. For any fiber $F$ of the sum map on $X$, translate the scaled fiber by one chosen representative over each sum attained on $Z$. These translates are disjoint inside $Z+Z$. The image of $Z$ contains $U_{2n}$, hence the word at $x^2$. Thus
~~~math
        \ln|F|\le\ln|2mU_n|+\ln|2U_n|-\ln Y_2
                     \le (20c_{2m}+6)\delta .
~~~
In the last inequality we used $\ln|2U_n|\le S+4\delta$ from the first estimate of (6). The image of $X$ is contained in $mU_n$, so
~~~math
  \ln|mU_w|\le S+20c_m\delta+(20c_{2m}+6)\delta-f(n-w)
                \le aw+(40c_m+36)\delta .
~~~
For $m\ge2$ use $c_m\ge2$ and for $m=1$ use the direct estimate on $f$. This proves (3).

## Multiplication on many independent copies

The inequality $s\le r$ follows by specializing minors. Suppose $r>0$ and restrict to an $r$ by $r$ minor of full polynomial rank, retaining the notation $M$ for the smaller matrix. Its specialized rank is at most the original $s$. Set
~~~math
        J=\lfloor n/g\rfloor,\qquad N=J-D,\qquad w=Jg .
~~~
Choose independently every entry of $v_0,\ldots,v_{N-1}$ in $U_g^r$. Form the column polynomial
~~~math
       W(T)=M(T)\sum_{i=0}^{N-1} v_i T^i
                 =\sum_{i=0}^{J-1} w_i T^i\quad\text{over }\mathbb F_p .
~~~
There are exactly $|U_g|^{Nr}$ different output polynomials, by invertibility over the rational function field. Taking $h$ integral by rounding it down, each entry of each $w_i$ belongs to a fixed translate of $hU_g$ for that row and index. Indeed each entry is a signed sum of at most $h$ elements of $U_g$ counted with multiplicity, the signs being fixed. The set $-U_g$ is a translate of $U_g$ by complementation and $0\in U_g$.

We bound the size of a fiber after substituting $T=x^g$. In one row the allowed coefficient tuples lie in a translate of $(hU_g)^J$. The substitution on this box has image containing a translate of $U_w$, by concatenating the $J$ ordinary blocks. By the disjoint translates argument used for (3), every fiber in the box has size at most
~~~math
                         \frac{|2hU_g|^J}{|U_w|}.
~~~
All $r$ row bounds can be multiplied, since they majorize by the whole product box. Thus the number of distinct specialized vectors has logarithm at least
~~~math
 \begin{aligned}
 r\big(N f(g)-J\ln|2hU_g|+f(w)\big)
 &\ge r\big(aw-Dag-(10N+60bJ+10)\delta\big)
 \\ &\ge r\big(aw-Dag-80bJ\delta\big).
 \end{aligned} \tag{4}
~~~

On the other hand each specialized vector lies in the column space of $M(x^g)$ and is determined by at most $s$ coordinates. In each coordinate it is a linear combination of at most $h$ signed shifts of entries of the specialized input. The input entries lie in $U_{Ng}$, and all shifts are by multiples of $g$ between zero and $Dg$. Hence each selected coordinate lies in a fixed translate of $hU_w$. At $w=n$ the log count is at most $s(S+20b\delta)$ by the full-width estimate. More generally we can pad to $n$ and use the very same bound at every $w$.

Comparing with (4) now gives
~~~math
  (r-s)S\le r\big(a(n-w)+Dag+(80J+20)b\delta\big),
~~~
which proves (1) and its stated variant since $n-w<g$ and $J\le n/g$. For (2), the one-site upper bound $f(1)\le a+10\delta$ forces $n>(K-1)2^{2K}/5$ under the assumed failure. Thus $n2^{-K-1}\le g\le n2^{-K}$. When $(D+1)g>n$ the claimed lower bound is already nonpositive. In the other case substitute the bounds on $g,\eta$.

## A consequence for scalar words with large digits

Fix $D\ge1$ with $2(D+1)\le n$, and take $g=\lfloor n/(2(D+1))\rfloor$. Specializing a nonzero scalar polynomial of degree at most $D$ cannot give zero if
~~~math
          \lceil\log_2(2h+1)\rceil < \frac{1}{960(D+1)\eta}
~~~
and at least one coefficient survives modulo $p$. Interpret the right side as infinity if $\eta=0$. Indeed $(D+1)g/n\le1/2$ and $n/g\le4(D+1)$. Thus the first $D+1$ powers of $x^g$ have distinct sums for digits $0,\ldots,m$ whenever $m<p$ and the displayed criterion holds at $h=(D+1)m$. This is a proper finite progression inside the same prime cycle.

The rank inequality gives a sufficient route to a proportional binary deficit. At any one spacing $g$, finding a matrix with $r-s\ge\theta r>0$ and $(D+1)g/n\le\theta/2$ forces $\eta\ge \theta g/(240bn)$. The argument does not produce such a matrix with the parameters needed for a uniform bound.
