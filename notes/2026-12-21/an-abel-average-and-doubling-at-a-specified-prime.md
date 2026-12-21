# An Abel average and doubling at a specified prime

## Three tests at a single scale

Let $m\ge2$ be an integer, $p$ prime, $n=\lfloor\sqrt p\rfloor$, $`W\subset\mathbb F_p`$ of size $n$ and $x$ of multiplicative order greater than $\sqrt p$. Define

~~~math
 \begin{gathered}
      S=W+xW,\qquad a_j=\ln\frac{|S-x^j S|}{n},\qquad
      \mathcal A(t)=t^2\sum_{j\ge1}(1-t)^{j-1}a_j,\quad 0\lt t<1,
      \\ k(W)=\ln\frac{|W+W|}{n},\qquad
      \lambda_m=\left(\frac{\ln\ln m}{\ln m}\right)^3 .
 \end{gathered}
~~~

Let $`U_p(m),V_p(m),Z_p(m)`$ be the minima over $W,x$ of $`a_m`$, $m\mathcal A(1/m)$ and $k(W)$ respectively. **Only for $`Z_p`$** require also $`|W\cap xW|\ge(1-1/m)n`$. Empty minima are infinite. The periodicity of the coefficients makes the series a finite calculation at each prime.

**Theorem.** For $Y=V,Z$ and all sufficiently large $m,p$ independently, and for $Y=U$ with the additional restriction $`m\le (\ln p)^{c_0}`$ for a small absolute $`c_0>0`$,

~~~math
        \boxed{\displaystyle
             Y_p(m)\gg \min\{m\lambda_m,\ln\ln p\}.}                  \tag{1}
~~~

If $m\to\infty$ and $`m\lambda_m=o(\ln\ln p)`$ then

~~~math
                    Y_p(m)\ge(9/4-o(1))m\lambda_m.                    \tag{2}
~~~

Write $h$ for the infimum of $\ln M(\alpha)$ over nontorsion algebraic units. For **any** integer function $m=m(p)$ tending to infinity with $m=o(\ln\ln p)$,

~~~math
               \boxed{\displaystyle
               \liminf_{p\to\infty}\frac{Y_p(m(p))}{m(p)}=h.}         \tag{3}
~~~

At $m=\lfloor\ln\ln p\rfloor$ each lower limit is positive if and only if $h>0$. For example, uniform exponential growth of ordinary binary subset sums is equivalent to this question at **one prescribed scale per prime**.

**Is there an absolute $c>0$ such that at every sufficiently large prime,**

~~~math
    |W\cap xW|\ge\left(1-\frac1{\lfloor\ln\ln p\rfloor}\right)n
            \quad\Longrightarrow\quad
                 |W+W|\ge n(\ln p)^c \ ?                             \tag{4}
~~~

The [binary equivalence](abel-averages-of-four-dilates-in-prime-cycles.md#one-family-attaining-all-the-coefficients) identifies $h>0$ with the growth question. In (3) and (4) we can impose $`\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$ and discard a vanishing proportion of primes at each bit length. Neither the positive constant in (4) nor positivity in (3) is proved.

## The two directions of averaging

There is an elementary Tauberian estimate at every prime. Write $`b=\ln(|S|/n)`$, $q=1-1/m$ and $`M_m=\max_{1\le j\le m}a_j`$. Then for $m\ge2$,

~~~math
          \frac{M_m}{1+q^{-m}}\le m\mathcal A(1/m)
                              \le \frac{M_m}{1-q^m}.                  \tag{5}
~~~

Indeed $`a_j-b`$ is the log of $`|S-x^j S|/|S|`$. Ruzsa's triangle inequality with intermediate set $x^{j+k}S$ gives $`a_j\le a_k+a_{k+j}-b`$. Average over $k\ge1$ with weights $q^{k-1}/m$. The two averages on the right total at most $(1+q^{-j})m\mathcal A(1/m)$, proving the left inequality. For the Abelian direction, subadditivity gives $`a_k\le\lceil k/m\rceil M_m`$. The expectation of $\lceil k/m\rceil$ under the same geometric weights is $1/(1-q^m)$.

In particular recovering the largest coefficient up to the averaging length costs at most an absolute factor. To recover the same limiting constant for a single specified coefficient and the average, we use the arithmetic of $x$.

## Uniform lower bounds at a given prime

Put $`K=\max(2,|W+W|/n)`$, $`A=|S|/n`$, and $R=\ln\min(n,p/n)$. For $U,V$ we have $`a_j\ge\ln A`$ at all $j$ and therefore $m\mathcal A(1/m)\ge\ln A$. Also $K\le2A^2$ by Plünnecke's inequality, or by taking a nonempty subset of $xW$ with minimal growth under addition of $W$ and adding $W$ twice. For $Z$ the overlap gives $A\le 2K^3$. In fact take $D=W\cap x^{-1}W$ and use

~~~math
                   |W+xW|\le |W-xD|\,|xD+xW|/|D|
                             \le K^3n^2/|D|.
~~~

Here $`|W-W|\le K^2 n`$. Consequently for any individual test value $y$ among $`a_m,m\mathcal A(1/m),k(W)`$, with the appropriate assumptions, we have $\ln(2AK)\ll 1+y$.

Use [the finite dilate theorem](a-finite-bound-for-all-the-initial-dilates-of-a-set.md#a-bound-with-a-specified-range) with $J=m^2$. For fixed $`0<\eta\le1/2`$ its hypotheses hold whenever

~~~math
                  y+\ln m\le c_\eta \ln\ln p                          \tag{6}
~~~

for a sufficiently small $`c_\eta>0`$ and large $p$. Indeed $\ln R=\ln\ln p+O(1)$, and the order condition follows at once. For one nontorsion algebraic number of degree $d\ll 1+y$ and log measure $H$ we obtain

~~~math
 \begin{aligned}
           a_m&\ge(1-\eta)mH,
           \\ m\mathcal A(1/m)&\ge(1-\eta)mH
                        \left(1-(1+m)q^{m^2}\right),
           \\ k(W)&\ge(1-\eta)(m-1)H-\ln m .
 \end{aligned} \tag{7}
~~~

Use the line corresponding to $y$. For the first two, $S-x^j S$ contains a translate of $W-x^j W$ and we sum through $J$ for the second. For the last, $V=W\cap x^{-(m-1)}W$ has size at least $n/m$ by the triangle inequality for symmetric differences. Then $V+x^{m-1}V\subseteq W+W$, and $V$ meets the density requirement of the theorem.

Always $H\ge h$ since nonunits have $H\ge\ln2$ and a fixed cubic unit gives $`h<1/2`$. Also if $y\le m$ then

~~~math
                      H\ge(9/4-o(1))\lambda_m .                       \tag{8}
~~~

This uses the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md), since $d=O(m)$ and along any sequence with $H\to0$ we have units of unbounded degree.

For (2) it suffices to handle $`y\le 3m\lambda_m`$. Then (6) holds for each fixed $\eta$ eventually. Use (7) and (8), then let $\eta$ decrease to zero. For the lower bound of (3) consider only bounded $y/m$ and use $H\ge h$ the same way.

For (1) first suppose $`m\le (\ln p)^{c_0}`$ with $`c_0<c_{1/2}/2`$. If (6) fails at $\eta=1/2$, then $y\gg\ln\ln p$. Otherwise (7) and (8) suffice when $y\le m$, and larger values already suffice. For larger $m$ take $`l=\lfloor(\ln p)^{c_0}\rfloor`$. Since $`l\lambda_l\gg\ln\ln p`$, the result already proved gives $`Z_p(l),U_p(l)\gg\ln\ln p`$. Use monotonicity of $`Z_p`$ and (5) with $`M_m\ge a_l`$ for $`V_p`$. The restriction for $`U_p`$ matters because $x^m$ can equal one for arbitrarily large $m$.

## Attaining the rate while the scale grows

Fix a nontorsion algebraic unit $\alpha$ with $`H=\ln M(\alpha)<1/2`$, and let $`u_i`$ denote the log moduli of its conjugates. At a positive fraction of primes at every sufficiently large bit length, the [prime ideal construction](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) gives a reduction $x$ with $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$.

In the embedding space of $\mathbb Z[\alpha]$ take a product of centered intervals and discs of common radius $`L\asymp_\alpha n^{1/d}`$ containing at least $n$ lattice points. Reduction is injective there, since the norm of each nonzero difference has magnitude at most $`(2L)^d<p`$ for large $p$. Choose any $n$ points for $W$. For every $j\ge1$ the four-term sum is in the reduction of the product with radii $`L(1+e^{u_i})(1+e^{ju_i})`$. Enlarging each radius by the fixed diameter of a fundamental cell and comparing volumes gives

~~~math
                 a_j\le jH+O_\alpha(1).
~~~

Indeed complex planes contribute two real dimensions each and $`\sum_i (u_i)_+=H`$. Thus $`U_p(m),V_p(m)\le mH+O_\alpha(1)`$ uniformly in $m\ge2$ on these primes.

For $Z$ use the [disjoint translates construction](additive-doubling-and-one-almost-invariant-set.md#a-construction-of-the-required-size) with $l=\lfloor n/m\rfloor$ points at the first level. When $m\le\ln\ln p$ we have $l\to\infty$ and $`n-ml<m\le l`$. The same norm and cell estimates, now with $`L\asymp_\alpha l^{1/d}`$, give a pairwise sum bound $`O_\alpha(l e^{jH})`$ for levels separated by $j$, uniformly in $j$. At most $2(s+1)$ ordered pairs of levels have separation $m-s$. Summing and using $H>0$ gives

~~~math
                     Z_p(m)\le mH-\ln m+O_\alpha(1).
~~~

Let $H$ decrease to $h$ after taking the lower limit over primes. This proves the upper bound of (3), including after the indicated deletions. It also proves the zero upper bound for the normalized lower limit at $m=\lfloor\ln\ln p\rfloor$ if $h=0$.

Finally if $h>0$, take that same $m$. Either (6) fails at $\eta=1/2$, in which case $y\gg m$, or (7) gives $y\gg h m$ eventually. This proves the positive direction at the stated scale.
