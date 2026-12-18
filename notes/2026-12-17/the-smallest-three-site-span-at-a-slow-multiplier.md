# The smallest three-site span at a slow multiplier

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$ and $`g=(\ln Y_n(x))/n`$. Consider two different binary words with the same sum. Cancel their common positions and list the remaining sites in decreasing order $`a_0>a_1>\cdots>a_{s-1}`$. To measure the concentration of sites near the top, set

~~~math
 b_+=\min_{2\le i\lt s}
       \frac{a_0-a_i}{(1+\tfrac12\ln\lfloor i/2\rfloor)^2} .
~~~

Define $`b_-`$ by reading the sites in the opposite direction, with positive distances from the lowest site. For fewer than three sites take both quantities to be infinite. At every eligible prime,

~~~math
              g\le 1/55\quad\Longrightarrow\quad
                     \max(b_+,b_-)\lt n/79.
~~~

Along any sequence with $`g\to0`$, uniformly over all collisions in the original word,

~~~math
                     \max(b_+,b_-)\le(5+o(1))ng^2.                \tag{1}
~~~

In particular the smallest span $`B`$ of three occupied sites satisfies both upper bounds. Indeed $`a_0-a_i\ge jB`$ for $`j=\lfloor i/2\rfloor`$, by taking successive steps of two sites. Since $`1+\tfrac12\ln j\le\sqrt j`$, we have $`B\le b_+`$ and likewise $`B\le b_-`$. If the support lies in at most two residue classes modulo $`k`$, every triple spans at least $`k`$. The estimates therefore apply directly to that stride. [Earlier degree bound for the smallest triple span](three-nearby-powers-in-every-short-binary-collision.md) · [Two-residue subset-sum bound using the span estimate](two-residue-classes-and-a-pole-of-the-rational-row-ratio.md)

## A circle estimate uniform in the number of sites

Let $`F`$ be a nonzero signed polynomial with the displayed support and coefficients of modulus one on that support. Suppose $`F(\alpha)=0`$ for a nontorsion algebraic unit $`\alpha`$, with minimal polynomial $`P`$, degree $`d`$ and log Mahler measure $`H`$. A monomial or signed binomial cannot vanish at such a unit. We prove for each end

~~~math
      b_\pm<4d\quad (H\le 3/160),\qquad
      b_\pm\le(20+o(1))dH\ln(1/H)\quad (H\to0).                 \tag{2}
~~~

In fact these algebraic inequalities still hold with the smaller denominator $`1+\ln\lfloor i/2\rfloor`$. Denote this larger minimum at the top by $`b`$. The count of terms may vary with $`H`$.

For a polynomial $`G`$ of leading coefficient of modulus one set $`U_G(t)=\sum_{G(z)=0}(\ln|z|-t)_+`$, with multiplicities and zero roots contributing zero. Jensen's formula expresses this as the circle mean of $`\ln|G(e^{t+i\theta})|-t\deg G`$. On the circle $`t=u/b`$, divide $`F`$ by its leading term. The top two terms now give $`1\pm a e^{-i(a_0-a_1)\theta}`$ with $`a=e^{-t(a_0-a_1)}`$. The remaining terms have total modulus at most

~~~math
       2e^{-u}\sum_{j\ge1} j^{-u}\le4e^{-u}=\eta
                  \qquad (u\ge2),
~~~

since at most two sites have each index $`j=\lfloor i/2\rfloor`$. The mean logarithm of the top pair is zero. For $`0\le a\le1`$ and $`|\phi|\le\pi`$ one has $`|1-ae^{i\phi}|\ge |\phi|/\pi`$. For $`|\phi|\le\pi/2`$ use the distance to the line through the ray, and for larger $`|\phi|`$ use the lower bound one. Sign and positive integer frequency preserve the circle mean. Consequently

~~~math
 \begin{aligned}
 U_F(u/b)&\le\int_0^1\ln(1+\eta/y)\,dy
       \\ &=(1+\eta)\ln(1+\eta)-\eta\ln\eta
          \le4(u+1)e^{-u}\qquad (u\ge3).
 \end{aligned}
~~~

The last inequality follows from $`\ln(1+\eta)\le\eta`$ and $`1+\eta\le 1+\ln 4`$ in this range. Since $`P`$ divides $`F`$, we have $`U_P(t)\le\min(H,U_F(t))`$. Write $`Q=\sum_{P(z)=0}(\ln^+|z|)^2=2\int_0^\infty U_P(t)\,dt`$. Splitting that integral at $`T/b`$ gives, for $`T\ge3`$,

~~~math
                    bQ\le 2HT+8(T+2)e^{-T} .                     \tag{3}
~~~

The radial capacity inequality gives $`(1-3H)_+^2\le10dQ`$. With $`T=8`$ and $`H\le3/160`$, (3) yields $`b/d\le10(16H+80e^{-8})/(1-3H)^2<4`$. As $`H\to0`$, set $`V=\ln(1/H)`$ and $`T=V+2\ln V`$. Now $`(T+2)e^{-T}=O(H/V)`$ and $`T\sim V`$, giving the second estimate of (2). The stated $`b_+`$ is at most $`b`$. Reversing $`F`$ and replacing $`\alpha`$ by $`\alpha^{-1}`$ proves both estimates at the bottom, since inversion preserves degree and measure for a unit. [Radial capacity inequality](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Circle estimate with term-count dependence](../../research/lehmer-mahler-measure/a-jensen-bound-for-small-factors-and-separated-leading-terms.md)

## Transfer for an arbitrary modular collision

For $`g\le1/55`$ the fixed-scale lifting theorem gives a nontorsion unit of degree $`d<n/316`$ and $`H<3/160`$ at which every original signed collision with coefficient two-norm at most $`e^{12}`$ vanishes. This immediately rules out collisions with fewer than three sites. Suppose $`b_+\ge n/79`$. Applying its definition at the last site gives $`\ln\lfloor(s-1)/2\rfloor<2(\sqrt{79}-1)`$, hence $`s<e^{24}`$. The collision lifts, since its two-norm is $`\sqrt s`$. Equation (2) gives $`b_+<4d<n/79`$, a contradiction. For $`b_-`$ the same last-site bound lifts the original collision and (2) applies at its lower end. [Fixed-scale lift with the degree and measure bounds](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md#one-algebraic-unit-for-every-mask)

For (1), let $`v=\ln(1/g)`$. At small $`g`$ the moving-scale lift gives an irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0\bmod p`$, $`H=\ln M(P)`$, and

~~~math
      H\le g+O(e^{-c/g}),\qquad
      \frac dn\le\frac{g-H+O(g^3)}{v-\ln v-C}                     \tag{4}
~~~

for absolute constants $`c,C>0`$. Whenever one end has $`b_\pm\ge c_1ng^2`$ for fixed $`c_1>0`$, the last-site bound gives $`\ln s=O_{c_1}(1/g)`$. If $`F`$ is the signed difference at the original sites, its resultant with $`P`$ is divisible by $`p`$, because the two polynomials share $`x`$ modulo $`p`$. Taking the product over roots of $`P`$ gives

~~~math
       |\mathrm{Res}(P,F)|\le s^d\exp((n-1)H).
~~~

By (4) the logarithm of the right side is $`O_{c_1}(n/v)+O(ng)=o(n)`$. Since $`\ln p\sim n\ln2`$ this resultant vanishes, so the entire collision lifts. [Moving-scale lift and simultaneous degree cost](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

To use (2), put $`h=H/g`$. Then $`0<h\le1+o(1)`$, and $`\ln(1/H)=v-\ln h`$. Equation (4) yields

~~~math
 \frac{dH\ln(1/H)}{ng^2}
     \le \frac{v h(1-h+O(g^2))-h(1-h+O(g^2))\ln h}{v-\ln v-C}
     \le \frac14+o(1).
~~~

Here $`h(1-h)\le1/4`$ and $`h|\ln h|`$ is bounded throughout this range. Applying (2) yields (1) for every end with $`b_\pm\ge ng^2`$, which also proves it for the smaller end values. The estimate controls where a collision must have occupied sites at a slow multiplier. A positive absolute lower bound for $`g`$ at every eligible multiplier remains open.
