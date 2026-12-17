# How much of the first-drop Lambert series Eisenstein forms can capture

Let $q=e^{2\pi iz}$, and let $S$ be a set of positive integers. Define

~~~math
 L_S(z)=\frac54+\sum_{m\in S}\frac{m q^m}{1-q^m},\qquad
 P_N(y)=1-\min_{f\in M_2(\Gamma_0(N))}
     \frac{\int_0^1|L_S(x+iy)-f(x+iy)|^2\,dx}
          {\int_0^1|L_S(x+iy)|^2\,dx}.
~~~

For the arithmetic selectors below, if the first omitted eligible index is $M$, then a fit that captures any fixed positive fraction of the boundary squared norm requires level at least $\exp(M^c)$ for some $c>0$ depending on that fraction. Formula (2) gives a stronger bound using only factors of the level shared with selected indices.

The fit uses holomorphic forms of trivial character. Its coefficients can change at every height $y$. The level $N$ stays fixed as $y\downarrow0$.

* For the full set $S=\{m:31\nmid m\}$, one has $P_{31}(y)=1$ identically. Here $L_S=(31E_2(31z)-E_2(z))/24$.
* For every nonempty finite $S$, the limit $P_N(0)=\lim_{y\downarrow0}P_N(y)$ exists. It is strictly less than $1/2$ at **every** level, and $\sup_{N\ge1}P_N(0)=1/2$. Dilations of $E_2$, combined to give genuine modular forms, suffice to approach this bound.

For the first-drop application, let $G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1$, where $P$ ranges over monic minimal polynomials of nontorsion algebraic units, the roots are raised to the $m$th power with multiplicity, and the norm sums absolute coefficients. The selector $S=\{m:(G_{64m^6}/1024)\bmod 2=1\}$ is full if the degree-ten benchmark persists and finite and nonempty if it first loses. Thus capturing at least half the squared norm in the limit at **one fixed level** would exclude every drop. If a drop exists, any smaller fixed threshold can be exceeded by choosing a sufficiently large level. At level 31 the earlier calculation gives the stronger upper bound $993/2048$ after a first drop. [Arithmetic selector and transition](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md) · [Level-31 projection](../2026-12-15/how-close-the-first-drop-series-is-to-a-level-31-modular-form.md)

The same threshold tests a positive gap independently of benchmark optimality. For any fixed $1<t\le2$ take $S=\{m:31\nmid m,\ G_m\ge t^m\}$. It contains one. If every measure is at least $t$, the selector is full since $G_m\ge\inf_P M(P)^m$. If some degree-$d$ polynomial has measure $\mu<t$, then $G_m\le4^d\mu^m<t^m$ eventually and the selector is finite. The remaining arithmetic estimate is a lower bound $\limsup_{y\downarrow0}P_N(y)\ge1/2$ for one such $t$ and one finite $N$. [Ordinary score estimates](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## The limiting projection at a fixed level

Assume $S$ is finite. Index vectors by the reduced fractions $r=a/c\pmod1$, with $c\ge1$. Put $A_r=\#\{m\in S:c\mid m\}/(2\pi)$. For a form $f\in M_2(\Gamma_0(N))$, take $b_f(r)$ to be the constant at infinity of $f|_2\gamma$, where $\gamma\in\mathrm{SL}_2(\mathbb Z)$ sends infinity to $r$ and has first column $(a,c)^{\mathsf T}$. This constant is independent of the other column and depends only on the cusp class of $r$. Set $C_f(r)=-b_f(r)/c^2$. These vectors belong to $\ell^2(\mathbb Q/\mathbb Z)$, since the constants are bounded and $\sum_c\varphi(c)c^{-4}<\infty$. Let $V_N=\{C_f:f\in M_2(\Gamma_0(N))\}$ and let $\pi_N$ denote orthogonal projection onto $V_N$. Then

~~~math
                  P_N(0)=\tfrac12\frac{\|\pi_N A\|_2^2}{\|A\|_2^2}.   \tag{1}
~~~

In the coordinate $x=r+yu$, the limiting pole profiles of $yL_S$ and $y^2 f$ are $A_r K_1(u)$ and $C_f(r)K_2(u)$, where $K_j(u)=(1-iu)^{-j}$. For $L_S$, this follows by expanding each of its finitely many rational summands. For $f$, substitute $z=r+y(u+i)$ into its cusp expansion. Both limits are uniform on every bounded interval of $u$. [Cusp expansions and the weight-two transformation](https://www.jmilne.org/math/CourseNotes/MF.pdf)

For the modular profile the normalized squared mass missing from the arcs at finitely many rational points can be made arbitrarily small. Indeed, reducing to the usual fundamental domain and taking the maximum over the finitely many translates $f|_2\gamma$ gives, for $0<y\le1$,

~~~math
 |f(x+iy)|\ll_f y^{-1}
       +\sup_{(a,c)=1,\ c\ge1}\frac{1}{c^2|x+iy-a/c|^2}.
~~~

The translates are bounded on the fundamental domain by holomorphy at the cusps. For denominators $c>B$, the squared supremum is bounded by the sum of the squared kernels. Integrating over a period and multiplying by $y^3$ gives $O_f(\sum_{c>B}\varphi(c)c^{-4})$, since summing all integer translates unfolds each integral to the line. For $c\le B$, the mass of a kernel outside periodic distance $Uy$ of its center is $O(c^{-4}\int_{|u|>U}(1+u^2)^{-2}du)$, with the same normalization. The term $y^{-1}$ contributes $O_f(y)$. These estimates justify computing rescaled inner products from the profiles by taking $B,U\to\infty$. For $L_S$ the analogous assertion follows directly from the finite simple-pole expansion. In particular the horizontal inner products of $y^{3/2}f$ converge to the inner products of $C_f\otimes K_2$, and those with $y^{1/2}L_S$ converge to the inner products with $A\otimes K_1$.

The kernel of $f\mapsto C_f$ is the cusp space. For cusp forms $g$, $y|g(x+iy)|$ is uniformly bounded. Thus $yg$ has vanishing norm on any fixed finite collection of arcs of width $O(Uy)$, and is asymptotically orthogonal both to $y^{1/2}L_S$ and to $y^{3/2}f$ by concentration. The horizontal Gram matrix of $yg$ for a cusp basis converges to its positive-definite Petersson Gram matrix divided by hyperbolic area. Indeed closed-horocycle equidistribution applies to $y^2g\overline{g'}$, an invariant continuous function tending uniformly to zero in the cusps. A cusp cutoff reduces it to the compactly supported theorem. [Closed-horocycle equidistribution, equation $1.1$](https://doi.org/10.1007/s00208-021-02267-7)

Choose a basis of any complement to the cusp forms and rescale it by $y^{3/2}$, rescaling the cusp basis by $y$. The full limiting Gram matrix is block diagonal and invertible. Hence inversion of these finite Gram matrices proves convergence of the best squared projection even with height-dependent fits. Only the complement block has a nonzero limiting pairing with $L_S$. The elementary integrals are $\|K_1\|_2^2=\pi$, $\|K_2\|_2^2=\pi/2$, and $\langle K_1,K_2\rangle=\pi/2$. They give (1).

Every nonzero $C_f$ is nonzero at infinitely many reduced rationals modulo one since every cusp class has representatives of arbitrarily large denominator. For instance applying the matrix with rows $(1,0),(kN,1)$ to a nonzero rational representative $a/c$ gives denominator $|kNa+c|$ after translating the representative away from zero if necessary. The nonzero vector $A$ has finite support. Consequently $A\notin V_N$, proving strict inequality in (1).

## The level cost of fitting a late first drop

Suppose $S$ contains every positive $m<M$ that is prime to 31, contains no multiples of 31, and is contained in $[1,CM]$ for fixed $C$. Set $D=\operatorname{lcm}(S)$. For all $M\ge3$,
~~~math
 P_N(0)\ \ll_C\ \frac{1}{\log M}
       \sum_{g\mid\gcd(N,D)}\frac1{\varphi(g)}
 \ \ll_C\ \frac{\log\log(3\gcd(N,D))}{\log M}.                        \tag{2}
~~~
The first-drop selector has $C=(17/6)^{1/6}$, with $M$ the first missing positive index prime to 31. For the positive threshold $t$ above one can take $C=2$ if the selector is finite. Indeed at the first missing eligible index $M$ some degree-$d$ source has $2^d\mu^M<t^M$, hence $4^d\mu^m<t^m$ for every $m\ge2M$. Thus in either arithmetic problem, at a sufficiently late first omission, capturing any fixed squared fraction $\eta>0$ requires $\gcd(N,D)\ge\exp(M^{c_C\eta})$ for some $c_C>0$. Levels growing polynomially in $M$ capture a fraction tending to zero. [First-drop transition bounds](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md)

Here is an explicit formula for the optimum. Write $A_c$ for the common value of $A_{a/c}$. For each $g\mid N$ put
~~~math
 \begin{aligned}
 B_g&=\sum_{\gcd(c,N)=g}\frac{\varphi(c)}{c^4},&
 T_g&=\sum_{\gcd(c,N)=g}\frac{\varphi(c)A_c}{c^2},\\
 h_g&=\gcd(g,N/g),&
 w_g&=\varphi(h_g)\frac{N}{\gcd(N,g^2)}.
 \end{aligned}
~~~
Then
~~~math
   2\|A\|_2^2 P_N(0)=
      \sum_{g\mid N}\frac{T_g^2}{B_g}
       -\frac{\big(\sum_{g\mid N}w_g T_g/B_g\big)^2}
                    {\sum_{g\mid N}w_g^2/B_g}.                         \tag{3}
~~~

For every $c$ with $\gcd(c,N)=g$, the $\varphi(c)$ reduced numerators are distributed equally among the $\varphi(h_g)$ cusps of denominator type $g$. In fact the cusp label is $a(c/g)\bmod h_g$. It is unchanged by a matrix with rows $(u,v),(Nw,t)$ because $ut\equiv1\bmod h_g$, both $g$ and $N/g$ are divisible by $h_g$, and the simultaneous sign ambiguity cancels in the product. With $g$ fixed it takes every unit label at denominator $g$. The standard cusp count gives exactly $\varphi(h_g)$ classes of that type, establishing the classification. For each admissible $c$ we have $\gcd(c/g,h_g)=1$, so equidistribution follows from surjectivity of reduction of the units modulo $c$ onto the units modulo $h_g$. The width at these cusps is $N/\gcd(N,g^2)$, by conjugating a translation by a matrix sending infinity to $a/c$. [Milne, cusp classification for $X_0(N)$](https://www.jmilne.org/math/CourseNotes/MF.pdf#page=88)

Let $b$ denote the negative of a cusp constant, so that its amplitude is $b/c^2$. The cusp constants satisfy the relation that their sum weighted by their cusp widths is zero. This is the residue theorem applied to $f(z)\,dz$ on the compact modular curve. Averaging $b$ within each denominator type reduces the squared approximation error to $A$, by the equidistribution just proved and convexity. It preserves the residue relation, which becomes $\sum_{g\mid N}w_g b_g=0$ for the averaged constants.

Every such averaged set of constants is attained by modular forms. Indeed $-E_2(dz)$ for $d\mid N$ has at $a/c$ the double-pole amplitude $\gcd(c,d)^2/(c^2d^2)$ by the $E_2$ transformation and reduction of the rational $da/c$. The matrix $(\gcd(g,d)^2)_{g,d\mid N}$ is invertible, since $\gcd(g,d)^2=\sum_{e\mid g,\,e\mid d}J_2(e)$, with $J_2(e)=e^2\prod_{p\mid e}(1-p^{-2})>0$, and the divisor incidence matrix is unitriangular. The modular combinations $-\sum_{d\mid N}u_d E_2(dz)$ with $\sum_{d\mid N}u_d/d=0$ therefore realize a space of codimension one in the denominator-type constants. They are combinations of the weight-two forms $E_2(z)-dE_2(dz)$. Their constants satisfy the residue relation, so they realize its entire hyperplane. [Weight-two Eisenstein series and transformation law](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf)

Consequently the projection problem in (1) reduces to a weighted least-squares fit on this hyperplane. Its squared error is $\|A\|_2^2-2\Re\sum_g \overline{b_g}T_g+\sum_g B_g|b_g|^2$. The unrestricted minimizer has $b_g=T_g/B_g$. Subtracting the projection onto the normal vector $(w_g/B_g)_g$ gives (3), including at level one where the right side vanishes.

To prove (2), use $A_c\le CM/(2\pi c)$. Summing the terms with $g\mid c$ and bounding $\varphi(c)\le c$ gives $T_g\ll_C M/g^2$. It vanishes unless $g\mid D$. Also $B_g\ge\varphi(g)/g^4$ from $c=g$. Thus the first sum in (3) is $\ll_C M^2\sum_{g\mid\gcd(N,D)}1/\varphi(g)$. For $31\nmid c$ and $c\le(M-1)/2$, the multiples of $c$ below $M$ give $A_c\gg M/c$. Therefore
~~~math
  \|A\|_2^2=\sum_c\varphi(c)A_c^2
       \gg M^2\sum_{\substack{c\le(M-1)/2\\31\nmid c}}
                           \frac{\varphi(c)}{c^2}
       \gg M^2\log M .
~~~
For the last bound sum $1/n$ over $31\nmid n$ up to $(M-1)/2$, expand $n=\sum_{c\mid n}\varphi(c)$, then bound the sum over $n/c$ by $\zeta(2)$. Finitely many small $M$ are absorbed in the absolute constant.


For $M\ge64$ the first bound in (2) holds with the explicit numerator constant $20C^2$. To see this take $X=\lfloor(M-1)/2\rfloor$. For $31\nmid c\le X$ there are at least $(30/31)(M-1)/(2c)$ selected multiples. Also $\sum_{n\le X,31\nmid n}1/n\ge\log(X+1)-(1+\log X)/31\ge0.9\log X$, and $\log X\ge0.8\log M$ in this range. In the numerator one has $T_g\le CM\zeta(2)/(2\pi g^2)$ exactly as above. Combining these bounds with (3) gives a constant at most $2\zeta(2)^3(64/63)^2/[(30/31)^2\cdot0.9\cdot0.8]<20$. In particular, independent evidence that $P_N(0)\ge\eta>0$ at a specified level would give the finite cutoff
~~~math
 M\le\max\left(64,\
        \exp\left[\frac{20C^2}{\eta}\sum_{g\mid N}\frac1{\varphi(g)}\right]\right)
~~~
if an omission exists. Verifying persistence through this cutoff would then exclude every omission. The positive lower bound on captured mass would have to hold as the height tends to zero.

Finally the divisor sum at $K$ is bounded by $\prod_{\ell\mid K}(1+\ell/(\ell-1)^2)\ll\prod_{\ell\mid K}(1-1/\ell)^{-1}$, since the ratio of the factors differs from one by $O(\ell^{-2})$. The last product is $O(\log\log(3K))$ by Mertens' product theorem. Split at $\log(3K)$ and use that $K$ has at most $\log K/\log\log(3K)$ prime factors larger than the splitting point when $K$ is large. This proves (2). [Mertens' product theorem](https://mathworld.wolfram.com/MertensTheorem.html)

For a fixed nonempty finite $S$, the archived density of the amplitude vectors of modular Eisenstein combinations in the denominator-dependent $\ell^2$ space gives $\sup_N P_N(0)=1/2$ by (1). Equation (2) quantifies how expensive that approximation becomes as the first omission moves out. [Density of the cusp amplitude vectors](../2026-12-15/how-much-of-the-first-drop-series-can-any-fixed-modular-form-capture.md#why-one-half-is-sharp-over-the-levels)


## A positive threshold without an unknown first index

Fix $1<t\le2$ and an integer degree cutoff $b\ge2$. Define $G_{b,m}$ by minimizing the same score over degrees **at least** $b$, and use $S_b=\{m:31\nmid m,\ G_{b,m}\ge t^m\}$. Denote the limiting captured fraction for this set at level $N$ by $P_{b,N}(0)$. Then, for all sufficiently large $b$,
~~~math
 \sup_{1\le N\le \exp((\log b)^2)} P_{b,N}(0)
 \begin{cases}
    =1 &\text{if every nontorsion algebraic unit has measure at least }t,\\
    \ll (\log\log b)/\log b &\text{if some such unit has measure below }t .
 \end{cases}
~~~
The implicit constant is absolute. Thus any positive lower bound along unbounded cutoffs in this explicit range of levels would prove the lower bound $t$. An arithmetic proof of such a lower bound remains open.

In the first case all the selectors are full and level 31 realizes the equality. In the second choose a unit $\alpha$ of measure $\mu<t$ with minimal polynomial $P$. The polynomial $P(X^k)$ has measure $\mu$ for every $k$, by its roots. Each root is a nontorsion algebraic unit whose minimal polynomial has measure at most $\mu$, by multiplicativity and the lower bound one for monic integral factors. Taking one $k$th root of $\alpha$ for each $k$ gives infinitely many distinct elements, since the same root at two indices would be torsion. Their degrees are unbounded because monic integral polynomials of bounded degree and measure have bounded coefficients. Thus for every $b$ some eligible source has measure below $t$, and $S_b$ is finite. Its first missing eligible index satisfies $M_b>b\log2/\log t$ by $G_{b,m}\ge2^b$. All indices from $2M_b$ onward are missing by the score comparison used for (2). Use (2) with $C=2$ and $\log\log(3N)\ll\log\log b$ throughout the level range. This proves the estimate.
