# The multipliers of small cost at a four-dilate minimum

Take the [four-dilate minima](abel-averages-of-four-dilates-in-prime-cycles.md#a-bound-on-two-of-the-four-terms-that-would-suffice) $g(j)$ and $`D_j`$. For $`W\subset\mathbb F_p`$ nonempty and $`x,y\in\mathbb F_p^\times`$ put

~~~math
    S=W+xW,\qquad b=\ln\frac{|S|}{|W|},\qquad
    C(y)=\ln\frac{|S+yS|}{|W|},\qquad
    d=\left\lfloor\frac{D_j}{\ln2}\right\rfloor .
~~~

Fix $j\ge24$. Consider any sequence with

~~~math
     |W|,\ p/|W|,\ \mathop{\mathrm{ord}}_p(x)\to\infty,\qquad
     C(-x^j)\to jg(j),\qquad b\to D_j.                              \tag{1}
~~~

Such sequences exist. If only $`\liminf b=D_j`$ is given, take a subsequence on which $`b\to D_j`$. All group limits below are at fixed $j$, including the errors denoted by $o(1)$. The degree $d$ tends to infinity as $j\to\infty$ if uniform binary growth fails, by the finite list in bounded degree and the [formula for the limit](abel-averages-of-four-dilates-in-prime-cycles.md#exact-formulas-and-a-tauberian-comparison).

## Two restrictions on the extra multipliers

For $\Delta\ge0$ and any sequence $`\epsilon_p\to0`$ define

~~~math
       Y(\Delta)=\{y\in\mathbb F_p^\times:
                  C(y)\le D_j+d\ln2+\Delta+\epsilon_p\}.
~~~

**Additive restriction.** For $0\le\Delta\le 10^{-10}d$, eventually all equalities in $Y(\Delta)$ satisfy

~~~math
  \boxed{\quad y_1+y_2=y_3+y_4\ne0
         \quad\Longrightarrow\quad
         \{y_1,y_2\}=\{y_3,y_4\}.\quad}                               \tag{2}
~~~

In particular the number of ordered additive quadruples is at most $`3|Y(\Delta)|^2`$. This holds in every degree.

**Power restriction.** There is an absolute $`c>0`$ such that for $d$ sufficiently large and

~~~math
              0\le\Delta\le
           \frac{c d}{g(j)^2 (\ln(3d))^{52}},                        \tag{3}
~~~

eventually all the multipliers in $Y(\Delta)$ have the following form for a common minimizing unit $\alpha$ of degree $d$, reducing to $x$ at the given prime. Put $K=\mathbb Q(\alpha)$, let $\mu(K)$ be its group of roots of unity, and set

~~~math
   u_\sigma=\ln|\sigma\alpha|,\qquad H=\sum_\sigma (u_\sigma)_+,
   \qquad \Phi(s)=\sum_\sigma\ln\cosh(su_\sigma/2),
~~~

counting all $d$ embeddings separately. Then

~~~math
   \boxed{\quad y=\bar\zeta x^a,\qquad \zeta\in\mu(K),\quad
                a\in\mathbb Z,\qquad \Phi(a)\le\Delta.\quad}          \tag{4}
~~~

The bar denotes reduction at the same prime of $K$. In particular

~~~math
    |a|\le\frac{d}{H}\mathop{\mathrm{arcosh}}(e^{\Delta/d})
             \ll\frac{\sqrt{d\Delta}}{H} .
~~~

The degree and the common value $`\Phi(1)=D_j-d\ln2>0`$ are fixed by $j$. One can choose the same $\alpha$ along a further subsequence of every subsequence. At $`C(y)\le2D_j+o(1)`$ the only possible exponents are $0,1,-1$, by strict increase of $\Phi$ on the positive half-line. At $`C(y)\le2D_j+\sqrt d`$ they satisfy $`|a|\ll d^{3/4}/H`$. Both thresholds lie in (3) for all sufficiently large $d$, since $`g(j)<1/2`$ and $`\Phi(1)\le H<1/2`$.

There is also a stronger version of (3) using a recent preprint, given below.

## A common field for every multiplier of bounded cost

Fix any constant cutoff on $C(y)$, allowed to depend on $j$. We work on a further subsequence of an arbitrary subsequence of (1). Choose $`K_0`$ with $`e^{D_j}<K_0<2^{d+1}`$. Use the [minimal rank progression](abel-averages-of-four-dilates-in-prime-cycles.md#a-bounded-polynomial-from-a-progression) for $`|W+xW|\le K_0|W|`$. We have

~~~math
     W\subset X+D,\qquad D=\left\{\sum_{i=1}^r n_i v_i:
               n_i\in\mathbb Z,\ |n_i|\le N_i\right\},\qquad r\le d ,
~~~

with $`|X|=O(1)`$, $`|D|\asymp|W|`$, $`N_i\to\infty`$ and injectivity on every fixed enlargement eventually. For the row $`\mathbf v=(v_1,\ldots,v_r)`$ we have $x\mathbf v=\mathbf v T$ over $`\mathbb F_p`$, with $T$ rational of bounded denominator and $`T_{ki}=O(N_k/N_i)`$. The characteristic polynomial is fixed on the subsequence and has an irreducible factor $P$ vanishing at $x$.

The [lifting and lower bounds](abel-averages-of-four-dilates-in-prime-cycles.md#the-sharp-lower-bound-for-the-four-terms) applied to this factor give a minimizing unit $\alpha$ with polynomial $P$. Indeed the limiting four-term cost is minimal, and the single-multiplier bound gives $`B_\alpha\le D_j`$ where $`B_\alpha=\sum_\sigma\ln(1+|\sigma\alpha|)`$. The least $B$ of any minimizer is $`D_j`$, so $`B_\alpha=D_j`$. Consequently $\deg P=d$, forcing $r=d$ and irreducibility of the whole characteristic polynomial over $\mathbb Q$.

The half-lengths are comparable. Otherwise, after sorting them on a subsequence, there is a gap across which the ratio of the larger to the smaller tends to infinity. The entries of $T$ from the longer columns to the shorter rows then vanish by the bounded denominator. This would make the space spanned by the longer coordinate vectors a nontrivial proper rational invariant subspace. We can now assume $T$ itself is fixed.

For every $y$ below the cutoff, $`|W+yW|\le |S+yS|`$ by translation. As in the progression argument,

~~~math
         |yD+D|\le
            \frac{|yD-yW|\,|yW+W|\,|W-D|}{|W|^2}\ll |D|.
~~~

Thus $yD$ is covered by at most $L$ translates of $D-D$ with $L$ fixed uniformly in $y$, by a maximal disjoint family of translates of $D$. For $m=L!$ and $`1\le s\le N_i/L`$, two of $`0,syv_i,\ldots,Lsyv_i`$ belong to one translate. Hence $`msyv_i`$ lies in the box of half-lengths $`4mN_k`$. Its coordinates are $s$ times those for $`myv_i`$, by induction and injectivity at enlargement $8m$. This gives $y\mathbf v=\mathbf v U$ with $mU$ integral and $`U_{ki}=O(N_k/N_i)`$. All these matrices belong to one finite list by comparability.

We have $\mathbf v(TU-UT)=0$ modulo $p$. Clearing bounded denominators and using injectivity of the progression shows $TU=UT$ over $\mathbb Q$. Since $T$ has irreducible characteristic polynomial, any nonzero rational vector generates a basis under its first $d$ powers. Specifying the image of this vector shows $U=f(T)$ for a rational polynomial $f$ of degree below $d$. Thus $y=f(x)$, the reduction of $\beta=f(\alpha)\in K^\times$. This works simultaneously for all the multipliers below the cutoff. The finite list of possible $\beta$ is independent of the prime on this subsequence. The reduction extends from $`\mathbb Z[\alpha]`$ to the ring of integers of $K$ away from the finitely many primes dividing the index. All fixed denominators may likewise be excluded.

For this finite list, the [window construction](abel-averages-of-four-dilates-in-prime-cycles.md#keeping-every-requested-sumset) gives a common $V\subset K$ of size $`|W|`$ with

~~~math
           |S+yS|=|V+\alpha V+\beta V+\alpha\beta V| .               \tag{5}
~~~

Indeed clear the denominators of $f$. Equalities between the sums in the prime field are then bounded integer combinations of the powers $x^iW$ through $i=d$. They lift in each coordinate of the length $d$ window by rectifying through $2d$, with each occurrence of $f(x)w$ using the same $w$ in every term. The first coordinate recovers the converse. Moreover all additive quadruples among the multipliers lift to exact equalities among their lifts $\beta$ for large $p$. Every nonzero discrepancy in the finite list has nonzero norm after clearing denominators, excluding only finitely many primes.

## Height from the sumset

Write $(\beta)=\mathfrak n/\mathfrak d$ in coprime integral ideals, $A=\ln N\mathfrak n+\ln N\mathfrak d$ and $`v_\sigma=\ln|\sigma\beta|`$. Denote the absolute logarithmic Weil height by $h(\beta)$, so

~~~math
              2d h(\beta)= A+\sum_\sigma |v_\sigma|.
~~~

Apply [Conlon and Lim, Theorem 1.2](https://arxiv.org/pdf/2508.18586#page=3) to (5). The multipliers generate $K$ because they include $\alpha$. Their common denominator ideal is $\mathfrak d$ because $\alpha$ is a unit. We get

~~~math
 \begin{aligned}
     C(y)&\ge D_j+\ln N\mathfrak d+\sum_\sigma\ln(1+e^{v_\sigma})-o(1)
         \\ &=D_j+d\ln2+\tfrac12 A+\sum_\sigma\ln\cosh(v_\sigma/2)-o(1)
         \\ &\ge D_j+d\ln2+d\ln\cosh(h(\beta))-o(1).
 \end{aligned}                                                       \tag{6}
~~~

The last line uses convexity and the Lipschitz constant one of $\ln\cosh$ on nonnegative arguments. The errors are uniform over the finite list. Discard any $\beta$ violating the limiting bound. For every remaining multiplier in $Y(\Delta)$ we have $d\ln\cosh(h(\beta))\le\Delta$.

## Reciprocal sums

For (2), (6) gives $h(\beta)\le10^{-4}$, since $`\ln\cosh(10^{-4})>10^{-10}`$. Lift an additive quadruple to $`\beta_1+\beta_2=\beta_3+\beta_4`$ and put

~~~math
            z=\beta_1^{-1}+\beta_2^{-1}-\beta_3^{-1}-\beta_4^{-1}.
~~~

The log norm of the denominator ideal of $z$ if nonzero is at most $4\cdot10^{-4}d$, by using the product of the numerator ideals of the four $`\beta_i`$. The fraction of embeddings where $`\big|\ln|\sigma\beta_i|\big|>1/32`$ for some $i$ is at most $256\cdot10^{-4}$, by summing absolute logs. At every other embedding subtract the conjugate of the original equality from $\sigma z$. Since $`|w^{-1}-\overline w|=2\sinh(|\ln|w||)`$, this gives $`|\sigma z|\le8\sinh(1/32)<1/2`$. At the exceptional embeddings use

~~~math
             \ln|\sigma z|\le\ln4+\sum_i |\ln|\sigma\beta_i|| .
~~~

If $z\ne0$, summing these inequalities gives $`\ln|N_{K/\mathbb Q} z|<-d/2`$, contradicting the denominator bound. Thus the reciprocal sums agree. A nonzero common sum now gives equal products and hence identical unordered pairs. Reduction proves (2). The zero sum has at most $`|Y(\Delta)|`$ ordered representations, giving the quadruple bound.

## Multiplicative dependence and the scale

For multiplicatively independent $\alpha,\beta$, [Pontreau, Corollaire I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3) with two coordinates and the transposition gives, on squaring,

~~~math
     d h(\alpha)h(\beta)\ge 4\cdot10^{-42}\rho_d,\qquad
            \rho_d=(\ln(3d))^{-26}.                                  \tag{7}
~~~

Here the joint degree $`[\mathbb Q(\alpha,\beta):\mathbb Q]`$ equals $d$, and $dh(\alpha)=H\le g(j)$. Thus independence requires $`h(\beta)\gg\rho_d/g(j)`$. By the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md), $`\rho_d/g(j)\le\rho_d/H=o(1)`$ as $d\to\infty$. Applying (6) and $\ln\cosh u\gg u^2$ for $0\le u\le1$ rules out independence under (3) with a sufficiently small absolute constant.

If one uses [Shou, Theorem A, preprint of 14 December 2026](https://hexagonmath.org/pdf/2612.01725v1#page=1), the product in (7) is $\gg(\ln\ln d/\ln d)^8$ for sufficiently large joint degree. With this input the same proof allows

~~~math
             \Delta\le\frac{c d}{g(j)^2}
                        \left(\frac{\ln\ln d}{\ln d}\right)^{16}.
~~~

The published bound (7) suffices for all the stated consequences at $`2D_j+\sqrt d`$ and below.

Finally $\alpha$ is primitive modulo $\mu(K)$ in $K^\times$. If $\alpha=\zeta\gamma^m$ in $K$ with $m\ge2$ and $\zeta$ torsion, then $\gamma$ is also a nontorsion unit. The minimizing score multiplied by $j$ is

~~~math
                      2d\ln2+\Phi(1)+\Phi(j).
~~~

Replacing $\alpha$ by $\gamma$ divides all logarithmic radii by $m$, strictly decreasing this score since some radius has nonzero logarithm. Computing the score in the possibly smaller field $\mathbb Q(\gamma)$ also removes repeated embeddings. This contradicts minimality. In the torsion-free quotient $K^\times/\mu(K)$, dependence gives $\beta^m=\alpha^a$ for coprime integers $m\ge1,a$. Bézout's identity makes $\alpha$ an $m$-th power there, so $m=1$. Thus $\beta=\zeta\alpha^a$ in $K$. The middle line of (6) gives $\Phi(a)\le\Delta$, and the last line gives the exponent bound since $`h(\beta)=|a|H/d`$. This proves (4). All eventual assertions hold on the original sequence (1), since any infinite subsequence of violations would admit the same argument.

## Attaining the exponent range

The restriction by $\Phi(a)$ is sharp at the level of limits. Fix a minimizing $\alpha$ with $`B_\alpha=D_j`$ and take the [embedding boxes](abel-averages-of-four-dilates-in-prime-cycles.md#one-family-attaining-all-the-coefficients) in the ring of integers of $K$. All $\zeta\alpha^a$ preserve this lattice under multiplication. For any fixed finite list of these units, reduction is injective on the corresponding sumsets for large $p$ because their differences have norms $O((\ln p)^d)$. The box volume upper bound and the lower bound of Conlon and Lim in $K$ therefore give simultaneously

~~~math
            C(\bar\zeta x^a)\to D_j+d\ln2+\Phi(a)
~~~

along a sequence satisfying (1). The multipliers for distinct pairs $(\zeta,a)$ remain distinct eventually by the same norm argument. These restrictions describe the extra multipliers at a minimum. They leave open whether $g(j)$ stays bounded away from zero.
