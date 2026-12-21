# The nearly preserving multipliers at minimum additive doubling

For a nonempty $`W\subset\mathbb F_p`$ and a nonzero slope $y$ write

~~~math
       I(y)=\max_b\frac{|W\cap(yW+b)|}{|W|},\qquad
       \delta(y)=1-I(y),\qquad \ell_p=\ln\frac{|W+W|}{|W|}.
~~~

The loss $\delta$ is unchanged by inversion and satisfies $\delta(yz)\le\delta(y)+\delta(z)$. Compose the two best affine maps and use the triangle inequality for symmetric difference.

We prove two restrictions. Without any optimality assumption, two multiplicatively independent directions require large doubling. Near the [minimum at one almost invariant set](additive-doubling-and-one-almost-invariant-set.md#the-finite-question), an entire range of nearly preserving slopes consists of powers of the prescribed slope up to roots of unity. We count how many powers occur and estimate their overlap errors.

## A bound for two independent directions

Consider sequences with $`|W|,p/|W|\to\infty`$ and $`\ell_p\to\ell<\infty`$. Suppose $x,y$ have no persistent multiplicative relation, in the sense that for each fixed integer pair $(a,b)\ne(0,0)$ we have $x^a y^b\ne1$ eventually. Put $`\delta_x=\limsup\delta(x)`$ and similarly for $y$. If both are at most $1/2$, then for some integer $1\le D\le\ell/\ln2$,

~~~math
   \boxed{\displaystyle
       (\ell+\ln2)^2\delta_x\delta_y
                \ge \frac{10^{-42} D}{4(\ln(3D))^{26}} .}           \tag{1}
~~~

In particular the right side is bounded below by an absolute positive constant. Losses at most $1/m$ in two such directions force $\ell\gg m$.

For example, for each sufficiently large $m$ and all sufficiently large primes depending on $m$, take $`|W|=\lfloor\sqrt p\rfloor`$. Suppose both losses are at most $1/m$ and $x^a y^b\ne1$ whenever $`0<|a|+|b|\le\ln p`$. Then $`|W+W|\ge e^{c m}|W|`$ for an absolute $c>0$. Otherwise at some fixed large $m$ a sequence of violations with $p\to\infty$ has a subsequence with $`\ell_p`$ converging below the bound forced by (1), taking $c$ small enough.

### Simultaneous lifting with arbitrary rank

Take any fixed finite list $`y_i`$ of slopes with positive lower limits of $`I(y_i)`$. We work on a subsequence. For each slope choose $U\subset W$ with $`y_i U+b\subset W`$ and $`|U|=I(y_i)|W|`$. As in the [overlap estimate (4)](additive-doubling-and-one-almost-invariant-set.md#a-pointwise-overlap-estimate-at-every-fixed-lag),

~~~math
           |W+y_i W|\le |W-W|\,|W+W|/|U|=O(|W|).
~~~

Apply the [bounded polynomial construction](abel-averages-of-four-dilates-in-prime-cycles.md#a-bounded-polynomial-from-a-progression) separately to each $`y_i`$, passing to fixed irreducible polynomials vanishing at these slopes. This step needs no order condition. For bounded orders we may also use cyclotomic polynomials. In a common splitting field choose a prime above each $p$. Some root $`\beta_i`$ of the corresponding polynomial reduces to $`y_i`$ at this prime, after excluding finitely many denominators. Pass to fixed choices of roots for the whole list. Write $`F=\mathbb Q(\beta_1,\ldots,\beta_t)`$ and $`D=[F:\mathbb Q]`$.

For every fixed finite list of Laurent monomials $z$ in the slopes, the sets $zW$ admit simultaneous rectification. Indeed $`|W-y_i W|=O(|W|)`$ by inserting $-W$ in Ruzsa's triangle inequality. Use inverses by scaling and then products by repeated insertion of intermediate dilates to get $`|W-zW|=O(|W|)`$. Together with $`|W+W|=O(|W|)`$ this bounds all pairwise sums, so the union of the dilates and zero has bounded doubling. The [small character step](abel-averages-of-four-dilates-in-prime-cycles.md#rectifying-several-powers-at-once) therefore gives one nonzero dilation with centered representatives of size $o(p)$ throughout that union.

Here is the resulting simultaneous lift. Choose a rational basis $`\lambda_1=1,\ldots,\lambda_D`$ of $F$ made of monomials in the $`\beta_i`$. Include their reductions, and their products with each requested monomial, in the preceding rectification. Map $w\in W$ to the column of centered representatives of the dilated $`\bar\lambda_i w`$, where bars mean reduction. The action of any requested monomial $\gamma$ in the $`\beta_i`$ is the rational matrix with row $i$ given by the coordinates of $`\lambda_i\gamma`$. Indeed the relations hold modulo $p$, hence exactly on these representatives after clearing fixed denominators. These matrices give the rational column space the structure of an $F$-vector space of dimension one. Identify it with $F$. The first coordinate recovers each original equality modulo $p$ on reversing the dilation. This preserves the cardinalities of all requested sums on all subsets, since fixed sums of the representatives have size $o(p)$ in each coordinate.

### The joint inequality

Define for nonzero $\gamma\in F$

~~~math
     f_F(\gamma)=\ln N_F\mathfrak d_F(\gamma)
                  +\sum_{\sigma:F\hookrightarrow\mathbb C}
                              \ln(1+|\sigma\gamma|),
~~~

using the denominator ideal and its absolute norm. For each fixed integer vector $a$ put $`z=\prod_i y_i^{a_i}`$ and $`\gamma=\prod_i\beta_i^{a_i}`$. We claim, on this same subsequence,

~~~math
   \boxed{\displaystyle
                \limsup I(z)\le \exp(\ell-f_F(\gamma)).}              \tag{2}
~~~

If the upper limit is positive, realize it on a further subsequence. Lift $U\subset W$ of size $`I(z)|W|`$ with $zU+b\subset W$ as above, including the original slopes and $z$ in the requested list. The lift $V$ has $`|V+\beta_i V|=O(|V|)`$ for each $i$, and $`|V+\gamma V|\le |W+W|`$. There is a primitive element $\theta$ of $F$ which is an integer linear combination of the $`\beta_i`$, since distinct embeddings impose only finitely many forbidden proper linear subspaces. Then $`|V+\theta V|=O(|V|)`$. Indeed $`|V+V|`$ is bounded by $`|W+W|`$ and $`|V-\beta_i V|=O(|V|)`$ by the triangle inequality. Apply the [minimal growth bound (6)](the-index-of-a-powered-order-in-ordinary-binary-sums.md#repeated-generating-lists-in-a-finite-abelian-group) to sums of a fixed number of copies of the union of $V$ and the $`\pm\beta_i V`$, with base $V$. The [cyclic carry lemma](cyclic-carry-for-a-dilate-in-a-proper-subfield.md) for $F=\mathbb Q(\theta)$ gives (2), retaining all $D$ embeddings even when $\gamma$ generates a proper subfield.

Taking $z=1$ gives $D\ln2\le\ell$. Also $`f_F(\gamma)\ge D h(\gamma)`$ for the absolute logarithmic Weil height $h$. If $`\delta_i=\limsup\delta(y_i)\le1/2`$, a positive integer $s$ with $`s\delta_i\le1/2`$ has $`\liminf I(y_i^s)\ge1/2`$. Thus $`sD h(\beta_i)\le\ell+\ln2`$. Taking $`s=\lfloor1/(2\delta_i)\rfloor`$ or arbitrarily large $s$ for $`\delta_i=0`$ gives

~~~math
                  D h(\beta_i)\le 4\delta_i(\ell+\ln2).               \tag{3}
~~~

For the pair in (1), use just those two slopes. The lifts are multiplicatively independent by reduction of any fixed relation. [Pontreau, Corollaire I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3), in dimension two with the transposition and then squared, gives

~~~math
        D h(\beta_1)h(\beta_2)\ge4\cdot10^{-42}(\ln(3D))^{-26}.
~~~

Together with (3) this proves (1).

For later use, we can put **all** slopes with $I(y)\ge1/2$ on the list simultaneously. Otherwise their number could tend to infinity on a subsequence. For any fixed number selected on it, the degree and height bounds just proved imply a uniform finite set of possible lifts, depending only on $\ell$. Indeed bounded degree and height bound the coefficients of the primitive minimal polynomials by expansion in the roots. Distinct slopes require distinct lifts. Choosing more than this finite number is impossible. We can therefore fix the length and the lifts of the entire list on a further subsequence.

## At the minimum for one nearly preserving slope

Fix a large integer $m$ before taking the prime limit. Use $`|W|=\lfloor\sqrt p\rfloor`$, $`\mathop{\mathrm{ord}}_p(x)>\sqrt p`$ and $`|W\cap xW|\ge(1-1/m)|W|`$. Let $`k_m`$ be the lower limit of the minimum log doubling cost from the [one-set problem](additive-doubling-and-one-almost-invariant-set.md#the-finite-question). We allow any sequence with

~~~math
                        \ell_p\to\ell\le k_m+C
~~~

for a fixed $C\ge0$. Constants below may depend on $C$. On a further subsequence of every subsequence lift the full list with $I(y)\ge1/2$, including $x$. Write $\alpha$ for the lift of $x$, $K=\mathbb Q(\alpha)$, $`d=[K:\mathbb Q]`$ and $H=d h(\alpha)$. Then $\alpha$ is nontorsion because the order of $x$ tends to infinity. Put

~~~math
  f(v)=vH+\sum_{\sigma:K\hookrightarrow\mathbb C}
                     \ln(1+e^{-v\left|\ln|\sigma\alpha|\right|}),\qquad
  L=f(m)-d\ln2,\qquad \lambda_m=(\ln\ln m/\ln m)^3 .
~~~

For each integer $v\ge0$, $`f_K(\alpha^v)=f(v)`$. We will prove

~~~math
       F=K,\qquad \alpha\text{ is a unit primitive modulo }\mu(K),
       \qquad L\gg m\lambda_m^2,                                    \tag{4}
~~~

where $\mu(K)$ denotes the roots of unity in $K$. Moreover for every $1\le a\le m$,

~~~math
   \boxed{\displaystyle
       (1-O_C(1/L))\frac{a}{m}
          \le \liminf\delta(x^a)
          \le \limsup\delta(x^a)\le\frac{a}{m}.}                    \tag{5}
~~~

The same bounds hold with zero translation imposed. In particular the orbit overlaps are almost linear in the lag, even at short lags.

### Saturation at the last step

Let $`b_m`$ be the least $f(m)$ over nontorsion units. By the [comparison of the costs and its refinement (10)](additive-doubling-and-one-almost-invariant-set.md#matching-the-cost-up-to-an-absolute-constant),

~~~math
   k_m=b_m+O(\ln m),\qquad
   m\lambda_m\ll k_m\le b_m+\ln10,\qquad
   b_m\le m\ln(4/3)+3\ln2.
~~~

By (2) and $I(x^{m-1})\ge1/m$,

~~~math
                   \ell+\ln m\ge [F:K]f(m-1).
~~~

In particular $`H\le(\ell+\ln m)/(m-1)<1/2`$ for large $m$. Thus $\alpha$ is a unit, since a nonunit would have log measure at least $\ln2$. As $`f(m-1)\ge f(m)-H\ge b_m-1/2`$, the displayed bounds force $F=K$.

We have $d\ln2\le\ell$, $mH\le f(m)\le\ell+\ln m+1/2$ and $`H\gg\lambda_m`$ by the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md), since $`d<m`$ eventually. For a unit, $`L=\sum_\sigma\ln\cosh(m\ln|\sigma\alpha|/2)`$. Using $\ln\cosh u\ge u^2/(2(1+u))$ for $u\ge0$ and Cauchy's inequality gives

~~~math
                  L\ge\frac{m^2 H^2}{2(d+mH)}\gg m\lambda_m^2 .
~~~

If $\alpha=\zeta\theta^q$ with $\zeta\in\mu(K)$, $\theta\in K$ and $q\ge2$, then $\theta$ is a nontorsion unit. Its score at $m$, even counting all embeddings of $K$, is at most $d\ln2+L/2$ by convexity of $\ln\cosh$. Its own field only removes repeated positive terms. This contradicts $`f(m)\le b_m+O_C(\ln m)`$ and proves (4).

For this particular $\alpha$, (10) of the same comparison gives

~~~math
      \ell\le f(m)-\ln(1+L)+\ln10+C,\qquad
              \eta=\frac{10e^C}{1+L}.
~~~

Thus by (2) any product of listed slopes lifting to $\zeta\alpha^{\pm m}$ has upper limiting overlap at most $\eta$. This applies also with any larger absolute exponent, since $f$ increases for units and inversion preserves the score.

Suppose a listed slope $y$ lifts to $\zeta\alpha^a$ with $1\le a\le m$, and write $m=qa+s$, $`0\le s<a`$. Then

~~~math
       1-\eta\le\liminf\delta(y^q x^s)
                   \le q\liminf\delta(y)+s/m .
~~~

Here the second inequality uses the pointwise upper bound $\delta(y^q x^s)\le q\delta(y)+s/m$. Since $qa\ge m/2$ we get $\liminf\delta(y)\ge(1-2\eta)a/m$. Negative exponents follow by inversion. This argument applies to $y=x^a$ whether or not it is listed, using the product $x^m$. The upper bound follows directly by iterating the prescribed untranslated overlap. This proves (5).

### Lengths of the consecutive runs

For the untranslated action, remove the possible zero from $W$ and split the rest into maximal consecutive runs under $w\mapsto xw$, of lengths $`n_i`$. No nonzero orbit is contained in $W$ since the order exceeds $`|W|`$. We get

~~~math
    \limsup\frac{\sum_i|n_i-m|}{|W|}\le2\eta,\qquad
    \limsup\frac{\sum_i(n_i-m-s)_+}{|W|}
                   \le\eta e^{-s L/m}\qquad(s=0,1,\ldots).
~~~

Indeed the sum of positive parts counts starting points whose next $m+s$ steps all lie in the same run. It is at most $`I(x^{m+s})|W|`$. Apply (2) and $f(m+s)\ge f(m)+sL/m$ by convexity. The number of runs is $`|W\setminus xW|\le |W|/m`$, so the sum of the deficits below $m$ exceeds the sum of the surpluses by at most one.

There is also a subset whose two endpoint copies generate a fixed fraction of the entire sumset. Put $s=\lceil m/(1+2L)\rceil$, $v=m-s$ and

~~~math
           U=\{w\in W:x^i w\in W\text{ for }0\le i\le v\}.
~~~

By the run count, $`|U|\ge(s/m)|W|`$. The reverse bound $`|U|\ll_C |W|/(1+L)`$ follows in the limit from (2), since $f(m)-f(v)\le s f'(m)\le1+H$ by the [derivative estimate (11)](additive-doubling-and-one-almost-invariant-set.md#matching-the-cost-up-to-an-absolute-constant). Applying cyclic carry to this same $U$ as in (2) gives

~~~math
          \liminf\frac{|U+x^v U|}{|W+W|}
                 \ge\frac{s}{m}e^{f(v)-\ell}
                 \ge \frac{e^{-3/2-C}}{20}.
~~~

Each pair of summands comes from two trajectories surviving the entire interval of $v$ steps, allowing also the constant trajectory at zero.

## Counting the slopes up to torsion

For an integer $r\ge1$ in the range

~~~math
   r\le c_C\min\left\{m\lambda_m^2,\quad
                   \frac{d}{(\ln(3d))^{26}}
                            \left(\frac{m}{k_m}\right)^2\right\},     \tag{6}
~~~

with $`c_C>0`$ sufficiently small, every slope with $\delta(y)\le r/m$ eventually has the form

~~~math
              \boxed{\displaystyle y=\bar\zeta x^a,\qquad
                          \zeta\in\mu(K),\quad |a|\le r .}           \tag{7}
~~~

The bar denotes reduction at the same prime as for $\alpha$. Every element of $\mu(K)$ is a fixed rational polynomial in $\alpha$, so its reduction belongs to $`\mathbb F_p`$ for large $p$. This assertion is on the lifted subsequence with degree $d$. For ranges valid at every possible lift it holds eventually on the original sequence with the choice of lift allowed to vary.

Indeed, by (3), $d h(\beta)\le4r(\ell+\ln2)/m$ for the lift of such a slope, taking a further subsequence of occurrences if necessary. Since $`d h(\alpha)=H\ll k_m/m`$, the second bound in (6) excludes multiplicative independence by Pontreau. Primitivity in (4) implies $\beta=\zeta\alpha^a$ for an integer $a$. To see this, in the torsion-free quotient $K^\times/\mu(K)$ write $\beta^q=\alpha^a$ with $q\ge1$ and coprime exponents. Bézout makes $\alpha$ a $q$-th power there, so $q=1$. Now $`|a|\ge m`$ is excluded by the overlap bound $\eta$. For $`0<|a|<m`$ we proved $`r\ge(1-2\eta)|a|`$, forcing $`|a|\le r`$ because (6) ensures $`2\eta(r+1)<1`$.

Consequently a list of such slopes whose pairwise ratios have orders tending to infinity has at most $2r+1$ entries. This is attained by $x^{-r},\ldots,1,\ldots,x^r$ on the very same sequence. Equal exponents in (7) would give a ratio of order bounded by $`|\mu(K)|`$, whereas distinct fixed powers of $x$ have ratios of unbounded order. In fact requiring just that every such ratio have order above $2m^2$ suffices eventually. Indeed $`w=|\mu(K)|`$ has $\varphi(w)\le d$ and $w\le2\varphi(w)^2$ by the prime factor formula, so $`w\le2d^2<2m^2`$.

## Ranges under failure of uniform growth

If uniform exponential binary growth fails, then $`k_m/m\to0`$. The range in (6) contains, for every sufficiently large $m$, all positive integers through

~~~math
           \exp\!\left(c\left(\frac m{k_m}\right)^{1/3}
                             \ln\frac m{k_m}\right)                  \tag{8}
~~~

for a sufficiently small absolute $`c>0`$. Indeed $`H\ll k_m/m\to0`$ forces $d\to\infty$. Writing $`A=m/k_m`$, the degree bound $H\gg(\ln\ln d/\ln d)^3$ gives $\ln d\gg A^{1/3}\ln A$, first using $\ln d\gg A^{1/3}$ in the logarithm. Both terms in (6) are at least $\sqrt d$ eventually since $`d<m`$.

Along arbitrarily large powers of two $m$, (6) even includes all integers through

~~~math
                     \frac{m}{(\ln m)^{27}(\ln\ln m)^2}.             \tag{9}
~~~

To see this, write $`a_m=b_m/m`$. This sequence decreases to zero under failure, by the formula for the unit score and the comparison with $`k_m`$. For each even $m$ take any possible lift in (4). Testing that unit at $m/2$ gives

~~~math
    0\le a_{m/2}-a_m
          \le \frac{2d\ln2+O_C(\ln m)}m ,
~~~

since $`f(m)\le b_m+O_C(\ln m)`$ and $f(m/2)\le mH/2+d\ln2$. Consequently

~~~math
       0\le a_m^{-1}-a_{m/2}^{-1}
              \ll_C \frac{d m}{b_m^2}+\frac{m\ln m}{b_m^2}.
~~~

The second term is summable at dyadic $m$ by $`b_m\gg m\lambda_m`$. The left side has divergent sum, even if at every $m$ we take the smallest possible $d$ on the right. Hence $`d m/b_m^2`$ divided by $1/(\ln m(\ln\ln m)^2)$ is unbounded along powers of two, as this benchmark is summable. Since $`k_m\sim b_m`$ and $`d<m`$, this gives (9) from (6). All ranges vary with $m$ only after the prime limit at each fixed $m$.

Using [Shou, Theorem A, preprint of 14 December 2026](https://hexagonmath.org/pdf/2612.01725v1#page=1) in place of Pontreau for large joint degrees improves the factor $(\ln(3d))^{-26}$ in (6) to $(\ln\ln d/\ln d)^8$, with a different absolute constant in the product bound. Under that input (9) becomes $m(\ln\ln m)^6/(\ln m)^9$. Indeed $d\to\infty$ and $`d<m`$ give $\ln\ln d/\ln d\ge \ln\ln m/\ln m$, and the same dyadic comparison applies.

The two-direction bound (1) is linear in the requested length for comparable losses. The power restriction explains why that bound alone leaves the one-direction problem open.
