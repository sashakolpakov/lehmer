# Which six-term returns can coexist at one prime?

There is an absolute $`H_0>0`$ such that every nontorsion algebraic unit $`\alpha`$ with $`\log M(\alpha)<H_0`$ admits at most **two** integer polynomial relations of coefficient cost at most six, at all widths combined. Count nonzero relations up to monomial shift and overall sign, and write the coefficient cost as the sum of absolute coefficients after collection. If there are two, both have six distinct coefficients of magnitude one and take the form

```math
 A(T)+\sigma T^mA^*(T),\qquad A(T)=1+cT^a+eT^D,\qquad 0\lt a\lt D\lt m.
```

Here $`A^*(T)=T^D A(1/T)`$ and $`c,e,\sigma`$ are signs. The two lags $`m`$ agree. The two primitive packet degrees $`D/\gcd(a,D)`$ are exactly $`3`$ and $`5`$. Their signed packet ratios agree as rational functions. The larger host equals the smaller multiplied by $`1\pm T^{p_0}+T^{2p_0}`$ for some positive integer $`p_0`$. Thus a single polynomial generates the ideal of all cost-six returns. This extends the two-return bound for signed polynomials at a near-one Salem number to every reciprocal signature and to repeated coefficients. [Salem case](how-many-triple-collisions-a-salem-number-near-one-can-have.md)

Fix $`C,L,\kappa>0`$, let $`n=\lceil C\log p\rceil`$, and take $`x\in\mathbb F_p^\times`$ of order at least $`\kappa n`$. Suppose $`x`$ admits two distinct normalized returns of cost at most six and span at most $`Ln`$ that violate the description above, or three distinct such returns. At every sufficiently large prime the original fair binary sums satisfy

```math
 \log|S_n(x)|\ \ge\ -\log\max_z\Pr\!\left(\sum_{i=0}^{n-1}\xi_i x^i=z\right)
 \ \ge\ c_{C,L,\kappa}n.                                              \tag{1}
```

This includes $`n=\lfloor\log_2p\rfloor`$ after changing the constant, since removing one site costs at most $`\log2`$ in the atom exponent. For example, $`P=T^4-T^3-T^2-T+1`$ gives the four-site returns $`(1-T)P=1-2T+2T^4-T^5`$ and $`(1+T)P=1-2T^2-2T^3+T^5`$. At $`p=1013`$ they occur together at $`x=388`$ of order $`506`$. The same two identities hold at every degree-one reduction of a root of $`P`$. The exponential estimate is asymptotic. A multiplier can have no returns of cost at most six, and a uniform lower bound at all eligible multipliers remains open.

## Separating the lags using the packet measures

Work first at a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ and put $`H=\log M(\alpha)`$. As $`H\to0`$, every relation of coefficient cost at most six has a unique decomposition into two disjoint packets. In the six-site family these are the pair of signed trinomials above, with $`A^*\ne\pm A`$. Write the equation as $`\alpha^m=U(\alpha)/V(\alpha)`$, where $`U=A`$ and $`V=-\sigma A^*`$. In the four-site family of cost six the same equation holds with $`U=1+2sT^D`$, $`V=\pm(2+sT^D)`$, $`s=\pm1`$, and $`m>D`$. All packet degrees satisfy $`D\le35d`$. Neither packet vanishes at $`\alpha`$ since that would give a relation of cost at most three there. For a trinomial let $`\mu=\log M(A)`$ and for a binomial let $`\mu=\log2`$. The prior uniform factor-mass estimates give, over both families,

```math
                        mH/d=\mu+o(1)\qquad(H\to0).                   \tag{2}
```

Indeed the six-site sparse-factor estimate gives $`(m+D)(e^H-1)\gg d`$, hence $`m/D\to\infty`$. The same implication holds for four sites. [Classification of all cost-six relations](../../solved-conjectures/research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md) · [Trinomial factor-mass formula](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-mass-of-each-factor-in-reciprocal-trinomial-pairs.md) · [Binomial mass formula, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/when-a-short-collision-repeats-at-two-strides-of-the-same-power-list.md)

Consider any two such hosts. If $`m_2>m_1`$, the polynomial

```math
             T^{m_2-m_1}U_1 V_2-U_2 V_1
```

vanishes at $`\alpha`$ and has nonzero constant term, at most eighteen terms, and degree at most $`m_2-m_1+70d`$. Dobrowolski's sparse-factor inequality gives

```math
          (m_2-m_1)H/d\ \ge\ \gamma H/(e^H-1)-70H.
```

Consequently distinct lags have packet measures separated by more than $`\gamma/2`$ for sufficiently small $`H`$, uniformly in every parameter. If $`m_2=m_1`$, the same eliminant has degree at most $`70d`$. Unless it vanishes identically, Dobrowolski gives $`e^H-1\ge\gamma/70`$. Thus at equal lags the signed rational functions $`U_1/V_1`$ and $`U_2/V_2`$ agree identically. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

## How many packets can have the same rational function?

For binomials normalize the ratio to value one at zero. It becomes $`(1+2sT^D)/(1+sT^D/2)`$. Its first nonconstant term has degree $`D`$ and coefficient $`3s/2`$. Thus (2), lag separation and this term give at most one four-site return across all widths. Its signed ratio has absolute constant term $`1/2`$, while a trinomial ratio has absolute constant term one.

For a trinomial the normalized ratio is $`R=A/(e A^*)`$. Write $`p_0`$ for the order of $`R-1`$ at zero and $`q`$ for its leading coefficient. Set $`z=T^{p_0}`$. The identity

```math
           R-1=\frac{c(T^a-eT^{D-a})}{1+ecT^{D-a}+eT^D}
```

gives $`p_0=\min(a,D-a)`$. If $`a=D-a`$, the nonreciprocity gives $`e=-1`$, $`q=2c`$, and the packet is uniquely determined. Otherwise $`q=\pm1`$, and $`v=eT^{|D-2a|}`$ gives

```math
 \frac{R-1}{qz}=
 \begin{cases}
 (1-v)/(1+(qz+z^2)v),& a=p_0,
 \\ (1-v)/(1-qz+z^2v),& D-a=p_0.
 \end{cases}
```

Both expressions are injective fractional linear functions of $`v`$ over $`\mathbb Q(T)`$. If the first at $`v`$ equals the second at $`w`$, cross multiplication gives $`(1+z^2)(w-v)=qz(1-vw)`$. Equal exponents in $`v,w`$ give a zero coefficient or a coefficient of absolute value two on the left at its lowest possible order, whereas the right has leading coefficient $`q`$. For different exponents the smaller must be $`p_0`$. If it occurs in $`v`$, then $`v=-qz`$ and substitution gives $`w=-qz^3`$. If it occurs in $`w`$, then $`w=qz`$ and $`v=qz^3`$. The two primitive degrees are therefore $`3`$ and $`5`$. This argument includes all choices of signs. For one fixed packet the signed ratio also determines $`\sigma`$. In the case $`v=-qz,w=-qz^3`$ the larger packet $`1+z^4-qz^5`$ is $`(1-qz+z^2)(1+qz-qz^3)`$. In the case $`w=qz,v=qz^3`$ the larger packet $`1+qz+qz^5`$ is $`(1+qz+z^2)(1-z^2+qz^3)`$. Each multiplier is reciprocal. Equality of the signed ratios and common lag gives the same factorization for the two complete hosts.

## Why a bounded packet and an unbounded packet cannot coexist

Suppose along a sequence $`H\to0`$ we have two different normalized hosts outside the stated exceptional pair. Assign the four-site family primitive degree one. Pass to subsequences so that each primitive degree is bounded or tends to infinity. If both tend to infinity, the two trinomial measures tend to the same two-variable logarithmic Mahler measure $`m(1+X+Y)`$. Indeed the primitive exponent pair $`(a,D)/\gcd(a,D)`$ has no bounded nontrivial character relation, and changing either sign preserves the torus mean. Formula (2) and lag separation force equal lags. The rational-function calculation then forces the same host or primitive degrees three and five. [Boyd–Lawton specialization](https://arxiv.org/abs/2203.12259)

Otherwise we can take the first host to have bounded primitive packet degree. After a subsequence its reduced ratio has the form $`R(T^{g_1})`$ for a fixed rational function $`R=N/B`$, with coprime numerator and denominator and $`0<g_1\le D_1`$. Every signed trinomial $`1+cT^a+eT^D`$ is squarefree. A common zero of the polynomial and its derivative would have $`|T|^{D-a}=a/D<1`$ and $`|T|^a=D/(D-a)>1`$. Its reversal is squarefree as well, and nonreciprocity ensures that the two polynomials are nonproportional. After cancellation the ratio therefore has simple finite nonzero zeros and poles. The binomial ratios have the same property directly. In both cases $`R(U)R(U^{-1})=1`$.

Use torus coordinates for the powers $`g_1,m_1`$ and the finitely many exponents needed by the second host, one coordinate per exponent if necessary. This gives fixed Laurent equations, the first being $`VB(U)-N(U)=0`$. Pass to a subsequence to fix the signs and number of sites of the second host. The following descent puts the common zero on a common hypersurface in a single fixed torus model. If all irreducible components through the point have codimension at least two, the rank-one intersection theorem gives a nonzero character of bounded size taking value one there. Since the one-parameter points have nontorsion parameter, its exponent relation holds on the entire one-parameter subgroup. Restrict both equations to the connected subtorus cut out by the primitive part of the character. The possible branches are finite because the varieties are fixed and the character sizes are bounded. Repeat, reducing dimension at each step, until there is a common hypersurface through the point. Neither equation can vanish identically as its one-parameter section is a nonzero polynomial. On a subsequence there is a single terminal torus and both equations in its coordinates are fixed. [Amoroso, Leroux and Sombra, Theorem 3.1 and Algorithm 4.2](https://www.maia.ub.edu/~sombra/publications/Surdetermine/SparsePolys.pdf#page=11)

Let $`u,v`$ be the exponent vectors of the characters $`U,V`$ restricted to this terminal torus. They are independent over $`\mathbb Q`$. Dependence gives a fixed rational ratio $`m_1/g_1`$, whereas $`m_1/D_1\to\infty`$. The graph $`VB(U)-N(U)`$ remains irreducible under this monomial substitution. Indeed $`Y^k-R(X^k)`$ is irreducible over $`\mathbb C(X)`$ for every $`k\ge1`$ by Eisenstein at a preimage of a simple zero in $`\mathbb C^\times`$. Gauss's lemma gives the Laurent assertion after clearing the denominator. In a basis of the saturated span of $`u,v`$, the adjugate of their rank-two matrix composes the substitution with another monomial substitution to give such a diagonal power map. A factorization would persist under that further substitution. Additional independent Laurent variables preserve irreducibility. Hence the restricted graph divides the entire second host. [Irreducibility under monomial substitutions](../../solved-conjectures/research/lehmer-mahler-measure/two-distinct-rational-graph-witnesses-bound-the-primitive-exponents.md#irreducibility-after-independent-monomial-substitutions)

The graph has a two-dimensional centrally symmetric Newton polygon. Its dimension follows from its nonconstant, nonmonomial ratio. The symmetry follows from simultaneous inversion of both characters, which preserves the irreducible graph since $`R(U)R(U^{-1})=1`$. Thus its polygon has at least four vertices. Group the second host's monomials by coset of the saturated span of $`u,v`$. In each nonempty coset, the grouped polynomial is divisible by the graph in the Laurent ring, since the graph is supported in the span. Such a multiple has at least four terms. Its Newton polytope is a Minkowski sum with the graph polygon and hence has at least as many vertices as that polygon, by refinement of normal fans. With at most six terms, the second host has just one nonempty coset. Its constant term locates that coset at zero. The original sites stay distinct in the terminal torus because their integer exponents on the one-parameter subgroup are distinct.

In particular the internal exponents $`a_2,D_2`$ of a second trinomial, or $`D_2`$ of a second binomial, belong to $`\mathbb Qu+\mathbb Qv`$ as characters. Each is a fixed rational combination on this subsequence. Evaluating on the cocharacter writes its observed exponent as $`r g_1+s m_1`$ with fixed $`r,s`$. The internal exponents are at most $`35d`$, as is $`g_1`$, whereas (2) gives $`m_1/d\to\infty`$. Here $`\mu_1`$ is a fixed positive number since the first primitive packet is fixed and nonreciprocal. It follows that all these $`s`$ coefficients vanish. In particular the second primitive degree is bounded too.

The same coset argument puts the second lag character in that plane. Write it as $`r_0u+s_0v`$ with rational coefficients. On a finite cover of the two-dimensional torus take $`U=X^k`$ and $`V=Y^k`$, choosing $`k`$ large enough that all the occurring characters become integral. The first graph is now $`Y^k=R(X^k)`$. The internal characters of the second packet are positive powers of $`X`$ alone, since their observed exponents and $`g_1`$ are positive. Let $`S(X)`$ be that packet's signed ratio. Divisibility by the first graph gives $`S(X)=X^{kr_0}Y^{ks_0}`$ in its function field. Raising to $`k`$ yields an identity of rational functions in $`X`$,

```math
                   S(X)^k=X^{k^2r_0}R(X^k)^{ks_0}.
```

Both packet ratios have finite nonzero values at zero, so $`r_0=0`$. At a simple zero of $`R(X^k)`$ in $`\mathbb C^\times`$, the identity gives $`s_0=\mathrm{ord}(S)`$, which belongs to $`\{-1,0,1\}`$. Indeed both trinomials defining the ratio are squarefree by the derivative test above, and the binomial case follows by differentiation. Finally $`m_2=s_0m_1>0`$ gives $`s_0=1`$. Both lags agree. The equal-lag rational-function argument completes the proof. If three distinct normalized hosts existed, every pair would have equal lag and hence the same signed rational function. The classification of that function allows at most two.

The unique lag also provides a simultaneous deletion in any prescribed mask of exponents. Every surviving normalized host contains both $`0`$ and $`m`$. Retain the larger class of $`\lfloor i/m\rfloor\bmod 2`$ in the mask, or all sites if there are no hosts. At least half of the prescribed sites survive, and no translate of a cost-six relation fits inside them. Every pair of different multisets of at most three surviving sites, counted with repetition, therefore gives different sums.

## Divisibility for returns of any fixed cost

The same descent gives a consequence without a small-measure hypothesis. Fix one reduced packet ratio $`R=N/B`$ above and a positive integer $`K`$. There is a constant $`C_{R,K}`$ such that whenever $`m/g>C_{R,K}`$, the polynomial $`F_0=T^m B(T^g)-N(T^g)`$ divides **every** integer Laurent polynomial of coefficient cost at most $`K`$ sharing a nontorsion root with $`F_0`$. Divisibility is in $`\mathbb Q[T^{\pm1}]`$. To prove this, suppose failures occur with $`m/g\to\infty`$. Trim the second polynomial and freeze its ordered nonzero coefficients on a subsequence. Treat its exponents as separate torus coordinates and apply the descent above. The graph characters again have rank two at any fixed terminal node, since a dependence would fix $`m/g`$. The irreducible graph divides the second equation on the terminal torus. Specializing this divisibility on the original one-parameter subgroup gives $`F_0`$ as a divisor of the second polynomial, a contradiction. This last argument applies to arbitrary fixed rational $`R`$ with a simple finite nonzero zero, with $`N,B`$ coprime and $`R`$ nonmonomial.

The consequence extends to packets of arbitrary primitive degree. Fix $`K`$. There exists $`H_K>0`$ such that, at a nontorsion algebraic unit with $`H<H_K`$, every return $`G`$ of cost at most $`K`$ is divisible in the rational Laurent ring by

```math
                F_0=F/\gcd(A,A^*),\qquad F=A+\sigma T^m A^*,
```

for **each** observed cost-six trinomial-pair return. For the doubled-coefficient binomial pair use $`F_0=F`$. Consequently a single return $`G`$ violating this polynomial divisibility, of any fixed coefficient cost, implies (1) at the original prime when both spans are at most $`Ln`$. Its constant can also depend on $`K`$.

If this failed along $`H\to0`$, pass to a subsequence. For bounded primitive degree, freeze the primitive ratio and invoke the fixed-graph result just proved. Reducing its ratio before or after substitution gives the same reduced section up to a scalar because a polynomial Bézout identity for a coprime pair survives substitution. For primitive degree tending to infinity, the entire $`F`$ divides $`G`$ for all sufficiently large terms of the sequence. To see this, apply the same finite descent to $`G`$ and the fixed graph

```math
    Y= -\sigma\frac{1+cU+eV}{e+cV/U+V},\qquad (U,V,Y)=(T^a,T^D,T^m).
```

Freeze the signs on a subsequence. The three terminal characters of $`U,V,Y`$ are independent. Any dependence is a fixed integer relation on $`a,D,m`$. Since $`m/D\to\infty`$ it cannot involve $`m`$, and since $`D/\gcd(a,D)\to\infty`$ it cannot involve $`a,D`$ either. The numerator is smooth on the two-dimensional torus, and the denominator does not vanish identically there on its irreducible zero set. Indeed substituting $`V=-(1+cU)/e`$ in $`e(e+cV/U+V)`$ gives $`-1-c(U+U^{-1})`$. On substituting $`U=X^k,V=Z^k`$ the numerator remains squarefree, since its $`X`$ derivative is nonzero on the torus. It remains coprime to the denominator, since the power map is finite and their common zero set downstairs is finite. Thus the lifted ratio has a simple zero along a divisor, and Eisenstein gives irreducibility of its $`k`$th-root graph. The same adjugate argument as above handles any three independent characters. The original graph consequently divides the equation for $`G`$ on the terminal torus. Specializing along the one-parameter subgroup gives $`F\mid G`$. This proves the claimed uniform divisibility by contradiction.

## Transfer to the original prime

If (1) failed along a sequence, with $`E`$ minus the logarithm of the largest atom, then $`E/n\to0`$. The all-prime inverse bound at the observed atom supplies a common nontorsion unit reducing to $`x`$, with $`H\ll_C E/n`$ and $`d\ll_C E/\log(2+n/E)`$. The cyclotomic alternative forces $`E\gg_C\min(n,\mathrm{ord}_p x)`$ and is excluded by the order hypothesis. Every return tested above then holds at this same unit. Indeed, any nonzero algebraic value would have nonzero integer norm divisible by $`p`$ and of absolute value at most $`\max(6,K)^d\exp(LnH)<p`$, using $`K=6`$ in the two-return test. The characteristic-zero bound now applies to the entire observed family. [Inverse bound and norm separation](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)
