# Exterior roots forced at each factor of a rational edge section

Let $F$ be a fixed irreducible integral Laurent polynomial with two-dimensional Newton polygon. A primitive section substitutes $(T^m,T^n)$ for its variables, where $\gcd(m,n)=1$. Near a direction normal to an edge, choose integral unimodular coordinates and, after reversing the tangent coordinate if needed, write the section as

```math
  f(T)=F(T^p,T^q),\qquad
  F(X,Y)=A(X)Y^b+\sum_{j\lt b}A_j(X)Y^j,\qquad R=q/p\longrightarrow\infty.
```

Here $p\ge1$, $q$ is comparable to $\max(|m|,|n|)$, and the coefficient rows are ordinary polynomials after a monomial translation. The case $p=0$ gives a bounded primitive direction. All constants below may depend on the fixed transformed equation. We study irreducible factors at nonzero roots. Two consequences concern arbitrary primitive slopes, including those for which $p$ grows.

* Suppose no edge polynomial has a positive real zero other than possibly $1$, in the primitive edge character. Then only finitely many primitive sections have a Salem factor. The edge polynomials can have exterior nonreal and negative roots.
* On a rational graph $A(X)Y-D(X)=0$, every irreducible factor defining a nontorsion unit must, for large $R$, contain exterior roots above **each** irreducible divisor $E$ of $A$ with $m(E)>0$. Formula (4) gives their weights. This can force several different exterior conjugates even when all the relevant poles are positive real numbers.
* For the reciprocal graph with $A=(2X-1)(X+2)$ and $D=X^2A(1/X)$, every nontorsion factor at every primitive slope has a uniform positive ordinary binary exponent. Both horizontal edges have zeros off the unit circle.

## Removing the exterior roots of the edge polynomial

Put $J_g(t)=\sum_z(\ln|z|-t)_+$ over the nonzero roots of $g$, with multiplicity, for $t\ge0$. For every exterior zero $\lambda$ of $A$ of multiplicity $s$, there are $s$ roots of $f$ near **each** of its $p$ distinct $`p`$th roots. They satisfy

```math
             |z^p-\lambda|\le e^{-cR},\qquad
             \left|\ln|z|-p^{-1}\ln|\lambda|\right|\le C e^{-cR}/p.
```

Indeed choose a fixed neighborhood of $\lambda$ with $|X|\ge\rho>1$, disjoint from the other zeros. Each holomorphic branch $z^p=X$ gives the equation $A(X)+\sum_{j<b} A_j(X)z^{-q(b-j)}=0$. The perturbation is $O(\rho^{-R})$ independently of the branch and $p$. On the circle of radius $e^{-cR}$ around $\lambda$, $|A(X)|\gg e^{-scR}$. Choose $sc<\ln\rho$ and apply Rouché's theorem. The same comparison on the boundary of the fixed neighborhood excludes further roots in it.

Delete these roots for all exterior $\lambda$ and write $J_{\rm rem}$ for the sum on the remaining roots. Then

```math
 J_{\rm rem}(t)\le C(e^{-cqt}+e^{-cR}),\qquad
 J_{\rm rem}(t)=0\quad(t>C/p),\qquad
 \sum_{\rm rem}(\ln^+|z|)^2\le C/q.                                  \tag{1}
```

To prove the first bound, divide the section and its leading row by their common top monomial, including its coefficient. On $|T|=e^t$ the difference is $O(e^{-qt/2})$ for $R$ large, since the $X$-degrees of all rows are bounded. The normalized leading row is a product $U=\prod_j(1-\lambda_jT^{-p})$. For $r=\deg A\ge1$ and $\sigma=1/(2r)$, Hölder's inequality gives $`\int|U|^{-\sigma}\,d\theta/(2\pi)\ll_A1`$: each factor to exponent $-1/2$ has bounded mean, by $|1-s e^{i\phi}|\ge|\sin\phi|$ for all $s\ge0$. At a constant row take $\sigma=1/2$. Jensen's formula and $\ln(1+x)\le x^\sigma/\sigma$ give $J_f(t)\le J_{A(T^p)}(t)+Ce^{-cqt}$. The roots deleted above approximate the terms of $J_{A(T^p)}$ to total error $O(e^{-cR})$, since the positive-part function is 1-Lipschitz. For $|T|^p$ greater than a fixed constant the leading row dominates pointwise, giving the support assertion. Integrate the first estimate up to $C/p$ and use $R e^{-cR}=O(1)$ to prove (1).

Let $P$ define a nontorsion unit, with degree $d$ and logarithmic Mahler measure $H$. If $P$ contains **none** of the deleted roots, it has $H\ge\kappa_F>0$ and $d\ge c_Fq$ for all sufficiently large $R$. Indeed $J_P\le\min(H,J_{\rm rem})$. Integrating as above gives, for $0<H\le1/6$,

```math
  \sum_{P(z)=0}(\ln^+|z|)^2\le (C/q)\{H(1+\ln^+(C/H))+R e^{-cR}\}.
```

The one-sided quadratic inequality $10d\sum(\ln^+|z|)^2\ge(1-3H)_+^2$ and $d=O(q)$ preclude $H\to0$. To get the degree bound, take the highest row nonzero at $\beta=z^p$. The rows are coprime, so this row exists and its index is positive. For each exterior conjugate the row equation gives $`|A_j(z^p)|\,|z|^{q-wp}\le C`$ for $w=\max\deg A_i$ (including the top row). For the other conjugates $|A_j(z^p)|\le C$. Multiply and use the nonzero integer norm of $A_j(z^p)$ to obtain $(q-wp)H\le d\ln C$. Thus the ordinary binary subset sums at all such factors grow at a positive exponential rate uniformly at every width, by the finite-width peak bound. [One-sided quadratic inequality](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Binary peak bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

If the only exterior conjugate is a Salem number, its $`p`$th power is positive real. It cannot lie in a deleted neighborhood when the leading row has no positive real exterior zero. By (1) its log measure then tends to zero, contradicting the positive bound just proved. At a limiting direction exposing a unique vertex the top gap is $\gg\max(|m|,|n|)$ and the same Jensen proof uses the constant block $U=1$, with no deleted roots. Every infinite sequence of primitive directions has a convergent subsequence of unit directions, which proves the first assertion. For example, $(X^2+3X+1)(Y^2+1)-12XY$ has nontempered negative roots on the horizontal edges, allows positive real torus points, and has the stated all-slope conclusion. Its quadratic discriminant in $Y$ is the product of two coprime quadratics with simple roots, so it is absolutely irreducible. [Directional coordinates and the vertex case](../2026-12-09/factors-on-every-primitive-slope-of-a-fixed-tempered-polygon.md#a-shorter-proof-from-the-entire-specialized-polynomial)

## An integer divisibility at the individual marked factor

Now take the rational graph with coprime $A,D\in\mathbb Z[X]$ and no common integer content. There exist fixed positive integers $M,K$, depending only on $A,D$, such that whenever $\beta$ and $D(\beta)/A(\beta)$ are units and $\beta$ is nontorsion, in any common number field $L$ one has

```math
  |N_{L/\mathbb Q} A(\beta)|=|N_{L/\mathbb Q}D(\beta)|
                \quad\text{and}\quad
  |N_{L/\mathbb Q} A(\beta)|\ \mid\ |N_{L/\mathbb Q}(\beta^M-1)|^K.       \tag{2}
```

Take $c\ne0$ in $(A,D)\cap\mathbb Z$ by Bézout. At any prime ideal the two row values have the same nonnegative valuation, at most $v(c)$. For every rational prime $\ell\mid c$ choose a row $B$ nonzero modulo $\ell$. Over $\mathbb F_\ell[X^{\pm1}]$ its reduction divides $(X^M-1)^k$ for suitable common $M,k$: the nonzero roots lie in finite multiplicative groups and their multiplicities are bounded. Lift the congruence and evaluate at the unit $\beta$. With $v$ above $\ell$ this gives $k v(\beta^M-1)\ge\min(v(B(\beta)),v(\ell))\ge v(A(\beta))/v_\ell(c)$. Taking a common $K$ and multiplying ideals proves (2), also when $c$ has no prime divisors.

If $h(\beta)\to0$ for the absolute logarithmic Weil height, every fixed integral irreducible factor $E$ of either row therefore satisfies

```math
                [L:\mathbb Q]^{-1}\ln |N_{L/\mathbb Q} E(\beta)|\to0.     \tag{3}
```

Indeed $E(\beta)$ is a nonzero algebraic integer dividing the row value. The orbit measures of the nontorsion $\beta$ tend to Haar measure on the unit circle by Bilu's theorem and Northcott finiteness. Truncate $\ln|X^M-1|$ from below and subtract $M\ln^+|X|$ to obtain a bounded continuous function on the Riemann sphere. The subtracted term averages to $Mh(\beta)$ for a unit. Letting the truncation descend gives a limsup for the normalized log norm at most $m(X^M-1)=0$, while the norm is a nonzero integer. This proves (3). [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=9)

## How much of each pole a factor contains

In the rational graph section take $\beta=\alpha^p$, $\gamma=\alpha^q=D(\beta)/A(\beta)$, with $\alpha$ a nontorsion unit of degree $d$. In fact $\mathbb Q(\alpha)=\mathbb Q(\beta)$ by $\gcd(p,q)=1$. The norm bound from the first section gives $h(\beta)\ll_F1/R$. Fix an irreducible integral factor $E$ of $A$, with multiplicity $\mu$, in its primitive normalization. Let $n_\lambda$ count conjugates of $\beta$ in a fixed small disk about each distinct exterior zero $\lambda$ of $E$. Then uniformly over all such marked factors as $R\to\infty$,

```math
      \frac{R}{\mu d}\sum_{|\lambda|>1} n_\lambda\ln|\lambda|
                           =m(E)+o_F(1).                               \tag{4}
```

There is also an exact restriction on the power orders. Given $j\ge0$, choose $0\le v<p$ with $qv\equiv j\pmod p$. Then $\alpha^j=\beta^{(j-qv)/p}(D(\beta)/A(\beta))^v$. Since $\beta^{-1}\in\mathbb Z[\beta]$, this gives $A(\beta)^{p-1}\mathbb Z[\alpha]\subseteq\mathbb Z[\beta]\subseteq\mathbb Z[\alpha]$. The index of the smaller power order divides $|N A(\beta)|^{p-1}$ by taking lattice indices. It is supported on the fixed rational primes dividing $c$ in (2), and (2) gives its logarithm as $o(pd)$ when $R\to\infty$.

No conjugate $\beta_i$ approaches any interior zero $u$ of $E$. Otherwise $|\gamma_i|=|\beta_i|^R\to0$ and $D(\beta_i)=\gamma_i A(\beta_i)\to0$, contradicting $D(u)\ne0$. The conjugates are uniformly bounded, as in (1). If $u$ is a zero on the unit circle, a sufficiently small fixed disk about it has $|D/A|>1$, hence every conjugate there has $|\beta_i|>1$. With $s=|\beta_i-u|$, the row identity gives $-\ln s=(R/\mu)\ln|\beta_i|+O(1)\le C R s+C$, so $-\ln s\le C+\ln(2R)$. The proportion with $s<e^{-v}$ is $O(e^{-v}+\delta_R)$, where $\delta_R\ll_F R^{-1/6}\sqrt{\ln(2R)}$ is the angle discrepancy for a nontorsion unit of height $O_F(1/R)$. Indeed their arguments belong to an arc of length $O(e^{-v})$. Integration from $v_0$ to $C+\ln(2R)$ bounds the mean discarded logarithmic tail by $O(e^{-v_0}+\delta_R\ln(2R))$. Thus the log singularities at the unit-circle zeros are uniformly integrable. [Angle discrepancy and its proof](../2026-12-09/factors-on-every-primitive-slope-of-a-fixed-tempered-polygon.md#a-small-height-angular-estimate)

Outside the disks at exterior zeros, the normalized sum of $\ln|E|$ now tends to $m(E)$ by Bilu and truncation. In extending the integrand continuously through the exterior disks, modify it inside their fixed neighborhoods, away from the unit circle. The total proportion in these neighborhoods tends to zero, and annuli away from their centers are free of roots for large $R$ by Rouché. Inside a disk the identity $|D(\beta_i)/A(\beta_i)|=|\beta_i|^R$, coprimality and the multiplicity give $\ln|E(\beta_i)|=-(R/\mu)\ln|\beta_i|+O_F(1)$. Replacing $\ln|\beta_i|$ by $\ln|\lambda|$ costs $O_F(R e^{-cR})$ per term after scaling. The full normalized sum tends to zero by (3), proving (4). The same argument for $\alpha^{-1}$ counts poles in the reversed coordinate system.

For $m(E)>0$, formula (4) forces $n_\lambda\ge1$ for at least one exterior zero of $E$ on every sufficiently large section in this regime. If such an $E$ has no exterior zero, (4) excludes nontorsion unit factors altogether once $R$ is sufficiently large. This can happen for a primitive nonmonic row factor. Distinct irreducible factors of $A$ have disjoint zero sets. For an example with two positive real poles let $A=(X^2-X-1)(X^3-X-1)$ and $D=X^5A(1/X)$. They are coprime, and the rational graph is reciprocal. Each irreducible divisor of $A$ has exactly one exterior root and is monic, so (4) gives $n_\lambda=(1+o(1))d/R$ at **each** of the golden and plastic numbers. A Salem factor cannot contain both. The reversed rows also have two distinct positive-measure factors without unit-circle roots, and the two vertical edge polynomials are binomials with unit-modulus zeros. Together with the vertex argument, this excludes Salem factors at all sufficiently large primitive slopes of this one fixed curve. A single pole can still receive only a small part of the $p$ available roots as $p\to\infty$. The estimates give no absolute gap for factors that meet all required poles in that regime.

At $(p,q)=(3,101)$ exact factorization leaves one degree-112 factor after removing $X-1$, $X+1$ and $X^2+1$. Sturm counts isolate a positive exterior conjugate above each of the two poles. The following PARI/GP calculation uses rational endpoints.

~~~gp
A=(x^2-x-1)*(x^3-x-1); D=polrecip(A);
if(polresultant(A,D)!=100,error("row resultant"));
U=x^101*subst(A,x,x^3)-subst(D,x,x^3);
P=U/(x^4-1);
if(poldegree(P)!=112 || !polisirreducible(P),error("factor"));
if(polsturm(P,1,+oo)!=2,error("positive exterior roots"));
if(polsturm(P,109/100,111/100)!=1 || polsturm(P,116/100,118/100)!=1,error("intervals"));
~~~

## A nontempered reciprocal graph with a gap for every factor

Take $A=(2X-1)(X+2)=2X^2+3X-2$ and $D=X^2A(1/X)=-2X^2+3X+2$. These coprime rows give an absolutely irreducible reciprocal rational graph. At a horizontal edge the possible leading rows, allowing both tangent orientations, are $A,D$ or their reversals, up to sign. Each has a divisor $2X-1$ or $2X+1$ of measure $\ln2$ whose only root lies inside the unit disk. Thus (4) excludes all nontorsion unit factors along any sequence tending to a horizontal normal. Each vertical edge polynomial is a multiple of $Y+1$ and has no exterior zero. A sequence tending to its normal has the positive unit gap from (1), as does any direction exposing a single vertex in the limit. Compactness and the finitely many bounded primitive slopes now give $H(P)\ge\kappa>0$ for every nontorsion unit factor of every primitive section of this graph. Each such unit has a positive binary rate at every width by the peak bound cited above. A nonunit has all $2^j$ binary sums distinct at width $j$, since a difference of two distinct binary words, after removing a power of $T$, has leading and constant coefficients of absolute value one. This last example has corner coefficients of absolute value two. The preceding golden and plastic example has corner coefficients of absolute value one and gives the restriction on exterior conjugates.
