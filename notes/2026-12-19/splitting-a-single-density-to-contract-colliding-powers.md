# Splitting a single density to contract colliding powers

When two conjugates first coincide after powering, we can pass to a unit of smaller degree. We use the product within a fiber when its size equals the least prime divisor of the exponent, and a twist with smaller log measure otherwise. How much can the finite Gram determinant grow?

For a first collision we give a uniform comparison with an additive cost of order $d(1+qH/r)$, where $d$ is the old degree, $H$ the log measure, $q$ the exponent and $r$ the fiber size. The saving uses the determinant of the powered roots, even when its excess is arbitrarily small compared with the original one. The estimate does not count the number of different patterns in the fibers.

## A quantitative comparison

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$. Write $d=\deg P$, $H=\ln M(P)$, and for any monic polynomial $F$ set

~~~math
   E_F(k)=\ln T_F(k)-k\ln M(F),\qquad
   T_F(k)^2=\det\mathop{\mathrm{Gram}}(F,TF,\ldots,T^{k-1}F)
~~~

using coefficient vectors. The excess $E_F$ is nonnegative, nondecreasing and concave in $k$ by Jensen and successive orthogonalization, with $E_F(0)=0$.

Let $q$ be a first collision. This means that raising the roots to $q$ is noninjective and every proper divisor acts injectively. Let $\ell$ be the least prime dividing $q$. Each occupied fiber has the same size $r$ by conjugacy. Write $G$ for the minimal polynomial of $\alpha^q$. Then

~~~math
       2\le r\le\ell,\qquad
       \deg G=d/r,\qquad \ln M(G)=qH/r .
~~~

Indeed any two different roots in one fiber have ratio of exact order $q$, so their position indices modulo $q$ are distinct modulo $\ell$. Log measures follow by summing over conjugates.

Define $\beta$ in one of two ways, with $B$ its minimal polynomial.

* If $r=\ell$, put $a=r$ and take $\beta$ to be the product of the $r$ roots above $\alpha^q$.
* If $r<\ell$, put $a=1$. Write $ur+vq=1$ in integers and let $\beta$ be the $`u`$th power of that product times $(\alpha^q)^v$.

Then $\beta\in\mathbb Q(\alpha^q)$, $\beta=\xi\alpha^a$ with $\xi^q=1$, and

~~~math
      \deg B=d/r,\qquad \ln M(B)=aH/r.
~~~

Indeed the product is a relative norm. In the second case $\beta^q=\alpha^q$. In the first case the $r$ indices in a fiber cover every residue modulo $r$. Thus $\beta^{q/r}=(-1)^{r-1}\alpha^q$ by multiplying those phases. In either case the two fields are equal.

**Theorem.** Put $D=qd/r$. There are absolute constants $C_0,C$ such that for every integer $n\ge C_0D$,

~~~math
 \boxed{\displaystyle
 E_B(n)+\frac{r-1}{4}\,E_G(\lfloor n/q\rfloor)
       \le E_P(n)+C d(1+qH/r).}                                      \tag{1}
~~~

Here $n$ is the same shift count in the two competing determinants. In particular, along any sequence with $D/n\to0$ and $qH/r\to0$, the saving absorbs the entire error. In this regime

~~~math
       E_P(n)-E_B(n)\gg d\min\left\{
          (n/D)^{1/4}\ln^{3/4}(n/D),
          \ (qH/r)^{-1/3}\ln(r/(qH))\right\}.                            \tag{2}
~~~

Both constants and limiting assertions are independent of the orders. This refines the [fixed-order comparison (17)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#measuring-the-cost-of-the-centers) for a single irreducible polynomial and one unit of separation between patterns.

## Splitting the density of a product

Write $U=G(T^q)$, of degree $D$ and log measure $H_U=qH/r$. We first give a construction for any factorization $U=\prod_i V_i$ over the complex numbers. Work on the circle of length one with

~~~math
    V(x)=-\ln|1-e^{2\pi i x}|,\qquad
    \langle f,g\rangle=\int (V*f)g,\qquad
    \|f\|_V^2=\sum_{m\ge1}|\widehat f(m)|^2/m .
~~~

The Fourier multiplier $|\partial|$ has symbol $|m|$. Fold each root into the closed disk by replacing $z$ outside by $1/\bar z$. First contract all folded roots by a common radius less than one and let $\mu_i$ be the sum of their Poisson densities for $V_i$. Write $\mu=\sum_i\mu_i$. Use the corresponding smoothed log symbols $`\ln M(V_i)-V*\mu_i`$ for the excesses in this argument. We remove the contraction at the end.

Take cap $b=n+d$ and $k=b-D$. By the [circle potential (3)–(5)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#a-circle-potential) and the [interval estimate (6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals) for $U$ there are $0\le\nu\le b$ of mass $D$ and a continuous nonnegative function $h$ with

~~~math
 \begin{aligned}
     2|\partial|h&=\mu-\nu,\qquad \bar h=\int h,
     \\ E_U(k)&\le k\bar h+\tfrac12\|\nu\|_V^2\le E_U(k)+D/2,
       & b\bar h&\ll \frac{E_U(k)+D}{\ln(k/D)} .
 \end{aligned}                                                         \tag{3}
~~~

**Splitting lemma.** For every $\varepsilon>0$ there are nonnegative functions $h_i,\nu_i$ such that

~~~math
 2|\partial|h_i=\mu_i-\nu_i,\qquad
           \sum_i h_i=h+\varepsilon,\qquad \sum_i\nu_i=\nu .          \tag{4}
~~~

In particular $\int\nu_i=\deg V_i$. Put $W=\nu/(h+\varepsilon)$. Solve

~~~math
                   (2|\partial|+W)h_i=\mu_i,\qquad \nu_i=W h_i .
~~~

For completeness the quadratic form is coercive on the real Sobolev space $H^{1/2}$ of the circle. Its frequency term controls the mean-zero part and the weighted square controls the constant term, since $W$ is bounded and nonnegative with positive integral. Explicitly for $f=c+f_0$ with $f_0$ mean-zero,

~~~math
        c^2\int W\le 2\int W f^2+2\|W\|_\infty\|f_0\|_2^2 .
~~~

The form therefore defines an equivalent Hilbert norm, giving a unique weak solution by representation of the continuous linear functional $f\mapsto\int f\mu_i$. The equation gives $h_i\in H^1$ by Fourier coefficients. Testing with $\min(h_i,0)$ proves nonnegativity. Indeed the frequency term paired with that test dominates the frequency energy of the test itself. This follows from $(x-y)(x_--y_-)\ge(x_--y_-)^2$ with $x_-=\min(x,0)$ by integrating against the symmetric Poisson kernel, dividing by its semigroup time and passing to zero. The potential term is exactly the weighted square of the test and the right side is nonpositive. Finally $h+\varepsilon$ solves the summed equation, giving (4) by uniqueness.

### Estimates for subproducts

For $A$ a subproduct of the $V_i$ write $\mu_A,\nu_A,h_A$ for the corresponding sums, and $d_A=\deg A$. Then $`V*(\mu_A-\nu_A)=h_A-\bar h_A`$, and

~~~math
 \begin{aligned}
   E_A(n)&\ge \tfrac12\|\nu_A\|_V^2-d_A\bar h_A-d_A/2
                                           &&(d_A=d),
   \\ E_A(m)&\le \tfrac12\|\nu_A\|_V^2+m\bar h_A &&(m\ge1).
 \end{aligned}                                                         \tag{5}
~~~

Indeed $\nu_A$ is admissible for the [variational lower bound](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) since it has mass $d_A$ and is bounded by $b=n+d_A$ in the first line. Its objective is $`\langle\mu_A,\nu_A\rangle-\|\nu_A\|_V^2/2`$, giving the stated estimate by $h_A\ge0$. For the second line the log symbol has majorant $`\ln M(A)+\bar h_A-V*\nu_A`$. Use the finite strong Szegő upper bound as in the circle potential proof.

For distinct factors replacing both inputs of the pairing by the bounded densities gives

~~~math
 \langle\nu_i,\nu_j\rangle
 \le \langle\mu_i,\mu_j\rangle+d_j\bar h_i+d_i\bar h_j,
                    \qquad d_i=\deg V_i.                              \tag{6}
~~~

Use the potential identity and nonnegativity twice. For disjoint root sets, as the contraction tends to one the first pairing on the right has limit at most

~~~math
       d_i H_j+d_j H_i-\ln|\mathop{\mathrm{Res}}(V_i,V_j)|,
                           \qquad H_i=\ln M(V_i).                    \tag{7}
~~~

Indeed for folded points $x,y$ of roots $z,w$ the limiting kernel is $-\ln|1-x\bar y|$, and $|z-w|\le\max(1,|z|)\max(1,|w|)|1-x\bar y|$. This follows by squaring when both roots are on the same side of the circle, with equality across the circle. The kernel is finite for distinct roots.

## Charging the powered polynomial once

Fix a primitive $`q`$th root $\zeta$. At each root $z$ of $U$ form the set of positions
$`A_z=\{i\bmod q:P(\zeta^i z)=0\}`$, of size $r$. Factor $U$ into the polynomials $V_A$ on the roots with a common set $A_z=A$. These monic polynomials lie in $\mathbb Q(\zeta)[T]$ by invariance, have algebraic integer coefficients and are pairwise coprime. Each embedding of the cyclotomic field permutes the factors. Use (4) on the resulting family in each embedding, keeping the original labels on the factors.

Choose an integer $c$ congruent to $r(r-1)/2$ modulo $r$ when $a=r$, and take $c=0$ when $a=1$. Associate to $A$ the set

~~~math
 C_A=
 \begin{cases}
   \{l\bmod q:r l=\sum_{i\in A}i-c\bmod q\},&a=r,
   \\ \{u\sum_{i\in A}i\bmod q\},&a=1.
 \end{cases}
~~~

In both cases its size is $a$. For each $l\bmod q$, the product of the $V_A$ with $l\in A$ is the monic rotation of $P$ with roots $\zeta^{-l}z$ for roots $z$ of $P$. The product over $l\in C_A$ is a rotation of $B(T^a)$. In fact the latter condition says that $\zeta^l z$, raised to $a$, equals $\zeta^{-c}$ times the value of $\beta$ from the fiber of $z$. These $a$ solutions in each fiber account for every root. These descriptions persist under each embedding by extending it to the roots of unity used in the rotations. Rotating preserves all the smoothed excesses.

Apply the first line of (5) to the first products. Subtract $1/a$ times the second line at $m=an$ for the second products, then average over $l$. In each embedding the result bounds the difference of the two smoothed excesses, with the second divided by $a$, from below by

~~~math
     \frac1{2q}\sum_{A,A'} b_{AA'}\langle\nu_A,\nu_{A'}\rangle
       -\frac{dr+na}{q}(\bar h+\varepsilon)-d/2,
 \qquad b_{AA'}=|A\cap A'|-|C_A\cap C_{A'}|/a .                         \tag{8}
~~~

The symbols $\nu_A$ now index single factors $V_A$. The error uses (4), since each label enters the two sums $r$ and $a$ times respectively. The diagonal coefficient is $r-1$, and every other coefficient lies between $-1$ and $r-1$ because distinct sets intersect in at most $r-1$ positions.

Write $b_{AA'}=(r-1)-e_{AA'}$. The constant term in (8) contributes $`(r-1)\|\nu\|_V^2/(2q)`$. The coefficients $e_{AA'}$ are zero on the diagonal and lie in $[0,r]$. Thus we can apply (6) and (7) to the subtracted term. Average over embeddings first. For each fixed pair the resultant has nonnegative average log modulus by the algebraic integer norm, and the coefficient $e_{AA'}$ stays fixed. The other costs sum using $\sum d_A=D$, $\sum H_A=H_U$ and (4). Including the factor $1/(2q)$, their total is at most

~~~math
          \frac{rD}{q}(H_U+\bar h+\varepsilon)
                         =d(H_U+\bar h+\varepsilon)
~~~

up to an error tending to zero as the contraction tends to one. This limit is taken at each fixed polynomial and exponent, with no uniform rate needed.

By (3), $`\|\nu\|_V^2/2\ge E_U(k)-k\bar h`$. Since $d=rD/q$ and $a\le r$, the combined cost of all the means in (8) and these comparisons is $O((r/q)b(\bar h+\varepsilon))$. Let $\varepsilon$ tend to zero and remove the contraction. The finite determinants converge by uniform convergence of the squared moduli. The orthogonal residue classes give $E_{B(T^a)}(an)=aE_B(n)$ exactly at the limit. We obtain

~~~math
     E_P(n)-E_B(n)\ge \frac{r-1}{q}E_U(k)
       -O\left(\frac{r}{q}\frac{E_U(k)+D}{\ln(k/D)}
                      +d(1+H_U)\right).
~~~

Choose $C_0$ sufficiently large to retain at least half the main term. The residue classes give $E_U(k)\ge qE_G(\lfloor k/q\rfloor)$. Since $k\ge n-D$ and $D\ge q$, concavity gives $E_G(\lfloor k/q\rfloor)\ge E_G(\lfloor n/q\rfloor)/2$. This proves (1). More precisely, the same argument gives the coefficient $(r-1)(1-O(1/\ln(n/D)))$ as $n/D\to\infty$. Indeed the ratio of the two rounded shift counts is at least $1-O(D/n)$ since $D\ge q$.

Finally put $e=d/r$, $`h_*=qH/r`$, and $R=n/D$. Apply the [fourth-root bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) to $G$ at

~~~math
        m=\left\lfloor e\min\{R,\delta h_*^{-4/3}\ln(1/h_*)\}\right\rfloor
~~~

with a sufficiently small absolute $\delta>0$. As $R\to\infty$ and $`h_*\to0`$, the terms $`e+mh_*`$ can be absorbed in the lower bound $c e(m/e)^{1/4}\ln^{3/4}(m/e)$, since $x^{3/4}/\ln^{3/4}x$ is eventually increasing. Thus $E_G(\lfloor n/q\rfloor)\ge E_G(m)$ is at least a constant times $e$ times the minimum in (2). Multiplying by $r-1\ge r/2$ absorbs the additive error of (1), proving (2).
