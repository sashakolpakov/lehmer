# A central ellipsoid of binary differences by opposite Fourier slices

## Pointwise filling in the binary sumset

Let $Q$ be monic integral of degree $k$ and unit constant term. Write $`v_i`$ for the first $k$ power coordinates of the remainder of $X^i$ modulo $Q$, starting at $i=0$. At width $n$ put

~~~math
    V=(v_0,\ldots,v_{n-1}),\quad G=VV^{\mathsf T},\quad
    B=V\{0,1\}^n,\qquad \mu=\tfrac12\sum_{i=0}^{n-1}v_i .
~~~

Use $`\|u\|_G=\|G^{-1/2}u\|_2`$. For $j\ge k$ let $`T_j`$ be the lattice of integer relations on the first $j$ columns, of rank $j-k$. Its determinant means covolume, and its dual is taken in its real span.

**Theorem.** Suppose $`k<m<n`$ and

~~~math
 \begin{aligned}
   \det U&\ge e^{-\lambda r}
       &&\text{for each rank-}r\text{ sublattice }U\subseteq T_m^\vee,
   \\ \ln(\det T_{m+1}/\det T_m)&\le\lambda .
 \end{aligned}                                                       \tag{1}
~~~

There are absolute constants $C,c>0$ such that for $n$ sufficiently large,

~~~math
        n\ge C m\ln n,\qquad 0<\lambda\le c/\ln n
~~~

imply both inclusions

~~~math
 \boxed{\begin{aligned}
      \{u\in\mathbb Z^k:\|u-\mu\|_G\le0.85\}&\subseteq B,
          \\ \{u\in\mathbb Z^k:\|u\|_G\le1/2\}&\subseteq B-B .
 \end{aligned}}                                                       \tag{2}
~~~

In particular, if $k\le1.05\sqrt n$, there is **one integer center** $w$ with

~~~math
 \boxed{\displaystyle
        w+\left(\mathbb Z^k\cap V[-1/(12\sqrt n),1/(12\sqrt n)]^n\right)
                       \subseteq B.}                                 \tag{3}
~~~

Consequently a single translate works simultaneously for every integral point of this small zonotope. The [estimate with prescribed bits](#a-uniform-estimate-with-prescribed-bits) allows an adversarial choice of some digits after fixing the translate. Each inclusion holds before projection to any factor of $Q$ or reduction modulo a prime.

We first give the parity argument needed for (3), then prove (2) by comparing opposite affine sections of the Fourier integral. The important estimate is **relative to the central section itself**. A Gaussian upper bound alone can lose an unbounded factor when compared to that section.

### Locating an integer center

Any $k$ consecutive columns form a unimodular basis since multiplication by $X$ is unimodular. Take the central $k$ columns, with indices in $I$ starting at $\lfloor(n-k)/2\rfloor$. For $i\in I$ we have

~~~math
        v_i^{\mathsf T}G^{-1}v_i\le k/h,\qquad h=\lfloor(n-k)/2\rfloor .
~~~

Indeed $i$ can be placed in each of the $h$ positions in a subinterval of length $h$. Using just that interval increases the inverse Gram matrix in positive semidefinite order. In the shorter interval the leverage score of the column depends only on its position, by the common invertible shift. These $h$ scores sum to $k$ by the trace identity. Average the estimates over the positions.

Choose $I'\subseteq I$ with $`\sum_{i\in I'}v_i\equiv 2\mu\bmod 2\mathbb Z^k`$, using the basis property. For independent fair signs $`\epsilon_i`$,

~~~math
       w=\mu+\tfrac12\sum_{i\in I'}\epsilon_i v_i\in\mathbb Z^k,\qquad
       \mathbb E\|w-\mu\|_G^2\le\frac{k^2}{4h}.
~~~

If $k\le1.05\sqrt n$, some choice gives $`\|w-\mu\|_G\le0.75`$ for large $n$. Since $G^{-1/2}V$ has orthonormal rows, a further displacement in the zonotope in (3) costs at most $1/12$ in this norm. This proves (3) from (2).

## Comparing opposite sections

Put $`D=\mathop{\mathrm{im}}V^{\mathsf T}\subseteq\mathbb R^n`$, let $\Pi$ be the orthogonal projection onto $D$, and write $`T=T_n`$. For $J=1,2$ put

~~~math
   f(y)=\prod_i\cos^J(\pi y_i)\quad (|y_i|\le1/2\ \text{for all }i),
         \qquad f(y)=0\quad\text{otherwise}.
~~~

For $z\in T^\vee\subseteq D^\perp$ write

~~~math
     I_z=\int_D f(z+v)\,dv,\qquad
               e^{-M_z}=\max_{v\in D} f(z+v).
~~~

Here $`M_0=0`$ and $`I_0>0`$. Then

~~~math
                         I_z\le e^{-M_z} I_0 .                         \tag{4}
~~~

Indeed, for $a,b$ in the cube, write $u=(a+b)/2$ and $v=(a-b)/2$. In each coordinate

~~~math
    \cos(\pi a_i)\cos(\pi b_i)
       =\cos^2(\pi u_i)-\sin^2(\pi v_i)
       \le\cos^2(\pi u_i)\cos^2(\pi v_i).
~~~

Take $a\in z+D$ and $b\in -z+D$. Then $u\in D$ and $v\in z+D$, so $`\sqrt{f(a)f(b)}\le e^{-M_z} f(u)`$. This also holds if either argument is outside the cube. The midpoint [Prékopa–Leindler inequality](https://tetali.math.gatech.edu/PUBLIS/PL-Transp-GRST.pdf) on $D$ now gives $`\sqrt{I_z I_{-z}}\le e^{-M_z}I_0`$. Evenness proves (4).

We claim

~~~math
      \sum_{z\in T^\vee} e^{-M_z}\le
       \exp\left(O\big(m e^{-c_1n/m}+n e^{-c_1/\lambda}\big)\right)    \tag{5}
~~~

for some absolute $`c_1>0`$. Under the theorem's assumptions this is $1+o(1)$ on taking $C$ large and $c$ small. Subtracting the term at zero in (5) gives

~~~math
                    \sum_{z\ne0} I_z=o(I_0).                          \tag{6}
~~~

Here and below the implicit constants are uniform for the two choices of $J$.

### The sum of the section maxima

We include details of (5) to explain the use of the **first** power of cosine. The argument adapts the [Gaussian section estimate](../2026-12-21/a-gaussian-upper-bound-on-each-slice-of-the-collision-integral.md#enlarging-the-slices). Write

~~~math
    a=J\pi^2/2,\qquad b=4a/5,\qquad
    P(t)=-J\ln\cos(\pi t)-a t^2\quad (|t|<1/2).
~~~

Then $P$ is nonnegative and increases with $`|t|`$. For $\delta=1/500$, $P(1/2-2\delta)>\ln 2$ even for $J=1$. For each nonzero maximum take a maximizer $`y_z`$ in the open cube, so $`M_z=a\|y_z\|^2+\sum_i P((y_z)_i)`$.

Choose an interval $I$ of length $m$ uniformly among all starting positions. Put $q=n/(10m)$, $`a_i=q`$ on $I$, $`a_i=1`$ elsewhere, and let

~~~math
   B_I(y)=b\sum_i a_i y_i^2,\qquad L_I=\int_D e^{-B_I(v)}\,dv .
~~~

We have $`\mathbb E_I B_I(y)\le b(1+2qm/n)\|y\|^2\le a\|y\|^2`$. Take $\rho$ equal to one on $`|t|<1/2-\delta`$, one half on $`1/2-\delta\le |t|\le1/2+\delta`$ and zero elsewhere. Then

~~~math
   \rho(t+s)\ge e^{-P(t)}\quad(|t|<1/2,\ |s|\le\delta),\qquad
    \sum_{l\in\mathbb Z}\rho(t-l)e^{-b(t-l)^2}
                  \le e^{-b\,\mathop{\mathrm{dist}}(t,\mathbb Z)^2}.
~~~

The last inequality holds because the two lifts in an overlap have weight one half each.

By (1), $`\|\Pi e_i\|^2\le 1-e^{-2\lambda}\le2\lambda`$. Indeed keep an interval of length $m+1$ with the site as endpoint. The leverage there equals $`1-(\det T_m/\det T_{m+1})^2`$, by the Gram determinant lemma and $`\sqrt{\det(V_jV_j^{\mathsf T})}=\det T_j`$ for the first $j$ columns $`V_j`$. This identity follows by projecting the first $k$ coordinate vectors orthogonally off the relations, since they extend an integral relation basis to a unimodular basis. Hence for the Gaussian on $D$ of density $`e^{-B_I}/L_I`$ each coordinate variance is $O(\lambda)$. The probability of $`\|v\|_\infty\le\delta`$ is at least $`1-O(ne^{-c_2/\lambda})`$ by a union bound, where $`c_2>0`$ is absolute. We use this in the range where this error is at most $1/2$.

In the integral on $z+D$, restrict to $`y=y_z+v`$ with $`\|v\|_\infty\le\delta`$. Pairing $v,-v$ cancels the linear term of $`B_I`$ in the geometric mean. Thus

~~~math
  \frac1{L_I}\int_{z+D} e^{-B_I(y)}\prod_{i\notin I}\rho(y_i)\,dy
  \ge \exp\left(-B_I(y_z)-\sum_i P((y_z)_i)-O(ne^{-c_2/\lambda})\right).
~~~

Average over $I$ by Jensen and sum over $z$. It remains to bound the sum of the left sides for each fixed $I$.

### Normalizing before enlarging the interval

Since $T$ is a primitive integer lattice, $(1-\Pi)\mathbb Z^n=T^\vee$. Also $D\cap\mathbb Z^n=V^{\mathsf T}\mathbb Z^k$ since the first $k$ columns of $V$ form the identity. Thus we can periodize over $\mathbb T^k$, with every integer translate used once. The Jacobian cancels against the one in $`L_I`$. The inequality for the periodization of $\rho$ bounds the sum in question by

~~~math
     Z_n\frac{\sqrt{\det G_n}}{(\pi/b)^{k/2}},\qquad
     G_n=\sum_i a_i v_i v_i^{\mathsf T},
~~~

where

~~~math
 Z_n=\int_{\mathbb T^k}
    \prod_{i\in I}\sum_{l\in\mathbb Z}e^{-bq(v_i^{\mathsf T}s-l)^2}
       \prod_{i\notin I}
         e^{-b\,\mathop{\mathrm{dist}}(v_i^{\mathsf T}s,\mathbb Z)^2}\,ds .
~~~

Here the sum over $l$ is inside each factor indexed by $i\in I$.

Start with $I$ and add one neighboring site at a time. Use $`Z_j,G_j`$ for the restricted products and sums at length $j$. At length $m$, Fourier expansion and lattice Poisson summation give

~~~math
  Z_m=(\pi/(bq))^{m/2}\sum_{v\in T_m}e^{-\pi^2\|v\|^2/(bq)},\qquad
  Z_m\frac{\sqrt{\det G_m}}{(\pi/b)^{k/2}}
             =\sum_{u\in T_m^\vee} e^{-bq\|u\|^2}
             \le \exp(O(m e^{-c_3 q})).
~~~

Here $`\sqrt{\det G_m}=q^{k/2}\det T_m`$ by translation of the interval. Apply the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) to $`e^\lambda T_m^\vee`$ using (1).

For the new column $v$ write $`u=v^{\mathsf T}G_j^{-1}v`$. Retaining just the adjacent $m$ columns at weight one gives $u\le e^{2\lambda}-1$ by (1). Hence by the [truncated Gaussian comparison (1), (3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison),

~~~math
       \frac{Z_{j+1}}{Z_j}\le
       \frac{\int_{-1/2}^{1/2}e^{-(b/u+b)t^2}\,dt}
            {\int_{-1/2}^{1/2}e^{-(b/u)t^2}\,dt}
       \le (1+u)^{-1/2}\exp(O(e^{-c_4/\lambda})).
~~~

Indeed the density of the new phase $t$ under the old integrand, multiplied by $e^{bt^2/u}$, is even and convex. Move along $`G_j^{-1}v/u`$ from the kernel of the new phase. For fixed lifts on $I$ one gets a supremum of exponentials of affine functions of $t$, since the quadratic terms cancel. Summation over those lifts and integration on the kernel preserve convexity. This proves the comparison by monotonicity in $`|t|`$. The last bound follows from the tails of the two Gaussian integrals. The factor $(1+u)^{-1/2}$ cancels the determinant change. Multiplying proves (5) in the stated range.

## Fourier inversion and positivity

Let $X$ be the reading of independent fair bits. Use $X$ for $J=1$ and $X-X'$ for $J=2$, with $X'$ an independent copy. The mean $`\mu_J`$ is $\mu$ or zero respectively. Inverting at $u\in\mathbb Z^k$ gives the integral over $\mathbb T^k$ of

~~~math
        e^{-2\pi i\langle s,u-\mu_J\rangle}
                         \prod_i\cos^J(\pi v_i^{\mathsf T}s).
~~~

Its absolute value splits into the sections above by reducing $V^{\mathsf T}s$ into the centered unit cube. The sum of the absolute integrals off the zero section is bounded by $`\sum_{z\ne0}I_z/\sqrt{\det G}`$, by the same tiling as for (5). On the zero section one may use representatives with $V^{\mathsf T}s\in D$ inside the cube, because the integer translation needed is in $D\cap\mathbb Z^n$. Thus its contribution is

~~~math
          \frac{I_0}{\sqrt{\det G}}\,
          \mathbb E\cos(2\pi\langle Y,h\rangle),\qquad
          h=V^{\mathsf T}G^{-1}(u-\mu_J),
~~~

where $Y$ has density $`f/I_0`$ on $D$ and $`\|h\|_2=\|u-\mu_J\|_G`$.

For any unit direction $e$ in $D$, $`|\langle Y,e\rangle|`$ is stochastically dominated by $`|Z|`$ for a centered Gaussian $Z$ of variance $1/(J\pi^2)$. Indeed $`f(y)e^{a\|y\|^2}`$ is even and log-concave by the second derivative of $\ln\cos(\pi t)$. Integrating over $e^\perp\cap D$ with the Gaussian factor on that complement gives an even log-concave density ratio to the one-dimensional Gaussian by Prékopa's theorem. That ratio is nonincreasing in the absolute coordinate.

Use the decreasing minorant of $\cos(2\pi t)$ on $t\ge0$ equal to $-1$ after $1/2$ and equal to the cosine up to $1/2$. Writing $`s=\|h\|_2>0`$, we obtain

~~~math
      \mathbb E\cos(2\pi\langle Y,h\rangle)
          \ge e^{-2s^2/J}-2\Pr(|Z|>1/(2s))>0.07
                           \qquad (s\le0.85).
~~~

For the last inequality use the larger variance $1/\pi^2$ and the Gaussian tail bound $`\Pr(|\pi Z|>t)\le\sqrt{2/\pi}\,e^{-t^2/2}/t`$ at $t=\pi/1.7$. At $s=0$ the expectation is one. The error in (6) is smaller, proving (2), in fact with radius $0.85$ for differences as well.

## A uniform estimate with prescribed bits

There is a more precise pointwise statement. Keep the hypotheses of the theorem and set

~~~math
             \eta=\lambda+m/n,\qquad L_0=I_0/\sqrt{\det G}
                   \quad\text{using }J=1 .
~~~

Prescribe any pattern on any set $F$ of $b$ sites, with $b\eta$ sufficiently small, and let $`\mu_F`$ be the resulting conditional mean of $X$. For the corresponding event $\mathcal E$, uniformly at **every** $u\in\mathbb Z^k$,

~~~math
        \boxed{\displaystyle
        \frac{\Pr(X=u\mid\mathcal E)}{L_0}
             =\exp(-2\|u-\mu_F\|_G^2)+O((1+b)\eta).}                \tag{7}
~~~

The error is additive in units of the central integral. No smallness assumption on $k\lambda$ is required.

For each fixed $`R_0`$, all $u$ with $`\|u-\mu\|_G\le R_0`$ admit every pattern on $`b\le c(R_0)/\sqrt\eta`$ sites. When $b\sqrt\eta=o(1)$ the fraction of binary words in each such fiber having the prescribed bits is $(1+o(1))2^{-b}$, uniformly in the fiber and pattern. Indeed

~~~math
         \|\mu_F-\mu\|_G\le b\sqrt{2\lambda}/2
~~~

by the leverage bound. Apply (7) with and without the prescription and use Bayes' formula. In particular the **same** grid in (3) survives arbitrary prescriptions in this range.

If all the prescribed sites lie in the middle half, the same argument only needs $b\eta$ and $b\sqrt{k/n}$ sufficiently small in terms of $`R_0`$. Indeed their leverages are at most $k/\lfloor n/4\rfloor$ by averaging as in the parity argument. In particular for $k\le1.05\sqrt n$ and $1/\eta=o(n^{1/4})$, **any** prescription of up to $`c(R_0)/\eta`$ such sites works.

There is also a statement for arbitrary sites when $b\eta=o(1)$. Under independent fair prescriptions the mean squared displacement is at most $b\lambda/2$, by expanding the square. Thus all but an $o(1)$ fraction of the patterns have relative counts $(1+o(1))2^{-b}$ simultaneously in all these bounded-radius fibers.

### Estimating the central characteristic function

For $J=1$ first extend $-\ln\cos(\pi t)$ off $[-1/4,1/4]$ by its quadratic Taylor polynomial at each endpoint on the respective side. Denote the result by $\psi$. It is even, twice continuously differentiable, and

~~~math
              \pi^2\le \psi''(t)\le\pi^2+C_1t^2 .
~~~

Let $\widetilde Y$ have density proportional to $e^{-U(y)}$ on $D$, with $`U(y)=\sum_i\psi(y_i)`$. This dominates the original unnormalized integrand, by monotonicity of the original second derivative on $[0,1/2)$. The same Gaussian domination used in the proof of (2) gives

~~~math
  \mathbb E\widetilde Y_i^2\le\|\Pi e_i\|^2/\pi^2,\qquad
  \Pr(\|\widetilde Y\|_\infty>1/4)\ll n e^{-c_5/\lambda}.
~~~

Thus the two normalized laws differ in total variation by $`O(n e^{-c_5/\lambda})`$.

Take any unit direction $e\in D$ and put $W=\langle\widetilde Y,e\rangle$. Integration by parts gives

~~~math
     \mathbb E W\partial_e U=1,\qquad
     \mathbb E(\partial_e U)^2=\mathbb E\partial_{ee}U
             \le \pi^2+C_1\sum_i e_i^2\mathbb E\widetilde Y_i^2
             \le\pi^2+O(\lambda),
~~~

where $`e_i`$ in the sum denotes the $`i`$th coordinate of $e$. Hence $\mathbb E W^2\ge\pi^{-2}-O(\lambda)$ by Cauchy–Schwarz.

The ratio of the density of $\pi W$ to the standard Gaussian density $\phi$ is nonincreasing in absolute argument, by the same log-concave marginal argument as before. Therefore the law of $\pi W$ is a probability mixture of standard Gaussians truncated to centered intervals. Indeed integrate indicators of the superlevel sets of the ratio and weight each by its Gaussian probability. For a truncation to $[-t,t]$ the total variation distance to the Gaussian is the omitted mass. This is at most twice the variance lost. For $`0<t\le1`$ the variance is at most $t^2/3$ by monotonicity of the density. For $t\ge1$ the loss is $`2t\phi(t)/\int_{-t}^t\phi`$, whereas the omitted mass is at most $2\phi(t)/t$. The infinite interval has zero error. Integrating over the mixture proves an $O(\lambda)$ bound in total variation.

It follows for the original $Y$ that uniformly in $h\in D$,

~~~math
       \mathbb E\cos(2\pi\langle Y,h\rangle)
              =e^{-2\|h\|^2}+O(\lambda+n e^{-c_5/\lambda}).          \tag{8}
~~~

This argument compares only one-dimensional marginals, even when $k$ grows.

### Removing factors from the Fourier integral

On the cube let $`f_F`$ be the product with the $b$ cosine factors on $F$ omitted, still zero outside the cube. Use the notations $`I_z(F),M_z(F)`$ as in (4), with the closed cube in the maximization. The same midpoint proof works since the cube is symmetric and convex. The projected boundary faces have measure zero in each affine section since every $`v_i`$ is nonzero.

In (5) we may replace the penalty $P(t)$ by $\min(P(t),\ln 2)$, including the value $\ln2$ at both endpoints. Indeed only nonnegativity and the lower bound near the endpoints were used in the enlargement proof. Denote the resulting minimum of the total cost on the cube section by $`\overline M_z`$. Each omitted coordinate removes at most $a/4+\ln2$ from this capped cost. Therefore

~~~math
 \sum_{z\ne0}\frac{I_z(F)}{I_0(F)}
       \le e^{b(a/4+\ln2)}\sum_{z\ne0}e^{-\overline M_z}
       \ll e^{b(a/4+\ln2)} n e^{-c_6/\eta}
       \ll \eta .                                                     \tag{9}
~~~

For the final inequality use $b\eta$ sufficiently small and $\eta\ln n$ sufficiently small, choosing the constants of the theorem accordingly.

The law on the central section with density proportional to $`f_F`$ is strongly log-concave there with curvature at least $\pi^2(1-2b\lambda)$. Indeed for $w\in D$,

~~~math
                  \sum_{i\in F} w_i^2\le 2b\lambda\|w\|^2.
~~~

The same one-dimensional domination now gives a second moment $O(\lambda)$ at each coordinate, including omitted coordinates. Since $`1-\prod_{i\in F}\cos(\pi y_i)\le (\pi^2/2)\sum_{i\in F} y_i^2`$ on the cube, we have $`I_0/I_0(F)\ge1-O(b\lambda)`$. Thus replacing the full central integral by the one with factors deleted, at **any** fixed phase, costs at most $`O(b\lambda) I_0`$. Fourier inversion with the conditional mean $`\mu_F`$, (8) and (9) prove (7).
