# Randomly removing factors from an optimal relation

Consider the [matching problem for repeated sums](two-disjoint-choices-after-adding-one-copy.md#a-finite-graph-question) with $n=\lceil\log_2p\rceil$ and $`\mathop{\mathrm{ord}}_p x\ge n`$. A matching close to the largest possible scale forces one irreducible factor to account for almost the entire codimension. The proof works with auxiliary polynomials containing unrelated factors of arbitrary multiplicity.

## Consequence for a matching

Write $A$ for the binary subset sums of the first $n$ powers starting at one. Suppose

~~~math
     m=\lfloor(1-\varepsilon)n/\ln n\rfloor,\qquad
     |Y+A|\ge2|Y|\quad\text{for every nonempty }Y\subseteq mA .
~~~

For sufficiently small $0\le\varepsilon\le\varepsilon_0$ and sufficiently large $n$ put

~~~math
       \xi=\varepsilon+\frac{\ln\ln n}{\ln n},\qquad
                         D_0=\frac{n\ln2}{\ln n}.
~~~

**Theorem.** There is a monic irreducible polynomial $P$ of a nontorsion unit, with $P(x)=0\bmod p$, such that

~~~math
       \boxed{\displaystyle
           \deg P=(1+O(\sqrt{\xi}))D_0,\qquad
                        \ln M(P)\le\varepsilon\ln2+
                               O\left(\frac{\ln\ln n}{\ln n}\right).} \tag{1}
~~~

Moreover $P$ is the unique irreducible factor vanishing at $x$ of the polynomial $F$ supplied by the last equal pair of widths at $t=\ln m-10\ln\ln m$. It occurs once. The total degree of all remaining factors is $O(\sqrt{\xi}D_0)$ counting multiplicities and $O(\xi D_0)$ when counted once each.

Testing the marked factor alone in the lattice optimization gives the bound $\deg P\ge(2/3-o(1))\deg F$ near this endpoint. Here we keep that factor and randomly delete individual occurrences of every other factor. The expected cost of the random error carries the coefficient $1/2$, smaller than the coefficient of the saved degree.

## A determinant inequality for a minimizing multiple

Use $T_J(v)$ for the Euclidean volume of the first $v$ coefficient shifts of a monic polynomial $J$. Write $H_J=\ln M(J)$ and $E_J(v)=\ln T_J(v)-vH_J$. Suppose $F$ is a monic integer polynomial of degree $D\ge1$ with unit constant coefficient, $H_F\le1$, and $w/D$ is sufficiently large. Let $P$ be a monic irreducible factor of degree $d$ and set $k=D-d$. Suppose

~~~math
    \ln T_F(w-D)+Dt
        \le\ln T_G(w-\deg G)+t\deg G
            \qquad\text{whenever }P\mid G\mid F                         \tag{2}
~~~

for monic integer divisors $G$. For brevity set $E=E_F(w-D)$. Then

~~~math
 \boxed{\displaystyle
    k(t-\tfrac12\ln w)
        \le C\sqrt{(E+D)D\ln w} .}                                   \tag{3}
~~~

This is an upper bound, useful when $t$ exceeds $\tfrac12\ln w$. All constants are absolute.

### A smoothed norm with leading constant one

On the circle of mass one use $V(y)=-\ln|1-e^{2\pi i y}|$. Write $`B(\mu,v)=\int(V*\mu)v`$ and

~~~math
                    \mathcal E(v)=B(v,v)
                        =\sum_{l\ge1}|\widehat v(l)|^2/l .
~~~

For each root $\alpha$ of $J$ put $z=\alpha$ in the closed unit disk and $z=1/\bar\alpha$ otherwise. Let $\mu_J$ sum the Poisson measures of these $z$, including point masses on the circle. For $\rho=e^{-1/w}$, denote by $\sigma_J$ the measure with each $z$ replaced by $\rho z$.

For every monic squarefree integer factor $J$ of $F$ of degree $a$,

~~~math
                    \mathcal E(\sigma_J)\le a(\ln w+C)               \tag{4}
~~~

for an absolute $C$. Indeed expand the Fourier series as

~~~math
             -\sum_{i,j}\ln|1-\rho^2 z_i\overline z_j|.
~~~

The diagonal is at most $a\ln(1/(1-\rho^2))$. Off the diagonal use

~~~math
       |1-\rho^2 z_i\overline z_j|
        \ge\rho |1-z_i\overline z_j|
        \ge \rho\,\frac{|\alpha_i-\alpha_j|}
                         {\max(1,|\alpha_i|)\max(1,|\alpha_j|)} .
~~~

The first inequality follows by squaring. For the second, opposite sides of the circle give equality and on the same side use $|1-z_i\overline z_j|\ge|z_i-z_j|$. The nonzero integer discriminant bounds the off-diagonal contribution by $a(a-1)/w+2(a-1)H_J$. Since $a\le D$ and $H_J\le1$, this proves (4).

For any $0\le v\le w$,

~~~math
                       |B(\mu_J-\sigma_J,v)|\le C a .                \tag{5}
~~~

In fact for a single point the potential before smoothing minus that after smoothing has mean zero and is bounded below by $-1/(2w)$ using $`|1-\rho z|\ge\sqrt\rho\,|1-z|`$ on the disk. Its absolute integral is therefore at most $1/w$. This argument also handles points on the circle by integrability of the log singularity.

### The variational estimate at one common width

Use the [circle variational formula (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) with the number of shifts equal to $w-a$ for degree $a$. In particular

~~~math
 E_J(w-a)\le
       \sup_{0\le v\le w,\ \int v=a}
                      \big(B(\mu_J,v)-\mathcal E(v)/2\big).
~~~

For $F$ the formula supplies a density $\nu$ and a nonnegative function $h$ with $\bar h=\int h$, such that

~~~math
        V*(\mu_F-\nu)=h-\bar h,\qquad
         (w-D)\bar h+\mathcal E(\nu)/2\le E+D/2 .
~~~

Thus $B(\mu_F,v)\le B(\nu,v)+(w-a)\bar h$ for every density in the preceding supremum, even when $a\ne D$.

### Independent removal of occurrences

Write $F=P\prod_i Q_i$, with one separate index per occurrence of a monic irreducible factor. For $0<\theta<1$ delete each indexed occurrence independently with probability $\theta$, retaining the distinguished copy of $P$. Write $G$ for the result and $g=\deg G$. Let $X_i$ be the retention indicator minus $1-\theta$. Thus

~~~math
 \begin{aligned}
        \mu_G&=(1-\theta)\mu_F+\theta\mu_P+\sum_i X_i\mu_{Q_i},
        \\ W&=(1-\theta)\nu+\theta\sigma_P+\sum_i X_i\sigma_{Q_i}.
 \end{aligned}
~~~

Use the variational estimate with $a=g$. Replacing the first term by the estimate involving $\nu$, and smoothing the remaining terms by (5), gives

~~~math
       E_G(w-g)\le(1-\theta)(w-g)\bar h
                              +\tfrac12\mathcal E(W)+O(D) .
~~~

Indeed the smoothing errors sum to $O(D)$ and $B(W,v)-\mathcal E(v)/2\le\mathcal E(W)/2$ by the nonnegative energy of $W-v$. Signed $W$ is permitted here.

Since $\mathbb E(D-g)=\theta k$ and $w-D\ge k$, the expected coefficient of $\bar h$ is at most $w-D$. The mean square identity is

~~~math
     \mathbb E\mathcal E(W)=
           \mathcal E((1-\theta)\nu+\theta\sigma_P)
                   +\theta(1-\theta)\sum_i\mathcal E(\sigma_{Q_i}).
~~~

In particular the variance term counts degrees **linearly in their multiplicities**. Use (4) and Fourier Cauchy–Schwarz on the mixed term involving $\nu$ and $\sigma_P$. This yields

~~~math
 \begin{aligned}
  \mathbb E E_G(w-g)-E
       &\le \tfrac12\theta k(\ln w+C)
       \\ &\quad+O\left(D+\theta\sqrt{(E+D)D\ln w}
                                     +\theta^2 D\ln w\right).
 \end{aligned}                                                        \tag{6}
~~~

On the other hand (2) and $H_G\le H_F$ imply

~~~math
     \mathbb E E_G(w-g)-E\ge\theta k(t-H_F).
~~~

Take $\theta=(\ln w)^{-1/2}$ and divide by $\theta$. The two terms $D/\theta$ and $\theta D\ln w$ are absorbed by the square root in (3). This proves the determinant inequality.

## Returning to the prime graph

Take $t=\ln m-10\ln\ln m$. The [nearby ratio bound (7)](a-strict-saving-before-the-matching-threshold.md#recovering-the-saving-in-actual-counts) implies

~~~math
     r(t)\ge m\ln2-O(n/(\ln n)^2),\qquad
     t r(t)\ge (1-\varepsilon)\ln p-O(n\ln\ln n/\ln n).
~~~

By the [width argument (4)](a-strict-saving-before-the-matching-threshold.md#the-dimension-that-can-survive-to-a-large-scale) the minimizing lattice at width $w\ge n-D$ consists of the $w-D$ shifts of a monic polynomial $F$ of degree $D$ with unit constant coefficient. We have

~~~math
   r(t)\le D\le\ln p/t,\qquad
   (w-D)H_F+E\le\ln p-Dt
                       \le\varepsilon\ln p+O(n\ln\ln n/\ln n).
~~~

Thus $D=(1+O(\xi))D_0$ and $E=O(n\xi)$. The marked irreducible factor $P$ is nontorsion as proved there. Every divisor retaining $P$ still vanishes at $x$ and supplies a trial shift lattice, proving (2). Since $t-\tfrac12\ln w\sim\tfrac12\ln n$, (3) gives $D-d\ll\sqrt\xi D_0$. Also $H_P\le H_F$ gives the measure bound in (1). This applies to every marked irreducible factor, and for small enough $\varepsilon_0$ each would have degree greater than $D/2$. Hence there is exactly one, occurring once.

There is a sharper estimate for distinct factors. Put $`Q=\mathop{\mathrm{rad}}(F/P)`$, the product of the distinct remaining irreducibles, and let $a=\deg Q$. Use $G=F/Q$ in (2). In the variational comparison use $W=\nu-\sigma_Q$, costing $O(a)$ in (5). By (4) for the squarefree polynomial $Q$ we get

~~~math
  \begin{aligned}
       a(t-H_F)&\le E_G(w-D+a)-E
          \\ &\le D/2+a\bar h+O(a)+\tfrac12 a\ln w
                        +O\left(\sqrt{(E+D)a\ln w}\right).
  \end{aligned}
~~~

Here $\bar h\ll(E+D)/n=O(1)$. Absorbing the square root by the arithmetic and geometric means inequality gives $a\ll(E+D)/\ln w\ll\xi D_0$.

This determines the degree up to a vanishing relative error along any sequence approaching the endpoint. It does not exclude such a sequence.
