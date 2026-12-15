# Reading the last exceptional degree from derivatives at one point

Fix a rational threshold $T>1$. Put $a_d=1$ if some admissible polynomial of degree $d$ has coefficient-shift Gram ratio $R_{d^2}(P)\le T^2$, and put $a_d=0$ otherwise. Use the ordinary degree series $S(z)=\sum_{d\ge1}a_dz^d$. It converges for $|z|<1$, and each coefficient is a finite integer calculation. Write $D$ for the greatest marked degree, with $D=0$ for the empty set and $D=\infty$ for an unbounded set. [Admissible polynomials and finite determinant comparisons](what-is-finite-in-the-determinant-gap.md)

At $T=6/5$ the known computation gives $a_d=0$ through degree $55$. A single comparison
```math
                          S(1/2)\le 2^{55}S(1/4)                       \tag{1}
```
would exclude every remaining degree. Indeed any nonzero term has $d\ge56$ and $2^{-d}\ge2^{56}4^{-d}$. Likewise $`(z\,dS/dz)(1/2)\le55S(1/2)`$ would suffice. Both comparisons use relative sizes. An arbitrarily late degree contributes an arbitrarily small absolute amount at both points. Neither comparison has been established for the unrestricted list. [Exact census and Gram comparisons through degree 55](the-shortest-recurrence-that-bounds-the-exceptional-degrees.md#the-exact-doubling-limit-counts-all-marked-roots)

## Exact limits for the last degree

Put $`\Theta=z\,d/dz`$. At any fixed $0<r<1$, all the moments $u_j=(\Theta^jS)(r)=\sum_d a_dr^d d^j$ exist. At a nonempty set of marks they satisfy
```math
                 \frac{u_{j+1}}{u_j}\ \nearrow\ D .                    \tag{2}
```
Cauchy–Schwarz gives $u_{j+1}^2\le u_j u_{j+2}$. If the increasing ratios were bounded by $K$, then $u_j\le u_0K^j$, whereas each marked $d$ contributes $r^d d^j$. Taking $`j`$th roots gives $d\le K$. For finite $D$ the ratio is at most $D$ termwise. These facts prove (2), including the infinite case. In particular a verified upper bound $K$ on the limit inferior, even along a single unbounded sequence of derivative orders, gives the numerical cutoff $\lfloor K\rfloor$. It requires no convergence rate.

There is also a version using only real values inside the disk. Form the signed finite differences
```math
 v_j=\sum_{i=0}^j(-1)^i\binom ji S(2^{-i-1})
     =\sum_d a_d 2^{-d}(1-2^{-d})^j .
```
The equality follows from the binomial theorem. The same proof with positive nodes $1-2^{-d}$ gives $v_{j+1}/v_j\nearrow1-2^{-D}$, interpreting $2^{-\infty}=0$. A limit inferior at most $1-\epsilon$ for a specified $0<\epsilon<1$ gives $D\le\lfloor\log_2(1/\epsilon)\rfloor$. For the empty series take the ratios in both tests to be zero. At a general threshold one may subtract the entire known prefix polynomial and apply (1) with its cutoff in place of $55$ to test whether any further mark occurs.

## Finite identities and their information content

The positive moment matrix $H_s=(u_{i+j})_{0\le i,j\le s}$ has the quadratic form
```math
         c^{\mathsf T} H_s c=\sum_d a_d r^d Q(d)^2,
                \qquad Q(X)=\sum_{i=0}^s c_i X^i .                    \tag{3}
```
Thus $\det H_s=0$ precisely when there are at most $s$ marked degrees. If there are at most $s$, a polynomial vanishing on them gives a kernel vector. In the other direction a nonzero kernel vector supplies a polynomial with at most $s$ roots, and each mark must be one of those roots. A proved kernel polynomial with explicit rational coefficients therefore gives a finite test. Its positive integer roots are the only degrees to check. A bare rank bound gives only a cardinality bound. It gives a cutoff immediately if that many distinct degrees have already been found.

If all marks through a specified degree $N$ are known, take $`Q(X)=\prod_{d\le N,\,a_d=1}(X-d)`$, with empty product one. A shorter certificate in this case is $(Q(\Theta)S)(r)=0$. Known marks contribute zero, and every possible later contribution is strictly positive. For a finite two-degree check, the indicator $S(z)=z^{10}+z^{18}$ at $r=1/2$ has $\det H_1=2^{-22}$ and kernel polynomial $(X-10)(X-18)$ for $H_2$. This example has maximal degree $18$, although the value of $u_1/u_0$ is less than $11$.

All the quantities at rational interior points can be approximated with certified error, by bounding the uncomputed tail by $\sum_{d>N}r^d d^j$. An exact identity or a proved global ratio estimate is additional information. Adding $z^L$ past a tested prefix changes $u_j$ by just $r^L L^j$. Consequently any fixed finite list of derivatives or interior values, each known only within a positive absolute tolerance around a polynomial example, is consistent with indicators having an arbitrarily late further mark. The finite calculations for one input and the global cutoff have different quantifiers.
