# Ordinary subset growth at fixed totally real targets for closed-walk areas

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Write $`Y_n(x)`$ for the number of ordinary subset sums of $`1,x,\ldots,x^{n-1}`$. Fix a nonconstant integer polynomial $`\Phi`$ all of whose complex roots are real, a positive stride $`b`$, and constants $`K_0,L>0`$. Let $`y=x^b\ne y^{-1}`$. Suppose there is a finite family of integer words $`u`$ on $`0,\ldots,h`$ with

~~~math
 \sum_i u_i y^i=\sum_i u_i y^{-i}=0,\qquad
 1\le K=\sum_u\|u\|_1^2\le K_0,\qquad h\le Ln.
~~~

For each word use the normalized doubled area

~~~math
 D_y(u)=\frac{\sum_{i\lt j}u_i u_j(y^{i-j}-y^{j-i})}{y-y^{-1}}.
~~~

**Theorem.** If $`\Phi(\sum_u D_y(u))=0\bmod p`$, then $`Y_n(x)\ge\exp(cn)`$ at every sufficiently large prime, for a constant $`c=c(\Phi,b,K_0,L)>0`$. In particular this holds at **every fixed rational target**, of either sign and of any magnitude. It also applies to all reductions of any fixed totally real algebraic number. The ingredient below is a degree-independent archimedean bound for the path resolvent with integer input. [The closed-walk area and its zero target](which-oriented-areas-of-short-closed-walks-force-ordinary-subset-growth.md)

## An explicit interval excluded at the spectral edge

Let $`B`$ be the adjacency operator of the infinite path on $`\ell^2(\mathbb Z)`$, with $`(Bv)_i=v_{i-1}+v_{i+1}`$. For a finite family of finitely supported real integer vectors, at least one nonzero, put

~~~math
       A(Y)=\sum_u \langle u,(YI-B)^{-1}u\rangle,\qquad
                       Y\in\mathbb C\setminus[-2,2].
~~~

Fix any real target $`a`$. Put $`a_0=|a|`$, $`\delta=\lfloor a_0\rfloor+1-a_0>0`$, $`J=\max(1,\lceil5a_0\rceil)`$, and $`R=\lceil8(a_0+1)\rceil`$. Define

~~~math
 \varepsilon(a)=\min\left\{1,\ \frac1{4R(2J+1)(a_0+1)},
                          \left(\frac{\delta}{2R^2 J^4}\right)^2\right\}.
                                                                    \tag{1}
~~~

Whenever $`A(Y)=a`$, $`Y`$ is real and $`|Y|\ge 2+\varepsilon(a)`$. This bound is uniform over the number, sizes and support spans of the integer vectors.

Indeed, the imaginary part of each summand is $`-\Im(Y)\|(YI-B)^{-1}u\|_2^2`$, by the resolvent identity and self-adjointness. For $`Y<-2`$ alternating coordinate signs conjugates $`B`$ to $`-B`$, reducing the proof to $`Y>2`$ with target $`a_0`$. The resolvent is then positive definite. Write $`Y=2+\mu`$. It suffices to consider $`0<\mu<1`$, where comparison with $`(Y+2)^{-1}I`$ and integrality give

~~~math
                  \sum_u\|u\|_1\le\sum_u\|u\|_2^2
                     \le (Y+2)a_0\le J .
~~~

For each vector, separate its occupied sites into clusters at all gaps exceeding $`2R`$. On a cluster take a cutoff vector $`\varphi`$ equal to one between its first and last sites, tapering linearly to zero in $`R`$ steps at both ends. Every other cluster of this vector contributes zero to $`\langle u,\varphi\rangle`$. There are at most $`J`$ occupied sites altogether. Thus

~~~math
 \langle\varphi,(YI-B)\varphi\rangle
   =\sum_i(\varphi_i-\varphi_{i-1})^2+\mu\|\varphi\|_2^2
   \le 2/R+\mu R(2J+1).
~~~

If $`\mu<\varepsilon(a)`$, the right side is at most $`1/(2(a_0+1))`$. Any cluster with nonzero coefficient sum would have $`|\langle u,\varphi\rangle|\ge1`$. Cauchy–Schwarz with the positive operator $`YI-B`$ would then give $`A(Y)\ge2(a_0+1)`$, a contradiction.

All cluster sums are therefore zero. Write $`u=(I-S)v`$, where $`S`$ is the unit shift and $`v`$ consists of the integer partial sums of $`u`$. These vanish in all gaps between clusters. Across the family at most $`2RJ`$ partial sums can be nonzero, each of absolute value at most $`J`$, so $`\sum_u\|v\|_1\le 2RJ^2`$. Since $`(I-S)^*(I-S)=2I-B`$ commutes with the resolvent,

~~~math
 A(Y)=E-\mu\sum_u\langle v,(YI-B)^{-1}v\rangle,\qquad
                            E=\sum_u\|v\|_2^2\in\mathbb Z_{>0}.
~~~

For $`z>1`$ with $`Y=z+z^{-1}`$, the kernel of the inverse is $`z^{-|i-j|}/(z-z^{-1})`$, as follows by applying $`YI-B`$ to each column. Hence its entries have absolute values at most $`(\mu(\mu+4))^{-1/2}`$. The preceding display gives

~~~math
                 0\lt E-a_0\le 2R^2J^4\sqrt\mu<\delta .
~~~

This contradicts the definition of $`\delta`$, proving (1). The strict left inequality uses a nonzero $`v`$, and covers integral targets as well.

## Complex roots of the closure and area equations

Write $`U(T)=\sum_i u_iT^i`$ for each word and $`C(T)=\sum_u\sum_{i,j}u_i u_j T^{|i-j|}`$. At any $`z\ne0,\pm1`$ for which $`U(z)=U(z^{-1})=0`$ for every word, $`C(z)+C(z^{-1})=0`$. The area of the family is

~~~math
        \sum_u D_z(u)=\frac{C(z^{-1})}{z-z^{-1}}
                      =-\frac{zC(z)}{z^2-1}.                           \tag{2}
~~~

If $`|z|>1`$, the same infinite-line kernel is $`z^{-|i-j|}/(z-z^{-1})`$, by its decay at both ends and the path recurrence. Thus (2) equals $`A(z+z^{-1})`$. If it is a root $`a`$ of $`\Phi`$, it is real, so (1) forces $`z`$ real and

~~~math
    \ln|z|\ge \kappa_\Phi=
      \min_{\Phi(a)=0}\mathop{\mathrm{arcosh}}\bigl(1+\varepsilon(a)/2\bigr)>0 .
                                                                    \tag{3}
~~~

In particular any nontorsion algebraic unit satisfying all the polynomial equations of closure and area has log Mahler measure at least $`\kappa_\Phi`$. Indeed it has a conjugate outside the unit circle by Kronecker's theorem, and the equations have rational coefficients after denominators are cleared. The native bound (3) is independent of the input norm.

For example the signed word $`U(T)=T^4-T^3-T^2-T+1`$ gives a nonrational area, and $`(1-T)U(T)`$ gives area exactly four, at the roots of the word. Indeed $`Y=z+z^{-1}`$ satisfies $`Y^2-Y-3=0`$, and $`U(T)=(T^2-YT+1)(T^2+(Y-1)T+1)`$. Write $`v=(1,Y-1,1)`$ for the latter coefficients. Up to a unit shift and sign, $`u=(YI-B)v`$. Consequently $`D_z(u)=Y\sum v_i^2-2\sum v_i v_{i+1}=Y+1`$, a root of $`X^2-3X-1`$, first at the expanding real root and then at all roots by the algebraic identity. For $`u'=(I-S)u`$ the resolvent identity gives $`D_z(u')=(2-Y)D_z(u)+\|u\|_2^2=4`$. Both identities reduce at every prime root with $`z\ne z^{-1}`$. For instance $`p=1013`$, $`x=388`$ satisfies the order condition and the two areas are $`919`$ and $`4`$.

## Transfer at the finite prime

Put $`g=\ln Y_n(x)/n`$, $`k=\deg\Phi`$ and $`C_0=\|\Phi\|_1\max(2,K)^k`$. More generally, on any eligible sequence with $`g\to0`$, fixed $`\Phi`$, and $`bg\to0`$, every such collection satisfies

~~~math
 g\max\left\{\frac{bk\max(2,h+1)}{n},
              \frac{\ln C_0}{\ln(1/g)}\right\}\ \ge\ 2\ln2-o(1).      \tag{4}
~~~

Use the marked inverse bound, giving a monic irreducible nontorsion unit polynomial $`P`$ with root $`\alpha`$, $`P(x)=0\bmod p`$, degree $`d`$ and log measure $`H`$, where

~~~math
 H+\frac dn\bigl(v-\ln v-O(1)\bigr)\le g+O(g^3),\qquad v=\ln(1/g).
~~~

Since $`H\to0`$, Smyth's theorem makes $`P`$ reciprocal on the tail. Also $`\ln M(\alpha^b)\le bH\to0`$. [Simultaneous marked degree and measure bound](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Smyth's bound](https://doi.org/10.1112/blms/3.2.169)

Use the integer polynomial $`Q(T)=(T^2-1)^k\Phi(-TC(T)/(T^2-1))`$. Every $`U`$ and $`Q`$ vanishes at $`y`$ and at $`y^{-1}`$ modulo $`p`$ by closure and (2), since the normalized area is invariant under inversion. Their degrees are at most $`k\max(2,h+1)`$ and their coefficient norms at most $`C_0`$. If they all vanished at $`\alpha^b`$, reciprocity would give closure at $`\alpha^{-b}`$, and (2) would give the native area equation. This contradicts (3). Choose one of these polynomials $`F`$ with $`F(\alpha^b)\ne0`$.

The gcd of $`P`$ and $`F(T^b)`$ modulo $`p`$ contains the two distinct roots $`x,x^{-1}`$ for large $`n`$. The multiplication matrix for $`F(T^b)`$ on $`\mathbb Z[T]/(P)`$ has nullity at least two modulo $`p`$, so its nonzero determinant is divisible by $`p^2`$. The product over complex conjugates bounds its logarithm above by $`d\ln C_0+bk\max(2,h+1)H`$. Combining these estimates with the marked inverse bound gives (4). For fixed $`b,K_0,L,\Phi`$ the left side would tend to zero, proving the theorem by contradiction. The finite-prime growth rate is uniform in the specified class. The exact zero or other bounded-complexity area equations have yet to be established for general slow multipliers.
