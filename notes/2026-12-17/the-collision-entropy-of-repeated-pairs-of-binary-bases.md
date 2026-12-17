# Collision entropy for repeated pairs of binary bases

Let $`K`$ be a finite field of characteristic $`p>8m^2`$, where $`m\ge1`$. Choose two bases of $`K^d`$, and write $`B`$ for the matrix of the second in the first. Put $`r=\min_S\mathrm{rank}(B-S)`$ over signed permutation matrices. Use $`m`$ independent fair binary digits on each vector of each basis. For the resulting sum $`Z`$, let $`H_2(Z)=-\ln\Pr(Z=Z')`$, with $`Z'`$ an independent copy. There is an absolute $`c>0`$ such that

~~~math
 H_2(Z)\ \ge\ d b_{2m}+cr,\qquad
 b_j=-\ln\left(4^{-j}\binom{2j}{j}\right).
 \tag{1}
~~~

The first term is exactly the entropy for two bases that agree up to signs and permutation. For every sufficiently large $`m`$ one may take $`c=1/20000`$. The estimate applies to each relative matrix individually. An earlier estimate had a loss of $`\ln(2m)`$ at an individual finite-field pair and recovered a degree-sized surplus after averaging spacings under large-order conditions. [Earlier common-minor estimates and spacing average](../2026-12-09/the-fair-collision-cost-of-many-nonrepeating-power-bases.md)

## A convolution estimate with disjoint row and column sets

Write $`P_m(a)=4^{-m}\binom{2m}{m+a}`$ on the residues of the integers in $`[-m,m]`$, and zero elsewhere in $`K`$. This is the distribution of the difference of two independent binomials with parameters $`m,1/2`$. Set $`\beta=P_{2m}(0)=\sum_a P_m(a)^2`$ and $`\pi=P_m^2/\beta`$. The collision probability is

~~~math
 C(B)=\sum_{\xi\in K^d}\prod_i P_m(\xi_i)P_m((B\xi)_i).
 \tag{2}
~~~

Thus $`C(B)/\beta^d`$ is the Hellinger affinity $`\sum_z\sqrt{\mu(z)\nu(z)}`$ between $`\pi^{\otimes d}`$ and its image under $`B`$.

Let $`k`$ be the smallest rank distance to any monomial matrix. Permute the columns of $`B`$ to make a closest monomial diagonal. This preserves (2) and both distances. Choose disjoint row and column index sets $`R,C`$ of the largest common size $`t`$ for which $`B_{R,C}`$ is nonsingular. Then $`t\le k`$, since the closest diagonal vanishes on this block. Put $`U=[d]\setminus(R\cup C)`$. If $`t>0`$ set $`J=B_{*,C}B_{R,C}^{-1}B_{R,*}`$, and use $`J=0`$ if $`t=0`$. On $`U\times U`$ the matrix $`B-J`$ is diagonal. Indeed any off-diagonal nonzero at $`(i,j)`$ would extend $`B_{R,C}`$ with disjoint indices $`i,j`$ by the Schur complement formula. Denote the entries of this diagonal by $`c_i`$. Extend it by zeros on $`R\cup C`$ to form $`D`$. The matrix $`B-J-D`$ vanishes on rows $`R`$ and columns $`C`$, and outside rows $`C`$ and columns $`R`$. Hence

~~~math
 \mathrm{rank}(B-D)\le 3t,\qquad
 z:=\#\{i\in U:c_i=0\}\le t,\qquad
 h:=\#\{i\in U:c_i\ne0,\ c_i\ne\pm1\}\ge r-6t.
~~~

For the second assertion $`\mathrm{rank}(D)=d-2t-z`$ and $`B`$ is invertible. For the third, a signed diagonal agrees with $`D`$ away from at most $`2t+z+h`$ indices.

In the sum (2) use $`\xi_R`$, $`w_R=(B\xi)_R`$, and $`\xi_U`$ as free coordinates. Invertibility of $`B_{R,C}`$ determines $`\xi_C`$ uniquely. For fixed $`\xi_R,w_R`$ the outputs on $`U`$ take the form $`c_i\xi_i+v_i`$, where the shifts $`v_i`$ depend only on these fixed coordinates. In fact $`J\xi`$ depends only on $`w_R`$, and $`B-J`$ vanishes on columns $`C`$. Bound both the input factors and the output factors on $`C`$ by $`P_m(0)^{2t}`$ in total. Summation over $`\xi_U`$ now separates into independent scalar overlaps. The remaining weight $`\prod_{i\in R}P_m(\xi_i)P_m(w_i)`$ sums to one over the two independent coordinates. Therefore

~~~math
 C(B)\le P_m(0)^{2t}\prod_{i\in U}
          \sup_v\sum_a P_m(a)P_m(c_i a+v).                       \tag{3}
~~~

This step pays only the central mass on the discarded coordinates regardless of how many values the fixed sums can take.

For $`c_i=0`$ the scalar factor is at most $`P_m(0)`$. For $`c_i\ne0`$ it is at most $`\beta`$ by Cauchy–Schwarz. Moreover its maximum over translations occurs at zero, since the Fourier transform of $`P_m`$ is a nonnegative even power of a cosine, and dilation preserves Fourier positivity. For $`c_i\notin\{0,1,-1\}`$ the sharper bound is $`\rho_m\beta`$ with $`\rho_m\le\sqrt{2/5}+o(1)`$ as $`m\to\infty`$, uniformly in $`p,K,c_i`$. Indeed pairs $`a,b\in[-m,m]`$ satisfying $`b=c_i a`$ in $`K`$ all belong to one rational line: any two have determinant divisible by $`p`$ of absolute value at most $`2m^2`$. If only the origin contributes, its contribution is $`P_m(0)^2`$. Otherwise the line has primitive integer coordinates of nonzero magnitudes, one of them at least two. Unimodality bounds the overlap by $`\sum_j P_m(j)P_m(2j)`$, also covering the origin-only case. Dividing by $`\beta`$ and applying the binomial local Gaussian limit gives $`\sqrt{2/5}+o(1)`$. For every fixed $`m`$ this ratio is strictly below one since $`P_m(1)>P_m(2)`$. Also $`P_m(0)/\beta\le2`$, for instance by the standard central binomial bounds $`4^j/\sqrt{4j}\le\binom{2j}j\le4^j/\sqrt{\pi j}`$. [Scalar affinity and Gaussian limit](../2026-12-09/the-fair-collision-cost-of-many-nonrepeating-power-bases.md)

By (3) the normalized collision probability is at most $`2^{2t+z}\rho_m^h`$. For large $`m`$ take $`\rho_m\le3/4`$. If $`k\le r/32`$, this bound is at most $`\exp(-r/10)`$. At arbitrary $`m`$ there is an absolute upper bound $`\rho<1`$ for all $`\rho_m`$. Taking a sufficiently small absolute $`\delta>0`$ gives a bound $`\exp(-c_1 r)`$ whenever $`k\le\delta r`$.

## Matrices far from every monomial matrix

There are $`s\ge k/6`$ common rows of $`B`$ on which two disjoint column sets each give a nonsingular $`s`$-minor. For large $`m`$ the projection onto these rows bounds the affinity by $`[(8/9)^{1/4}+o(1)]^s\le e^{-s/50}`$. Indeed projection can only increase affinity, and the projected product distribution sees two nonsingular minors from the other law. Both the minor statement and the projected estimate apply over arbitrary finite extensions of the indicated characteristics. Combined with $`k>r/32`$ this proves (1) with the stated large-$`m`$ constant. [Rank and minor lemma](../../research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md#a-quantitative-bound-for-two-bases) · [Projected affinity bound (3)](../2026-12-09/the-fair-collision-cost-of-many-nonrepeating-power-bases.md#observing-extra-variance-in-a-projection)

Here is a proof of a strict bound $`\lambda_m^s`$, with $`\lambda_m<1`$ depending only on $`m`$, for each remaining fixed $`m`$. First project each selected output coordinate $`K\to\mathbb F_p`$ by an $`\mathbb F_p`$-linear map fixing scalars and preserving the two nonzero minor determinants. One can choose these maps independently for the rows. In a basis starting with 1, the product of the two determinants is a nonzero polynomial in their free values: substituting the original basis elements in $`K`$ recovers the original minors. Each variable has degree at most two, less than $`p`$, so some choice over $`\mathbb F_p`$ preserves both. The comparison law on the scalar coordinates is unchanged.

Work on $`\mathbb F_p`$. Take $`g=\pi^{*2j}`$, the law of a sum of $`2j`$ independent $`\pi`$ variables, with $`j`$ a positive integer. Its Fourier transform is $`\widehat\pi^{2j}`$, and $`\widehat\pi\ge0`$ since $`\pi`$ is a normalized pointwise square of $`P_m`$ with nonnegative transform. If $`X`$ has independent $`\pi`$ coordinates, and $`A`$ is the resulting $`s`$-row matrix, then

~~~math
 \mathbb E\prod_i g((AX)_i)\le
         [\mathbb E g(Y+Y')]^s,\qquad Y,Y'\ \text{independent of law }\pi.
~~~

For the proof use Fourier inversion and discard columns outside the two minors, since each corresponding characteristic function lies in $`[0,1]`$. Apply Cauchy–Schwarz with weight $`\prod_i\widehat g(u_i)`$ to the remaining two products. In each resulting sum, the transpose of a minor permutes the frequency vectors. Among all such permutations the identity maximizes the weighted sum, by rearrangement: the weights are the $`j`$th powers of $`\prod_i\widehat\pi(u_i)^2`$. At identity the sum factors and Fourier inversion gives the bound. Testing the affinity by weighted Cauchy–Schwarz with this product $`g`$ therefore bounds its square by

~~~math
        [\mathbb E(1/g(Y))\ \mathbb E g(Y+Y')]^s .
~~~

Only values in the support of $`Y`$ need appear in the reciprocal. Values where $`g`$ vanishes can equivalently be handled by a positive regularization and passage to the limit.

On the integers let $`\sigma^2>0`$ be the variance of $`\pi`$. As $`j\to\infty`$, uniformly on the fixed interval $`|a|\le2m`$,

~~~math
   \frac{g(a)}{g(0)}=1-\frac{a^2}{4j\sigma^2}+O_m(j^{-2}).
~~~

To see this, take the ratio of the Fourier integrals of $`\widehat\pi(\theta)^{2j}\cos(a\theta)`$ and $`\widehat\pi(\theta)^{2j}`$ on $`[-\pi,\pi]`$. The only modulus-one point is zero since 0 and 1 are in the support. Near zero $`\ln\widehat\pi(\theta)=-\sigma^2\theta^2/2+O_m(\theta^4)`$. Gaussian rescaling gives the normalized second moment $`1/(2j\sigma^2)+O_m(j^{-2})`$ and fourth moment $`O_m(j^{-2})`$. Expanding the cosine proves the claim. The bracket in the affinity test is consequently $`1-1/(4j)+O_m(j^{-2})`$. Fix $`j`$ making it strictly below one. The same bound holds for every $`p>(2j+2)m`$ by absence of wrapping on the needed sites. For each of the finitely many smaller eligible primes, as $`j\to\infty`$ let $`\gamma`$ be the largest nontrivial Fourier coefficient of $`\pi`$ and let $`a_*`$ be its multiplicity. One has $`0<\gamma<1`$ because $`\pi`$ is nonuniform and aperiodic. Fourier inversion gives $`pg(y)=1+\gamma^{2j}\sum_{\widehat\pi(\chi)=\gamma}\chi(y)+o(\gamma^{2j})`$ uniformly. The bracket is then $`1-a_*(\gamma-\gamma^2)\gamma^{2j}+o(\gamma^{2j})<1`$ for sufficiently large $`j`$. This proves the fixed-$`m`$ claim uniformly over the finite fields. Combining the large-minor and small-$`k`$ arguments proves (1) for all $`m`$.

## A larger surplus for coefficients of high rational height

For $`1\le H\le\sqrt m`$, let $`r_H`$ be the rank distance of $`B`$ to monomial matrices whose entries are residues of ratios $`a/b`$ with $`1\le |a|,|b|\le H`$. There is an absolute constant $`C_0`$ such that

~~~math
 H_2(Z)\ \ge\ d b_{2m}
       +(r_H-6k)_+\ln^+(H/C_0)-3k\ln2 .                           \tag{5}
~~~

Here $`\ln^+(x)=\max(0,\ln x)`$. In particular a positive fraction of the degree in $`r_H-6k`$ can yield a gain growing as $`d\ln m`$ at $`H=\sqrt m`$. To prove (5), count the nonzero $`c_i`$ on $`U`$ outside the indicated set of ratios. As in the signed case at least $`r_H-6t`$ such coordinates are needed. If a nonzero rational-line direction contributes to one of their overlaps, one coordinate of its primitive generator exceeds $`H`$ in magnitude. The elementary binomial bound $`P_m(j)\le C_1 m^{-1/2}e^{-j^2/(2m)}`$ and $`\beta\gg m^{-1/2}`$ bound the normalized overlap by $`C_2(m^{-1/2}+1/H)`$. The binomial tail bound follows from the successive ratios $`(m-i+1)/(m+i)`$ for $`1\le i\le |j|`$. For the origin-only case use $`P_m(0)^2/\beta\ll m^{-1/2}`$. Thus every such factor is at most $`\min(1,C_0/H)`$ after normalization. The pin factors still cost at most $`2^{3t}`$ together with the zero coordinates, giving (5).

## Ordinary disjoint intervals with pair-dependent distances

Take even $`L=2m`$ independent fair binary bases with matrices $`B_i\in\mathrm{GL}_d(K)`$. Use each basis only once. For $`i<j`$ put $`r_{ij}=\min_S\mathrm{rank}(B_i^{-1}B_j-S)`$. Then

~~~math
 H_2\!\left(\sum_{i=1}^L B_i U_i\right)\ge
 d b_L+\frac{c}{\binom L2}\sum_{i\lt j}r_{ij}.                    \tag{4}
~~~

Indeed on the uniform additive dual group let $`F_i`$ be the squared modulus of the characteristic function of $`B_iU_i`$. By Fourier inversion the collision probability is $`\int\prod_i F_i`$. The geometric mean over all pairs of $`(F_i F_j)^m`$ equals $`\prod_i F_i`$, since each index belongs to $`L-1`$ pairs. Hölder bounds the integral by the geometric mean of the pair integrals. Each is (2) after the change of basis $`B_i`$, so (1) proves (4).

For the ordinary subset sums at a prime $`p`$, choose $`L`$ disjoint intervals of $`d`$ powers with starts $`s_1<\cdots<s_L`$. Suppose there is a monic $`Q\in\mathbb F_p[T]`$ of degree $`d`$ with $`Q(0)\ne0`$ such that every signed difference on the selected sites vanishing at the given multiplier is divisible by $`Q`$. Then its scalar collision entropy is at least the one in the algebra $`\mathbb F_p[T]/Q`$. Each interval is a basis there. With $`a_{ij}=\max_{|u|<d,\,c_0=\pm1}\deg\gcd(Q,T^{s_j-s_i-u}-c_0)`$, the signed rank distance is at least $`(d-2a_{ij})_+/10`$. Substituting in (4) gives a surplus of at least $`c`$ times the pair average of $`(d-2a_{ij})_+/10`$. This allows repeated roots and different common factors on different spacings. Adding digits outside these intervals cannot decrease collision entropy. A proof that a sufficient supply of such factors occurs at every eligible scalar multiplier remains open. [Power-basis rank bound with multiplicities](two-binary-power-bases-directly-in-finite-characteristic.md)
