# Recovering every score coefficient from one wild orbit

Let $`q>3`$ be prime, $`X=(q-1)/2`$, $`I=\{X+1,\ldots,2X\}`$ and $`N=3q`$. Use the weight-two kernels

~~~math
 B_r(z)=\sum_{\substack{m,k\ge1\\m\equiv\pm r\pmod N\\k\equiv\pm1\pmod N}} m\exp(2\pi i mk z),\qquad r\in I.
~~~

Write $`L`$ for the ray class field of $`K=\mathbb Q(i)`$ of modulus $`N^2`$. Let $`P`$ be the subgroup of order $`q`$ represented by $`1+3Ns i`$ for $`s\bmod q`$, and let $`H=L^P`$. These principal units are supported at the places above $`q`$ in the ray class description. Fix any $`r_0\in I`$. [Kernels and modularity](approximating-the-raw-score-series-by-holomorphic-modular-forms.md#selecting-a-coefficient-by-two-congruences) · [Action of the principal units](wild-inertia-and-a-cubic-height-bound-for-the-square-torus-ratio.md#a-principal-unit-and-its-transformed-kernels)

**Theorem.** For every prime $`q\ge17`$, the elements $`B_r(i)/B_{r_0}(i)`$ for $`r\in I`$ are linearly independent over $`H`$. Consequently, given two rational arrays $`u,v`$ on $`I`$ with $`v\ne0`$, the quotient

~~~math
 R(u,v)=\frac{\sum_{r\in I}u_r B_r(i)}{\sum_{r\in I}v_r B_r(i)}
~~~

generates $`L/H`$ unless $`u`$ is proportional to $`v`$. In the proportional case the quotient is their rational proportionality constant. For the actual score ratio $`C_X`$, take $`u_r=G_r/r`$ and $`v_r=T_r/r`$, where $`G_r`$ is the minimum score at width $`r`$ and $`T_r`$ is the degree-ten benchmark score. Thus a single nonidentity element of $`P`$ fixes $`C_X`$ exactly when all $`G_r/T_r`$ in this block are equal. This criterion uses a single finite block and requires no assumption about a first drop. [Scores and the square-torus ratio](approximating-the-raw-score-series-by-holomorphic-modular-forms.md#comparing-the-two-series-at-one-complex-multiplication-point)

## Choosing one scalar for all coefficient arrays

Choose the unit residue $`a\bmod N`$ by $`a\equiv1\pmod3`$ and $`3a\equiv2\pmod q`$. For $`s\ne0`$ put $`t=(9s)^{-1}\bmod q`$, $`e_q(w)=\exp(2\pi i w/q)`$ and $`\rho=e^{-2\pi}`$. Under the joint action of the scalar and the principal unit, the transformed weight-two value $`B_r^{a,s}`$ satisfies

~~~math
 q B_r^{a,s}=\sum_{m,k\ge1}m\rho^{mk}
 \sum_{\substack{\varepsilon,\eta\in\{-1,1\}
          \\ \varepsilon m\equiv ar\pmod3\\ \varepsilon k+\eta a\equiv0\pmod3}}
 e_q\big(t(\varepsilon k+\eta a)(\varepsilon m-ar)\big).
~~~

Projective ratios of the transformed values are the Galois images of the original ratios. In particular $`B_{r_0}^{a,s}\ne0`$. Indeed $`B_{r_0}^6/\Delta`$ is a weight-zero modular function with rational Fourier expansion, finite and nonzero at $`i`$. Its Galois image is the sixth power of the transformed value divided by the level-one discriminant at $`i`$. The same argument applies to any rational linear combination with nonzero value there. [Transformed kernel formula](wild-inertia-and-a-cubic-height-bound-for-the-square-torus-ratio.md#a-principal-unit-and-its-transformed-kernels) · [Shimura reciprocity, Gee](https://www.numdam.org/item/JTNB_1999__11_1_45_0/)

Put $`m_r=1`$ if $`3\nmid r`$ and $`m_r=3`$ otherwise, and let $`d_r=m_r\rho^{m_r}`$. For any complex coefficient vector $`z`$ set $`y_r=d_r z_r`$. We prove the uniform estimate

~~~math
 \frac14\|y\|_2\le
 \left(\frac1q\sum_{s\ne0}\left|q\sum_{r\in I} z_r B_r^{a,s}\right|^2\right)^{1/2}
 \le 3\|y\|_2 .
 \tag{1}
~~~

First keep the terms $`m=m_r,k=1`$. Their signs have $`\eta=-\varepsilon`$. There is one admissible $`\varepsilon`$ if $`3\nmid r`$, determined by $`\varepsilon\equiv r\pmod3`$, and there are two if $`3\mid r`$. In each case the term puts $`y_r`$ at Fourier frequency

~~~math
       (1-a)(m_r-\varepsilon ar)\pmod q .
~~~

The signed residues $`\pm r`$ for different $`r\in I`$ are disjoint, since $`I`$ is the upper half of the nonzero residues. Thus every frequency from the single-sign columns is distinct, and all frequencies from the two-sign columns are distinct among themselves. A frequency from a two-sign column $`r`$ can match that from a single-sign column $`r'`$ only if

~~~math
            \varepsilon' r'\equiv \varepsilon r-2/a
                                \equiv\varepsilon r-3\pmod q .
~~~

If $`r-3\in I`$ the sign $`+1`$ gives no match, since the only possible upper-half representative is the multiple of three $`r-3`$. If $`r+3\in I`$ the sign $`-1`$ gives no match by the same argument. At least one of these neighbors lies in $`I`$ since $`X\ge8`$. Each two-sign column can therefore meet at most one single-sign column, and each single-sign column can meet at most one two-sign column. After reordering its rows and columns, the matrix taking $`y`$ to the leading Fourier coefficients is a direct sum of the blocks

~~~math
 (1),\qquad \begin{pmatrix}1\\1\end{pmatrix},\qquad
          \begin{pmatrix}1&1\\0&1\end{pmatrix}
~~~

and possibly zero rows. All its singular values on the column space lie between $`(\sqrt5-1)/2`$ and $`(\sqrt5+1)/2`$. Write $`b`$ for the resulting Fourier coefficient vector and $`J`$ for its possible support. The number of possible frequencies is at most $`X+\#\{r\in I:3\mid r\}<2q/3`$. The displayed integer upper bound equals $`4j`$ if $`q=6j+1`$ and $`4j-1`$ if $`q=6j-1`$. Orthogonality and Cauchy–Schwarz yield

~~~math
 \frac1q\sum_{t\ne0}\left|\sum_\ell b_\ell e_q(t\ell)\right|^2
   =\|b\|_2^2-\frac1q\left|\sum_\ell b_\ell\right|^2
   \ge(1-|J|/q)\|b\|_2^2 .
~~~

In particular the leading terms alone have lower norm bound $`(\sqrt5-1)\|y\|_2/(2\sqrt3)>0.35\|y\|_2`$.

## Bounding all the remaining frequencies

For fixed $`m,k,\varepsilon,\eta`$ with $`\varepsilon k+\eta a\not\equiv0\pmod q`$ the frequency has nonzero slope in $`r`$. It maps the allowed $`r`$ injectively to the Fourier bins. For the single-sign columns the operator norm of this term on $`y`$ is therefore at most $`m\rho^{mk-1}`$, by Parseval on all $`t`$. Summing over the four sign pairs and all $`(m,k)\ne(1,1)`$ gives at most

~~~math
   4\sum_{j\ge2}j^2\rho^{j-1}<0.033 .
~~~

Here $`\sum_{m\mid j}m\le j^2`$, $`\rho<1/500`$ and $`\sum_{j\ge1}j^2x^{j-1}=(1+x)/(1-x)^3`$. For the two-sign columns $`m=3m'`$, and the identical bound with $`\rho^3`$ in place of $`\rho`$ is less than $`0.001`$.

In the exceptional case $`k\equiv\pm a\pmod q`$ the operator norm at each sign pair may carry an additional factor $`\sqrt X`$ by Cauchy–Schwarz. But $`3k\equiv\pm2\pmod q`$ implies $`k\ge(q-2)/3`$. Put $`J_0=\lceil(q-2)/3\rceil`$. Since $`d_r\ge\rho^3`$, summing $`m\rho^{mk}`$ geometrically gives the combined exceptional norm at most

~~~math
 \frac{4\sqrt{X}\,\rho^{J_0-3}}{(1-\rho)(1-\rho^{J_0})^2}<0.001 .
~~~

Indeed $`J_0\ge5`$, and $`\sqrt{q/2}\,\rho^{(q-2)/3-3}`$ decreases for $`q\ge17`$, where its value at 17 is less than $`3/500^2`$. Deleting $`t=0`$ can only decrease any tail norm. The triangle inequality with the leading singular bounds proves (1).

## Arithmetic independence and variance

Write $`\beta_r=B_r(i)/B_{r_0}(i)\in L`$. Suppose $`\sum_r c_r\beta_r=0`$ with $`c_r\in H`$. Apply the chosen scalar automorphism $`\gamma_a`$ and then all the nonidentity elements of $`P`$. The ray class group is abelian, so $`\gamma_a c_r`$ is fixed by each element of $`P`$. On clearing the nonzero transformed denominator all these equalities become $`\sum_r(\gamma_a c_r)B_r^{a,s}=0`$. The lower bound in (1) gives $`c_r=0`$ for every $`r`$. In particular each nonzero rational coefficient vector gives a nonzero original value. If $`R(u,v)\in H`$, independence gives $`u_r=R(u,v)v_r`$ for every $`r`$. Hence $`R(u,v)`$ is rational. Every element of $`L\setminus H`$ generates the prime-degree extension $`L/H`$, proving the theorem. For example, every individual ratio $`B_r(i)/B_{r'}(i)`$ with $`r\ne r'`$ generates this extension.

A nonproportional rational quotient also has at most a fraction $`1/q`$ of real conjugates over $`\mathbb Q`$. The original quotient is real, so all its conjugates already occur over $`K`$. The abelian ray group implies that $`P`$ acts freely on each of them. Complex conjugation sends $`1+3Ns i`$ to its inverse modulo $`N^2`$. If one member of a $`P`$-orbit is real, conjugation pairs the others by $`s\leftrightarrow -s`$. Thus each such orbit has at most one real member.

The same argument gives a quantitative test for approximate equality of the actual score ratios. Set $`D_A^{a,s}=\sum_{r\in I}(A_r/r)B_r^{a,s}`$, $`C^{a,s}=D_G^{a,s}/D_T^{a,s}`$, $`v_r=G_r/T_r`$ and $`w_r=(d_r T_r/r)^2`$. For every complex number $`c`$, (1) gives

~~~math
 \frac{1}{144}\frac{\sum_r w_r|v_r-c|^2}{\sum_r w_r}
 \le
 \frac{\sum_{s\ne0}|D_T^{a,s}|^2 |C^{a,s}-c|^2}
      {\sum_{s\ne0}|D_T^{a,s}|^2}
 \le
 144\frac{\sum_r w_r|v_r-c|^2}{\sum_r w_r} .
~~~

Thus minimizing over $`c`$ transfers the weighted variance in either direction with absolute constants. The weights include the growth of $`T_r`$. A bound for the weighted variance alone still needs a separate argument to control indices carrying little weight.
