# Projective intervals of every fixed sublinear power at the original binary width

Fix $`0<\delta<1`$ and $`0<\eta\le1`$. There are constants $`c>0`$, $`R`$ and $`p_0`$, depending only on $`\delta,\eta`$, with the following property. Let $`p\ge p_0`$ be prime, $`x\in\mathbb F_p^\times`$ of multiplicative order $`r\ge R`$, $`n=\lceil\log_2p\rceil`$ and $`Z=\sum_{i=0}^{n-1}e_i x^i`$ for independent fair bits $`e_i`$. Write $`Y`$ for the number of distinct endpoints. For any projectivity $`\psi`$ of the projective line over $`\mathbb F_p`$ and any arithmetic progression $`I`$ in $`\mathbb F_p`$ of nonzero step and length $`M\le p^{1-\delta}`$,

~~~math
                  \Pr(\psi(Z)\in I)\ge\eta
                    \quad\Longrightarrow\quad Y\ge e^{cn}.            \tag{1}
~~~

The pole of $`\psi`$ maps to infinity and is outside $`I`$. In particular, along any sequence with $`p\to\infty`$, $`r\to\infty`$, and $`\ln Y=o(n)`$, the maximum probability over these projectivities and progressions tends to zero for every fixed $`\delta>0`$. The usual condition $`r\ge n`$ suffices. At $`M\asymp\sqrt p`$ a rational function of degree at most two already provides the necessary readings. The [earlier projective interval estimate](one-arithmetic-progression-in-any-projective-image-of-the-fair-binary-word.md) treated arbitrary projectivities at the smaller exponent $`1/10`$ with an explicit dependence on $`g=(\ln Y)/n`$.

## Use the same endpoint in many input directions

Suppose first that $`\psi`$ is non-affine. An affine change of output puts the event in the form $`E=\{z:z\ne b,\ t/(z-b)\in w+[0,M)\}`$ for some $`t\ne0`$, $`b,w\in\mathbb F_p`$. Write $`\mu`$ for the law of $`Z`$. For every $`i<n`$, its translate by $`x^i`$ satisfies $`\|\mu-T_{x^i}\mu\|_1\le C\sqrt g`$ with an absolute $`C`$. This follows by comparing the two possible laws conditional on the $`i`$-th bit. Its mutual information with the endpoint is at most $`2g`$ by monotonicity of the binary entropy increments and the contiguous half-word on the longer side of position $`i`$. The Hellinger triangle inequality and contraction under convolution give the stated estimate. [Proof of the translation estimate](one-arithmetic-progression-in-any-projective-image-of-the-fair-binary-word.md#every-original-power-is-an-approximate-translation-of-the-fair-law)

Take integers $`s,L`$, fixed independently of $`p`$, with $`L\ge4s/\eta`$. For each $`i`$, partition the field in $`x^i`$-steps into blocks of length between $`L`$ and $`2L`$ by merging the final remainder. This requires only $`p\ge2L`$. Call a block rich if it contains at least $`s`$ members of $`E`$. On any block its largest atom is at most the block mean plus the sum of the absolute successive differences of $`\mu`$. Hence the total $`\mu`$-mass of $`E`$ on the other blocks is at most $`s/L+Cs\sqrt g`$. If $`\mu(E)\ge\eta`$ and $`Cs\sqrt g\le\eta/4`$, the portion of $`E`$ in rich blocks has mass at least $`\eta/2`$ for every $`i`$. Summing these masses in $`i`$ gives one $`z\in E`$ belonging to a rich block in at least $`\eta n/2`$ different directions.

Fix this $`z`$. In each selected direction write other inputs in the same block as $`z+jx^i`$ with integer $`|j|\le2L`$. The associated outputs $`w+k`$, $`0\le k<M`$, give at least $`s`$ distinct pairs $`(j,k)`$ on the modular homography

~~~math
        k=\frac{N_i(j)}{D_i(j)}
          =\frac{t/x^i-w(j+v_i)}{j+v_i},\qquad
                   v_i=(z-b)x^{-i}\ne0.                              \tag{2}
~~~

There are no repeated inputs or outputs. The numerator and denominator on the right are relatively prime over $`\mathbb F_p`$. The common choice of $`z`$ makes the input poles $`-v_i`$ a single scalar multiple of consecutive powers at the selected sites.

## A bounded-degree equation with a small denominator polynomial

Choose an integer $`a\ge1`$ with $`(a+1)\delta>1`$. Require $`s>2a^2+2a+2`$. Consider one rich block of (2), taking exactly $`s`$ hits. Its matrix has the $`2a+2`$ columns

~~~math
                   1,j,\ldots,j^a,\quad k,jk,\ldots,j^ak.
~~~

Modulo $`p`$ multiply each row by the nonzero $`D_i(j)`$. Every column now evaluates a polynomial of degree at most $`a+1`$ in $`j`$. Its modular rank is at most $`a+2`$, so each square minor of size $`2a+2`$ is divisible by $`p^a`$. For example the integer Smith form of each such submatrix has at least $`a`$ diagonal entries divisible by $`p`$, including zero entries if singular. The archimedean size of the same minor is $`O_{a,L}(M^{a+1})`$, which is less than $`p^a`$ for large $`p`$. Thus all these minors vanish over $`\mathbb Q`$.

There is a nonzero rational equation $`P(j)=kQ(j)`$ of degrees at most $`a`$ on all $`s`$ points. Its $`Q`$ cannot be zero since $`s>a`$. Cancel the polynomial gcd of $`P,Q`$ and discard the at most $`a`$ inputs where the canceled factor vanishes. Rescale to make $`Q\in\mathbb Z[T]`$ primitive and put $`H_0=\max |[T^u]Q|\ge1`$. On the remaining $`s'\ge s-a`$ hits, $`Q(j)\ne0`$ by coprimality. Both polynomials are nonzero since the outputs are distinct. Interpolating $`P`$ at $`a+1`$ of these integer inputs gives an integer $`1\le l\ll_{a,L}1`$ such that $`lP\in\mathbb Z[T]`$ and $`\|lP\|_\infty\ll_{a,L} M H_0`$. Here $`l`$ can be their absolute Vandermonde determinant and the norm is maximum absolute coefficient. Every input in this block satisfies $`|j|\le2L`$.

The nonzero integer $`\mathcal R=\mathop{\mathrm{Res}}(Q,lP)`$ satisfies $`|\mathcal R|\ll_{a,L} M^a H_0^{2a}`$ by the Sylvester determinant. Each $`Q(j)`$ divides $`\mathcal R`$, since it divides $`lP(j)`$ and the resultant is an integer polynomial combination of $`Q`$ and $`lP`$. The claim is immediate if $`Q`$ is constant, when primitiveness gives $`H_0=1`$. To use these divisibilities together, let $`V`$ be a positive common multiple of the absolute Vandermonde determinants for all $`a+1`$ distinct inputs in $`[-2L,2L]\cap\mathbb Z`$. For any prime $`q`$, at most $`a`$ inputs can satisfy $`v_q(Q(j))>v_q(V)`$. Otherwise Vandermonde inversion would give positive $`q`$-valuation to every coefficient of the primitive $`Q`$. Therefore

~~~math
                   \prod_{j\ {\rm retained}} |Q(j)|
                        \le V^{s'} |\mathcal R|^a .
~~~

There is also a constant $`c_{a,L}>0`$ for which at most $`a`$ inputs have $`|Q(j)|<c_{a,L}H_0`$, by the same interpolation over the reals. Since all remaining $`Q(j)`$ are nonzero integers, these bounds imply

~~~math
       H_0^{s-2a}\ll_{a,L,s}|\mathcal R|^a
           \ll_{a,L,s} M^{a^2} H_0^{2a^2}.
~~~

Polynomial identity in $`\mathbb F_p[T]`$ now gives $`(lP)D_i=(lQ)N_i`$ there. Indeed it holds at $`s'>a+1`$ distinct inputs and has degree at most $`a+1`$. Take $`p>l`$, which is uniform for fixed $`a,L`$. Since $`N_i`$ and $`D_i`$ are coprime, $`D_i`$ divides the nonzero reduction of the primitive $`Q`$. In particular $`-v_i`$ is a modular root of $`Q`$.

Choose a primitive irreducible factor of $`Q`$ whose reduction vanishes at $`-v_i`$. It has a root reducing to $`-v_i`$ at a place above $`p`$. To see this even if its leading coefficient drops, factor the primitive polynomial over $`\overline{\mathbb Q}_p`$ using $`T-\alpha`$ for each integral root and $`1-T/\alpha`$ for each nonintegral root. By multiplicativity of the Gauss norm the remaining scalar is a $`p`$-adic unit. Only integral roots contribute zeros of the reduction. Each such algebraic root has degree at most $`a`$ and logarithmic height at most $`\ln((a+1)H_0)`$, since its factor's Mahler measure is bounded by that of $`Q`$, itself at most the sum of absolute coefficients. Consequently each selected reading $`-v_i`$ has degree at most $`a`$ and logarithmic height at most

~~~math
          H=\frac{a^2}{s-2a-2a^2}\ln M+O_{a,L,s}(1).                 \tag{3}
~~~

## Count the small-height readings on the original orbit

For a fixed degree bound $`a`$, any orbit $`u y^i`$, $`0\le i<n`$, $`u\ne0`$, with $`y`$ of order $`r`$, has at most

~~~math
             C_a\big(1+H+Hn/\ln p+n/r\big)
~~~

sites admitting a nonzero algebraic reading of degree at most $`a`$ and logarithmic height at most $`H`$. The lifts and the places over $`p`$ may vary with the site. [Short-orbit height bound, (1)](how-many-small-height-readings-fit-in-a-short-orbit-of-powers.md)

Apply this to $`u=b-z`$, $`y=x^{-1}`$ and (3). Since $`\ln M\le\ln p`$ and $`n\asymp\ln p`$, we may first choose $`s`$ sufficiently large in terms of $`a,\eta`$ that the terms from the coefficient of $`\ln M`$ are at most $`\eta n/8`$. Fix $`L=\lceil4s/\eta\rceil`$ and take $`R>8C_a/\eta`$. The constant terms are at most $`\eta n/8`$ for large $`p`$. Thus there are fewer than $`\eta n/2`$ such readings, contradicting the common-center count whenever $`Cs\sqrt g\le\eta/4`$. This proves (1) for non-affine projectivities.

## The affine case gives a bounded-degree linear recurrence

Normalize an affine event to $`tZ+b\in[0,M)`$ with $`t\ne0`$. Fix $`L>4/\eta`$. If some direction has at most one hit of the event in every block, the same maximum-on-a-block estimate gives $`\mu(E)\le 1/L+C\sqrt g`$. For $`C\sqrt g\le\eta/4`$ and $`\mu(E)\ge\eta`$, each direction thus has some block with two hits. Subtracting the two readings gives $`t x^i=(k-k')/(j-j')\pmod p`$, where $`0<|j-j'|\le2L`$ and $`|k-k'|<M`$. With $`D=\mathop{\mathrm{lcm}}(1,\ldots,2L)`$ all $`Dtx^i`$ have integer readings $`y_i`$ of absolute value at most $`DM`$. Enlarge $`p_0`$ so that $`p>D`$.

Use the same fixed $`a`$ with $`(a+1)\delta>1`$. The rational matrix with consecutive rows $`(y_i,\ldots,y_{i+a})`$, $`0\le i<n-a`$, has rank at most $`a`$. Indeed its rank modulo $`p`$ is one, so every $`(a+1)`$-minor is divisible by $`p^a`$, while its size is at most $`(a+1)!(DM)^{a+1}<p^a`$. Choose a nonzero rational recurrence vector $`(c_0,\ldots,c_a)`$ in its kernel. Let $`u,v`$ be the first and last nonzero entries' indices. They are different because every $`y_i`$ is nonzero modulo $`p`$. Starting with $`w_j=y_{u+j}`$, $`0\le j<v-u`$, extend forward over $`\mathbb Q`$ using $`\sum_{j=u}^v c_j w_{i+j-u}=0`$. This infinite sequence agrees with $`y_{u+i}`$ for $`0\le i<n-a+v-u`$. Its monic least annihilating polynomial over $`\mathbb Q`$ has degree between one and $`a`$. Write $`G`$ for its primitive integer multiple. Applying the recurrence $`G`$ at index zero and reducing gives $`G(x)=0\pmod p`$, since $`y_{u+i}=D t x^{u+i}`$ modulo $`p`$ on the initial segment.

Put $`k=\lfloor n/2\rfloor`$. Every signed difference $`B`$ of two width-$`k`$ binary words with $`B(x)=0\pmod p`$ annihilates this same rational sequence. For $`0\le j<a`$ the integer $`(B(T)w)_j`$ has absolute value at most $`kDM<p`$ for large $`p`$, where $`T`$ shifts forward by one. All these entries are in the agreement range and are zero modulo $`p`$. The shifted sequence $`B(T)w`$ also satisfies the order-$`(v-u)`$ recurrence, so its initial $`a`$ zeros propagate. Thus $`G`$ divides $`B`$ over $`\mathbb Q`$.

If there is no nonzero such $`B`$, the first $`k`$ positions already give $`2^k`$ endpoints. Otherwise choose one and a primitive irreducible factor $`P`$ of $`G`$ with $`P(x)=0\pmod p`$. Since $`P`$ divides the signed polynomial $`B`$ with leading coefficient $`\pm1`$, it may be taken monic integral. All roots of $`B`$ have modulus less than two, by comparing the leading term with the finite geometric sum of all smaller powers. There are only finitely many such monic $`P`$ of degree at most $`a`$, by the elementary symmetric coefficient bounds. Take the order threshold $`R`$ larger than every integer $`m`$ with $`\varphi(m)\le a`$. A cyclotomic factor $`P=\Phi_m`$ would imply $`x^m=1`$, which is excluded. Since $`x\ne0`$, also $`P\ne T`$. By Kronecker's theorem each remaining $`P`$ has a root of modulus greater than one. Finiteness gives a single integer $`q=q(a)\ge1`$ such that some root $`\alpha`$ of each such $`P`$ has $`|\alpha|^q\ge2`$.

All binary sums at the positions $`0,q,2q,\ldots<k`$ are distinct at $`\alpha`$, by dominance of the last nonzero term of their difference. Any modular collision on these sites would give a polynomial divisible by $`G`$ and hence vanishing at $`\alpha`$. This proves $`Y\ge2^{\lceil k/q\rceil}`$ and completes (1). The theorem gives a concentration test at any fixed exponent below one. A proof of uniform exponential growth for multipliers lacking such concentration remains open.
