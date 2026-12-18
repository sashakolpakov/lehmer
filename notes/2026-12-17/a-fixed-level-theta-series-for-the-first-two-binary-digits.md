# A fixed-level theta series for the first two binary digits

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit $`\alpha`$ of degree $`d\ge4`$. In the basis $`1,\alpha,\ldots,\alpha^{d-1}`$ write $`C`$ for multiplication by $`\alpha^d`$, and put $`A=[I\ C]`$. A fair binary word on the first $`2d`$ powers gives the vector $`AX`$ for independent fair bits $`X_j`$. Each parity $`AX\bmod2`$ has probability $`2^{-d}`$ since the first block is the identity. For $`a\in(\mathbb Z/4)^d`$ let

~~~math
 K_a=\Pr(AX=a\bmod4\mid AX=a\bmod2).
~~~

There are holomorphic forms $`\Theta_a`$ of weight $`d`$ on the **same group $`\Gamma(256)`$ in every degree** with $`[q^{2d}]\Theta_a=2^d K_a`$. At $`\tau=i`$ the normalized values below recover the largest conditional probability in each parity class with logarithmic error less than $`10^{-20}d`$. This gives a sufficient modular test for $`\ln M(P)>1/2048`$. Two explicit Salem families in every even degree show what the transformation law alone leaves undetermined.

## The coefficient and its value on the imaginary axis

Write $`q=e^{2\pi i\tau}`$, $`u_j=\sum_{k\equiv j\bmod8}q^{k^2}`$, $`u=u_1`$ and $`v=u_3`$. Define

~~~math
 \Theta_a(\tau)=
 \sum_{\substack{z\in(\mathbb Z/4)^{2d}\\Az=a\bmod4}}
            \prod_{j=1}^{2d}u_{2z_j-1}(\tau),\qquad
 D_a(y)=\frac{\Theta_a(iy)}{2^d(u(iy)+v(iy))^{2d}}\quad(y>0).
~~~

For $`z_j=0,1`$ the factor equals $`u`$ and begins with $`q`$ with coefficient one. For $`z_j=2,3`$ it equals $`v`$ and begins with $`q^9`$. Hence the coefficient of $`q^{2d}`$ counts exactly the binary solutions. Each product is a coset theta series of $`(8\mathbb Z)^{2d}`$ with quadratic form $`Q(w)=\sum w_j^2`$. Its Gram matrix is $`128I`$ and its level is 256, since $`256(128I)^{-1}`$ is even integral and 256 is the least such positive multiplier. The even-rank theta transformation law is trivial on the principal congruence subgroup of this level. This proves modularity before taking extrema over polynomials or residues. [Theta transformation law and congruence kernel, §2](https://www.mathematik.tu-darmstadt.de/media/algebra/homepages/scheithauer/publications/invariants.pdf#page=2)

Put $`\rho=v(iy)/u(iy)`$. Take $`E`$ with $`2d`$ independent Bernoulli entries of parameter $`\rho/(1+\rho)`$. Writing each residue vector uniquely as $`X+2E`$ with binary entries and summing over $`X`$ gives $`D_a(y)=\mathbb E_E K_{a-2AE}`$. All these shifts preserve parity. For every $`r\in\mathbb F_2^d`$, positivity and the term $`E=0`$ yield

~~~math
 (1+\rho)^{-2d}\max_{a\equiv r\bmod 2}K_a
 \le \max_{a\equiv r\bmod 2}D_a(y)\le\max_{a\equiv r\bmod 2}K_a .      \tag{1}
~~~

At $`y=1`$ we have $`u\ge q`$ and $`v\le q^9/(1-q^{16})`$ since the first absolute indices in $`v`$ are $`3,5,11,13`$ and successive squared indices differ by at least 16. Thus $`2\ln(1+\rho)<10^{-20}`$. The full vector of values at this one point even determines every $`K_a`$ exactly. In a fixed parity class write $`a=r+2c`$ and take the Fourier transform in $`c\in\mathbb F_2^d`$. The convolution multiplies each Fourier coefficient at $`t`$ by

~~~math
 \left(\frac{1-\rho}{1+\rho}\right)^{|t|+|\bar C^{\mathsf T}t|},
 \qquad \bar C=C\bmod2,
~~~

where the exponent is the sum of two Hamming weights. All multipliers are nonzero at $`y=1`$.

## The measure implication and two families

If $`\ln M(P)\le1/2048`$, a rank estimate for the binary quadratic forms giving the second digit yields $`K_a\le(3/4)^{d/192}`$ for every $`a`$. Hence **one value $`D_a(y)>(3/4)^{d/192}`$ at any positive height proves $`\ln M(P)>1/2048`$**. This tests a positive gap below the degree-ten benchmark. [Second-digit estimate and proof](the-second-binary-carry-in-every-parity-fiber-of-two-power-bases.md)

Here are two classes realized by Salem polynomials in every degree $`d=2m\ge4`$.

* If $`P(T)\equiv T^{2m}+1\bmod4`$, then $`C=-I\bmod4`$. On the zero parity class the two words coincide, so $`K_0=1`$. The term $`E=0`$ gives $`D_0(1)\ge(1+\rho)^{-2d}>(3/4)^{d/192}`$.
* If $`P(T)\equiv T^{2m}-3T^m+1\bmod4`$, then $`C`$ splits modulo four into $`m`$ identical two-coordinate blocks by exponent modulo $`m`$. In the basis $`1,s`$ with $`s=T^m`$ the columns of each block are $`(-1,3)`$ and $`(-3,8)`$, since $`s^2=3s-1`$. Fix the parity $`(r_1,r_2)`$ in a block. The two bits $`v_1,v_2`$ in its second word remain independent and fair, and the parity determines its first word. Subtract the binary representative of the parity from the output, divide by two, and reduce modulo two. The first coordinate of this second digit is one at just $`(v_1,v_2)=(0,1)`$ when $`r_1=0`$, and at just $`(1,0)`$ when $`r_1=1`$. Its second coordinate is $`r_2v_1`$. The largest atom is therefore $`3/4`$ for $`r_2=0`$ and $`1/2`$ for $`r_2=1`$. Independence over the blocks gives $`\max_a K_a=(3/4)^m`$. By (1) every $`D_a(y)`$ is at most $`(3/4)^m`$, at every height.

To realize the classes, let the monic Dickson polynomial satisfy $`D_m(T+T^{-1})=T^m+T^{-m}`$. Choose $`c=0`$ or $`c=3`$. We construct a monic polynomial $`F(Y)`$ of degree $`m`$ with

~~~math
 F(Y)\equiv D_m(Y)-c\pmod4,\qquad
 F(Y)\equiv (Y-2)^m+3\pmod9.
~~~

Take $`B(Y)=U_{m-1}(Y/2)`$, the monic integral Chebyshev polynomial with simple roots $`2\cos(j\pi/m)`$ for $`1\le j<m`$. Set $`F=(Y-R)B+E_0`$, where $`R`$ is a positive multiple of 36. The Chinese remainder theorem lets us fix $`E_0`$ of degree less than $`m`$ once for all such $`R`$. Choose disjoint small real intervals about the roots of $`B`$ inside $`(-2,2)`$. The limit $`F/R\to-B`$ gives opposite signs at the endpoints of each interval for large $`R`$. There are $`m-1`$ bounded real roots, and the remaining root tends to positive infinity by the sum of the roots. Put $`P(T)=T^m F(T+T^{-1})`$. Modulo three it equals $`(T-1)^{2m}`$, and $`P(1)\equiv3\bmod9`$, so $`P(T+1)`$ is Eisenstein at three. Thus $`P`$ is irreducible with one reciprocal real pair off the unit circle and every other root on the circle. Its expanding root is a Salem number. No two distinct roots have root-of-unity quotient, since an automorphism taking one of them to the unique expanding root would give a different root of the same expanding modulus.

Both families have an expanding root tending to infinity with $`R`$. The dispersed family shows that fixed-level modularity and the Salem signature together cannot force the concentration test. Whether small-measure candidates can be excluded uniformly remains open. For the generating function formed after minimizing the score, the separate parity product equals $`\Delta(\tau)/\Delta(31\tau)`$ if the benchmark survives and has a finite Euler product after a drop. [Modularity of the minimized score selector](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)
