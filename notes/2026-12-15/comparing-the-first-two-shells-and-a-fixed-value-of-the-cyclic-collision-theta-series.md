# Two adjacent coefficients and a fixed value of the cyclic collision theta series

Let $`p`$ be an odd prime, let $`a_j=x^j\in C_p`$ for $`0\le j<m`$, and let $`Y`$ count their distinct binary subset sums. Put $`C=\Pr(U=U')`$ for the endpoints of two independent fair binary words. For $`h=(a,-a)`$ take the weight-$`m`$ theta series

~~~math
 F(q)=\sum_{\substack{v\in(2\mathbb Z+1)^{2m}\\h\cdot v=0\bmod p}}q^{\|v\|^2},
 \qquad R_0=[q^{2m}]F=4^m C,\qquad R_1=[q^{2m+8}]F.
~~~

There are two ways to detect growth. A deficit in the ratio of the first two possible coefficients gives

~~~math
 0\le 1-\frac{R_1}{2mR_0}\le \frac4m\log(1/C)\le \frac4m\log Y.       \tag{1}
~~~

Alternatively the normalized value of the entire modular form at a single positive real nome measures the collision exponent in both directions. Write $`Z(t)=\sum_{v\in2\mathbb Z+1}e^{-tv^2}`$, $`D_t=F(e^{-t})/Z(t)^{2m}`$ and $`s=\log(1/C)`$. For every $`t>0`$,

~~~math
 s\le -\log D_t\le \left(1+2\sum_{r\ge1}\operatorname{sech}^2(4rt)\right)s.       \tag{2}
~~~

At $`t=1`$ the upper factor is less than $`1+8/(e^8-1)<1.003`$. All these inequalities also hold for arbitrary lists in $`C_p`$. An exponential upper bound on $`C`$ gives exponential support by Cauchy–Schwarz. In the converse direction the dissociated-mask and Sauer–Shelah bounds imply an exponential upper bound on $`C`$ whenever $`\log Y/m`$ is bounded away from zero. Hence at any fixed $`t>0`$, exponential decay of $`D_t`$ is equivalent to positive exponential growth of the ordinary sums. [Modularity, first-shell identity and support comparison](the-first-coefficient-of-a-modular-form-for-cyclic-subset-collisions.md#the-coefficient-and-the-subset-count)

## The adjacent coefficient

For $`b\in C_p`$ set $`w_j=2\pi b a_j/p`$ and $`f(b)=\prod_j\cos^2 w_j`$. Character orthogonality for the uniform signs in the first shell gives $`C=p^{-1}\sum_b f(b)`$. This uses angles $`2\pi b a_j/p`$ for odd signs. For original zero-one digits the angles are $`\pi b a_j/p`$ and the same answer follows by permuting the frequencies by two. Since $`p`$ is odd, no cosine vanishes at these frequencies. Define a probability law $`\nu(b)=f(b)/(pC)`$.

The second shell has exactly one entry of absolute value three and all other entries of absolute value one. Replacing that entry averages the same sign and replaces one cosine by $`\cos(3w_j)`$. Either half of the vector can contain the replaced entry. Consequently

~~~math
 \frac{R_1}{2mR_0}=1-\frac4m\mathbb E_\nu\sum_{j<m}\sin^2 w_j,
~~~

since $`\cos(3w)/\cos w=1-4\sin^2w`$. Now $`\sum_j\sin^2w_j\le-\log f(b)`$. Relative entropy against the uniform law gives $`\mathbb E_\nu[-\log f]=s-D(\nu\|\mathrm{unif})\le s`$. This proves (1).

This deficit occurs at almost full width for most multipliers at **every** prime. Put $`n=\lceil\log_2p\rceil`$. Averaging $`R_1/(2mR_0)`$ over $`x\ne0`$ gives at most $`(m-1)2^m/(p-1)`$, since $`R_0\ge2^m`$ from the diagonal pairs. Indeed, each of the $`2m4^m`$ candidate vectors in the second shell defines a nonzero polynomial in $`x`$ of degree less than $`m`$. At the changed site its coefficient belongs to $`\{-4,-2,2,4\}`$, which excludes zero at every odd prime. Count its at most $`m-1`$ roots. At $`m=n-\lceil3\log_2 n\rceil`$, all but $`O(p/n)`$ multipliers therefore satisfy $`R_1/(2mR_0)\le1/n`$ for large $`p`$. From (1) the original $`n`$ sites have at least $`\exp((1-1/n)m/4)`$ endpoints at each such multiplier.

At full width $`n`$ the deficit can tend to zero even when every residue is attained. For $`x=2`$ put $`r`$ equal to the least absolute residue of $`2b`$. The cosine product telescopes to $`f(b)=[\sin(\pi 2^n r/p)/(2^n\sin(\pi r/p))]^2`$ for $`r\ne0`$. Thus $`f(b)\ll(1+r^2)^{-1}`$ also at zero. Since $`pC\ge1`$, the same upper bound holds for $`\nu(b)`$. Splitting at $`2^j=p/|r|`$ shows $`\sum_{j<n}\sin^2(\pi 2^j r/p)\ll1+\log(1+|r|)`$, using a geometric sum below the split and counting terms above it. Its $`\nu`$-mean is bounded, so the ratio is $`1-O(1/n)`$, while binary radix two gives $`Y=p`$.

## Jacobi's product at a positive nome

The characteristic function of one odd digit with mass proportional to $`e^{-tv^2}`$ is $`\theta_2(w,e^{-4t})/\theta_2(0,e^{-4t})`$. The product formula gives

~~~math
 \frac{\theta_2(w,e^{-4t})}{\theta_2(0,e^{-4t})}
       =\cos w\prod_{r\ge1}(1-c_r\sin^2w),\qquad
 c_r=\frac{4e^{-8rt}}{(1+e^{-8rt})^2}=\operatorname{sech}^2(4rt).
~~~

Indeed each normalized product factor is $`(1+2e^{-8rt}\cos(2w)+e^{-16rt})/(1+e^{-8rt})^2`$. [Jacobi's product for the second theta function, DLMF 20.5.2](https://dlmf.nist.gov/20.5.E2)

The two equal copies of the list square these real characteristic functions in the Fourier formula for $`D_t`$, the probability of the zero congruence under the independent odd digits. For $`0\le u<1`$ and $`0\le c\le1`$, concavity gives $`\log(1-cu)\ge c\log(1-u)`$. Applying this at each factor bounds the squared product at the frequency $`b`$ between $`f(b)^{1+2\sum c_r}`$ and $`f(b)`$. Jensen's inequality after averaging over $`b`$ proves (2). The numerical estimate follows from $`c_r<4e^{-8rt}`$. Also $`2\sum c_r\le1/(2t)`$ by integral comparison for the decreasing function $`\operatorname{sech}^2(4tu)`$.

## A single algebraic value at the square torus

At $`z=i`$ the nome is $`q=e^{-2\pi}`$. For every list and every width, the positive real algebraic number $`D_{2\pi}`$ obeys

~~~math
 \frac{-\log D_{2\pi}}{1+8/(e^{16\pi}-1)}
        \ \le\ -\log C\ \le\ -\log D_{2\pi}.
~~~

The relative factor is less than $`1+2\cdot10^{-21}`$, independently of the dimension. Moreover at a fixed odd prime $`p`$ all widths and lists give values in the single real field $`\mathbb Q(j(16p^2i))`$. Its degree is $`8p(p-\chi_{-4}(p))`$, where $`\chi_{-4}(p)`$ is $`1`$ or $`-1`$ according as $`p`$ is $`1`$ or $`3`$ modulo four.

To prove this, take the quotient of $`F(q)`$ by $`(\sum_{v\text{ odd}}q^{v^2})^{2m}`$ as a function of $`z`$. Both numerator and denominator are sums, by inclusion and exclusion, of full-rank lattice theta series. Each lattice contains $`2p\mathbb Z^{2m}`$. If $`B`$ is an integral basis matrix with basis vectors in the columns, its even Gram matrix is $`2B^{\mathsf T}B`$. Then $`D=2pB^{-1}`$ is integral and $`16p^2(2B^{\mathsf T}B)^{-1}=2DD^{\mathsf T}`$ is even integral. All the theta series have weight $`m`$ on $`\Gamma_0(16p^2)`$ with the same character, because the Gram determinants are squares and have no prime factors away from $`2p`$. The quotient is a modular function there with rational Fourier coefficients, finite at $`i`$. The comparison of logarithms is (2) at $`t=2\pi`$. [Lattice theta transformation and character, Voight, §40.4](https://jvoight.github.io/quat-book.pdf#page=764)

For $`N=16p^2`$ this modular function is rational over $`\mathbb Q`$ on $`X_0(N)`$ by the rational expansion at infinity. The point represented by $`i`$ has residue field $`\mathbb Q(j(Ni))`$. Indeed its pair of $`j`$-invariants is $`(1728,j(Ni))`$, and there is a unique geometric point over that pair. To see uniqueness, realize the source lattice as $`\mathbb Z[i]`$ and the target as $`\mathbb Z+Ni\mathbb Z`$. A complex scalar carrying the former into the latter belongs to $`N\mathbb Z[i]`$, by testing its action on $`1,i`$. For the scalar $`N(a+bi)`$ the degree of the isogeny is $`N(a^2+b^2)`$. All maps of degree $`N`$ therefore differ by a source automorphism and have cyclic kernel. The uniqueness gives the asserted residue field in characteristic zero. The CM class polynomial and the order class-number formula give its degree as $`N(1-\chi_{-4}(p)/p)/2`$. [Rational model of the modular curve, Loeffler](https://warwick.ac.uk/fac/sci/maths/people/staff/david_loeffler/teaching/modularcurves/lecture_notes.pdf#page=9) · [Ring class fields and CM, Sutherland](https://math.mit.edu/classes/18.783/2023/LectureNotes21.pdf) · [Order class-number formula, Theorem 9](https://www.math.columbia.edu/~chaoli/docs/MinorThesis3.html)

If $`h\cdot h=0\bmod p`$, the same values lie in $`\mathbb Q(j(16pi))`$, of degree $`8(p-\chi_{-4}(p))`$. Indeed at $`p`$ each constrained lattice has dot-product dual $`\mathbb Z_p^{2m}+p^{-1}\mathbb Z_p h`$ for any integral lift of the normal. Multiplication of the dual pairing by $`p`$ makes it integral when $`p\mid h\cdot h`$. Since $`p`$ is odd this gives local level dividing $`p`$ for the even Gram matrix. The even-coordinate restrictions only affect the local level at two. For a power list with $`x^2\ne1`$, the condition is precisely $`x^{2m}=1`$ by the geometric-sum formula. The field description specifies the real embedding in the displayed inequality. An exponential upper bound at this embedding for every eligible $`x`$ is still open.

## A growth test using integer representatives of bounded quadratic cost

For $`u\in C_p`$ define $`\rho(u)^2=\min\{\|w\|^2:w\in\mathbb Z^{2m},\ h\cdot w=u\pmod p\}`$, taking infinity for an empty coset. This is the minimum of $`\sum_j\lceil l_j^2/2\rceil`$ over ordinary signed integer coefficients $`l_j`$ with $`\sum l_j a_j=u`$, by splitting the difference $`l_j`$ as evenly as possible over the two copies of the site. Write $`N(B)=\#\{u:\rho(u)^2\le B\}`$. Then at every prime and every width

~~~math
 \log N(B)\le s+2\sqrt{2Bs},\qquad
 \log Y\ge s\ge\big(\sqrt{2B+\log N(B)}-\sqrt{2B}\big)^2.           \tag{3}
~~~

For each represented $`u`$ pick a minimizing $`w`$. Translation by $`2w`$ sends odd zero-congruence vectors bijectively onto odd vectors of syndrome $`2u`$. Their Gaussian mass is at least $`e^{-4t\rho(u)^2}F(e^{-t})`$ because averaging the exponentials for $`v`$ and $`-v`$ gives the extra factor $`\cosh(4t\langle v,w\rangle)\ge1`$. These cosets are disjoint as $`u`$ varies since $`p`$ is odd. Summing and applying (2) gives

~~~math
 N(B)e^{-4tB}\le\sum_u e^{-4t\rho(u)^2}\le D_t^{-1}
              \le \exp\big((1+1/(2t))s\big).
~~~

Optimizing over $`t>0`$ proves (3), with zero parameters covered by limits. In particular, if $`e^{\delta m}`$ residues have integer representations of cost at most $`Km`$, then the ordinary binary support on those same $`m`$ sites has logarithm at least $`m(\sqrt{2K+\delta}-\sqrt{2K})^2`$. Individual signed coefficients in the hypothesis may grow with $`m`$. Establishing a positive rate for every eligible multiplier still requires a uniform lower bound on the number of represented residues, or another uniform estimate on the theta series.

## Short representations of one orbit under doubling

At the original width $`n=\lceil\log_2p\rceil`$, choose any nonzero $`b\in C_p`$ and any $`I\subseteq\{0,\ldots,n-2\}`$ of size $`k`$. Put $`B_I=\sum_{j\in I}\rho(b2^j)^2`$. Then at every prime and for every multiplier,

~~~math
 \log Y\ \ge\ \left(\sqrt{2B_I+k\log2}-\sqrt{2B_I}\right)^2.           \tag{4}
~~~

In particular a positive fraction of the orbit with bounded average quadratic cost gives a positive exponential rate. The integer representations at different orbit points may use the same original positions arbitrarily often.

To prove this, choose minimizing lifts $`w_j`$, and put $`V=\sum_{j\in I}\epsilon_j w_j`$ for independent uniform signs. Its expected squared norm is $`B_I`$. Its $`2^k`$ syndromes are distinct, since binary subset sums of the selected powers of two range from zero to at most $`2^{n-1}-1<p`$, and passing to signed digits permutes residues by an invertible affine map. Therefore
~~~math
 \sum_u e^{-4t\rho(u)^2}\ \ge\ 2^k\mathbb E e^{-4t\|V\|^2}
                   \ \ge\ 2^k e^{-4tB_I}.
~~~
The Gaussian upper bound in the preceding section, followed by the same optimization, proves (4). It holds for any $`k`$ residues whose binary subset sums are all distinct. In the opposite direction, if the original collision exponent is $`s=o(n)`$, then at every nonzero $`b`$ the cost of representing any $`k\gg s`$ of these orbit points satisfies $`B_I\ge(k\log2-s)^2/(8s)`$.
