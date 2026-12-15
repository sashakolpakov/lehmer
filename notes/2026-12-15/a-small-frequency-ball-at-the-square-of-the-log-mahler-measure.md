# A small frequency ball at the square of the log Mahler measure

At an odd prime $`p`$ and a scalar root $`x\in\mathbb F_p^\times`$ of a monic irreducible integer unit polynomial $`P`$, let $`d=\deg P`$ and $`H=\log M(P)>0`$. Write $`\|t\|`$ for distance to the nearest integer. At width $`m\ge d`$, set

~~~math
 F_{p,x,m}(u)=p^{-1}\#\left\{h\bmod p:
       \sum_{j=0}^{m-1}\|h x^j/p\|^2\le m u\right\},\qquad u>0 .
~~~

The uniform estimate below allows $`P`$ to vary. For $`m=\lceil\log_2p\rceil`$, suppose $`H\to0`$ and $`d\log m=o(mH)`$. Then

~~~math
             -\frac{\log F_{p,x,m}(H^2)}{m}=(1+o(1))H .
~~~

More precisely the Gaussian bound gives a lower estimate on this exponent of $`H-H^2(\log(1/H)+\log\log(1/H)+O(1))`$. The opposite estimate has an explicit dimension cost. For each fixed $`P`$ with $`0<H<\log2`$, at its reducing primes the limiting upper and lower exponents as $`u\downarrow0`$ both equal $`H`$. The prime-field counts use the original consecutive powers. The arithmetic conclusion relies on the stated lift or on a fixed source.

## Finite upper estimate for the fraction of frequencies

For $`s>0`$, put $`\Theta(s)=\sum_{k\in\mathbb Z}e^{-sk^2}`$. Choose $`w>0`$, set $`v=\pi^2/w`$ and take any integer $`B\ge1`$ with

~~~math
                    d\log(mB)+(m-1)H<\log p .
~~~

Then

~~~math
 F_{p,x,m}(u)\le e^{wmu}
 \left[
 \frac{\Theta(ve^{2H})^{m-d}}{\Theta(v)^m}
 +\frac{2m e^{-v(B+1)^2}}{1-e^{-v(2B+3)}}
 \right] .
~~~

Indeed take independent integer digits $`Z_j`$ with mass proportional to $`e^{-v k^2}`$. Poisson summation and pairing opposite dual indices give the pointwise inequality

~~~math
 \mathbb E e^{2\pi i t Z_j}
   = e^{-w t^2}\frac{\sum_k e^{-wk^2}\cosh(2wkt)}{\Theta(w)}
   \ge e^{-w t^2},\qquad |t|\le 1/2 .
~~~

The characteristic function is everywhere positive. Fourier inversion at zero bounds the return probability below by $`e^{-wmu} F_{p,x,m}(u)`$. For a return with all $`|Z_j|\le B`$, write $`Q(T)=\sum_{j<m}Z_jT^j`$. If $`P\nmid Q`$, the common root modulo $`p`$ forces the nonzero integer $`\mathop{\mathrm{Res}}(P,Q)`$ to be divisible by $`p`$, whereas its absolute value is at most $`(mB)^d e^{(m-1)H}<p`$. Thus each such return vanishes over a complex root of $`P`$. The probability of leaving the cap is bounded by the displayed geometric tail, summing over the $`m`$ digits.

The lattice of integer relations at the complex root has basis the $`m-d`$ consecutive shifts of $`P`$. Every squared Gram–Schmidt length of these coefficient vectors is at least $`e^{2H}`$. Subtraction of earlier shifts leaves $`P`$ times a monic real polynomial, so Jensen and Parseval give this bound. In orthogonalized coordinates each squared component is its squared length times a translated cofactor coordinate squared. Sum out the coordinates beginning with the first shift. Each translated Gaussian sum is at most its centered value by Poisson summation. This gives the first term in brackets, also when $`m=d`$. [Gaussian bound for the integral relation lattice](reading-the-dyadic-degree-from-ordinary-binary-partitions-in-one-prime-cycle.md#binary-collisions-for-two-different-factors)

For the asymptotic conclusions replace $`m-d`$ by $`m`$ for an upper estimate of this first term. Using $`\Theta(v)=\sqrt{\pi/v}\,\Theta(\pi^2/v)`$, its logarithm divided by $`m`$, including the prefactor, is

~~~math
               -H+wu+\log\Theta(we^{-2H})-\log\Theta(w).
~~~

For $`0<H\le1`$ and $`0<u\le H/e`$, put $`L=\log(H/u)`$ and $`w=e^{2H}(L+\log(1+L))`$. The last two theta terms differ by $`O(u)`$ uniformly. Indeed for $`s\ge1`$ the logarithmic derivative $`|s\Theta'(s)/\Theta(s)|`$ is at most $`C s e^{-s}`$ with an absolute constant, by summing $`k^2e^{-s(k^2-1)}`$. Integrate on the interval $`we^{-2H}\le s\le w`$ in $`\log s`$. Its length is $`2H`$ and $`we^{-2H}=L+\log(1+L)`$. This proves the stated error.

At the full prime width under $`d\log m=o(mH)`$ and $`H\to0`$, take $`B=m`$ and $`u=H^2`$. The norm condition holds eventually. Also $`H\gg(\log m)/m`$ eventually, giving $`w=O(\log m)`$. The Gaussian tail in brackets is at most $`e^{-c m^2/\log m}`$ for large $`m`$ and an absolute $`c>0`$, whereas $`[\Theta(ve^{2H})/\Theta(v)]^m\ge e^{-mH}`$ by Poisson summation. Consequently the tail changes the normalized logarithm by $`o(H^2)`$. Now $`wu=e^{2H}H^2(\log(1/H)+\log(1+\log(1/H)))`$. This gives the sharper exponent stated above.

## Finite lower estimate for the same ball

Let $`v_j\in\mathbb Z^d`$ be the power-basis coordinates of $`\alpha^j`$ at a complex root $`\alpha`$ of $`P`$. Set $`G=\sum_{j<m}v_jv_j^{\mathsf T}`$. The first $`d`$ columns are the standard basis and hence $`G\ge I`$. With $`V_d`$ the volume of the Euclidean unit ball in dimension $`d`$,

~~~math
 F_{p,x,m}(u)\ge
 V_d\left(\frac{\min(1,\sqrt{mu})}{2\sqrt m}\right)^d e^{-(m-1)H}.
~~~

In fact take the $`p`$ points $`(h,hx,\ldots,hx^{d-1})/p`$ on the real $`d`$-torus. The map $`t\mapsto(v_j\cdot t)_{j<m}`$ sends them to the frequency trajectories in the definition. Put $`r=\min(1,\sqrt{mu})/2`$. The ellipsoid $`t^{\mathsf T}Gt\le r^2`$ embeds in the torus up to a set of measure zero, since $`G\ge I`$ and $`r\le1/2`$. The mean number of the $`p`$ points in a translate of this ellipsoid equals $`pV_dr^d/\sqrt{\det G}`$. From a translate attaining at least the mean, subtract one of its marked points. The differences are distinct marked points and their coordinate readings have total squared circular distance at most $`4r^2\le mu`$.

Let $`V`$ be the matrix with columns $`v_j`$. The Vandermonde matrix for the distinct conjugates $`\alpha_i`$ multiplies $`V`$ to $`(\alpha_i^j)_{i,j}`$. The squared modulus of its determinant is the absolute value of the nonzero integer discriminant of $`P`$. Hadamard's inequality on the Gram matrix of the rows of $`(\alpha_i^j)`$ thus gives

~~~math
 \sqrt{\det G}\le\prod_i\left(\sum_{j\lt m}|\alpha_i|^{2j}\right)^{1/2}
                \le m^{d/2}e^{(m-1)H}.
~~~

This proves the finite bound. At $`u=H^2`$ the loss in its normalized logarithm is $`O(d\log m/m)=o(H)`$ in the varying-source regime above: use $`V_d\ge(2/\sqrt d)^d`$ and $`H\gg(\log m)/m`$. At a fixed $`P`$ and fixed $`u>0`$ the same loss tends to zero. The upper estimate for fixed $`P`$ uses $`B=m`$ and the same $`w`$ for all sufficiently small fixed $`u`$. The cap condition follows from $`H<\log2`$, the tail is negligible as $`p\to\infty`$, and $`wu+O(u)\to0`$ as $`u\downarrow0`$. In particular both iterated endpoint limits, taking either the upper or lower limit through reducing primes first and then $`u\downarrow0`$, equal $`H`$.

## Relation to ordinary subset sums and shorter widths

At the varying marks of the theorem let $`Y_m(x)`$ count the ordinary binary sums. The cap condition transfers every binary collision at this width to the same algebraic source. Its known min-entropy lower bound gives $`m^{-1}\log Y_m(x)\ge H+O(H^2)`$ as $`H\to0`$. The embedding-box upper bound gives $`m^{-1}\log Y_m(x)\le H+O(d\log(2m)/m)`$. For the upper bound one scales each conjugate coordinate by $`\max(1,|\alpha_i|)^{-(m-1)}`$. Distinct endpoints are separated in the sup norm by at least $`e^{-(m-1)H/d}`$ by their nonzero integral norm, while every coordinate has magnitude at most $`m`$. The packing estimate in real and complex coordinates has an absolute implied constant. Thus $`F_{p,x,m}(H^2)=Y_m(x)^{-1+o(1)}`$ here. [Finite native min-entropy inequality and the embedding-box estimate](../2026-12-12/reading-the-slow-subset-sum-rate-from-two-circular-intervals.md#recovering-the-leading-rate)

At the shorter width $`m=\lfloor\log_2\lceil\log_2p\rceil\rfloor`$ the norm condition with $`B=m`$ holds for every marked irreducible factor of any nonzero binary collision at that width, for all sufficiently large $`p`$. Such a factor is a unit after stripping a monomial from the collision. Its degree is less than $`m`$ and $`H\le(\log m)/2`$ by Parseval, Jensen and multiplicativity. The left side of the norm condition is therefore at most $`(5/2)m\log m`$. With $`\mathop{\mathrm{ord}}_p(x)>2m^2`$, cyclotomic factors cannot be marked, since their order $`r`$ satisfies $`r\le2\varphi(r)^2`$. This removes the degree restriction from the finite Gaussian upper comparison at the shorter width. The cost in the opposite bound still depends on $`d`$. Choosing reducing primes separately and sufficiently large for each fixed source also makes the dimension cost negligible before varying the source. No uniform control of that cost at all slowly growing prime multipliers follows here.

## A comparison at every sufficiently slow full-width multiplier

Return to $`n=\lceil\log_2p\rceil`$, with $`x`$ of order at least $`n`$, and put $`g=n^{-1}\log Y_n(x)`$. For all sufficiently large primes and all sufficiently small $`g`$, the measured-rank lifting theorem supplies a particular marked nontorsion polynomial $`P`$ as in the preceding sections, with $`H=O(g)`$, and a cutoff $`\lambda\ge c/g`$ for an absolute $`c>0`$. Define the width-$`n`$ lattices

~~~math
 L=\{Q\in\mathbb Z[T]_{\lt n}:Q(x)=0\bmod p\},\qquad
 L_P=\{Q\in\mathbb Z[T]_{\lt n}:P\mid Q\}.
~~~

Use the coefficient Euclidean norm and write $`Z_v(B)=\sum_{z\in B}e^{-v\|z\|^2}`$. At every $`v>0`$ the Gaussian masses at this same width satisfy

~~~math
  1\le \frac{Z_v(L)}{Z_v(L_P)}
     \le\left(1-\exp\left[-\frac{v e^{2\lambda}}{2\pi e}\right]\right)^{-n}.      \tag{1}
~~~

In particular the cap on integer digits and the condition $`d\log(nB)+(n-1)H<\log p`$ can both be removed from the **upper** estimate for $`F_{p,x,n}`$. With $`w=\pi^2/v`$, that estimate becomes

~~~math
 F_{p,x,n}(u)\le e^{wnu}
       \frac{\Theta(ve^{2H})^{n-d}}{\Theta(v)^n}
       \left(1-\exp\left[-\frac{v e^{2\lambda}}{2\pi e}\right]\right)^{-n}.
~~~


To verify (1), let $`V_n`$ be the span of the primitive sublattice minimizing log covolume minus $`\lambda`$ times rank, taking maximal rank among ties, in the width-$`n`$ relation lattice. Its orthogonal projection $`\Gamma=\mathop{\rm proj}_{V_n^\perp} L`$ is a lattice in its span because $`V_n`$ is rational. Every rank-$`j>0`$ sublattice of $`\Gamma`$ has covolume at least $`e^{\lambda j}`$ by the defining minimization; lifts of a basis, adjoined to a basis of $`L\cap V_n`$, multiply the two covolumes. The low space $`V_n`$ embeds by padding into the later low space of multiples of the polynomial whose marked factor is $`P`$. Thus $`L\cap V_n\subseteq L_P\subseteq L`$, using the original width and the same marked factor in both inclusions. The order condition in this application follows from $`b\log2\le ng`$, where $`b`$ is the largest size of a dissociated mask and the lifting theorem requires order greater than an absolute multiple of $`b`$. [Lifting, cutoff and factor at the original width](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) · [Padding of the low subspace and the projected lattice](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank)

In each fiber over $`y\in\Gamma`$, the Gaussian sum is at most $`e^{-v\|y\|^2}Z_v(L\cap V_n)`$ by orthogonality and the centered maximum for a translated lattice Gaussian. Apply the weakly stable lattice Gaussian bound to $`e^{-\lambda}\Gamma`$ in its span, at $`s^2=\pi e^{-2\lambda}/v`$. The bound is $`(1-e^{-1/(2es^2)})^{-\dim\Gamma}`$, and $`\dim\Gamma\le n`$. Summing the fibers proves (1); the lower inequality is the inclusion of $`L_P`$ in $`L`$. The estimate for $`F`$ follows by Fourier inversion and the Gram–Schmidt bound above. [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/html/2610.29238v2#S4.E6)

For example put $`D=\log(1/g)`$, $`u=g^2`$, $`w=e^{2H}(D+\log(1+D))`$, and $`v=\pi^2/w`$. Then uniformly as $`g\to0`$,

~~~math
 -\frac1n\log F_{p,x,n}(g^2)
 \ge H+\frac dn\log\Theta(ve^{2H})
     -g^2\big(\log(1/g)+\log\log(1/g)+O(1)\big).
~~~

Indeed the added logarithmic cost per position in (1) is $`o(g^A)`$ for each fixed $`A>0`$. The Poisson correction $`\log\Theta(we^{-2H})-\log\Theta(w)`$ is $`O(Hg)=O(g^2)`$ by the derivative estimate above. This one-sided estimate includes every sufficiently slow eligible mark at the original width. A matching formula when the dimension term is large remains open.
