# The first poles of the cyclic resultant zeta function

For a monic irreducible reciprocal polynomial $P$ of a nontorsion algebraic unit, put $M=M(P)$, $H=\log M$, and define
~~~math
 R_n=|\operatorname{Res}(P,T^n-1)|,\qquad
 Z_P(x)=\exp\!\left(\sum_{n\ge1}\frac{R_n}{n}x^n\right).
~~~
This is the rational Artin–Mazur zeta function of the torus automorphism induced by the companion matrix of $P$. The number of points fixed by its $n$th iterate is $|\det(I-A^n)|=R_n$. Rationality and the exterior-power formula are classical. The local modular forms for the cyclic resultants supply its input via $\log R_n=\sum_\ell v_\ell(R_n)\log\ell$. [Baake, Lau and Paskunas, Theorem 1](https://arxiv.org/pdf/0810.1855#page=4) · [Local modular forms for the cyclic resultants](the-exact-modular-level-of-the-prime-parts-of-cyclic-resultants.md#the-finite-discriminant-quotient)

The first positive real pole is at $x=1/M$. For a Salem polynomial of degree $d=2g$, its order is $2^{g-1}$. On the whole circle $|x|=1/M$ the total pole order and total zero order are each $2^{d-3}$. Their signed count vanishes, but every positive angular Fourier harmonic of the signed divisor is strictly negative. Its first harmonic has magnitude
~~~math
                      \frac{|P(1)|}{4\sinh^2(H/2)}.                    \tag{1}
~~~
Thus a small Salem gap forces a large angular signal even when the unweighted annular count cancels.

## The multiplicity at the positive real pole

Let $u_1,\ldots,u_s$ be one from each conjugate pair of roots on the unit circle and let $B$ be the multiset of the roots outside the circle. Each $u_j$ has infinite order. The roots inside the circle form the reciprocal multiset of $B$. Consequently
~~~math
 \frac{R_n}{M^n}
  =\prod_{\beta\in B}|1-\beta^{-n}|^2\,
         \left|\prod_{j=1}^s(1-u_j^n)\right|^2 .
~~~
In the integral group ring of $\Gamma=\langle u_1,\ldots,u_s\rangle\subset S^1$, expand
~~~math
          \prod_{j=1}^s(1-[u_j])=\sum_{v\in\Gamma}c_v[v],
          \qquad a_w=\sum_{v/v'=w}c_vc_{v'} .
~~~
The sums have finite support. The last squared product in the preceding display is $\sum_w a_w w^n$. The exterior factor is one plus a finite integer linear combination of powers of numbers of modulus strictly less than one. Hence the coefficient $R_n$ is a finite integer linear combination of exponential sequences, and the terms on its largest radius are precisely $a_w(Mw)^n$ with $a_w\ne0$. Exponentiating the generating series gives the factors $(1-Mwx)^{-a_w}$ there, with all the remaining factors at strictly larger $|x|$. In particular
~~~math
 \operatorname{pole\ order}_{x=1/M} Z_P
   =a_1=\sum_v c_v^2
   =\lim_{t\uparrow1}(1-t)\sum_{n\ge1}R_n M^{-n}t^n .                \tag{2}
~~~
For the limit use $(1-t)\sum_{n\ge1}(tw)^n\to\mathbf1_{w=1}$ on the unit circle and apply it to the finite expansion. Poles are counted after cancellation.

If $r$ is the torsion-free rank of $\Gamma$, the integer in (2) is at least $\max(s+1,2^r)$. To see the first bound, project to the torsion-free quotient and choose an integral linear functional on that lattice nonzero at every image of $u_j$. The resulting Laurent polynomial $\prod_j(1-X^{e_j})$ has a zero of order exactly $s$ at one. A nonzero Laurent polynomial supported at $b$ distinct exponents can have zero order at most $b-1$ there, by applying the Vandermonde determinant to the first $b$ powers of $X\,d/dX$. Each surviving coefficient of the projection requires an original nonzero integer coefficient, giving $a_1\ge s+1$.

For the second bound, project to the torsion-free lattice and write $v_j$ for the image vectors. The hyperplanes perpendicular to $r$ independent $v_j$ already divide the dual space into $2^r$ open cones. Refine this arrangement by the other hyperplanes. Each chamber exposes the unique maximizing vertex of the sum of segments $\sum_j[0,v_j]$, obtained by taking the positive endpoint of every segment on which the functional is positive. Different chambers expose different vertices: the maximum is strict in every summand, and the sign pattern determines that choice. Each such vertex has coefficient $\pm1$ in $\prod_j(1-X^{v_j})$ by the same uniqueness. Hence at least $2^r$ nonzero integer coefficients were present before projection. When $s=0$, the empty product gives $a_1=1$.

More generally the signed divisor on the first circle, with zeros positive, assigns weight $-a_w$ at angle $\arg(w^{-1})$. Its total mass is zero if $s>0$, since $\sum_w a_w=(\sum_v c_v)^2=0$. For $h\ge1$ its Fourier coefficient, with convention $e^{-ih\theta}$, is
~~~math
                    -\sum_w a_w w^h=-\prod_j|1-u_j^h|^2<0 .          \tag{3}
~~~
This argument permits arbitrary multiplicative relations between the unit-circle pairs.

## Every point on the first circle for a Salem polynomial

Let $z_1=M>1$, and take $z_2,\ldots,z_g$ one from each central pair. The $z_j$ are multiplicatively independent. In a proposed relation, absolute values first force the exponent of $z_1$ to vanish. For any $j\ge2$, a Galois automorphism of the splitting field sends $z_j$ to $M$. It sends $z_j^{-1}$ to $M^{-1}$, so all other representatives go to conjugates on the unit circle. Absolute values after this automorphism force the exponent of $z_j$ to vanish. This is the classical independence of Salem angles attributed to Pisot. [Dubickas and Smyth, introduction](https://era.ed.ac.uk/server/api/core/bitstreams/aeaa3cde-ff64-4d42-ab92-a0d93593ac0c/content#page=1)

For $\epsilon\in\{-1,0,1\}^g$ put $k(\epsilon)=\#\{j:\epsilon_j\ne0\}$ and $z^\epsilon=\prod_j z_j^{\epsilon_j}$. Exact factorization gives
~~~math
              Z_P(x)=\prod_\epsilon
                    (1-xz^\epsilon)^{(-1)^{k(\epsilon)}2^{g-k(\epsilon)}} .      \tag{4}
~~~
Indeed $R_n=-\prod_j(2-z_j^n-z_j^{-n})$, because only the factor for $z_1$ is negative. Expand and use $\sum v^n x^n/n=-\log(1-vx)$. Independence prevents any two locations from coinciding. On the first circle one must have $\epsilon_1=1$. With $j$ nonzero choices among the other $g-1$ entries, there are $2^j\binom{g-1}{j}$ points of order $2^{g-1-j}$ apiece. Even $j$ gives poles and odd $j$ gives zeros. As $g\ge2$, both total multiplicities equal $2^{2g-3}$. The number of distinct poles is $(3^{g-1}+(-1)^{g-1})/2$. At the positive real point all the other entries vanish, giving pole order $2^{g-1}$. For the degree-ten benchmark this gives a pole of order $16$ on a circle with $41$ distinct poles and total pole order $128$.

In (3), the Salem factorization of $R_h$ gives the exact value
~~~math
               \widehat\mu(h)=-\frac{R_h}{4\sinh^2(hH/2)}\qquad(h\ge1).
~~~
This proves (1). For example, if $|\widehat\mu(1)|\le C$ on a family, the nonzero integer $R_1$ is at least one, so $H\ge2\operatorname{arsinh}(1/(2\sqrt C))$. At the benchmark it suffices that $|\widehat\mu(1)|/R_1\le[4\sinh^2((\log M(P_0))/2)]^{-1}$ to exclude a strictly smaller measure. A uniform bound on the magnitude alone is sufficient. The exact condition for a positive gap bounds its ratio to $R_1$.

## An integral on the fixed unit circle

Define the real Fourier coefficient
~~~math
   J_h(P)=\int_0^{2\pi}\log|Z_P(e^{i\theta})|\cos(h\theta)\,
                     \frac{d\theta}{2\pi}\qquad(h\ge1).
~~~
The integrand has at most finitely many integrable logarithmic singularities. For a Salem polynomial,
~~~math
                    J_h(P)=-\frac{R_h}{h(M^h-1)}.                      \tag{5}
~~~
This integral uses the same circle for every input. In particular a bound $|J_1(P)|\le C |P(1)|$ is equivalent to $M(P)\ge1+1/C$.

To prove (5), let $B_h=\prod_{j=2}^g|1-z_j^h|^2$. In (4) the traces of the signed divisor against $\cos(h\theta)$ on the circles of radii $M^{-1},1,M$ are respectively $-B_h,2B_h,-B_h$. A single factor $1-x/a$ at $a=re^{i\phi}$ contributes $-\min(r,r^{-1})^h\cos(h\phi)/(2h)$ to $J_h$. This follows from the Taylor series of $\log(1-x)$ and reversal outside the disk. At $r=1$ the same Fourier coefficient follows by radial passage to the integrable boundary value $\log|2\sin(\theta/2)|$. Hence $J_h=-B_h(1-M^{-h})/h$. Substituting $R_h=(M^h+M^{-h}-2)B_h$ proves the identity.

The following lower bound for the same integral extends to **all reciprocal signatures with a real conjugate**:
~~~math
 \frac{h |J_h(P)|}{R_h}\ \ge\ \frac{1}{e^{hH}-1}
 \qquad (h=2).                                         \tag{6}
~~~
In the presence of a positive real root, (6) also holds at $h=1$. Equality holds on the entire Salem family by (5). Thus a uniform upper bound on $|J_2(P)|/R_2$ gives a positive measure gap throughout this larger class.

Choose one member $z_j=e^{a_j+i\phi_j}$ of each reciprocal pair, with $a_j\ge0$, so $\sum_j a_j=H$. Write $s_+,s_-$ for the numbers of positive and negative real exterior roots. Set $\sigma=(-1)^{s_++s_-}$ and $\delta=(-1)^{s_-}$. The signed product $\prod_j(2-z_j^n-z_j^{-n})$ has sign $\sigma\delta^n$: the nonreal exterior pairs occur with their conjugates, central pairs are positive and each real exterior pair gives its indicated sign. Expanding as in (4), with this sign correction, and using the Fourier coefficient of a single factor gives the positive representation
~~~math
 \begin{aligned}
    F(t)&=\prod_j(1-e^{ih\phi_j+i a_j t}),\qquad
    p_h(t)=\frac{h}{\pi(h^2+t^2)},\\
    2h J_h(P)&=\sigma\delta^h\int_{\mathbb R}p_h(t)|F(t)|^2\,dt,
    \qquad R_h=e^{hH}|F(ih)|^2 .
 \end{aligned}                                                        \tag{7}
~~~
Indeed the Fourier transform of $p_h$ at frequency $b$ is $e^{-h|b|}$. On expanding the integrand this gives exactly the radial attenuation $\exp(-h|\sum_j\epsilon_j a_j|)$ of a divisor term. Its phase contributes $\cos(h\sum_j\epsilon_j\phi_j)$ and the terms at opposite vectors pair. The identity for $R_h$ follows from $|2-z_j^h-z_j^{-h}|=e^{ha_j}|1-e^{ih\phi_j-ha_j}|^2$. All assertions allow coincident or cancelled divisor factors.

For $h=2$ a real root gives $F(0)=0$. A positive one does so already at $h=1$. In $L^2(\mathbb R,p_h(t)dt)$ put $e_b(t)=e^{ibt}$ for $0\le b\le H$. Use the inner product linear in its first entry. The Gram kernel is $\langle e_b,e_c\rangle=e^{-h|b-c|}$. The vector
~~~math
           \psi=\tfrac12(e_0+e_H)+\tfrac h2\int_0^H e_b\,db
~~~
satisfies $\langle e_b,\psi\rangle=1$ for all $0\le b\le H$, by evaluating the integral of this kernel. Therefore $\|\psi\|^2=1+hH/2$. The frequencies of $F$ lie in $[0,H]$, so $\langle F,\psi\rangle=F(0)=0$.

Write $c=(1+hH/2)^{-1}$. Project $e_0,e_H$ onto the orthogonal complement of $\psi$. Their Gram matrix has diagonal $1-c$ and off-diagonal $e^{-hH}-c<0$. Its largest eigenvalue is $1-e^{-hH}$. Applying the norm bound for the two resulting linear functionals to $F$ gives
~~~math
          |\langle F,e_0\rangle|^2+|\langle F,e_H\rangle|^2
                     \le (1-e^{-hH})\|F\|^2 .
~~~
The first modulus is $|F(ih)|$. The second is $e^{-hH}|F(-ih)|=|F(ih)|$, using $|1-e^{v+i\gamma}|=e^v|1-e^{-v+i\gamma}|$ in each factor. Inserting (7) proves (6). For all signatures there is a quantitative version when $F(0)$ is small. Put $x=hH$ and $\gamma=|F(0)|/\sqrt{R_h}$. Project $F$ itself off $\psi$. Its squared norm loses $c|F(0)|^2$, and each endpoint evaluation changes by $cF(0)$. The reverse triangle inequality and the same Gram matrix bound give
~~~math
 \frac{2h|J_h(P)|}{R_h}\ \ge\ c\gamma^2+\frac{2(e^{-x/2}-c\gamma)_+^2}{1-e^{-x}} .
~~~
The ratio $\gamma^2$ is the product over $j$ of
$\sin^2(h\phi_j/2)/(\sin^2(h\phi_j/2)+\sinh^2(ha_j/2))$.
A central zero of the denominator would require a torsion conjugate and is excluded. In particular $\gamma\le1$. Any fixed bound $\gamma\le1-\delta$ makes the right side diverge as $H\to0$ at fixed $h$. This includes a totally imaginary family in which some exterior conjugate satisfies $\operatorname{dist}(h\phi_j,2\pi\mathbb Z)\le A h a_j$ at fixed $A$: the corresponding factor is at most $A^2/(1+A^2)$ by $|\sin u|\le|u|$ and $\sinh v\ge v$ for $v\ge0$. A uniform upper bound for the normalized fixed-contour integral is open even in the Salem case.

## A modular function on one fixed curve

Pulling back the rational function gives $Z_P(\lambda(\tau))$, a meromorphic modular function on $X(2)$. The Hauptmodul $\lambda$ identifies the curve with the projective line. On the positive imaginary axis $\lambda(iy)$ increases from zero to one as $y$ decreases from infinity to zero, so the first pole encountered there satisfies
~~~math
                           \lambda(iy_P)=e^{-H}.
~~~
It has multiplicity (2) since the coordinate is unramified there. Inversion gives $1-\lambda(iy)=\lambda(i/y)=16e^{-\pi/y}+O(e^{-2\pi/y})$ as $y\downarrow0$. Therefore, along any family with $H\to0$,
~~~math
                           \frac{\pi}{y_P}=\log(16/H)+O(H).           \tag{8}
~~~
The positive gap becomes a uniform upper bound on the cusp height $1/y_P$ of this first real pole. All these pullbacks are modular on the same group $\Gamma(2)$. The preceding identities supply its divisor orders and harmonic data. They leave the required upper bound on the cusp height open. A proof for Salem polynomials would address that signature. Reciprocal polynomials with more than one exterior root enter the unrestricted score minimum as well. [Modular lambda function, NIST DLMF](https://dlmf.nist.gov/23.15) · [Theta transformation laws](https://dlmf.nist.gov/20.7.viii) · [Hauptmodul for the level-two modular curve](https://link.springer.com/content/pdf/10.1007/JHEP09%282020%29082.pdf#page=30)
