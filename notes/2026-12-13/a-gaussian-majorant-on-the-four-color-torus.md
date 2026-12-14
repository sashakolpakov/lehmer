# A Gaussian majorant on the four-color torus

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and multiplicative Mahler measure $M$. In each of $m$ successive blocks independently choose one of the four powers $\alpha^{4j},\ldots,\alpha^{4j+3}$ uniformly. Let $P_m$ denote the largest probability of any sum of those $m$ powers.

* If $P_m>(3/4)^m$, then $M<1.102$.
* If $M\ge(4/3)^{1/3}$, a failure also requires $m>59d$. Thus the original power interval must have length greater than $236d$.
* The same bounds hold for a prime-field block experiment whenever a lift preserves its binary equalities.

Put $\beta=\alpha^4$. The six-edge estimate already gives $M<1.094$ at a failure unless $[\mathbb Q(\alpha):\mathbb Q(\beta)]=4$. We prove the two bounds in this full-degree case. Here $M(\beta)=M$ and the endpoint gives the four color subtotals at $\beta$ separately. The converse construction from fourth roots of primitive sources begins below $(4/3)^{1/3}=1.1006424\ldots$. [Six-edge estimate and four-coordinate reading](four-power-choices-at-each-block-and-the-three-color-difference-lattice.md) · [Prime transfer and converse](choosing-one-power-in-every-block-of-equal-size.md)

## A majorant before taking Fourier coefficients

Let $A_3$ be the lattice of integral four-vectors with coordinate sum zero. Its dual in the zero-sum space is $`A_3^*=\mathop{\mathrm{pr}}(\mathbb Z^4)`$, where $`\mathop{\mathrm{pr}}`$ is orthogonal projection onto that space. Put $s=129/5$. We claim that for every $v\in\mathbb R^4$,
```math
 \left|\frac14\sum_{i=0}^3e^{2\pi i v_i}\right|^6
 \le \sum_{g\in A_3^*}\exp(-s\|\mathop{\mathrm{pr}}(v)+g\|^2).              \tag{1}
```

Rotation and permutation of the phases put them in the order $0,a,b,c$ with $0\le a\le b\le c\le1$. Choose the gap from $c$ back to zero to be a largest gap. For $k=0$ keep this vector and for $k=1,2,3$ subtract one from coordinates with indices at least $k$. Any two of these lifts differ by a nonconstant four-vector. Their projections therefore supply four distinct terms of the sum in (1).

Write $u=(0,a,b,c)$ and $D_{ij}=u_j-u_i$. The squared modulus of the mean is $1-\tfrac14\sum_{i<j}\sin^2(\pi D_{ij})$. The squared projected length of any lift is one quarter of the sum of its six squared coordinate differences. For $0\le c\le3/16$, $3\sin^2(\pi D_{ij})\ge sD_{ij}^2$ follows from $\sin y\ge y-y^3/6$ and $3[\pi(1-(3\pi/16)^2/6)]^2>s$. Hence $1-h\le e^{-h}$ shows that the single unshifted lift suffices in (1).

On the rest of the region a finite rational subdivision proves that the four displayed lifts suffice. Its full certificate, including both measure margins below, runs in Python with integer and rational arithmetic. [Certificate](verify_four_color_gaussian.py)

For the subdivision take $N=8192$. A cube of integer width $l$ and lower corner $(A,B,C)$ represents the coordinates $N(a,b,c)$. Discard cubes disjoint from the ordered region or the largest-gap conditions using $a\le1-c$, $b-a\le1-c$, $c-b\le1-c$. On each remaining cube bound each $ND_{ij}$ by its interval $[L,U]$ from the coordinate endpoints. The distance to $N\mathbb Z$ throughout that interval at an ordered point is at least $z=\max(0,\min(L,N-U))$. For $y=333z/(106N)$,
```math
 \sin^2(\pi D_{ij})\ge(y-y^3/6+y^5/120-y^7/5040)^2 .
```
The polynomial is nonnegative and bounds sine below by alternating Taylor terms on $[0,\pi/2]$. For a lift that crosses the cut between $i$ and $j$, bound the squared coordinate difference in grid units above by $\max((N-L)^2,(N-U)^2)$. Use $\max(L^2,U^2)$ on every other pair. If the resulting upper bound on $s$ times squared projected norm is $h$, round it up to $h'=\lceil 2048h\rceil/2048$. For $h'<20$, $(1-h'/2^{16})^{2^{16}}$ bounds $e^{-h}$ below, and repeated squaring rounded down at precision $10^{-8}$ preserves the inequality. For $h'\ge20$ use zero. If the cube has yet to pass the desired inequality, bisect all three edges. This checks 108,313 cubes counting parents, with the smallest cubes having width four grid units.

## The resulting finite-width estimate

Put $t=\pi^2/s$, $C=2(\pi/s)^{3/2}$, and $`\Theta(u)=\sum_{n\in A_3}u^{\|n\|^2}`$. The covolume of $A_3$ in its three-dimensional span is two, by the Gram determinant of the basis $e_i-e_4$. Poisson summation on $`A_3^*`$ expresses the right side of (1) as a Fourier series on the phase torus with coefficients $`Ce^{-t\|n\|^2}`$ for $n\in A_3$.

Choose $b=6l$ with $l=[\mathbb Q(\beta):\mathbb Q(\beta^b)]$ by iterating $b\mapsto6[\mathbb Q(\beta):\mathbb Q(\beta^b)]$ from $b=6$. Each term divides the next and is bounded by $6\deg\beta$. Set $w=\beta^b$, so $M(w)=M^6$. Apply Hölder to Fourier inversion in the six time classes $\lfloor j/l\rfloor\bmod6$. Each factor becomes a sixth power, to which (1) applies. Within a class the time progressions with step $6l$ and distinct residues modulo $l$ are independent over $\mathbb Q(w)$. Integrating therefore counts a separate $A_3$-valued relation at $w$ on each progression. Three independent character coordinates suffice here since the fourth subtotal is determined by the first three.

On a progression of $n$ sites, dividing the four relation coordinates by the monic minimal polynomial of $w$ leaves cofactors with coefficients in $A_3$. Reflection of the roots inside the unit disk preserves the squared coefficient norm and gives absolute constant coefficient $M(w)$. Keeping the first $`(n-\deg w)_+`$ coefficients and summing the translated lattice Gaussians in reverse cofactor order bounds their total by $\Theta(e^{-tM^{12}})^{(n-\deg w)_+}$. This is the reflected Gaussian estimate used for the four-color lattice. Across all $6l$ progressions of the prefix the first $\deg w$ sites in each progression account for exactly $\min(m,6l\deg w)$ sites. Since $l\deg w=\deg\beta=d/4$, Hölder yields
```math
        P_m^6 \le C^m\Theta(e^{-tM^{12}})^{(m-3d/2)_+}.                 \tag{2}
```
[Reflection with four color coefficients](four-power-choices-at-each-block-and-the-three-color-difference-lattice.md#the-eighth-moment-for-a-full-fourth-root)

The right side decreases with $M$. At $M=551/500$, $e^{-tM^{12}}<29318/100000$ and $C<84982/10^6$. Multiplying this bound on $C$ by $\Theta(29318/100000)$ gives less than $(3/4)^6$. At $M=(4/3)^{1/3}$ we instead have $e^{-tM^{12}}<29851/100000$. If $m\le59d$, then $(m-3d/2)_+\le115m/118$, and the certificate checks
```math
       (84982/10^6)^{118}\Theta(29851/100000)^{115} < (3/4)^{708}.
```
For both checks bound the theta series at $u$ by its exact sum over $\max_i |n_i|\le3$ plus $8u^{16}(1+2u/(1-u^3))^3/(1-u^9)$. This tail selects a large coordinate and drops the sum constraint on the other three. These inequalities prove both assertions at every finite width.
