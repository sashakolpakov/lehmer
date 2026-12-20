# The archimedean bound on the critical coefficient

The [critical moment of ratios of binary differences](the-critical-moment-of-ratios-of-binary-differences.md) grows like the logarithm of the support at a fixed small unit. We bound the coefficient of this logarithm using the fraction of a body filled by the readings. In the maximal order at full density we obtain its exact value. We then estimate the archimedean integral by two convolution inequalities.

## The coefficient at a fixed field

Let $K$ be a number field of degree $d=r_1+2r_2$, absolute discriminant $D$, ring of integers $O$ and Dedekind zeta function $\zeta_K$. Use ordinary real Lebesgue measure on

~~~math
          V=K\otimes_{\mathbb Q}\mathbb R
             =\mathbb R^{r_1}\times\mathbb C^{r_2},\qquad
          \mathop{\mathrm{covol}}(O)=2^{-r_2}\sqrt D .
~~~

In products over embeddings count each complex pair twice. Products of elements of $V$ are coordinatewise. Let $\mathcal R$ be any order in $K$. Take finite sets $A_n\subset\mathcal R$, $s_n=|A_n|$, and maps $T_n$ given by multiplication by invertible elements of $V$. Put

~~~math
             v_n=\frac{1}{|\det_{\mathbb R}T_n|
                              \mathop{\mathrm{covol}}(\mathcal R)}
                           \longrightarrow\infty .
~~~

Let $B\subset V$ be compact of positive volume. Write $B_\eta$ for its closed $\eta$-neighborhood. Suppose

~~~math
       T_n A_n\subset B_{\eta_n},\quad \eta_n\to0,\qquad
       \liminf_n\frac{s_n}{v_n|B|}\ge\delta>0 .                         \tag{1}
~~~

For $z\in K^\times$ and $s=s_n$ write

~~~math
       c_z=s^{-3}\#\{(a,b,c,e)\in A_n^4:a-b=z(c-e)\ne0\},
               \qquad Z_n=\sum_{z\in K^\times}c_z^2 .
~~~

This is also the moment after reduction to a prime field of size $p$ whenever $s^2=o(p)$. Indeed the absolute norms of nonzero differences are $O(v_n)$ and those of nonzero determinants of two pairs of differences are $O(v_n^2)$ by (1). A nonzero element of the order reducing to zero has norm at least $p$ by the index of its principal ideal. Thus distinct readings and distinct ratios remain distinct.

For $f=\mathbf1_B$ set

~~~math
    R_B(w)=\int_V f(a)f(a+w)\,da,\qquad
    F_B(z)=\int_V R_B(w)R_B(zw)\,dw,\qquad
    \mathcal I(B)=\frac{\int_V F_B(z)^2\,dz}{|B|^6}.
~~~

**Theorem.** With the above hypotheses,

~~~math
       \boxed{\displaystyle
         \limsup_{n\to\infty}\frac{Z_n}{\ln s_n}
             \le \delta^{-6}\frac{2^{r_2}\mathop{\mathrm{Res}}_{s=1}\zeta_K(s)}
                                    {\sqrt D\,\zeta_K(2)}
                            \mathcal I(B).}                             \tag{2}
~~~

For $\mathcal R=O$ and $\delta=1$ this is an equality with a limit if $\partial B$ has measure zero. For every $B$,

~~~math
     \boxed{\displaystyle
       2^{r_2}\mathcal I(B)\le
           \left(\frac4{3\sqrt3}
                 \frac{\Gamma(1/4)^2}{\Gamma(3/4)^2}\right)^{r_1}
           \left(\frac{128\pi}{27}\right)^{r_2}.}                       \tag{3}
~~~

The filling factor matters. The comparison of a support with the volume up to constants depending on the field does not on its own control (2) in growing degree.

## Denominators and lattice cells

Put

~~~math
  I_z=O\cap z^{-1}O,\quad D_z=\mathrm N I_z,\quad
  H_\infty(z)=\prod_\sigma\max(1,|\sigma z|),\quad
  H(z)=D_z H_\infty(z).
~~~

This is the [projective height](the-critical-moment-of-ratios-of-binary-differences.md#a-projective-count-with-constants) of $(1,z)$. In particular $`\#\{z:H(z)\le X\}\ll_K X^2`$ for $X\ge1$. Every nonzero term has $H(z)\ll v_n$ by using the two differences as projective coordinates. Also

~~~math
             c_z\ll 1/H(z) .                                            \tag{4}
~~~

Indeed $w=c-e$ lies in $I_z$ and both $T_nw$ and $zT_n w$ lie in a fixed bounded box. The [ideal packing bound (5)](the-critical-moment-of-ratios-of-binary-differences.md#a-projective-count-with-constants) gives $O(1+v_n/H(z))$ choices of $w$. Each gives at most $s^2$ quadruples. All implicit constants for the fixed-field argument may depend on its data.

For the leading constant we must use the actual lattice of differences $J_z=\mathcal R\cap z^{-1}\mathcal R$. Its index $m_z=[\mathcal R:J_z]$ satisfies

~~~math
                    D_z\le m_z\le[O:\mathcal R]D_z .                    \tag{5}
~~~

For the upper bound use the map $I_z\to(O/\mathcal R)^2$ sending $w$ to $(w,zw)$ modulo $\mathcal R$. For the lower bound work at each rational prime $\ell$. In a basis of $\mathcal R$ the multiplication matrix of $z$ has elementary divisors $\ell^{a_i}$ over $\mathbb Z_\ell$, allowing negative exponents. Then $v_\ell(m_z)=\sum_i\max(0,-a_i)$. The maximum of the $\ell$-adic operator norms of its exterior powers in the coordinate maximum norm, including degree zero, equals $\ell^{v_\ell(m_z)}$ by this diagonal form. It dominates the maximum of their spectral radii, which is the product of $`\max(1,|\sigma z|_\ell)`$ over all $\ell$-adic embeddings. With $`|\ell|_\ell=\ell^{-1}`$ this product equals $\ell^{v_\ell(D_z)}$ by the local degrees. This proves (5).

Let $M_z$ multiply the embedding coordinates by $\max(1,|\sigma z|)$. Every nonzero vector in $M_zT_n J_z$ has Euclidean length at least a constant times $(H(z)/v_n)^{1/d}$ by the norm bound on $I_z$. The covolume is $m_z H_\infty(z)/v_n\asymp H(z)/v_n$. Minkowski's second theorem bounds the last successive minimum by $O((H(z)/v_n)^{1/d})$. Rounding in independent vectors at that scale bounds the covering radius by the same order. The covering radius of $T_n\mathcal R$ is similarly $O(v_n^{-1/d})$. In particular $s_n=O(v_n)$ by counting cells in a fixed bounded set.

Fix $0<\epsilon<1$. Uniformly for $H(z)\le s^{1-\epsilon}$ both radii tend to zero. In coordinates $(T_nb,T_ne,T_nw)$ take the product cells from the two ordinary lattices and the inverse image under $M_z$ of Voronoi cells in $M_zT_n J_z$. Their volumes are $m_z/v_n^3$. Inside each such cell the four coordinates for $b,e,e+w,b+zw$ after applying $T_n$ change by $o(1)$, since both $M_z^{-1}$ and $zM_z^{-1}$ have norm at most one. Thus for any fixed $\eta>0$, for all large $n$,

~~~math
             c_z\le \left(\frac{v_n}{s}\right)^3
                              \frac{F_{B_\eta}(z)}{D_z}.              \tag{6}
~~~

Here we included $w=0$ for the upper bound and used (5). For $s^{1-\epsilon}<H(z)\ll s$, (4) and the projective count on dyadic intervals give total squared contribution $O(1+\epsilon\ln s)$, with constant independent of $\epsilon$.

## The arithmetic average

For a continuous $g$ on $V$ with $|g(z)|\ll H_\infty(z)^{-2}$, we have

~~~math
    \lim_{X\to\infty}\frac1{\ln X}
        \sum_{\substack{z\in K\\ D_z\le X}}\frac{g(z)}{D_z^2}
       =\frac{\mathop{\mathrm{Res}}_{s=1}\zeta_K(s)}
                    {\mathop{\mathrm{covol}}(O)\,\zeta_K(2)}
                         \int_V g(z)\,dz .                              \tag{7}
~~~

Use $D_0=1$. First sum over all nonzero integral ideals $I$ of norm at most $X$, taking all $z\in I^{-1}$ with weight $(\mathrm N I)^{-2}$. The lattice $I^{-1}$ has covering radius $O_K((\mathrm N I)^{-1/d})$ by the norm and successive minima argument. Its Riemann sums give

~~~math
        \frac{1}{\mathrm N I}\sum_{z\in I^{-1}}g(z)
                    \longrightarrow\frac{\int_V g}{\mathop{\mathrm{covol}}(O)}
                        \qquad(\mathrm N I\to\infty).
~~~

Indeed $H_\infty^{-2}$ is integrable and comparable at points within a bounded distance of each other. This controls the tails uniformly by integrating over the cells.

The sum of $1/\mathrm N I$ through $X$ is asymptotic to $`(\mathop{\mathrm{Res}}_{s=1}\zeta_K(s))\ln X`$. To see this directly, put $T=\ln X$ and place mass $(\mathrm N I)^{-1-1/T}/T$ at $(\mathrm N I)^{-1/T}$ in $[0,1]$ for every ideal. Its $k$-th moment tends to the residue divided by $k+1$ by the simple pole. Polynomial approximation gives weak convergence to that multiple of Lebesgue measure. Integrate $1/x$ on $[e^{-1},1]$ to obtain the assertion.

Finally $z\in I^{-1}$ means that $I_z$ divides $I$. By ideal Möbius inversion the sum in (7) before normalization is the sum over $J$ of $\mu_K(J)/(\mathrm N J)^2$ times the unrestricted ideal sum just computed at $X/\mathrm N J$. Those sums are $O(1+\ln X)$ for $\mathrm N J\le X$. Absolute summability gives the factor $1/\zeta_K(2)$.

For any bounded measurable body $C$, $R_C$ is continuous with compact support by translation continuity in $L^2$. Consequently $F_C$ is continuous and $F_C(z)\ll H_\infty(z)^{-1}$ by the restrictions on $w$ and $zw$. Apply (7) to $F_{B_\eta}^2$ in (6), dropping the height restriction in favor of $D_z\le s$. Divide by $\ln s$, then let $\epsilon\downarrow0$ and $\eta\downarrow0$. Dominated convergence and (1) prove (2).

## Full density in the maximal order

Suppose now $\mathcal R=O$, $|\partial B|=0$ and $\delta=1$. The number of points of $T_n O$ in $B$ is $(|B|+o(1))v_n$ by the vanishing mesh. The same holds in $B_{\eta_n}$ by sandwiching, so $s/v_n\to|B|$ and only $o(v_n)$ points of $T_n O$ in $B$ are missing.

Write $B_{-\eta}$ for the points of $B$ at distance at least $\eta$ from its complement. At $H(z)\le s^{1-\epsilon}$ each continuous triple counted in $F_{B_{-\eta}}(z)$ lies in a cell whose center gives four lattice points in $B$. The lattice count including $w=0$ is therefore at least $v_n^3 F_{B_{-\eta}}(z)/D_z$. For each missing point in one of the four positions there are $O(v_n^2/H(z))$ choices for the other data by the difference count in (4) and one free point. The diagonal costs $O(v_n^2)$. Thus uniformly in this height range

~~~math
                 c_z\ge (v_n/s)^3 F_{B_{-\eta}}(z)/D_z-o(1)/H(z).
~~~

The squared-sum error is $o(\ln s)$ by the projective count and (4). Restrict to any continuous weight between zero and one with compact support in $z\in V$, where $H_\infty(z)\le C$, and take $D_z\le s^{1-\epsilon}/C$. Equation (7) applies to the weighted square, with an irrelevant single term at zero. Increase the weights to one and send $\epsilon,\eta$ to zero. The boundary assumption gives the matching lower bound in (2).

## Estimating the integral

For $w\in V$ put $|Nw|=\prod_\sigma|\sigma w|$. Minkowski's integral inequality and the determinant of the map $z\mapsto zw$ give

~~~math
     \|F_B\|_2\le \|R_B\|_2\int_V R_B(w)|Nw|^{-1/2}\,dw .
~~~

The singular coordinate hyperplanes are null. By the [sharp Young inequality](https://arxiv.org/pdf/math/9704210#page=1) for exponents $4/3,4/3,2$,

~~~math
          \|R_B\|_2\le
              \left(\frac4{3\sqrt3}\right)^{d/2}\|f\|_{4/3}^2 .
~~~

For the other factor write the integral as the bilinear form on $f,f$ with kernel $|N(a-b)|^{-1/2}$. In a single real or complex coordinate of real dimension $m=1,2$ this kernel is $|a-b|^{-m/2}$. The [sharp Hardy–Littlewood–Sobolev inequality](https://arxiv.org/pdf/1010.5821#page=1) bounds the form by the two $L^{4/3}$ norms times

~~~math
          \pi^{m/4}\frac{\Gamma(m/4)}{\Gamma(3m/4)}
                   \left(\frac{\Gamma(m)}{\Gamma(m/2)}\right)^{1/2}
            =
            \begin{cases}
               \Gamma(1/4)/\Gamma(3/4) & m=1,
               \\ 2\sqrt\pi & m=2.
            \end{cases}
~~~

Apply the inequality one coordinate at a time to the nonnegative integrands, replacing each function by its $L^{4/3}$ norm in that coordinate. The constants multiply. Combining the two bounds and using $`\|f\|_{4/3}^8=|B|^6`$ proves (3).

## Growing degree

Consider a sequence of fields $K=\mathbb Q(\beta)$ generated by nontorsion algebraic units of bounded log Mahler measure, with $d\to\infty$. Take the width limit in (2) **first** in each field. If the filling fractions satisfy $\ln(1/\delta)=o(d)$, then

~~~math
      \boxed{\displaystyle
      \limsup_{d\to\infty}
           \left(\limsup_{n\to\infty}\frac{Z_n}{\ln s_n}\right)^{1/d}
                    \le\sqrt{\frac{32}{27 e^{\gamma_{\rm E}}}}
                    <0.817 ,}                                         \tag{8}
~~~

where $\gamma_{\rm E}$ is Euler's constant.

Indeed the absolute logarithmic heights tend to zero, so [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1) gives $r_1=o(d)$. It also gives $\ln|N_{K/\mathbb Q}(\beta^j-1)|=o(d)$ for each fixed positive integer $j$. All conjugates lie in a fixed compact annulus by bounded log measure and the unit condition. Truncate $\ln|z^j-1|$ from below, apply equidistribution and then remove the truncation to obtain upper limit at most zero for the normalized log norm. The circle integral is zero by Jensen, and the nonzero integral norm gives the other bound.

In particular the number of prime ideals with any fixed norm $q$ is $o(d)$ since each divides $\beta^{q-1}-1$. Hence $\ln\zeta_K(1+\epsilon)=o_\epsilon(d)$ for each fixed $\epsilon>0$ by the Euler product and the summable majorant from at most $d$ primes per rational prime. The function

~~~math
    s(s-1)D^{s/2}
      \big(\pi^{-s/2}\Gamma(s/2)\big)^{r_1}
      \big((2\pi)^{-s}\Gamma(s)\big)^{r_2}\zeta_K(s)
~~~

is nondecreasing for real $s\ge1$. Indeed in the [Hadamard product of the completed zeta function](https://people.math.harvard.edu/~elkies/M229.09/disc.pdf#page=2) pair zeros about the center using the functional equation. Its logarithmic derivative for $s>1$ is the sum of the positive real parts of $1/(s-\rho)$ over the nontrivial zeros with multiplicity. Comparing values at $1$ and $1+\epsilon$ gives

~~~math
          \mathop{\mathrm{Res}}_{s=1}\zeta_K(s)
                \le D^{\epsilon/2}\exp(O(\epsilon d)+o_\epsilon(d))
                          \qquad(0<\epsilon<1/2).
~~~

Finally the [unconditional asymptotic discriminant bound (3)](https://people.math.harvard.edu/~elkies/M229.09/disc.pdf#page=2) gives $D^{1/d}\ge4\pi e^{\gamma_{\rm E}}-o(1)$. Insert these estimates in (2) and (3), use $r_2/d\to1/2$, and then let $\epsilon\downarrow0$. This proves (8).

Decay in degree does not force a vanishing coefficient at any fixed field. In particular the order of limits in (8) leaves the uniform positive gap question open.
