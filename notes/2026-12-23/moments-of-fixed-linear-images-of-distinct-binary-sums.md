# Moments of fixed linear images of distinct binary sums

Take independent uniform samples from the **distinct** readings of a binary word. Apply a fixed list of integer linear forms to the samples and record the probabilities of the output tuples. In the [small logarithmic rate range](the-sharp-energy-cost-at-small-logarithmic-rates.md) every fixed positive moment has a leading exponent given by an optimization over correlation matrices. This includes powers below one, which give extra weight to rare outputs.

## The formula

Fix a real matrix $A$ of size $k$ by $r$ with rank $k\ge1$. It acts on $r$ vectors in the same Euclidean space, using each row to form one vector. For $t>0$ put

~~~math
  \Phi_A(t)=\frac12\max_{\Gamma\succ0,\ \Gamma_{ii}=1}
        \left\{t\ln\det\Gamma+(1-t)\ln\det(A\Gamma A^{\mathsf T})\right\}.
                                                                    \tag{1}
~~~

The matrices $\Gamma$ are real symmetric of size $r$. For a finite nonempty set $S$ in an abelian group and **integral** $A$, let $`p_S`$ be the probability mass function of $AX$ for independent uniform $`X_i\in S`$. Write

~~~math
           I_{A,t}(S)=|S|^{k(t-1)}\sum_y p_S(y)^t .
~~~

For a bounded Borel set $K\subset\mathbb R^m$ of positive volume and real $A$, use the same definition with volume, density and integration in place of size, mass and summation. The continuous statistic is invariant under applying a common invertible affine map to the inputs, and multiplies on Cartesian products.

**Theorem.** Assume $A\mathbb Z^r=\mathbb Z^k$. Let $\theta$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H\le10^{-5}$. Put

~~~math
              S_n=\sum_{j=0}^{n-1}\{0,\theta^j\}.
~~~

The inner limit below exists for each such unit. Along every sequence with $d\to\infty$ and $H\ln d\to0$, for each fixed $t>0$,

~~~math
          \boxed{\displaystyle
            \frac1d\lim_{n\to\infty}\ln I_{A,t}(S_n)
                         \ \longrightarrow\ \Phi_A(t).}              \tag{2}
~~~

The same holds for the ordinary binary sums at any reductions of the fixed unit to $n$-bit prime cycles. Such reductions of order above $\sqrt p$ exist at [every sufficiently large width](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction). The limit in width comes first throughout.

For example, if $A=(1,-1)$, the statistic is

~~~math
          \frac1{|S|}\sum_y
                  \left(\frac{|S\cap(S+y)|}{|S|}\right)^t,\qquad
          \Phi_A(t)=\ln2+\frac t2\ln t-\frac{t+1}2\ln(t+1).
~~~

Indeed if the off-diagonal entry of $\Gamma$ is $u$, the maximum in (1) occurs at $u=(t-1)/(t+1)$. At $t=2$ this recovers the exponent of the additive energy.

## Conditions in Euclidean space

Let $`B_m`$ be the unit ball, and put $`V_m=|R B_m|`$ for some $`R=R_m>0`$. Suppose $`K=K_m`$ lies in a convex body $Z$ whose spherical mean support is at most $(1+o(1))R$, and

~~~math
          |K|=V_m e^{o(m)},\qquad
          |K\cap (a+R B_m)|\ge V_m e^{-o(m)}
                    \quad\text{for some }a=a_m .                     \tag{3}
~~~

The mean support is the average of $`\sup_{z\in Z}\langle u,z\rangle`$ over uniform unit $u$. Under these assumptions we prove

~~~math
                  \frac1m\ln I_{A,t}(K)\longrightarrow\Phi_A(t)
                       \qquad (m\to\infty).                           \tag{4}
~~~

By translation and scaling take $a=0$, $R=\sqrt m$. Then $`V_m=(2\pi\mathrm e)^{m/2}e^{o(m)}`$ by Stirling. If $k=r$, a change of variables gives $`I_{A,t}(K)=|\det A|^{m(1-t)}`$, agreeing with (1) by Hadamard's inequality. We use $l=r-k>0$ below.

Complete $A$ to a real square matrix $C$ by adjoining $l$ orthonormal rows $D$ spanning its kernel. Write

~~~math
          Y=AX,\quad Z_0=DX,\quad J=|\det C|=\sqrt{\det(AA^{\mathsf T})}.
~~~

For each output $y$ put $`g_K(y)=|\{z:C^{-1}(y,z)\in K^r\}|`$, using volume in dimension $lm$. Thus with $L=k+tl$,

~~~math
       p_K(y)=\frac{g_K(y)}{J^m |K|^r},\qquad
       I_{A,t}(K)=J^{-mt}|K|^{-L}\int g_K(y)^t\,dy .                  \tag{5}
~~~

### Absolute fiber levels and rotations

For a convex body $Z$ use the level sets $`P_s(Z)=\{y:g_Z(y)\ge s\}`$ with $s>0$. These are compact convex sets when nonempty. Compactness follows from bounded support and upper semicontinuity of the volumes of the closed fibers. For $0\le\lambda\le1$,

~~~math
    (1-\lambda)P_s(Z)+\lambda P_s(Z')
           \subseteq P_s((1-\lambda)Z+\lambda Z').
~~~

Indeed the corresponding combination of two fibers lies in the new fiber, so Brunn–Minkowski gives the volume threshold. Each rotation of the input rotates the output and fiber coordinates simultaneously. A second application of Brunn–Minkowski, now in dimension $km$, shows that averaging finitely many rotations of $Z$ cannot decrease $`|P_s|`$ for any $s$. Finite rotation averages approach the ball of radius equal to the mean support, by uniform approximation of the rotational average of the support function. Consequently for every radius $R'$ strictly above that mean, an average is contained in $`R' B_m`$. Integrating over the levels gives

~~~math
             \int g_K^t\le\int g_Z^t\le\int g_{R' B_m}^t
                           \qquad(t>0).
~~~

The last integral scales as $(R')^{mL}$. We may take $R'=(1+o(1))\sqrt m$, reducing the upper bound to the ball of radius $\sqrt m$ up to $e^{o(m)}$.

### The optimizing ellipsoid

For a trial matrix $\Gamma$ in (1) put

~~~math
  B=A\Gamma A^{\mathsf T},\quad U=D\Gamma A^{\mathsf T}B^{-1},
       \quad V=D-UA,\quad S=V\Gamma V^{\mathsf T}.
~~~

The two blocks $A,V$ have zero cross covariance under $\Gamma$. Hence $\det B\det S=J^2\det\Gamma$. Twice the objective in (1) is

~~~math
                  \ln\det B+t\ln\det S-2t\ln J .
~~~

Both $B$ and $S$ are bounded above, since $S\preceq D\Gamma D^{\mathsf T}$. Their determinant product tends to zero at a singular limit, so a maximum occurs in the positive definite region. At such a maximizer the gradient of this last expression is

~~~math
                  E=A^{\mathsf T} B^{-1}A+t V^{\mathsf T}S^{-1}V.
~~~

The derivative of $U$ makes no contribution since $A\Gamma V^{\mathsf T}=0$. Varying every off-diagonal pair with the diagonal fixed shows $E$ is diagonal. Its entries are positive, and their sum is $`\mathop{\mathrm{tr}}(E\Gamma)=L`$. Therefore on $`X\in(\sqrt m B_m)^r`$,

~~~math
       \|B^{-1/2}Y\|^2+t\|S^{-1/2}(Z_0-UY)\|^2\le m L ,              \tag{6}
~~~

where the squared norms sum over all scalar coordinates. Majorize the indicator of this ellipsoid by the exponential of the slack in (6) divided by $2t$. Integrating in $`Z_0`$ gives

~~~math
      g_{\sqrt m B_m}(y)\le
        (2\pi)^{lm/2}(\det S)^{m/2}
          \exp\!\left(\frac{m L-\|B^{-1/2}y\|^2}{2t}\right).          \tag{7}
~~~

Raising to $t$ and integrating in $y$ bounds the integral by

~~~math
         (2\pi\mathrm e)^{mL/2}
                     (\det S)^{mt/2}(\det B)^{m/2}.
~~~

Together with (3) and (5) this proves the upper half of (4).

## An upper bound without geometric assumptions

For every $t>1$ and every bounded Borel input of positive volume, even at fixed dimension,

~~~math
                    I_{A,t}(K)\le \exp(m\Phi_A(t)).
~~~

Here is a direct application of the [geometric Brascamp–Lieb inequality, Proposition 2.8](https://arxiv.org/pdf/math/0505065). The case $k=r$ was computed above. At the optimizer $\Gamma$ write $`\lambda_i=E_{ii}`$ for the entries of the diagonal gradient in (6). Since the blocks $A,V$ diagonalize the covariance, one has

~~~math
   E=t\Gamma^{-1}+(1-t)A^{\mathsf T} B^{-1}A .
~~~

Take the $r$ individual rows of $\Gamma^{1/2}$ and the single block $B^{-1/2}A\Gamma^{1/2}$, each tensored with $`I_m`$. Each map $Q$ satisfies $QQ^{\mathsf T}=I$. Give them respective weights $`\lambda_i/t`$ and $1-1/t$. The weighted sum of $Q^{\mathsf T}Q$ is the identity by the last display.

Put $t'=t/(t-1)$. In the integral of $h(AX)$ over $K^r$ make the change $X=\Gamma^{1/2}W$. Apply the geometric inequality to $`1_K`$ on the individual outputs and $h(B^{1/2}\cdot)^{t'}$ on the final block. For $h\ge0$ with $`\|h\|_{t'}=1`$ this gives

~~~math
   \int_{K^r} h(AX)\,dX
         \le (\det\Gamma)^{m/2}
              |K|^{L/t}(\det B)^{-m/(2t')}.
~~~

Dividing by $`|K|^r`$ and taking the supremum gives the bound for $`\|p_K\|_t`$. Raising to $t$ and multiplying by $`|K|^{k(t-1)}`$ cancels the volume completely. Thus by (10) below, for every fixed unit with $H\le10^{-5}$ the limiting discrete statistic has this upper bound with $m=d$. There is no condition on $H\ln d$ for this direction.

## Hitting several sets at once

Let $`X_1,\ldots,X_r`$ be jointly Gaussian, each standard in $\mathbb R^m$ with joint covariance $`\Gamma\otimes I_m`$ for any fixed positive definite correlation matrix $\Gamma$. If each measurable $`C_i\subset\mathbb R^m`$ has standard Gaussian probability at least $e^{-o(m)}$, then

~~~math
                \Pr(X_i\in C_i\text{ for all }i)\ge e^{-o(m)}.       \tag{8}
~~~

We give the details for either sign of the correlations. First, any set of Gaussian probability at least $e^{-o(m)}$ has an enlargement by distance $o(\sqrt m)$ of probability tending to one. For a 1-Lipschitz function $f$ and a standard Gaussian $G$,

~~~math
                  \mathbb E e^{s(f(G)-\mathbb E f(G))}
                        \le e^{\pi^2s^2/8}\qquad (s\in\mathbb R).
~~~

Indeed use Jensen to replace the subtracted mean by $f(G')$ at an independent copy. For smooth $f$ integrate its derivative on the path $G'\cos u+G\sin u$ from $0$ to $\pi/2$. Jensen on this interval reduces to the exponential moment of $\pi/2$ times a directional derivative. The velocity is standard Gaussian independent of the point, so the bound follows. Smoothing gives the Lipschitz case. Applied to distance from the set, the lower tail at zero forces mean distance $o(\sqrt m)$, and Markov gives the enlargement.

Take $`0<\delta<\lambda_{\min}(\Gamma)`$ and write $`X_i=W_i+\sqrt\delta\,G_i`$, where the $`G_i`$ are independent standard Gaussians independent of $W$ and $W$ has covariance $`(\Gamma-\delta I_r)\otimes I_m`$. The function

~~~math
              f_i(w)=\Pr(w+\sqrt\delta\,G_i\in C_i)
~~~

has expectation $e^{-o(m)}$ at $`W_i`$, so exceeds half that mean on a set of marginal probability at least half the mean. The enlargement argument applies after rescaling this marginal. By Cauchy–Schwarz on the Gaussian density ratio,

~~~math
            f_i(w+h)\ge f_i(w)^2\exp(-\|h\|^2/\delta).
~~~

Thus $`f_i(W_i)\ge e^{-o(m)}`$ with probability tending to one, simultaneously for the fixed list. Conditional independence gives (8).

## Lower bounds at every positive moment

Return to the maximizer of (1). Put $`K_0=K\cap\sqrt m B_m`$. Its Gaussian probability is at least $e^{-o(m)}$ by (3) and the minimum Gaussian density in that ball. Use (8) for $`X\in K_0^r`$. We can additionally impose

~~~math
       \|B^{-1/2}Y\|^2=km+o(m),\qquad
       \|S^{-1/2}(Z_0-UY)\|^2=lm+o(m).
~~~

Indeed each squared norm is a sum of independent squared standard normals. Its probability of a deviation by any fixed positive fraction of $m$ is exponentially small by the exponential moment $(1-2s)^{-1/2}$ for $`s<1/2`$. Let the fraction tend to zero sufficiently slowly. On this event the density in $X$ is at most $(2\pi\mathrm e)^{-rm/2}(\det\Gamma)^{-m/2}e^{o(m)}$. Changing coordinates to $`(Y,Z_0)`$ gives, on the indicated output shell $P$,

~~~math
             \int_P g_{K_0}\ge
                   V_m^r(\det B\det S)^{m/2}e^{-o(m)} .               \tag{9}
~~~

For $t\ge1$ use Hölder and $`|P|\le V_m^k(\det B)^{m/2}e^{o(m)}`$, by the volume of the enclosing ellipsoid. For $`0<t<1`$ use (7), which on this shell gives $`g_{K_0}\le V_m^l(\det S)^{m/2}e^{o(m)}`$. Multiply by the resulting lower bound on $`g_{K_0}^{t-1}`$ wherever the fiber has positive volume. In either case

~~~math
          \int g_K^t\ge V_m^{L}(\det B)^{m/2}(\det S)^{mt/2}e^{-o(m)} .
~~~

This proves (4) by (5).

## Passing to the lattice

Fix $\theta$ as in (2). In the real embedding space use the [normalization and counting theorem](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-counting-theorem) and its [hyperbolic case](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#the-limiting-probability-at-one-unit). Write $`\Lambda_n=U_n\mathbb Z[\theta]`$ with covolume $`v_n`$, and $`S'_n=U_n S_n`$. Fundamental cells of $`\Lambda_n`$ may be chosen with diameter tending to zero, by taking the power basis multiplied by $\theta^{\lfloor n/2\rfloor}$ before normalization. The points of $`S'_n`$ lie in a fixed bounded region. Their union of cells converges in volume of symmetric difference to

~~~math
                        \Omega=E_-\times K\times E_+
~~~

with neutral factor $K$ omitted when absent. Thus $`v_n|S_n|\to|\Omega|>0`$.

For integral $A$ mapping $\mathbb Z^r$ onto $\mathbb Z^k$, the outputs lie in $`\Lambda_n^k`$. Complete an integral right inverse of $A$ by a basis of the integral kernel to form a unimodular matrix $W$ with $`AW=[I_k\ \ 0]`$. This is a basis by the direct sum decomposition. The bottom right $l$ by $l$ block $`D_2`$ of $CW$ has absolute determinant $J$. Consequently for each $`y\in\Lambda_n^k`$ the possible $`Z_0`$-coordinates of lattice inputs in its fiber form a translate of $`D_2\Lambda_n^l`$, of covolume $`J^d v_n^l`$ and vanishing mesh. This also gives the kernel covolume in the induced Euclidean metric, since $D$ acts isometrically on the kernel.

Let $`N_n(y)`$ count ordered input tuples in $`(S'_n)^r`$ giving output $y$. On the cell at $y$ in the output lattice set

~~~math
                     p_n=\frac{N_n(y)}{v_n^k|S_n|^r}.
~~~

These densities are uniformly bounded for the fixed system, since the bounded fiber contains $`O(v_n^{-l})`$ lattice points by cell packing. Their supports are uniformly bounded. They converge in $L^1$ to $`p_\Omega`$. To see this, first use a continuous compactly supported approximation $0\le f\le1$ to $`1_\Omega`$. Replacing membership of each input point in $`S'_n`$ by the weight $f$ costs at most $`\|f-1_\Omega\|_1+o(1)`$ in the $`v_n`$-weighted single-input sum of absolute differences, by cell convergence. Take all approximations in a fixed bounded neighborhood. Telescoping the product of the $r$ weights, the output $L^1$ cost is $`O(\|f-1_\Omega\|_1)+o(1)`$ after normalization, with the same estimate for integrals.

For the product of continuous weights the fiber sums multiplied by $`J^d v_n^l`$ converge uniformly on bounded output sets to the corresponding fiber integrals. These are translated Riemann sums with shrinking cells and a common modulus of continuity, since the inverse linear map is fixed. Using $`v_n|S_n|\to|\Omega|`$ gives the factor $`1/(J^d|\Omega|^r)`$ required in (5). The variation within each output cell also tends uniformly to zero. Letting the approximation error decrease proves the convergence. Uniform boundedness and the common bounded support give convergence of the $t$-power integrals for all $t>0$, including by $`|a^t-b^t|\le|a-b|^t`$ for $`0<t<1`$ and $a,b\ge0$. Thus

~~~math
        I_{A,t}(S_n)=(v_n|S_n|)^{k(t-1)}\int p_n^t
                                \longrightarrow I_{A,t}(\Omega).    \tag{10}
~~~

The argument includes the empty kernel using dimension-zero volume one. For a reduction of $\theta$ to $x$ modulo an $n$-bit prime $p$, any nonzero difference in one output row has absolute norm at most $`(C_A n)^d e^{nH}<p`$ for large $n$, by bounding the coefficients of the difference by the sum of the absolute entries of that row. The same holds for single inputs with $`C_A\ge1`$. Thus the input and output partitions are preserved and the finite statistics agree.

## Applying the geometric assumptions

Each factor of $\Omega$ of dimension $m$ comparable to $d$ satisfies (3) and its mean support condition in appropriate affine coordinates. Here are the precise inputs.

* For either endpoint, the [fourth moment estimate (3)](controlling-endpoint-directions-by-fourth-powers-of-the-folded-trace.md#a-normalization-of-the-endpoint) and the [zonoid estimates (2)](the-energy-of-a-zonoid-with-small-fourth-moment.md#the-statement) give an outer symmetric zonoid $Z$ of mean support $(1+o(1))R$, with $R=\sqrt{2m/\pi}$, and the required volume and ball intersection for $Z$. The endpoint contains a translate of $(1-o(1))Z$ by [rounding](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#rounding-close-to-the-full-endpoint-body). Shrinking and translating the intersection gives (3) for the endpoint.
* In the neutral space the [two zonoids in (3)](the-sharp-energy-cost-at-small-logarithmic-rates.md#the-neutral-coordinates) have the same mean support asymptotic and satisfy the same volume and ball intersection estimates. The visible body lies between the outer zonoid and $1-o(1)$ times the inner zonoid, again giving the required assumptions.

For any factor $K$ of dimension $m=o(d)$ the cost $`|\ln I_{A,t}(K)|`$ is $`O_{A,t}(m)`$. Indeed $K$ lies in a translate of a symmetric convex body of volume at most $`e^{O(m)}|K|`$, by rounding for the endpoints and symmetry and convexity for the neutral body. Thus the output support has volume at most $`e^{O_A(m)}|K|^k`$ by adding and scaling that body. Conditioning on all inputs except an invertible set of $k$ columns bounds the output density by $`e^{O_A(m)}|K|^{-k}`$. These two bounds and total mass one give the assertion by Hölder or Jensen.

Pass to subsequences on which the three dimension fractions converge. Multiplying the separate statistics and using (4) and (10) gives (2) on every such subsequence, proving the theorem.

## The Shannon entropy gain

For the original finite input, with Shannon entropy in natural logarithms,

~~~math
      \boxed{\displaystyle
        \frac1d\lim_{n\to\infty}
          \big(\mathsf H(AX)-k\ln|S_n|\big)
                      \longrightarrow \tfrac12\ln\det(AA^{\mathsf T}).} \tag{11}
~~~

The inner limit exists by the same bounded density argument since $u\ln u$ extends continuously to zero. The derivative at one of the normalized log moment is the negative normalized entropy gain. Convexity in $t$ therefore traps it between the two neighboring secant slopes. In (1) the optimizer at $t=1$ is uniquely $`\Gamma=I_r`$ by Hadamard. Optimizers for $t\to1$ stay away from singular matrices by the determinant argument above, so tend to $`I_r`$. Comparing with this fixed competitor at one and at $t$ gives $`\Phi_A'(1)=-\tfrac12\ln\det(AA^{\mathsf T})`$. Apply (2) to the secant slopes and let their lengths decrease to zero. This proves (11).

For example a single row of relatively prime integers gains $\tfrac d2$ times the log of the sum of their squares, up to $o(d)$ after the width limit. This estimate gives the cost per degree in the indicated range. It does not bound the degrees of the units minimizing the binary growth rate.
