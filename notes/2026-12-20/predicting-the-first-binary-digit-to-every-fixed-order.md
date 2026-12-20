# Predicting the first binary digit to every fixed order

For a long binary sum at a unit of small positive log Mahler measure, the conditional mean of the first sign admits polynomial approximations to arbitrary fixed accuracy in powers of the log measure. We give a dimension-independent argument. It yields high moments of the error of the linear approximation, which let us compare ordinary subset counts at [many nearby residues simultaneously](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md).

## The estimate

Let $\beta$ run through nontorsion algebraic units of degree $d$ with $H=\ln M(\beta)\to0$. Write $\rho=1-e^{-2H}$. Let $X_i$ be independent fair signs for $i\ge0$. For $n\ge1$ write

~~~math
     Y_n=\sum_{i\lt n}\frac{1+X_i}{2}\,\beta^i,\qquad
     U_n=\mathbb E[X_0\mid Y_n].
~~~

Let $V$ be the real span in $\ell^2(\mathbb N_0)$ of the real and imaginary parts of the sequences of powers of the contracting conjugates, those of modulus less than one. Use the orthogonal projection $\Pi$ onto $V$, and write

~~~math
              u_i=\Pi e_i,\quad u=u_0,\quad
              P_{ij}=\langle u_i,u_j\rangle,\qquad
              Z=\sum_{j\ge0}u_j X_j .
~~~

The projection of the finite sign list $\sum_{j<n}u_j X_j$ is determined by $Y_n$, by applying the embeddings. The infinite tail of $Z$ is independent of the finite list.

**Theorem.** For each integer $A\ge2$ there is a polynomial $g_A$ on $V$ of degree bounded in terms of $A$ such that

~~~math
 \boxed{\begin{aligned}
      \mathbb E|U_n-g_A(Z)|^2
         &\ll_A \rho^A+\frac{d\ln(6n)}n ,
       \\ \|g_A(Z)-\langle u,Z\rangle\|_{L^p}
         &\ll_{A,p}\rho^{3/2}\qquad (1\le p<\infty).
 \end{aligned}}                                                         \tag{1}
~~~

One may replace $g_A(Z)$ in the first estimate by its average over the independent tail, a polynomial of the finite projection, by conditional Jensen. In particular suppose

~~~math
         d\ln(6n)/n=O_B(\rho^B)\qquad\text{for each fixed } B>0.        \tag{2}
~~~

Then for every fixed $1\le p<\infty$,

~~~math
       \boxed{\displaystyle
       \left\|U_n-\sum_{j\lt n}P_{0j} X_j\right\|_{L^p}
                                  \ll_p \rho^{3/2}.}                   \tag{3}
~~~

Indeed take $p\ge2$ and interpolate the first error in (1) between $L^2$ and $L^{2p}$. The latter norm is bounded by the second estimate, the sign moment bound for the linear term and $|U_n|\le1$. Choose $A$ sufficiently large for that $p$ and condition away the tail. The estimates of [the predictor using cubic polynomials](../2026-12-18/the-quadratic-coefficient-from-all-cubic-predictors.md#linear-predictions-in-an-infinite-sequence) give detailed second moment information. Here we need the power $3/2$ to persist in arbitrarily high fixed moments.

## A smooth experiment with exactly known information

Write $T$ for the adjoint on $V$ of the left shift restricted to $V$. Then $T u_i=u_{i+1}$, $`\|T\|\le1`$, and

~~~math
     \sum_{i\ge0}u_i u_i^{\mathsf T}=I,\qquad
     TT^{\mathsf T}=I-uu^{\mathsf T},\qquad
     |\det T|=e^{-H},\qquad \|u\|^2=\rho .
~~~

The first identity is the frame identity for an orthogonal projection. The second follows by shifting the sum. The eigenvalues of the left shift on the complexified span are precisely the contracting conjugates by the Vandermonde determinant. Their product in modulus is $e^{-H}$ since the norm of $\beta$ is a unit. Taking determinants gives the last identity. Thus $`\|u_i\|\le\sqrt\rho`$ and $b=T^{-1}u$ has squared norm $\rho/(1-\rho)$.

Use independent standard normal scalars $G_i$, independent of the signs. For $0\le z\le1$ set

~~~math
          D_i=zX_i+\sqrt{1-z^2}G_i,\qquad
          Z_z=\sum_{i\ge0}u_iD_i .
~~~

For fixed $z<1$ the law of $Z_z$ has a Gaussian component with covariance $(1-z^2)I$. Differential entropy is finite by the bounded density and finite second moment. The identity in law $Z_z=uD_0+TZ_z'$ with $Z_z'$ an independent copy gives

~~~math
                  I(D_0;Z_z)=-\ln|\det T|=H .                          \tag{4}
~~~

At $z=1$ we will use the upper bound on the information provided by a finite sum. We will obtain a polynomial lower bound there by interpolating **at fixed values strictly below one**.

## A polynomial for the likelihood ratio

In the observation coordinate $y=T^{-1}Z_z$, the conditional experiment given $D_0=t$ is a translate of an independent $Z_z'$ by $bt$. Let $p_z$ be the density of $Z_z'$ for $z<1$ and put

~~~math
      L(t,y)=\frac{p_z(y-bt)}{p_z(y)},\qquad
      R(y)=\mathbb E_t L(t,y),\qquad
      \ell(t,y)=L(t,y)/R(y),
~~~

where the average uses the input law. Use three probability measures on $(t,y)$. Start with $\nu$, the product of the input law and $p_z$. The joint law of the experiment is $L\nu$ and the product of its two marginals is $R\nu$. Thus $\ell$ is the likelihood ratio of the joint law to the product law.

By the [translation approximation (1)–(2)](polynomial-approximation-to-translation-on-a-smoothed-sum-of-signs.md#the-approximation), at any fixed order $K$ we may use the polynomial

~~~math
              Q(t,y)=1+\sum_{r=1}^{2K}\frac{t^r}{r!}P_{r,z}(y),
                     \qquad \overline Q(y)=\mathbb E_t Q(t,y).
~~~

Its dependence on $z$ is polynomial, including in $\overline Q$ since moments of $D_0$ are polynomials in $z$. At each fixed $z<1$ the $L^2(\nu)$ errors for $L,R$ are $O_{K,z}(\rho^K)$. For any fixed $p<\infty$ we have

~~~math
   \|Q-1\|_p+\|L-1\|_p\ll_{p,K,z}\sqrt\rho,\qquad
   \|\overline Q-1\|_p+\|R-1\|_p\ll_{p,K,z}\rho .                      \tag{5}
~~~

Indeed the analogous bounds for the polynomials follow from the tensor estimates and $\mathbb E D_0=0$. For the density ratios interpolate the $L^2$ errors with bounded moments of arbitrarily high fixed order, choosing $K$ sufficiently large for the desired $p$. Alternatively, the translated Gaussian formula at the end of that lemma gives (5) directly by expanding its exponential to first order. The linear term averages to zero in $R$, and the $L^p$ remainder is $O_{p,z}(\rho)$ by Gaussian and subgaussian moments.

Also $`R(y)\ge \exp(-\|b\|^2/(2(1-z^2)))`$ almost everywhere. Indeed condition on the observed $Z_z'$ in the Gaussian translation formula and use Jensen on the exponential, averaging over the independent centered input of variance one.

For an integer $J\ge1$ use the polynomial

~~~math
           g_z(t,y)=Q(t,y)\sum_{j=0}^J(1-\overline Q(y))^j-1 .         \tag{6}
~~~

For each target order $A$ we may choose $J,K$ depending only on $A$ so that for fixed $z<1$,

~~~math
       \|g_z-(\ell-1)\|_{L^2(R\nu)}=O_{A,z}(\rho^{2A}),\qquad
       \|g_z\|_{L^p(R\nu)}+\|g_z\|_{L^p(L\nu)}
                                     \ll_{A,p,z}\sqrt\rho .            \tag{7}
~~~

For clarity the first error times $R$ is a sum of $Q-L$, a term of size $Q(1-\overline Q)^{J+1}$ up to sign, and $Q(R-\overline Q)\sum_{j=0}^J(1-\overline Q)^j$. Use the lower bound on $R$ to estimate its $L^2(\nu)$ norm. Taking $J=2A$, $K=8A$ suffices by Hölder, (5), and interpolation of the error for $R$ into $L^4$ using its bounded eighth moment. The polynomial moment bounds use (5) and Hölder.

The moment bounds for $g_z$ extend to $z=1$ under the joint and product laws, now defined by sampling even if there are no densities. Indeed under either law $y$ is an independent copy of $Z_z$ plus $b$ times a digit, which may be $t$ itself. In (1) of the translation lemma replacing the argument $Z_z$ by $Z_z+bs$ preserves every stated moment order. Expand $W_m$ by its generating function and contract the extra slots against $bs$, using (3) there and Hölder. This proves the claim uniformly through $z=1$ without needing any density bound. In particular $P_{r,z}(y)=O_{L^p}(\rho^{r/2})$ and $P_{1,z}(y)=\langle b,y\rangle+O_{L^p}(\rho^{3/2})$ under both laws.

## Interpolating an entropy test

Let $q_z$ be $g_z$ clipped to $[-1/2,1/2]$. Write $J_z$ for the joint law and $B_z$ for the product of the marginals of $(D_0,T^{-1}Z_z)$. The entropy test is

~~~math
          \mathcal T_z=\mathbb E_{J_z}\ln(1+q_z)-\mathbb E_{B_z}q_z .
~~~

It is bounded above by the relative entropy of $J_z$ with respect to $B_z$. The difference, when the density ratio is $\ell$, is the expectation under $B_z$ of

~~~math
      \ell\ln\frac{\ell}{1+q_z}-\ell+1+q_z
                \le\frac{(\ell-1-q_z)^2}{1+q_z} .
~~~

The integrand is nonnegative by convexity. At fixed $z<1$ equations (4), (7) give

~~~math
                            \mathcal T_z=H+O_{A,z}(\rho^A).
~~~

Here and below the cost of clipping at any fixed power of $\rho$ is controlled by taking sufficiently high fixed moments of $g_z$.

Replace $q_z$ by $g_z$ in the second expectation and $\ln(1+q_z)$ by the Taylor polynomial of $\ln(1+g_z)$ through degree $2A$ in the first. The error is $O_A(\rho^A)$ even at $z=1$ by the polynomial moment bounds. Indeed where $|g_z|\le1/2$ use the ordinary Taylor remainder, and on the complement use the moment bound at order $2A+2$. The resulting expression $\mathcal P(z)$ is a polynomial in $z$ of degree bounded solely in terms of $A$. This follows from (6), since moments of joint or independent linear readings of the digits use only even total powers of the independent Gaussian component. No bound on individual coefficients of $\mathcal P$ is needed.

If $D$ is the degree bound, evaluate $\mathcal P(z)-H$ at $D+1$ distinct fixed points of $[0,1/2]$. The errors there are $O_A(\rho^A)$ after fixing the points. Lagrange interpolation at $z=1$ and the Taylor error bound give

~~~math
                          \mathcal T_1=H+O_A(\rho^A).                  \tag{8}
~~~

This argument uses the constancy of (4) at positive smoothing. Continuity of differential entropy at zero smoothing is unnecessary.

## Returning to the ordinary sum

The information about $X_0$ in the discrete sum $Y_n$ is an entropy increment. It decreases with $n$ since further digits add independent noise. The [embedding box bound](two-limiting-profiles-for-the-forced-first-power.md#information-at-the-first-position) on the number of readings gives

~~~math
            I(X_0;Y_n)\le \mathsf H(Y_n)/n
                     \le H+d\ln(8(1+n))/n .
~~~

Adjoining the independent tail signs does not change this information. For the joint law of $X_0$ and this enlarged observation, the density ratio against the product of the marginals is $1+X_0 U_n$. The observation determines $y=T^{-1}Z$. Therefore using $q_1(t,y)$ on this larger experiment has exactly the same test value (8), including in the product expectation.

On $[0,2]$ the function $s\ln s$ has second derivative at least $1/2$ in the interior. Thus the entropy difference above is at least one quarter of the mean squared distance between the density ratio and $1+q_1$, under the product law. Average against the independent sign $t$, remove the clipping by the moment bound, and define

~~~math
              g_A(Z)=\frac{g_1(1,T^{-1}Z)-g_1(-1,T^{-1}Z)}{2}.
~~~

This proves the first bound in (1). For the second, only the odd powers of $t$ in $Q$ remain. Terms of order at least three are $O_{L^p}(\rho^{3/2})$. The factor multiplying $Q$ in (6) is $1+O_{L^p}(\rho)$. By the first-order estimate following (7),

~~~math
                g_A(Z)=\langle b,T^{-1}Z\rangle
                                      +O_{L^p}(\rho^{3/2}).
~~~

The linear term is $\langle u,Z\rangle/(1-\rho)$ by $TT^{\mathsf T}=I-uu^{\mathsf T}$. Since $\langle u,Z\rangle$ has $L^p$ norm $O_p(\sqrt\rho)$, this proves (1) and completes the argument.

## Stability of the polynomial under translations

We record an estimate for using the polynomial at nearby readings. For fixed $A$, let $v_1,\ldots,v_m$ be any deterministic vectors with bounded norms, and let $s=(s_1,\ldots,s_m)$ vary in a fixed compact box. Then for every fixed derivative order $r$ and moment $p<\infty$,

~~~math
  \left\|\,\left\|g_A\left(Z+\sum_{j=1}^m s_j v_j\right)
                -\left\langle u,Z+\sum_{j=1}^m s_j v_j\right\rangle
              \right\|_{C^r(s)}\,\right\|_{L^p}\ll \rho^{3/2}.           \tag{9}
~~~

Constants may depend on all the fixed parameters. Indeed $T^{-1}$ has bounded norm. Every extra shift leaves the estimates for contracting $W_j$ valid by its translation formula, now with a shift of bounded norm. The last paragraph of the proof of (1) therefore applies at each fixed $s$. Take a finite interpolation grid for the bounded polynomial degree in $s$ to deduce (9), including all the indicated derivatives.
