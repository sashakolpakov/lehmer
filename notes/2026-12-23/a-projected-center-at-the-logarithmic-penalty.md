# A projected center at the logarithmic penalty

## The estimate

Use the [ordinary remainder count and lattice minima](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence). Thus $P$ is monic integral of degree $D\ge1$ with constant coefficient $\pm1$, $S$ is the log number of binary remainders modulo $P$ in $n$ places, and

~~~math
 s=S/n,\qquad \ell=\ln(1/s),\qquad
 B_a(n)=\min_{M\subseteq\Lambda_n}
     \{\ln\det M+a(n-\mathrm{rank}\,M)\}.
~~~

Here $`\Lambda_n`$ is the lattice of integer multiples of $P$ fitting in $n$ places. Write $`M_a`$ for the greatest-rank minimizer and $`k_a`$ for its codimension. Put $u=\ln\sqrt2$. For small $s$, let $G$ be the primitive gcd of the rows of $`M_u`$, and set

~~~math
 H=\ln M(G),\qquad X=S-nH,\qquad Y=B_u(n)-nH .
~~~

**Theorem.** For an absolute constant $C$ and all sufficiently small $s$,

~~~math
 \boxed{\displaystyle
 B_{\ell/2-\ln\ell-C}(n)+D\ln\ell
       \le S+O(s^{1/20}\ell X).}                                      \tag{1}
~~~

Thus the error is $O(s^{1/21}X)$. The $D$ directions of the real remainder space pay $\ell/2-C$ each. The additional directions retained by the lattice minimum pay $\ell/2-\ln\ell-C$ each. The argument integrates over a projected center before estimating the Gaussian sum on the kernel. This removes the cost per dimension at the intermediate lattice.

## A center with a short restricted suffix

Use the [early lattice and entropy construction](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale) with $A=s^{-1/20}$. In particular $0\lt Y\ll X$, $Y\gg1$, and

~~~math
 m=\lceil Y/(sA)\rceil,\qquad \kappa=A^{-1/2},\qquad
 \sigma=s^{-1/2}A^{-3}.
~~~

The early polynomial $Q$ gives a lattice $`T_n`$ of fitting shifts contained in $`M_u`$ by nesting. Write $`F_n=\ln\det T_n`$ and let $`P_n`$ be orthogonal projection off $`T_n`$ in orthonormal coordinates of dimension $d=\deg Q\ll Y/\ell$. The integer kernel of $`P_n`$ is $`T_n`$ by monic division. Throughout the proof set

~~~math
 c_0=1/64,\qquad
 t_i=\begin{cases}1 & i\le n-m,\\ \kappa & i>n-m,\end{cases}
 \qquad \mathcal C=\prod_{i=1}^n[-c_0t_i,c_0t_i].
~~~

At each fixed $b\in\mathcal C$ there is a sign word $a$ with a distribution depending measurably on $b$ such that $`Z=P_na`$ satisfies

~~~math
 \begin{aligned}
 \mathbb E\|Z-P_nb\|^2&\le d\sigma^2(1+O(1/A)),
 \\ \mathsf H(Z)&\ge F_n-d\ln2+\tfrac d2\ln(2\pi e\sigma^2)-O(Y/A).
 \end{aligned}                                                       \tag{2}
~~~

Indeed in the [zero-center construction (2)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#entropy-before-the-final-quotient) add $b$ to the input before rounding. The [prefix rounding bound (8)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#rounding-a-prescribed-center) only requires the perturbed prefix to be bounded by $1/32$. Its random perturbation is bounded by $\kappa/4$. On the suffix each of the two Gaussian perturbations is bounded by $\kappa/4$, so each sign mean has magnitude at most $\kappa$. The same estimation errors hold after subtracting the known center as in [the two-scale estimates (10)–(12)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#two-scales-of-random-means). Choosing the first admissible rounding in a fixed order gives measurability.

## Integrating the posterior over the center

Let $E$ be orthogonal projection off $`M_u`$ in orthonormal coordinates of dimension $`k=k_u`$. Put

~~~math
 J=P_n\Lambda_n,\qquad \Gamma=P_n M_u,\qquad J_u=E\Lambda_n,
 \qquad K=E\mathcal C,\qquad V=\mathop{\mathrm{vol}}(K\bmod 2J_u).
~~~

All projected groups here are lattices by rationality of the spans before choosing coordinates. Quotient volume is Lebesgue measure on a fundamental domain, with ordinary Euclidean volume in the directions perpendicular to the lattice. The map $`L=EP_n^{\mathsf T}`$ has orthonormal rows and $`E=LP_n`$. Its kernel is the span of $\Gamma$, with $J\cap\ker L=\Gamma$ by primitivity of $`M_u`$ in $`\Lambda_n`$. Thus $`LJ=J_u`$, $`\mathrm{rank}\,\Gamma=d-k`$, and $`\ln\det\Gamma=\ln\det M_u-F_n`$.

We claim

~~~math
             S\ge\ln\det M_u+\ln V-k\ln2-O(Y/A).                   \tag{3}
~~~

Take $U$ uniformly on the image of $K$ in a fundamental domain modulo $`2J_u`$. For each $U$ choose a measurable lift $b\in\mathcal C$ with $`Eb\equiv U\pmod{2J_u}`$. For instance, use a half-open parallelotope in the lattice span, enumerate the bounded set of possible lattice shifts and select the first feasible vertex of the box section for the first admissible shift. Run (2) conditionally at this $b$.

Write $R$ for the sign remainder modulo $P$. It is determined by $Z$ since $`T_n\subseteq\Lambda_n`$. At fixed $R$, all possible $Z$ belong to one coset $`z_0+2J`$ independent of $U$, since a difference of two sign words is even and the remainder quotient is torsion free. Compare the conditional joint law of $(U,Z)$ given $R$ with the weight

~~~math
          \exp\big(-\|z-P_nb(U)\|^2/(2\sigma^2)\big)
~~~

on the center domain times that coset, using Lebesgue measure times counting measure. Write $`\Theta_B(r)=\sum_{v\in B}e^{-\|v\|^2/(2r^2)}`$. The normalizing integral is at most

~~~math
 \begin{aligned}
 &\Theta_{2\Gamma}(\sigma)
    \int_{K\bmod 2J_u}
       \sum_{j\in 2J_u}
         e^{-\|Lz_0+j-U\|^2/(2\sigma^2)}\,dU
 \\ &\hspace{12mm}\le \Theta_{2\Gamma}(\sigma)(\sqrt{2\pi}\sigma)^k
   =\frac{(\sqrt{2\pi}\sigma)^d}{2^{d-k}\det\Gamma}
              \Theta_{\Gamma^\vee}(1/(\pi\sigma)).
 \end{aligned}                                                       \tag{4}
~~~

For the first bound sum on each fiber of $L$ using maximality of the centered Gaussian lattice sum by Poisson summation. The lattice shift in $Eb(U)-U$ only reindexes the sum on $`2J_u`$. The translates of the domain of integration are disjoint up to null sets, giving the integral over at most $\mathbb R^k$. The equality is Poisson summation in the span of $\Gamma$.

Every orthogonal quotient of $\Gamma$ has determinant at most $e^u$ per rank by testing the lifted kernel in the minimum at $u$. Thus $e^u\Gamma^\vee$ is weakly stable, meaning that every sublattice has determinant at least one. The [Gaussian bound for weakly stable lattices](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) makes the log of the last theta factor $O(d e^{-c\sigma^2})=O(Y/A)$.

Use entropy relative to the indicated product measure. Before conditioning on $R$ it equals $\ln V+\mathsf H(Z\mid U)$. After conditioning it is bounded above by the log of (4) plus $d/2+O(d/A)$, by relative entropy and the moment estimate in (2). The difference is $\mathsf H(R)$, since $R$ is determined by $Z$. Combining with (2) gives (3), since the number of possible sign remainders is $e^S$ by the affine change from bits.

## Leverage and the free directions

Write $`p_i=\|Ee_i\|^2`$. We have

~~~math
   \sum_i p_i=k,\qquad \max_i p_i\le 512s,\qquad
   \sum_i p_i\ln t_i\ge -O(\ell Y/A).                                \tag{5}
~~~

For the maximum use the minimum at threshold $256s\le u$ and width $r=\lfloor n/2\rfloor$. Its cost is at most $`B_u(n)\le48S`$ by [the binary comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and monotonicity. Thus the minimizer is nonzero. Both endpoints are active, since shifting toward an inactive endpoint would give a different greatest-rank minimizer at the same cost. The unit endpoints of $P$ permit these shifts within the kernel. Each endpoint quotient has length at most $e^{256s}$ by optimality. As a nonzero integer occurs in the coordinate, the projection of that coordinate vector onto the minimizing span has length at least $e^{-256s}$. Every coordinate is an endpoint of a translated $r$-block, and all these translated lattices lie in $`M_u`$ by [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Hence $`p_i\le 1-e^{-512s}`$. The final estimate in (5) follows from $ms=O(Y/A)$.

Let $`W=\mathop{\mathrm{span}} J_u`$ in $\mathbb R^k$. Since $`\Lambda_n`$ has rank $n-D$, $W$ has dimension $k-D$. Write $`K_0=(K/2)\cap W`$, and let $`K_1`$ be the orthogonal projection of $K/2$ onto $W^\perp$. Then

~~~math
  V\ge\mathop{\mathrm{vol}}_D(K_1)\,
                  \mathop{\mathrm{vol}}_{k-D}(K_0\bmod 2J_u).            \tag{6}
~~~

Indeed for each point of $`K_1`$ choose one lift in $K/2$. Adding $`K_0`$ stays in $K$, so every such fiber has the indicated quotient volume or larger. Use volume one in dimension zero.

Represent the projection of $E$ to $W^\perp$ by a matrix $B$ with orthonormal rows. Its column norms squared $`\rho_i`$ satisfy $`\rho_i\le p_i`$. The volume formula for a sum of segments and Hadamard's inequality give

~~~math
 \begin{aligned}
 \mathop{\mathrm{vol}}_D(K_1)
 &=c_0^D\sum_{|I|=D}|\det B_I|\prod_{i\in I}t_i
 \\ &\ge (c_0/\sqrt{512s})^D\sum_{|I|=D}(\det B_I)^2\prod_{i\in I}t_i
 \\ &\ge (c_0/\sqrt{512s})^D\exp\left(\sum_i \rho_i\ln t_i\right).
 \end{aligned}                                                       \tag{7}
~~~

Here $`B_I`$ uses the columns in $I$. The squared minors sum to one by Cauchy–Binet and their inclusion probabilities are $`\rho_i`$, by differentiation in one weight. Thus the last line follows by Jensen. In particular the free directions contribute at least $D(\ell/2-O(1))-O(\ell Y/A)$ to $\ln V$.

## Gaussian measure of the section

Take $`\tau=c_1/\sqrt{s\ell}`$ for a sufficiently small absolute $`c_1>0`$. For $`g\sim N(0,\tau^2I_k)`$ the [Gaussian strip argument (9)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#two-scales-of-random-means) gives

~~~math
   \Pr(\|E^{\mathsf T}g\|_\infty\le c_0/2)\ge e^{-O(Y/A)}.
~~~

Indeed the negative log probability is bounded by a constant times the sum over positive $`p_i`$ of $`\exp(-c_0^2/(8\tau^2p_i))`$. By (5) this is $`O((k/s)\exp(-c\ell/c_1^2))`$ with an absolute $c>0$, using monotonicity of $e^{-a/p}/p$ for $0\lt p\lt a$.

Put $`L_0=E\mathop{\mathrm{diag}}(t_i)E^{\mathsf T}`$. It is a positive definite contraction, and $`\ln\det L_0\ge\sum_i p_i\ln t_i`$ by the same squared-minor argument as in (7). On the strip event $`L_0g\in K/2`$. Changing variables and using $`\|L_0g\|\le\|g\|`$ therefore gives

~~~math
            \Pr(g\in K/2)\ge e^{-O(\ell Y/A)}.
~~~

The Gaussian measure of the fiber of $K/2$ in $W$ is maximized at the origin of $W^\perp$. Indeed this measure is even by symmetry and log-concave by the Prékopa theorem on log-concave marginals. Hence the central fiber has at least the preceding probability in the Gaussian law on $W$. Periodizing its integral on $`2J_u`$ yields

~~~math
 (\sqrt{2\pi}\tau)^{k-D}e^{-O(\ell Y/A)}
       \le\int_{K_0} e^{-\|x\|^2/(2\tau^2)}\,dx
       \le\mathop{\mathrm{vol}}_{k-D}(K_0\bmod 2J_u)\Theta_{2J_u}(\tau).
                                                                         \tag{8}
~~~

The last inequality again uses maximality of the centered sum.

## The second lattice threshold

Let $`v=\ell/2-\ln\ell-C_1`$ with $`C_1`$ a sufficiently large absolute constant. Then $`\tau e^{-v}=c_1 e^{C_1}\sqrt\ell`$. By nesting, $`M_u\subseteq M_v`$. Set $`\Gamma_1=EM_v`$ and let $`J_v`$ be the orthogonal projection of $`J_u`$ off $`\Gamma_1`$ in $W$. Thus

~~~math
 \ln\det\Gamma_1=\ln\det M_v-\ln\det M_u,\qquad
 \mathrm{rank}\,\Gamma_1=k-k_v,\qquad \mathrm{rank}\,J_v=k_v-D .
~~~

The [quotient and sublattice estimates](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#raising-the-last-threshold) give weak stability of $`e^v\Gamma_1^\vee`$ and $`e^{-v}J_v`$. Decomposing into cosets as in (4) gives

~~~math
 \begin{aligned}
 \Theta_{2J_u}(\tau)
 &\le\frac{(\sqrt{2\pi}\tau)^{k-k_v}}{2^{k-k_v}\det\Gamma_1}
       \Theta_{\Gamma_1^\vee}(1/(\pi\tau))\Theta_{2J_v}(\tau),
 \\ \ln\Theta_{\Gamma_1^\vee}(1/(\pi\tau))
 &\ll k\exp(-c\tau^2 e^{-2v})\ll Y/A,
 \\ \Theta_{2J_v}(\tau)&\le (C_2\tau e^{-v})^{k_v-D}.
 \end{aligned}
~~~

For the second inequality choose $`C_1`$ large enough after $`c_1`$ is fixed. For the last use the weakly stable bound at scale one and Poisson summation to increase the scale to $\tau e^{-v}/2$. Inserting these estimates in (8) gives

~~~math
 \ln\mathop{\mathrm{vol}}_{k-D}(K_0\bmod 2J_u)-(k-D)\ln2
 \ge \ln\det\Gamma_1+(k_v-D)(v-O(1))-O(\ell Y/A).
~~~

Combine with (3), (6) and (7). For a sufficiently large absolute $C$ the result is

~~~math
 S\ge\ln\det M_v+(k_v-D)(\ell/2-\ln\ell-C)
                   +D(\ell/2-C)-O(\ell Y/A).
~~~

Testing $`M_v`$ at $\ell/2-\ln\ell-C$ and using $Y\ll X$ proves (1).
