# The Abel transform of ordinary binary collisions at the same prime

A polynomial that carries little early mass in the Gaussian test controls the sum of the actual binary collision excesses at its own reduction. This remains true if another polynomial of smaller log measure exists. We prove the comparison uniformly over the closed unit disk, including the endpoint.

## Two series

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit. Write $d=\deg P$ and $H=\ln M(P)>0$. Suppose $P(x)=0\bmod p$ for an odd $n$-bit prime. Put $b=\ln p$ and $t=b/H$. For the first $j$ powers at $x$ let $C_j$ be the probability that two independent uniform subset sums agree modulo $p$. Use the series

~~~math
                 \mathcal B(z)=\sum_{j\ge1} z^{j-1}\ln(p C_j).
~~~

For the same $P,p,x$ take the [Gaussian series](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#statement) with coefficients

~~~math
     D(z)=\sum_{k\ge1} c_k z^k,\qquad
     c_k=\ln\frac{\Theta_{d+k-1}\Theta_{d+k+1}}{\Theta_{d+k}^2},\qquad
     \zeta=\frac{\sum_{k=1}^n k c_k}{D'(1)} .
~~~

Here $\Theta_j$ sums $e^{-\pi^2\sum_{l<j}y_l^2}$ over all sequences satisfying the real recurrence $P(S)y=0$ and initial conditions in $\mathbb Z^d+\mathbb Z(1,x,\ldots,x^{d-1})/p$. Thus $\zeta$ is the probability of an index through the bit length under the law with weights $k c_k/D'(1)$.

**Theorem.** Assume $H$, $d/n$ and $\zeta$ are sufficiently small with absolute cutoffs. Then

~~~math
 \boxed{\displaystyle
      \sum_{j\ge1}\left|\ln(p C_j)-\ln\Theta_{d+j}\right|
                      \ll \frac{b^2}{H}\big(\zeta+e^{-c/H}\big).}       \tag{1}
~~~

In particular, simultaneously for all complex $z$ with $|z|\le1$,

~~~math
     \mathcal B(z)=
       \frac{D(z)-D(1)+(1-z)D'(1)}{(1-z)^2}
               +O\left(\frac{b^2}{H}\big(\zeta+e^{-c/H}\big)\right).  \tag{2}
~~~

At $z=1$ the fraction means $D''(1)/2$. More precisely,

~~~math
    \boxed{\displaystyle
          1-C\zeta\le\frac{2H}{b^2}\sum_{j\ge1}\ln(p C_j)
                                 \le1+C e^{-c/H}.}                    \tag{3}
~~~

Both constants are absolute. The comparison uses a small portion of the Gaussian distribution measured at width $n$ to control the entire sum on the longer scale $b/H$. There is no hypothesis on quotients of conjugates or on the order of $x$.

## The determinant near the bit length

For a monic polynomial $A$ of degree $a$ put $H_A=\ln M(A)$. Let $F_j(A)$ be the log volume of its first $j-a$ coefficient shifts for $j\ge a$ and $E_A(k)=F_{a+k}(A)-kH_A$. These excesses are nonnegative and nondecreasing by orthogonalizing the shifts. We need

~~~math
                 d+E_P(\lceil t\rceil)\ll b\zeta.                     \tag{4}
~~~

Here are the details to cover all irreducible $P$. At $N=\lceil d H^{-9}\rceil$ the [angular lower bound (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives $E_P(N)\gg d H^{-1/3}\ln(1/H)$, without any assumption about quotients of conjugates. The [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives, for $l\ge k\ge C_0 d$,

~~~math
 \begin{aligned}
          E_P(l)&\le E_P(k)+d/2+
                O\left(\frac{1+\ln(l/k)}{\ln(k/d)}(E_P(k)+d)\right),
          \\ E_P(l)+d&\ll \frac{\ln(l/d)}{\ln(k/d)}(E_P(k)+d).
 \end{aligned}                                                       \tag{5}
~~~

In particular $E_P(n)/d\to\infty$ uniformly as $H\to0$. When $n<N$ the second line gives $E_P(n)+d\gg d H^{-1/3}\ln(n/d)$, and for $n\ge N$ use monotonicity.

The [first drop estimate (9)](positive-density-of-strides-retaining-angular-energy.md#what-the-first-gaussian-drops-measure) for the original polynomial gives

~~~math
                   b\zeta\gg\min(b,E_P(n))-O(d).
~~~

Only the unpowered case is used. To recall the argument put $u=\lfloor n/2\rfloor$ and $h_j=b-\ln\Theta_j$. The weights $2\min(k,u)-\min(k,2u)$ are supported through $n$ and bounded by $k$, so

~~~math
            \zeta\ln\Theta_d\ge 2h_{d+u}-h_{d+2u}-h_d .
~~~

Use the [irreducible bounds (7)](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#bounds-before-and-after-the-transition) and $F_{u+1}(P)\ge(1-(d-1)/u)F_{d+u}(P)$ by concavity. If $F_{d+u}(P)\ge b$ the right side is $\gg b$. Otherwise it is at least $2E_P(u)-E_P(2u)-O(d+(d/u)E_P(u))$, which is $\gg E_P(n)$ up to an additive $O(d)$ by (5). This uses no powered polynomial.

For sufficiently small $\zeta$ this proves $d+E_P(n)\ll b\zeta$. It also forces $\ln(n/d)\ge\frac14\ln(1/H)$, since otherwise the bound at $n<N$ above would imply $E_P(n)>n$. Now $\ln(\lceil t\rceil/d)\ll\ln(n/d)$, so (5) proves (4).

## A resultant prevents a change of factor at a late width

We record a bound for any two coprime monic integer polynomials $P,Q$ with nonzero constant terms. Let $D_Q=\deg Q$, and $k$ be an integer larger than a sufficiently large absolute multiple of both degrees. Set $U_A=E_A(k)+\deg A/2$ for $A=P,Q$. Then

~~~math
 \ln|\mathrm{Res}(P,Q)|
     \le D_Q H+d H_Q+2\sqrt{U_P U_Q}
                         +\frac{D_Q U_P+d U_Q}{k}.                    \tag{6}
~~~

For the short proof let $\mu_A$ be the sum of Poisson measures of the roots, each reflected into the closed unit disk by reciprocal conjugation if outside. Retain all multiplicities, taking a boundary root as a point mass. Write $V(s)=-\ln|1-e^{2\pi i s}|$ and $`B(f,g)=\int(V*f)\,dg`$. The [optimizing density formula (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) gives a bounded nonnegative density $\nu_A$ of mass $\deg A$ with

~~~math
         V*\nu_A\le V*\mu_A+\frac{U_A}{k},\qquad
                          B(\nu_A,\nu_A)\le 2U_A .
~~~

The potential inequality holds everywhere by continuity away from the upward singularities. Apply it in turn to both measures and use Cauchy–Schwarz for $B$ on the densities, where the nonzero Fourier coefficients of $V$ are positive. We get

~~~math
           -2\sqrt{U_P U_Q}\le B(\nu_P,\nu_Q)
                  \le B(\mu_P,\mu_Q)+(D_Q U_P+d U_Q)/k .
~~~

The [folded distance estimate](../2026-12-18/negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density) gives $B(\mu_P,\mu_Q)\le D_Q H+d H_Q-\ln|\mathrm{Res}(P,Q)|$. This proves (6).

We now use the [total log excess proof](the-total-log-excess-of-ordinary-binary-collisions-in-a-prime-cycle.md#the-first-time-the-lattice-minimum-reaches-the-prime) at this very prime. Let $T$ be the first width at which the lattice minimum at threshold one reaches $b$. The [tail bound (4)](the-total-log-excess-of-ordinary-binary-collisions-in-a-prime-cycle.md#a-tail-bound-with-a-cost-proportional-to-the-log-of-the-prime) applies once $T$ is known to exist. We show existence and obtain the needed log measure bound together.

Fix the small absolute $\epsilon$ used in that proof. At any tie between consecutive nonzero proper minimizing lattices of the same codimension, at widths $m,m+1$ with $m\ge\epsilon t/2$, let $Q$ be the corresponding primitive polynomial. We have

~~~math
       D_Q\le b,\qquad F_m(Q)\le b,\qquad
       H_Q\le b/(m-D_Q)\ll_\epsilon H.
~~~

In particular $Q$ has unit ends for small $H$, and we take it monic. Put $k=\lceil C_3 b\rceil$ in (6) for a sufficiently large absolute $C_3$. This fits both $k\le m-D_Q$ and $k\le t$ for sufficiently small $H$. By (4) and monotonicity, $U_P\ll b\zeta$ and $U_Q\le 3b/2$. If $P$ did not divide $Q$, irreducibility would give coprimality. The common root modulo $p$ would give a nonzero resultant divisible by $p$, whereas (6) yields

~~~math
             b\le\ln|\mathrm{Res}(P,Q)|
                        \ll_\epsilon b(H+\sqrt\zeta).
~~~

This is impossible for small $H,\zeta$. We conclude that **every such late tie has $P\mid Q$**, in particular $H_Q\ge H$.

If $T$ did not exist, the codimension argument in the total log excess proof would give arbitrarily late ties. This would contradict $b\ge(m-D_Q)H$. Thus $T$ exists. If $T\le\epsilon t$ use the crude area estimate there. Otherwise the last tie has $m\ge T-b-1\ge\epsilon t/2$. In that proof the degree-cutoff hypothesis and the order restriction are used only to supply a log measure lower bound for the tie polynomial and to guarantee existence of $T$. Both facts have just been proved here with $h=H$. Equations (4)–(10) of that proof therefore give the upper bound in (3) at the original prime.

## Comparing the two sequences

Let $L_j=(b-jH)_+$. Since $P$ gives relations at $x$, the [central section estimate (1)](a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group) gives $K_j=-\ln C_j\le F_j(P)+d\ln2$ for $j\ge d$, and $K_j\le j\ln2$ before then. By (4), for $1\le j\le t$ we have $K_j\le jH+O(b\zeta)$. Hence

~~~math
          \sum_{j\ge1}\big(L_j-\ln(p C_j)\big)_+\ll b t\zeta .
~~~

Since $\sum_{j\ge1} L_j=bt/2+O(b)$ and $1/t\ll\zeta$ by (4), this proves the lower bound in (3). Using the upper bound in (3) in the identity $|v|=v+2(-v)_+$ now gives

~~~math
       \sum_{j\ge1}|\ln(p C_j)-L_j|\ll bt(\zeta+e^{-c/H}).
~~~

For the Gaussian sequence the [two-sided bounds (7)–(8)](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#bounds-before-and-after-the-transition) and (4) give $\ln\Theta_{d+j}\ge L_j-O(b\zeta)$ for $1\le j\le t$. For the first $d-1$ indices use just the upper bound on $h_{d+j}$ from the zero term in the Poisson formula, which holds for all $j\ge0$. The [endpoint estimate (13)](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#a-bound-at-the-endpoint-and-the-exact-limiting-extremum) gives

~~~math
       2\sum_{j\ge1}\ln\Theta_{d+j}=D''(1)
                \le (b+O(d))(t+O(d(1+1/H)))\le bt+O(bt\zeta).
~~~

It follows that $\sum_{j\ge1}|\ln\Theta_{d+j}-L_j|\ll bt\zeta$, proving (1). Finally $\ln\Theta_{d+j}=\sum_{k>j}(k-j)c_k$ by the first moment identity. Summing with weights $z^{j-1}$ gives the fraction in (2), with absolute convergence up to the boundary. Equation (1) proves the claimed uniform error.

This transfers the total mass and the Abel transform without asserting a pointwise ordering between different recurrence spaces. A uniform upper bound for the binary sum divided by $b^2$ still has to control the scale $1/H$.
