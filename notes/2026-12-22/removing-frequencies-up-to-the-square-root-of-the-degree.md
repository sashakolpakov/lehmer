# Removing frequencies up to the square root of the degree

Let $P$ be the minimal polynomial of a nontorsion algebraic unit, of degree $d$, with no root of unity among quotients of distinct conjugates. Fold each root $z$ into the disk by setting $`x_z=z/\max(1,|z|)^2`$. Write

~~~math
 H=\ln M(P),\qquad L=\ln(1/H),\qquad
 s_k=\sum_z x_z^k,\qquad S(K)=\sum_{k\le K}\frac{|s_k|^2}{k}.
~~~

Fix $`0<\epsilon<1/3`$ and $`0<\eta<1/2`$. As $H\to0$ put $Y=\lfloor d^{1/2-\eta}\rfloor$ and $K=\lceil dH^{1/3-\epsilon}\rceil$. Then

~~~math
 \boxed{\displaystyle
    \sum_{Y\lt k\le K}\frac{|s_k|^2}{k}
       \gg_{\epsilon,\eta} S(K)
       \gg_\epsilon d H^{-1/3} L .}                                  \tag{1}
~~~

The lower cutoff exponent can approach $1/2$ from below. The implicit constant depends on the distance to $1/2$. The [previous deletion of low frequencies](../2026-12-19/iteration-of-the-angular-prime-averages.md#what-is-forced-on-the-surviving-bands) gave a small absolute exponent in the regime $H=O((\ln\ln d/\ln d)^3)$. Here the measure can tend to zero arbitrarily slowly. In fact the same deletion retains a fixed fraction of the angular energy of the **optimizing density** at every width between $dH^{-c}$ and $d^2$, for any fixed $c>0$.

One can also discard **all** terms with $`|s_k|^2/k>3dH`$, by the [large term estimate (1)](../2026-12-21/removing-large-terms-from-the-short-angular-sum.md#a-bound-independent-of-the-degree). Their total cost is $`O_\epsilon(S(K)/L)`$. Even deleting any further $`c_{\epsilon,\eta}H^{-4/3}L`$ terms preserves (1) for a sufficiently small constant.

For the [ordinary sums at an eligible prime](../2026-12-21/a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#transfer-to-the-original-prime-and-to-fixed-powers), let $g$ be log support divided by bit length $n$, with the multiplier of order at least $n$. If $g\to0$, the cited lift and the product in one class of torsion quotients give a polynomial as above with $d\le n/40$ and $`0<H\le g`$. Its roots need not reduce to the original multiplier. For this polynomial the left side of (1) is at least a constant times $d g^{-1/3}\ln(1/g)$. Thus a bound $O(dH^{-1/3})$ on just the indicated band would suffice for a uniform positive rate. We do not have that upper bound.

## A left inverse for a matrix of Ramanujan sums

Let $`c_q(k)`$ be the sum of the $`k`$th powers of the primitive $`q`$th roots of unity, and let $\phi$ be Euler's totient. Define

~~~math
           U_{qk}=\frac{c_q(k)}{\sqrt{k\phi(q)}}.
~~~

For any fixed $`0<\theta<1`$ and all sufficiently large $Q$, the submatrix with $q\le Q$ and $k\le Q^{1-\theta}$ satisfies

~~~math
           \boxed{\displaystyle \|U z\|_2\gg_\theta
                                         \sqrt{\ln Q}\,\|z\|_2 .}    \tag{2}
~~~

We will also use the [upper estimate (6)](../2026-12-19/iteration-of-the-angular-prime-averages.md#a-cyclotomic-measurement-and-its-operator-bound) that on the longer range $q\le Q$, $k\le N$, $N\ge Q^2$, the operator norm is $O(\sqrt{\ln(2N)})$.

Write $`J_0=\ln Q`$ and use a smooth function $w$ supported in $[-1,1]$, equal to one on $[0,1-\theta]$. We specify its decay below. With $`\mu_{\rm ar}`$ the Möbius function define

~~~math
 B_{qk}=\sqrt{\frac{\phi(q)}{k}}
        \sum_{r\ge1,\ q\mid kr}\frac{\mu_{\rm ar}(r)}{r}
                       w\!\left(\frac{\ln(kr)}{J_0}\right).
~~~

The matrix vanishes for $q>Q$. For $k,l\le Q^{1-\theta}$, use $`\sum_{q\mid kr}c_q(l)=kr\,1_{kr\mid l}`$ to get

~~~math
     (B^{\mathsf T}U)_{kl}
        =\sqrt{k/l}\sum_{kr\mid l}\mu_{\rm ar}(r)
                       w\!\left(\frac{\ln(kr)}{J_0}\right)
        =1_{k=l}.
~~~

We prove $`\|B\|_{\rm op}\ll_\theta 1/\sqrt{J_0}`$, which proves (2).

### Smooth cutoff and Euler factors

We can choose $w$ so that $f(x)=e^x w(x)$ has Fourier transform $`\widehat f(t)=\int f(x)e^{-itx}\,dx`$ satisfying

~~~math
                |\widehat f(t)|\ll_\theta
                                   \exp(-c_\theta |t|^{2/3}).
~~~

Indeed convolve the indicator of $[-\theta/3,1-2\theta/3]$ with the law of a sum of independent uniforms on $`[-a_j,a_j]`$, where $`a_j=b_\theta j^{-3/2}`$ with sum $\theta/4$. This has the stated support and plateau. For $f$ the convolution factors are individually multiplied by $e^x$. Each uniform factor contributes at most $`e^{a_j}\min(1,1/(|t|a_j))`$ in absolute value by direct integration. At least a constant times $`|t|^{2/3}`$ factors have $`|t|a_j\ge2`$ for large $`|t|`$. This gives the asserted decay and also smoothness by Fourier inversion.

For $`s=(1-it)/J_0`$ let $B(s)$ be the matrix with $(kr)^{-s}$ replacing $w$ in the definition of $B$, retaining only rows $q\le Q$ and columns $k\le Q^{1-\theta}$. The sum is absolutely convergent and

~~~math
                B=\frac1{2\pi}\int_{\mathbb R}\widehat f(t)B(s)\,dt.
~~~

Set $`T=1+|t|`$. We have

~~~math
                |1/\zeta(1+s)|\ll T^2/J_0 .                         \tag{3}
~~~

In fact for $`|s|`$ sufficiently small the sum for $\zeta(1+s)$ differs from $`\int_1^\infty x^{-1-s}\,dx=1/s`$ by $O(1)$, by integrating the absolute derivative. Otherwise use the absolutely convergent series for the reciprocal to bound it by $`\zeta(1+1/J_0)\ll J_0`$ and use $`T\gg J_0`$.

For a prime $p\le Q$ put $x=p^{-s}$, $v=p^{-1/2}$, $`h_0=1`$ and $`h_a=\sqrt{1-v^2}`$ for $a\ge1$. The matrix $\zeta(1+s)B(s)$ is a restriction of the tensor product over these primes of the matrices

~~~math
 M_{ab}=
 \begin{cases}
     h_a v^{b-a} x^b,&0\le a\le b,
     \\ -h_a v x^{b+1}/(1-v^2x),&a=b+1,
     \\ 0,&a>b+1 .
 \end{cases}                                                         \tag{4}
~~~

Here $a,b$ are the exponents of $p$ in $q,k$. Indeed the condition on $r$ at $p$ is automatic when $a\le b$, and forces the factor $-p^{-1-s}$ in the Möbius series when $a=b+1$, in place of $1-p^{-1-s}$. Primes above $Q$ give the ordinary zeta factors already removed.

### Bounding the inverse

Keep all nonnegative row exponents in (4) when bounding the Gram matrix from above as a quadratic form. Each column has finite support. The squared norm of column $b$ is at most $1/(1-v^2)$ since $`\sum_{a\le b}h_a^2 v^{2(b-a)}=1`$. For $`b<c`$ the Gram entry is exactly

~~~math
     v^{c-b}\bar x^b x^c
           \left(1-\frac{(1-v^2)\bar x}{1-v^2\bar x}\right)
       = v^{c-b}\bar x^b x^c\frac{1-\bar x}{1-v^2\bar x}.
~~~

Thus the absolute entries of the global Gram matrix are bounded by $`\prod_{p\le Q}(1-1/p)^{-1}\ll J_0`$ times the product of local kernels

~~~math
       K_p(b,c)=
       \begin{cases}
             1,& b=c,
             \\ p^{-|b-c|/2}\min(2,T\ln p/J_0),& b\ne c .
       \end{cases}                                                   \tag{5}
~~~

For the product bound, comparison with the Euler product at $`1+1/J_0`$ changes its logarithm by $`O(J_0^{-1}\sum_{p\le Q}(\ln p)/p)=O(1)`$, by the elementary prime upper bound on dyadic intervals.

Use the Schur test on the indices $k\le Q^{1-\theta}$ with positive weight

~~~math
      w_k^*=\prod_{p>2R}(R/\sqrt p)^{v_p(k)},\qquad R=2\sqrt T .
~~~

The small primes $p\le2R$ contribute a factor at most $`\prod_{p\le2R}(1+4/(\sqrt p-1))\le \exp(O(\sqrt R))`$ to each weighted row sum, by extending all the exponents of the column index to infinity. For $p>2R$ decrease in the exponent from the row index to the column index contributes at most $`\epsilon_p/(R-1)`$ after summing the possible decreases, where $`\epsilon_p=\min(2,T\ln p/J_0)`$. This occurs only at divisors of $k$, and $`\sum_{p\mid k}\epsilon_p\le T`$. An increase contributes at most $`\epsilon_p R/(p-R)`$. By the elementary prime upper bound,

~~~math
        \sum_{p\le Q}\frac{\epsilon_p}{p}\ll\ln(2T).
~~~

Indeed use $`T\ln p/J_0`$ up to $Q^{1/T}$, then sum the reciprocal prime bound over dyadic intervals above this point, starting at two if necessary. Multiplying the local row bounds now gives

~~~math
       \|\zeta(1+s)B(s)\|_{\rm op}^2
           \ll J_0\exp\!\left(C\sqrt T\ln(2T)\right).
~~~

By (3) and the decay of $\widehat f$, integration proves the desired bound on $B$.

## The cyclotomic projections at any small measure

Write $J=\ln d$. We have $H^{-1}\ll J^3$ by the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). Fix $c>0$ and take any integer $dH^{-c}\le n\le d^2$. Let $\mu$ be the sum of the folded Poisson probabilities of the roots, using atoms on the boundary. Use the circle of length one with kernel $`V(x)=-\ln|1-e^{2\pi i x}|`$ and pairing $`\mathcal B(u,v)=\int (V*u)\,dv`$. For the [optimizing density](../2026-12-18/using-powers-and-rotations-together-at-the-capped-density.md#the-hypotheses-and-the-new-upper-bounds) at width $n$ write

~~~math
 \begin{aligned}
    0\le\nu\le n+d,\qquad \int\nu=d,\qquad
    V*(\mu-\nu)=h-\Delta,\qquad h\ge0,\quad \Delta=\int h,
    \\ A=\sum_{k\ge1}\frac{|\widehat\nu(k)|^2}{k},\qquad
    E_P(n)\le n\Delta+A/2\le E_P(n)+d/2,
    \qquad n\Delta\ll A/\ln(n/d).
 \end{aligned}                                                       \tag{6}
~~~

Here $`E_P(n)`$ is the log volume of the first $n$ shifts less $nH$. The density is invariant by conjugation by uniqueness. We will use

~~~math
         d H^{-1/3}L\ll_c A\ll dJ,\qquad
                         \Delta\ll A H^c/d.                           \tag{7}
~~~

For the lower bound, $`E_P(m)\gg dH^{-1/3}L`$ at $`m=\lfloor c_0dH^{-4/3}L\rfloor`$ for small absolute $`c_0`$ by the [fourth root estimate used in (6)](../2026-12-21/an-abel-sum-and-a-cutoff-below-the-degree.md#a-shorter-range-without-the-discriminant-hypothesis). When $n\le m$, the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`E_P(m)\ll A\ln(m/d)/\ln(n/d)\ll_c A`$. Otherwise use monotonicity and (6). For the upper bound the [finite cutoff (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test) with both widths and cutoff equal to $n$ gives $A\ll d+S(n)$. The [smoothed discriminant bound (2)](../2026-12-21/an-abel-sum-and-a-cutoff-below-the-degree.md#an-almost-constant-sum-of-positive-densities) at smoothing $d^{-2}$ gives $S(n)\ll dJ$.

Put $Q=\lfloor\sqrt d\rfloor$. For each $q$ let $`C_q`$ be the sum of point masses at the primitive $`q`$th roots in turns. We claim

~~~math
       \sum_{q\le Q}\frac{|\mathcal B(\nu,C_q)|^2}{\phi(q)}
                                      =o(AJ).                          \tag{8}
~~~

For this, take arbitrary nonnegative $`u_q`$ supported on $q\le Q$, normalized by $`\sum_q\phi(q)u_q^2=1`$. Set $`C=\sum_q u_q C_q`$ of mass $M\le Q$. For any bounded density $\rho$ of mass at most $d$ bounded by $n+d$, the pairing with $C$ satisfies

~~~math
     |\mathcal B(\rho,C)|\ll
                          \sqrt{J\mathcal B(\rho,\rho)}+d^{-1}.        \tag{9}
~~~

Indeed up to $N=d^6$ apply the upper operator bound following (2) to $\widehat\rho(k)/\sqrt k$, and use $`\widehat C_q(k)=c_q(k)`$. The remaining terms cost $O(M\sqrt{d(n+d)/N})$ by Cauchy–Schwarz and Parseval. Absolute convergence here justifies evaluation against atoms.

The potential inequality $`V*\nu\le V*\mu+\Delta`$ gives $\mathcal B(\nu,C)\le M(H+\Delta)$ by the nonzero integral resultants of $P$ with the cyclotomic factors. The inequality holds at the atoms by continuity there. To obtain the other sign take $R=H^{-\min(c,1)/4}$ and the $m\asymp R/\ln R$ primes $p$ in $[R,4R]$. Let $`\nu_p`$ be the pushforward by multiplication by $p$. The [power and rotation inequality (4)](../2026-12-18/using-powers-and-rotations-together-at-the-capped-density.md#one-inequality-for-the-two-indices) gives

~~~math
        \mathcal B(\nu_p,\nu_r)
           \le 1_{p=r} A+(p+r)d(H+\Delta).
~~~

Since $R^2d(H+\Delta)=o(A)$, each diagonal is $O(A)$ and the energy of the average is $O(A/m)$.

Let $`C'_p=\sum_q u_{pq} C_q`$. Its weighted coefficient norm is at most $(p-1)^{-1/2}$ since $\phi(pq)\ge(p-1)\phi(q)$. Write $`[p]^*`$ for summing over all $p$ preimages of each atom, with full weight on each. Then $`[p]^*(C+C'_p)-C`$ is a nonnegative combination of the $`C_q`$ with mass $O(pM)$. Indeed an order $q$ prime to $p$ is retained on pulling back $`C_q`$, and an order divisible by $p$ is supplied by the pullback of the order divided by $p$ in $`C'_p`$. The kernel product identity gives $`\mathcal B(\nu,[p]^*C)=\mathcal B(\nu_p,C)`$. The resultant upper bound for the difference gives

~~~math
     \mathcal B(\nu,C)\ge
       \mathcal B(\nu_p,C)+\mathcal B(\nu_p,C'_p)-O(pM(H+\Delta)).
~~~

Apply (9) to the average of the $`\nu_p`$ in the first term and to each $`\nu_p`$ in the second with the coefficient norm factor. Their caps are unchanged under pushforward. The resulting lower bound is

~~~math
     -O\left(\sqrt{JA/m}+\sqrt{JA/R}+d^{-1}+RQ(H+\Delta)\right)
                                                       =-o(\sqrt{JA})
~~~

by (7). The upper bound is also $o(\sqrt{JA})$. Taking the supremum and splitting arbitrary signs proves (8).

## Returning to the finite band

Write $`z_k=\widehat\nu(k)/\sqrt k`$. By (8) and the tail bound in (9), the matrix $U$ with rows $q\le Q$ and columns $k\le d^6$ satisfies $`\|Uz\|_2=o(\sqrt{AJ})`$, using the indicated truncation. Apply (2) to the first $Y$ columns with $\theta=\eta$, since $Y\le Q^{1-\eta}$ eventually. The upper bound following (2) on the remaining columns yields

~~~math
       \sqrt J\,\|z_{\le Y}\|_2
          \ll_\eta o(\sqrt{AJ})+\sqrt J\,\|z_{>Y}\|_2.
~~~

Thus at every width specified in (6),

~~~math
          \boxed{\displaystyle
          \sum_{k>Y}\frac{|\widehat\nu(k)|^2}{k}\gg_\eta A .}         \tag{10}
~~~

Now take $c=\epsilon/2$ and $n=\lceil dH^{-c}\rceil$. From (6) the difference $`|s_k-\widehat\nu(k)|`$ is at most $2k\Delta$. Hence

~~~math
     \sum_{k\le Y}\frac{|s_k-\widehat\nu(k)|^2}{k}
         \ll Y^2\Delta^2=o(A)
~~~

by (7) and $Y^2/d\le d^{-2\eta}$. In particular $S(Y)\ll A$.

Put $`w_k=(1-k/(K+1))_+`$. Fejér smoothing of $\nu$ by these multipliers is nonnegative of mass $d$. Pair it with $`V*(\mu-\nu)\ge-\Delta`$ to get

~~~math
        \sum_{k\le K} w_k s_k\widehat\nu(k)/k
           \ge \sum_{k\le K} w_k |\widehat\nu(k)|^2/k-d\Delta .
~~~

The cost of replacing all the $`w_k`$ on the right by one, including the tail, is at most $nd/(K+1)$ by Parseval and the cap. This is $O(dH^{-1/3+\epsilon/2})=o(A)$ by (7). Also $d\Delta=o(A)$. On $k\le Y$ the terms on the left agree with the corresponding weighted squares on the right up to $o(A)$ in total by Cauchy–Schwarz. It follows from (10) that

~~~math
        \sqrt{(S(K)-S(Y)) A}
           \ge \sum_{Y\lt k\le K}w_k s_k\widehat\nu(k)/k
           \gg_\eta A .
~~~

Together with $S(Y)\ll A$ and (7) this proves (1). Its second inequality, independent of $\eta$, also follows directly from the [short cutoff bound (6)](../2026-12-21/an-abel-sum-and-a-cutoff-below-the-degree.md#a-shorter-range-without-the-discriminant-hypothesis).
