# The two generator energies of the square root of the stationary law

The Gaussian translation test uses a displacement growing like the inverse square root of the decay rate. We can instead use the **unit** displacement, retaining the first nonzero term of the correlation. Multiplication by $y$ has a different scale. The constants below are forced simultaneously.

## The finite test

On an odd prime field take a proper subset $E$ containing zero and a nonzero multiplier $y$. Keep only the edges in $E$ of the three maps $x\mapsto yx+c$, $c=-1,0,1$, with weights $1/4,1/2,1/4$. Assume strong connectivity. Take positive left and right eigenvectors $l,g$ at the Perron root $\lambda=e^{-h}$ and put

~~~math
       \pi(z)=l(z)g(z)/\sum_x l(x)g(x),\qquad f(z)=\sqrt{\pi(z)}
~~~

extended by zero. Use Euclidean norm with counting measure. Put $Tf(z)=f(z+1)$, $Mf(z)=f(y^{-1}z)$.

**Theorem.** Under failure of uniform exponential growth, the selected graphs $E=C_{\lfloor n/(8\rho)\rfloor}$ constructed in the [Gaussian test (2)](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#two-probabilities-at-a-zero-digit) have $h\to0$ and

~~~math
 \boxed{\begin{aligned}
        \|(T-I)f\|_2^2&=(2+o(1))h,
        \\ \|(M-I)f\|_2^2&=(1+o(1))h^2,
        \\ \|(T+T^{-1}-2I)f\|_2^2&=(12+o(1))h^2 .
 \end{aligned}}                                                       \tag{1}
~~~

In particular the following two ratios use only the probability vector and group actions,

~~~math
       \frac{\|(M-I)f\|_2}{\|(T-I)f\|_2^2}\longrightarrow\frac12,
       \qquad
       \frac{\|(T+T^{-1}-2I)f\|_2^2}{\|(T-I)f\|_2^4}
                                      \longrightarrow 3 .            \tag{2}
~~~

The denominator is nonzero because the support is proper. It would suffice to exclude either limit by a fixed margin for all graphs with $h$ small enough, $p$ of sufficiently large bit length $n=2^j$, $\ln|E|\le n/j$ and order of $y$ at least $n$. The choice of $f$ from the two Perron eigenvectors is part of the condition. We do not prove either exclusion.

## Controlling the sites at the boundary

Use the [forward and backward edge probabilities](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#two-probabilities-at-a-zero-digit) $q_c,q_c^-$ and the law $m$ of the destination $z$ of an edge conditioned on label zero. Put $\phi=\sqrt m$. At $z$ evaluate the forward law at $y^{-1}z$ and the backward law at $z$. Write $u,v$ for the respective signed biases and $r,s$ for the probabilities of moving with a nonzero label. Set $U=u/\sqrt h$, $V=v/\sqrt h$ on the support of $m$ and zero elsewhere. By the [transition theorem (2)](the-transition-law-on-a-finite-graph-of-carries.md#a-stationary-process-on-a-finite-set) in both directions and the [joint normal limit](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#why-the-two-limiting-biases-are-independent),

~~~math
 \begin{gathered}
       (U,V)\ \Longrightarrow\ (Z_1,Z_2)\quad\text{under }m,\qquad
               Z_1,Z_2\text{ independent standard normals},
       \\ 2r-1=u^2-h+o_{L^2}(h),\qquad
       2s-1=v^2-h+o_{L^2}(h).
 \end{gathered}                                                       \tag{3}
~~~

The two $L^2$ estimates each hold under the corresponding endpoint law before conditioning as well. The fourth moments of each rescaled bias tend to three before conditioning by the transition theorem, and the individual laws converge to standard normals. Thus the fourth powers are uniformly integrable, also under $m$ because the density change is bounded. Mixed moments of degree at most four therefore converge under $m$. Likewise $(r-1/2)^2/h^2$ and $(s-1/2)^2/h^2$ are uniformly integrable by (3).

Call $z$ good when $m(z)>0$ and $|u|,|v|,|r-1/2|,|s-1/2|$ are all at most $1/10$. The bad set has $m$-mass $o(h^2)$ by the just established uniform integrability. Its mass under either $\pi(z)$ or $\pi(y^{-1}z)$ is also $o(h^2)$. For each endpoint the event that its own probability of the zero digit is below $2/5$ has probability $o(h^2)$. Elsewhere its law is bounded by a constant times $m$. Finally

~~~math
                   \sum_{z\ {\rm bad}}m(z\pm1)=o(h^2).
~~~

Indeed if $z\pm1$ is good, the ratios of its neighboring weights to its weight are bounded below by a fixed positive constant by the eigenvector equations. The other terms are bounded by the bad mass itself.


## Expanding the square roots

Write $\bar q$ for the stationary probability of the zero label. By (3) we have $\bar q=1/2+o(h)$. At good sites the ratios of $Mf$ and $f$ to $\phi$ are the square roots of $\bar q/(1-r)$ and $\bar q/(1-s)$ respectively. Expansion gives

~~~math
 \begin{aligned}
      Mf&=\phi+\tfrac12 h\phi(U^2-1)+o_{\ell^2}(h),
       \\ f&=\phi+\tfrac12 h\phi(V^2-1)+o_{\ell^2}(h).
 \end{aligned}                                                       \tag{4}
~~~

Here $o_{\ell^2}$ is measured in counting measure, because the weight $\phi$ is already included. For example the Taylor remainder from the first denominator is $O((r-1/2)^2)$, which is $o_{L^2(m)}(h)$ by uniform integrability of $(r-1/2)^2/h^2$ and boundedness and convergence to zero in probability of $r-1/2$. The preceding boundary estimates allow us to include all sites in (4).

On good sites the eigenvector equations also give

~~~math
      \frac{\phi(z\pm1)}{\phi(z)}
            =\sqrt{\frac{r\pm u}{1-r}\,\frac{s\mp v}{1-s}}.
~~~

The log of the first ratio inside the radical equals $\pm2u+4(r-1/2)-2u^2+o_{L^2(m)}(h)=\pm2u-2h+o_{L^2(m)}(h)$. The omitted terms are bounded by a constant times $|u|^3+(r-1/2)^2+|u||r-1/2|$, which suffice by (3) and uniform integrability. Use the reverse formula for the second ratio and exponentiate. With $D=U-V$,

~~~math
     T^{\pm1}\phi
        =\phi\left(1\pm\sqrt h\,D+\tfrac h2 D^2-2h\right)
                                      +o_{\ell^2}(h).                 \tag{5}
~~~

The third-order error is controlled as for the log expansion, and the translated bad mass bound handles the complement of the good sites.

The terms $\phi(V^2-1)$ in (4) change by $o(1)$ in Euclidean norm under $T$ or $T^{-1}$. Indeed first truncate $V^2-1$ at a large fixed level. Then (5) controls the change of $\phi$ and the [local translation formula (3)](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#two-probabilities-at-a-zero-digit) shows the truncated factor changes by $o(1)$ in $m$-probability, hence in mean square. Remove the cutoff by uniform integrability of $V^4$ and unitarity of translation.

Thus the three respective leading vectors in (1) are $`\sqrt h\,\phi D`$, $h\phi(U^2-V^2)/2$ and $h\phi(D^2-4)$. Taking squared norms and using (3) gives the constants $2,1,12$, proving (1).

## The multiplication energy over many steps

Use the angular moments $m_a$ of the [root measure](the-angles-of-the-expanding-roots-in-one-prime-cycle.md#the-correlation-and-the-angular-measure). For positive integers $k$ with $kh\to0$ we have

~~~math
  \boxed{\displaystyle
    \frac{\|(M^k-I)f\|_2^2}{k^2h^2}
        =\frac1{k^2}\sum_{i,j=0}^{k-1}m_{i-j}^2+o(1).}                \tag{6}
~~~

We give the details since the joint normal law of the **differences** of the two biases alone would not suffice. The [small-measure reciprocity argument](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width) gives reciprocity of the unit. Hence the angular moments computed separately on the contracting and expanding sides, each normalized by $H$, both equal $m_a$.


### The forward biases at two different times

Take any fixed number of indices $0\le i_a\le k$ and a subsequence with $m_{i_a-i_b}\to C_{ab}$. Write $U_i(x)=U(y^{-i}x)$, $V_i(x)=V(y^{-i}x)$. Under $\pi$ we first prove that $`(U_{i_a})_a`$ tends to a centered normal vector of covariance $C$.

Use the stationary path $X_t$ in the order with $X_0$ reducing to $x$. The [additive approximation (3)](the-angles-of-the-expanding-roots-in-one-prime-cycle.md#the-additive-part-of-the-bias), restricted to the forward bias in its proof, gives

~~~math
                U_i(x)=w_+(\beta^{-1-i}X_0)/\sqrt h+o_{\Pr}(1).
~~~

Comparing $\beta^{-1-i}X_0$ with $X_{-1-i}$ adds $i+1$ digits with powers $\beta^{-1},\ldots,\beta^{-1-i}$. The [single-side calculation for (4)](the-angles-of-the-expanding-roots-in-one-prime-cycle.md#evaluating-the-observable-on-a-short-power) gives $w_+(\beta^{-j})=O(H)$ for these powers. Split each digit into its martingale difference and its conditional mean. Orthogonality bounds the $L^2$ cost of the first sum by $O(H\sqrt{i+1})$. The second costs $O(H(i+1)\sqrt h)$ by the triangle inequality. Both are $o(\sqrt h)$ uniformly. Thus by [the prediction estimates (2) and (7)](the-transition-law-on-a-finite-graph-of-carries.md#an-additive-observable-of-the-current-state),

~~~math
        U_i(x)= h^{-1/2}\sum_{l\ge1}c_l\eta_{-1-i-l}+o_{\Pr}(1).
~~~

Apply the [martingale replacement proof](the-transition-law-on-a-finite-graph-of-carries.md#normal-approximation) to any fixed linear combination. Before rescaling by $h^{-1/2}$ the combined deterministic coefficients have maximum $O(H)$ and sum of squares $O(H)$, so both errors there tend to zero. The limiting covariance follows from

~~~math
       \frac1{2h}\sum_{l\ge1} c_l c_{l+s}
             =\begin{cases}
                (e^{2H}-1)/(2h),&s=0,
                \\ -c_s/(2h),&s>0 .
              \end{cases}
~~~

The second identity is orthogonality of the shifted Blaschke coefficients. For $0<s\le k$ the same single-side expansion gives $c_s=-2H m_s+o(H)$ uniformly. This proves the forward assertion.

### Separating the two vectors

Write $D_i=U_i-V_i$ and $S_i=U_i+V_i$ here. Along any further joint limit, the vector $D$ of differences is centered normal of covariance $2C$ by the [composition theorem (7)](the-angles-of-the-expanding-roots-in-one-prime-cycle.md#composing-a-fixed-number-of-translations). In that calculation the vector $S$ of sums is unchanged up to $o_{\Pr}(1)$ by every translation in the composition. Indeed its two additive approximations now subtract. The two responses in the [short-power formula (4)](the-angles-of-the-expanding-roots-in-one-prime-cycle.md#evaluating-the-observable-on-a-short-power) agree up to $o(H)$ by reciprocity. Translation by $O(1/\sqrt h)$ copies followed by division by $\sqrt h$ still gives $o(1)$. Preservation of events in the composition proof transfers the approximation to every intermediate start.

For clarity, weight the likelihood ratio in that proof by a bounded continuous function of the sums. The expectation of the weighted ratio converges to the expectation of the function alone, by change of variables and this invariance under the inverse translation. The omitted mass tends to zero, and the ratios are uniformly integrable as proved there. For every real vector $t$ this gives

~~~math
            \mathbb E\left[F(S)e^{2t^{\mathsf T}D-4t^{\mathsf T} C t}\right]
                                 =\mathbb E F(S).
~~~

Thus $S$ is independent of $D$ by uniqueness of moment generating functions. Since $(S+D)/2$ is centered normal of covariance $C$ by the forward assertion, division of characteristic functions gives $S$ centered normal of covariance $2C$. It follows that the vectors of forward and backward biases converge to independent copies of the normal of covariance $C$, including when $C$ is singular.


### Summation and an atomless limit

Apply $M^i$ to (4) after subtracting and dividing by $h$. For bounded truncations of $(U^2-V^2)/2$ we may replace $M^i\phi$ by $f$ at cost $o(1)$ in norm, by (4) and $ih=o(1)$. Before this replacement the truncation error is uniformly small as the cutoff tends to infinity, by (3) and unitarity. Thus the inner products satisfy

~~~math
     h^{-2}\langle M^i(M-I)f,M^j(M-I)f\rangle
                       =m_{i-j}^2+o(1)\qquad (0\le i,j\lt k).
~~~

Indeed the two-vector limit gives this by the identity $\mathbb E Z^2 W^2=1+2c^2$ for standard jointly normal variables with correlation $c$. The error is uniform by taking subsequences of pairs. Sum the inner products and telescope to prove (6).

If the angular measures converge weakly to an atomless probability measure on the circle, then for any $k\to\infty$ with $kh\to0$ the right side of (6) tends to zero. In fact its main term equals

~~~math
       \int\!\!\int
         \left|\frac1k\sum_{a=0}^{k-1}(z\bar w)^a\right|^2
                                      d\mu(z)d\mu(w).
~~~

Away from the diagonal the integrand tends uniformly to zero. The mass of an arbitrarily small closed neighborhood of the diagonal has arbitrarily small upper limit by weak convergence of the product measures and absence of atoms. Therefore

~~~math
       \boxed{\displaystyle
                \sup_{0\le i\le R/h}\|(M^i-I)f\|_2=o(1)
                              \qquad(R>0\text{ fixed}).}              \tag{7}
~~~

To see this, divide the exponent into blocks of $k=\lfloor h^{-1/2}\rfloor$ and a remainder. Each full block costs $o(kh)$ and the remainder costs $O(kh)$ by (1). This last result requires the extra assumption on the angular measures. The two limits (2) do not.


## Longer polynomials in the atomless case

Under the same atomless limit hypothesis the [polynomial translation formula (1)](the-angles-of-the-expanding-roots-in-one-prime-cycle.md#the-correlation-and-the-angular-measure) extends from $Lh=o(1)$ to $Lh=O(1)$. We check the three uses of the shorter range.

First, (7) supplies the required uniform change of measure for every rotated index and its inverse. All short-power norm tests continue to hold, since $L=O(1/h)$ is polynomially bounded in $j$.

Second, write $r_a$ for the positive log moduli of the expanding conjugates, and $\theta_a$ for their arguments. Atomlessness gives $\max r_a=o(H)$, since otherwise a subsequence of a largest atom would converge to a point with positive limiting mass. At zero the two responses each equal $-(1-e^{-2H})$ by the constant term calculation. For $1\le s\le 2L=O(1/H)$ the coefficient of the log of the normalized Blaschke product is

~~~math
        -2H m_s+O\left(H(s\max r_a)^2\right)
                         =-2H m_s+o(H).
~~~

Also $H\sum_{s=1}^{2L}|m_s|=o(1)$. Indeed apply the double integral argument above with length $4L+2$ to bound the average of the squares through $2L$ when $L\to\infty$, then use Cauchy–Schwarz. Bounded $L$ is immediate. Thus the truncated log coefficients have maximum $O(H)$ and absolute sum $o(1)$. In the exponential series for either sign, convolutions of order at least two together cost $o(H)$ in each coefficient, by using the maximum in one factor and absolute sums in the rest. This proves the required angular response (4) in that proof, with error $o(H)$.

Finally, for $g=|\widehat f|$ we still need
$`\|\max_{|i|\le L}|g(y^i\,\cdot)-g|\|_2=o(1)`$.
For fixed $b$ divide the index interval into at most $2b+2$ parts of length at most $1+L/b$. At their endpoints the differences are $o(1)$ in norm by (7) and Parseval. The maximum variation within one part has norm $O(h(1+L/b))$ by summing single steps as in the [sampling argument](the-angles-of-the-expanding-roots-in-one-prime-cycle.md#removing-the-bound-on-the-number-of-terms). For the maximum over the parts use the square root of the sum of squared norms. This gives an upper limit $O(1/\sqrt b)$. Let $b\to\infty$. The remaining composition and sampling arguments are unchanged.
