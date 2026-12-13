# The density in narrow spectral intervals at a neutral conjugate

Let $y$ be a fixed nontorsion algebraic unit of degree $d$, of logarithmic Mahler measure $0<H<\ln2$, with a conjugate $z$ of modulus one. This includes Salem numbers below two. At every prime admitting a reduction $x$ of $y$, take $n=\lfloor\log_2p\rfloor$ and the power Cayley cosine average
```math
 C_n(h)=n^{-1}\sum_{j\lt n}\cos(2\pi h x^j/p).
```
The lazy graph eigenvalue is $(1-C_n)/2$. Write $I(s)$ for the exponential cost per site of the upper tail $C_n\ge s$, at any fixed $0<s<1$. This rate exists, is continuous in the interior, and can be computed variationally on the character torus of $\mathbb Z[y]$. More precisely, it is $H$ minus the supremum of metric entropy among invariant probability measures for multiplication by $y$ whose mean of the first cosine is at least $s$. The fixed-unit tail rate holds both for Haar measure on the torus and for normalized counting on the finite character group at these widths. [Torus large deviations and finite-character coupling](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md)

For **every** fixed $s\in(0,1)$ and every positive halfwidth $w_p\to0$ with $\ln(1/w_p)=o(\ln p)$, one has at every such reducing prime
```math
  \frac{1}{n}\ln\!\left(p^{-1}\#\{h:|C_n(h)-s|\le w_p\}\right)
                         \longrightarrow -I(s).                          \tag{1}
```
In particular the unit interval about total sine-squared energy $n/4$ has the exact same exponential rate as the cumulative tail at that level. The prime is unrestricted among the reductions. No rate uniformity in the field is used.

At polynomially smaller widths let $0<\tau<(1-H/\ln2)/d$ and take $w_p=p^{-\tau}$. The following weighted count has an exact exponent at **each** $s\in(0,1)$. Define $u_j=(\mathop{\rm Re}z^j,\mathop{\rm Im}z^j)$ and
```math
    V_n(h)=n^{-1}\sum_{j\lt n}u_j\sin(2\pi h x^j/p).
```
Then
```math
 \lim_{p\to\infty}\frac{1}{\ln p}
   \ln\!\left(\sum_{|C_n(h)-s|\le w_p}|V_n(h)|^2\right)
                   =1-I(s)/\ln2-\tau.                                   \tag{2}
```
In the unweighted count the same number is a lower bound for the limit inferior at every $s$. Equality holds for Lebesgue-almost every $s$; the exceptional set may be taken independent of $\tau$. Since $I(s)\le H$, the count exponent in (2) is positive in the specified range.

## Integration over one neutral plane

A point of the native character torus is a homomorphism $\chi:\mathbb Z[y]\to\mathbb R/(2\pi\mathbb Z)$. Set $\theta_j=\chi(y^j)$ and $C=n^{-1}\sum_j\cos\theta_j$. Add to this character the real linear form that sends $y^j$ to $t\cdot u_j$, for $t\in\mathbb R^2$. This is well-defined by the chosen field embedding. Differentiation in $t$ gives $\nabla C=-V$ and $\Delta C=-C$ because each $u_j$ has Euclidean length one. Haar measure is invariant under this two-parameter group of translations. Integration by parts therefore gives the following exact identity for $0<a<b<1$:
```math
   \int_{a\lt C\lt b}|V|^2\,d\chi
        =\int_a^b\int_{C>v} C\,d\chi\,dv.                              \tag{3}
```
Use a clipped linear function $g$ with derivative one on $(a,b)$ and zero outside, and integrate $\nabla g(C)\cdot\nabla C=-g(C)\Delta C$ in the integration-by-parts sense. Equivalently write $g(C)=\int_a^b 1_{C>v}dv$. Smoothing the clipping gives the identity; the level sets have Haar measure zero because $C$ is a nonconstant real-analytic trigonometric polynomial. In particular the weighted shell mass lies between $(b-a)b\Pr(C>b)$ and $(b-a)\Pr(C>a)$. The ordinary shell mass is at least the weighted mass, since $|V|\le1$.

## Reading the identity at the prime

Use the coupling in the cited fixed-source tail proof. In embedding coordinates the axis weights are $W_\sigma=\sum_{j<n}|\sigma y|^j$, with product $O_y(n^d e^{nH})$, counting a complex plane twice. The evaluation ideal has index $p$; the product formula gives a shortest-length lower bound for its trace dual after scaling each coordinate by $W_\sigma$. Minkowski's second theorem then gives a covering radius $O_y((\prod W_\sigma/p)^{1/d})$. Rounding a Haar character to the nearest finite character in that scaled metric couples the respective uniform measures. The sum of all circular phase discrepancies is at most a constant depending on $y$ times this radius. Consequently the changes in $C$ and $V$ are both at most
```math
       \epsilon_p=p^{-(1-H/\ln2)/d+o(1)} .
```
This uses $|u_j|=1$ for the second observable.

For either width in the statement, compare the finite shell with native shells of halfwidths $w_p\pm\epsilon_p$. The fixed-level native tails at their endpoints have mass $\exp[-n I(s)+o(n)]$ by monotonicity and continuity of $I$. Equation (3) gives native weighted mass $w_p\exp[-nI(s)+o(n)]$ for each comparison shell. The change in the squared weight under coupling is at most $2\epsilon_p$ on the enlarged shell, whose Haar mass is at most $\exp[-nI(s)+o(n)]$. The strict margin in the width exponent absorbs this error. This proves (2) and its unweighted lower bound. At subexponential widths the ordinary cumulative upper bound has the same exponential rate, proving (1).

For the almost-everywhere upper bound, first fix a rational $\tau$ in the stated range and an interior rational interval $J=[a,b]$. On the native torus put $w_n=2^{-\tau n}$. Fubini gives, for any fixed $D>0$,
```math
  \int_J \Pr(|C_n-s|\le D w_n)\,ds
      \le 2D w_n\Pr(C_n\ge a-Dw_n)
      =O(w_n)\exp[-nI(a)+o(n)] .
```
Markov's inequality and Borel–Cantelli give, for almost every level in $J$, the corresponding pointwise upper bound with an extra factor $e^{\eta n}$ for every rational $\eta>0$ and all large $n$. Take a countable family of intervals with left endpoints approaching the tested level from below and send $\eta$ to zero. The coupling error is $o(w_n)$, so a fixed $D=2$ covers every prime of that dyad for all large $n$. Finally approximate any real $\tau$ from below by rational values and use monotonicity of the counts. This proves the asserted simultaneous exceptional-set statement. The proof keeps the counting interval centered at the prescribed level even as its width shrinks.
