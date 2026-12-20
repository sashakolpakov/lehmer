# A Gaussian solution attaining the Hankel bound at long widths

## How small the two tests can be

Use the [Hankel tests at growing widths (4a)](a-hankel-determinant-test-and-exact-recovery-from-the-two-ends.md#gaining-a-logarithm-from-a-longer-solution). Let $P$ be the minimal polynomial of an algebraic unit of degree $d\ge2$, with $H=\ln M(P)\le1$. We allow roots on the unit circle. Put

~~~math
    w\ge d,\qquad N=2d+w-1,\qquad T=1+w/d,\qquad
    r=\lfloor w/2\rfloor,\quad l=\lceil w/2\rceil.
~~~

All widths are integers. Let $D_P(q)$ be the log Euclidean volume of the first $q$ coefficient shifts of $P$ and $E_P(q)=D_P(q)-qH$. Use the real space of solutions $z=(z_0,\ldots,z_{N-1})$ of the recurrence $P(L)z=0$ on all fitting windows, with $L$ the forward shift. For a solution put

~~~math
      I(z)=\left|\det(z_{i+j})_{0\le i,j\lt d}\right|,\qquad
      Z(X)=\sum_{i\lt N}z_i X^i .
~~~

For $\theta\in\mathbb R$ let $a_1\ge\cdots\ge a_N$ be the absolute values of $Z$ on the rotated grid $e^{\mathrm i(\theta+2\pi j/N)}$ in decreasing order. For $I(z)>0$ use the two quantities

~~~math
 \begin{aligned}
 B_N(z)&=1+\frac1d\ln\left(\frac{\min_\theta\prod_{i=1}^d a_i}{I(z)}\right),
 \\ U_N(z)&=1+\frac12\ln(N/d)+\ln\left(\frac{\|z\|_2}{I(z)^{1/d}}\right).
 \end{aligned}
~~~

**Theorem.** With $Q=D_P(r)+D_P(l)$, one has

~~~math
 \boxed{\displaystyle
        1+\frac Qd\ \le\ \inf_z B_N(z)\ \le\ \inf_z U_N(z)
             \ \le\ 1+\frac Qd+
      O\left(1+\ln(1+TH)+\frac{E_P(w)}{d\ln T}\right).}                 \tag{1}
~~~

The constants are absolute. The last upper bound also holds for the **expectation** of $U_N$ at a standard Gaussian in the solution space, formed by projecting a standard Gaussian in $\mathbb R^N$ onto that space. In particular

~~~math
     \inf_z B_N(z)\asymp\inf_z U_N(z)\asymp 1+D_P(w)/d .
~~~

As $T\to\infty$ the relative error in (1) is $O((1+\ln\ln T)/\ln T)$ uniformly in the degree and polynomial. At a fixed ratio of width to degree, the construction has no additive $\ln d$ loss. The reason is a lower bound for a product of interpolation norms, with a separate smoothing scale near each crowded part of the circle.

The comparison identifies the remaining difficulty in using a single solution to prove a uniform [endpoint deficit](a-hankel-determinant-test-and-exact-recovery-from-the-two-ends.md#a-sufficient-condition-for-a-uniform-endpoint-deficit). At $w=d$, a bounded test value is equivalent, up to absolute constants, to $D_P(d)=O(d)$. The construction does not give this last estimate for arbitrary $P$.

## A lower bound using both sides of the rectangle

Write $V_a$ for the matrix of the first $a$ powers modulo $P$ in the power basis, as columns. Put $F=(z_{i+j})_{0\le i,j<d}$. The recurrence in both indices gives

~~~math
       (z_{i+j})_{0\le i\lt d+r,\ 0\le j\lt d+l}
                           =V_{d+r}^{\mathsf T} F V_{d+l} .
~~~

The product of the $d$ nonzero singular values is $I(z)e^Q$. Indeed in the $`d`$th exterior power each outside factor has rank one with the intermediate space one-dimensional, and its norm is the corresponding power-column volume given by [complementary minors (7)](the-volume-gained-by-appending-a-short-block-of-powers.md#bounding-both-parameters-by-one-gram-increment). As the largest index sum is $N-1$, the [circulant embedding](a-hankel-determinant-test-and-exact-recovery-from-the-two-ends.md#one-rectangular-determinant) bounds this product by $\prod_{i=1}^d a_i$ on every rotated grid. Parseval gives $B_N(z)\le U_N(z)$.

The functions $D_P$ and $E_P$ are nonnegative, nondecreasing and subadditive. Indeed the successive orthogonal lengths of the shifts decrease and are at least $e^H$ by monic orthogonalization. In particular $D_P(w)\le Q\le2D_P(w)$ and $E_P(w)\le Q$.

## The choice of solution

Write $\beta_1,\ldots,\beta_d$ for the distinct roots. Each real solution has a unique representation

~~~math
                       z_t=\sum_{i=1}^d c_i\beta_i^t
~~~

with conjugate-symmetric coefficients. Factoring $F$ through the Vandermonde matrix gives $`I(z)=|\mathop{\mathrm{disc}}P|\prod_i |c_i|`$. Define

~~~math
     P_i(X)=P(X)/(X-\beta_i),\qquad
     b_i=\min_{\deg A\le N-d,\ A(\beta_i)=1}\|P_i A\|_2 ,
~~~

where the norm is on coefficients and complex polynomials are allowed. For the standard Gaussian $z$ in the real solution space we claim

~~~math
          \sigma_i^2:=\mathbb E|c_i|^2=\frac{b_i^2}{|P'(\beta_i)|^2}.
                                                                         \tag{2}
~~~

Indeed a complex linear functional $\sum_{t<N}q_t z_t$ equals $c_i$ on that space precisely when the coefficient polynomial $\sum_{t<N}q_t X^t$ takes value $\delta_{ij}$ at every $\beta_j$, by complexification. Such polynomials are exactly $P_i A/P'(\beta_i)$ with the constraints above. In orthonormal coordinates on the real solution space the sum of squared moduli of the coefficients of the functional is $\mathbb E|c_i|^2$. Orthogonal projection of any representing vector onto the complexified space minimizes its norm, which proves (2).

In particular $I(z)>0$ almost surely. At least one of the real and imaginary parts of $c_i$ has variance at least $\sigma_i^2/2$, so $\mathbb E\ln|c_i|\ge\ln\sigma_i-O(1)$ by integration of the one-dimensional normal density. Independence between these functionals is unnecessary. Since $`\prod_i |P'(\beta_i)|=|\mathop{\mathrm{disc}}P|`$ and $`\mathbb E\|z\|_2^2=d`$, we obtain

~~~math
    d(\mathbb E U_N-1)
       \le \frac d2\ln N-\sum_i\ln b_i+O(d).                           \tag{3}
~~~

We will bound the right side by estimating all $b_i$ together.

## The circle estimate with a variable smoothing scale

On $\mathbb R/\mathbb Z$ let $V(x)=-\ln|1-e^{2\pi\mathrm i x}|$ and $\mathcal P_t$ be the Poisson semigroup with Fourier multipliers $e^{-t|a|}$. Use normalized Lebesgue measure. Put $\tau_i=|\ln|\beta_i||$ and $x_i=\arg(\beta_i)/(2\pi)$. For a smoothing parameter $v>0$ let $\mu_i$ be Poisson probability at angle $x_i$ and depth $\tau_i+v$, and $\mu=\sum_i\mu_i$. Thus $`H-V*\mu`$ is the logarithm of the smoothed polynomial modulus, treating each outer root by reflection across the circle. We have $\sum_i\tau_i=2H$.

Take $K=4N$ and let $E_v(K)$ denote the excess of the log shift volume at width $K$ for this smoothed modulus. Explicitly use half the log determinant of the $K$ by $K$ Toeplitz matrix with symbol $`\exp(2H-2V*\mu)`$, then subtract $KH$. We use the [circle potential identities (3)–(4)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#a-circle-potential). They give $0\le\nu\le K+d$ of mass $d$ and a nonnegative continuous function $h$, with $\bar h=\int h$, such that

~~~math
   \begin{aligned}
       V*\mu&=V*\nu+h-\bar h,\qquad
         \mu=\nu+2|D|h,\qquad
         \nu=K+d\ \text{on }\{h>0\}\ \text{a.e.},
       \\ K\bar h+\tfrac12\mathcal E(\nu)&\le E_v(K)+d/2,\qquad
             \mathcal E(\nu)=\int\nu(V*\nu).
   \end{aligned}                                                        \tag{4}
~~~

Here $|D|$ has Fourier multiplier $|a|$. For every zero $y$ of $h$ and the open components $J$ of $`\{h>0\}`$ use the [endpoint estimate (6)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#controlling-the-intervals-where-the-density-vanishes) and the [strengthened interval estimate (5)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals),

~~~math
       \int\frac{h(x)}{\mathop{\mathrm{dist}}(x,y)^2}\,dx\ll K,\qquad
       K^2\ln(K/d)\sum_J |J|^2\ll\mathcal E(\nu).                       \tag{5}
~~~

Define the depth at each point by

~~~math
           \eta(x)=1/N+\mathop{\mathrm{dist}}(x,\{h=0\}).
~~~

The zero set is nonempty since $\nu$ has mass $d$. We need two bounds,

~~~math
 \begin{aligned}
   N\int\eta\,d\mu &\ll d+E_v(K)/\ln T ,
   \\ \int \mathcal P_{\eta(x)}(V*\mu)(x)\,d\mu(x)
                   &\le 2E_v(K)+O(d+E_v(K)/\ln T).
 \end{aligned}                                                         \tag{6}
~~~

First, $\mu(J)\ll K|J|$. To check this use the [bump argument of (8)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#passing-to-a-factor-at-a-larger-width) on $\mu=\nu+2|D|h$. A smooth nonnegative bump $\phi$ equal to one on $J$, bounded by one and supported in the concentric interval of twice the length, has $`\||D|\phi\|_\infty\ll1/|J|`$ by scaling and Fourier summation. Outside its support $|D|\phi\le0$ by Poisson positivity. The first part of (5) at an endpoint of $J$ gives $`\int_{\mathop{\mathrm{supp}}\phi}h\ll K|J|^2`$. Hence

~~~math
        \mu(J)\le \int\phi\nu+2\int h |D|\phi\ll K|J| .
~~~

The first bound in (6) follows by summing $N|J|\mu(J)$ and using (4)–(5).

For the second bound, $\mathcal P_{\eta(x)}h(x)\ll K\eta(x)$ by (5) at a nearest zero $y$. Indeed the Poisson kernel at $x$ is at most a constant times $`\eta(x)/\mathop{\mathrm{dist}}(\cdot,y)^2`$ since $`\mathop{\mathrm{dist}}(x,y)\le\eta(x)\le1`$. Also $\mathcal P_t V\le V+t/2$ by $|1-e^{-t}z|^2\ge e^{-t}|1-z|^2$ for $|z|=1$. Apply these bounds to (4) and then use the first part of (6). The remaining integral is

~~~math
        \int(V*\nu)\,d\mu
          =\mathcal E(\nu)+\int (h-\bar h)\nu
          =\mathcal E(\nu)+K\bar h\le 2E_v(K)+d ,
~~~

which proves (6).

## A product of interpolation norms

Fix minimizing $A_i$ in the definition of $b_i$. Put

~~~math
           f_i=H-\ln^+|\beta_i|-V*(\mu-\mu_i).
~~~

Thus $e^{f_i}$ tends uniformly to $|P_i|$ on the circle as $v\downarrow0$. For each $x$ the Poisson kernel of depth $\eta(x)$ has supremum $O(N)$. Jensen's inequality applied to $e^{2f_i}|A_i|^2$ against that kernel gives, after averaging $x$ against $\mu_i$,

~~~math
    \ln\|e^{f_i} A_i\|_{L^2}
      \ge -\tfrac12\ln(CN)+
          \int \mathcal P_{\eta(x)}(f_i+\ln|A_i|)(x)\,d\mu_i(x).
                                                                         \tag{7}
~~~

For any polynomial $A$ of degree at most $N$, the factorization into roots and $\mathcal P_t V\le V+t/2$ give $\mathcal P_t\ln|A|\ge\ln|A|-Nt/2$. Also

~~~math
        \int\ln|A_i|\,d\mu_i
                      \ge -N\ln^+|\beta_i|-Nv/2 .
~~~

Indeed first remove the depth $v$ using this same bound. At the folded root use Poisson–Jensen on $A_i$ for an inside root and on its conjugate reversal for an outside root. The latter has value of modulus $|\beta_i|^{-\deg A_i}$ there, since $A_i(\beta_i)=1$. For a unit-circle root use that value directly. Therefore the total contribution of the $\ln|A_i|$ terms in (7) is bounded below by $`-NH-dNv/2-(N/2)\int\eta\,d\mu`$.

For the $f_i$ terms discard the nonnegative constant $H-\ln^+|\beta_i|$ and apply (6) to the sum of the negative potentials. The positive term for the omitted root satisfies

~~~math
 \begin{aligned}
       \int\mathcal P_{\eta(x)}(V*\mu_i)(x)\,d\mu_i(x)
       &\ge -\ln(1-e^{-2(\tau_i+v)-1/N})-N\int\eta\,d\mu_i
       \\ &\ge \ln N-\ln(1+2N(\tau_i+v))-N\int\eta\,d\mu_i .
 \end{aligned}                                                         \tag{8}
~~~

For the first inequality, at depths at least $1/N$ the derivative of $\mathcal P_t V(x)$ in $t$ has absolute value at most $1/(e^t-1)\le N$. Replace the variable depth by $1/N$ at the displayed cost, then integrate using the Poisson semigroup. The second follows from $1-e^{-t}\le t$.

Sum (7) and insert (6) and (8). Let $v\downarrow0$. All the estimates were uniform in $v$, and $E_v(K)\to E_P(K)$ by uniform convergence of the squared polynomial moduli and continuity of finite determinants. Parseval gives $`\|e^{f_i} A_i\|_{L^2}\to b_i`$. The result is

~~~math
 \boxed{\displaystyle
   \sum_i\ln b_i\ge
      \frac d2\ln N - NH-2E_P(K)
       -O\left(d+\frac{E_P(K)}{\ln T}+\sum_i\ln(1+2N\tau_i)\right).}    \tag{9}
~~~

In particular the entire $\tfrac d2\ln N$ term in (3) cancels. By concavity the last sum in (9) is at most $d\ln(1+4NH/d)$.

## Matching the lower bound

We explain the cost of returning to the two widths of the rectangle. For $q=r,l$, the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
           0\le E_P(K)-E_P(q)
                       \ll d+ E_P(w)/\ln T .                          \tag{10}
~~~

Indeed for $w/d$ sufficiently large, $K/q$ is bounded and $\ln(q/d)\asymp\ln T$. The estimate there for the difference of the two maxima costs $O((E_P(q)+d)/\ln T)$ since the energy of the optimizing density at $q$ is at most $2E_P(q)+d$ after taking the smoothing limit. Passing from the maxima to the determinants costs $O(d)$. For bounded $w/d$ use $K\le12w$ and subadditivity of $E_P$.

Now (3), (9) and (10) give

~~~math
   d(\mathbb E U_N-1)
       \le wH+E_P(r)+E_P(l)
            +O\left(d+d\ln(1+TH)+E_P(w)/\ln T\right)
~~~

since $(N-w)H\le2d$ and $N/d\le 2T$. This proves (1).

For the relative error, every consecutive block of $d$ power columns is an integral basis since the constant coefficient is a unit. Apply concavity of log determinant to the Gram matrices of the disjoint complete blocks to see that
$D_P(q)\ge(d/2)\ln\lfloor(d+q)/d\rfloor$.
Consequently $Q/d\gg\max(\ln T,TH)$ for large $T$. If $TH\le\ln T$, then $\ln(1+TH)\le\ln(1+\ln T)$. For $TH>\ln T$, use that $\ln(1+x)/x$ decreases. Together with $E_P(w)\le Q$ this gives the stated relative error.

The Gaussian choice can also be made with high probability. The bound on $U_N$ in (1) holds with an additional $u$ on the right except with probability $O(e^{-u/4})$ for every $u>0$. Indeed $`\ln(\|z\|_2/\sqrt d)\le u/2`$ except with probability at most $e^{-u}$. Further $\mathbb E(\sigma_i/|c_i|)^{1/2}\ll1$ by the same one-dimensional normal estimate as in (2). The arithmetic-geometric mean inequality and Markov give
$\frac1d\sum_i\ln(\sigma_i/|c_i|)\le u/2$ except with probability $O(e^{-u/4})$. Apply (9) to the resulting bound for $U_N$. Thus a random solution attains the relative asymptotic in probability as $T\to\infty$.
