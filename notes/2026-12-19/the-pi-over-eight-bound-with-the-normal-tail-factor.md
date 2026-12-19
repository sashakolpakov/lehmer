# The pi over eight bound with the normal tail factor

The [exponential test](a-square-root-test-for-matches-at-every-large-block-length.md#a-single-coefficient-in-the-exponential-bound) asks about $J(m)+D$, where $D=D(1)$ is the fraction of matches lost by translation by one. Here we prove a bound at the specified exponential coefficient on a family of finite instances sufficient for the full problem. It includes an extra factor of order $1/\sqrt{1+mD^2}$. The comparison is precise enough to locate the minimum to within $O((\ln m)^{3/2}/m)$ if uniform growth fails.

## Two checks on the counts

Use the [ordinary counts](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) at an odd prime $p$ and multiplier $y$ of order at least its bit length. As before, $F_s(x)$ counts partial differences at an omitted position, $Z_s=\sum_x F_s(x)$, $Z=\sum_s Z_s$. For $a$ in the prime field put

~~~math
       e(a)=1-\frac1Z\sum_{s,x}\sqrt{F_s(x)F_s(x+a)} .
~~~

Only the individual powers and their doubles are needed for the two checks. For $m\ge3$ set

~~~math
 \begin{aligned}
   L&=\ln m,\qquad u=\frac{\pi}{4}mD^2,
   \\ S&=\sum_{i\lt m} e(y^i),\qquad
   B=\sum_{i\lt m}\big(8 e(y^i)-2e(2y^i)\big).
 \end{aligned}
~~~

The conditions are

~~~math
      \boxed{\displaystyle
        S\le u+\frac{L^2}{\sqrt m},\qquad B\le\frac{L^3}{m}.}          \tag{1}
~~~

There is no condition on the random subset matches $J(m)$. Write $G(z)=2\Phi(-\sqrt z)$ with $\Phi$ the standard normal distribution function. Define the explicit number

~~~math
       l_m=\ln(m/2),\qquad
       b(m)=\frac{2}{\sqrt\pi}\sqrt{\frac{l_m}{m}}+G(l_m).
~~~

**Theorem 1.** On every instance passing (1), for sufficiently large $m$,

~~~math
 \boxed{\begin{aligned}
     J(m)&\ge\left(1-O(L^2/\sqrt m)\right) G(\max(1,u)),
     \\ J(m)+D&\ge b(m)-O(L^{3/2}/m).
 \end{aligned}}                                                       \tag{2}
~~~

In particular $J(m)\gg \exp(-\pi mD^2/8)/\sqrt{1+mD^2}$. No restriction on the size of the prime in terms of $m$ is used in (2).

**Theorem 2.** If uniform exponential ordinary subset growth fails, then at every sufficiently large integer $m$ there are arbitrarily large primes with eligible multipliers passing (1) and satisfying

~~~math
 \boxed{\begin{aligned}
               u&=l_m+O(L^{3/2}/\sqrt m),
               \\ J(m)&=G(l_m)+O(L/m),
               \\ J(m)+D&=b(m)+O(L/m).
 \end{aligned}}                                                       \tag{3}
~~~

Thus it would suffice to prove on the same family, for arbitrarily large $m$ and all sufficiently large primes depending on $m$,

~~~math
                     J(m)+D\ \ge\ b(m)+\frac{(\ln m)^2}{m}.           \tag{4}
~~~

Even a positive additive term growing arbitrarily slowly relative to $L/m$ in the sense of having ratio tending to infinity suffices. Conversely uniform growth bounds $D$ below absolutely by the [one-bit comparison](a-power-saving-test-using-only-matches-between-binary-subsets.md#why-growth-gives-a-fixed-margin), so it implies (4). The positive improvement (4) remains open.

## Proof of the lower bound

Apply the [normal tail inequality (1)](a-normal-tail-lower-bound-for-matched-subsets-in-an-abelian-group.md#two-quantities-from-individual-directions) with $v_i=y^i$ and cut weights $Z_s/Z$. Since $B\le L^3/m$, $S\le 2m$ and $x\ln(1+a/x)$ is increasing for $a>0$, the penalty in its second line is $O(L^4/m)$. On $z\ge1$ the logarithmic derivative of $G(z)$ is bounded in absolute value. This follows from the integral (5) there by differentiation and the normalized second moment bound. Now use (1) and $L^4/m=o(L^2/\sqrt m)$ to prove the first line of (2). The exponential form follows by integrating the normal density from $\sqrt u$ to $\sqrt u+1/\sqrt u$ for $u\ge1$.

To see the additive error at the minimum, let $\epsilon=O(L^2/\sqrt m)$ be the nonnegative relative error. For $u<1$ there is a fixed positive lower bound. For $u\ge1$ minimize

~~~math
             \frac{2\sqrt u}{\sqrt{\pi m}}+(1-\epsilon)G(u).
~~~

Since $G'(u)=-e^{-u/2}/\sqrt{2\pi u}$, the minimum for large $m$ occurs at $u=l_m+2\ln(1-\epsilon)$. For $\epsilon=0$ its value is $b(m)$. At the shifted point $G(u)\ll1/\sqrt{mL}$ by integrating the upper Gaussian tail. Thus the loss in the minimum is at most $O(\epsilon/\sqrt{mL})$, proving (2).

## A more accurate unit displacement

Use the [choice of independent classes](a-square-root-test-for-matches-at-every-large-block-length.md#choosing-a-prescribed-scale-and-many-copies) under failure of growth. Take the base unit $\beta$ with $H=\ln M(\beta)$ satisfying $|mH-l_m|\le m^{-2}$, possible by starting with log measure below $m^{-3}$ and taking powers without degree loss. Take a prime root of degree $k>m^5$ over the base field and reduce at arbitrarily large admitting primes after this choice. We use the [product of cut laws (4)](a-square-root-test-for-matches-at-every-large-block-length.md#what-a-cut-sees). Outside cuts of total weight $O(m/k)$, displacements in the $m$ coordinates act separately on

~~~math
                    \nu_t\otimes\mu_t^{\otimes(m-1)}.
~~~

The first coordinate is the law given an incoming zero and the others are full return laws. The norm comparison there applies also to displacements by twice a power. Nonnegative bounds averaged uniformly over the phase $t$ in either of the two possible class lengths hold up to a bounded factor on these cuts with the true weights. All errors below are averaged this way.

For either one-coordinate law $\lambda$ abbreviate $f=\sqrt\lambda$ and write $E(\lambda)=1-\langle f,T_1 f\rangle$, $`d(\lambda)=\mathop{\mathrm{TV}}(\lambda,T_1\lambda)`$. We need the following estimates, where $\mathbb E_t$ denotes the uniform phase average,

~~~math
 \begin{aligned}
       \mathbb E_t(\sqrt{E(\lambda)}-\sqrt H)^2&\ll H^2,
       \\ \mathbb E_t\|(T_1+T_{-1}-2I)f\|_2^2&\ll H^2,
       \\ \mathbb E_t|d(\lambda)-2\sqrt{H/\pi}|&\ll H .
 \end{aligned}                                                       \tag{5}
~~~

The first line follows from [the unit estimates (5)–(7)](a-square-root-test-for-matches-at-every-large-block-length.md#a-unit-step-at-one-phase) for $\mu_t$ and the squared distance $O(H^2)$ on average between the two square roots. For the second use the approximation there by the linear observable $`-d_0^*X(z)`$,

~~~math
       \mathbb E_t\sum_z
         |f(z+1)-f(z)+f(z)d_0^*X(z)|^2\ll H^2
                      \qquad(f=\sqrt{\nu_t}).
~~~

The law $\nu_t$ is even and $X$ is linear, so reflection gives the opposite sign for the other shift. Add the two formulas and transfer back to $\mu_t$ by the same squared distance bound.

For the last line the unit calculation reduces the assertion, at mean absolute cost $O(H)$, to the normal approximation for $\mathbb E(|V|\mid t)$ in that proof. We improve the error there by using a Fourier integral for the absolute value. In its notation $W=V/\sqrt H$ is a sum of deterministic multiples $a_j\eta_j$ of bounded martingale differences. Its coefficients satisfy

~~~math
                   \max_j |a_j|\ll\sqrt H,\qquad
                         \sum_j a_j^2=4+O(H).
~~~

The conditional second moments differ from $1/2$ by $O(H)$ in first norm. The conditional third moments are $O(\sqrt H)$ in first norm. Indeed for a digit of mean $v$ and second moment $r$ the centered third moment is $v-3rv+2v^3$ and $\mathbb E v^2\ll H$. These estimates use the uniform phase before conditioning on the particular clock value. At every earlier time the terminal phase is measurable.

Let $\phi_t(\theta)$ be the characteristic function of $W$ given its phase, and $`\phi_*(\theta)=\exp(-\theta^2\sum_j a_j^2/4)`$. For $|\theta|\le H^{-1/2}$ replace terms from latest to earliest by independent normals of variance $1/2$ before scaling. The mean absolute difference of the conditional characteristic functions at a single replacement, averaged over phases, is bounded by

~~~math
   C e^{-\theta^2\sum_{l>j} a_l^2/4}
        \left(H\theta^2a_j^2+
                 \sqrt H|\theta a_j|^3+|\theta a_j|^4\right).
~~~

Indeed the later terms are already normal. Expand through degree three at the current step conditional on the past, and take absolute values before averaging the conditional moment errors. The fourth moments are bounded. Moreover

~~~math
      \sum_j\theta^2 a_j^2 e^{-\theta^2\sum_{l>j}a_l^2/4}
                              \ll\min(1,\theta^2).
~~~

For the constant bound telescope the exponentials, using boundedness of $\theta^2a_j^2$. These estimates hold on finite truncations and pass to the limit by mean square convergence. Thus

~~~math
     \mathbb E_t|\phi_t(\theta)-\phi_*(\theta)|
                 \ll H(1+\theta^2)\min(1,\theta^2).
~~~

Use $`|x|=(2/\pi)\int_0^\infty(1-\cos(\theta x))\,d\theta/\theta^2`$, obtained by scaling and integration by parts. The integrated error up to $H^{-1/2}$ is $O(\sqrt H)$, and the remaining tail is $O(\sqrt H)$ trivially. Since the replacing normal has variance $2+O(H)$, restoring the factor $\sqrt H$ proves the last line of (5).

In particular the product gives

~~~math
 \begin{gathered}
    D=2\sqrt{H/\pi}+O(H),\qquad S=mH+O(m H^{3/2}),\qquad B\ll mH^2,
    \\ u=mH+O(mH^{3/2}).
 \end{gathered}                                                       \tag{6}
~~~

For $S$ use Cauchy–Schwarz on the first line of (5). The exceptional cuts contribute at most $O(m^2/k)$ to $S,B$, which is absorbed. This proves (1) for the construction.

## The random match to additive accuracy

We prove $J(m)=G(l_m)+O(H)$ with no approximation to the rate at which the primes grow. At a product cut put $E=E(\mu_t)$, $f=\sqrt{\mu_t}$, and

~~~math
         Q=\sum_z\frac{(f(z+1)-f(z))^4}{(f(z+1)+f(z))^2}
~~~

with zero for a vanishing denominator. Then $\mathbb E_t Q\ll H^2$ by (5) and [the discrete estimate (4)](a-normal-tail-lower-bound-for-matched-subsets-in-an-abelian-group.md#a-discrete-second-difference-estimate), or directly by the unit estimates in the product construction. Discard phases outside $H/2\le E\le 2H$ at cost $O(H)$ by (5). Restoring the omitted coordinate after calculating the match on the other $m-1$ coordinates costs at most $d(\nu_t)/2$ times that match fraction. This follows by matching the omitted coordinate separately for the lower bound and taking the marginal for the upper bound.

Use [the Fourier integral (2)](a-normal-tail-lower-bound-for-matched-subsets-in-an-abelian-group.md#fourier-inversion-for-the-smaller-mass) on those $m-1$ coordinates. With $d\lambda(v)=dv/(\pi(1+v^2))$, the fraction is

~~~math
    \int P(v)^{m-1}\,d\lambda(v),\qquad
        P(v)=\tfrac12\left(1+\sum_z f(z)f(z+1)
                           \cos\left(v\ln\frac{f(z+1)}{f(z)}\right)\right).
~~~

A product with a zero entry is taken to be zero. This factorization uses the product law before the Fourier integration. It does not multiply the individual minimum counts. We have

~~~math
      0\le P(v)\le1-E/2,\qquad
           P(v)=1-\tfrac12(1+v^2)E+O((v^2+v^4)Q).                   \tag{7}
~~~

Indeed for positive $a,b$,

~~~math
     |ab\ln^2(a/b)-(a-b)^2|+ab\ln^4(a/b)
                       \ll (a-b)^4/(a+b)^2 .
~~~

Use Taylor expansion at ratio one, homogeneity and bounded ratios towards zero and infinity. The inequality extends to zero with the above convention. Expanding the cosine gives (7).

Write $M=m-1$. For $|v|\le L$, compare $P(v)^M$ with $\exp(-(1+v^2)ME/2)$ using the difference of powers. The absolute error is at most

~~~math
           C M(1+L^4)(Q+E^2)\exp(-(M-1)E/2).
~~~

Its weighted integral over these frequencies and phases is $O(H)$ since $E\ge H/2$, $mH=L+O(1)$, and the mean of $Q+E^2$ on retained phases is $O(H^2)$. The Gaussian integral beyond $L$ is negligible. In the range $L<|v|\le c\sqrt{E/Q}$ for a sufficiently small absolute $c$, (7) gives $P(v)\le 1-v^2 E/4$, so this contribution is negligible as well. Beyond both cutoffs the integral of $P(v)^M$ is at most $C e^{-ME/2}\sqrt{Q/E}$.

To average this last bound observe that with $r=\sqrt{E/H}$, $\mathbb E_t(r-1)^2\ll H$. On $1/\sqrt2\le r\le\sqrt2$, the second derivative of $\exp(-MH r^2)$ is uniformly bounded and its first derivative at one is $O(L e^{-MH})$. Since $e^{-MH}=O(1/m)$, Taylor expansion gives a weighted mean of $e^{-ME}$ over retained phases of $O(H)$. Also the weighted mean of $Q/E$ is $O(H)$. Cauchy–Schwarz now gives the required $O(H)$ bound for the integrated tail. The same argument covers restoring the first coordinate, since the other match is at most $e^{-ME/2}$ and $\mathbb E_t d(\nu_t)^2\ll H$ by total variation bounded by square root distance and (5).

The Gaussian integral is $G(ME)$. To average it, expand $`G(MH r^2)=2\Phi(-\sqrt{MH}\,r)`$ about $r=1$ on the same interval. The second derivative is uniformly bounded and the first derivative at one is $O(\sqrt{L/m})=O(\sqrt H)$. This proves that the weighted average differs from $G(MH)$ by $O(H)$, including the discarded fraction. Finally $MH=l_m+O(H)$, proving the second line of (3). The last line follows from (6).

The extra normal tail factor in (2) is real on these examples. In particular, along the constructed sequence,

~~~math
         \sqrt{mD^2}\exp\left(\tfrac{\pi}{8}mD^2\right) J(m)
                                \longrightarrow 2\sqrt2/\pi .
~~~

The estimate at this exponential coefficient applies to $J(m)$ under (1). The stronger uniform estimate for $J(m)+D$ without the tail factor from the exponential test is still unproved.
