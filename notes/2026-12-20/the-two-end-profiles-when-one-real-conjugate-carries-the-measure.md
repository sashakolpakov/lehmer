# The two end profiles when one real conjugate carries the measure

## All bounded balanced sums at an exact time

Let $p$ be an $n$-bit prime, let $x$ have order at least $n$ modulo $p$, and take independent steps $x^I-x^J$, with $I,J$ uniform on $[0,n)$. Denote the probability of ending at $y$ after $h$ steps by $M_h(y)$ and write $M_h=M_h(0)$.

Use a sequence as in the [balanced exponential estimate](the-two-endpoints-of-a-positive-cayley-return.md#a-balanced-exponential-integral), with $S$ the log number of ordinary sums, $H\sim S/n\to0$ the log measure of a lifting unit, and $d\ln(3n)=o(S)$ for its degree $d$. Assume in addition that two of its conjugates are $e^b,e^{-b}$ with $b/H\to1$. This includes a Salem lift. Nothing here establishes that such a sequence exists or that it covers every possible failure of uniform growth.

For $\lambda>1$ put

~~~math
  G_\lambda(t)=\exp\left(\lambda\int_0^1
                            \frac{\cos(tu)-1}{u}\,du\right),\qquad
  R_\lambda(y)=\frac{\int_{\mathbb R}G_\lambda(t)\cos(ty)\,dt}
                     {\int_{\mathbb R}G_\lambda(t)\,dt}.
~~~

Suppose $2h/S\to\lambda>1$. For every fixed $K$ and all integer vectors $c$ with $\sum_i c_i=0$ and $\sum_{i<n}|c_i|\le K$, uniformly,

~~~math
  \boxed{\displaystyle
   \frac{M_h(\sum_i c_i x^i)}{M_h}
       =R_\lambda\left(\sum_i c_i e^{-Hi}\right)
          R_\lambda\left(\sum_i c_i e^{-H(n-1-i)}\right)+o(1).}       \tag{1}
~~~

For example, at the first $h$ with $4^h M_h\ge1$, take $\lambda=1/\ln2$ by the [exact crossing theorem](the-endpoint-law-at-the-first-cayley-return-crossing.md#a-test-at-the-specified-integer). For two sites on the left with $Hi\to u$ and $Hj\to v$, the ratio at $x^i-x^j$ tends to $R_\lambda(e^{-u}-e^{-v})$. It tends to one when $H|i-j|\to0$, even at the first two sites. At the two opposite endpoints the ratio tends to $(1-\ln2)^2$.

Thus the profile across a distance of order $1/H$ is specified by a single real integral. The proof below obtains equality from an upper bound by perturbing the *site weights* in both directions.

## A finite Gaussian comparison

For vectors $a_i,A\in\mathbb R^D$, real phases $\theta_i,\Theta$, nonnegative couplings $t_i$ and a centred Gaussian $Z$ of any covariance, put

~~~math
   W_\theta(Z)=\exp\left(\sum_i t_i\cos(a_i\cdot Z+\theta_i)\right).
~~~

Then

~~~math
   \frac{\mathbb E W_\theta(Z)\cos(A\cdot Z+\Theta)}
             {\mathbb E W_\theta(Z)}
    \ \le
   \ \frac{\mathbb E W_0(Z)\cos(A\cdot Z)}
             {\mathbb E W_0(Z)}.                                     \tag{2}
~~~

Indeed cross multiply and evaluate the difference using $Y-U,Y+U$ for the unshifted and shifted copies, with $Y,U$ independent Gaussians each with half the original covariance. The difference of cosines is

~~~math
               2\sin(A\cdot Y+\Theta/2)\sin(A\cdot U+\Theta/2).
~~~

The two weights combine to an exponential with exponent
$2\sum_i t_i\cos(a_i\cdot Y+\theta_i/2)\cos(a_i\cdot U+\theta_i/2)$. Expansion gives a sum of nonnegative multiples of squares, proving (2).

We apply this with word length $m$ satisfying $m/n\to1$, and

~~~math
          a_i=(e^{-bi},e^{-b(m-1-i)}),\quad 0\le i\lt m,\qquad
          A=\sum_i c_i a_i,\quad \Theta=\sum_i c_i\theta_i.
~~~

Take $\theta_i$ to be the phase of a uniform additive character on the order of the lifting unit evaluated at its $i$-th power, plus a common independent uniform angle. Shifting by $a_i\cdot Z$ preserves this law, by the two real evaluations. Multiply (2) by the shifted denominator and integrate over the phases. The upper bound on the right now applies to the cosine of $\Theta$ under the original phase law tilted by $\exp(\sum t_i\cos\theta_i)$.

For $0\le t_i\le C H$ with $C$ fixed the same bound applies, up to $o(1)$, to phases $\theta_i=2\pi\xi x^i/p+\phi$ with $\xi$ uniform modulo $p$ and $\phi$ the common angle. In fact the two tilted expectations agree up to $o(1)$ uniformly. Expand the exponential in powers of its exponent through order $n$. The signed readings, including the target, have total absolute coefficient sum at most $n+K$. A nonzero reading in the order has log absolute norm at most $d\ln(n+K)+mH=o(n)$ so cannot reduce to zero. The two expansions agree termwise, and the remaining tail is bounded by $\sum_{k>n}(C m H)^k/k!=o(1)$. Both denominators are at least one.

## The limiting upper bound and its equality at zero distance

Write $C_i=\cos\theta_i$. Start with constant weights $t_i=\lambda H$. More generally let $t_i=H(\lambda+\epsilon{\bf1}_{Hi\in J})$ for a bounded interval $J\subset[0,\infty)$ and $|\epsilon|<\lambda/2$. We can likewise perturb distances from the right end. For $Z$ of covariance $T^2 I$ fixed, remove $\exp(\sum t_i)$ from both integrals on the right of (2). The remaining weight at $Z=(t,s)$ tends to

~~~math
       G_\lambda(t)G_\lambda(s)\exp(\epsilon D_J(t)),\qquad
       D_J(t)=\int_J(\cos(te^{-v})-1)\,dv                              \tag{3}
~~~

for the left perturbation. This follows by Riemann sums at the two ends. On each half, dropping the other end's component costs at most $O((|t|+|s|)e^{-bm/2})$ in the exponent by the geometric series, and $b/H\to1$. The weights are bounded by one, so integration passes to the limit. Take $T\to\infty$ next, cancelling the Gaussian normalization constants. This gives the probability law proportional to (3) on $\mathbb R^2$, since $G_\lambda(t)\asymp(1+|t|)^{-\lambda}$ by integration by parts on $[1,|t|]$ after substitution. The comparison is valid for any moving bounded target $A$, by taking subsequences with a limit.

Write $\mathbb E_m$ for the tilted prime law at constant weights, and $E$ for the unperturbed probability proportional to $G_\lambda(t)G_\lambda(s)$ on $\mathbb R^2$, with $Z=(t,s)$ under $E$. The conclusion so far is

~~~math
            \mathbb E_m\cos\Theta\le E\cos(A\cdot Z)+o(1).            \tag{4}
~~~

At the first site the two sides agree to $o(1)$. Indeed $\mathbb E_m C_0=1-1/\lambda+o(1)$ by the [exponential increment formula](the-two-endpoints-of-a-positive-cayley-return.md#endpoint-and-interior-under-the-exponential-weights). Also $R_\lambda(1)=1-1/\lambda$, by integrating $(tG_\lambda(t))'$ over the real line and using

~~~math
                  t G_\lambda'(t)=\lambda(\cos t-1)G_\lambda(t).
~~~

There is the same equality at the last site.

Whenever (4) is an equality up to $o(1)$ for a moving target $\Theta$, perturbation gives

~~~math
     H\sum_{Hi\in J}\mathop{\mathrm{Cov}}_m(\cos\Theta,C_i)
        =\int_J\mathop{\mathrm{Cov}}_E(\cos(A\cdot Z),\cos(te^{-v}))\,dv
                  +o(1).                                             \tag{5}
~~~

Here and below the sum is over sites in the word. Indeed the perturbed inequality is true to $o(1)$ for each fixed sign and size of $\epsilon$ by (3). Both expectations have uniformly bounded second derivatives for small $\epsilon$, as the perturbing observables have bounded norms. Compare the slopes on both sides of zero and send $\epsilon$ to zero. The right perturbation gives the same identity with $H(m-1-i)$ and $s$.

## Moving along the interval

Set $u_i=\mathbb E_m C_i$. Compare deleting the first site and deleting the last. The expectation of $C_{i+1}$ after the first deletion equals that of $C_i$ after the second, by shift invariance. Expanding each change of density through first order gives

~~~math
   u_{i+1}-u_i=\lambda H\big(
               \mathop{\mathrm{Cov}}_m(C_{i+1},C_0)
                   -\mathop{\mathrm{Cov}}_m(C_i,C_{m-1})\big)+O(H^2).
~~~

Sum up to an index $j$ with $Hj\to v<\infty$. The sum involving $C_{m-1}$ tends to zero after multiplication by $H$, by (5) and independence of $t,s$. The sum involving $C_0$ gives

~~~math
     u_j\longrightarrow R_\lambda(1)
           +\lambda\int_0^v\mathop{\mathrm{Cov}}_E(\cos t,\cos(te^{-w}))\,dw
           =R_\lambda(e^{-v}).                                      \tag{6}
~~~

For the last identity, substitute $t=e^w r$ in the integral for $R_\lambda(e^{-w})$ and differentiate the density $e^w G_\lambda(e^w r)$. Its logarithmic derivative is $1+\lambda(\cos(e^w r)-1)$, bounded uniformly, and its integral is constant. This proves the identity without requiring a first absolute moment.

The same conclusion holds on the right. In the remaining case $H\min(j,m-1-j)\to\infty$ we have $u_j\to1$. To see this, adding sites increases every cosine expectation by the [two-copy covariance inequality](the-two-endpoints-of-a-positive-cayley-return.md#endpoint-and-interior-under-the-exponential-weights). Suppose $j\le(m-1)/2$ and fix $v>0$. Use the subinterval starting at $j-\lfloor v/H\rfloor$ of length $\lfloor m/2\rfloor$. The same argument for (6) applies at that width. Indeed the norm estimate and Riemann sums are unchanged. The endpoint formula there follows by taking left and right secants of the log partition function at lengths comparable with $m/2$ in the [balanced estimate (3)](the-two-endpoints-of-a-positive-cayley-return.md#a-balanced-exponential-integral), using monotonicity of the increments. Consequently $\liminf u_j\ge R_\lambda(e^{-v})$. Send $v\to\infty$ and use the reflected subinterval for sites in the other half.

This proves equality in (4) up to $o(1)$ for every single site, uniformly. It also disposes of any bounded number of sites with diverging scaled distances to both ends in an arbitrary target, by $\mathbb E_m|e^{\mathrm i\theta_j}-1|^2=2(1-u_j)$.

## From averages to all bounded integer combinations

Suppose a target $\Theta$ satisfies equality up to $o(1)$ in (4). For either choice of sign put

~~~math
    d_j^\pm=E\cos((A\pm a_j)\cdot Z)
                    -\mathbb E_m\cos(\Theta\pm\theta_j).
~~~

Both deficits are bounded below by $-o(1)$ uniformly by (4). The cosine product formula, equality for the individual means and (5) show that for each bounded interval $J$,

~~~math
                     H\sum_{Hj\in J}|d_j^\pm|\to0,                     \tag{7}
~~~

and likewise at the other end. Indeed the sum of the two deficits gives twice the difference of the product expectations. The limiting covariance integral in (5) agrees with the corresponding Riemann sum since the limiting characteristic function is continuous.

First use (7) with $\Theta=\theta_i$ and the minus sign. If $Hi\to v<\infty$ and $J=[v,v+\delta]$ for $\delta>0$, then

~~~math
  \limsup \frac{1}{\#\{j:Hj\in J\}}
     \sum_{Hj\in J}\mathbb E_m|e^{\mathrm i\theta_j}
                              -e^{\mathrm i\theta_i}|^2
     \le 2\sup_{w\in J}\left(1-R_\lambda(e^{-w}-e^{-v})\right).
~~~

This tends to zero as $\delta\downarrow0$. For general $\Theta$ satisfying the same hypothesis, use (7) on $J$ again. Replacing $\theta_j$ by $\theta_i$ in the phase average costs at most the square root of the displayed mean square by Cauchy–Schwarz. Replacing $a_j$ by $a_i$ in the limiting average costs $o_{\delta\downarrow0}(1)$ by uniform continuity. Thus $d_i^\pm\to0$. The argument at the other end is identical.

Starting with $\Theta=0$ and adjoining one signed site at a time proves equality in (4) for every bounded number of slots. All assertions are uniform by passing to subsequences where each slot has a limiting scaled distance from each end in $[0,\infty]$.

## Returning to exact integer times

Set $m=n$. For a target with $\sum_i c_i=0$ the common angle cancels and the preceding calculation is exactly the tilted prime expectation at $\sum_i c_i x^i$. Apply the [two exponential bounds (4)](the-endpoint-law-at-the-first-cayley-return-crossing.md#comparison-with-two-exponential-integrals) at parameters with limits $\lambda\pm 2\eta$ after division by $H$, with fixed $0<2\eta<\lambda-1$. The proof above applies unchanged to convergent parameters in place of fixed ones. Send $\eta$ to zero, using continuity of $R_\lambda(y)$ locally uniformly on $\lambda>1$ by integrable domination.

Replacing $b$ by $H$ in the targets costs $o(1)$ since $\sup_{i\ge0}|e^{-bi}-e^{-Hi}|=o(1)$. This proves (1).

The balance restriction matters. For example if $P$ is the minimal polynomial of the lift, a nonzero count at a target of bounded length requires $P(1)$ to divide $\sum_i c_i$. The norm estimate lifts the corresponding relation, and evaluation at one gives divisibility.

## At the factorial crossing

At the [first factorial crossing](a-single-endpoint-count-at-the-factorial-crossing.md#why-this-particular-crossing), or any integer time with $2h/S\to1$, the ratio in (1) tends to zero if at least one of the two real arguments stays bounded away from zero in absolute value. Indeed the [critical moment comparison (5)](a-single-endpoint-count-at-the-factorial-crossing.md#comparing-a-critical-moment-with-a-later-moment) bounds the ratio by the one at $2h'/S\to1+\eta$ plus $o(1)$ for any fixed $\eta>0$, by the same application as for the [endpoint avoidance estimate](a-single-endpoint-count-at-the-factorial-crossing.md#avoidance-of-both-ends). Send $\eta$ to zero in (1). The denominator in $R_{1+\eta}$ diverges by the power tail, whereas the numerator is uniformly bounded away from frequency zero by integration by parts since $G_{1+\eta}$ decreases on the positive ray.

The formula determines what the exact count would have to do across the entire end region for a sequence with one dominant real conjugate. It does not rule out such a sequence.
