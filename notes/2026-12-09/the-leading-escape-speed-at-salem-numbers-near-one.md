# The leading escape speed at Salem numbers near one

Fix a Salem number $\beta<2$ and put $H=\ln\beta$. Give the additive group of $O=\mathbb Z[\beta]$ the word metric with the $n$ generators $1,\beta,\ldots,\beta^{n-1}$ and their negatives. At each of $n$ independent times, hold with probability one half and otherwise take a uniform signed generator. Write $D_n$ for the distance of the final position from zero. There is a limit $v(\beta)=\lim_n\mathbb E D_n/n$. With $L=\ln(1/H)$ there are absolute constants and, for all sufficiently small $H$,

```math
       \frac{H}{L+\ln L+O(1)}\ \le\ v(\beta)
                   \ \le\ \frac{H}{L-2\ln L-O(1)} .
```

In particular, along any sequence of Salem numbers tending to one, $v(\beta)\sim H/\ln(1/H)$. This is a conditional asymptotic in the parameters, with the width limit taken first at each fixed number. The same limiting speed is observed at all sufficiently large reducing primes at width $n=\lfloor\log_2 p\rfloor$. A uniform positive speed at all the high-order prime multipliers would be equivalent to the Lehmer gap. [Distance formulation and prime quantifiers](distance-travelled-by-the-random-walk-on-the-original-power-generators.md)

## A limit and its prime transfer

Run a Poisson number of steps of mean $n$ with the same generator and hold probabilities. Splitting the Poisson events makes the signed integer coefficient at each site independent, distributed as a difference of two Poisson variables of mean $1/4$. Denote the expected word distance for this model by $a_n$. Concatenating two independent lists of widths $n,m$, multiplying the second list by $\beta^n$, gives $a_{n+m}\le a_n+a_m$. The limit of $a_n/n$ exists by subadditivity. Coupling fixed and Poisson times on the same path costs at most the absolute difference in the step counts, whose expectation is at most $\sqrt n$.

If $y$ is a reducing root in $C_p$, equality of two native words of $\ell^1$ coefficient norm at most $n$ after reduction gives a difference polynomial $F$ with $`\|F\|_1\le 2n`$. A nonzero $F(\beta)$ would have nonzero integer norm divisible by $p$, of absolute value at most $(2n)^d\beta^n$, where $d$ is the fixed degree. At the stated width this bound is below $p$ for all sufficiently large $p$ because $\beta<2$. Both the walk word and a shortest prime representation use at most $n$ steps, giving equality of distances.

## Concentration at a single native endpoint

There are absolute constants $c,C>0$ such that the probability of any individual native endpoint satisfies

```math
             \|P_n\|_\infty\le\exp[-nH(1-Ce^{-c/H})]                 \tag{1}
```

for all sufficiently small $H$. Indeed the characteristic function is nonnegative on the character torus of $O$ by laziness. If $t_j$ is the phase modulo one at $\beta^j$, the characteristic function after $n$ steps is bounded by $`\exp[-4\sum_{j<n}\|t_j\|_{\mathbb R/\mathbb Z}^2]`$, using $`1-\cos(2\pi t)\ge8\|t\|_{\mathbb R/\mathbb Z}^2`$. To integrate this bound split into $r=\lfloor1/(2H)\rfloor$ progressions of stride $r$ and apply Hölder with exponent $r$. On each progression the resulting integrand is bounded by the product of the characteristic functions of independent centered discrete Gaussians of variance parameter $\sigma^2=2r/\pi^2$. This follows by pairing opposite terms in the Poisson summation formula for the discrete Gaussian.

For clarity, write $A_s=\sum_{j\in\mathbb Z}e^{-j^2/(2s^2)}$. The integral on a progression of length $k$ is at most $(A_{\sigma/\beta^r}/A_\sigma)^k$. This is the reflected Gaussian calculation for the minimal polynomial of $\beta^r$, whose Mahler measure is $\beta^r$. The degree of $\beta^r$ is that of $\beta$ since $\beta$ is its only conjugate of modulus $\beta$. Every Gaussian-digit relation is a multiple of that minimal polynomial. Reflect its inside roots across the unit circle, scaling the factors to preserve their modulus there. The product then has constant coefficient of modulus $\beta^r$. Parseval preserves the squared norm of each coefficient product. On the first cofactor coordinates the resulting system is triangular with diagonal modulus $\beta^r$, so successive shifted Gaussian sums are bounded by $A_{\sigma/\beta^r}$ each. Dividing by $A_\sigma^k$ gives the claimed bound, allowing $k$ factors in the numerator since each is at least one. [Detailed reflected Gaussian estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md)

Taking $r$-th roots and multiplying over progressions, the negative logarithm per site is at least $r^{-1}\ln(A_\sigma/A_{\sigma/\beta^r})$. Poisson summation gives $A_s=\sqrt{2\pi}s(1+O(e^{-2\pi^2s^2}))$ at large $s$. Since $\sigma^2/\beta^{2r}\gg1/H$ and $rH$ stays bounded away from zero, this proves (1).

A ball of radius $\lfloor un\rfloor$ has size at most $\binom{2n+\lfloor un\rfloor}{\lfloor un\rfloor}$ by counting multiplicities of signed steps. At small $u$ its upper logarithmic growth rate is $u[\ln(1/u)+O(1)]$. Taking $u=H/(L+\ln L+C_0)$ with a sufficiently large absolute $C_0$, this rate is strictly below the exponent in (1). The probability of such a short representation tends to zero as $n$ tends to infinity, giving the lower bound on $v(\beta)$.

## A one-step alphabet for each block of powers

Take $m=\lfloor(L-2\ln L)/H\rfloor$ and $B=\beta^m$. For $H$ sufficiently small, the gaps between successive powers from $1$ to $\beta^{m-1}$ are at most $\Delta=B(\beta-1)=O(L^{-2})$. Starting at zero, select the largest of these powers which is at most one above the previously selected value. Stop upon reaching $\beta^{m-1}$. Include zero among the selected real digits and call the resulting alphabet $\mathcal D$. All gaps are at most one and, except possibly the last, at least $1-\Delta$. The last digit is at least $B-1$. Thus

```math
       [0,B]\ \subseteq\ \bigcup_{d\in\mathcal D}(d+[0,1]),
       \qquad \ln(|\mathcal D|/B)=O(L^{-2}).
```

By iteration every number in $[0,B^M]$ for $M=\lfloor n/m\rfloor$ lies in a translate of $[0,1]$ by a sum $Y=\sum_{j<M}d_jB^j$ with $d_j\in\mathcal D$. Every such sum uses at most $M$ of the original generators with positive sign. For a real walk endpoint $X$ subtract $q\beta^{mM-1}$ with $q=\lfloor X/\beta^{mM-1}\rfloor$. The new real target lies in $[0,B^M]$. For fixed $\beta$, $|q|=O_\beta(n)$ deterministically and $\mathbb E|q|=O_\beta(1)$ since the expected absolute input coefficient at every site is at most one and the sum of the corresponding real powers is geometric. We use $n$ large enough that $M\ge1$.

## The neutral conjugates at a typical target

Let $z_i$ be the real vector of unit-circle embeddings of $\beta^i$, with real and imaginary coordinates for one embedding from each conjugate pair. Write $U$ for the closed convex hull of all $\pm z_i$, $i\ge0$, on their real span, and $`\|\cdot\|_U`$ for its gauge. The orbit is bounded and $U$ contains a neighborhood of zero on that span. All constants in norm equivalences and finite coverings in the following argument may depend on the fixed $\beta$. The coefficients of $M$ in the exponential bounds will be absolute.

First take the digits $d_j$ uniformly and independently from $\mathcal D$. For every linear functional of dual norm at most one the neutral contribution from any single digit has absolute value at most one. The mean of their total neutral vector stays bounded as $M$ increases. At each conjugate $\zeta$ it is a fixed digit mean times $\sum_{j<M}\zeta^{mj}$, bounded since $\zeta$ is not a root of unity. Take a finite half-net of the dual unit sphere and apply Hoeffding's inequality to each functional. For every fixed $\epsilon>0$ the fraction of digit strings for which $`\|Y_{\rm neu}\|_U>\epsilon M`$ is at most $C_\beta e^{-c_0\epsilon^2M}$ for all sufficiently large $M$, with an absolute $c_0>0$.

For any one of these digit strings and any one allowed $q$, the real walk endpoints it can approximate lie in an interval of length one. There are at most $O_\beta((n+1)^d)$ possible native endpoints in any such interval. Indeed all other embeddings of the original walk have absolute value at most $n$, and the Minkowski embedding of $O$ is a fixed lattice. Packing bounded cells in the resulting box is uniform in its translate. Multiplying by the polynomial number of possible $q$ and using (1), the probability of any approximation with $`\|Y_{\rm neu}\|_U>\epsilon M`$ is at most

```math
  O_\beta((n+1)^{d+1})\exp\left(M\left[
  \ln(|\mathcal D|/B)+C e^{-c/H}\ln B-c_0\epsilon^2\right]\right).
```

Choose $\epsilon=C_1/L$ with a sufficiently large absolute $C_1$. The bracket is strictly negative. With probability tending to one all admissible sparse approximations have neutral norm at most $\epsilon M$, and at least one approximation always exists.

## Correcting the approximation in the order

The residual $R=X-q\beta^{mM-1}-Y$ has real value in $[0,1]$. On the preceding event its neutral norm is at most $`\epsilon M+\|X_{\rm neu}\|_U+|q|`$. Here $`\mathbb E\|X_{\rm neu}\|_U=O_\beta(\sqrt n)`$ by the second moment of independent centered steps. Its contracting coordinate has bounded expected absolute value because $\sum_{j\ge0}\beta^{-j}<\infty$, the digit approximation uses at most one copy of each power, and the top adjustment has bounded expected cost.

For any prescribed $J_0$, one can take finitely many indices $J_0\le i\le J_1$ whose vectors $\pm z_i$ have convex hull containing $\tfrac12 U$. Indeed the closure of a forward orbit of rotations on a torus is unchanged by deletion of a finite initial segment. Approximate the compact set of supporting directions of $U$ using finitely many such vectors. Therefore a neutral residual of gauge $s$ can be approximated to $O_\beta(1)$ in neutral norm by at most $2s+O_\beta(1)$ signed low powers: express it with nonnegative coefficients on that finite list, of total at most $2s$, and round to integers. The implied constants here may depend on the chosen indices. The correction contributes at most $\beta^{-J_0}(2s+O_\beta(1))$ in the contracting embedding, and $O_\beta(n)$ in the real expanding embedding.

Remove the resulting expanding real error down to absolute value at most one by greedy subtraction of signed powers with $O_\beta(\ln(2n))$ terms. For positive absolute residual at least one, choosing its largest lower power reduces the residual by a factor at most $1-1/\beta$; all exponents used are $O_\beta(\ln(2n))<n$ eventually. This adds at most $O_\beta(\ln(2n))$ to each of the other coordinates. Finally the fixed power basis gives an exact representation with cost at most $C_\beta$ times the sum of the absolute embedding coordinates, by inversion of its real embedding matrix. Take $J_0$ so large that $C_\beta\beta^{-J_0}\le1$. On the good event, the expected correction cost, with its indicator included, is at most $4\epsilon M+o_\beta(n)$. All terms proportional to $`\mathbb E\|X_{\rm neu}\|_U`$, $\mathbb E|q|$, the expected contracting-coordinate size, the rounding errors, or $\ln(2n)$ are absorbed into $o_\beta(n)$. The other event contributes $o_\beta(n)$ since the original walk uses at most $n$ steps. Adding the cost of $Y$ and the top adjustment gives $v(\beta)\le(1+O(1/L))/m$, as claimed.

## The actual degree-ten Lehmer number

For the real root $\beta=1.176280818\ldots$ of $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, the same method gives the strict numerical bounds

```math
                               0.030\lt v(\beta)<0.095 .
```

Use the exact peak exponent $`h_*=\tfrac14\ln(A_\sigma/A_{\sigma/\beta^4})`$ above with $r=4$ and $\sigma=\sqrt8/\pi$. It exceeds $0.1560$. A signed multiplicity vector contributes its $\ell^1$ norm to the length. Summing the geometric series on each integer coordinate shows that a ball of radius $un$ has cardinality at most $z^{-un}((1+z)/(1-z))^n$ for $0<z<1$. At $u=0.030$ and $z=3/200$ its logarithmic rate is less than $0.155994$. Continuity and the point-mass bound give the strict lower bound.

For the upper bound let $m=16$, $B=\beta^{16}$ and $R=\beta^{15}/(B-1)$. In a single block use zero and the following sixteen signed powers, listed by exponent:

* Negative sign on exponents $15,14,13,12,11,9,6,0$.
* Positive sign on exponents $3,7,9,11,12,13,14,15$.

The extreme digits are $\pm(B-1)R$ and the largest successive gap is below $1.712<2R$. The intervals $d+[-R,R]$ therefore cover $[-BR,BR]$. An integer top adjustment again suffices: choose the nearest multiple of $\beta^{mM-1}$, giving a reduced target inside $[-RB^M,RB^M]$ since $R>0.918$. Every ensuing block approximation has absolute real error at most $R$.

For Salem conjugates the gauge $U$ equals the maximum of the complex moduli. Indeed a multiplicative relation among the chosen unit conjugates up to a root of unity has all exponents zero. An automorphism of the splitting field sending one chosen conjugate to $\beta$ sends its omitted inverse to $\beta^{-1}$ and all other chosen conjugates to the unit circle. Taking absolute values makes that exponent zero. Kronecker's theorem now gives the full product of circles as orbit closure, with convex hull the product of discs. [The neutral torus of a Salem number](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)

Let $k(Y)$ count the occupied blocks. For any $t>0$, the logarithm of the number of block words with $`k(Y)+\|Y_{\rm neu}\|_U>sM`$, divided by $M$, has upper limit at most

```math
                       \ln(1+16e^t I_0(t))-ts,
           \qquad I_0(t)=\int_0^{2\pi} e^{t\cos w}\,\frac {dw}{2\pi}.
```

To verify this, first use one real projection of one conjugate. The exponential sum of $t$ times the projected value plus the digit count factors over the blocks. The logarithm of the product is at most $M$ times the logarithm of the arithmetic mean of its factors. Since $\zeta^m$ is an irrational rotation, each nonzero digit contributes $e^t I_0(t)$ to the limiting arithmetic mean regardless of its sign and exponent. A finite angular net gives the modulus up to an arbitrarily small additive error per block, and there are only finitely many conjugates. Apply the length-$`R`$ interval counting argument with $`h_*`$, using intervals of diameter $2R$ here. The probability of a cost greater than $sM$ tends to zero when $`ts>\ln(1+16e^t I_0(t))-mh_*`$.

The neutral correction can use $`(1+\eta)\|Y_{\rm neu}\|_U+o_\beta(n)`$ steps in expected cost on this event's complement, for any fixed $\eta>0$. In the correction proof take the convex hull of the finite low powers to contain $(1-\delta)U$ and their contracting values to be at most $\delta/C_\beta$, with $\delta$ sufficiently small for the chosen $\eta$. Original neutral fluctuations and all real correction costs still contribute $o_\beta(n)$. Letting $\eta$ tend to zero gives

```math
                    v(\beta)\le \frac{\ln(1+16 e^tI_0(t))-16h_*}{16t}.
```

At $t=5/4$ this is below $0.095$. To check the numerical margins one can use $1.1762808182<\beta<1.1762808183$ by substitution in the minimal polynomial. The Gaussian sums satisfy $A_\sigma>2.25675$ and $A_{\sigma/\beta^4}<1.20877$ by summing through $|j|\le8$ and bounding the remaining tails by geometric series. These two bounds give $`h_*>0.1560`$. The series $\sum_{j\ge0}(t/2)^{2j}/(j!)^2$ gives $I_0(5/4)<1.43048$ by retaining terms through $j=8$ and bounding its tail by a geometric series.

The count uses a walk of exactly $n$ steps and an alphabet drawn entirely from the first $n$ powers. Its asymptotic sharpness for Salem numbers would allow the speed to tend to zero if such numbers approached one. The existence of a uniform gap in Mahler measure remains open.
