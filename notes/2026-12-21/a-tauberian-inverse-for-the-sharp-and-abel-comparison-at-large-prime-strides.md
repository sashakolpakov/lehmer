# A Tauberian inverse for the sharp and Abel comparison at large prime strides

## The experiment and the inverse

At an $n$-bit prime $p$, take $x\in\mathbb F_p^\times$ of order greater than $p^{1/3}$. Set

~~~math
 v=\lfloor\ln n\rfloor,\qquad T=\ln v,\qquad W=\lfloor n/v\rfloor,
 \qquad u=(\ln2)/68,\qquad
 b_l(y)=\min\left(1,\frac{\ln|\{\sum_{i=0}^{l-1}\epsilon_i y^i:
                                          \epsilon_i=0,1\}|}{ul}\right).
~~~

Use the [signed comparison of a sharp cutoff and an Abel average](a-single-scale-and-the-first-loss-in-the-abel-comparison.md#a-finite-experiment) with one change. **Start at the first prime above $T^4$.** Pair successive primes from there, without overlap. For each pair $(r,q)$ with $q\le v$, in order, put

~~~math
               D_{p,x}(t)= b_W(x^r)-b_v(x^{q^2})
~~~

on the next interval of length $2\ln r$, starting at $t=0$. Set it to zero after the last pair. Put

~~~math
 \begin{aligned}
 J_n^+ &= \max_{p,x}\int_0^\infty
       (\mathbf1_{\{y\le1\}}-e^{-y})D_{p,x}(Ty)\,dy,
 \\ a &= \ln\frac{1+\sqrt{1+8/\mathrm e}}2,\qquad \kappa=1-e^{-a},
 \\ V &=1-a+2/\mathrm e-e^{-a}-e^{-1-2a}=0.5001402645\ldots,\qquad
 E_n=V-J_n^+ .
 \end{aligned}
~~~

The superscript indicates the later starting prime. The integral still uses both signs.

For a nontorsion algebraic unit $\theta$, let $d_\theta$ be its degree and $s_\theta=\min(1,\ln M(\theta)/u)$. Define

~~~math
        m(X)=\min\big(\{1\}\cup\{s_\theta:\ln d_\theta\le X\}\big)
                   \qquad(X\ge0).
~~~

This minimum exists by finiteness in bounded degree and measure. The two statements below concern the same maximum over finite cyclic groups.

**Abelian estimate.** As $n\to\infty$,

~~~math
 \boxed{\displaystyle
       E_n\sim \inf_{X\ge0}\left(Vm(X)+\kappa\frac X T\right).}       \tag{1}
~~~

Starting at two would introduce an [additional term](a-single-scale-and-the-first-loss-in-the-abel-comparison.md#the-initial-negative-contribution) of size $1/(6s_\theta^2 T^2)$. The shift removes that term even at the smallest scale allowed by the degree bound.

**Tauberian converse.** Take $\rho>0$ and $\delta\in\mathbb R$, or $\rho=0$ and $\delta<0$. Let

~~~math
 h(X)=X^{-\rho}(\ln X)^\delta,\qquad
 T_n=\ln\lfloor\ln n\rfloor=\frac{X_n}{h(X_n)},\qquad
 C(A)=\inf_{z>0}\left(VAz^{-\rho}+\kappa z\right).
~~~

Use the unique sufficiently large solution for $X_n$. For every $0<A<\infty$,

~~~math
 \boxed{\displaystyle
  m(X)\sim A h(X)\quad\Longleftrightarrow\quad
                    E_n\sim C(A)h(X_n).}                              \tag{2}
~~~

Both $O$ and $\gg$ also transfer separately between these scales. With no assumption that either quotient converges,

~~~math
       \liminf_n\frac{E_n}{h(X_n)}
         = C\left(\liminf_{X\to\infty}\frac{m(X)}{h(X)}\right),        \tag{3}
~~~

where $C(0)=0$ and $C(\infty)=\infty$. This is a converse for the actual degree minima, including possible jumps. It does not require convexity or a bound on the spacing of record degrees.

**Consequence.** The [discriminant estimate](a-radial-saving-in-the-powered-discriminant-bound.md) gives

~~~math
 E_n\ge (c_*-o(1))\left(\frac{\ln T}{T}\right)^{3/4},
 \qquad c_*=\frac43\left(\frac{\kappa}{4}\right)^{3/4}
                 \left(\frac{27V}{4u}\right)^{1/4}
                =0.87586904\ldots .                                  \tag{4}
~~~

A strict increase of the coefficient in (4) is equivalent to a strict increase in the universal lower coefficient $9/4$ at the scale $(\ln\ln d/\ln d)^3$. A lower bound of order $T^{-2/3}$ here would already give $H\gg1/(\ln d)^2$ for $H=\ln M(\theta)$. The [ordinary binary growth criterion](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#the-two-directions-of-the-abel-test) and (1) show that a fixed positive lower bound on $E_n$ even along a subsequence would give uniform exponential growth. The estimates here leave that fixed bound open.

## A finite estimate with the degree cost retained

For $0\le B\le1$ write

~~~math
 \mathcal V(B)=\max_{|F|+|G|/2\le B}
       \left(\int_F(1-e^{-y})\,dy+\int_G e^{-y}\,dy\right)
~~~

over measurable $F\subseteq[0,1]$, $G\subseteq(1,\infty)$. Sets of measure zero do not matter. We claim

~~~math
 \boxed{\displaystyle
 J_n^+=\max_\theta (1-s_\theta)
        \mathcal V\left(\left(1-\frac{\ln d_\theta}{T}\right)_+\right)
              +O\left(\frac{\ln T}{T}\right).}                       \tag{5}
~~~

The same estimate holds with both word lengths equal to $v$ and just the pairs $q\le2T^4$. For this shorter experiment one may also lower the order requirement to $`\mathop{\mathrm{ord}}_p(x)\ge n`$.

To compute $\mathcal V(B)$ take all points with $1-e^{-y}>z$ before one and $2e^{-y}>z$ after one. Choose $z$ so

~~~math
       (1+\ln(1-z))_+ +\tfrac12(\ln(2/z)-1)=B,\qquad
                                  \kappa\le z\le 2/\mathrm e .
~~~

This is optimal by subtracting $z$ times the length cost. The two intervals end by $1+2a<2$, and the cutoff $z$ is the marginal gain per unit of budget. Indeed the difference quotient between any two budgets is between the corresponding cutoffs by the same subtraction. Thus $\mathcal V$ is strictly increasing, concave and $2/\mathrm e$-Lipschitz. At $B=1$ the intervals are $[a,1]$ and $(1,1+2a]$, giving

~~~math
          \mathcal V(1)=V,\qquad
          \mathcal V(1-h)= V-\kappa h+O(h^2)\quad(h\downarrow0).
~~~

The quadratic error follows by differentiating the budget expression near $\kappa$.

### Upper bound

Write $\lambda=\inf_\theta s_\theta$. In the long experiment if there is no positive contribution before one, the integral is at most $(1-\lambda)/\mathrm e$, since all readings lie in $[\lambda,1]$ by the [finite inverse theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime). The maximum in (5) tends to $(1-\lambda)V$ by using fixed units. This suffices since $V>1/\mathrm e$, including the case $\lambda=1$. In the shorter experiment it suffices to consider at least one reading below one.

The [prime number theorem](https://alexkontorovich.github.io/PrimeNumberTheoremAnd/blueprint/corollaries-chapter.html) gives enough pairs with $q\le 2T^4$ to cover $0\le y\le2$. Thus in either remaining case there is a reading $b_v(x^j)<1$ for some $j\le4T^8$. Use the [simultaneous lift](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime). The order of $x^j$ is at least $v$, and we get a unit $\alpha$ reducing to $x$ with

~~~math
 d\le jv/40,\qquad \ln d\le T+O(\ln T),\qquad H=\ln M(\alpha)\lt u .
~~~

The norm bounds there give exact transfer to $\alpha$ for the short readings. For the long readings a nonzero difference has log absolute norm at most $d\ln W+rWH<\ln p$, since $r\le v$ and $u<\ln2$. All readings are at least $s=H/u$.

For $j=r$ or $q^2$ in the entire experiment, put $e_j=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]$. The log measure at that power is $jH/e_j$. A prime stride $\ell>T^4$ can give a reading below one only through a full degree drop. Here is a direct argument. For any nontorsion unit $\gamma$ of degree at most $d$ the [degree estimate](a-radial-saving-in-the-powered-discriminant-bound.md#consequences-for-the-radii-and-ordinary-sums) gives $T^4\ln M(\gamma)\to\infty$ uniformly. Bounded degrees are covered by finiteness. If $e=[\mathbb Q(\gamma):\mathbb Q(\gamma^\ell)]<\ell$, let $N$ be the relative norm of $\gamma$ to $\mathbb Q(\gamma^\ell)$. Since $N^\ell=(\gamma^\ell)^e$ and $\gcd(e,\ell)=1$, Bézout gives $w$ in the smaller field with $w^\ell=\gamma^\ell$. This unit generates the smaller field, so

~~~math
             \ln M(\gamma^\ell)=\ell\ln M(w)>u .
~~~

Log measure cannot decrease under further powering. Applying the argument at each step gives $b_W(x^r)=1$ unless $e_r=r$, and $b_v(x^{q^2})=1$ unless $e_{q^2}=q^2$. The same holds with $v$ in place of $W$.

Full drops at coprime strides can be taken simultaneously. If $e_j=j$, multiplication by every $`j`$th root of unity preserves the conjugate set, since every nonempty fiber of powering has $j$ points. These rotations together give all the rotations of order dividing the product for pairwise coprime full strides. Powering by this product divides the degree by the product and preserves $H$.

Take $F$ to consist of the portions before one with $e_{q^2}=q^2$ and $G$ the portions after one with $e_r=r$. Removing these full drops gives a unit $\eta$ of degree $d_0$ and log measure $H$ with

~~~math
      T(|F|+|G|/2)\le \ln d-\ln d_0
                               \le T-\ln d_0+O(\ln T).
~~~

The integral is at most $1-s$ times the corresponding weighted integral on $F,G$. If the budget exceeds one, delete the excess at cost at most $2/\mathrm e$ times its size. The Lipschitz estimate gives the upper bound in (5) using $\eta$.

### Lower bound

If $\lambda=1$ all readings equal one. Otherwise take a maximizing $\theta$ in (5) for large $T$, of degree $D$ and rate $s<1$. The maximum is positive. We may take the least positive log measure through degree $D$, breaking ties by least degree. By the [minimality argument](two-fixed-intervals-for-alternating-growth-at-consecutive-powers.md#how-a-vanishing-infimum-produces-alternation), all powers of $\theta$ preserve its degree and $X^m-\theta$ is irreducible over its field for every $m\ge1$.

Put $B=1-(\ln D)/T$. Since the maximum in (5) tends to $(1-\lambda)V>0$, $B$ stays away from zero. Use the two optimizing intervals at budget $B-16\ln T/T$, selecting the cells wholly contained in either interval. They have $q\le 2T^4$, and the endpoint loss in length is $O(\ln T/T)$. Let $m$ be the product of $q^2$ from the first interval and $r$ from the second. Then

~~~math
              \ln m\le TB-16\ln T+O(1),\qquad mD\le v/T^{12}.
~~~

Indeed the extra cost $2\sum\ln(q/r)$ is bounded by $2\ln 2$ by telescoping within $[T^4,2T^4]$.

Take $\alpha^m=\theta$. Its degree is $mD$ and for every $j\ge1$,

~~~math
          \ln M(\alpha^j)=\frac{j}{\gcd(j,m)}\ln M(\theta).
~~~

This follows by counting distinct powers of its conjugates. Two conjugates can coalesce under powering only over the same conjugate of $\theta$, and each fiber there has size $\gcd(j,m)$. The [prime ideal and order estimate for varying degrees](a-single-scale-and-the-first-loss-in-the-abel-comparison.md#primes-for-units-of-varying-degree) supplies an $n$-bit prime and a reduction $x$ of order greater than $p^{1/3}$.

By the native bounds and norm transfer, readings with $j\mid m$ equal $s+O(T^{-11})$, since $mD\ln(5v)/v=O(T^{-11})$. Every other tested reading is exactly one, since $j/\gcd(j,m)>T^4$ and $T^4\ln M(\theta)>u$. Thus the integrand uses difference $1-s$ on the first selection and $s-1$ on the second, up to $O(T^{-11})$, and zero elsewhere. The Lipschitz estimate and the endpoint loss prove (5) for both experiments.

### The first order loss

If $\lambda>0$, (5) gives $E_n\to V\lambda$ and the infimum in (1) has the same limit. Suppose $\lambda=0$. Write $X=\ln d_\theta$. For the maximum on the right of (5) to approach $V$, one must have $s_\theta\to0$ and $X/T\to0$. In that regime

~~~math
 V-(1-s_\theta)\mathcal V(1-X/T)
               =(1+o(1))(Vs_\theta+\kappa X/T).
~~~

The infimum of the expression on the right without the error is the infimum in (1), since we may also use $X=0$ with the default value one. It tends to zero by testing fixed units and then letting their rates decrease to zero. Its minimizers therefore also lie in the regime of the expansion.

The error $O(\ln T/T)$ in (5) is negligible. In fact the degree estimate gives $m(X)\gg (\ln X/X)^3$ for large $X$. Split at $X=T^{1/4}(\ln T)^{3/4}$. Below this value use monotonicity and the bound for $m$ at the split, above it use the linear term. The infimum is $\gg(\ln T/T)^{3/4}$. This proves (1).

## Proof of the Tauberian converse

Use $L(T)$ for the infimum in (1). The scales $X_n$ increase to infinity with successive ratios tending to one. Indeed $X/h(X)$ is eventually increasing and multiplying $X$ by any fixed $z>0$ multiplies $X/h(X)$ by a factor tending to $z^{1+\rho}$, while $T_{n+1}/T_n\to1$. Consequently any diverging sequence of real scales can be matched to relative error $o(1)$. Also

~~~math
                 \frac{h(zX)}{h(X)}\to z^{-\rho}
~~~

uniformly on compact subintervals of $(0,\infty)$.

Put $A_0=\liminf m(X)/h(X)$. For each fixed $z>0$, match $X_n$ to $Y/z$ on a sequence $Y$ realizing this lower limit. Testing $X=Y$ gives

~~~math
 \liminf_n \frac{L(T_n)}{h(X_n)}\le VA_0 z^{-\rho}+\kappa z
~~~

when $A_0$ is finite. Conversely along any subsequence with bounded scaled infimum take minimizers $Y_n$, which exist by the step function description of $m$. They satisfy $Y_n\to\infty$ and $z_n=Y_n/X_n=O(1)$, since

~~~math
 \frac{L(T_n)}{h(X_n)}
        = V\frac{m(Y_n)}{h(X_n)}+\kappa z_n .                          \tag{6}
~~~

For a limit point $z>0$ the lower limit along that subsequence is at least $VA_0 z^{-\rho}+\kappa z$. If $z_n\to0$, use $m(Y_n)\ge m(\epsilon X_n)$ eventually for every fixed $\epsilon>0$ and then let $\epsilon\downarrow0$. This also gives at least $C(A_0)$ and excludes $z=0$ if $\rho,A_0>0$. This proves (3). Since $C(A)>0$ exactly for $A>0$, it also proves the assertion about $\gg$.

If $m(X)=O(h(X))$ then $X=X_n$ works for the forward $O$ bound. Conversely (6) gives $Y_n\le K X_n$ with fixed $K>0$ and $m(Y_n)=O(h(X_n))$. For arbitrary large $X$, choose $X_n\sim X/(2K)$, giving $m(X)\le m(Y_n)=O(h(X))$.

Suppose $m(X)\sim Ah(X)$. Testing $X=zX_n$ for fixed $z>0$ gives the desired upper limit in (2) upon taking the infimum over $z$. Equation (3) supplies the lower limit. For the reverse implication suppose $L(T_n)/h(X_n)\to C(A)$ with $0<A<\infty$. We have $A_0=A$ since $C$ is strictly increasing. For $\rho>0$ its defining infimum has unique minimizing point

~~~math
                  z_*=(\rho VA/\kappa)^{1/(1+\rho)} .
~~~

The lower limit argument now forces $`Y_n/X_n\to z_*`$, and (6) gives $m(Y_n)/h(Y_n)\to A$. For fixed $0<\epsilon<1$ match $X_n$ to $`(1-\epsilon)X/z_*`$, so that $Y_n<X$ eventually. By monotonicity,

~~~math
        \limsup_{X\to\infty} m(X)/h(X)\le A(1-\epsilon)^{-\rho}.
~~~

Let $\epsilon\downarrow0$. For $\rho=0$, $C(A)=VA$ and the only possible limit of $Y_n/X_n$ is zero by (6) and the lower limit argument. Match $X_n\sim X$ and again use $m(X)\le m(Y_n)$ to obtain the same conclusion. This proves (2).

For (4) take $\rho=\delta=3$. Then $h(X_n)=(\ln X_n/T_n)^{3/4}\sim(\ln T_n/(4T_n))^{3/4}$. Moreover

~~~math
 \liminf_{X\to\infty}\frac{m(X)}{h(X)}
   =\frac1u\liminf_{d_\theta\to\infty}
                \frac{\ln M(\theta)}{h(\ln d_\theta)} .
~~~

One direction follows by testing at $\ln d_\theta$, and the other by taking a minimizing unit and using eventual decrease of $h$. Bounded degrees can never give a finite limit here. Apply (3) with the lower coefficient $9/4$ and evaluate at $`z_*`$. This gives precisely (4), including the equivalence for an improved coefficient.
