# Two dilates at one set size and the unrestricted binary growth problem

At a prime $p$ set $m=\lfloor\sqrt p\rfloor$ and let $k_p(y)$ be the minimum of $|A+yA|/m$ over all $m$-element subsets of $\mathbb F_p$. Let $n=\lceil\log_2 p\rceil$. For a prime stride $q$ form the finite number

~~~math
 L_q(p)=\min_{\mathop{\mathrm{ord}}_p(x)\ge n}\max\{k_p(x),k_p(x^q)\}.
~~~

The minimizing set may be different for the two slopes. There is an exact limit formula, with $`H_*`$ denoting the infimum of the logarithmic Mahler measures of nontorsion algebraic units:

~~~math
         \lim_{q\to\infty,\ q\ {\rm prime}}
         \ \frac1q\ln\!\left(\liminf_{p\to\infty,\ p\ {\rm prime}} L_q(p)\right)=H_* .       \tag{1}
~~~

In particular the uniform exponential lower bound for ordinary binary sums at the original width $a=\lfloor\log_2 n\rfloor$ is equivalent to a lower bound $L_q(p)\ge e^{c q}$ with some $c>0$, on an unbounded sequence of prime strides $q$, at every sufficiently large prime $p$ for each such stride. The same equivalence holds if a relative-density-zero set of primes is discarded separately at each stride. **Each inner limit inferior is a finite algebraic calculation with an explicit degree and coefficient bound.** The positive lower bound on its normalized logarithm as $q$ varies remains open. [Sharp single-slope theorem](the-sharp-dilate-constant-at-a-prescribed-prime-field-set-size.md) · [Binary transfer and its native infimum](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

## Finite calculation at a fixed stride

For any nonzero algebraic number $u$ put $D(u)=D(F)$ for its primitive minimal polynomial with positive leading coefficient, as in the single-slope theorem. Define $M(u)$ with that leading coefficient included. For fixed $q$ let $\mathcal P_q$ be the primitive irreducible integer polynomials with positive leading coefficient, nonzero constant coefficient, nontorsion roots and $D(F)\le 1+2^q$. Then

~~~math
 L_q:=\liminf_{p\to\infty}L_q(p)=
       \min_{F\in\mathcal P_q}\max\{D(\alpha),D(\alpha^q)\},
                  \qquad F(\alpha)=0 .                                \tag{2}
~~~

The value is independent of the chosen conjugate. Enumerate up to degree $q$ with sum of absolute coefficients at most $1+2^q$. The minimal polynomial of $\alpha^q$ is obtained by factoring the power resultant. All the comparisons in (2) are real algebraic comparisons. This formula holds for any prescribed set size $1\ll m\ll p$ in the sense of the single-slope theorem.

Indeed $x=2$ is always eligible at odd primes since the least $j$ with $p\mid 2^j-1$ satisfies $2^j\ge p+1$. An interval gives both ratios at most $1+2^q$. For all large $p$ each minimizing $x$ is therefore a reduction from the finite catalogue at threshold $1+2^q$. Roots of unity on this fixed list have bounded order and eventually are ineligible. For each remaining $F$, reduction of $\alpha$ to $x$ takes $\alpha^q$ to $x^q$, after excluding finitely many primes. The two optimal ratios tend to the two constants in (2), uniformly on the reductions of this finite list. Hence $L_q(p)$ differs by $o_q(1)$ from the minimum in (2) over polynomials with an eligible root modulo $p$.

Conversely each fixed minimizing polynomial has roots modulo a positive proportion of primes, for instance the completely splitting primes in its normal closure. Primes where some reduction has order below $n$ have density zero. In a dyadic interval $(X,2X]$ they divide one of the nonzero resultants of $F$ with $T^j-1$ for $j\le\lceil\log_2(2X)\rceil$, apart from finitely many denominator primes. Their product has logarithm $O_F((\log X)^2)$ since each log resultant is at most $d\ln2+j\ln M(F)$. This proves (2), even on any density-one set of primes. More generally the limiting distribution of $L_q(p)$ at fixed $q$ is finite: in the common splitting field for the catalogue, assign to each Galois element the minimum in (2) over entries on whose roots it fixes a point. The entry $T-2$ ensures this minimum exists. Chebotarev gives the limiting proportions by counting the Galois elements with each value.

## Why taking larger primes as strides recovers the infimum

The golden ratio $\phi=(1+\sqrt5)/2$ is a trial value. Its two-dilate cost at $q\ge1$ is $(1+\phi^q)(1+\phi^{-q})=2+\phi^q+\phi^{-q}$. At every prime $q\ge5$ this is below $2^{q-1}$: the comparison holds at five and the expression grows by a factor at most $\phi<2$ per step. Thus a minimizer has degree $d<q-1$ by $D(\alpha)\ge2^d$.

For a prime $q>d+1$, the power $\alpha^q$ has the full degree $d$. Indeed put $E=\mathbb Q(\alpha^q)$ and $e=[\mathbb Q(\alpha):E]\le d$. The $`q`$th power of the relative norm of $\alpha$ equals $(\alpha^q)^e$. Since $\gcd(e,q)=1$, Bézout's identity gives $u\in E$ with $u^q=\alpha^q$. Then $\alpha/u$ is a $`q`$th root of unity in a field of degree $d<q-1$, so it equals one. In particular $M(\alpha^q)=M(\alpha)^q$ by the power law for the absolute logarithmic height. The measure infimum over all nonzero nontorsion algebraic numbers equals $`e^{H_*}`$, since every nonunit has measure at least two and $M(\phi)<2$. We get $`q^{-1}\ln L_q\ge H_*`$.

For the other inequality fix any nontorsion unit $u$ of degree $d$. For all sufficiently large $q$, its polynomial enters $\mathcal P_q$ and both $D(u)$ and $D(u^q)$ are at most $2^d M(u)^q$, by $1+r\le2\max(1,r)$. Therefore $q^{-1}\ln L_q\le\ln M(u)+d\ln2/q$. Taking the upper limit and then the infimum proves (1). The known inequalities for the binary exponent at $u$ place it between $(1-M(u)^{-2})/2$ and $\ln M(u)$, with the upper estimate following from the polynomial-times-$`M(u)^a`$ count. These comparisons give the assertion about positivity in the finite cyclic subset-sum problem. [Binary lower estimate](how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md) · [Breuillard and Varjú, Lemma 5 and Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

There is an unconditional lower bound at every prime stride $q\ge5$,

~~~math
                       L_q>\exp\left(\frac{2q}{(\ln(3q))^3}\right).
~~~

For a unit minimizer apply Voutier's effective bound $\ln M(\alpha)>2/(\ln(3d))^3$ and $d<q-1$. A nonunit has $\ln M(\alpha)\ge\ln2$ and also satisfies the stated inequality. This proves growth faster than any fixed power of $q$ for the unrestricted prime-field minimum. The exponent divided by $q$ still tends to zero in this lower estimate. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

The finite upper bounds $L_q^{1/q}$ decrease strictly as the prime $q$ runs from five upwards. In fact fix a minimizer $\alpha$ at $q$ and any prime $r>q$. Both powers retain its degree. If $f_d$ is its positive leading coefficient then

~~~math
 D(\alpha^j)^{1/j}
 = f_d\prod_i (1+|\alpha_i|^j)^{1/j}\qquad(j=q,r).
~~~

The leading coefficient of the degree-preserving power polynomial is $f_d^j$, as follows by dividing $M(\alpha^j)=M(\alpha)^j$ by its archimedean factors. Every displayed norm of the two-entry vector $(1,|\alpha_i|)$ decreases strictly with $j$. The other term $D(\alpha)^{1/j}$ decreases strictly as well. The same competitor is available at $r$, proving the assertion. Thus the computation gives decreasing upper bounds for the uniform gap. Any lower bound for their limiting value above one still requires control of the infinite sequence.

## The first plastic-number minima

At $q=5,7$ the answer in (2) is exactly

~~~math
           L_q=(1+\rho^q)(1+\rho^{-q/2})^2,\qquad \rho^3=\rho+1,\quad \rho>1.
~~~

It is respectively about $11.3545$ and $15.3977$. For a direct check use $1.3247<\rho<1.3248$ and $1.6180<\phi<1.6181$ in the two trial costs. At each stride the plastic cost is below 16 and less than the golden cost. Thus $d\le3$, and the preceding power law excludes nonunits since $2^q>16$. In degree two a nontorsion unit has one expanding real root of modulus at least $\phi$: up to sign and inversion, its quadratic has constant term $-1$ and trace at least one or constant term $1$ and trace at least three. Its cost is at least the golden cost. There are no nontorsion rational units.

In degree three, after inversion if necessary, precisely one conjugate lies outside the circle. That conjugate is real, and taking its sign gives a Pisot number of magnitude $M(\alpha)\ge\rho$ by the smallest-Pisot theorem. A cubic unit with a unit-circle root would have a linear factor or share a root with its reciprocal, forcing reducibility in odd degree. The two contracting moduli have product $1/M(\alpha)$. Convexity in their logarithms gives $D(\alpha^q)\ge (1+M(\alpha)^q)(1+M(\alpha)^{-q/2})^2$. This expression increases strictly with $M(\alpha)>1$, as is seen by writing it as $8\cosh(q\ln M/2)\cosh(q\ln M/4)^2$. Equality is attained by $\rho$ and its conjugates, signs and inverses. [Smallest Pisot number and minimal polynomial](https://www.numdam.org/article/ASENS_1955_3_72_1_69_0.pdf)

At both strides the primes giving this least limiting value have density $2/3$, in the sense that any sufficiently small fixed neighborhood of the minimum has this prime density. The irreducible cubic $T^3-T-1$ has discriminant $-23$, so its Galois group is $S_3$ and four of its six elements fix a root. Its signed or inverted polynomials have roots at the same primes. The other finitely many possible limits are separated from this value. This evaluates the unrestricted cyclic optimization at these two strides. A uniform exponential estimate in the stride is the outstanding requirement.
