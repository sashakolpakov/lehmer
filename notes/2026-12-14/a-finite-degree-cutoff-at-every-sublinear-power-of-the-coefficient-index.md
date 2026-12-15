# A finite degree cutoff at every sublinear power of the coefficient index

Let $P$ range over primitive irreducible integer polynomials with positive leading coefficient $a$ whose roots are nonzero and are not roots of unity. Write $d=\deg P$, $r_i=|\alpha_i|$ for the moduli of its roots, and $H(P)=\ln M(P)$. Use the positive coefficients

~~~math
 Z_P(t)=a^t\prod_{i=1}^d(1+r_i^t),\qquad t=1,2,\ldots .
~~~

**Finite cutoff.** For each rational $0<\theta<1$, the best constant $K_\theta$ in $\ln Z_P(t)\ge K_\theta t^\theta$ is positive, attained and exactly comparable by a finite algorithm. Both the polynomial degree and the coefficient index have effective cutoffs. At the square-root power the sharp constant is

~~~math
 K_{1/2}=\frac{\ln\big((1+\rho^8)(1+\rho^{-4})^2\big)}{\sqrt8}
           =1.0296325997501795\ldots,\qquad \rho^3=\rho+1,\quad\rho>1.
~~~

Only degree three can attain this value. The minimum in the index occurs at $t=8$. These claims also hold when distinct roots of each polynomial are required to have nontorsion quotient, since the plastic cubic has this property. For any nonempty smaller decidable family of inputs, a trial polynomial in the family gives the same finite algorithm, with its own minimum.

At the linear power the infimum is exactly the infimum of $H(P)$. A positive bound there is equivalent to the original uniform gap. We also give a degree cutoff directly for a relaxed coefficient-shift determinant inequality below.

## Cutting off both tails

Each polynomial has an exact rational generating function in the index. Its constant coefficient is $Z_P(0)=2^d$, and

~~~math
 \sum_{t\ge0} Z_P(t)z^t
   =\sum_{S\subseteq\{1,\ldots,d\}}
       \frac{1}{1-z a\prod_{i\in S}r_i}.
~~~

Its nearest pole is $1/M(P)$, since the largest product in the denominators is $M(P)$ and every summand has positive weight. This yields $tH(P)\le\ln Z_P(t)\le tH(P)+d\ln2$. A second bound, important when the degree varies, is $Z_P(t)\ge2^d(a|P(0)|)^{t/2}\ge2^d$ by arithmetic-geometric mean.

Take $K=\ln3$ from the trial $P=T-2,t=1$. Any competitor at or below $K$ therefore has

~~~math
  d\ln2\le Kt^\theta,\qquad H(P)\le Kt^{\theta-1},\qquad
  d^{(1-\theta)/\theta}H(P)
       \le K^{1/\theta}(\ln2)^{-(1-\theta)/\theta}.
~~~

Put $v=(1-\theta)/\theta>0$. For $d\ge2$, Voutier's bound $H(P)>2/(\ln(3d))^3$ makes the left side exceed $2d^v/(\ln(3d))^3$. This function tends to infinity and is increasing once $\ln(3d)>3/v$. Doubling beyond that point until the last displayed inequality is impossible gives a certified last degree. The same calculation uses an arbitrary upper trial $K$ for a restricted family. [Voutier, Corollary 2](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7417.pdf#page=4)

Now $M(P)\le e^K$ and $|[T^i]P|\le\binom di e^K$. Enumerate these finitely many polynomials, retaining the admissible ones. For each, $H(P)>0$ and $t\le(K/H(P))^{1/(1-\theta)}$. Rational overestimates of these cutoffs suffice. All $Z_P(t)>1$ are real algebraic. In comparing two normalized logarithms, the ratio of the index powers is algebraic. For a rational ratio, exponentiation reduces equality to an algebraic-number comparison. For an irrational ratio, equality is impossible by Gelfond–Schneider, and certified numerical intervals eventually separate the two values. This finishes an exact finite minimization. [Gelfond–Schneider theorem](https://www.cambridge.org/core/books/abs/irrational-numbers/gelfondschneider-theorem/BEB195D155B5E21FC90467893CFBEE6E)

## The sharp square-root coefficient bound

If $P$ is a nonunit of degree at least two, $a|P(0)|\ge2$. The arithmetic-geometric estimate gives $\ln Z_P(t)/\sqrt t\ge\sqrt{2d}\ln2$. For rational nonunits $Z_P(t)\ge1+2^t$. At $t=1,2$ this gives a ratio above $1.03$, and for $t\ge3$ the ratio exceeds $\sqrt3\ln2$.

For units put $s_i=\ln r_i$. Then $\sum s_i=0$, $\sum|s_i|=2H$, and $\ln Z_P(t)=\sum_i\ln(2\cosh(ts_i/2))$. The tangent to $\ln(2\cosh w)$ at $w=\ln2$ has slope $3/5$ and intercept $\ln(5/2)-(3/5)\ln2>1/2$. Summing this affine lower bound at $w=t|s_i|/2$ gives

~~~math
           \frac{\ln Z_P(t)}{\sqrt t}>
               \frac{d}{2\sqrt t}+\frac35 H\sqrt t
               \ge\sqrt{\frac65 dH}.
~~~

Every nontorsion unit of degree other than three satisfies $dH>9/10$. For degree two use $2\ln((1+\sqrt5)/2)>0.96$. For $4\le d\le7$ one has $H\ge\ln\rho$, and for $8\le d\le54$ one has $H>\ln(7/6)$. For $55\le d\le190$ use Voutier's stronger bound $dH>0.56d(\ln\ln d/\ln d)^3$. The right side exceeds $1.28$ at 55 and increases on this interval by differentiation. For $d\ge191$ use $2d/(\ln(3d))^3$, increasing and above $1.49$ at 191. Thus the ratio exceeds $\sqrt{1.08}>1.03$ in all those degrees. [Sources and small-degree bounds](which-integer-strides-have-two-dilate-cost-on-the-square-root-scale.md#the-height-of-the-relative-norm) · [Voutier, proof of the stronger estimate](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7417.pdf#page=12)

For a cubic unit, invert its roots if necessary so just one conjugate is exterior. This leaves $Z_P$ unchanged. That conjugate is real with modulus $M\ge\rho$. The two remaining moduli have product $1/M$. Convexity in their logarithms and monotonicity of the resulting hyperbolic cosines give

~~~math
             Z_P(t)\ge(1+M^t)(1+M^{-t/2})^2
                      \ge (1+\rho^t)(1+\rho^{-t/2})^2 .
~~~

The plastic cubic realizes equality. Its unique exterior conjugate also rules out torsion quotients between different conjugates by Galois transitivity. [Cubic minimization and smallest Pisot input](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md#the-first-plastic-number-minima)

Let $f(t)$ be the logarithm on the far right, for real $t>0$. It is the sum of $\ln(2\cosh(t\ln\rho/2))$ and twice $\ln(2\cosh(t\ln\rho/4))$. The derivative of $f(t)/\sqrt t$ has the sign of $2tf'(t)-f(t)$, which increases strictly since its derivative is $f'(t)+2tf''(t)>0$. Thus it suffices to compare only indices 7, 8 and 9. The following interval certificate uses Python-FLINT. It proves the middle ratio is below $1.030$ and its two neighbors exceed $1.033$.

~~~python
from flint import arb, ctx

ctx.prec = 160
rho = arb("1.3247179572447460259609088544780973407344040569 +/- 1e-46")
lo, hi = rho.lower(), rho.upper()
assert lo**3 - lo - 1 < 0 and hi**3 - hi - 1 > 0
assert (arb(5) / 2).log() - arb(3) / 5 * arb(2).log() > arb(1) / 2

def ratio(t):
    power = rho**t
    return ((1 + power) * (1 + 1 / power.sqrt())**2).log() / arb(t).sqrt()

assert ratio(8) < arb("1.030")
assert arb("1.033") < ratio(7) < arb("1.034") < ratio(9)
~~~

At prime strides $q\ge5$ the limiting two-dilate optimum $L_q$ uses only minimizers whose degree is preserved by the $`q`$th power. In that case $D(\alpha^q)=Z_P(q)$, and the unit or nonunit factorization above makes $Z_P(t)$ increasing. The same comparisons give the sharp bound $\ln L_q\ge1.0334368830\ldots\sqrt q$ with best constant $\ln((1+\rho^7)(1+\rho^{-7/2})^2)/\sqrt7$, attained at $q=7$. Indeed the interval certificate also gives $f(7)/\sqrt7<1.034<f(9)/3$. Unimodality shows that among positive integer indices other than eight the least ratio occurs at seven, and all noncubic ratios exceed $\sqrt{1.08}$. Here the two-dilate optimization is the original finite-field one after taking the lower limit over field primes. [Prime-stride transfer and degree preservation](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md)

On the reciprocal class of degree at least eight there is a further finite cutoff for the square-root optimization. On the Salem subclass the sharp ratio is attained by the degree-ten Lehmer polynomial at index 35. [Reciprocal degree cutoff and Salem minimum](the-square-root-normalized-cost-of-reciprocal-units.md)

## The endpoint and the original Gram ratios

The constants $K_\theta$ decrease as $\theta$ tends up to one. Their limit is $`H_*=\inf_P H(P)`$, since $\ln Z_P(t)/t\ge H(P)$ and for each fixed $P$ this ratio tends to $H(P)$ as $t$ tends to infinity. More precisely, on every compact subinterval of $(0,1)$ only finitely many pairs $(P,t)$ can minimize. Apply the degree and index cutoff at the right endpoint with the common trial $\ln3$. On that interval $\ln K_\theta$ is the minimum of finitely many affine functions $\ln\ln Z_P(t)-\theta\ln t$. If $t_\theta$ is any minimizing index, integration of their slopes gives the exact tail criterion

~~~math
 H_*>0\quad\Longleftrightarrow\quad
          \int_{1/2}^{1}\ln t_\theta\,d\theta<\infty .
~~~

Ties with different indices can occur only at finitely many crossings on each compact subinterval and do not affect the integral. Thus the rate at which the minimizing indices escape gives a precise test for whether the positive constants survive at the endpoint.

For the determinant in the original question, let $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ for an admissible reciprocal $P$. Since $\ln R(P)\ge2H(P)$, the same degree argument gives a genuine finite calculation of the best $c_\eta$ in $\ln R(P)\ge c_\eta/d^\eta$ for **each fixed positive rational $\eta$**. Given any trial value $K$ for $d^\eta\ln R(P)$, exclude all degrees with $4d^\eta/(\ln(3d))^3>K$ beyond its monotonicity threshold. In the remaining degrees the stated coefficient bound makes each Gram list finite. The rational positive ratios can be compared with their degree weights by the same equality test as above. The fixed positive margin asked for in the original problem is $\eta=0$. At that endpoint the degree exclusion no longer grows, and neither calculation gives a last degree. [Original determinant bounds and admissible inputs](what-is-finite-in-the-determinant-gap.md)

There is an exact version of the integral criterion for these Gram ratios themselves. Let $d_\eta$ be any minimizing degree for $c_\eta$. Put $c_0=\inf_P\ln R(P)$. For $0<\eta_1<\eta_0$, the finite cutoff at $\eta_1$ remains uniform on $[\eta_1,\eta_0]$ when using a fixed trial polynomial evaluated at $\eta_0$. On this interval $\ln c_\eta$ is the minimum of finitely many lines of slope $\ln d$. It tends to $\ln c_0$ as $\eta\downarrow0$, allowing the value $-\infty$, by taking each fixed polynomial as a trial. Consequently

~~~math
        c_0=c_{\eta_0}
               \exp\!\left(-\int_0^{\eta_0}\ln d_\eta\,d\eta\right).
~~~

For example, a proved bound $\ln d_\eta\le B\eta^{-\gamma}$ with explicit $B$ and $0\le\gamma<1$ for $0<\eta\le\eta_0$ would leave only the single finite calculation of $c_{\eta_0}$ and give the uniform bound $\ln R(P)\ge c_{\eta_0}\exp(-B\eta_0^{1-\gamma}/(1-\gamma))$. Bounding this integral for the unrestricted degree list is open.

One can state the missing estimate entirely in terms of a power series with finitely computable coefficients. For $j\ge0$ let $D_j$ be the smallest degree attaining $c_{2^{-j}}$, and set

~~~math
                      B(z)=\sum_{j\ge0}(\ln D_j)z^j .
~~~

Minimizing slopes of a concave function decrease with its argument. Hence $D_j$ is nondecreasing with $j$, and integration on the dyadic intervals gives

~~~math
 \frac12\sum_{j\ge J}2^{-j}\ln D_j
 \ \le\ \ln c_{2^{-J}}-\ln c_0
 \ \le\ \sum_{j\ge J+1}2^{-j}\ln D_j .
~~~

In particular $B(1/2)<\infty$ is equivalent to the uniform gap. Unconditionally $B(z)$ converges for $|z|<1/2$. Indeed, comparing with one fixed trial gives $D_j^{2^{-j}}/(\ln(3D_j))^3=O(1)$ by Voutier, hence $\ln D_j=O((j+1)2^j)$. For the last implication take logs, write $y=2^{-j}\ln(3D_j)$, and use $y\le O(1)+3j\ln2+3\ln y$, where the last term is at most $y/2$ for large $y$.

A quantitative coefficient asymptotic would turn this into finite work at the endpoint. For example, if $\ln D_j\le C2^j/(j+1)^2$ is proved for $j>J$, the right side is at most $C/(J+1)$. One exact finite optimization at $2^{-J}$ would then give the uniform margin

~~~math
                 \ln R(P)\ge c_{2^{-J}}\exp(-C/(J+1)).
~~~

The cutoff for each $D_j$ proved above does not supply this summable estimate at $z=1/2$.
