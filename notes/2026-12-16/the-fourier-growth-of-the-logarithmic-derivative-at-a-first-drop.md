# Fourier growth of the logarithmic derivative at a first drop

The dyadic score parities have a characteristic-zero modular lift on the same level-eight curve for every possible first-drop index. Its logarithmic derivative distinguishes the alternatives by a uniform exponential separation in its Fourier coefficients. The separation persists if coefficients on any set of natural density zero are discarded.

Write $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$, with $`P`$ the minimal polynomial of a nontorsion algebraic unit, $`P^{[m]}`$ formed by raising all roots to their $`m`$th powers, and $`\|\cdot\|_1`$ the sum of the absolute coefficients. Let $`J`$ be the first $`h`$ at which the degree-ten benchmark loses at $`m=64\cdot2^h`$. The parity of $`G_m/1024`$ is one through $`h<J`$ and zero thereafter. The verified initial widths give $`J\ge3`$ or $`J=\infty`$. Put $`q=e^{2\pi i z}`$ and $`\theta(z)=\sum_{n\in\mathbb Z}q^{n^2}`$. The level-eight construction gives

~~~math
 V=\frac{\theta(z)-\theta(2z)}{2\theta(z)},\qquad W=V(1-V),\qquad
 \mathcal B=\begin{cases}
 V,&J=\infty,\\[2pt]
 W Q_N(W),&J<\infty,\quad N=2^J-2,
 \end{cases}
 \qquad Q_N(w)=\sum_{j=0}^N\frac1{j+1}\binom{2j}{j}w^j .
~~~

Equivalently $`\mathcal B`$ sums the Catalan terms $`C_{m-1}W^m`$ with weight equal to the actual bit at $`\lfloor\log_2 m\rfloor`$. This defines its Fourier germ directly from the scores. Both branches begin with $`q`$. [Construction of the lift](a-level-eight-modular-function-for-the-dyadic-first-drop.md) · [Score comparisons and benchmark](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

Define the integers $`b_k`$ by formal logarithmic differentiation,

~~~math
 D(q)=q\,\frac{d}{dq}\log\mathcal B(q)=1+\sum_{k\ge1} b_kq^k .
~~~

Indeed $`\mathcal B/q`$ has integer coefficients and constant one. When the benchmark persists, $`D`$ is a holomorphic modular form of weight two on $`\Gamma_1(8)`$ and $`\limsup |b_k|^{1/k}\le1`$. At every finite first drop,

~~~math
                  \limsup_{k\to\infty}|b_k|^{1/k}>e^{\pi^2/8}.
                  \tag{1}
~~~

The same strict lower bound holds after restricting $`k`$ to **any set of natural density one**. In particular an upper bound of $`e^{\pi^2/8}`$ on that restricted upper limit would establish benchmark optimality. An error with that upper growth rate in approximation by any fixed holomorphic modular form would suffice as well, since its Fourier coefficients grow at most polynomially. The estimate from above for the unrestricted score bits is open.

## An interior pole at a uniform distance from the real axis

The theta product has no zeros in its denominator on the upper half-plane. In the usual theta-constant notation duplication gives

~~~math
              W(q)=\frac{\vartheta_2(0\mid4z)^2}
                          {4\vartheta_3(0\mid2z)^2}.
~~~

Thus $`W`$ has no zeros or poles there, and $`V(1-V)=W`$ gives the same conclusion for $`V`$. The logarithmic derivative of a meromorphic modular function has weight two. In a local Fourier parameter at each cusp the function is a power times a holomorphic unit, so the weight-two logarithmic derivative is holomorphic at that cusp. This proves the persistent assertion. [Jacobi's identities](https://dlmf.nist.gov/20.7) · [Theta products](https://dlmf.nist.gov/20.5)

For finite $`J`$, all complex zeros of $`Q_N`$ have $`1/4<|w|<1/2`$. Their sum is $`-C_{N-1}/C_N<0`$, so choose a zero with $`\Re w<0`$. Put $`s=(1-8w)^{-2}`$. Then $`1/25<|s|<1/5`$ since $`|1-8w|<5`$ and $`|1-8w|^2=1-16\Re w+64|w|^2>5`$. With $`K`$ the complete elliptic integral of the first kind in modulus notation, set

~~~math
   T(s)=\pi\frac{K(\sqrt{1-s})}{K(\sqrt s)},\qquad
   q(w)=-\exp(-\pi^2/T(s)).
~~~

This gives an inverse nome for $`W`$ on the left half-annulus in question. On its negative real interval, $`\lambda(2z)=16w(1-4w)=1-1/s`$ gives $`\lambda(2z-1)=1-s`$ by the shift identity. Elliptic inversion gives exactly the displayed nome, with $`W(q(w))=w`$ by the negative sign of $`W`$ on negative real nomes. For complex $`w`$ in the left half-annulus, $`1-8w`$ has positive real part, so $`s`$ avoids the negative real branch cut. The following bounds keep the nome in the open unit disk throughout. The identity theorem then gives $`W(q(w))=w`$ on the entire connected half-annulus. [Level-eight coordinate](the-first-drop-along-a-chain-of-two-isogenous-elliptic-curves.md#the-scores-and-the-argument) · [Legendre parameter and nome](https://dlmf.nist.gov/23.15)

Write $`a_m=\binom{2m}{m}^2/16^m`$ and $`H_m=\sum_{j=1}^m1/j`$. The convergent logarithmic expansion of the complementary elliptic integral gives

~~~math
 T(s)=\log(16/s)-
 4\frac{\sum_{m\ge1}a_m(H_{2m}-H_m)s^m}{\sum_{m\ge0}a_ms^m}.
~~~

Here $`a_0=1`$, $`a_m\le1/4`$ for $`m\ge1`$, and $`H_{2m}-H_m<\ln2`$. The tail of the denominator has modulus at most $`1/16`$. The correction to the principal logarithm therefore has modulus at most $`4\ln2/15`$. Since $`80<|16/s|<400`$, this gives $`4<\Re T<6.2`$ and $`|\Im T|<3.34`$. In this rectangle $`\Re(1/T)>6.2/(6.2^2+3.34^2)>1/8`$. Consequently $`|q(w)|<e^{-\pi^2/8}`$. Logarithmic differentiation puts a pole at that zero of $`\mathcal B`$, and Cauchy–Hadamard proves (1). [Complementary elliptic integral expansion, equations 19.12.1 and 19.12.3](https://dlmf.nist.gov/19.12) · [Annulus for every finite branch](the-nonarchimedean-zeros-of-the-level-eight-catalan-lift.md#complex-zeros-and-complex-multiplication)

For the density assertion let $`R`$ be the modulus of the nearest such zero. The zeros on that circle are $`q_l=Re^{i\phi_l}`$ with multiplicities $`m_l>0`$. There are finitely many of them, and there is a slightly larger circle of radius $`R'<1`$ with no further zeros in the intervening closed annulus. Subtracting the simple principal parts yields

~~~math
                    R^k b_k=-\sum_l m_l e^{-ik\phi_l}
                                  +O((R/R')^k).
~~~

The sum on the right has magnitude at least $`\sum_l m_l/2`$ whenever all $`k\phi_l`$ are sufficiently close to zero modulo $`2\pi`$. Such $`k`$ have bounded gaps. In the compact closure of the cyclic orbit on the product of circles, finitely many translates of any neighborhood of the identity by orbit points cover the group. This bounds the waiting time between visits. Removing a set of density zero preserves infinitely many of these indices, so the restricted upper limit still equals $`1/R`$.

## Euler products and a Borcherds criterion

There is also a test on the single fixed circle of radius one half. Let

~~~math
       I=\frac{1}{2\pi}\int_0^{2\pi}
            \log\left|\frac{\mathcal B(e^{i\theta}/2)}{V(e^{i\theta}/2)}\right|
            \,d\theta .
~~~

Persistence gives $I=0$. Every finite drop gives $I>\pi^2/8-\ln2$.
Indeed the quotient is holomorphic throughout the disk, extends across the origin with value one, and has the interior zero just constructed. Jensen's formula counts each zero of modulus $r<1/2$ with positive weight $\ln(1/(2r))$. Zeros on the circle give integrable logarithmic singularities and zero weight. Thus an upper bound $I\le1/2$ for the actual lift would suffice even though it allows a strictly positive mean. In fact, for finite candidates of increasing index, at least $(1/2-o(1))N$ distinct zeros contribute more than $\pi^2/8-\ln2$ each. The angular distribution proved below puts that many distinct $W$-zeros in the left half-plane, and the elliptic inversion above supplies an interior nome for each. The value of the integral uses the continued modular function on the circle.

There is an equivalent coefficient test on the unique integral exponents in the formal product

~~~math
                    \mathcal B(q)/q=\prod_{n\ge1}(1-q^n)^{e_n}.
~~~

The exponents are constructed successively by matching the next coefficient. Logarithmic differentiation and Möbius inversion give $`b_n=-\sum_{d\mid n}d e_d`$ and $`n e_n=-\sum_{d\mid n}\mu(n/d)b_d`$. Persistence gives polynomial growth of $`e_n`$. In the finite case choose $`1/R<A<1/R^2`$. Then $`|b_d|=O(A^d)`$, and the proper divisors of $`n`$ contribute $`O(nA^{n/2})`$ to $`n e_n+b_n`$. This is exponentially smaller than $`R^{-n}`$. Thus on any set of density one the upper exponential growth rate of $`|e_n|`$ is again $`1/R`$.

There is a separate geometric route using the norm of the lift down to $`X_0(8)`$. In the persistent case the norm is the modular unit $`W`$. In the finite case it is $`W^2Q_N(W)^2`$, and every root of $`Q_N`$ gives a zero away from the cusps and the CM points. Consequently an identification of **any positive power of the actual norm** as a Borcherds product whose interior divisor is supported on Heegner points would prove persistence. This uses only the support of the divisor. Establishing such a product identity for the minimizing scores remains open. [Zero divisor of the norm](the-nonarchimedean-zeros-of-the-level-eight-catalan-lift.md#complex-zeros-and-complex-multiplication) · [Bruinier and Ono, Theorem 6.1](https://arxiv.org/pdf/0710.0283)

## The limiting exponential rate of late drops

There is an exact limiting constant. Let $`r_*`$ be the unique $`r\in(0,1)`$ with $`W(-r)=-1/4`$, and let $`R_J`$ be the convergence radius of $`D`$ for the finite candidate of index $`J`$. Then

~~~math
               r_* < R_J < e^{-\pi^2/8}\quad(J\ge3),
               \qquad \lim_{J\to\infty}R_J=r_* .
               \tag{2}
~~~

For $`|q|=r`$, the numerator $`\vartheta_2(0\mid4z)^2`$ has positive coefficients with exponents congruent to one modulo four. Its modulus is maximal at $`q=-r`$. In the denominator, the factors of $`\vartheta_3(0\mid2z)=\prod_{m\ge1}(1-q^{2m})(1+q^{2m-1})^2`$ simultaneously have their smallest moduli there. Hence $`\max_{|q|=r}|W(q)|=-W(-r)`$. This maximum increases from zero to infinity with strictly positive derivative by the same products and positive series. Every finite branch therefore has no zero on the closed disk $`|q|\le r_*`$.

For the reverse estimate, write $`w_i`$ for the roots of $`Q_N`$ and put $`u_i=1/(4w_i)`$. These numbers have $`|u_i|<1`$ and

~~~math
     \sum_i-\ln |u_i|=\ln(4^N/C_N)=O(\ln N),\qquad
     \sum_i u_i^k=-k[s^k]\log Q_N(s/4)\quad (k\ge1).
~~~

For fixed $`k`$ the second sum is independent of $`N`$ once $`N\ge k`$. Since $`1-|u_i|^k\le-k\ln|u_i|`$, the average of the $`k`$th powers of the directions $`u_i/|u_i|`$ tends to zero. Trigonometric polynomial approximation gives uniform angular distribution. The first identity shows that all but $`o(N)`$ of the radii tend to one in the sense that the fraction outside every fixed neighborhood of one tends to zero. Thus the distance of the nearest $`w_i`$ to $`-1/4`$ tends to zero along the entire sequence. The derivative of $`W`$ at $`-r_*`$ is nonzero, so a local inverse gives zeros at nomes tending to $`-r_*`$. This proves (2).

In terms of the complete elliptic integral $`K`$ with modulus as its argument, one can write the result as

~~~math
                   r_*=\exp\!\left(-\pi
                       \frac{K(1/3)}{K(2\sqrt2/3)}\right).
~~~

Indeed $`\lambda(2z)=-8`$ at this negative nome. Write $`2z=1+it`$. The shift formula for $`\lambda`$ gives $`\lambda(it)=8/9`$, and elliptic inversion gives $`t=K(1/3)/K(2\sqrt2/3)`$. [Modular lambda and the nome](https://dlmf.nist.gov/23.15)

## The first two terms of the pole radius

Let $`N=2^J-2`$, write $`W'`$ for the derivative in the nome $`q`$, and put $`c=\ln(4\sqrt\pi/(1+\sqrt2))`$. As $`J\to\infty`$ the convergence radius in (2) satisfies

~~~math
 R_J=r_*+
       \frac{\tfrac32\ln N+c+o(1)}{4W'(-r_*)(N+1)}.                    \tag{3}
~~~

To locate a conjugate pair of zeros, set $`z=4w`$, $`a_j=C_j/4^j`$, and $`F(z)=2/(1+\sqrt{1-z})`$, with the branch positive on the negative real axis. On a fixed small disk about $`-1`$ the Catalan moment integral and finite geometric summation give

~~~math
 F(z)-Q_N(z/4)=a_{N+1}z^{N+1} H_N(z),\qquad
 H_N(z)=\mathbb E(1-zU)^{-1},\qquad U\sim\mathrm{Beta}(N+3/2,3/2).
~~~

Indeed the Catalan moment measure on $`[0,1]`$ has density $`(2/\pi)\sqrt{(1-u)/u}`$, and weighting by $`u^{N+1}`$ gives this beta distribution after normalization. Uniformly on the disk, $`H_N(z)=1/(1-z)+O(1/N)`$ because $`\mathbb E(1-U)=O(1/N)`$ and the denominators stay away from zero. Its derivative is uniformly bounded there as well. Thus $`L_N(z)=\log(F(z)/(a_{N+1}H_N(z)))`$ has an analytic branch real at $`-1`$, with bounded derivative. Stirling's formula gives $`a_{N+1}=\pi^{-1/2}N^{-3/2}(1+O(1/N))`$, hence $`L_N(-1)=\tfrac32\ln N+c+O(1/N)`$.

The maps $`z\mapsto-\exp((L_N(z)\pm i\pi)/(N+1))`$ take a fixed small closed disk about $`-1`$ into itself for all large $`N`$, with derivative $`O(1/N)`$. Their fixed points are zeros because $`N+1`$ is odd. Expanding the fixed-point equation gives

~~~math
 z_\pm=-1-\frac{\tfrac32\ln N+c\pm i\pi}{N+1}
                          +O\bigl((\ln N)^2/N^2\bigr).
~~~

The local inverse of $`4W`$ at $`-r_*`$ takes these zeros to poles of $`D`$. Its derivative is the positive real number $`1/(4W'(-r_*))`$. The imaginary displacements affect the moduli only quadratically, giving the upper bound in (3).

For the lower bound choose any nearest pole $`q_N`$. By (2), $`|q_N|\to r_*`$. In the theta bound above equality on $`|q|=r_*`$ occurs only at $`q=-r_*`$, as is already forced by the factor $`|1+q|\ge1-r_*`$. Since $`|4W(q_N)|>1`$, every limit point of the nearest poles must be $`-r_*`$. Thus $`z_N=4W(q_N)\to-1`$, and the same moment identity gives $`(N+1)\ln|z_N|=\Re L_N(z_N)=\tfrac32\ln N+c+o(1)`$. Finally $`|z_N|\le-4W(-R_J)`$. Taylor expansion at $`r_*`$ gives the matching lower bound, since the established upper bound makes $`(R_J-r_*)^2=o(1/N)`$.

## Application to a positive gap

For any fixed $`1<t<M(P_0)`$ one can use the indicators $`c_h=\mathbf1_{G_m\ge t^m}`$ at the same widths $`m=64\cdot 2^h`$, where $`P_0`$ is the degree-ten benchmark. The first three are one by the known minima. The inequality $`G_{2m}\le G_m^2`$ makes a first failure permanent. Testing each fixed unit and using $`2^{\deg P}M(P)^m\le 2^{\deg P}\|P^{[m]}\|_1\le4^{\deg P}M(P)^m`$ shows that a failure occurs exactly when some unit has measure below $`t`$. All the results above apply to this lift. In particular a density-one Fourier growth bound at the constant in (1) for just one such $`t`$ would prove a uniform positive gap.

## Removing low degrees and evaluating one fixed elliptic fiber

Fix any real $t>1$. Allow all monic minimal polynomials of nontorsion algebraic units, including irreducible power substitutions. Let $`G_{D,m}`$ be the same minimum restricted to degrees at least $`D`$, and let $`h=\inf_P\ln M(P)`$. Define $`\mathcal B_{D,t}`$ by the dyadic bits $`\mathbf1_{G_{D,m}\ge t^m}`$ and the same Catalan lift. If $`h\ge\ln t`$, the corresponding circle mean $`I_{D,t}`$ above is zero. If $`h<\ln t`$, then

~~~math
 \liminf_{D\to\infty}\frac{I_{D,t}}{D}
 \ \ge\ \frac{(\pi^2/8-\ln2)\ln2}{128(\ln t-h)} .
~~~

Indeed the degree-tail scores satisfy $`\ln G_{D,m}=D\ln2+mh+o(m)`$, uniformly in $`D`$ as $`m\to\infty`$, with nonnegative error. The proof lifts a fixed near-minimizer by substitutions of degree coprime to the width, which preserve its powered coefficient norm. Thus for each $`D`$ the first failure has finite width $`m_D=64\cdot2^{J_D}>D\ln2/(\ln t-h)`$. Doubling preserves failure also for the restricted minimum. For large $`D`$ none of the initial three bits can fail. Apply the circle bound for the $`(1/2-o(1))(m_D/64-2)`$ zeros in the left half-plane. In particular an upper bound $`I_{D,t}=o(D)`$ along any unbounded sequence of cutoffs would prove $`M(P)\ge t`$ for all inputs. [Uniform degree-tail estimate and its proof](the-dilogarithm-at-the-first-drop-after-a-degree-cutoff.md#a-uniform-estimate-for-the-scores-in-the-degree-tail)

One can also arrange for **every sufficiently large cutoff to give a finite branch unconditionally**. Fix $`t=2`$, write $`\ell=\ln2`$, and evaluate on the elliptic fiber $`W=1/2`$. The benchmark gives $`h<\ell`$. At all sufficiently large $`D`$ the value

~~~math
       A_D=\mathcal B_{D,2}(W=1/2)
           =\frac12\sum_{j=0}^{m_D/64-2}\frac{C_j}{2^j}
~~~

is a positive rational number. Its growth satisfies the exact identity

~~~math
      \liminf_{D\to\infty}\frac{64\ln A_D}{D\ln2}
               =\frac{\ln2}{\ln2-h}.
~~~

To verify the upper direction of the lower limit, fix $`0<\delta<(\ell-h)/2`$. At each sufficiently large dyadic width $`m=64\cdot2^j`$ choose $`D=\lfloor m(\ell-h-\delta)/\ell\rfloor`$. The uniform upper score estimate gives failure at $`m`$. At $`m/2`$ the lower score bound still gives $`\ln G_{D,m/2}\ge(m/2)\ell`$, so $`m`$ is the first failure. Letting $`\delta`$ decrease to zero and using the strict lower bound on $`m_D`$ just proved gives $`\liminf m_D/D=\ell/(\ell-h)`$. The Catalan bounds, or just the final term and the geometric upper bound, give $`\ln A_D=(m_D/64)\ln2+O(\ln m_D)`$. This proves the identity.

Consequently a positive uniform gap is equivalent to a lower limit **strictly greater than one** in this last formula. The unconditional lower limit bound is one. The analytic evaluation takes place at the same regular elliptic fiber for every $`D`$, and each individual value uses a finite sum. The required uniform strict excess is open. [The two coordinates above the same elliptic invariant](the-nonarchimedean-zeros-of-the-level-eight-catalan-lift.md#two-coordinates-on-the-elliptic-fiber-with-lambda-equal-to-minus-eight)

## Polynomial samples detect the first drop from below

Let $P\in\mathbb Z[T]$ be nonconstant and eventually positive, with $P(0)=0$, and let $E$ be any set of positive integers of natural density one. At a finite first drop, write $R$ for the radius of $D$ and $m_1,\ldots,m_s$ for the multiplicities of the zeros of $\mathcal B$ on $|q|=R$. Then

~~~math
 \limsup_{k\to\infty,\ k\in E}\big(-R^{P(k)}b_{P(k)}\big)
      =\sum_{l=1}^s m_l,\qquad
 \limsup_{k\to\infty,\ k\in E}|b_{P(k)}|^{1/P(k)}=1/R.
~~~

In particular, the **one-sided square-coefficient bound** $b_{k^2}\ge-\exp((\pi^2/8)k^2)$ at all sufficiently large $k$ outside a set of natural density zero would prove benchmark optimality. A finite drop has $1/R>\exp(\pi^2/8)$ and gives negative coefficients violating this bound at a positive lower density of square indices $k$. The density here is measured in the sampling parameter $k$.

To prove the limits, write the nearest zeros as $Re^{2\pi i\theta_l}$. The principal-part formula above gives $R^j b_j=-\sum_l m_l e^{-2\pi i j\theta_l}+O((R/R')^j)$ for some $R'>R$. Choose a rational basis $1,\beta_1,\ldots,\beta_h$ of the span over $\mathbb Q$ of $1,\theta_1,\ldots,\theta_s$. For some integer $d\ge1$, all $d\theta_l$ are integer combinations of this basis. On $k=du$, the polynomial $Q(u)=P(du)/d$ has integer coefficients. The vectors $(Q(u)\beta_j)_{j=1}^h$ are equidistributed modulo one, since every nontrivial integer character gives a polynomial with irrational leading coefficient. A small open box around zero therefore captures a positive lower density of all $k$, and makes all $P(k)\theta_l$ arbitrarily close to integers. If $h=0$, every multiple of $d$ already gives equality of the phases. Removing a zero-density set preserves positive lower density in either case. The positive multiplicities give the first displayed limit and hence the second. [Weyl, *Über die Gleichverteilung von Zahlen mod. Eins*](https://doi.org/10.1007/BF01475864)

### The radius and natural boundary of the square series

For the same set $E$, keep the original powers of the variable and form $F_E(t)=\sum_{k\in E} b_{k^2}t^{k^2}$. At a finite drop its radius is exactly $R$. Under persistence its radius is exactly one. In both cases every point on the circle of convergence is singular.

For the persistent radius, reduce the formal series modulo two. Write $A(q)=\sum_{m\ge1}q^{m^2}$. The defining theta quotient gives $\bar V=A+A^2$, since its denominator after dividing the numerator by two is $\theta(z)\equiv1$. Therefore

~~~math
 q\bar V'=\sum_{m\ {\rm odd}}q^{m^2}=A+A^4=\bar V+\bar V^2,
 \qquad \bar D=1+\bar V.
~~~

The formal division is valid because $V/q$ is a unit. Every positive square coefficient $b_{k^2}$ is odd, since a positive square cannot be twice a square. Analyticity of $D$ in the open unit disk gives the matching upper bound on coefficient growth. For the finite radius use the polynomial-sample theorem with $P(T)=T^2$. In either branch the increasing nonzero exponents $n_j$ of $F_E$ satisfy $n_j\ge j^2$. After rescaling to radius one, Fabry's gap theorem gives a natural boundary. The persistent conclusion even holds for every infinite $E$. [Formal theta reduction](a-level-eight-modular-function-for-the-dyadic-first-drop.md#a-fixed-modular-curve-and-two-cusp-values) · [Fabry's gap theorem](https://www.numdam.org/articles/10.24033/asens.431/)

At finite $J$ the radial blow-up can also be computed at a dense set of angles. For a rational $u$ of denominator $d$ in lowest terms let $G(u)=d^{-1}\sum_{j=0}^{d-1}e^{2\pi i u j^2}$. At every $\theta\in\mathbb R/\mathbb Z$ one has

~~~math
 \lim_{y\downarrow0}\sqrt y\,F_E\!\left(R e^{-y+2\pi i\theta}\right)
     =-\frac{\sqrt\pi}{2}
          \sum_{l:\,\theta-\theta_l\in\mathbb Q/\mathbb Z}m_l G(\theta-\theta_l).
~~~

Indeed the sequence $e^{2\pi i u k^2}$ has mean $G(u)$ for rational $u$ by periodicity and zero mean otherwise by Weyl's theorem. Deleting a set of density zero leaves these means unchanged when deleted terms are replaced by zero. Partial summation gives the same means under Gaussian weights $e^{-y k^2}$ normalized by their sum, which is asymptotic to $\sqrt\pi/(2\sqrt y)$ by a Riemann sum. The error from the principal-part formula is bounded by a summable geometric Gaussian, so it disappears after multiplication by $\sqrt y$.

To see where the limit is nonzero, choose one class of phases differing by rationals, written $\theta_l=\theta_0+c_l/d$. Average its weighted Gauss sum at angles $\theta_0+a/d$ over all $a\bmod d$. Only residues with $d\mid j^2$ survive, and each contributes the full positive multiplicity of the class. Thus at least one $a$ gives a nonzero limit. Adding $b/q$ to that angle, for any odd prime $q\nmid d$ and $1\le b<q$, multiplies the limit by $G(b/q)$ by the Chinese remainder theorem. This factor has modulus $q^{-1/2}$, as seen by squaring the absolute value and summing in the invertible coordinates $(j-k,j+k)$ modulo $q$. These angles are dense and give nonzero inverse-square-root radial asymptotics.
