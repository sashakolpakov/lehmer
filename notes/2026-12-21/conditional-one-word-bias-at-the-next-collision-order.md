# Conditional one-word bias at the next collision order

A Fourier coefficient of a difference of two agreeing words is a mean **square** of conditional Fourier coefficients of one word. Testing the latter separately on every residue class gives a lower bound linear in the difference bias. It works for any number of additional derivatives and permits unit circle conjugates.

## The conditional experiment

Let $P$ be the monic minimal polynomial of a nontorsion unit $\alpha$, $H=\ln M(P)$, and let $F,G$ be independent fair binary polynomials of length $n$. Put

~~~math
 R_j=\mathbb Z[T]/(P^j),\qquad
 B_j(n)=-\ln\Pr(P^j\mid F-G),\qquad
 b_j=\lim_{n\to\infty} B_j(n)/n,\qquad
 \Delta_j=jH-b_j.
~~~

The limit exists by subadditivity. Allow $j=0$, with a single residue class. Fix $j\ge0$ and $l\ge1$, put $h=lH$, and write $x=T\bmod P^l$. The law of the common class $c$ in $`R_j`$ given $P^j\mid F-G$ is

~~~math
    \pi_n(c)=\frac{p_c^2}{\sum_a p_a^2},
    \qquad p_c=\Pr(F\bmod P^j=c).
~~~

For each occupied class choose a binary representative $`F_c`$ of length $n$. Given $F\bmod P^j=c$, form the single reading

~~~math
             Z_c=\frac{F-F_c}{P^j}\bmod P^l .
~~~

Absolute Fourier coefficients of this law are independent of the representative. Let $`Z'_c`$ be a conditionally independent copy. With $`q_c=\Pr(Z_c=Z'_c)`$ under this conditional law, the exact increment is

~~~math
   \exp(B_j(n)-B_{j+l}(n))=\mathbb E_{\pi_n}q_c.                     \tag{1}
~~~

Use additive characters in turns and write $e(t)=\exp(2\pi\mathrm i t)$. For each $c$ choose one expanding character $`\psi_c`$ of $`R_l`$, specified below. Put

~~~math
   r_{c,i}=\left|\mathbb E\,e(\psi_c(x^{-i}Z_c))\right|,
   \qquad U_c=\frac1n\sum_{i=0}^{n-1} r_{c,i}^2.
~~~

Here the expectation is in class $c$. Thus $`r_{c,i}^2`$ is precisely the bias at that character of $`Z_c-Z'_c`$. When the character is the same for all classes, $`\mathbb E_{\pi_n}U_c`$ is the mean bias of $(F-G)/P^j\bmod P^l$ conditioned only on the collision of order $j$.

For $l=1$ the permitted character is

~~~math
         \psi_c(z)=\sum_{|\beta|>1} a_{c,\beta}\, z(\beta)\pmod1
~~~

over the expanding roots $\beta$ of $P$, with coefficients paired under complex conjugation and $`|\ln|a_{c,\beta}||=o(n)`$ uniformly in $c,\beta$. For general $l$ use the Taylor coordinate $`z_\beta=z(\beta+u)\bmod u^l`$ and take

~~~math
     \psi_c(z)=\sum_{|\beta|>1}[u^{l-1}](a_{c,\beta}(u)z_\beta)\pmod1 .
                                                                      \tag{2}
~~~

The coefficients of the truncated polynomials $`a_{c,\beta}`$ are paired as above. All coefficients have magnitude at most $e^{o(n)}$ and the constant terms have magnitude at least $e^{-o(n)}$, uniformly. The maximizing choice is allowed separately in each class, for example over all coefficients bounded by $e^{\sqrt n}$ with constant terms of magnitude at least $e^{-\sqrt n}$.

**Theorem.** For every such family,

~~~math
 \boxed{\displaystyle
 \Delta_{j+l}-\Delta_j
   \ \ge\ \limsup_{n\to\infty}\frac1n
       \ln\mathbb E_{\pi_n}\exp(\gamma_l n U_c)
   \ \ge\ \gamma_l\limsup_{n\to\infty}\mathbb E_{\pi_n}U_c .}          \tag{3}
~~~

One can take $`\gamma_l=1/(2s)`$ where $s$ is the first positive integer with $`\max_\beta|\beta|^s\ge2`$. As $h\to0$ one can take $`\gamma_l=(1-o(1))h`$, uniformly in the unit and both orders. The length limit is taken first at fixed $P,j,l$.

In particular, for any $a>0$ the common classes with $`U_c\ge a`$ have total conditional probability at most

~~~math
       \exp\big(n(\Delta_{j+l}-\Delta_j-\gamma_l a+o(1))\big).
                                                                      \tag{4}
~~~

This controls rare classes even when the frequency is selected after observing the class.

## Entropy in expanding coordinates

Use the real vector space $V$ of tuples of Taylor coordinates at all roots paired under conjugation. Its real dimension is $l\deg P$. The image of $`R_l`$ is a full lattice by polynomial interpolation with multiplicities. Identify $V$ with its dual by the nondegenerate real pairing

~~~math
                      (v,z)\longmapsto
                   \sum_\beta [u^{l-1}](v_\beta z_\beta).
~~~

Write $X$ for the character torus of $`R_l`$, the quotient of $V$ by the dual lattice in this pairing.

At each root, every possible $`Z_c`$ satisfies

~~~math
                \|(Z_c)_\beta\|\le C n^C\max(1,|\beta|)^n             \tag{5}
~~~

for constants depending only on $P,j,l$. Indeed $P(\beta+u)/u$ has nonzero constant term. Divide the Taylor expansion of $`F-F_c`$ by $u^j$ and by that fixed unit series to the power $j$, retaining the first $l$ coefficients. Only Taylor orders through $j+l-1$ are needed, giving (5) by the binomial formula.

Let $`L_n=o(n)`$ be nonnegative and dominate the logarithms of the coefficient upper bounds and the log reciprocals of the constant term lower bounds in (2). Add independent uniform noise $\eta$ on a cube centered at zero of side $`e^{-2L_n-\sqrt n}`$ in fixed Euclidean coordinates to $`Z_c`$. Its translates by distinct lattice points are disjoint for large $n$. Thus the differential entropy of $`Z_c+\eta`$ equals $`\mathsf H(Z_c)-o(n)`$, with $\mathsf H$ discrete Shannon entropy. Set $`w=Z_c+\eta`$ and map it linearly to

~~~math
  v_\beta=
  \begin{cases}
    (\beta+u)^{-n}a_{c,\beta}(u)w_\beta,& |\beta|>1,
    \\ e^{-\sqrt n}w_\beta,& |\beta|\le1 .
  \end{cases}
~~~

All operations on Taylor coordinates are modulo $u^l$. Multiplication by a series is triangular with its constant term on the diagonal. The real log absolute determinant is therefore $-nh+o(n)$, counting both members of complex pairs. By (5) the image lies in a ball of radius $e^{o(n)}$, since the entries of $(\beta+u)^{-n}$ have size at most $`C n^C|\beta|^{-n}`$. Reducing $v$ to $X$ loses at most $o(n)$ in differential entropy. Indeed the number of translates of a bounded fundamental parallelepiped meeting that ball is $e^{o(n)}$, and one can retain the translate index as an extra discrete variable. Haar normalization changes entropy by a constant.

Write $`\mu_c`$ for the resulting law on $X$ and $dx$ for Haar probability. We have proved

~~~math
              \mathrm{KL}(\mu_c\mid dx)
                   \le nh-\mathsf H(Z_c)+o(n).                       \tag{6}
~~~

For $`0\le i<n`$, the turn at $x^{n-i}$ differs by $o(1)$ from $`\psi_c(x^{-i}Z_c)`$ uniformly in $i,c$. In the expanding coordinates the noise is multiplied by $`a_{c,\beta}(u)(\beta+u)^{-i}`$ of norm at most $`C n^C e^{L_n}`$. The other coordinates contribute at most $C n^C e^{-\sqrt n}$ using (5) and forward powers of $\beta+u$. Thus the moduli of the corresponding Fourier coefficients under $`\mu_c`$ are $`r_{c,i}+o(1)`$. The neutral coordinates have cost only a sublinear entropy error.

## Varying the test separately at each site

Define the ordinary scalar pressure for $t\ge0$ by

~~~math
 \mathcal P_l(t)=\lim_{m\to\infty}\frac1m
     \ln\int_X\exp\left(t\sum_{a=0}^{m-1}\cos(2\pi\chi(x^a))\right)dx.
~~~

The limit follows by supermultiplicativity from nonnegative Fourier coefficients. For arbitrary $`t_i\ge0`$ and real rotations $`\phi_i`$,

~~~math
 \ln\int_X\exp\left(\sum_i t_i\cos(2\pi\chi(x^{n-i})+\phi_i)\right)dx
                    \le\sum_i\mathcal P_l(t_i).                      \tag{7}
~~~

Indeed the Fourier series of each exponential has nonnegative coefficients before rotation. Taking absolute values on the surviving zero frequencies removes all rotations for an upper bound. In a nonnegative cosine tilt the mean of any cosine increases weakly when another coupling increases, by [nonnegative cosine covariance](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character). To recall the proof, in the two-copy formula for the covariance take the two arguments to be the sum and difference of independent Haar points. This preserves the joint law since doubling is onto. The cosine differences give a product of the same pair of sines in both variables. Expand the product of the two densities by the addition formula and the exponential series. Integration gives a sum of squares with nonnegative coefficients.

Raise the couplings from zero along $`\min(t_i,s')`$ as $s'$ increases. Each moving site's tilted mean is at most $`\mathcal P_l'(s')`$ at differentiability points. In fact put the current finite pattern inside a long interval carrying the constant coupling $s'$. Every site away from the ends by at least the pattern diameter has mean at least the original site's mean by translation and monotonicity. The average of the means over the entire interval converges to $`\mathcal P_l'(s')`$ by convexity and convergence of the normalized log integrals. Translation preserves Haar probability since $x$ is a unit. Integrating over $s'$ gives (7) by the Lipschitz property of the pressure.

Rotate each cosine to give its mean under $`\mu_c`$ the full modulus. The entropy variational inequality, (6), (7) and $`q_c\ge\exp(-\mathsf H(Z_c))`$ now give, for any fixed $`T_0>0`$,

~~~math
    nh+\ln q_c\ge
           \sum_{i=0}^{n-1}\sup_{0\le t\le T_0}
                         (t r_{c,i}-\mathcal P_l(t))-o(n).           \tag{8}
~~~

The error is uniform over classes. This also gives the first inequality of (3) with $`\gamma_l n U_c`$ replaced inside the exponential by the sum of these individual costs.

For the elementary constant, divide the sites into residue classes modulo $s$. Each list of powers in one class is dissociated since a leading term of a signed relation dominates all the others at a conjugate of maximum modulus. This applies in $`R_l`$ by projection to $`R_1`$. Hölder's inequality across the $s$ classes, followed by $e^{v y}\le\cosh(v)+y\sinh(v)$ for $`|y|\le1`$, shows $`\mathcal P_l(t)\le\ln(\cosh(st))/s\le st^2/2`$. Indeed all nonconstant products of distinct cosines in one class integrate to zero. Taking $`t=r_{c,i}/s`$ proves the first choice of $`\gamma_l`$.

For the uniform constant as $h\to0$, we have

~~~math
       \sup_{0\lt r\le1}\frac{\mathcal P_l(hr)}{h r^2}=o(1).            \tag{9}
~~~

For $r$ bounded away from zero this follows from [the critical pressure with repeated roots](a-uniform-collision-error-at-small-total-log-measure.md#the-critical-pressure-with-repeated-roots) and monotonicity. For $r\to0$ the [all-orders estimate (1)](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#the-estimates) bounds the ratio by

~~~math
                C h+C r^{-2}\exp(-c_0/(r^2\ln(e/r))),
~~~

which tends to zero. Taking $`t=h r_{c,i}`$ in (8) therefore gives $`(1-o(1))h r_{c,i}^2`$ at each site, with the same relative error even for extremely small positive biases. Exponentiate the bound for $`q_c`$, average in (1), and take the upper limit on the right to obtain (3). The last inequality of (3) is Jensen's inequality. Restriction to classes with $`U_c\ge a`$ proves (4).

## The comparison at the square

In the hyperbolic case and $l=1$, every nontrivial homoclinic character in [the actual bias bound](strict-increases-of-the-pressure-defect-at-hyperbolic-units.md#a-bound-using-the-actual-bias) is permitted in (2). Indeed its centered turns on negative indices sufficiently far out solve the real recurrence of $P$. They tend to zero, so only expanding roots occur on this tail. The resulting expression continues modulo one to all turns by the recurrence with unit end coefficients. On the positive tail the same argument gives an expression on contracting roots. Their difference is integer-valued on every power, so defines an integral linear functional on $\mathbb Z[\alpha]$. It is nonzero since otherwise the two disjoint root expansions agree and vanish by Vandermonde inversion. Over the rationals the functional is $`z\mapsto\mathop{\mathrm{Tr}}(az)`$ for a nonzero element $a$ of the field by nondegeneracy of trace. Thus every expanding coefficient is nonzero, as required.

Consequently for hyperbolic units the increment satisfies

~~~math
         \Delta_{j+1}-\Delta_j\ge(1-o(1))H\Omega_j
                               \ge(1-o(1))H\omega_j ,
~~~

using the notation there and [the positive Laurent bound (6)](strict-increases-of-the-pressure-defect-at-hyperbolic-units.md#a-uniform-fourier-bias-after-conditioning). More generally let $`\widetilde\Omega_j`$ be the supremum of $`\limsup_n\mathbb E_{\pi_n}U_c`$ over the permitted choices at $l=1$, including class-dependent ones. If $`b_k>k b_1`$ for $k\ge2$, summing (3) yields

~~~math
  \frac1{k-1}\sum_{j=1}^{k-1}\widetilde\Omega_j
       \le (1+o(1))\frac{\Delta_1}{H}
       \le (1+o(1))\exp(-c_1 L/H),\qquad
    L=\ln\frac{1}{\max(H,\mathcal P_1(H)/H)}\longrightarrow\infty ,
~~~

as $H\to0$, by the [uniform collision error](a-uniform-collision-error-at-small-total-log-measure.md#statement). This necessary condition allows neutral conjugates. For $`b_k>(k-1/k)b_1`$, add $`(1+o(1))b_1/(H k(k-1))`$ to the upper bounds.

The conditioning in (1) matters. The Taylor map from $`R_l`$ to $\mathbb Z[\alpha]^l$ is injective with finite index image by rational interpolation. Thus independent Haar characters on the latter factors induce Haar measure on the repeated-root torus. On $x^i$ the factor of order $v$ acts on $\binom{i}{v}\alpha^{i-v}$. It does not give an independent unweighted copy of the original orbit. Even with independent character variables, collision events for two readings of the same binary word need not be positively correlated. For instance take the two readings of four bits $`f_1+f_2+f_3`$ and $`f_1-f_2+f_4`$. Each has collision probability $5/16$. Joint equality requires the first two bit differences both zero or exactly one nonzero, since their sum and difference must lie in $[-1,1]$. These alternatives contribute $1/16$ and $1/32$, giving $`3/32<(5/16)^2`$. This example concerns general readings. The lower bound (3) does not prove that the actual biases for powers of $P$ suffice to force $`\Delta_k\ge k\Delta_1`$.
