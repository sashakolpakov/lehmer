# A quartic bound for signed returns by two contour shifts

## The uniform estimate

Let $\beta$ be a nontorsion algebraic unit with sufficiently small $H=\ln M(\beta)>0$. Let $Z_n(z)$ sum $z^{|\mathop{\mathrm{supp}}c|}$ over $`c\in\{0,1,-1\}^n`$ with $\sum_i c_i\beta^i=0$, including zero. For a Haar character $\chi$ of the additive group $\mathbb Z[\beta]$ put

~~~math
        P(s)=\lim_{n\to\infty}\frac1n\ln\mathbb E
                 \exp\left(s\sum_{i=0}^{n-1}\Re\chi(\beta^i)\right),
    \qquad I_0(s)=\frac1{2\pi}\int_0^{2\pi}e^{s\cos v}\,dv .
~~~

For every $0<s\le H^2$ we have

~~~math
  \boxed{\displaystyle
     0\le\frac{\ln Z_n(s/3)}n\le P(s)-\ln I_0(s)
                     \ll \frac{s^4}{H^2}\ln(e/H).}                   \tag{1}
~~~

The implied constant is absolute. We improve the [cubic estimate after subtracting the one-site contribution](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#removing-the-diagonal-for-signed-returns) by controlling the few interactions nearly cancelling the first power.

## Projection and means

Use the [contracting projection (4)](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity) at multiplicity one. Put $a=1-e^{-2H}$, $u_i=\Pi e_i/\sqrt a$, where $\Pi$ projects onto the real span of the real and imaginary parts of the powers of the contracting conjugates on the nonnegative integers. Then $U(\beta^i)=u_i$ defines an additive map on $\mathbb Z[\beta]$. Put $`x_i=\|u_i\|^2`$, $\ell(\xi)=\langle u_0,U(\xi)\rangle$, $v_i=\ell(\beta^i)$. We use

~~~math
       x_0=v_0=1,\qquad v_i^2\le x_i,\qquad
       x_{i-1}-x_i=(e^{2H}-1)v_i^2\quad(i\ge1).
~~~

In particular $x_{i-1}\le e^{2H}x_i$, $x_i\downarrow0$, $|v_i|\le e^{-H}$ for $i\ge1$, and $\sum_{i\ge1}v_i^2\ll 1/H$. For $0<z\le1$, telescoping and integration give

~~~math
       \sum_{i\ge1:x_i\le z}v_i^2\ll z/H,\qquad
       \sum_{i\ge1:x_i\ge z}\frac{v_i^2}{x_i}
                                      \ll\frac{\ln(e/z)}H .           \tag{2}
~~~

For the second sum compare $(x_{i-1}-x_i)/x_i$ with $e^{2H}\ln(x_{i-1}/x_i)$.

Write $y_\xi$ for the angle in radians of $\chi(\xi)$. Use any finite $`I\subset\{1,2,\ldots\}`$. Let $Q_I(\xi)$ be the mean of $\cos y_\xi$ with density proportional to $\exp(s\sum_{i\in I}\cos y_{\beta^i})$. For $\xi\ne0$,

~~~math
                  0\le Q_I(\xi)\le P'_+(s)\ll s .
~~~

The [regular character estimate](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character) gives the first bounds and monotonicity in every individual coupling. The last follows by convexity from $P(2s)\ll s^2$, by [the small argument estimate (5)](the-sharp-covering-threshold-for-one-pair-per-window.md#a-quadratic-bound-touching-the-pressure). The same reasoning gives $P'_+(u)\ll u$ for $0<u\le H^{7/4}$.

If also $\xi\ne\pm\beta^i$ for $i\in I$, then

~~~math
                   \|U(\xi)\|^2 Q_I(\xi)\ll s^2/H .                  \tag{3}
~~~

Indeed apply the [second derivative estimate (6)](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity) in the direction of $U(\xi)$ when nonzero. All character means on the right are $O(s)$ by the exclusions.

## Removing the large coordinates before a contour shift

For a label $\xi$ put $R=|\ell(\xi)|$. Whenever $H/2\le R\le2$, we claim

~~~math
   Q_I(\xi)\le 2s^4+
       \frac{s}{2}\sum_{i\in I:\ |v_i|>R/32}
                   \big(Q_I(\xi+\beta^i)+Q_I(\xi-\beta^i)\big).       \tag{4}
~~~

Set $`J=\{i\in I:|v_i|\le R/32\}`$. Add the omitted couplings back one at a time. The derivative in a coupling is a covariance. The product of the two means is nonnegative, so the derivative is at most the average of the two neighboring means evaluated at full couplings, by the cosine product and monotonicity.

To bound $Q_J(\xi)$ use the complex character exponential in the numerator and translate the angles by the imaginary vector corresponding to $\ell$, with magnitude $T=4\ln(1/s)/R$ and sign chosen to give the factor $e^{-TR}$. This translation preserves the integral by periodicity and analyticity in the power basis coordinates. Taking absolute values replaces each real coupling $s$ by $s_i=s\cosh(Tv_i)\le s^{7/8}\le H^{7/4}$. The log normalizer increases by at most

~~~math
        C s^{7/8}\sum_{i\in J}(s_i-s)
              \ll \frac{s^{7/4} T^2}{H}
              \ll \frac{s^{7/4}\ln^2(1/s)}{H^3}=o(1).
~~~

Here we integrated the means bounded by $P'_+(s^{7/8})$, used $\cosh u-1\le u^2 e^{|u|}$, and used $s\le H^2$ in the last step. This proves (4).

## Summing the near cancellations

By [reciprocity at small measure](../2026-12-19/asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width), a relation of signed powers remains true on inverting the base. No three signed powers sum to zero. Indeed the three terms and their inverses would both sum to zero, so the terms are the roots of a polynomial $X^3-c$, impossible for powers of a nontorsion unit with signs. In a zero sum of four signed powers, the first and third elementary symmetric functions vanish. Thus the four terms pair into opposites. In particular $1\pm\beta^i\pm\beta^k$ for positive $i,k$ is nonzero and cannot equal $\pm\beta^l$ for positive $l$.

Apply (4) first at $1$, then at $\xi=1\pm\beta^i$ for the indicated $i$. In the second application

~~~math
     R=1\pm v_i\ge 1-e^{-H}\ge H/2,\qquad
         \|U(\xi)\|^2=1+x_i\pm2v_i\le2R .
~~~

For $|v_k|>R/32$ and $x_k\le8R$ use $Q_I(\xi\pm\beta^k)\ll s$. There are $O(1/(HR))$ such indices by (2). For $x_k>8R$ the norm of $U(\xi\pm\beta^k)$ is at least $\sqrt{x_k}/2$, so (3) bounds each mean by $O(s^2/(Hx_k))$. Over the indicated $k$ the sum of $1/x_k$ is $O(\ln(e/H)/(HR^2))$ by (2), since $v_k^2>R^2/1024$. Consequently

~~~math
      Q_I(1\pm\beta^i)\ll s^4+\frac{s^2}{HR}
                                     +\frac{s^3\ln(e/H)}{H^2 R^2}.    \tag{5}
~~~

Among $i\ge1$ with $|v_i|>1/32$ there are $O(y/H)$ with $1\pm v_i\le y$ for $H/2\le y\le2$. Indeed the increments $x_{i-1}-x_i$ are then at least $cH$ and $x_i\ge1-2y$. Thus the sums of $1/R$ and $1/R^2$ are respectively $O(\ln(e/H)/H)$ and $O(1/H^2)$ by dyadic summation. Inserting (5) in the first application of (4) gives

~~~math
            Q_I(1)\ll
                \left(\frac{s^3}{H^2}+\frac{s^4}{H^4}\right)\ln(e/H)
                        \ll \frac{s^3}{H^2}\ln(e/H).                 \tag{6}
~~~

Finally write $e^{s\cos y}=\sum_{k\in\mathbb Z} I_{|k|}(s)e^{iky}$. The ratio of the normalizers on adjoining site zero, divided by $I_0(s)$, is

~~~math
          1+2\sum_{k\ge1}\frac{I_k(s)}{I_0(s)} Q_I(k)
                   \le 1+O\left(\frac{s^4}{H^2}\ln(e/H)\right).
~~~

Use (6) for the first harmonic and (3) for integers $k\ge2$, since $`\|U(k)\|=k`$ and these integers are nonunits. The sum of the Bessel coefficients with $k\ge2$ is $O(s^2)$. Multiply over the successive sites, using shift invariance. In fact one may insert sites in decreasing order on any finite set of nonnegative integers, shifting the current earliest one to zero. Multiplication by the unit is invertible and (6) holds for every subset of later sites. The finite log normalizer per site is bounded above by $P(s)$ by supermultiplicativity. The Fourier coefficients of $e^{s\cos y}/I_0(s)$ dominate those of $1+(2s/3)\cos y$ for small $s$. Taking the constant character of their products proves (1). For an arbitrary set of sites the same argument bounds the log of the signed sum of weights by the last bound in (1) times the number of sites.

## A random set with distinct binary sums

Suppose $H\to0$ and $nH^6\to\infty$. Choose $k$ positions uniformly without replacement among the first $n$ powers, with

~~~math
              k=o\left(\left(\frac{n^3H^2}{\ln(e/H)}\right)^{1/4}\right).
~~~

With probability tending to one **all** $2^k$ ordinary binary sums on these positions are distinct. Indeed a collision gives a nonzero signed relation. A prescribed support of size $h$ lies in the sample with probability at most $(k/n)^h$. Apply (1) with $s=3k/n\le H^2$ to bound the probability of any collision by $Z_n(k/n)-1=o(1)$.

This holds unchanged in a prime cycle whenever the unit has degree $d$, reduces to the multiplier, and $nH+d\ln(2n)<\ln p$. A nonzero signed sum at the unit then has norm strictly smaller in absolute value than $p$. In particular it holds at the inputs with [a bounded Abel sum and the stated degree bound](recovering-the-measure-from-the-abel-sum-at-the-original-prime.md#the-two-directions) with $n=m$, since $H\asymp\sqrt t$ there and $m$ exceeds every fixed power of $1/t$.

The estimate gives a vanishing density of positions. The [colouring argument](the-sharp-number-of-colours-at-a-small-unit.md#the-threshold) uses its quartic error for a test of uniform exponential growth.

## Exact separation on random subsets at the original prime

Here is a consequence for which **no assumption of exact lifting is needed**. Use an $n$-bit prime $p$ and $x$ modulo $p$ of order at least $n$. Suppose there is some nonempty set of positions $I\subseteq[0,n)$ on which the log number of distinct ordinary binary sums divided by $|I|$ tends to zero along the inputs. In particular one can use the full set if uniform growth fails along a sequence with vanishing rate.

Let $J\subseteq[0,n)$ be any prescribed set, with $m=|J|$. Given fixed $0<\epsilon<3/4$ and $m\ge n^\epsilon$, a uniform set of at most $\lfloor m^{3/4-\epsilon}\rfloor$ sites in $J$ has all its ordinary binary sums distinct with probability tending to one, uniformly in $J$ and the specified sample size. The set $I$ need not intersect $J$.

More precisely, let $Z_{J,x}(z)$ sum $z^{|\mathop{\mathrm{supp}} c|}$ over signed words on $J$ returning at the prime. Use the [common polynomial and projection](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) supplied by $I$, giving a unit $\beta$ of degree at most $n/20$ and log measure $H\to0$, and a threshold $t\to\infty$. Put

~~~math
                  \delta=8\pi e\,e^{-2t},\qquad u=z^{1-\delta}.
~~~

For $0<z<1$ with $3u\le H^2$ we have

~~~math
     \boxed{\displaystyle
        \ln Z_{J,x}(z)
         \le -m\ln(1-z^4)
                   +C m z^{4(1-\delta)} H^{-2}\ln(e/H).}              \tag{7}
~~~

Indeed let $\Lambda$ be the lattice of all modular relations in width $n$, and $\Pi$ here the orthogonal projection off the minimizing sublattice in the cited construction. The lattice of projections of relations supported on $J$ has rank at most $m$ and becomes weakly stable upon scaling by $e^{-t}$. Every projected value $y=\Pi c$ determines a single value at $\beta$. Since the signed words have squared norm equal to support size,

~~~math
        z^{|\mathop{\mathrm{supp}} c|}
          \le u^{|\mathop{\mathrm{supp}} c|}
                    \exp(-\delta\ln(1/z)\|y\|^2).
~~~

At any given $y$ the total of the first factors is at most $Z_{J,\beta}(u)$, the weight of exact returns on $J$ at $\beta$. Indeed every Fourier coefficient of the product of $1+2u\cos y_{\beta^i}$ is at most its constant coefficient by pointwise nonnegativity. Sum the second factors over the projected lattice. The [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) bounds this sum by $(1-z^4)^{-m}$, since the exponent coefficient on the rescaled lattice is $8\pi e\ln(1/z)$. The arbitrary-site version of (1) proves (7).

Finally take $z=m^{-1/4-\epsilon}$. The [degree lower bound for a small unit](../2026-12-18/power-bounds-for-the-rank-at-the-first-change-of-slope.md#how-many-parameters-a-small-slope-allows) gives $H^{-1}\ll(\ln n)^3$, so $3u\le H^2$ eventually and the right side of (7) is at most $m^{-4\epsilon+o(1)}$. The same support union bound as above proves the assertion. Equivalently, for any fixed $a>0$ and $\epsilon$ as above there is $c(a,\epsilon)>0$ with the following property at every sufficiently large input. If the collision probability is at least $a$ for even one such choice of $J$ and sample size, then **every** nonempty selection $I$ has at least $\exp(c(a,\epsilon)|I|)$ distinct binary sums. Otherwise violating inputs with rate tending to zero would contradict (7). This gives a sufficient condition at an individual input. The complementary case of few collisions on sparse sets still needs a lower bound at positive density.
