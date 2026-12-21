# Additive energy on every large subset of an exponential sum band

## An upper bound at the original prime

Let $p$ be an odd prime of bit length $n$ and let $x\bmod p$ have multiplicative order at least $n$. Fix $0<\alpha<1$, and put

~~~math
 T(u)=\sum_{i=0}^{n-1}\exp(2\pi\mathrm i ux^i/p),\qquad
 \mathcal A=\{u:|T(u)|\ge\alpha n\},\qquad
 g=\frac1n\ln\frac{p}{|\mathcal A|}.
~~~

All logarithms here are natural. For a nonempty $B\subseteq\mathcal A$ write

~~~math
 \mathcal E(B)=\#\{(a,b,c,d)\in B^4:a+b=c+d\},\qquad
 R(B)=1+\ln\frac{|B|^3}{\mathcal E(B)} .
~~~

Consider any sequence with $n\to\infty$ and $g\to0$. For some $\delta_\alpha>0$ and **every** $B\subseteq\mathcal A$ with $|B|\ge p^{1-\delta_\alpha}$,

~~~math
 \boxed{\displaystyle
 \frac{\mathcal E(B)}{|B|^3}\le
     \exp\left(-\exp\left[
        \left(\frac{(9\alpha/4)^{1/3}}{3}-o(1)\right)
                  g^{-1/3}\ln(1/g)\right]\right).}                   \tag{1}
~~~

The estimate remains valid if we restrict $\mathcal A$ to a band $|T(u)|\le\beta n$, $\alpha<\beta<1$, computing $g$ on the band. The tail version already bounds all the subsets in question, and the tail has at most the band's cost $g$. The real part can also replace the modulus in these definitions.

The main result is an inverse statement. One nontorsion algebraic unit $\theta$ has minimal polynomial vanishing at $x$ modulo $p$ and satisfies, simultaneously for all these $B$,

~~~math
   \boxed{\displaystyle
       d=\deg\theta\ll_\alpha R(B),\qquad
       H=\ln M(\theta)\le (1+o(1))\,g/\alpha .}                      \tag{2}
~~~

The cost in the bound for $H$ is that of the entire tail even if $B$ is a much smaller part of it. The estimates apply to the band $[1/4,1/3]$ in the [one-band test](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#addition-within-a-single-band). That test asks for $R(\mathcal A)\gg ng$. Estimate (1) does not give this when $n$ is too large relative to $1/g$.

## An observation estimate for a large spectrum

Take any nonempty $D\subseteq\mathbb F_p$. Suppose that $|D-D|\le e^a|D|$ with $a\ge1$ and a list $v_1,\ldots,v_m$ satisfies

~~~math
               \left|\mathbb E_{X\in D}
                    \exp(2\pi\mathrm i Xv_i/p)\right|\ge\tau>0
                                     \qquad(1\le i\le m).
~~~

Here $X$ is uniform on $D$. Write $\Lambda$ for the integer kernel of the map given by this list and use the lattice cost

~~~math
      C_t=\min_{U\subseteq\Lambda}
           \big(\ln\det U+t(m-\mathop{\mathrm{rank}} U)\big)
~~~

over all sublattices, with covolume in their span and $\det 0=1$. For all sufficiently large $t$ depending only on $\tau$,

~~~math
       \boxed{\displaystyle
          C_t\le\ln(p/|D|)+O_\tau(a t+m e^{-t}).}                    \tag{3}
~~~

Let $Y$ be uniform on $D$. Use the [multiplier lists for noisy observations](all-integer-alphabets-from-the-half-bit-deficit.md#recovering-small-phases-at-increasing-precision). For a large integer $r$ take $4096r$ integer multipliers in lists starting at one or two and proceeding by $b\mapsto2b+c$, $`c\in\{-1,0,1\}`$. For each $`\|\phi\|\ge2^{-r}`$, a fraction at least $1/32$ of all entries have $`\|b\phi\|\ge1/16`$, where the norm denotes distance to the nearest integer.

Observe $`Y+X_*`$ and $bY+X_b$ at every entry, using independent uniform noises in $D$, independent also of $Y$. Repeat the whole experiment a fixed number of times depending only on $\tau$ with the same $Y$. For the full observation $Z$ we have

~~~math
                      \mathsf I(Y;Z)\ll_\tau a r .                   \tag{4}
~~~

Indeed the [Plünnecke–Ruzsa inequalities](https://arxiv.org/abs/1101.3507) from $|D+(-D)|\le e^a|D|$ bound the size of each signed sum of up to four copies of $D$ by $e^{4a}|D|$. In each list subtract the first multiplier times $`Y+X_*`$ from the first reading. From every later reading subtract twice its predecessor and $c$ times $`Y+X_*`$. Each residual uses at most four signed noises, counting multiplicity. The entropy chain rule thus costs at most $\ln|D|+4a$ per reading, including the auxiliary ones. Given $Y$ each reading contributes exactly $\ln |D|$.

For site $i$, average the complex exponentials of the repeated readings at entry $b$, each evaluated at $v_i$. The mean given $Y$ equals $\exp(2\pi\mathrm i bYv_i/p)$ times the known noise coefficient of modulus at least $\tau$. Divide by the latter. By the second moment bound, with enough repetitions the argument in turns estimates $bYv_i/p$ to within $1/128$ except with probability at most $1/512$. Indeed the mean squared complex error after division is at most the reciprocal of $\tau^2$ times the reciprocal of the number of repetitions, and complex error below $1/512$ suffices. Use any argument if the estimate is zero. Conditional on $Y$ these errors are independent across entries. The probability of more than $1/128$ of the entries failing at site $i$ is at most $e^{-cr}$ for an absolute $c>0$ by the binomial bound.

Send one failure flag per site and on failure the dyadic interval of width $2^{-r}$ containing $Yv_i/p$ modulo one. The extra entropy is $O(m(1+r)e^{-cr})$. On success any two candidates for $Yv_i/p$ have distance below $2^{-r}$ by the list property. On failure they have the same bound by the extra message. By conditional entropy and (4), some fixed observation and message have a fiber of possible values of $Y$ of log size at least

~~~math
                   \ln|D|-O_\tau(ar+m(1+r)e^{-cr}).
~~~

Subtract a fixed member from the fiber. This gives equally many frequencies $u$ with $`\|uv_i/p\|\le2^{-r}`$ at every site.

Take $Q=\lceil e^{2t}\rceil$, $r=\lceil C t\rceil$ with $C$ sufficiently large, and let $V$ be the image of the digit cube with digits $0,\ldots,Q-1$ on these sites. On the Fourier submatrix with the indicated frequencies as rows and $V$ as columns, each entry is an exponential with a real argument in radians of size at most $2\pi m Q2^{-r}$, linear in the centered phases for a fixed representation of the column. Taylor truncation at degree $s=\lfloor m e^{-3t}\rfloor$ has pointwise error at most $1/2$ because $2\pi \mathrm e m Q2^{-r}\le(s+1)/2$. The rank is at most $\binom{m+s}s$ by counting monomials, with log $O(m e^{-t})$, including $s=0$. By the [Fourier projection bound](all-integer-alphabets-from-the-half-bit-deficit.md#converting-the-phases-to-a-support-bound), the number of entries is at most $\tfrac43 p$ times this rank. We obtain

~~~math
             \ln|V|\le\ln(p/|D|)+O_\tau(a t+m e^{-t}).
~~~

Finally the [Gaussian alphabet estimate (6)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-error-for-smaller-alphabets) with scale $e^t$ gives $C_t\le\ln|V|+O(m\exp(-c Q/e^t))$. This proves (3).

## Using energy to choose the degree

Write $C_t(I)$ for the cost on powers of $x$ indexed by $I$ and use $C_t(w)$ for the first $w$ sites. For $I\subseteq[0,n)$ of size $m>0$, [submodularity and translation](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#translating-the-mask-before-lifting) give

~~~math
                     C_t(2n)\le (3n/m) C_t(I).
~~~

Choose $B\subseteq\mathcal A$ of size at least $p^{1-\delta_\alpha}$ minimizing $R=R(B)$. Such a set exists eventually since $g\to0$. Put $M=\ln(p/|B|)\ge ng$. By Cauchy–Schwarz, $\mathcal E(B)\ge |B|^4/p$, so $R\le1+M$. Also $ng\to\infty$ since the mean square of $T$ is $n$ by the order hypothesis.

By [Reiher and Schoen's form of Balog–Szemerédi–Gowers](https://arxiv.org/abs/2308.10245) there is $D_0\subset B$ with $|D_0|\ge e^{-O(R)}|B|$ and $|D_0-D_0|\le e^{O(R)}|D_0|$. Restrict to a most populated one of six equal angular sectors for $T$ to obtain $D\subseteq D_0$ retaining at least one sixth of the points. Rotating to the middle of that sector gives average real part at least $\alpha n/2$. Thus at least $\alpha n/4$ of the sites have individual noise coefficient of modulus at least $\alpha/4$. Use (3) on those sites and translate. We have

~~~math
                  C_t(2n)\ll_\alpha M+Rt+n e^{-t}                     \tag{5}
~~~

for all sufficiently large $t$. We also use (5) with $B=\mathcal A$ and $R(\mathcal A)\le1+ng$.

Take $t_0=\ln^2(1/g)$ and $t=\max(t_0,M/R)$. At $t_0$, using the whole tail gives $C_{t_0}(2n)\ll_\alpha ng(1+t_0)=o(n)$. If $t>t_0$, (5) on $B$ gives $C_t(2n)\ll_\alpha M\le O_\alpha(\delta_\alpha\ln p)$. Fix $\delta_\alpha$ sufficiently small. In either case

~~~math
                 C_t(2n)<\ln p,\qquad
                 C_t(n)/t\ll_\alpha R .                             \tag{6}
~~~

For the second estimate apply (5) on $B$ again, using $M\le Rt$ and $n e^{-t}\le ng$ eventually.

Let $U$ be the greatest-rank minimizing lattice at $t$ on $[0,n)$. Its codimension is at most $C_t(n)/t$ since the determinant is at least one. By nesting it contains the minimizer at $t_0$, of rank $n-o(n)$ and log determinant $o(n)$. The [common factor and projection argument](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) applies here. Indeed all shifts of the rows of $U$ by at most $n$ lie in the corresponding minimizer on $2n$ sites, which is saturated over the integers by (6). The primitive polynomial gcd of the rows therefore vanishes at $x$ modulo $p$, by expressing it over the rationals using these shifts. Take an irreducible factor vanishing at $x$. Its degree is at most the codimension of $U$, hence $O_\alpha(R)$.

Every row of the minimizer at $t_0$ is divisible by this same factor. Taking an integral echelon basis and applying Jensen and Parseval to each orthogonal residual gives log Mahler measure at most $o(n)/(n-o(n))=o(1)$. The factor has nonzero constant term since $x\ne0$, so both extreme coefficients have magnitude one eventually. A cyclotomic factor would have order at least $n$ and would cost log determinant at least $(n-o(n))(\ln2)/3$ on those rows by the [cycle bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle). Thus its root $\theta$ is a nontorsion unit.

## Using the whole tail to obtain the measure

For every mask $J\subseteq[0,n)$ the [projection bound in the same argument](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) bounds the number of distinct binary sums at $\theta$ in each fiber at $x$ by $\exp(\epsilon |J|)$, with $\epsilon=40t e^{-2t}=o(g)$. It only needs divisibility of $U$ by the factor and optimality at $t\ge9$. Write $C_y(J)$ temporarily for the collision probability of the fair binary sum at $y$ on $J$. Cauchy–Schwarz gives $C_x(J)\le e^{\epsilon n} C_\theta(J)$.

Retain each site independently with probability $2H$, where $H=\ln M(\theta)\to0$. The [critical moment for the unit](../2026-12-19/the-critical-fractional-moment-bound-inside-every-set-of-powers.md#from-one-long-interval-to-arbitrary-positions) at moment one and bit bias $1/2$ gives

~~~math
             \ln\mathbb E_J C_\theta(J)
                           = n\ln(1-H)+o(nH).
~~~

On the prime side Fourier orthogonality gives

~~~math
 \mathbb E_J C_x(J)
   =\mathbb E_u\prod_{i=0}^{n-1}
       (1-H+H\cos(2\pi u x^i/p)).
~~~

The log of the product is $-nH+H\Re T(u)+O(nH^2)$ uniformly. Therefore

~~~math
                 \ln\mathbb E_u e^{H\Re T(u)}
                               \le o(nH)+o(ng).                       \tag{7}
~~~

By [removing phases in the exponential](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#two-inputs-to-the-count), (7) also holds with $T$ rotated by any fixed angle. Use $\lceil ng\rceil$ equally spaced rotations. On the tail one projection is at least $(\alpha-o(1))n$. The log of the number of rotations is $o(ng)$. Markov's inequality and a union bound give

~~~math
                   ng\ge(\alpha-o(1))nH-o(ng).
~~~

This proves (2) with the same unit chosen for the least $R(B)$.

Since $H\to0$, bounded degrees are excluded by finiteness. The [Dobrowolski estimate with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) gives

~~~math
     g\ge(9\alpha/4-o(1))
                    \left(\frac{\ln\ln d}{\ln d}\right)^3.
~~~

Inverting first gives $\ln\ln d\ge(1/3-o(1))\ln(1/g)$, then

~~~math
               \ln d\ge
                  \left(\frac{(9\alpha/4)^{1/3}}{3}-o(1)\right)
                     g^{-1/3}\ln(1/g).
~~~

As $R(B)\gg_\alpha d$, this proves (1).
