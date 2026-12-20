# A projection bound for conditional intersections

A linear constraint on signed returns forces an increase in the intersection of two random subsets with equal sums. At a prime, an integer relation need not satisfy any real linear constraint at all. We show how to use the constraints from a lattice of relations even then. The correction is uniform in the bias, down to arbitrarily small positive biases.

## Estimates

Take the first $n$ powers of $x\ne0$ in $\mathbb F_p$. Choose independent subsets $A,B$ by including each position independently with probability $0<t<1/2$ in each set. Write $E$ for equality of their sums and put

~~~math
 \begin{gathered}
       q=2t(1-t),\qquad
       R(q)=\frac1q\left(\frac{\mathbb E(|A\cap B|\mid E)}{nt^2}-1\right),

       \\ M=\ln\#\left\{\sum_{j\lt n}b_j x^j:b_j\in\{0,1\}\right\},
                   \qquad h=M/n .
 \end{gathered}
~~~

The [independent set bound](the-intersection-of-two-random-subsets-with-the-same-sum.md#a-finite-comparison) gives a lower bound near one at sufficiently small $q$ relative to $h/\ln(\mathrm e/h)$. The estimates here stay positive beyond that range.

**At every eligible prime.** Let $n=\lceil\log_2 p\rceil$, $`\mathop{\mathrm{ord}}_p(x)\ge n`$. As $h\to0$, there is a nontorsion algebraic unit reducing to $x$, of degree $d$, such that uniformly for $0<q<1/2$,

~~~math
       \boxed{\displaystyle R(q)\ge
                 \frac{(1-o(1))d}{n(2q+C h)} .}                     \tag{1}
~~~

Here $C$ is absolute. The degree in this bound satisfies

~~~math
         \ln d\ \ge
             \ (12^{-1/3}-o(1))h^{-1/3}\ln(1/h).
~~~

**At the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion).** Use $d$ for the degree of the selected lift. Then

~~~math
      \boxed{\displaystyle R(q)\ge
           \frac{d}{n\big(2q+(1-3q)_+(2+o(1))h\big)} .}              \tag{2}
~~~

In particular at $q=h/(1+h)$ we have $R(q)\ge(1-o(1))d/(4M)$. Throughout $q/h\to\infty$ both estimates give

~~~math
          \mathbb E(|A\cap B|\mid E)-nt^2
                                \ge(1-o(1))\,t^2d/2 .
~~~

This is an additive gain growing with the degree at fixed bias. The [uniform growth test](the-intersection-of-two-random-subsets-with-the-same-sum.md#a-test-for-uniform-growth) asks for a positive fraction of $nt^2$ at a fixed bias, which these bounds do not supply when $d=o(n)$.

## A finite identity for the covariance

Use $\xi_j=1_A(j)-1_B(j)$, so the independent digit law before conditioning gives mass $1-q$ at zero and $q/2$ at each sign. Let $\Pi$ be any real orthogonal projection on $\mathbb R^n$ of rank $D$, and put $\ell=\max_j\Pi_{jj}$. We claim

~~~math
 \boxed{\displaystyle
 n\big[2q+(1-3q)_+\ell\big] R(q)
   \ \ge\ D-\frac{\mathbb E(\|\Pi\xi\|^2\mid E)}q
         + nq(1-2q)(1-\ell) R(q)^2 .}                             \tag{3}
~~~

For a uniform frequency $a\in\mathbb F_p$ put $\theta_j=2\pi a x^j/p$, using any representatives. Write

~~~math
       c_j=\cos\theta_j,\quad F_j=1-q+q c_j,\quad
       r_j=(1-c_j)/F_j,\quad u_j=\sin\theta_j/F_j .
~~~

All factors are positive. Give frequencies the law $\nu$ proportional to $\prod_j F_j$. Fourier inversion shows that the uniform mean of this product is $\Pr(E)$. Requiring position $j$ to belong to both subsets replaces $F_j$ by $t^2$, so

~~~math
       nR(q)=\sum_j\mathbb E_\nu r_j,\qquad
       u_j^2=2r_j-(1-2q)r_j^2 .
~~~

The conditional mean of $\xi$ is zero by sign reversal. In Fourier inversion an insertion of $\xi_j$ replaces $F_j$ by $\mathrm i q\sin\theta_j$ and an insertion of $\xi_j^2$ replaces it by $q c_j$. Thus

~~~math
  \frac{\mathop{\mathrm{Cov}}(\xi\mid E)}q
    =\mathop{\mathrm{diag}}_j\mathbb E_\nu
                 [1-(1-3q)r_j-q(1-2q)r_j^2]
                          -q\mathbb E_\nu[uu^{\mathsf T}].
~~~

Indeed the diagonal entries after subtraction are $\mathbb E_\nu[c_j/F_j]$. Take the trace against $\Pi$, use $`\|\Pi u\|^2\le\sum u_j^2`$ and rearrange to get

~~~math
 D-\mathbb E(\|\Pi\xi\|^2\mid E)/q
    \le \sum_j \mathbb E_\nu
      \big[(2q+(1-3q)\Pi_{jj})r_j-q(1-2q)(1-\Pi_{jj})r_j^2\big].
~~~

Jensen's inequality proves (3). In particular one may project onto the orthogonal complement of the real span of all signed returns, in which case the expectation on the right of (3) vanishes.

## A lattice of approximate constraints

Let $\Lambda\subset\mathbb Z^n$ be the kernel of the reading modulo $p$. For $s>0$ minimize

~~~math
            B_s(n)=\min_{L\subseteq\Lambda}
                  \big((n-\mathop{\mathrm{rank}}L)s+\ln\det L\big)
~~~

with covolume taken in the span, $\det 0=1$, and take a greatest-rank minimizer $L_s$. Use $\Pi$ off its span, so $`D=n-\mathop{\mathrm{rank}} L_s`$. The projected lattice $\Gamma=\Pi\Lambda$ has rank $D$ and $e^{-s}\Gamma$ is weakly stable, meaning that every sublattice has determinant at least one. Indeed extending $L_s$ by lifts of a rank-$`j`$ sublattice multiplies its determinant by that sublattice determinant, which must be at least $e^{js}$ by minimality. The projection is rational because the span is rational.

For this projection the following estimate holds at every $s>0$, with $v=\ln(1/q)$,

~~~math
       \frac{\mathbb E(\|\Pi\xi\|^2\mid E)}{q}
           \le D\,\frac{16}{qv}
                 \left[-\ln\left(1-q^{\,e^{2s}/(32\pi\mathrm e)}\right)\right].
                                                                         \tag{4}
~~~

In particular the factor multiplying $D$ tends to zero uniformly in $q$ as $s\to\infty$.

For real $b$ the absolute value of the tilted site factor satisfies

~~~math
      |1-q+q\cos(\theta-\mathrm i b)|
                       \le 1-q+q\cos\theta+q(\cosh b-1).
~~~

The difference of the squared right and left sides is $2q(1-2q)(1-\cos\theta)(\cosh b-1)$. Multiply the bounds in Fourier inversion and expand in the constant additions. Omitting any set of sites raises the return probability by at most the reciprocal probability of zero digits on that set, because one can force these zeros. Thus for every real vector $b$,

~~~math
 \mathbb E(e^{b\cdot\xi}\mid E)
       \le\prod_j\left[1+\frac q{1-q}(\cosh b_j-1)\right]
       \le \exp(2\|b\|^2/v).
~~~

For the last inequality the log factor is at most $|b_j|$ when $|b_j|\ge v/2$. Otherwise it is at most $q b_j^2 e^{|b_j|}\le b_j^2 e^{-v/2}\le2 b_j^2/v$.

On $E$ the vector $\Pi\xi$ lies in $\Gamma$. Testing the exponential moment with $b=vz/4$ gives $`\Pr(\Pi\xi=z\mid E)\le e^{-v\|z\|^2/8}`$. Consequently

~~~math
   \frac v{16}\mathbb E(\|\Pi\xi\|^2\mid E)
       \le\ln\mathbb E\big(e^{v\|\Pi\xi\|^2/16}\mid E\big)
       \le\ln\sum_{z\in\Gamma} e^{-v\|z\|^2/16}.
~~~

The [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on $e^{-s}\Gamma$ at squared width $8e^{-2s}/v$ gives (4).


## Leverage at all positions

Put $u=\ln\sqrt2$ and use any $s\ge u$ in the previous section. For every width and every nonzero multiplier,

~~~math
                         \ell\le \frac{96}u h .                       \tag{5}
~~~

Here we use that the positions form one interval of powers. For the minimizers at threshold $u$, let $a_j$ be the squared norm of the last coordinate projected off the minimizer on the first $j$ positions. Define $`a'_j`$ using the first coordinate instead. Both sequences are nonincreasing. Indeed translated interval kernels agree after reindexing since $x$ is invertible, and padding an interval by either end gives inclusion of the minimizing lattices. Increasing the threshold also gives inclusion. To recall the [nesting argument](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#projecting-the-prefixes), every rank-$`r`$ orthogonal quotient of a minimizing lattice by a primitive sublattice has determinant at most $e^{ur}$ by comparison with the sublattice. Projecting it off a second minimizer at a threshold at least $u$ can only decrease the corresponding quotient determinant. Every positive-rank sublattice of that projected kernel has determinant strictly greater than $e^{ur}$ by the greatest-rank rule. This proves inclusion of the spans, enough for the projection comparison.

In fact

~~~math
        B_u(j)-B_u(j-1)\ge u\max(a_j,a'_j),\qquad B_u(0)=0 .
~~~

For the last position, if the minimizing rows all have last coordinate zero the increment is at least $u$. Otherwise intersect the minimizer with the last-coordinate hyperplane. The resulting lattice is a trial at width $j-1$ with unchanged codimension. Its orthogonal quotient in the minimizer has rank one and length at least $(1-a_j)^{-1/2}$, since its generator has last coordinate a nonzero integer and the coordinate functional on the original span has norm $\sqrt{1-a_j}$. This gives an increment at least $a_j/2\ge u a_j$. Omitting the first position gives the other bound.

Every coordinate is an endpoint of a subinterval of length at least $\lceil n/2\rceil$. Summing the increments and using nesting gives $\ell\le 2 B_u(n)/(un)$. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $B_u(n)\le48M$, as required.

## Passing to a lifting degree

At every eligible prime with $h$ sufficiently small use the [common lift](a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) with the entire interval as the initial mask. The [threshold there](a-common-lift-from-a-single-sparse-binary-count.md#translating-the-mask-before-lifting) gives $s\gg\ln(1/h)/h$ such that the primitive gcd of $L_s$ has a nontorsion unit factor of degree $d$ vanishing at $x$ modulo $p$. Since all rows are divisible by this factor, $D\ge d$. Its log Mahler measure $H$ satisfies $H\le h+40s e^{-2s}=(1+o(1))h$ by [the support lower bound (2)](a-common-lift-from-a-single-sparse-binary-count.md#statement). Now (3)–(5) prove (1).

For the explicit size, $d\to\infty$ by bounded-degree finiteness and $H\to0$. The [degree bound recorded before (3)](../2026-12-18/a-sharp-linear-lower-bound-for-binary-hasse-readings.md) gives $H\ge(9/4-o(1))(\ln\ln d/\ln d)^3$. Hence

~~~math
   \ln d\ge ((9/4)^{1/3}-o(1))h^{-1/3}\ln\ln d,
       \qquad \ln\ln d\ge(1/3-o(1))\ln(1/h).
~~~

Combining gives the coefficient $12^{-1/3}$.

## The selected lift

Here the [selected lift estimates (1)](escape-of-the-perron-fourier-orbit-at-the-field-size.md#the-finite-orbit-product) give a minimal polynomial $P$ of degree $d$, log measure $H\sim h$, with $d\ln n=o(M)$ and excess shift volume $E_P(n)=o(M)$. Every signed return vanishes at the lift, since its absolute norm there is at most $n^d e^{nH}<p$ and divisibility by $p$ would be necessary for a nonzero value.

Project off the real span of the fitting shifts of $P$ in width $n$. Now $D=d$ and $\Pi\xi=0$ on $E$. For clarity, write $V_k$ for the log covolume of the coefficient vectors of $P,TP,\ldots,T^{k-1}P$, with $V_0=0$. Thus $E_P(n)=V_n-nH$. The increments $V_k-V_{k-1}$ decrease weakly because orthogonalizing the last row against the preceding rows can only shorten its residual when one more row is included at the front. Each increment is at least $H$ by Parseval and Jensen applied to a monic polynomial multiple of $P$. Therefore for $j\ge\lceil n/2\rceil$ and $k=j-d$,

~~~math
          V_k-V_{k-1}\le H+ E_P(n)/k=H+o(h).
~~~

In this subinterval the squared norm of either endpoint coordinate projected off the shifts equals $1-\exp(-2(V_k-V_{k-1}))$. Indeed the quotient by the shifts missing this endpoint has exactly that log length increment, and the extreme coefficient has absolute value one. Padding shifts preserves inclusion, so choosing the longer side at each position yields $\ell\le(2+o(1))h$. Substituting in (3) proves (2).
