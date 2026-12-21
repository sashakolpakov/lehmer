# The Abel limit of additive dimensions at finite primes

## A series with binary coefficients

For $y$ in a prime field or a nonzero algebraic number, write $m_y(w)$ for the largest size of a subset of positions in $[0,w)$ on which the binary sums of the powers $y^i$ are all distinct. Put $m_y(0)=0$ and

~~~math
 \begin{aligned}
       b_y(w)&=m_y(w)-m_y(w-1)\in\{0,1\},
       \\ A_y(s)&=s\sum_{w\ge1} b_y(w)(1-s)^{w-1}
             =s^2\sum_{w\ge1}m_y(w)(1-s)^{w-1},\qquad 0\lt s<1.
 \end{aligned}                                                        \tag{1}
~~~

Adding a site increases the dimension by at most one. At a finite prime the series terminates in its first form. Indeed after one period all later positions repeat.

For each sufficiently large $n$, take the minimum $`A_n^*(s)`$ of $A_x(s)$ over primes of bit length $n$ and multipliers of order at least $n$. Define

~~~math
      \delta=\inf_\alpha\inf_{w\ge1}\frac{m_\alpha(w)}{w},
~~~

where $\alpha$ ranges over nontorsion algebraic units. The following limits concern the original ordering of the powers. All implied constants are absolute.

**Theorem.** If $s_n\to0$ and $s_n n/\ln n\to\infty$, then

~~~math
                         \boxed{\lim_{n\to\infty} A_n^*(s_n)=\delta.} \tag{2}
~~~

In particular one can use the rational parameters $s_n=1/\lceil\sqrt n\rceil$. More generally for every $s_n\to0$ with $n s_n\ge1$,

~~~math
         c\delta\le\liminf_n A_n^*(s_n)
                \le\limsup_n A_n^*(s_n)\le\delta                       \tag{3}
~~~

for some $c>0$. The comparison also holds with $`A_n^*(s_n)`$ replaced by the minimum of $m_x(n)/n$ at that bit length. Finally

~~~math
                \delta\asymp\inf_\alpha\min(1,\ln M(\alpha)) .        \tag{4}
~~~

Thus the still open positivity question can be asked of a convergent sequence of finite rational sums. The limit can also be taken at the scale of the first $n$ positions with a loss of a constant in the lower bound. Sending $s$ to zero at one fixed prime would always give zero.

## The two directions of averaging

The functions $w\mapsto m_y(w)$ are nondecreasing and subadditive. For subadditivity split a dissociated set between two intervals and translate the second interval to the origin. Thus if $T=\lceil1/s\rceil$, we have

~~~math
          s(1-s)^{T-1}m_y(T)\le A_y(s)\le 2s\,m_y(T).                  \tag{5}
~~~

The lower bound keeps the terms at $w\ge T$ in the second sum of (1). For the upper bound use $m_y(w)\le(1+w/T)m_y(T)$. These estimates are uniform even as the prime changes. They recover a single width from the average up to constants for $s\le1/2$.

For each fixed $\alpha$, subadditivity gives

~~~math
            \lim_{w\to\infty}\frac{m_\alpha(w)}w
                      =\inf_{w\ge1}\frac{m_\alpha(w)}w
                      =:\delta_\alpha .
~~~

Indeed one may split any large width into blocks of a fixed length and one remainder. Since the weights $s^2 w(1-s)^{w-1}$ sum to one and escape every finite set, $A_\alpha(s)\to\delta_\alpha$.

The [stride bound (7)](linear-additive-dimension-in-an-ordinary-power-window.md#a-stride-and-its-independent-residue-classes) gives $\delta_\alpha\gg\min(1,\ln M(\alpha))$. Conversely the number of ordinary binary sums at $\alpha$ is at most $\exp(w\ln M(\alpha)+O_\alpha(\ln(2w)))$. To see this, embed $\mathbb Z[\alpha]$ as a lattice by the real embeddings and a representative of each complex pair. In each coordinate all sums have modulus at most $w\max(1,|\sigma\alpha|)^w$. Enlarge this box by a bounded fundamental region, counting complex coordinates twice in the volume. Since $2^{m_\alpha(w)}$ cannot exceed the number of sums, $\delta_\alpha\le\min(1,\ln M(\alpha)/\ln2)$. This proves (4).

## Upper bounds at every large bit length

For each fixed $\alpha$ there exists a prime $p$ of every sufficiently large bit length $n$ and a reduction $x$ of $\alpha$ of order at least $n$. Indeed the [prime ideal theorem argument for mean root counts](a-partition-factor-and-linear-amplification-of-equal-ranks-in-prime-cycles.md#producing-preimages-on-a-positive-proportion-of-primes) gives a positive proportion of the primes in the bit interval admitting a root. Exclude divisors of the nonzero integer

~~~math
                    \prod_{j=1}^{n-1}
                   N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^j-1).
~~~

Its log absolute value is $O_\alpha(n^2)$, so these exclusions have negligible size. At the remaining root all polynomial identities at $\alpha$ reduce to identities at $x$. Thus $m_x(w)\le m_\alpha(w)$ simultaneously for every $w$, giving $A_x(s)\le A_\alpha(s)$ by the second sum of (1). This proves all the upper limits by first fixing $\alpha$ and then taking the infimum.

For the lower comparison in (3), use the [simultaneous lift (1)](linear-additive-dimension-in-an-ordinary-power-window.md#one-algebraic-lift-controls-all-choices-of-positions) at $T\le n$. It gives $m_x(T)\gg T\delta$ at every eligible input. Apply (5), or take $T=n$ for the single-width assertion.

## An exact lower bound before the determinant cutoff

For large $n$ put $L=\lfloor n/(2\ln n)\rfloor$. At every eligible input,

~~~math
                           m_x(w)\ge w\delta\quad(1\le w\le L).       \tag{6}
~~~

If there are no nonzero signed relations at width $L$ this is immediate. Otherwise take all integer relations $f$ with coefficients in $`\{-1,0,1\}`$ at this width, and include their first $L$ shifts as rows padded to width $2L-1$. Every nonzero square minor has absolute value at most $L^{(2L-1)/2}<p$ by Hadamard, since $L\ln L\le n/2$ and $\ln p>(n-1)\ln2$. The rational and modular ranks therefore agree.

For clarity, the unshifted relations include a monic polynomial of degree $L-1$ by shifting and changing sign. Over either field the [padded span calculation](reading-the-first-divergent-moment-by-comparing-two-ranks.md#from-equal-ranks-to-a-polynomial-at-the-prime) identifies column nullity with the degree of the monic gcd of the unshifted rows. Indeed the rows and their shifts span the ideal of the gcd modulo that monic polynomial and include all its own fitting multiples. Thus the integral monic gcd over the rationals reduces to the modular gcd, so it vanishes at $x$. It divides a signed polynomial with both extreme coefficients units, by trimming a nonzero relation. Choose a monic irreducible factor $P$ vanishing at $x$. Its roots are algebraic units.

If $P=\Phi_j$ then $`r=\mathop{\mathrm{ord}}_p(x)`$ divides $j$, implying

~~~math
                \deg P=\varphi(j)\ge\varphi(r)
                     \ge\frac r{1+\log_2 r}> L .
~~~

Indeed the $`i`$th distinct prime divisor is at least $i+1$, so the product of the factors $q/(q-1)$ is at most one plus the number of prime divisors, and $r\ge n$. This contradiction excludes torsion. For any root $\alpha$ of $P$, the signed relations through width $L$ at $x$ and $\alpha$ coincide by divisibility in one direction and reduction in the other. Thus $m_x(w)=m_\alpha(w)$ there, giving (6).

Finally use the second sum of (1) and the exact tail of its normalized weights to obtain

~~~math
                 A_n^*(s)\ge\delta\big(1-(1+sL)(1-s)^L\big).
~~~

This proves (2). The same argument with geometric weights gives an ordinary Abel series on the bit lengths. Put $`a_n=A_n^*(1/\lceil\sqrt n\rceil)`$ for $n\ge2$, assigning zero to an empty finite minimum at any small bit length. Then

~~~math
            \lim_{z\uparrow1}(1-z)\sum_{n\ge2}a_n z^{n-2}=\delta .
~~~

Here convergence of the actual coefficients has been proved separately. The final Abel passage alone supplies no positive lower bound.

## What changes at the scale of the prime

For $t>0$ define $\Psi_\delta(t)=\delta(1-e^{-t/\delta})$ when $\delta>0$, and $\Psi_0(t)=0$. If $s_n n\to t$, then

~~~math
    c_0\Psi_\delta(t)\le\liminf_n A_n^*(s_n)
                \le\limsup_n A_n^*(s_n)\le\Psi_\delta(t),               \tag{7}
~~~

where $c_0>0$ is an absolute lower comparison constant in the ordinary window theorem. Thus when $\delta>0$ the upper limit at any fixed $t$ is strictly below $\delta$. The cutoff at $n$ matters even though the sum in (1) runs over all widths.

Indeed $m_x(w)\ge c_0\min(n,\delta w)$ for every eligible pair. For an upper bound fix $\alpha$ and $\nu>0$. At the reductions constructed above we have $m_x(w)\le\min(n,(\delta_\alpha+\nu)w+C_{\alpha,\nu})$ for all widths by subadditivity and convergence of $m_\alpha(w)/w$. For any constant $a>0$,

~~~math
   \lim_n s_n^2\sum_{w\ge1}\min(n,aw)(1-s_n)^{w-1}
               =\int_0^\infty\min(t,ay)e^{-y}\,dy
               =a(1-e^{-t/a}).
~~~

This is a Riemann sum at $y=s_n w$ with uniformly exponentially small tails. The bounded additive term costs at most $s_n C_{\alpha,\nu}$. Take the infimum over $\alpha$ and let $\nu$ tend to zero.

## A zero or one test for the order of the limits

Fix $0<\kappa<c_0$ and put $k=\lfloor\kappa n\rfloor$. At every eligible input there are at least $k$ increases of the dimension by the [full orbit bound](linear-additive-dimension-on-every-multiplicative-subgroup.md), taking $c_0$ smaller if necessary. Let $T_j(x)$ be the first width with $m_x(w)=j$. For $n$ large compared with $t$ define

~~~math
            J_n(t)=\min_{p,x}\frac1k
                         \sum_{j=1}^k (1-t/n)^{T_j(x)-1}.
~~~

This is the normalized Abel sum of just the first $k$ increases. At every fixed $n$ with $k\ge1$, its limit as $t\downarrow0$ is one. In the opposite order,

~~~math
 \boxed{\displaystyle
 \lim_{t\downarrow0}\liminf_{n\to\infty}J_n(t)
  =\lim_{t\downarrow0}\limsup_{n\to\infty}J_n(t)
  =\begin{cases}1&\delta>0,\\0&\delta=0.\end{cases}}                    \tag{8}
~~~

If $\delta>0$, at width $\lceil n/\delta\rceil$ the lower bound used in (7) gives dimension at least $c_0 n$. Thus the inner lower limit is at least $e^{-t/\delta}$. If $\delta=0$, then $`J_n(t)\le n A_n^*(t/n)/(kt)\to0`$ by (7) for every fixed $t>0$. In this case at each bit length one can choose a single multiplier with $m_x(\lfloor Cn\rfloor)=o(n)$ simultaneously for every fixed $C>0$. Take a minimizer at $s=1/n$ in (1) and use the tail from $\lfloor Cn\rfloor$ onward as in (5).

Unconditionally the [ordinary selection theorem](linear-additive-dimension-in-an-ordinary-power-window.md) puts $T_k(x)$ within $O(n(\ln n/\ln\ln n)^3)$ if $\kappa$ is sufficiently small. Hence $J_n(t_n)\to1$ whenever $t_n(\ln n/\ln\ln n)^3\to0$. The open point is retaining any positive upper limit at **one fixed** $t>0$.
