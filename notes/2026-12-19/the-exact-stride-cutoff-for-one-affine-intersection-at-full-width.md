# The exact stride cutoff for one affine intersection at full width

We give a test using **one translate of one dilate** of an ordinary binary sumset. It uses the whole bit length up to a final incomplete group. The log size of the sumset per selected site is restricted to a fixed interval bounded away from zero. The test has a sharp cutoff in the stride, including the boundary case. For prime strides above the cutoff, all the residue classes at once are almost independent.

## The finite test

Fix any real $0<\eta\le 10^{-30}$. Take a prime $p$, put $n=\lceil\log_2 p\rceil$ and choose $x$ of order at least $n$ modulo $p$. Take integers $2\le k\le n$ and $0<j<k$. Set

~~~math
 \begin{aligned}
     m&=\lfloor n/k\rfloor,\quad y=x^k,\quad
       B=\left\{\sum_{i=0}^{m-1}\epsilon_i y^i:\epsilon_i\in\{0,1\}\right\},
     \quad \rho=\frac{\ln |B|}{m},
     \\ U_j&=\max_z | B\cap(z+x^j\cdot B)|,\qquad
     \ell=\frac{k}{\gcd(k,j)} .
 \end{aligned}
~~~

The dot means scalar multiplication. The maximum is over the additive group of residues. Keep only inputs with

~~~math
                         \eta/3\le\rho\le\eta .                       \tag{1}
~~~

Let $R(k,j)$ be the supremum of $\ln U_j/\ln|B|$ over these inputs, with empty supremum zero. Write $h$ for the infimum of log Mahler measures of nontorsion algebraic units.

**Theorem 1.** For every $k,j$ as above,

~~~math
 \boxed{\begin{aligned}
      \ell h<\eta  &\quad\Longrightarrow\quad R(k,j)=1,
      \\ \ell h\ge\eta&\quad\Longrightarrow\quad
           R(k,j)\le 2\exp\left(-\frac{\ln(1/\eta)}{100\eta}\right).
 \end{aligned}}                                                       \tag{2}
~~~

The first conclusion persists if any finite set of primes is omitted. The second holds pointwise at **every** prime. In particular the threshold $1/2$ can be used throughout.

For $j=1$ the cutoff uses $k$ itself. Compared with the [two affine maps on a short prefix](independent-shifts-in-a-direct-sum-inside-the-binary-support.md#a-test-using-only-two-affine-maps), the test no longer needs a doubling map or a logarithmic shortening of the word. The rate restriction is essential to the proof. We show below why it can be imposed even when considering units with measure arbitrarily close to one.

### The generating function

Let $a_k$ be one if some permitted input at stride $k$ satisfies $U_1^2>|B|$, and zero otherwise. Put $G(z)=\sum_{k\ge2}a_k z^k$. The exact alternatives are

~~~math
  G(z)=
  \begin{cases}
    z^2/(1-z) & h=0,
    \\ \displaystyle\sum_{2\le k<\eta/h}z^k & h>0 .
  \end{cases}                                                         \tag{3}
~~~

The coefficients form an initial interval of ones followed by zeros, allowing either interval to be empty. With $0<z<1$ the Abel mean $(1-z)G(z)$ tends to one or zero respectively. The same limits hold for the arithmetic means of the coefficients. The inverse implication here is elementary because of the initial interval property. Each input is finite, but deciding that no input works at a fixed stride still quantifies over all primes.

By the [ordinary comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths), uniform exponential growth of the binary sums is equivalent to finding **one zero coefficient** in (3). Such a zero gives $h\ge\eta/k$. Proving that a zero exists remains open.

## A simultaneous bound for sums on several residue classes

Write $H_D$ for the least log Mahler measure among nontorsion units of degree at most $D$, using infinity if there are none. For this part it suffices that $0<\rho\le10^{-30}$, without a lower cutoff. Use

~~~math
       t=\frac{\ln(1/\rho)}{100\rho},\qquad
       D_0=\left\lfloor\frac{4m\rho}{\ln(1/\rho)}\right\rfloor .
~~~

**Theorem 2.** There are a nontorsion algebraic unit $\alpha$ reducing to $x$ and a field $L=\mathbb Q(\alpha^k)$ of degree $d\le D_0$ such that

~~~math
         H(\alpha^k)+\frac{d}{4m}\ln(1/\rho)\le\rho ,
          \qquad H(v)=\ln M(v).                                     \tag{4}
~~~

For **every** nonempty $`I\subseteq\{0,\ldots,k-1\}`$ on which the $\alpha^i$ are linearly independent over $L$, each fiber of

~~~math
             B^I\longrightarrow \mathbb F_p,\qquad
             (b_i)\longmapsto \sum_{i\in I}x^i b_i
~~~

has size at most

~~~math
                               |B|^{|I| e^{-t}} .                     \tag{5}
~~~

The same holds with an arbitrary sign at each index. In particular

~~~math
       \ell H_{D_0}\ge\rho
              \quad\Longrightarrow\quad U_j\le |B|^{2e^{-t}}.          \tag{6}
~~~

Indeed if $\alpha^j\in L$ then $\alpha^{\gcd(k,j)}\in L$ by Bézout. This element generates $L$ since its $`\ell`$th power is $\alpha^k$. Its log measure equals $H(\alpha^k)/\ell$ by counting the conjugates, contradicting (4). Otherwise (5) for $0,j$ and signs $+,-$ gives (6). This proves the upper half of (2).

### All classes for prime strides

For $a=[\mathbb Q(\alpha):L]$ and $g=\gcd(a,k)$ one has

~~~math
                   (k/g)H_{D_0}<\rho .                               \tag{7}
~~~

To see this, the norm $v=N_{\mathbb Q(\alpha)/L}(\alpha)$ satisfies $v^k=(\alpha^k)^a$. Choose integers $c,e$ with $ca+ek=g$. Then $w=v^c(\alpha^k)^e$ is a unit in $L$ with $w^k=(\alpha^k)^g$. Its absolute logarithmic height is $g/k$ times that of $\alpha^k$, and its degree is at most $d$. Thus $H(w)\le (g/k)H(\alpha^k)$, giving (7).

The first $a$ classes are linearly independent over $L$. If $k$ is prime and $kH_{D_0}\ge\rho$, then (7) forces $a=k$, since $a\le k$. In this case, with $A$ the ordinary binary support on all $km$ positions,

~~~math
                  (1-e^{-t})k\ln |B|\le\ln |A|\le k\ln |B|.            \tag{8}
~~~

In fact every output has the bound (5) on its number of representations by class sums. For composite $k$ the same conclusion holds if the least prime divisor of $k$ times $H_{D_0}$ is at least $\rho$, by (7).

## From a single small class to the whole word

For the integer kernel of evaluation at a residue $z$ in width $w$, denote by $M(z,w,v)$ a greatest-rank minimizing lattice for the cost

~~~math
                   (w-\mathop{\mathrm{rank}} M)v+\ln\det M,
~~~

where the determinant is Euclidean covolume in the span. We use the [variational projection bounds](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-projection-at-a-small-fixed-threshold). A rank-$`r`$ orthogonal quotient of the minimizer by a primitive sublattice has determinant at most $e^{vr}$. Every rank-$`r`$ sublattice of the kernel projected off the minimizer has determinant at least $e^{vr}$, strictly greater for positive rank. These follow by comparison with the sublattice or with the extension given by lifting projected vectors. Consequently an isometric copy of a minimizer in a new kernel lies in the new minimizer at any equal or higher threshold. A nonzero projection would contract an orthogonal quotient, contradicting the bounds. The new minimizer is primitive in its kernel.

### The small threshold in one class

Take $N=M(y,m,\sigma)$ with $\sigma=150\rho$, of codimension $D$. The [degree and measure estimate (6)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#a-simultaneous-degree-and-measure-bound) applies with width $m$. Indeed $`\mathop{\mathrm{ord}}_p(y)\ge n/k\ge m`$. The proof only needs $e^{(2m-2)\sigma}<p$ for saturation and the distinctness of these sites for the cycle estimate. Both still hold when the actual bit length is larger. The zero minimizer at width $\lfloor m/2\rfloor$ would give $\rho\ge\sigma/144$, impossible. Here $m$ is large since $m\rho\ge\ln2$.

Thus $N$ is nonzero and its primitive gcd $F$ has unit end coefficients. Writing $H_F=\ln M(F)$ for its log Mahler measure, the full gcd version of the estimate gives $H_F<\sigma$ and

~~~math
   m\rho\ge mH_F+D\left(\tfrac12\ln(1/\rho)
                         -\ln(400\cdot4080\sqrt{150})-H_F\right)
             \ge mH_F+\tfrac D4\ln(1/\rho).                           \tag{9}
~~~

The last step uses $400\cdot4080\sqrt{150}\exp(\sigma)<10^{7.5}$. In particular $D\le D_0$. Every irreducible factor of $F$ vanishing at $y$ is nontorsion by the same cycle estimate. Explicitly a cyclotomic factor would have index prime to $p$ since its degree is below $m\le n$. Its index would then be the order of $y$. Padding the rows to that order would give log determinant per rank greater than $(\ln2)/3$ by the [full-cycle bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle). The trial zero lattice gives at most $\sigma$.

### A much higher threshold on all classes

Put $b=km$. The lattice $M=M(x,b,t)$ contains all $k$ disjoint copies

~~~math
                  X^i V(X^k),\quad V\in N,\quad 0\le i\lt k .
~~~

Their direct sum has codimension $kD$ and log determinant at most $km\sigma$. Its cost at the high threshold is at most

~~~math
           kDt+km\sigma\le b(4/100+\sigma)< b/20 .                    \tag{10}
~~~

At doubled width two disjoint copies of this trial give cost less than $b/10<\ln p$. Thus $M(x,2b,t)$ is saturated in the ambient integer lattice. Indeed the index in its saturation divides $p$ by primitivity in the kernel, and is at most its determinant. All shifts of $M$ fitting in width $2b$ are in this lattice.

Consequently the primitive gcd of $M$ vanishes at $x$. For clarity, divide its rows by their gcd and choose a divided row of largest degree $s$. The other divided rows generate the unit ideal modulo this one, so their shifts by powers below $s$ span the quotient over the rationals. Subtracting multiples of the chosen row recovers the constant polynomial one, using shifts by at most $b$ throughout. The constant-row case is immediate. Multiplication back and saturation give the assertion.

Take an irreducible factor vanishing at $x$ and let $\alpha$ be a root. It reduces to $x$ by evaluation. Since every $V(X^k)$ for $V\in N$ vanishes at $\alpha$, the minimal polynomial of $\alpha^k$ divides $F$ and vanishes at $y$. In particular $\alpha^k$ and $\alpha$ are nontorsion units. Also $d\le\deg F\le D$, and (9) proves (4).

### Counting the exceptions to exact lifting

Let $P$ be orthogonal projection off the real span of $M$ and $\Lambda$ the full modular kernel in width $b$. Fix one binary word for each member of $B$. In a fiber of the signed map in (5), represent each tuple by these words put on their respective positions, with the given signs. Subtract one fixed representative of the fiber. The differences are in $\Lambda$, supported on $s=m|I|$ positions and of norm at most $\sqrt s$.

**Distinct tuples have distinct projected differences.** Equality after projection would give a difference in the rational span of $M$, so its value at $\alpha$ would vanish. By linear independence over $L$, each individual word difference would vanish at $\alpha^k$. Reduction gives equality in every coordinate of the tuple.

Intersect $P\Lambda$ with the projection of the coordinate space on the $s$ positions. This lattice has rank at most $s$, and every rank-$`r`$ sublattice has determinant at least $e^{tr}$ by optimality. After scaling by $e^{-t}$, the [stable Gaussian estimate (9)](../2026-12-18/a-pointwise-spectral-count-from-one-shift-determinant-at-the-original-multiplier.md#a-gaussian-estimate-using-the-intermediate-codimension) gives, at parameter $u=(4\mathrm e t)^{-1/2}$,

~~~math
    \sum_v \exp(-\pi\|v\|^2/u^2)\le (1-e^{-2t})^{-s},
~~~

where $v$ runs over the scaled lattice. All the points we need have squared norm at most $s e^{-2t}$. The log of their number is at most

~~~math
     s\left(4\pi\mathrm e t e^{-2t}-\ln(1-e^{-2t})\right)
                  \le 40s t e^{-2t}\le s\rho e^{-t}.
~~~

This is (5). Restricting the rank of the projected lattice to the active sites keeps the estimate uniform even for two classes at an arbitrarily large stride.

## Filling the fixed interval at every stride below the cutoff

Assume $\ell h<\eta$. Choose a nontorsion unit $\beta$ of least degree among those with $\ell H(\beta)<\eta$. Every positive power of $\beta$ generates the same field. Otherwise the norm down to the field of that power is a nontorsion unit of smaller degree and log measure at most $H(\beta)$. Indeed its corresponding power is a positive power of $\beta$, and grouping conjugates in the norm can only decrease log measure.

Write $g=\gcd(k,j)$. Put

~~~math
       A=\left\lceil \frac{\eta}{2\ell H(\beta)}\right\rceil,
       \qquad \theta=A\ell H(\beta),\qquad
       \alpha^g=\beta^A .
~~~

Then $\eta/2\le\theta<\eta$. If the ceiling is one this uses the original strict inequality. Otherwise the increment is less than $\eta/2$. The chosen root $\alpha$ is a unit. Both $\alpha^k=\beta^{A\ell}$ and $\alpha^j=\beta^{Aj/g}$ lie in $\mathbb Q(\beta)$, with the former generating that field and having log measure $\theta$.

There are arbitrarily large primes at which $\alpha$ reduces to a scalar $x$. Indeed if the primes admitting a root of its monic minimal polynomial were finite, evaluating at multiples of their product would give integers of arbitrarily large magnitude congruent to the unit constant term at all of them. At any such prime of sufficiently large bit length $n$, the reduction of $\beta^A=\alpha^g$ has order at least $n$. For $0<i<n$ the absolute norm of $(\beta^A)^i-1$ in $\mathbb Q(\beta)$ is nonzero and at most $2^{\deg\beta} e^{n\theta/\ell}<p$. Reduction here only uses the ring generated by $\beta^A$. Hence $x$ also has order at least $n$.

The same norm argument preserves all binary equalities at $\alpha^k$ in width $m$. A nonzero difference has absolute norm at most $m^{\deg\beta}e^{m\theta}<p$ eventually. By the [binary support bound](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) and the [embedding count](independent-shifts-in-a-direct-sum-inside-the-binary-support.md#a-common-set-for-every-mask),

~~~math
        m\theta\le \ln|B|\le m\theta+O(\ln(2m)),\qquad
        \ln|B-x^j\cdot B|\le m\theta+O(\ln(2m)).
~~~

The constants may depend on the fixed unit and indices. For the second upper bound work in $\mathbb Q(\beta)$ and use the fixed coefficient set $`\{0,1,-\alpha^j,1-\alpha^j\}`$ at each site. After scaling at each embedding as in the cited count, the coordinate bounds are $O(m)$ and the norm separates distinct readings. Reduction can only decrease cardinality.

Thus (1) holds eventually. Every ordered pair in $B^2$ contributes to exactly one translate in the definition of $U_j$, and within one translate the first point determines the pair. Therefore

~~~math
      \ln U_j\ge 2\ln |B|-\ln |B-x^j\cdot B|
                     \ge m\theta-O(\ln(2m)).
~~~

This proves the first line of (2). For $j=1$ we can also take the entire support on $km$ positions. Here $g=1$ and $H(\alpha)=\theta/k$, so its log size is at most $m\theta+O(\ln(2m))$. It contains $B$, whence the ratio of the two log sizes tends to one. In particular when $kh<\eta$ the factor $k$ in (8) can disappear completely in the limit.

The normalization by the integer $A$ is what puts the construction in a **fixed** interval of rates. An estimate restricted to inputs with $\rho$ tending to zero would miss this family.
