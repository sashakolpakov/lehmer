# Three collision counts and the angle of the first zero

## A test in a single prime cycle

Let $p$ run through odd primes, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$ have order at least $n$. For a finite set $I$ of nonnegative integers let $C_I$ be the probability that two independent uniform subsets of $I$ give equal sums of $x^i$ modulo $p$. Put

~~~math
      B(j)=-\ln C_{[0,j)},\qquad a=B(n)/n,\qquad
      f(n)=\left(\frac{\ln\ln n}{\ln n}\right)^3 .
~~~

Use integer sites in all intervals. Assume

~~~math
 \boxed{\begin{gathered}
    \limsup a/f(n)<9/2,\qquad m=o(n),
    \\ B(m)=2B(n)-B(2n)+o(B(n)),\qquad
    \liminf B(m)/B(n)>0
 \end{gathered}}                                                     \tag{1}
~~~

for some positive integer widths $m$. All three counts use the same multiplier in the same group.

Let $F=[0,n)$. Call $s\in[1,n]$ a splitting modulus if every equality between two binary sums on $F$ remains an equality when both sums are restricted to each residue class modulo $s$. Equivalently

~~~math
             C_F=\prod_{j=0}^{s-1} C_{F\cap(j+s\mathbb Z)} .           \tag{2}
~~~

Indeed equality in every class implies total equality and the class events are independent. Let $s$ now denote the **largest** splitting modulus. Form the polynomial for positive integer $b$

~~~math
       Z_b(w)=\sum_{k=0}^n L_k(b)(w-1)^k,\qquad
                L_k(b)=\sum_{U\subseteq F,\ |U|=k} C_U^b .
~~~

For $ba\to c\in(0,\infty)$ write $r=1-e^{-c}$. Call $\xi\in(0,r)$ an interior size. The [upper bound (1)](the-intermediate-coefficients-and-the-first-zero-at-the-crossing.md#one-test-for-all-intermediate-sizes) at $k/n\to\xi$ is

~~~math
                \frac1n\ln L_k(b)\le -\xi\ln(e^c-1)+o(1).            \tag{3}
~~~

**Theorem.** On any sequence satisfying (1) with $s$ fixed, put $b_0=\lceil(\ln2)/a\rceil$. A single test gives the following implications.

* If $\ln L_{\lfloor n/(4s)\rfloor}(b_0)=o(n)$, equality in (3) holds to $o(1)$ at every interior size for every limiting $c$.
* If $\limsup n^{-1}\ln L_{\lfloor n/(4s)\rfloor}(b_0)<0$, then for each $c$ the only interior sizes attaining equality are $\xi=rj/s$ for $1\le j<s$. There is a uniform strict loss on compact subsets of the interior avoiding these points. For every $ba\to c$,

~~~math
           \boxed{\displaystyle
              n\min_{Z_b(w)=0}|\arg w|\longrightarrow s\pi .}        \tag{4}
~~~

In the second case some zeros with the asymptotic angle in (4) have log modulus tending to $c$. If $s\to\infty$, equality in (3) always holds at every interior size. The statements apply on subsequences, so oscillation of the test statistic does not require a choice of limit on the original sequence.

When $s=1$, the test uses $k=\lfloor n/4\rfloor$. In this case (1) alone also implies that every $U\subseteq F$ satisfying $-\ln C_U\le a|U|+o(na)$ has

~~~math
  \sup_{\theta\in\mathbb R}\frac1n
       \left|\sum_{j\in F}(\mathbf1_U(j)-|U|/n)e^{2\pi\mathrm i j\theta}\right|
       =o(1),\qquad
  \|\mathbf1_U-|U|/n\|_{U^l(\mathbb Z/n\mathbb Z)}=o(1)
                         \quad(l\ge2\text{ fixed}).                  \tag{5}
~~~

The Gowers norm uses probability measure. These results do not show that any sequence satisfying (1) exists, or force either outcome of the test.

## Recovering the entire interval profile

By the [first-slope comparison (2)–(3)](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count) and the [lift (2)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word), we can work at a nontorsion algebraic unit $\alpha$ reducing to $x$. Its degree $d$ and log Mahler measure $H$ satisfy $d\ll n a^{5/4}$ and $H=O(a)$. In particular $d\ln(2n)=o(n)$ by (1). Every binary equality through width $2n$ lifts, since a nonzero difference at the unit has absolute norm at most $(2n)^d\exp(2nH)<p$ eventually.

Let $t$ be the least log covolume per rank among nonzero sublattices of the integer relations on $F$ at $\alpha$. Write $G$ for the primitive gcd with positive leading coefficient of the rows of the greatest-rank minimizing lattice. We have $t\sim a$ and $H\le\ln M(G)<t$ by the [interval theorem](the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem). Every nontorsion unit of degree at most $n$ has log measure at least $(9/4-o(1))f(n)$ by the [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and eventual monotonicity of $f$. Bounded degrees cause no exception by finiteness at bounded measure. Consequently $H\asymp t$ and $\ln M(G)=H$, since even two nontorsion factors counted with multiplicities would exceed the upper bound on $t$.

For a width $j$ let $K(j)$ denote the minimum of log covolume plus $\sqrt H$ times codimension over the relation sublattices, including the zero lattice. Write $R(j)=K(j)-jH$ and $Y=n(t-H)$. At any $j\le 2n$ with $B(j)=O(na)$ and $B(j)/j=o(\sqrt H)$ the first-slope comparison gives

~~~math
                         K(j)=B(j)+o(na).                              \tag{6}
~~~

The [width bounds (2)](controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials) give $\deg G=o(nt)$ and $E_G(2n)\le Y+o(nt)$, where $E_G(v)$ is the log volume of the first $v$ shifts minus $vH$. The fitting multiples of $G$ at $2n$ therefore have log covolume at most $2nH+Y+o(nt)$. By the projection entropy upper bound used in the first-slope comparison,

~~~math
               B(2n)\le B(n)+nH+o(na).
~~~

Thus (1) gives $B(m)\ge Y-o(na)$. To apply (6) enlarge $m$ to $m'=\lceil\max(m,na^{1/4})\rceil=o(n)$. Then $B(m)\le B(m')\le B(n)$ by monotonicity under convolution, and $B(m')/m'=O(a^{3/4})=o(\sqrt H)$.

By [monotonicity of the excess](all-frequencies-at-the-finite-width-crossing.md#a-common-cost-for-all-macroscopic-intervals), for each fixed $0<\delta\le1$ we now have

~~~math
      Y-o(na)\le B(m)\le R(m')+o(na)
           \le R(\lfloor\delta n\rfloor)+o(na)\le Y+o(na).
~~~

Here $R(n)=Y+o(na)$ follows from (6). Thus $Y\sim B(m)\gg na$ and

~~~math
  B(\lfloor\delta n\rfloor)=\delta n H+Y+o(na)
                           \qquad(0<\delta\le1).                      \tag{7}
~~~

In particular $H$ itself is recovered up to $o(a)$ as $(B(2n)-B(n))/n$.

## Removing exactly the independent residue classes

First, if $s\to\infty$ no lift is needed for the coefficient assertion. Condition (2) implies additivity of $-\ln C$ over every union of classes, since an equality on that union extends to one on $F$ by zeros. The cost of any one class is at most $\lceil n/s\rceil\ln2$ and the class costs differ by at most $\ln2$, by conditioning the final bits to agree. More directly, choose the $\lfloor us\rfloor$ least costly classes, for any fixed $0<u<1$. Their union $V$ has $|V|/n\to u$ since $s\ln2\le B(n)$ gives $s=o(n)$, and $-\ln C_V\le u B(n)$. For $k/n\to ru$ use

~~~math
                  L_k(b)\ge\binom{|V|}k C_V^b .
~~~

This follows by convolution monotonicity. Stirling's formula and $h_2(r)-c=-r\ln(e^c-1)$, with $h_2$ the binary entropy in nats, prove equality in (3).

Suppose now $s$ is fixed. Factor the minimal polynomial of $\alpha$ in the form $P(T)=P_0(T^l)$ for the largest possible integer $l$. This $l$ is a splitting modulus. Indeed $\beta=\alpha^l$ has minimal polynomial $P_0$, so $1,\alpha,\ldots,\alpha^{l-1}$ are independent over $\mathbb Q(\beta)$, and the binary equalities lift. Pass to a subsequence with $l\le s$ constant. We have $\ln M(\beta)=H$. Each chain of powers in one residue class is a nonzero multiple of a list of consecutive powers of $\beta$.

Use $B_\beta$ for the collision cost at $\beta$. By splitting and changing a bounded number of sites at cost at most $\ln2$ each, for $N=\lfloor n/l\rfloor$ or $\lceil n/l\rceil$ equation (7) gives

~~~math
           B_\beta(\lfloor\delta N\rfloor)
                =\delta NH+Y/l+o(Na) \qquad (0<\delta\le1).
~~~

Here $Na\to\infty$ by the degree bound. In particular the first slope $t_N$ at width $N$ satisfies $t_N\sim a$. By (6) applied at $\beta$, the assumptions [on the interval costs (1)](all-frequencies-at-the-finite-width-crossing.md#uniformity-of-the-sets-attaining-the-first-slope) hold there with $Y_N=N(t_N-H)\sim Y/l$.

### Powers of the shorter list

For a prime $q$ put $e=[\mathbb Q(\beta):\mathbb Q(\beta^q)]$. If $e=q$, the minimal polynomial $P_0$ would be a polynomial in $T^q$, by degree. If $1<e<q$, let $z$ be the relative norm of $\beta$ down to $\mathbb Q(\beta^q)$. Then $z^q=(\beta^q)^e$. Choose integers $u,v$ with $ue+vq=1$. The unit $\gamma=z^u(\beta^q)^v$ generates $\mathbb Q(\beta^q)$ since $\gamma^q=\beta^q$. Its log measure is $H/e$ by the degree formula for powering, contradicting the degree bound. Thus $\beta\mapsto\beta^q$ preserves degree for each prime $q$.

For any $j\ge2$ choose a prime $q\mid j$. In a fiber of the $`j`$th power on conjugates of $\beta$ the complex roots occupy positions among $j$ equally spaced points. Their residues modulo $j/q$ are distinct since two in the same residue would have equal $`q`$th powers. Hence the fiber size is at most $j/2$, and

~~~math
                          \ln M(\beta^j)\ge2H.                       \tag{8}
~~~

Here and below the measure of a unit means the measure of its minimal polynomial. Negative powers have the same measure as the corresponding positive powers.

We can therefore use the [Fourier and Gowers proof](all-frequencies-at-the-finite-width-crossing.md#the-polynomial-at-the-finite-width) on each chain, with the following two details concerning degree. Choose a prime denominator in the rational approximation in (7) of that proof, so the row construction uses a degree-preserving power. For the collinear polynomial the log measure is $\ln M(\beta^j)$ for a nonzero integer $j$. In that proof the upper bound is $(1+o(1))t'$ where $t'\le t_N/(1-\delta_0)$. By (1) and $2H\ge(9/2-o(1))f(n)$ we can take the fixed $\delta_0>0$ small enough that this upper bound is strictly below $2H$. Thus (8) gives $|j|=1$ directly. The line projection for $|j|=1$ and all other steps are unchanged. This proves (5) on each chain, using its own length and collision rate. It also gives the Fourier conclusion for every tight set in the [coefficient theorem](the-intermediate-coefficients-and-the-first-zero-at-the-crossing.md#one-test-for-all-intermediate-sizes), since its threshold $\sqrt{t_N}$ is at least $\sqrt H$.

If $s>l$, splitting by $s$ on the full word would split each chain by $h=s/\gcd(s,l)\ge2$. Even a varying $h$ is impossible. Indeed $h\ge N$ would force all binary words on the chain to be distinct. For $h<N$ take the union of residues $i$ with $0\le i/h\le1/6$ on the chain. Its cost and the cost of its complement sum to $B_\beta(N)$. Both are at least $(1-o(1))t_N$ times their respective sizes by the [scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) at threshold $\sqrt{t_N}$ and the first-slope bound on every subset by padding. Thus each meets the collision hypothesis for (5).

For bounded $h$ the selected union has a normalized centered Fourier coefficient bounded away from zero at $1/h$ by summing complete periods. If $h\to\infty$ with $h=o(N)$ the same is true, since the selected sites have density at least $1/6-o(1)$ and each contributes real part at least $1/2$ before centering. Finally if $h/N$ tends to a positive limit, the selected union contains an initial interval of positive relative length and omits the following interval of positive relative length. This contradicts [interval balance (5)](all-frequencies-at-the-finite-width-crossing.md#a-common-cost-for-all-macroscopic-intervals) for tight sets. Hence $l=s$ eventually. This also proves (5) as stated when $s=1$.

## The product of the chain polynomials

For fixed $s$ write $N=\lfloor n/s\rfloor$ and $j=n-sN$. Denote the corresponding polynomials on the first $M$ powers of $\beta$ by $Z_{b,M}$. Splitting on every subset gives

~~~math
                 Z_b=Z_{b,N}^{\,s-j} Z_{b,N+1}^{\,j}.                \tag{9}
~~~

The two lengths have the same asymptotic alternatives in the [coefficient theorem](the-intermediate-coefficients-and-the-first-zero-at-the-crossing.md#one-test-for-all-intermediate-sizes). For example, the coefficient of degree $k$ in $w-1$ at length $N+1$ is at least the corresponding one at length $N$ and at most the sum of those at $k$ and $k-1$ at length $N$, by discarding the last site. Thus attainment at an interior size at one length implies attainment on the other by the theorem, passing to subsequences if needed. The limiting parameter $c$ is the same at both lengths.

For the convolution of the coefficients weight each term of degree $k$ by $(e^c-1)^k$. At either chain length the normalized log weight has upper limit at most zero. For size tending to zero as a fraction of the chain use the binomial bound. For limiting fraction $z>r$ the upper limit is at most

~~~math
                 h_2(z)-c+z\ln(e^c-1)<0
~~~

by strict concavity with maximum zero at $r$. The endpoint $r$ always attains zero by testing the whole chain. Size zero has weight one.

If every interior size attains zero on a chain, divide $k$ as evenly as possible among the $s$ chains to attain (3) on the full list. In the strict chain case, the convolution has only polynomially many allocations. An allocation attaining zero to exponential order can use only limiting fractions $0$ and $r$, by compactness and the strict loss on compact interior intervals. This permits precisely the grid in the theorem. Each allowed point is attained by allocating $k$ as evenly as possible over the indicated number of chains and assigning zero elsewhere. Compactness gives uniform strict loss away from the grid. The test fraction $1/(4s)$ lies strictly between zero and the first grid point $1/(2s)$ at $c=\ln2$. On every subsequence we may pass further so that the chain test at one quarter attains zero or has a fixed loss. The two implications now follow. In the strict case (4) follows from (9) and the chain zero theorem.

### The real scaling limit in the strict case

One can track the effect of the longer chains more precisely. Let $u_N$ be the log radius at which the log derivative in log radius for $Z_{b,N}$ equals $N/2$. Then $u_N\to c$. Fix $j$ along a subsequence. After further extraction, for some $1/(1+e^c)\le\lambda\le e^c/(1+e^c)$ we have locally uniformly for complex $z$

~~~math
 \boxed{\displaystyle
   \frac{Z_b(\exp(u_N+z/n))}{Z_b(\exp u_N)}
       \longrightarrow
       \left(\frac{1+e^{z/s}}2\right)^{s-j}
                   (1-\lambda+\lambda e^{z/s})^j .}                 \tag{10}
~~~

Indeed in the [positive expansion in ordinary powers of the variable](the-intermediate-coefficients-and-the-first-zero-at-the-crossing.md#ordinary-probabilities-and-tight-sets), the tilted degree divided by the chain length has exponentially small mass on compact interior subintervals of $(0,1)$ at any log radius tending to $c$, by the [strict case proof](the-intermediate-coefficients-and-the-first-zero-at-the-crossing.md#the-first-zero-in-the-strict-case). At $u_N$ the short chain converges to equal endpoint masses, and after extraction the long one has limiting masses $1-\lambda,\lambda$. Bounded support gives local uniform convergence of the exponential moments. This proves the formula.

For positive $w\ge1$ the character expansion gives $1\le Z_{b,N+1}(w)/Z_{b,N}(w)\le w$, since the extra factor lies between one and $w$. Let the ratio at $e^{u_N}$ tend to $D$ after extraction. Evaluate the same inequality at $w=\exp(u_N+y/N)$ for any fixed real $y$. It gives

~~~math
            1\le 2D\frac{1-\lambda+\lambda e^y}{1+e^y}\le e^c .
~~~

Sending $y$ to both infinities gives the bounds on $\lambda$. The bounds allow different radial centers on the scale of the first zero.

## Range of the hypothesis

At a hypothetical sequence of [strict records attaining the degree lower bound](all-frequencies-at-the-finite-width-crossing.md#application-at-the-lower-degree-bound), choose $n=\lceil A d\ln d/H\rceil$ for any fixed $A>1/2$. At any reduction of the required order at an $n$-bit prime, (1) holds with $s=1$. Indeed the [interval estimate (1)](the-binary-generating-function-at-the-lower-degree-bound.md#a-finite-correction-at-every-fixed-fraction-of-the-width) and first-slope comparison give $B(\lfloor\delta n\rfloor)=\delta nH+(d\ln d)/2+o(d\ln d)$ at every fixed $\delta>0$. The norm estimate used above preserves equalities for $\delta\le 2$. Let $\delta$ decrease to zero sufficiently slowly to obtain $m$. The limiting ratio $a/f(n)$ is $(9/4)(1+1/(2A))<9/2$. Every power at a strict degree record preserves degree, so the chain argument gives $s=1$.

A general sequence with $a\to0$ need not be known to meet (1). The angle computation is conditional on a strict coefficient loss in the specified regime. It does not establish a positive absolute lower bound on $a$.
