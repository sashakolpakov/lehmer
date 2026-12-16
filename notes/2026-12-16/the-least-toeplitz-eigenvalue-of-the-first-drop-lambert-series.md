# The least Toeplitz eigenvalue of the first-drop Lambert series

Let $G_n$ be the minimum of $2^{\deg P}\|P^{[n]}\|_1$ over minimal polynomials of nontorsion units, where the roots of $P^{[n]}$ are the $n$th powers, counted with multiplicity. Write $c_m=(G_{64m^6}/1024)\bmod2$, $S=\{m:c_m=1\}$, and let $a_j=\sum_{m\mid j}m c_m$ be the positive Fourier coefficients of the Lambert series. For $N\ge1$ take the real symmetric $N$ by $N$ matrix $B_N$ with diagonal zero and $(i,j)$ entry $a_{|i-j|}$ off the diagonal. Define $C_N=-\lambda_{\min}(B_N)$.

At the degree-ten benchmark the Lambert series with its constant restored is the weight-two Eisenstein series $(31E_2(31z)-E_2(z))/24$. In this case

~~~math
                 \frac{C_N}{N^2}=\frac{10}{31}+O(1/\log(2N)).
~~~

After a first drop, $C_N$ stabilizes at exactly $A=\sum_{m\in S}m$. The **first** matrix size where it equals $A$ is $1+\sum_{m\in S}\varphi(m)$. If $M$ is the first missing index prime to 31 and $b=(17/6)^{1/6}$, then for $N\ge2bM$ there is already a quantitative estimate

~~~math
                      0\le A-C_N\ll M^3/N .
~~~

In particular the benchmark asymptotic and the finite alternative separate at a scale proportional to $M$. At every $N\le M$, the matrices agree exactly. Fix any $t>b\sqrt{3/2}$. For all sufficiently large $M$ and every $N\ge tM$, the actual $C_N/N^2$ lies below $10/31$ by a positive constant depending only on $t$. Thus a lower limit $10/31$ along an unbounded subsequence for the unrestricted minima would exclude a first drop. Even unboundedness of the unnormalized $C_N$ suffices. These conclusions use that $S$ is closed under divisors, agrees below $M$ with the integers prime to 31 and is contained in $[1,bM)$ after a drop. [Score divisibility and the modular benchmark](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Transition interval](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

## A single linear test of the Fourier coefficients

No eigensolver is needed to attain the asymptotic constant. For $N\ge2$, use

~~~math
 J_N=-\frac{2}{N^3}\sum_{k=1}^{N-1}a_k
       \left[(N-k)\cos(\pi k/N)-\frac{\sin(\pi k/N)}{\sin(\pi/N)}\right].
~~~

At the benchmark $J_N=10/31+O(\log N/N)$. After a drop $0\le A-N^2J_N\ll M^3/N$. In particular the same separation at $tM$ holds for this linear test, and growth of $N^2J_N$ along any unbounded subsequence is sufficient to exclude a drop.

Indeed $J_N$ is the negative Rayleigh quotient of $B_N/N^2$ at the unit vector $v_i=\sqrt{2/N}\cos(\pi(i+1/2)/N)$, $0\le i<N$. The displayed kernel follows from summing $v_i v_{i+k}$ using the product-to-sum identity. At the benchmark divisor summation gives $\sum_{k\le x}a_k=Cx^2/2+O(x\log(2x))$ with $C=(30/31)\zeta(2)$: sum $\sum_{m\le x/l,\ 31\nmid m}m=(30/31)(x/l)^2/2+O(x/l)$ over $l\le x$. The kernel in brackets divided by $N$ differs uniformly by $O(N^{-2})$ from $g(k/N)$ with $g(s)=(1-s)\cos(\pi s)-\sin(\pi s)/\pi$. Partial summation against this smooth function gives $J_N=-2C\int_0^1sg(s)\,ds+O(\log N/N)$. The cosine term integrates to zero by reflection, and $\int_0^1s\sin(\pi s)\,ds=1/\pi$. This proves the claimed constant.

In the finite branch the measure below gives $A-N^2J_N=\int|\sum_j v_j e^{2\pi i j x}|^2\,d\mu(x)$. The vector has zero sum. At a nonzero angle $x$ summation by parts, using the endpoint values and the monotonicity of the cosine weights, bounds the squared sum by $O(1/(N\|x\|^2))$, with $\|x\|$ the distance to the nearest integer. Each order-$m$ grid therefore contributes $O(m^2/N)$. This proves the estimate at every $N\ge2$.

## Finite support and rational poles

Give each grid $\{j/m:0\le j<m\}$ unit mass at each point of the circle, summing these measures over $m\in S$. When $S$ is finite the resulting positive measure $\mu$ has total mass $A$ and Fourier coefficient $a_{|k|}$ at every nonzero integer $k$, by summing a geometric progression. At a rational angle of denominator $h$, its mass counts the multiples of $h$ in $S$. Equivalently this mass is the limit of $v L(e^{-v+2\pi i j/h})$ as $v\downarrow0$ for the Lambert series in the disk. Indeed each summand $m q^m/(1-q^m)$ contributes one precisely when $h\mid m$. Divisor closure shows that its atom count is $J=\sum_{h\in S}\varphi(h)$, including the point of denominator one.

Now $AI+B_N$ is the Gram matrix of $1,z,\ldots,z^{N-1}$ in $L^2(\mu)$. A polynomial of degree below $J$ cannot vanish at all $J$ atoms, and their product polynomial of degree $J$ does vanish there. Hence the matrix is positive definite through size $J$ and has least eigenvalue zero thereafter.

For the approach to that value, insert the normalized vector giving the Fejér kernel centered at angle $1/N$. Its Gram quotient is
$\int N^{-1}|\sum_{j=0}^{N-1}e^{2\pi i j(x-1/N)}|^2\,d\mu(x)$.
The atom at zero contributes zero. For a grid of order $m$, the other points contribute at most $O(m^2/N)$ if $N\ge2m$. Indeed their distances to $1/N$ modulo one are at least $\min(j,m-j)/(2m)$, and the squared geometric sum at a distance $r$ from zero is at most $1/\sin^2(\pi r)$. Summing over all the grids gives $A-C_N\ll M^3/N$. The scale comparison in the statement uses $A\le(15/31)b^2M^2+O(M)$ by summing integers prime to 31 up to $bM$.

## Computing the modular constant

For the benchmark write, for $k>0$,

~~~math
 \frac{a_k}{k}=\sum_{l\ge1}\frac{\mathbf1_{l\mid k}-\mathbf1_{31l\mid k}}{l}.
~~~

Truncating the sum to $l\le U$ changes $B_N/N^2$ by $O(1/U)$ in operator norm. Each row of the tail in absolute value is bounded by $2N^{-2}\sum_{l>U}\sum_{1\le j<N/l}j\ll1/U$. Choose $U=\lfloor\log N/16\rfloor$ for large $N$, and $Q=31\operatorname{lcm}(1,\ldots,U)$. Then $Q\ll N^{1/4}$. For example along dyadic arguments the quotient of the two consecutive least common multiples divides the central binomial coefficient: each prime power in $(k,2k]$ contributes at least one factor of its prime to $\binom{2k}{k}$, and a prime contributes at most one new power to the quotient. Rounding $U$ up to a dyadic integer gives $\log(Q/31)\le4U\log2$.

The truncated coefficient $g(r)=\sum_{l\le U}(\mathbf1_{l\mid r}-\mathbf1_{31l\mid r})/l$ depends only on the residue $r\bmod Q$ and is bounded by $1+\log U$. Consider the tensor product of two self-adjoint operators: the integral kernel $|s-t|$ on $[0,1]$ with Lebesgue measure, and convolution by $g$ on $\mathbb Z/Q\mathbb Z$ with normalized counting measure. Its spectral minimum differs from that of the truncated matrix divided by $N^2$ by $O((1+\log U)\sqrt{Q/N})$.

To verify this comparison, first delete the final fewer than $Q$ coordinates, padding with zeros, and set $N'=Q\lfloor N/Q\rfloor$. At most $2NQ$ entries of magnitude $O(N(1+\log U))$ change before scaling, so the Hilbert–Schmidt error has the asserted bound. Rescaling by $(N')^{-2}$ costs $O((1+\log U)Q/N)$ by the row bound. In the remaining indices write $i=Qh+r$. Identify each residue with a copy of the interval partition into $N'/Q$ equal cells labeled by $h$. In cells corresponding to indices $i,j$, the normalized distance $|i-j|/N'$ differs from $|s-t|$ by $O(Q/N')$. The integral operator with the resulting constant cell kernels is the scaled discrete matrix on the cell constants and zero on their orthogonal complement. The error is $O((1+\log U)Q/N')$ by the uniform kernel bound. Adding zeros leaves the negative spectral minimum unchanged.

At each character of order $h\mid Q$, the convolution eigenvalue, up to an error $O(1/U)$ uniform in $h$, is

~~~math
  \theta_h=\sum_{h\mid l}l^{-2}-\tfrac1{31}\sum_{h\mid31l}l^{-2}
   =\begin{cases}
       (30/31)\zeta(2)/h^2,&31\nmid h,\\
       -30\zeta(2)/h^2,&31\mid h .
     \end{cases}
~~~

The finite-grid character sum gives the sums up to $U$ exactly, since both $l$ and $31l$ divide $Q$ there. The remaining series have tails $O(1/U)$.

The interval kernel has least eigenvalue $-2/\pi^2$, attained by $\cos(\pi s)$, and has norm at most $1/2$ by the maximum row integral. To check the minimum, a negative eigenfunction satisfies $\lambda f''=2f$, $f'(0)=-f'(1)$ and $f(0)+f(1)=f'(1)$, by differentiating the kernel. Reflection about $1/2$ commutes with it. In the antisymmetric sector the endpoints have zero derivative, so the lowest possible positive frequency is $\pi$; direct integration verifies its eigenfunction. In the symmetric sector write $f(s)=C\cos(\omega(s-1/2))$. The equation $-\omega\sin(\omega/2)=2\cos(\omega/2)$ has no solution $0<\omega\le\pi$. These cases exhaust negative eigenvalues by compact self-adjointness.

The largest positive $\theta_h$ is $\theta_1$. The negative channels have magnitude at most $30\zeta(2)/31^2$. Even multiplied by $1/2$ this cannot reach $2\theta_1/\pi^2$. Hence the limiting least eigenvalue is $-2\theta_1/\pi^2=-10/31$. The tail and discretization errors just proved give the stated $O(1/\log N)$ rate. Establishing that this negative spectral growth persists for the actual unrestricted minima remains open.

## One cosine test at each finite cyclic multiplier

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ of order at least $n$. Write $Y_j(x)$ for the number of distinct subset sums of its first $j$ powers. For $0<\delta<1$ use the actual prime-field coefficients

~~~math
 a_k(p,x,\delta)=
    \sum_{\substack{m\mid k,\ 31\nmid m\\
             Y_{1+\lfloor\log_2m\rfloor}(x)<p^\delta}}m
         \qquad(1\le k<p).
~~~

Use these coefficients in $B_p$ and the displayed cosine sum $J_p$, writing $C_p(p,x,\delta)$ and $J_p(p,x,\delta)$ for the resulting statistics. Only widths up to $n$ enter. The following three statements are equivalent. One may use the same eligible family of multipliers and the same set of primes throughout, in particular a set of relative density one.

1. Some exponent $\delta_0>0$ gives $Y_n(x)\ge p^{\delta_0}$ uniformly at all sufficiently large primes in that set.
2. Some $\delta,\epsilon>0$ give $C_p(p,x,\delta)/p^2\le10/31-\epsilon$ uniformly there.
3. Some $\delta,\epsilon>0$ give $J_p(p,x,\delta)\le10/31-\epsilon$ uniformly there.

These are criteria for the positive growth exponent, which may be smaller than any of the explicit exponents for individual sources. The single scalar in statement 3 uses the cosine kernel without a matrix or an eigenvalue computation. [Finite cyclic growth formulation and the first width reaching a prescribed power of the prime](a-lower-bound-for-the-cyclic-modular-density-from-ordinary-word-fibers.md)

To prove the equivalence, define $w$ as the first width with $Y_w(x)\ge p^\delta$. It exists, since arbitrarily many whole periods provide arbitrarily many copies of the endpoint $1$ and eventually represent every residue. The denominator set of the coefficient sum is exactly

~~~math
          S=\{m\ge1:31\nmid m,\ m<M\},\qquad M=2^{w-1}.
~~~

Indeed the strict inequality in the word test is equivalent to $1+\lfloor\log_2m\rfloor<w$. This set is closed under divisors. In the small-width alternative $M<p$, the identity $w-1<\log_2p$ is precisely $w\le n$.

Under statement 1 take $\delta=\delta_0/2$, reducing $\delta_0$ beforehand if necessary to lie below one. Splitting a word into two consecutive blocks gives $Y_n\le Y_{\lceil n/2\rceil}^2$, so $w\le\lceil n/2\rceil$. Consequently $M\le 2^{\lceil n/2\rceil-1}\le2^{(n-1)/2}<\sqrt p$. Here $p>2^{n-1}$, and the bound holds for both parities of $n$. The finite residue measure above has mass $A\le M(M-1)/2<p/2$ and at most $A$ atoms. Thus saturation is exact at matrix size $p$: $C_p(p,x,\delta)=A<p/2$. This proves statement 2 with any fixed $0<\epsilon<10/31$ for all sufficiently large $p$. The Rayleigh principle gives $J_p(p,x,\delta)\le C_p(p,x,\delta)/p^2$, proving statement 3.

Finally if $M\ge p$, every coefficient through $p-1$ equals the level-31 benchmark coefficient, so the cosine formula gives $J_p(p,x,\delta)=10/31+O(\log p/p)$ with an absolute constant. A fixed deficit as in statement 3 therefore forces $M<p$ for every sufficiently large retained prime. It follows that $w\le n$ and $Y_n(x)\ge p^\delta$, proving statement 1. Establishing the deficit at one positive threshold for all eligible multipliers remains open.
