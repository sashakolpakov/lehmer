# Prime-order twists in the degree count for binary subset sums

Fix a rational $1<\lambda<2$ and write $s=\log\lambda$. For a monic irreducible nontorsion unit polynomial $P$ of degree $N$, put $`d(P)=N/\gcd\{i>0:[T^i]P\ne0\}`$. Give $P$ weight $d(P)^2$ if the ordinary subset sums of the first $N^2$ powers of a root number less than $\lambda^{N^2}$. Alternatively use the test $R_{N^2}(P)<\lambda^2$, where $R_w$ is the ratio of consecutive Gram determinants of coefficient shifts. In either version cap the total at $b(N)=\min(N,\lfloor\sqrt{200N}\rfloor)$ and call the result $a_N$. Let $D_\lambda(t)$ be the lower natural density of degrees with $a_N\ge t$ and put $`C_\lambda=\sup_{t\ge1}\sqrt t\,D_\lambda(t)`$ over integer thresholds. Write $A_\lambda(X)=(1-e^{-1/X})\sum_{N\ge1}a_Ne^{-N/X}$. [Degree counts and density](a-fixed-threshold-density-for-the-degree-coefficients.md) · [Finite Gram and ordinary binary tests](a-quarter-power-bound-for-the-abel-mean-would-cut-off-the-degree-tail.md)

If a nontorsion unit of log Mahler measure $H$ exists and $LH<s$ for an integer $L\ge3$, **both degree counts satisfy $C_\lambda\gg L/\log(2L)$**, with an absolute implied constant. Thus a finite upper bound $C_\lambda\le C$ would give the uniform estimate

~~~math
                H\gg \frac{\log\lambda}{(1+C)\log(2+C)} .
~~~

The earlier lower bound for the density statistic was of order $\sqrt L$. A finite sum below gives a version with explicit constants. At a specified finite radius the twists also give $A_\lambda(X)/X^{1/4}\gg L/\log(2L)$ if $LH\le s/2$ and $L$ is sufficiently large depending on $\lambda$. The available unrestricted upper bound on $A_\lambda(X)$ is $O(\sqrt X)$. A bound on $C_\lambda$ or an $O(X^{1/4})$ bound on the Abel mean remains unproved.

## Distinct prime twists and irreducible substitutions

Choose a nontorsion unit $\alpha$ of least degree $d$ among those of log measure at most $H$, and then least log measure $h$ at that degree. Write $K=\mathbb Q(\alpha)$. Its distinct conjugates have nontorsion quotients, so $\mathbb Q(\alpha^m)=K$ for every positive integer $m$. Otherwise the products within the classes modulo torsion would give the same measure at a smaller degree. Also $\alpha$ cannot be an $`\ell`$th power in $K$ at any prime $\ell$, since an in-field root generates $K$ and has log measure $h/\ell$. [Minimal representatives and the binomial irreducibility criterion](an-abel-mean-that-bounds-the-last-degree-to-check.md#how-one-unit-contributes-to-infinitely-many-degrees)

For each odd prime $q\le L$ take all the numbers $\beta=\alpha\zeta$ where $\zeta$ has order $q$. Set $e_q=[K(\zeta):K]$, a divisor of $q-1$. Since $\beta^q=\alpha^q$, the field of $\beta$ is exactly $K(\zeta)$. Its degree is $de_q$ and its log measure is $e_qh$, by invariance of absolute height under a torsion twist. There are $(q-1)/e_q$ distinct minimal polynomials at this $q$. Indeed conjugacy between two of these numbers requires the conjugation to fix $\alpha$, by the nontorsion quotient condition. The same argument distinguishes different orders $q$.

Every such minimal polynomial $B$ has exponent gcd one. If its roots were stable under multiplication by a nontrivial root of unity $\xi$, that multiplication would keep the conjugate of $\alpha$ fixed inside each class modulo torsion. The quotient of two phases in that class lies in $\mu_q$, so $\xi$ would have order $q$. Iterating would place the phase $1$ in the class, whereas all the phases have order $q$.

The polynomial $B(T^k)$ is irreducible whenever $\gcd(k,2qe_q)=1$. For a prime $\ell\mid k$, an $`\ell`$th-power identity for $\beta$ in $K(\zeta)$ would give one for $\alpha^{e_q}\omega$ in $K$ by the relative norm, where $\omega\in K$ has order dividing $q$. The phase $\omega$ is an $`\ell`$th power in $K$ as $\ell\ne q$, and $\ell\nmid e_q$, forcing $\alpha$ to be an $`\ell`$th power in $K$. The choice of odd $k$ excludes the fourth-power exception of the binomial criterion. Applying that criterion and the degree tower gives irreducibility. At a fixed degree, all the resulting substitutions remain distinct. Their exponent gcd recovers $k$, and then the coefficients recover $B$.

## A computable lower bound from the degree densities

For shorthand in the sums let $\mathcal Q$ be the odd primes at most $L$. At degrees $N=dm$ the available weight, before the cap and normalized by $d^2$, eventually includes

~~~math
 W(m)=\sum_{q\in\mathcal Q}(q-1)e_q
   {\bf1}_{\{e_q\mid m,\ \gcd(m/e_q,2qe_q)=1\}} .
~~~

In fact each counted substitution has $k=m/e_q$ and degree $N$. The Gram test reads the ratio at width $w=(de_q)^2k$ for $B$ by the orthogonal decomposition of the coefficient shifts modulo $k$. The ordinary count similarly equals $K_w(B)^k$, since the first $k$ powers of a root of $B(T^k)$ are independent over the field of its $`k`$th power. Both tests eventually accept because $\log M(B)=e_qh<s$, by the finite bounds cited above. At fixed $\alpha,L$ only finitely many base polynomials occur, $W$ is bounded, and the cap tends to infinity.

Average the periodic $W$ over a full period and put

~~~math
 \mu_L=\sum_{q\in\mathcal Q}(q-1)\frac{\varphi(2q(q-1))}{2q(q-1)},
 \qquad B_L=\sum_{q,r\in\mathcal Q}(q-1)(r-1)\gcd(q-1,r-1).
~~~

Then $\mathbb E W\ge\mu_L$ since $e_q\mid q-1$. Dropping the coprimality restrictions in the square gives $\mathbb E W^2\le B_L$ by the density $1/\mathop{\mathrm{lcm}}(e_q,e_r)$. Also $D_\lambda(d^2v)\ge\Pr(W\ge v)/d$ for every positive integer $v$. For real $u>0$ the tail $\Pr(W>u)$ is at most $C_\lambda/\sqrt u$ by integer rounding, and at most $B_L/u^2$ by the second moment. Integrating the former bound below $(B_L/C_\lambda)^{2/3}$ and the latter above it gives the finite certificate

~~~math
                         C_\lambda^2\ge \frac{\mu_L^3}{27 B_L}.
                         \tag{1}
~~~

Here $C_\lambda>0$ follows from the occurrence of at least the twist of order three. The assertion is immediate for infinite $C_\lambda$.

For example, at $L=100000$ formula (1) gives $C_\lambda>175$. To reproduce this particular certificate, put $v_t=\sum_{q\in\mathcal Q,\ t\mid q-1}(q-1)$. Summing over the primes and their divisors gives

~~~math
 \sum_{q\in\mathcal Q}(\varphi(q-1)-1)=169940834,\qquad
 \sum_{t\le L}\varphi(t)v_t^2=5923380254427935888 .
~~~

The first integer is below $\mu_L$, since each exact summand is $(1-1/q)\varphi(q-1)$. The second is $B_L$, and $`169940834^3>27 B_L\,175^2`$.

## The two prime sums

The estimates are $\mu_L\gg L^2/\log(2L)$ and $B_L\ll L^4/\log(2L)$, both with absolute constants. For the first, the sum of $`\sum_{\ell\mid q-1,\,\ell\ {\rm prime}}1/\ell`$ over $L/2<q\le L$ is $O(L/\log L)$. Up to $\sqrt L$ use Brun–Titchmarsh and sum $1/(\ell(\ell-1))$. Each $q-1$ has at most one prime factor larger than $\sqrt L$. The prime number theorem and Markov's inequality therefore give $\gg L/\log L$ primes in this interval for which the inner sum is bounded by an absolute constant. For each of them $\varphi(2q(q-1))/(2q(q-1))\gg1$ by taking logarithms of its Euler factors. [Brun–Titchmarsh bound](https://arxiv.org/abs/2404.01003)

For the second estimate write $\pi(L;t,1)$ for the number of primes at most $L$ congruent to one modulo $t$. Expanding a gcd by its totients gives

~~~math
 \sum_{q,r\in\mathcal Q}\gcd(q-1,r-1)
          \ \le\sum_{t\le L}\varphi(t)\pi(L;t,1)^2
          \ \ll L^2/\log L .
                         \tag{2}
~~~

For $t\le\sqrt L$, Brun–Titchmarsh gives this last bound using $\sum_{t\le L}1/\varphi(t)\ll\log(2L)$. The latter follows by expanding $t/\varphi(t)=\sum_{v\mid t}\mu^2(v)/\varphi(v)$ and using $\sum_v\mu^2(v)/(v\varphi(v))<\infty$. At $t>\sqrt L$ the diagonal terms contribute at most $\sum_q(q-1)\ll L^2/\log L$. For off-diagonal terms write $q=at+1$, $r=bt+1$ with $1\le a<b\le\sqrt L$, exchanging the primes if necessary, and put $Z=L/b$. Write $`f(n)=\prod_{\ell\mid n,\,\ell\ {\rm prime}}(1+6/\ell)`$. The number of $t\le Z$ with both forms prime is

~~~math
               \ll \frac{Z}{\log^2(2Z)}\, f(a)f(b)f(b-a).
~~~

Indeed discard $t\le\sqrt Z$ at a cost absorbed by the bound. At each odd prime $\ell\le\sqrt Z$ not dividing $ab(b-a)$ there are two distinct forbidden classes. The uniform upper-bound sieve gives $O(Z)$ times the product of $1-2/\ell$ over these primes. Mertens' theorem gives the displayed inequality after restoring the missing primes, since $(1-2/\ell)^{-1}\le1+6/\ell$ for odd $\ell$. [Ford, uniform upper-bound sieve, Lemma 4.3](https://www.ford126.web.illinois.edu/wwwpapers/divshift.pdf#page=8)

The sum of $f(n)^2$ up to $y$ is $O(y)$ by expanding its Euler factors and summing over multiples, since $\sum_\ell((1+6/\ell)^2-1)/\ell<\infty$. Thus $\sum_{a<b}f(a)f(b-a)\ll b$ by Cauchy–Schwarz and $\sum_{b\le y}f(b)/b\ll\log(2y)$ by partial summation. In the off-diagonal sum, bound $\varphi(t)\le Z$ and apply the sieve estimate. Summing in $a,b$ gives $O(L^2/\log L)$ and proves (2). Multiplication by $L^2$ bounds $B_L$. Equation (1) now yields $C_\lambda\gg L/\log(2L)$. Taking $L=\lfloor s/(2H)\rfloor$ when this is at least three and inverting $L/\log(2L)\ll C$ proves the asserted gap from a density bound.

## A finite Abel radius

There are absolute constants $A\ge1$ and $c>0$ such that for every integer $L$ sufficiently large in terms of $\lambda$ with $LH\le s/2$, the representative above gives

~~~math
             X=A d^4L^4,\qquad \frac{A_\lambda(X)}{X^{1/4}}
                         \ge c\,\frac{L}{\log(2L)} .
~~~

Take $A$ an integer and average $W$ over $X/d\le m<2X/d$, a block of $M=X/d$ integers. For the first moment, inclusion-exclusion changes each event's mean by at most $\tau(2qe_q)/M\ll L/M$ from its periodic value, since $\tau(u)\le2\sqrt u$. For the upper second moment count multiples of $\mathop{\mathrm{lcm}}(e_q,e_r)$ with error at most $1/M$. This gives respective total errors $O(L^4/M)$ and $O(L^6/M)$. Hence on this finite block $\mathbb EW\gg L^2/\log L$ and $\mathbb EW^2\ll L^4/\log L$ uniformly in $d,\alpha,A$.

All the substitutions entering $W$ already pass the tests on this block. Put $u=de_q$ and $w=uN$. The upper errors of $\tfrac12\log R_w(B)$ and $w^{-1}\log K_w(B)$ above $\log M(B)$ are bounded by $u\log(6w)/w\le\log(6N^2)/N$ when $\log M(B)\le s/2<1/2$. This tends uniformly to zero for $N\ge X\ge L^4$. [Finite errors for both tests](a-quarter-power-bound-for-the-abel-mean-would-cut-off-the-degree-tail.md#one-low-measure-unit-forces-a-large-mean-at-a-specified-radius)

Choose an absolute $c_0$ sufficiently large. The two moment bounds give $\mathbb E\min(W,c_0L^2)\ge\mathbb EW-\mathbb EW^2/(c_0L^2)\gg L^2/\log L$. Increasing $A$ ensures $b(N)\ge d^2 c_0 L^2$ throughout the block. Therefore the mean of $a_{dm}$ over the block is $\gg d^2L^2/\log L$. On $X\le dm<2X$ the normalized Abel weight is at least $e^{-2}/(2X)$. There are $X/d$ terms, so $A_\lambda(X)\gg dL^2/\log L$, as required.

## Simultaneous twists of one binary word in a prime field

There is a direct support bound at every prime. For $m\mid p-1$, fix $\zeta\in\mathbb F_p$ of order $m$ and $x\ne0$. Write $K_I(x)$ for the number of subset sums on a finite position set $I$. Using the same bits in every component, one has

~~~math
 \left|\left\{\left(\sum_{i\in I}\epsilon_i(x\zeta^a)^i\right)_{a\in(\mathbb Z/m)^\times}
                  :\epsilon_i\in\{0,1\}\right\}\right|
                        \le K_I(x)^{\varphi(m)} .
~~~

Thus $K_I(x)\ge K_I(x\zeta)^{1/\varphi(m)}$. For fixed $m$, an exponential count at any primitive twist forces an exponential count at the original multiplier. The estimate holds with no order restriction on $x$.

To prove it, decompose $\zeta$ as a product of phases of pairwise coprime prime-power orders by the Chinese remainder theorem. For a primitive phase $\eta$ of order $\ell^v$, use the powers $\eta^j$, $0\le j<(\ell-1)\ell^{v-1}$. The remaining powers in a full period satisfy, for $0\le c<\ell^{v-1}$,

~~~math
 \eta^{c+(\ell-1)\ell^{v-1}}
                     =-\sum_{b=0}^{\ell-2}\eta^{c+b\ell^{v-1}} .
~~~

Tensor the expansions for the distinct prime powers. Each resulting column has $\varphi(m)$ coefficients in $`\{0,1,-1\}`$. They are the same for every primitive phase $\zeta^a$, since each primary phase to the power $a$ remains primitive. In each coefficient row, the possible values $\sum_{i\in I}c_i\epsilon_i x^i$ lie in a translate of the ordinary subset-sum set. Complement the bits with $c_i=-1$ and set the unused positions to zero. All the primitive evaluations are linear combinations of this one vector of row values. Its number of possibilities is at most the product of the row support sizes, proving the bound.

For the joint support the exponent is sharp when $x$ is unrestricted. Take $x=1$, $`I=\{0,\ldots,mt-1\}`$ and primes $p\equiv1\bmod m$ with $p>mt$. Then $K_I(1)=mt+1$. By varying the counts on the $\varphi(m)$ residue classes corresponding to the tensor basis, the primitive evaluations take at least $(t+1)^{\varphi(m)}$ different values. Indeed the evaluation matrix on these classes is a tensor product of invertible Vandermonde matrices, one for each prime power. Letting $t$ grow proves sharpness. An unconditional uniform source of exponential growth at one twist of every eligible multiplier remains open.
