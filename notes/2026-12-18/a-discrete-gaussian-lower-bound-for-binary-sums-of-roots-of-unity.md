# A discrete Gaussian lower bound for binary sums of distinct roots of unity

For any finite nonempty set $A$ of distinct complex roots of unity and independent fair bits $\epsilon_a$, one has

~~~math
 H\!\left(\sum_{a\in A}\epsilon_a a\right)>0.2265\,|A|>|A|\log(5/4).
~~~

Here $H$ is Shannon entropy in nats. In particular, the number of distinct ordinary subset sums exceeds $(5/4)^{|A|}$. The bound holds for arbitrarily many prime divisors of the common order. The proof improves the conditional entropy estimate when adjoining a prime by keeping the lattice spacing in each coordinate. [Initial entropy bound and prime-adjunction argument](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

For $n=\lceil\log_2 p\rceil$ at a prime, let $Y_n(x)$ count sums on $1,x,\ldots,x^{n-1}$ with ordinary binary digits. For every prescribed $\eta(p)\ge0$ tending to zero, on a set of primes of relative density one this gives $Y_n(x)>e^{0.2265n}$ simultaneously for all $`n\le\mathop{\mathrm{ord}}_p(x)\le p^{1/2+\eta(p)}`$ at sufficiently large primes. Indeed the sharp order-range theorem gives $Y_n(x)\ge e^{\kappa n}$ with $\kappa$ the infimum of the native log-support rates. The estimates below give a strict uniform margin above $0.2265$, so $\kappa>0.2265$. The unrestricted high-order range remains open. [Transfer and its quantifiers](../2026-12-17/the-sharp-binary-prefix-rate-through-square-root-order.md)

## The entropy lost in one lattice coordinate

Let $q\ge7$ be prime, let $u$ be the product of all primes below $q$, and let $d=\varphi(u)$. Take independent copies $X_1,\ldots,X_q$ of the fair binary sum on all complex $`u`$th roots of unity. The sum on all $`uq`$th roots determines the differences $Y=(X_j-X_q)_{j<q}$ and is determined by them. This follows from the single relation among the $`q`$th roots over $\mathbb Q(\zeta_u)$. Thus the loss on adjoining $q$ is $H(X_q\mid Y)$.

Normalize the real embedding space and choose the product integral basis as in the prime-adjunction proof. Its unit Gram–Schmidt directions $e_i$ have undivided lengths $L_i$. Condition on the differences and on the integral coordinates of $X_q$ later than $i$ in the basis. The projection of the average $q^{-1}\sum_j X_j$ along $e_i$, divided by $L_i$, then has support in a known translate of $\mathbb Z$. Its conditional entropy equals that of the $`i`$th integral coordinate. Its unconditional variance equals $s_i/4$ for $s_i=u/(dqL_i^2)$ by Fourier orthogonality on the complete cyclotomic orbit and independence. Its mean is zero. [Gram–Schmidt lengths and conditional variance](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md#the-lengths-in-a-cyclotomic-basis)

Write $s=s_i$ and let $h_i$ denote the conditional entropy averaged over the conditioning. For every $t>0$ the Gibbs inequality with weights $e^{-tv^2}$ on the conditional support gives

~~~math
 h_i\le ts/4+\log\theta(t),\qquad
 \theta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}.
~~~

Indeed the partition sum on any translated integer grid is at most $\theta(t)$ by Poisson summation, since the dual Gaussian has positive Fourier coefficients. No uniformity assumption about the translate is required. [Jacobi theta transformation](https://dlmf.nist.gov/20.7#viii)

The earlier continuous-noise estimate is $f(s)=\tfrac12\log((\pi e/6)(1+3s))$. At all $s>0$ there is the improvement

~~~math
 h_i\le f(s)-\frac{1}{6(1+s)}.                                         \tag{1}
~~~

For $0\le s\le1$ use $t=6,7/2,9/4$ respectively on $[0,1/10],[1/10,3/5],[3/5,1]$. Use $\theta(t)\le1+2e^{-t}/(1-e^{-3t})$ by bounding the gaps between successive positive squares. On each interval the expression $f(s)-ts/4-1/(6(1+s))$ is concave. At its two endpoints it strictly exceeds the logarithm of the displayed upper bound for $\theta(t)$. These six scalar inequalities are certified after exponentiation by rational Taylor bounds. [Exact arithmetic for the endpoints and prime sums](verify_discrete_cyclotomic_entropy_gain.py)

For $s\ge1$, take $t=2/s$. Poisson summation gives $`\theta(2/s)=\sqrt{\pi s/2}\,\theta(\pi^2s/2)`$. Hence the saving from $f(s)$ is at least $\tfrac12\log(1+1/(3s))-2.01e^{-4.9s}$, using the same consecutive-square bound and $\pi^2/2>4.9$. The logarithmic term is at least $1/(6s+1)$ by $\log(1+x)\ge2x/(2+x)$. Furthermore

~~~math
 2.01e^{-4.9s}<\frac{5}{6(6s+1)(s+1)}
       =\frac1{6s+1}-\frac1{6(1+s)}.
~~~

At $s=1$ this follows already from $e^{4.9}>34$ by the first five Taylor terms. The logarithmic derivative of $(6s+1)(s+1)e^{-4.9s}$ is negative throughout $s\ge1$. This proves (1).

## Summing the saving over primes

Let $R(q)=d/u$ and $w_q=R(q)/q$. For a uniform basis coordinate the random variable $s_i$ has the law of $q^{-1}\prod_{\ell<q}(1+1/k_\ell)$ over primes $\ell$, where $k_\ell$ are independent and uniform on $1,\ldots,\ell-1$. The conditional entropy chain rule and (1) therefore save at least $w_q\mathbb E[(1+s_i)^{-1}]/6$ in entropy loss per site. This saving is relative to the previous upper estimate by $w_q\mathbb E f(s_i)$, so it can be subtracted also from any previously proved upper bound on that estimate.

For $7\le q\le317$ Jensen's inequality gives a total saving of at least

~~~math
 \sum_{7\le q\le317\ {\rm prime}}
 \frac{R(q)}{6\left(q+\prod_{\ell\lt q\ {\rm prime}}
                 (1+H_{\ell-1}/(\ell-1))\right)}>0.0162 ,
 \qquad H_m=\sum_{k=1}^m\frac1k .
~~~

The sum uses only rational numbers. For the tail write $W=\log s_i$ and $`V(q)=\mathop{\mathrm{Var}}(W)`$. The earlier prime-sum bound gives $\mathbb EW<0$ for $q>317$, $\sum_{q>317}w_q=R_0$ and $\sum_{q>317}w_qV(q)\le R_0(V_0+1)$, where $R_0$ and $V_0$ are evaluated immediately after adjoining 317. The finite values satisfy $R_0>0.096$ and $V_0<0.61$. [Prime-sum estimates and initial entropy certificate](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md#an-explicit-exponent-for-fair-binary-digits)

The function $(1+e^W)^{-1}$ is at least $1/2-\max(W,0)/4$ by its derivative bound. Since $\mathbb EW\le0$, the positive part has expectation at most $\mathbb E|W-\mathbb EW|/2\le\sqrt{V(q)}/2$. Weighted Cauchy–Schwarz gives the additional tail saving

~~~math
 \sum_{q>317}\frac{w_q}6\mathbb E\frac1{1+s_i}
 \ge\frac{R_0}{6}\left(\frac12-\frac{\sqrt{V_0+1}}8\right)>0.0054 .
~~~

The initial entropy per site at conductor 30 exceeds $0.4109$. The previous upper bounds for losses through 317 and thereafter are $0.128$ and $0.078$. After (1) the limiting entropy per site on primorials exceeds $0.4109-0.128-0.078+0.0162+0.0054=0.2265$. Larger primorials cannot have a larger rate than any squarefree divisor, by decomposing into cosets. Repeated prime factors give independent lanes over the squarefree field and preserve the rate. Finally entropy as a function of the retained sites is submodular for independent summands. Fractional subadditivity applied to all rotations of $A$ in a common full cycle gives the same lower bound per retained site. [Passage to arbitrary conductors and masks](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md#a-positive-lower-bound-per-root)

## Every atom on a complete cycle

For every conductor $r$, each particular sum of the fair binary digits on all $r$ complex roots has probability less than $e^{-0.131r}$. This controls an individual atom, including the mode of the distribution. For a prefix of $m\le r$ consecutive powers the resulting min-entropy lower bound is $0.131r/\lceil r/m\rceil$. On matched primorial orders, where $n=r=\lceil\log_2p\rceil$, the maximum probability at every generator of every reducing prime is at most $e^{-(0.131-o(1))n}$ by the all-prime fiber estimate. [Reduction and the entropy loss for every Rényi index](../2026-12-16/original-width-binary-subset-sums-at-primorial-orders.md)

For the proof, write $\nu(z)=\Pr(X-X'=z)$ for independent fair sums on the complete complex orbit of size $v$, where $X'$ has the same law as $X$. Write $\rho=\nu(0)$ and $d=\varphi(v)$. In the normalized embedding space one has the relative coefficient bound

~~~math
 \nu(z)\le\rho\exp(-d\|z\|^2/(2v)).
~~~

Indeed the Fourier transform on the dual lattice torus of the difference is a product of squared cosines, with individual angles $\theta_j/2$ given by half the character phase of the column $a_j$. Exponentially tilt the measure by $e^{\langle t,z\rangle}$. The modulus of its trigonometric polynomial is at most the product of $\cos^2(\theta_j/2)+\sinh^2(\langle t,a_j\rangle/2)$, by the complex cosine identity. In the expansion of its integral, discarding any $k$ cosine factors gives the collision probability with those sites deleted. This is at most $2^k\rho$, as the missing $k$ differences all equal zero with probability $2^{-k}$. Thus Fourier inversion yields

~~~math
 \nu(z)e^{\langle t,z\rangle}\le\rho\prod_j\cosh(\langle t,a_j\rangle).
~~~

The inequality $\cosh h\le e^{h^2/2}$ and the complete-orbit frame identity $`\sum_j\langle t,a_j\rangle^2=(v/d)\|t\|^2`$ give the result at $t=dz/v$.

When adjoining a prime $q$ to an odd squarefree conductor $v$, two new fair sums collide precisely when all $q$ independent differences equal the same $z$. Thus the collision entropy $-\log\rho$ of the new cycle equals $q$ times the old collision entropy minus $\log\sum_z(\nu(z)/\rho)^q$. Bound this loss by the log of the lattice theta sum of $`e^{-qd\|z\|^2/(2v)}`$. Sum in the integral product basis one coordinate at a time starting with the first. For fixed later coordinates the first Gram–Schmidt coordinate lies on a shifted grid, whose Gaussian sum is at most the unshifted sum. Iteration bounds the loss by $\sum_i\log\theta(qdL_i^2/(2v))$.

At each odd prime $q\ge7$, take $v=u/2$ where $u$ is the earlier full primorial. The odd and even conductor fields agree and the Gram–Schmidt lengths coincide (the factor at two has length one). Hence $qdL_i^2/(2v)=1/s_i$ in the previous notation. For every $s>0$,

~~~math
 \theta(1/s)\le \sqrt{\pi(s+1/3)},\qquad
 \log\theta(1/s)\le f(s)-\tfrac12\log(e/2).
~~~

For $s\le1/5$, bound the left side by $\theta(5)<1.014<\sqrt{\pi/3}$. For $1/5\le s\le1/3$, use $\theta(3)<1.101<\sqrt{\pi(1/5+1/3)}$, both by the consecutive-square estimate. For $s\ge1/3$ use Poisson summation. The squared ratio $\theta(1/s)^2/(\pi s)$ is at most $(1+3e^{-\pi^2s})^2\le1+9e^{-\pi^2s}$. Since $27s e^{-\pi^2s}\le 9e^{-\pi^2/3}<1$, the bound follows.

The normalized weight per odd site is $2w_q$. The earlier proof bounds $\sum_{q\ge7}w_q\mathbb Ef(s_i)$ by $0.206$, and $\sum_{q\ge7}w_q=4/15$ by telescoping. The starting collision probability on the odd conductor 15 is $146854/2^{30}$. To obtain it, take the eight words on the three columns $(1,0),(0,1),(-1,-1)$ and form the histogram $D$ of the differences of two such words. On adjoining five, the numerator is $\sum_z D(z)^5=146854$. Thus the initial collision entropy per site exceeds $0.5931$. The collision entropy per site of every odd primorial from 15 on consequently exceeds

~~~math
 0.5931-2\left(0.206-\frac4{15}\,\frac{1-\log2}{2}\right)>0.262 .
~~~

Here the **infinite** loss estimate bounds every partial sum, since the pointwise upper bound $f(s)-\tfrac12\log(e/2)=\tfrac12\log(\pi(s+1/3))$ is positive. At twice an odd primorial the binary sum has the law of the difference of two independent odd-cycle sums, as the second half of the roots is the negative of the first. Cauchy–Schwarz gives its largest atom at zero, equal to the just-bounded collision probability. This gives min-entropy per site above $0.131$ on even primorials. The same bound passes to squarefree divisors by independent coset decomposition, since the largest atom of a sum of independent variables is at least the product of their largest atoms. Prime powers beyond the radical split into independent lanes over the squarefree field, giving equality of the rates. For a prefix partition the complete cycle into at most $\lceil r/m\rceil$ blocks of length at most $m$. Each block's min-entropy is at most that of a full prefix of length $m$, and min-entropy is subadditive under independent summation. This gives the claimed prefix bound.

## The largest atom on an arbitrary mask

Let $A$ be any nonempty set of $m$ distinct complex roots of unity. For independent fair bits on $A$ the largest atom is strictly smaller than $e^{-0.032m}$. To prove this, choose a full cycle $\mu_r$ containing $A$ and write $H_\infty(A)$ for minus the log of its largest atom. Adding independent summands increases min-entropy weakly, since the new atom probabilities average translates of the earlier ones. It is also subadditive under independent summation, since choosing a most probable value in each summand gives a sum with probability at least the product of those probabilities.

Choose a Poisson random integer $T$ of mean $3r/m$, and take $T$ independent uniform rotations of $A$ in $\mu_r$. Assign each covered site to its first covering rotation. The sites so assigned to each rotation form a subset with min-entropy at most $H_\infty(A)$. Leave each uncovered site in its own one-element block. For every realization, subadditivity on this disjoint partition gives

~~~math
 H_\infty(\mu_r)\le T H_\infty(A)+U\ln2,
~~~

where $U$ counts the uncovered sites. Each fixed site has probability $\mathbb E(1-m/r)^T=e^{-3}$ of remaining uncovered, so $\mathbb E U=r e^{-3}$. Taking expectations and using the complete-cycle bound yields

~~~math
 \frac{H_\infty(A)}m>\frac{0.131-e^{-3}\ln2}{3}>0.032 .
~~~

The last inequality uses $e^3>20$ and $\ln2<0.7$, each following from a finite exponential Taylor sum. The argument also works with any positive parameter in place of three.

For a primorial $r=\lceil\log_2p\rceil$ tending to infinity and any order-$`r`$ multiplier, a modular fiber on a mask of $m$ sites contains at most $\exp(m(\ln r)^{-(2e^\gamma\ln2-2)+o(1)})$ distinct native endpoints. Multiplying this bound by the native maximum probability gives a modular maximum of at most $\exp(-(0.032-o(1))m)$ on **every** mask, uniformly in both the mask and the reducing prime. More generally the fiber loss is $o(m)$ whenever $\ln p/r\to a>e^{-\gamma}$ along primorial $r$ with $r\mid p-1$. [Uniform fiber bound on arbitrary masks](../2026-12-16/original-width-binary-subset-sums-at-primorial-orders.md)
