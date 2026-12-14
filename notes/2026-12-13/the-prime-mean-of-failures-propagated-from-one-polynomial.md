# The prime mean of failures propagated from one polynomial

Fix a finite failure at threshold $\delta$ in the weighted subset problem. Suppose its width is $a\ge6$, its optimum divided by $a$ is $b<\delta$, and its irreducible source polynomial is $f$. Thus $f$ is monic of degree $d$ with nontorsion unit roots, and it divides all signed differences that vanish at this input. Put $\lambda=(\delta-b)/(2(1-b)(a-1))$. At any root of $f(T^h)$ on a new width $A$, divide the positions into progressions of step $h$, then into blocks of $a$ sites. Each full block allows at most $ba$ selected sites. The combined remainder has at most $h(a-1)$ sites. Hence every such root fails at $\delta$ when $h\le H=\lfloor\lambda A\rfloor$. This is the propagation in Sections 8–10 of *Weighted subset sums of powers in a prime cyclic group*.

Fix $0<\beta<1$, let $X=2^{2^A}$, and take the uniform mean over the primes $X/2<q\le X$. Write $T_f(q;H)$ for the number of distinct $z\in\mathbb F_q^\times$ with $f(z^h)=0$ for some $1\le h\le H$ and order greater than $q^{1/2+\exp(-A^\beta)}$. For $\omega_f(h)$ the number of distinct irreducible factors of $f(T^h)$ over $\mathbb Q$, one has

```math
 \mathbb E_q T_f(q;H)
       =\sum_{h\le H}\omega_f(h)+o(1)
       = c_f H+O_f(1).
```

Here $c_f\ge1$ is rational. For a root primitive in its field's unit group modulo torsion the mean is $H+o(1)$. A single failing polynomial thus contributes linearly to the prime mean, even though its contribution can be quadratic at individual primes. Counts from other failing polynomials can increase the full mean.

## Uniform prime averaging

The splitting field $L_h$ of $f(T^h)$ is obtained from the fixed splitting field $K$ of $f$ by adjoining $\zeta_h$ and one $h$-th root of each root of $f$. Its degree is at most $[K:\mathbb Q]h^{d+1}$, and its root discriminant is at most $`\mathop{\mathrm{rd}}(K)h^{d+1}`$. In each adjunction the derivative of the minimal polynomial divides $h$ times a unit in the enlarged ring of integers, as follows by factoring $T^h-v$ at the adjoined root for a unit $v$. The relative discriminant divides the norm of this derivative, so the root discriminant increases by at most $h$. The same argument shows that the extension only ramifies at primes dividing $`h\,\mathop{\mathrm{disc}}K`$.

The degree, root discriminant, absolute log discriminant, group size, and number of roots of each $L_h$ are bounded by a fixed power of $A$, uniformly for $h\le H$. In the unconditional effective Chebotarev theorem the required lower bound on $\ln X$ is therefore polynomial in $A$, while $\ln X=2^A\ln2$. Its error for each conjugacy class, normalized by $X/\ln X$, is smaller than $A^{-B}$ for every fixed $B$, uniformly at $X$ and $X/2$. This includes the possible exceptional zero term with denominator $`\max(\mathop{\mathrm{rd}}(L_h),\ln|\mathop{\mathrm{disc}}L_h|)`$. One may normalize by the actual prime count in the interval with the same accuracy by applying the prime number theorem with its classical error term. [Cojocaru, Fouvry and Murty, Theorem 2.4](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/25D6EF9E08627D9EC8BE29188F4B84D8/S0008414X00025438a.pdf/div-class-title-the-square-sieve-and-the-lang-trotter-conjecture-div.pdf#page=7)

At these primes the root count is the number of fixed points of Frobenius on the roots. Averaging this character over the Galois group gives its number of orbits, namely $\omega_f(h)$. Summing Chebotarev over the polynomially many classes and exponents leaves error $o(1)$. The root sets at different exponents are disjoint for all sufficiently large $A$. A common complex root of $f(T^h)$ and $f(T^k)$ would have two conjugate powers of different positive exponents, impossible for a nontorsion algebraic number by the scaling of absolute logarithmic height. Their nonzero resultant has absolute value at most $`\|f\|_2^{d(h+k)}<q`$ by Hadamard's inequality. Also $q$ is larger than $h$ and the prime divisors of $`\mathop{\mathrm{disc}}f`$, so every reduction is separable.

Removing the small-order roots costs $o(1)$ in the mean. Indeed the primes where a root of $f$ has order at most $2^A$ divide a product of resultants against $T^j-1$ with total log size $O_f(2^{2A})$. There are $O_f(\ln X)$ such primes in the interval. Outside a further exceptional proportion $O(\exp(-\kappa A^\beta))$ with absolute $\kappa>0$, the digit injectivity estimate (L1) in Section 7.1 excludes roots of the fixed $f$ of order between $2^A$ and $q^{1/2+\exp(-A^\beta)}$. The coefficients of $f$ fit in the tested difference alphabet for large $A$. A root of $f(T^h)$ has order at least that of its $h$-th power. Both deletions still cost $o(1)$ after multiplication by the maximum possible total count $dH(H+1)/2$. [Ford's shifted-prime divisor estimate, Theorems 1(v) and 6](https://arxiv.org/pdf/math/0401223)

## Computing the limiting constant from the unit group

Fix a root $\alpha$, put $k=\mathbb Q(\alpha)$, and let $g\ge1$ be the greatest common divisor of its coordinates in a basis of the free abelian group $\mathcal O_k^\times/\mu(k)$. This integer is independent of the basis. The irreducible factors counted by $\omega_f(h)$ correspond to the irreducible factors of $T^h-\alpha$ over $k$. Indeed each rational orbit of roots intersects the roots above $\alpha$, and any automorphism taking one such root to another fixes $\alpha$.

For a root $\gamma$ above $\alpha$ of relative degree $e$, its relative norm is a unit and satisfies $N(\gamma)^h=\alpha^e$. In the free lattice this implies $h\mid eg$. Therefore every factor degree is a multiple of $h/\gcd(h,g)$, and

```math
                   1\le\omega_f(h)\le\gcd(h,g).
```

If $g=1$ every factor count is one. Otherwise let $\mathcal P$ be all primes at most the largest prime divisor of $g$. When $g=1$ take the empty set. Write $h=uv$ where $u$ has all prime factors in $\mathcal P$ and $v$ has none. For any root $\gamma^u=\alpha$, its relative degree over $k$ has all prime factors in $\mathcal P$. In fact the splitting field of $T^u-\alpha$ has degree dividing $u\varphi(u)$, by first adjoining $\zeta_u$ and then one $u$-th root in a cyclic extension of degree dividing $u$. Every prime divisor of $\varphi(u)$ also belongs to $\mathcal P$.

If $[\gamma]$ in the unit group of $k(\gamma)$ modulo torsion were divisible by a prime $\ell$ outside $\mathcal P$, taking its norm and multiplying by $u$ would show that $\ell$ divides every coordinate of $[k(\gamma):k][\alpha]$ in the original lattice. This is impossible since $\ell$ divides neither the relative degree nor $g$. Applying the norm divisibility bound to $T^v-\gamma$ now proves irreducibility over $k(\gamma)$. Each factor at $u$ thus gives exactly one factor at $uv$, and $\omega_f(h)=\omega_f(u)$.

As a function of the valuation vector on $\mathcal P$, $\omega_f$ is nondecreasing in each coordinate. Indeed replacing $T$ by $T^j$ preserves coprimality of distinct factors, and each original factor contributes at least one new one. For each of the finitely many integer levels up to $g$, the upper level set therefore has finitely many minimal vectors by Dickson's lemma. To see the finiteness directly, every infinite sequence of nonnegative integers has an infinite nondecreasing subsequence. Extracting one in each of the finitely many coordinates rules out an infinite antichain of minimal vectors. Take $L_f$ to have, at each prime, the largest coordinate appearing among these finitely many minima. More precisely these maxima are the prime exponents in $L_f$, with zero at unused primes. Membership in every level set is determined by $\gcd(h,L_f)$, and therefore so is $\omega_f(h)$.

The function is periodic modulo $L_f$. Its rational mean and bounded summation error are thus

```math
 c_f=\frac1{L_f}\sum_{v\mid L_f}\varphi(L_f/v)\omega_f(v),\qquad
 \sum_{h\le H}\omega_f(h)=c_f H+O_f(1).
```

The same constant can be approximated using only the prime set $\mathcal P$ and factorizations at its smooth integers. It equals $\prod_{\ell\in\mathcal P}(1-1/\ell)$ times the sum of $\omega_f(u)/u$ over all $u$ with prime divisors in $\mathcal P$. Indeed the density at each prescribed $\mathcal P$-part $u$ is $u^{-1}\prod_{\ell\in\mathcal P}(1-1/\ell)$. The bounded factor counts and the convergent product of geometric series justify summation. In the primitive case $L_f=1$ works.

## A superlinear count at a polynomial proportion of primes

A single finite failure gives the following intermediate distribution estimate at the same order threshold. For all sufficiently large $A$, a proportion at least $A^{-(d+1)/2-o(1)}$ of primes in $(X/2,X]$ have

```math
 T_f(q;H)\ \ge A\exp\left[\left(\frac{\ln2}{2}-o(1)\right)
                                   \frac{\ln A}{\ln\ln A}\right].
```

Put $y=(\ln A)/2$, $M=\prod_{\ell\le y}\ell$ over primes, and take the splitting field $F$ of $f(T^M)$. The prime number theorem gives $M=A^{1/2+o(1)}$ and $\ln\tau(M)=(\ln2/2+o(1))\ln A/\ln\ln A$. As above, $[F:\mathbb Q]\le[K:\mathbb Q]M^{d+1}$ and its root discriminant is polynomial in $A$. A fraction asymptotic to $1/[F:\mathbb Q]$ of the primes split completely.

For each prime $y<\ell\le H$, the field $F$ is unramified at $\ell$ for large $A$, while every nontrivial subfield of $\mathbb Q(\zeta_\ell)$ ramifies there. Hence $[F(\zeta_\ell):F]=\ell-1$. Its degree and root discriminant remain bounded by fixed powers of $A$, by adjoining a root of $T^\ell-1$ as above. Conditional on splitting completely in $F$, the probability that $\ell\mid q-1$ is $1/(\ell-1)+O_f(A^{-B})$ for every fixed $B$, uniformly in these $\ell$. It follows that

```math
 \mathbb E\left[\sum_{\substack{y<\ell\le H\\\ell\mid q-1\\\ell\ {\rm prime}}}
               1/\ell\ \middle|\ q\text{ splits completely in }F\right]\ll 1/y .
```

Write $\rho=\varphi(M)/M\asymp1/\ln y$ by Mertens' product theorem. By Markov's inequality, at least half of the splitting primes have this sum at most $\rho/4$ for large $A$. The order exceptions estimated above have negligible proportion even relative to the splitting primes.

Fix any remaining $q$. For each $s\mid M$ put $U=\lfloor H/s\rfloor$. Among $1\le k\le U$ at least $\rho U-\tau(M)$ are coprime to $M$, by inclusion–exclusion. At most $\rho U/4$ have a larger prime factor dividing $q-1$, by the reciprocal sum bound. Since $U\ge A^{1/2-o(1)}$ and $\tau(M)=A^{o(1)}$, at least $\rho U/2$ are coprime to $q-1$. For each such $k$, the map of taking $k$-th powers permutes $\mathbb F_q^\times$ and $f(T^s)$ splits completely. Thus $f(T^{sk})$ has $ds$ roots. Since $M\mid q-1$, the exponent $sk$ determines $s=\gcd(sk,M)$, and all the resulting exponents are distinct. Summing over $s\mid M$ gives $T_f(q;H)\gg_f H\rho\tau(M)$, which proves the bound. The constants in this last comparison may also depend on the original failing input and $\delta$.

One can instead fix $y$ before sending $A$ to infinity. For every prescribed $C>0$ choose $y$ large enough that $d\lambda\rho\tau(M)/4>C$ and the reciprocal-sum deletion costs less than half the splitting primes. The same proof gives

```math
                \liminf_{A\to\infty}\Pr_q\big[T_f(q;H)>CA\big]>0.
```

For this fixed-field assertion the order threshold may be replaced by $q^{1/2+\eta(q)}$ for any positive $\eta(q)\to0$. Indeed the density-one digit estimate still permits deletion of $o(1)$ of all primes, taking the larger of $\eta(q)$ and $(\ln q)^{-1/3}$ to make the tested digit range grow. The lower proportion may depend on $C$ and the seed. Thus the normalized count contributed by one source has a finite limiting mean and a positive lower tail proportion above every fixed threshold.
