# One integer base for the worst ordinary subset sums in prime cycles

For an integer $B$ and a prime $p$, let $Y_j(B;p)$ count the distinct residues of $\sum_{i<j}e_i B^i$ with $`e_i\in\{0,1\}`$. Let $b_m$ be the minimum of the analogous width-$`m`$ count over nontorsion algebraic units, and $`h_*=\lim_m m^{-1}\ln b_m`$. Positivity of $`h_*`$ is equivalent to Lehmer's conjecture. The following bounds allow the **same ordinary integer multiplier** for all input polynomials at a width. The group in each count is additive $C_p$.

For a sufficiently large absolute constant $C$, put
~~~math
 y=m^{2m},\qquad X=\lceil e^{Cm^2}\rceil,\qquad
 U=(3X)^m,\qquad R(p)=e^{-2m}\sqrt{\min(p,X)} .
~~~
For all sufficiently large $m$, all but an $e^{-\Omega(m)}$ fraction of integers $X\le B<2X$ satisfy
~~~math
           \min_{y\lt p\le U,\ \mathop{\mathrm{ord}}_p(B)>R(p)}Y_m(B;p)=b_m.       \tag{1}
~~~
The multiplicative order condition always requires $p\nmid B$. A proportion tending to one of the **primes** $B$ in the same interval also satisfy the result.

There is a full-width statement for the same bases. Retain the primes in (1) with $Y_m(B;p)\le e^{m/5}$, put $n_p=\lceil\log_2p\rceil$, and minimize $n_p^{-1}\ln Y_{n_p}(B;p)$ over this filtered set. The set is nonempty and the minimum $L_m(B)$ satisfies
~~~math
       h_*\le L_m(B)\le
          \left(1+\frac{\ln2}{2\ln m}\right)\frac{\ln b_m}{m}.          \tag{2}
~~~
In particular the median over $B$ converges to $h_*$, with the empty minimum taken as $+\infty$. The order cutoff exceeds every fixed power of $\ln U$ eventually, including the order required in the published ordinary binary criterion. Since the exceptional fractions are summable, one may also take $B_m=\lfloor X(1+u)\rfloor$ for almost every single real $0\le u<1$ and obtain (1) and (2) for all sufficiently large $m$. Proving that these full-width exponents stay bounded away from zero remains open. [Finite-field criterion, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3) · [The native infimum and finite-width transfer](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#what-the-minimum-would-have-to-satisfy)

## One large prime divisor for each possible relation factor

Take the set of monic irreducible nontorsion factors $P$ of nonzero signed polynomials of degree below $m$, after discarding initial monomials. There are at most $m3^m$ factors. For each, let $d=\deg P$, $H=\ln M(P)$ and $\Delta=|\mathop{\mathrm{disc}}P|$. The signed host is monic up to sign with constant term $\pm1$, its Mahler measure is at most its coefficient two-norm, and its roots have modulus at most two by the geometric series bound. Hence $d<m$, $H\le(\ln m)/2$, and the Vandermonde bound gives $\Delta\le d^d e^{2(d-1)H}\le y$. For $B$ in the interval, $(B-2)^d\le |P(B)|\le(B+2)^d\le U$.

We prove that, outside the asserted exceptional set, **every** such $P(B)$ has a prime divisor greater than $y$. For a fixed $P$ let $\rho(k)$ count its roots modulo $k$. If every prime factor of $|P(B)|$ is at most $y$, multiply its prime factors with multiplicities, stopping when their product first reaches $\sqrt X$. This supplies a divisor $k$ between $\sqrt X$ and $y\sqrt X\le X$. Each residue class modulo $k$ occupies at most $2X/k$ places in the interval. With $\sigma=1/(2m)$, the exceptional fraction for this $P$ is therefore at most
~~~math
       2X^{-\sigma/2}
       \prod_{\ell\le y,\ \ell\ \mathrm{prime}}
        \left(1+\sum_{a\ge1}\frac{\rho(\ell^a)}
                  {\ell^{a(1-\sigma)}}\right).                          \tag{3}
~~~
This uses the Chinese remainder theorem and $k^\sigma\ge X^{\sigma/2}$. We show that the product is $\exp(O(m))$ uniformly in the factor.

For $\ell\nmid\Delta$, write $r_\ell=\rho(\ell)$. All these roots are simple, so $\rho(\ell^a)=r_\ell$. Also $r_\ell$ equals the number of degree-one primes over $\ell$ in $K=\mathbb Q[T]/(P)$, by the factorization theorem away from the discriminant of the power basis. At $s=1+1/\ln y$ the logarithmic derivative of the Dedekind zeta function gives
~~~math
 \sum_{\substack{\ell\le y\\\ell\nmid\Delta}}
           \frac{r_\ell\ln\ell}{\ell}
   \le e\left(-\frac{\zeta'_K}{\zeta_K}(s)\right)
   \le e\left(\frac{1}{s-1}+\tfrac12\ln|\mathop{\mathrm{disc}}K|+O(d+1)\right)
   =O(\ln y).
~~~
The first step retains degree-one Euler factors. For the second use the explicit formula on the real axis. The real part of $1/(s-\rho)$ is nonnegative for each nontrivial zero $\rho$, and the archimedean logarithmic derivatives are $O(d)$ at $1<s\le2$. The field discriminant divides the order discriminant. [Kadiri, explicit formula in §2.1.2](https://www.cs.uleth.ca/~kadiri/articles/zero-free-region-Dedekind-June07-2011.pdf#page=7)

It follows that $\sum_{\ell\le y,\ell\nmid\Delta}r_\ell/\ell=O(m)$. Below $m$ each term is at most one, and above $m$ divide the preceding estimate by $\ln m$. As $y^\sigma=m$, convexity in $\ln\ell$ gives $\ell^\sigma\le1+(m-1)\ln\ell/\ln y$ for $\ell\le y$. Thus the sum of $r_\ell/\ell^{1-\sigma}$ is also $O(m)$, which bounds the logarithm of the good-prime Euler factors in (3).

For $\ell\mid\Delta$ put $v=v_\ell(\Delta)$ and $j_\ell=\lceil v+\log_\ell d\rceil$. We have $\rho(\ell^a)\le\min(\ell^a,d\ell^v)$. Indeed for an integral representative of a root modulo $\ell^a$, choose a closest $\ell$-adic root of $P$. At every other root its distance valuation is at most that of the difference from the chosen root, by the ultrametric inequality. The sum of these other valuations is at most $v/2$ by the discriminant, as all pairwise difference valuations are nonnegative. Integers assigned to the same root are consequently congruent modulo $\ell^{\max(0,a-v)}$. This proves the asserted upper bound, including ramified cases. Splitting the series in (3) at $j_\ell$ now bounds its local factor by $(j_\ell+4)\ell^{\sigma j_\ell}$ for large $m$.

There are $O(m)$ distinct primes dividing $\Delta$, since the product of $k$ distinct primes is at least $k!$ while $\ln\Delta\le2m\ln m$. For $\ell<\sqrt m$ the sum of $\ln(j_\ell+4)$ is $O(\sqrt m\ln m)$. Above $\sqrt m$ it is $O(m)$ since $\log_\ell d\le2$ and the sum of the $v$ there is at most $2\ln\Delta/\ln m$. Finally $\sum j_\ell\ln\ell\le2\ln\Delta+O(m\ln m)$ over the ramified primes. This proves the $O(m)$ bound for the full logarithm in (3). The union over the whole catalogue costs at most $m3^m$. Choosing $C$ sufficiently large leaves an exceptional fraction $e^{-\Omega(m)}$.

## High orders and exact binary partitions at the sampled primes

For each catalogue factor exclude also bases $B$ for which some $p>y$ divides $P(B)$ and $B$ has order at most $R(p)$. For any $T\ge1$ all candidate primes of order at most $T$ divide the nonzero integer
~~~math
         \prod_{r=1}^{\lfloor T\rfloor}|N_{K/\mathbb Q}(\alpha^r-1)|,
          \qquad P(\alpha)=0.
~~~
Its logarithm is $O(dT+HT^2)$. Each candidate prime costs at most $d(X/p+1)$ bases in the interval. Split $y<p\le X$ into intervals $(S,2S]$ with $S\ge y$. In such an interval use $T=e^{-2m}\sqrt{2S}$. There are $O(dT+HT^2)$ candidates and their total exceptional fraction per polynomial is $O(d^2 e^{-2m}/\sqrt{S}+dH e^{-4m})$. For all $p>X$ taken together use $T=e^{-2m}\sqrt X$, count candidates by the same norm product, and use $1/p+1/X\le2/X$ per root. This gives the same bound with $S=X$. There are $O(m^2)$ intervals for fixed $C$, and at most $m3^m$ factors, so this second exceptional fraction is also $e^{-\Omega(m)}$. Thus every prime divisor of every $P(B)$ above $y$ has the asserted order for the surviving bases. In particular $R(p)>y^{1/3}$ for large $m$. Counting exceptions among integer bases and applying the prime number theorem on $[X,2X)$ gives the prime-base assertion.

At any such divisor the **entire width-$`m`$ binary partition** agrees with the native one. A signed difference $W$ with nonzero value at $\alpha$ has nonzero integral norm bounded by $m^d e^{(m-1)H}<y$, so it cannot vanish at that divisor. Native equalities descend directly. Conversely for any prime in (1), $p>m^{m-1}$ and $\mathop{\mathrm{ord}}_p(B)>2m^2$ for large $`m`$. The coefficient-matrix transfer theorem then identifies every noninjective width-$`m`$ partition at that prime with one from a nontorsion unit. In brief, monomial shifts of the signed collisions give an integral matrix whose rank identifies their common polynomial factor. A maximal nonzero minor has absolute value at most $m^{m-1}$, preserving rank modulo $p$. The order condition excludes cyclotomic factors of degree below $m$. This gives the lower bound in (1). A minimizing unit has a collision for large $m$, since the degree-ten benchmark gives $\lim m^{-1}\ln b_m\le\ln(1.1763)<1/5$. Its minimal polynomial is in the catalogue and the large-prime-divisor argument supplies equality. [Proof of coefficient-matrix transfer](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#transferring-all-equalities-at-one-multiplier)

For a prime retained in (2), use this same transfer at width $m$. Rational independence of the first $d$ powers and the native support bound $\ln Y_m(\alpha)\ge m(1-e^{-2H})/2$ give $d\le m/(5\ln2)$ and $H\le\frac12\ln(5/3)$. The degree bound holds since $d\ge m$ would make all $2^m$ words distinct. For $n=n_p$ and $p>y$, monotonicity of $\ln n/n$ gives
~~~math
           \frac{d\ln n}{n}\le \frac1{10}+o(1),\qquad
                   d\ln n+(n-1)H<\ln p .
~~~
The first estimate uses $n\ge2m\ln m/\ln2$, and the error is uniform in $p$. Thus the norm argument preserves the whole partition also at width $n$. Its growth per site is at least the native limiting rate of that unit, hence at least $h_*$. At a prime realizing $b_m$, partition the $n$ sites into blocks of at most $m$ sites. There are at most $b_m^{\lceil n/m\rceil}$ possible sums. This gives the upper bound of (2). [Native support bound and norm transfer](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths)

For a formulation involving only a finite prime-factor list, form the nonzero integer
~~~math
 \mathcal D_m(B)=\prod_{\substack{W=\sum_{j\lt m}w_jT^j,\ w_j\in\{0,1,-1\}\\ W(0)\ne0}} |W(B)| .
~~~
Here the product runs over coefficient words, with leading zeros allowed. Its prime divisors give a finite list of **candidates**. To obtain the primes for the full-width test, keep precisely the divisors $p$ with $y<p\le U$, $p\nmid B$, $`\mathop{\mathrm{ord}}_p(B)>R(p)`$ and $`Y_m(B;p)\le e^{m/5}`$. Indeed the prefix inequality forces a collision. Removing the initial monomial from its signed difference preserves vanishing modulo $`p`$ and exhibits a factor of $`\mathcal D_m(B)`$ divisible by $`p`$. Conversely each retained divisor meets all conditions of (2). For the width-$`m`$ minimum (1), the size and order conditions alone suffice on the candidate list because every minimizing prime also has a prefix collision. Taking prime divisors of nonzero differences of ordinary base-$`B`$ integers with $`m`$ binary digits gives the same candidate divisors coprime to $`B`$. Thus a sufficient purely finite assertion is that, for some $`c>0`$ and arbitrarily large $`m`$, at least an $`e^{-o(m)}`$ fraction of $`B`$ in the stated interval give $`Y_{n_p}(B;p)\ge e^{c n_p}`$ at every retained prime. Such a proportion intersects the proven set of good bases. Formula (2) then gives $`h_*\ge c`$. Conversely if $`h_*>0`$ the assertion holds for a proportion tending to one. A version with an explicitly prescribed power of two gives a different order cutoff. [Prescribed dyadic multiplier](a-prescribed-power-of-two-for-the-worst-ordinary-subset-sums.md)
