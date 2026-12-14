# Quadratically many slow multipliers at the natural prime width

Write $a(p)=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ and $`Y_j(x)=|\{\sum_{i<j}e_ix^i:e_i\in\{0,1\}\}|`$. Fix $c>0$. Suppose $Y_{a(p)}(x)\ge e^{ca(p)}$ fails at arbitrarily large primes for multipliers of order at least $\lceil\log_2p\rceil$. **For every $\eta>0$, every sufficiently large dyadic interval $(X,2X]$ then contains $\gg_{c,\eta}X/(\log X)^{1+\eta}$ primes at each of which $\gg_{c,\eta}a(p)^2$ distinct multipliers satisfy**

~~~math
         \sqrt p<\mathop{\mathrm{ord}}_p(y)\le(p-1)/2,
                    \qquad Y_{a(p)}(y)< e^{ca(p)} .
~~~

At each such prime they are the full sets of $`s`$th roots of a single residue $z$ for every $1\le s\le T$, with $T\gg_{c,\eta}a(p)$. The earlier quadratic count used a designated splitting prime selected separately for each requested width. At the natural width, the earlier linear bound permits any density-zero set of discarded primes. Here the quadratic count has a quantified, potentially vanishing proportion of primes in every dyad. [Designated-prime quadratic count](../2026-12-09/a-quadratic-count-of-slow-multipliers-in-one-split-cyclic-group.md) · [Natural-width linear count](a-linear-exception-count-for-binary-subset-sums-in-prime-fields.md)

## Splitting simultaneously for all the powers

A failed exponent supplies a fixed nontorsion algebraic unit $\alpha$ of minimal polynomial $P$ and an integer $N_0$ such that $Y_j(\alpha)<e^{cj}$ for every $j\ge N_0$. Indeed the exact width transfer and subadditivity identify the admissible positive exponents with those at most the infimum of the native limiting rates. Let $d=\deg P$. [Fixed-source characterization, including the endpoint](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

Put $a_X=\lfloor\log_2\lceil\log_2 X\rceil\rfloor$, $T=\lfloor\lambda a_X\rfloor$ and $`L=2\,\mathrm{lcm}(1,\ldots,T)`$, with a fixed $0<\lambda<1/(N_0+1)$ to be chosen small below. Throughout the dyad $a_X\le a(p)\le a_X+1$. Let $E$ be the splitting field of $P(Z^L)$ and $g=[E:\mathbb Q]$. Chebyshev's estimate for the prime powers gives $\log L=O(T)$. Adjoining the roots of $P$, the $`L`$th roots of unity and one $`L`$th root of each root of $P$ gives $g\le d! L^{d+1}$. The only possible ramified primes divide $`L\,\mathrm{disc}(P)`$, by the binomial discriminants and the unit condition. The local different bound $v_{\mathfrak p}(\mathfrak D)\le e-1+e v_p(e)$ and $e\mid g$ give

~~~math
 \log|D_E|\le g\left(\log\mathop{\mathrm{rad}}|L\,\mathrm{disc}(P)|+\log g\right).
~~~

Every quadratic subfield has conductor at most $`8\,\mathop{\mathrm{rad}}|L\,\mathrm{disc}(P)|`$. Thus $g$, $\log|D_E|$ and these quadratic conductors are all at most $\exp(O_P(T))$.

Let $\delta=1-(1+\log\log2)/\log2>0$ be Ford's divisor exponent. Fix $0<\epsilon<\min(\eta,\delta/2,1/4)$. Since $a_X=(\log\log X)/\log2+O(1)$, taking $\lambda$ small in terms of $P,N_0,\epsilon$ makes all three bounds at most $(\log X)^\epsilon$ for large $X$. Effective Chebotarev for the identity class now gives $\gg X/(g\log X)$ completely split primes in the dyad. Indeed $g(\log|D_E|)^2=o(\log X)$ and its exponential error $O(X\exp(-c_0\sqrt{\log X/g}))$ is negligible. If an exceptional zero $\beta$ satisfies $1-\beta\ge 1/(4\log|D_E|)$, its term is negligible as well. Otherwise Stark's theorem for a normal extension places it in a quadratic subfield of conductor $f$. The effective quadratic estimate $1-\beta\gg f^{-1/2}(\log(2f))^{-2}$ again makes $(1-\beta)\log X$ grow as a positive power of $\log X$. This justifies the dyadic lower bound with the field varying. [Effective Chebotarev, Theorem 3.6](https://mypage.concordia.ca/mathstat/cdavid/PAPERS/WIN2-conm12146.pdf#page=7) · [Stark's quadratic subfield theorem](https://gaati.org/zykin/zykin/2005_BS.pdf#page=4) · [Quadratic zero estimate from the class number formula](https://publications.ias.edu/sites/default/files/lecYW.pdf#page=64)

## Large orders and the exact quadratic count

Exclude the primes where any residue root $z$ of $P$ has order at most $B=\sqrt X/\log X$. Each divides the product of the nonzero resultants of $P$ with $Z^j-1$, $1\le j\le B$. Their total logarithmic absolute value is $O_P(B+B^2)$, so this removes $O_P(X/(\log X)^3)$ primes above $X$. Next discard primes such that $p-1$ has a divisor in $(B,\sqrt{2X}]$. Cover the interval by $O(\log\log X)$ intervals $(y,2y]$ with $B\le y\le\sqrt{2X}$. Ford's Theorem 6 for shifted primes at $2X$, together with his Corollary 2, bounds the count per interval by $O(X/(\log X)^{1+\delta})$. Both exclusions together are $o(X/(g\log X))$. Hence at the remaining split primes every residue root has order greater than $\sqrt p$. [Ford, Theorem 6 and Corollary 2](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf)

Choose one such $z$. Complete splitting and separability give $L\mid p-1$ and make $z$ an $`L`$th power. Since $2s\mid L$, exactly $s$ distinct elements satisfy $y^s=z$, and all are squares: squaring maps the $2s$ roots of $Z^{2s}=z$ two-to-one onto them. Their orders are at least $\mathop{\mathrm{ord}}_p(z)>\sqrt p$ and divide $(p-1)/2$. The lists for different $s$ are disjoint because a common element would have order at most the difference of the two exponents.

For each $y$, partition the $a(p)$ sites by index modulo $s$. Every nonempty class reads consecutive powers of $z$ up to a common scalar, and each length $j$ is at least $\lfloor a(p)/T\rfloor\ge N_0$. Reduction from $\alpha$ to $z$ preserves all native binary equalities. The product of the class cardinalities is therefore strictly less than $e^{ca(p)}$ and bounds $Y_{a(p)}(y)$ above. This yields exactly $T(T+1)/2$ distinct multipliers in these lists. There are $\gg X/(\log X)^{1+\epsilon}$ remaining primes.

Consequently the full exponent $c$ holds if and only if the exceptional multiplier count in the displayed order interval is $o(a(p)^2)$ at the tested primes after removing $O(X/(\log X)^{1+\eta})$ primes in every large dyad, for some fixed $\eta>0$. It even suffices to test primes $p\equiv1$ modulo $\mathrm{lcm}(1,\ldots,\lfloor\sqrt{a(p)}\rfloor)$, since eventually $T\ge\sqrt{a(p)}$ at all the constructed primes. The strict inequality $\epsilon<\eta$ ensures that the discarded primes cannot contain the whole constructed set. A uniform positive exponent for all eligible multipliers remains open.
