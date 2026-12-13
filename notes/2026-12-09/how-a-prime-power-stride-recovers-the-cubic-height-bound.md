# A cubic height bound at prime-power strides

Let $\gamma$ be a nontorsion algebraic unit whose minimal polynomial has exponent gcd one. For an integer $k\ge2$, let $q$ be its largest prime factor, write $k=q^r m$ with $q\nmid m$, and put $D=[\mathbb Q(\gamma^k):\mathbb Q]$. Write $H(x)=\ln M(x)$ and $v(u)=(\ln\ln(5+u)/\ln(3+u))^3$. With an absolute implied constant,

$$
 H(\gamma^k)\gg q^r v(D).
$$

In particular the numerator is the entire stride for every prime power, including powers of two. For odd $q$ the proof also works whenever $q\nmid\varphi(m)$, even if $q$ is smaller than another prime dividing $k$. Only ordinary [Dobrowolski](https://doi.org/10.4064/aa-34-4-391-401) is needed for the height estimate.

## A root-of-unity twist in the smaller field

Put $F=\mathbb Q(\gamma^k)$ and $L=F(\mu_k)$. Then $\gamma\in L$. Indeed $L(\gamma)$ splits $T^k-\gamma^k$ over $L$. Its Galois group embeds by $\sigma\mapsto\sigma(\gamma)/\gamma$ in $\mu_k$. If the image has order $h$, the rational conjugates of $\gamma$ contain $\gamma\mu_h$. Conjugation carries $\mu_h$ onto itself, so the entire set of conjugates is stable under multiplication by $\mu_h$. Its monic minimal polynomial has nonzero constant term and therefore belongs to $\mathbb Q[T^h]$. Primitivity forces $h=1$.

Write $G=\operatorname{Gal}(L/F)\subseteq(\mathbb Z/k\mathbb Z)^\times$ and set $x=\gamma^m$. For $\sigma\in G$, the quotient $c(\sigma)=\sigma(x)/x$ lies in $\mu_{q^r}$ and satisfies $c(\sigma\tau)=c(\sigma)\sigma(c(\tau))$. The kernel of $G\to(\mathbb Z/q^r\mathbb Z)^\times$ acts trivially on $\mu_{q^r}$ and has order dividing $\varphi(m)$. Every prime divisor of $m$ is smaller than $q$, so $q\nmid\varphi(m)$. The restriction of $c$ to the kernel is a homomorphism to a $q$-group and is trivial. Hence $c$ descends to a cocycle on the image $J$.

For odd $q$, $J$ is cyclic. Choose a generator $u$ of order $t$. In additive coordinates on $\mu_{q^r}$, let $z$ be its cocycle value. The relation $u^t=1$ gives $(1+u+\cdots+u^{t-1})z=0$ modulo $q^r$. We claim $z=(u-1)w$ modulo $q^r$. This holds immediately if $J$ is trivial or $u-1$ is a unit. Otherwise choose an integer representative with $s=v_q(u-1)$ in $[1,r-1]$. The binomial formula gives $v_q(u^{q^i}-1)=s+i$, so $t=q^{r-s}$ and the displayed geometric sum has valuation $r-s$. Thus $q^s$ divides $z$, proving the claim. Twisting $x$ by the inverse of the root of unity with exponent $w$ produces $\beta\in F$ with $h(\beta)=m h(\gamma)$, where $h$ is the absolute logarithmic Weil height.

When $q=2$, the largest-prime hypothesis gives $m=1$. For $r=1$ the group $J$ is trivial. For $r\ge2$ take $J_0=\{u\in J:u\equiv1\pmod4\}$. It has index at most two in $J$ and is cyclic because the principal units modulo $2^r$ congruent to one modulo four form a cyclic group. For a nonidentity generator $u$ of $J_0$ one has $s=v_2(u-1)\ge2$. Squaring at each step gives $v_2(u^{2^i}-1)=s+i$, so the same norm calculation makes the cocycle a coboundary on $J_0$. After twisting, $x'=\xi x$ is fixed by $J_0$ and lies in an extension $F'/F$ of degree $t'\le2$. Set $\beta=N_{F'/F}(x')$. Every conjugate of $x'$ over $F$ differs from $x$ by a root of unity, since $x^k\in F$. Consequently $\beta/x^{t'}$ is a root of unity and $h(\beta)=t' h(\gamma)$.

In either case $\beta$ is nontorsion and has degree at most $D$. Dobrowolski gives $D h(\beta)\ge H(\beta)\gg v(D)$, since $v$ is decreasing up to an absolute factor. As $H(\gamma^k)=D k h(\gamma)$, the claim follows, with a factor of at most two for $q=2$.

## Consequence at the original binary width

For a primitive native label of degree at most the first signed return span $b$, the bound implies asymptotically full collision entropy at every stride $k=p^{o(1)}$ with $q^r v(b)\to\infty$, uniformly along the slow sequences on the common density-one set of good primes. In particular, for prime powers it suffices that $k v(b)\to\infty$. This follows by applying the [weighted modular transfer and native atom estimate](what-several-deficient-prime-strides-force-at-the-original-binary-endpoint.md) to $H(\gamma^k)\to\infty$. The unpowered word remains the case required for the conjecture.
