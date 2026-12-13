# How many disjoint signed representations lift from one prime cycle

At a prime $p$ put $n=\lceil\log_2p\rceil$. Fix $x\in\mathbb F_p^\times$ of order greater than $(\log p)^2$. A row is an equation $1=\sum_{j\in S}\epsilon_j x^j$ with $`S\subset\{1,\ldots,n-1\}`$ and $`\epsilon_j\in\{-1,1\}`$. A packing consists of rows with pairwise disjoint supports. To lift a row to $\alpha$ means that exactly the same exponents and signs give an equality at $\alpha$.

* Given any integer function $m=m(n)\to\infty$ with $m\le n-1$, outside $\exp(o(n))$ exceptional primes at each width, every packing of $k\ge m$ rows lifts at least $k-m+1$ of them simultaneously to one nontorsion algebraic unit marked by $x$. The discarded rows can be taken to be the ones with more than $(n-1)/m$ sites. The function $m$ can tend to infinity arbitrarily slowly.
* Outside a density-zero set of primes, every packing of at least 256 rows lifts all but at most four to a single such unit. The exceptional set at each width has size at most $2^{0.97n+o(n)}$.

The first-fit partition shows that a uniform bound on packing implies exponential growth for the original binary sums. These lifting estimates yield an equivalence of the uniform packing properties over prime fields and in characteristic zero. [First-fit partition](disjoint-one-sided-representations-of-one-in-a-slow-power-list.md)

## One anchor suffices

Let $N_n(a)=\sum_{j=0}^a 2^j\binom{n-1}{j}$ for integer $0\le a\le n-1$. It bounds the number of possible polynomials $F(T)=1-\sum_{j\in S}\epsilon_j T^j$ of weight $|S|\le a$. Fix integer caps $a,b$. There are at most

```math
               O(n\log(2n))\,N_n(a)N_n(b)                              \tag{1}
```

exceptional width-$`n`$ primes with the following uniform statement outside them. Whenever there is an anchor row $F(x)=0$ of weight at most $a$, every row of weight at most $b$ that holds at $x$ holds at *each* irreducible factor $P$ of $F$ marked by $P(x)=0$. In this statement holding at a factor means that the row polynomial is divisible by $P$ over the integers.

Indeed choose all possible anchors, sign-adjust to make them monic, and take each of their at most $n$ distinct monic irreducible factors $P$. These have constant term of magnitude one. For each possible weight-$`b`$ row $G$ not divisible by $P$, discard the prime divisors on this scale of the nonzero resultant $\mathrm{Res}(P,G)$. The elementary product formula over the complex roots of $P$ gives

```math
       |\mathrm{Res}(P,G)|\le(n+1)^{\deg P}M(P)^{\deg G}
              \le(n+1)^{3n/2} .                                       \tag{2}
```

Here $`M(P)\le M(F)\le\|F\|_2\le\sqrt{n+1}`$ by multiplicativity, Jensen's formula and Parseval. The integer in (2) has at most $O(\log(2n))$ prime divisors exceeding $2^{n-1}$. If $P(x)=G(x)=0$ their resultant vanishes modulo $p$, which proves (1). This counts pairs of polynomials, independently of how many rows the final packing has.

At a high-order mark every marked factor is noncyclotomic once $n$ is sufficiently large. If $P=\Phi_q$ then $x^q=1$ and $\varphi(q)\le n$. For primes $l\ge5$ one has $1-1/l\ge l^{-1/4}$. Euler's product for $\varphi$ therefore gives $\varphi(q)\ge q^{3/4}/3$, hence $q\le(3n)^{4/3}<(\log p)^2$ for large $n$.

## How many rows are retained

Put $a=b=\lfloor(n-1)/m\rfloor$. At most $m-1$ of the pairwise disjoint supports can exceed this cap, so a packing of size at least $m$ has an anchor and all its light rows lift together. The standard binomial bound gives $\log N_n(a)=O((n/m)\log(2m)+\log(2n))$, making (1) subexponential as claimed.

For the second assertion take $a=\lfloor(n-1)/256\rfloor$ and $b=\lfloor(n-1)/5\rfloor$. At most four supports exceed $b$, and 256 rows guarantee an anchor. If $H_2(t)=-t\log_2 t-(1-t)\log_2(1-t)$, then for $0<t<1/2$ one has $N_n(\lfloor(n-1)t\rfloor)\le2^{n(H_2(t)+t)+O(\log n)}$. In (1) the sum of the two exponents is

```math
        H_2(1/256)+1/256+H_2(1/5)+1/5<0.97.
```

More generally, any chosen exponent $\epsilon>0$ for the number of exceptional primes can be achieved with a constant bound on the number of lost rows: choose $r$ so large that $2[H_2(1/r)+1/r]<\epsilon$ and take both caps equal to $\lfloor(n-1)/r\rfloor$. A packing of at least $r$ then has at most $r-1$ discarded rows outside $O(2^{\epsilon n})$ width-$`n`$ primes.

## Equivalence for uniform packing bounds

The following two statements are equivalent.

1. There is a uniform upper bound on the number of disjoint one-sided signed representations of one, at every width and every nontorsion algebraic unit.
2. There is a uniform upper bound for the corresponding number at width $n=\lceil\log_2p\rceil$, at every mark of order greater than $(\log p)^2$ outside a density-zero set of primes.

The four-row loss gives the forward implication, absorbing packings of size below 256 into the constant. In fact the exceptional sets can have any prescribed positive power exponent, by adjusting the uniform constant as above. Conversely take a fixed unit $\alpha$ and any finite packing there. All its signed equations reduce at every completely split prime in the splitting field of its minimal polynomial. These primes have positive density, and the fixed width of the packing fits within the natural binary width for all sufficiently large primes. Up to $X$, primes at which a reducing root can have order at most $(\log p)^2$ divide one of the nonzero integers $N(\alpha^l-1)$ with $l\le(\log X)^2$. For this fixed $\alpha$ their combined logarithmic absolute norm is $O_\alpha((\log X)^4)$, which also bounds the number of their prime divisors. Thus some completely split prime both has the required order and avoids the density-zero exceptions in statement 2. Its bound applies to the original packing. [Chebotarev density theorem](https://encyclopediaofmath.org/wiki/Chebotarev_density_theorem)

This equivalence applies to the packing property itself. A uniform bound on that property would imply the desired prime growth bound. Exponential growth alone has not been shown to bound the packing number at an arbitrary high-order mark.
