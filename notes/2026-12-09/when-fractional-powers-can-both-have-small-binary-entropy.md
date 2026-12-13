# When fractional powers can both have small binary entropy

Put $n=\lceil\log_2 p\rceil$. Let $u_n(x)$ be the collision probability for the sum of independent fair bits on the sites $1,x,\ldots,x^{n-1}$ in the prime field, and write $E_n(x)=-\ln u_n(x)$. The binary support $S_n(x)$ satisfies $\ln|S_n(x)|\ge E_n(x)$.

## Two multipliers on the same prime

For each fixed $A>0$, on a set of primes of density one the following holds simultaneously. Suppose $z,y\in\mathbb F_p^\times$ have orders greater than $2n^2$, and $y^v=z^u$ for integers $v>0,u\ne0$ with $\gcd(u,v)=1$. If

    C n ln⁴(2n) < max(|u|,v) ≤ nᴬ,

then

    Eₙ(z) + Eₙ(y) ≥ ln p − O_A(ln ln p).                                (1)

Here and below $C$ is an absolute constant. In the one-sided version with $v>C n\ln^4(2n)$, only $z$ needs the order condition. Signs and interchange of the two marks give the symmetric version. This concerns the sum of two marginal entropies on independent words. The estimate applies at each prime after $u,v,z,y$ have been selected.

Every nontorsion root $\alpha$ of a nonzero signed word of width $n$ is an algebraic unit of degree $d<n$ and logarithmic Mahler measure $H(\alpha)\le\tfrac12\ln n$. Indeed after removing the initial power of the variable and an overall sign, the word polynomial is monic with unit constant. Jensen's inequality and Parseval bound its measure by its coefficient Euclidean norm. Put $K=\mathbb Q(\alpha)$, and let $t$ be the largest divisor of the class of $\alpha$ in the free abelian group of units of $K$ modulo torsion. Thus $\alpha=\xi\gamma^t$ with a unit $\gamma\in K$ and a root of unity $\xi$. The absolute logarithmic Weil height satisfies

    H(α) = d t h_abs(γ) ≥ t H(γ) ≥ c t / ln³(2d).

The last inequality is the weak form of Dobrowolski's theorem, with small degrees absorbed into $c$. Hence $t\le C\ln^4(2n)$. Choose an integer homomorphism on the unit group modulo torsion taking $\alpha$ to $t$, by Bézout on its coordinates. If $\beta^v=\alpha^u$ in characteristic zero, $\beta$ is also a unit. Applying this homomorphism to the norm from $K(\beta)$ to $K$ gives $v\mid t[K(\beta):K]$, since $u,v$ are coprime. Consequently $ [\mathbb Q(\beta):\mathbb Q]\ge v/t$. [Dobrowolski, Acta Arithmetica 34 (1979)](https://doi.org/10.4064/aa-34-4-391-401)

Let $W,V$ be any two nonzero signed words of width $m$, where $m=n$ for a prime being tested. From $W$ remove powers of the variable, cyclotomic factors, and its leading sign. For any remaining irreducible factor $F$, take one root $\alpha$ and form

    G(T) = ∏_{σ:K→ℂ} (Tᵛ − σ(α)ᵘ).

This is monic integral of degree $dv$, also for $u<0$, and $H(G)=|u|H(\alpha)$ because $\alpha$ is a unit. If $v>Cm\ln^4(2m)$, every root of $G$ has degree greater than $m$, by the norm argument applied to each conjugate. Hence $\operatorname{Res}(G,V)$ is a nonzero integer of logarithmic magnitude at most $dv\ln m+(m-1)|u|H(\alpha)$, using the pointwise upper bound for $V$ at the roots of $G$. A cyclotomic factor of $W$ has root order $j\le2m^2$ since $\varphi(j)\ge\sqrt{j/2}$. Its reduction has order dividing $j$. If at a tested prime $W(z)=V(y)=0$ with $z$ of larger order, some retained $F$ satisfies $F(z)=0$. Reduction $\alpha\mapsto z$ then gives $G(y)=0$ from $y^v=z^u$, for instance by reducing the product defining $G$ at a place extending this reduction. Thus that prime divides our nonzero resultant. For any fixed nonzero $W,V$, summing the displayed log bound over their at most $m$ possible first factors and all $0<|u|,v\le m^A$ shows that at most $m^{O_A(1)}$ dyadic primes can occur.

On $X<p\le2X$, $m=n$ takes at most two values. Independently draw each of $W,V$ as the coefficientwise difference of two independent uniform $m$-bit words. Either polynomial vanishes identically with probability $2^{-m}$ individually. For each allowable prime of width $m$, choose a pair of marks and a fraction that maximize $(u_m(z)-2^{-m})(u_m(y)-2^{-m})$ in the one-sided range above, assigning zero if the range is empty. This product is the probability of the two nonzero-word vanishing events for those specific marks. Taking expectations in the preceding deterministic prime count yields

    Σ_{X<p≤2X} max (uₙ(z)−2⁻ⁿ)(uₙ(y)−2⁻ⁿ) ≤ (ln X)^{O_A(1)}.

There are at most $O(X/\ln^2 X)$ primes where that maximum exceeds $X^{-1}(\ln X)^{C_A}$ for a sufficiently large constant $C_A$. Adding back the diagonal costs at most $2\cdot 2^{-n}\le2/p$. This proves $1$ and its density assertion.

For example, fix $0<\delta<1/2$. On the same primes consider any $g\in\mathbb F_p^\times$ and all positive exponents $a\le n^A$ such that $g^a$ has order greater than $2n^2$ and $ |S_n(g^a)|\le p^\delta$. For two such exponents the reduced numerator and denominator of their quotient are both at most $C n\ln^4(2n)$: the corresponding powers satisfy $1$ otherwise. The theorem of Balasubramanian and Soundararajan asserts that among $M$ distinct positive integers some ordered pair has $a_i/\gcd(a_i,a_j)\ge M$. Therefore there are at most $C n\ln^4(2n)$ eligible exponents, simultaneously over all $g$ and all element orders in this range. The [archived progression bound](slow-generators-in-short-multiplicative-progressions-at-any-order.md) treats much longer progressions and saves more at vanishing rank density, for one prescribed order. [Balasubramanian and Soundararajan, Theorem 1.1](https://matwbn.icm.edu.pl/ksiazki/aa/aa75/aa7511.pdf)

## A linear family of slow generators with fast product quotients

The same prime count has a stronger one-mark form for a fixed finite list of nontorsion algebraic units. In the preceding notation let $T$ be the maximum of their fixed divisibilities $t$. For a fixed $A$, outside density-zero exceptions every reduction $z$ of any of them and every $y^v=z^u$ with $\gcd(u,v)=1, Tn<v\le n^A, 0<|u|\le n^A$ satisfy

    Eₙ(y) ≥ ln p − O_{A,list}(ln ln p).                                    (2)

In the prime count take the first polynomial from the finite list of minimal polynomials, without randomizing it. The resultant against a nonzero second word stays nonzero at $v>Tn$. Its size has the same polynomial bound on its logarithm. Averaging over the second word alone gives $2$.

Suppose now that Lehmer fails. Fix $0<\eta,\delta<1$, and a positive integer $k$. On a positive lower proportion of primes in each sufficiently large dyad there is a set $A_p$ of at least $c_{\eta,\delta,k}\ln p$ distinct generators of one order $q>p^{1-\eta}$, each with $ |S_n(y)|\le p^\delta$. Whenever $U,V$ are unequal products of exactly $k$ elements of $A_p$, allowing repetitions,

    Eₙ(U/V) ≥ ln p − O_{η,δ,k}(ln ln p),    ordₚ(U/V) > p^{1−η}.            (3)

The same conclusion covers equal counts less than $k$ by padding the products. The quotient in $3$ has its own single original binary word at width $n$. Its order may differ from $q$.

Take a finite list of sources with small enough measure, supplying a reduction $z$ of order $q>p^{1-\eta/2}$ on a lower dyadic proportion $\sigma>0$, by the [near-full-order seed theorem](testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md). The same theorem gives $m_0$ uniform on the list such that $\ln|S_m(\alpha)|\le(\delta\ln 2/2)m$ for $m\ge m_0$. Choose fixed $a,\epsilon>0$ with $a+\epsilon<1/(2m_0)$, $a+\epsilon<1/4$, and $k\epsilon/a^2<1/(2T)$. Put $N=\lceil\log_2 X\rceil$. Take $b\in[aN,(a+\epsilon)N]$ coprime to $p-1$ and $y_b=z^{b^{-1}\bmod q}$. These are distinct generators. Splitting the original positions modulo $b$ bounds $\ln|S_n(y_b)|\le(\delta\ln2/2)(n+b)<\delta\ln p$ as in the seed theorem.

For completeness the coprime-denominator sieve works inside this narrow interval. Put $c_L=\prod_{\ell\le L}(1-1/\ell)$, over primes. Periodicity gives at least $c_L\epsilon N-O_L(1)$ eligible integers before sieving prime divisors of $p-1$ above $L$. These remove at most $ (a+\epsilon)N\sum_{\ell\mid p-1,\ell>L}1/\ell$. The dyadic prime mean of this sum is $O(1/L)$, by the Brun–Titchmarsh estimate in the seed theorem. Since $c_L\gg1/\ln(2L)$, take $L$ large and fixed so that, except on at most a fraction $\sigma/2$, the lost count is at most $c_L\epsilon N/2$. Thus $A_p=\{y_b\}$ has the stated size. We may also restrict to the density-one primes from $2$.

For $U/V\ne1$ the rational difference $D=\sum_{i=1}^k1/b_i-\sum_{i=1}^k1/c_i=u/v$ is nonzero in lowest terms, with $v>0$. All denominators are invertible modulo $q$, so $(U/V)^v=z^u$ and $\gcd(v,q)=1$. We have $ |D|\le k\epsilon/(a^2N)<1/(Tn)$, hence $v>Tn$; also $v\le[(a+\epsilon)N]^{2k}$ and $ |u|\ll_k N^{2k}$. Equation $2$ gives $3$, and $\operatorname{ord}_p(U/V)=q/\gcd(q,u)>p^{1-\eta}$ at all sufficiently large retained primes.

There are at least $c_k(N/\ln N)^{2k}$ distinct quotients in $3$. Indeed, in the fixed interval for $b$ the prime number theorem supplies $\gg N/\ln N$ prime denominators. The mean number of those dividing $p-1$ is $O(1/\ln N)$ by dyadic Brun–Titchmarsh, so deleting density-zero primes leaves them all available. Take disjoint $k$-subsets of prime denominators on either side. If two signed sums of reciprocals agree in the rationals, reducing their cleared difference modulo each denominator shows equality of every signed coefficient. A nonzero difference has numerator $O_k(N^{4k})<q$, so equality modulo $q$ likewise forces equality over the rationals. Counting the disjoint choices proves the claim. The individual slow-generator count remains linear; $3$ shows why a fast multiplicative quotient, even throughout every fixed product level, can coexist with that many slow generators.
