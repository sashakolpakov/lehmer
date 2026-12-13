# When every short period fails to remove disjoint binary representations

Let $n=\lceil\log_2p\rceil$ and fix $0<c<1$. Write $U=\lfloor c\ln n\rfloor$. There are $\gg_c X/(\ln X\,\ln U)$ primes in every sufficiently large dyad $(X,2X]$ with a multiplier $x$ of order greater than $\sqrt p$ having the following two properties. In dyadic estimates one may use the larger of the two possible widths in $U$, with the same conclusions for each actual width.

* The full word contains at least $n/5-o(n)$ sites whose binary sums are distinct.
* For **every** $1\le q\le U$ and every nonempty $q$-periodic selection of positions, with any fixed signing on its residue classes, the retained list has at least $\exp(\Omega_r(n^{1-c-o(1)}))$ distinct nonzero values with $r$ disjoint equal-size representations, for every fixed $r\ge2$ and all sufficiently large $X$ depending on $r$. One common size works across the values for each mask.

There is a complementary positive-density result. For every $\varepsilon>0$, on a positive lower proportion of every sufficiently large dyad one multiplier of order greater than $\sqrt p$ satisfies the first assertion and the second assertion for at least $(1-\varepsilon)U$ of the periods. The positive lower proportion can depend on $\varepsilon$. Both statements concern a fast original binary word. They exhibit the cost of a restriction on the periods of its masks.

## The order after removing small divisors

Use $\eta=-\lambda$ where $\lambda=1.17628\ldots$ is Lehmer's degree-ten Salem number, $K=\mathbb Q(\lambda)$, and $H=\ln\lambda<0.17$. The free-unit class of $\eta$ is primitive. In particular $\lambda$ is a nonsquare in $K$, as witnessed by its simple nonsquare reduction $17$ modulo $23$. The real place rules out squares $-1$ and $-\lambda$. Consequently $K(i,\sqrt\eta)/K$ is biquadratic. The polynomial of $\lambda$ is $P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. Its discriminant, obtained as $-\operatorname{Res}(P,P')$, is $s^2$ with $s=36497$ prime. The splitting field of $P(-T^2)$ and its compositum with $\mathbb Q(i,\zeta_s)$ are unramified away from $2,s$, by the discriminant formula for a square substitution and the unit constant coefficient. [Primitive unit and radical degree](the-least-period-that-removes-repeated-nonzero-subset-sums-in-a-radical-family.md#independence-of-the-residue-classes)

Count degree-one prime ideals of $K$ with underlying prime $p\in(X,2X]$ for which $p\equiv3\pmod4$, $\eta$ is a square at the marked place, and $p\not\equiv1\pmod s$. Denote their Chebotarev mean by $a$, in units of $\Pi_X=\operatorname{Li}(2X)-\operatorname{Li}(X)$. The first two conditions give mean $1/4$ over $K$, and prime ideals of higher residue degree contribute $O(\sqrt X)$ on a dyad. Imposing the last condition loses at most $10/(s-1)$ by counting rational primes in that progression with at most ten degree-one places each. Equivalently the count is a nonnegative class function of rational Frobenius in the fixed normal field just described, since it counts the roots fixed with a specified square condition. Thus $a\ge1/4-10/(s-1)$.

Further require $p\not\equiv1\pmod\ell$ for every odd prime $\ell\le U$ other than $s$. Let $S_U$ be this set of primes $\ell$. Inclusion–exclusion gives a pair count of

$$
 (a+o(1))\Pi_X\prod_{\ell\in S_U}\left(1-\frac1{\ell-1}\right).
$$

Indeed every sieve modulus divides $\prod_{\ell\in S_U}\ell\le\exp(O(U))=(\ln X)^{O(1)}$ and is coprime to the fixed field discriminant. For each conjugacy class the density in the congruence $p\equiv1\pmod d$ is its ordinary density divided by $\varphi(d)$. The sum of the absolute errors over all these moduli is $O_A(X/(\ln X)^A)$ for every fixed $A$, by the fixed-field Chebotarev–Bombieri–Vinogradov theorem and partial summation. The bound suffices for exact inclusion–exclusion. [Thorner, Theorem 1.1](https://arxiv.org/pdf/1405.5486#page=3)

At every retained place $z=\eta\bmod\mathfrak p$ has odd order since $z$ is a square and $p\equiv3\pmod4$. Its order is coprime to $M=\operatorname{lcm}(1,\ldots,U)$, since $p-1$ has no odd prime divisor at most $U$. A place with order at most $\sqrt p$ therefore charges $\ln X$ to the logarithm of the product of $|N_{K/\mathbb Q}(\eta^j-1)|$ over $j\le B=\sqrt{2X}$ coprime to $M$. Distinct places above the same $p$ charge distinct prime-ideal factors. Each summand is at most $jH+10\ln2$. Put $W_U=\prod_{\ell\le U}(1-1/\ell)$ over primes. Summing $j$ by inclusion–exclusion yields

$$
 \sum_{j\le B,\ (j,M)=1}j=\tfrac12 B^2W_U+O(B2^{\pi(U)}).
$$

Here every squarefree divisor $d$ of $M$ is less than $B$, and the sum over multiples of $d$ is $B^2/(2d)+O(B)$. The upper bound on the low-order count is consequently $(H+o(1))\Pi_X W_U$. The ratio of the odd-prime sieve product to $W_U$ is at least

$$
 2\prod_{\ell>2}\left(1-\frac1{(\ell-1)^2}\right)
 \ \ge\ 2\prod_{j\ge1}\left(1-\frac1{(2j)^2}\right)=\frac4\pi.
$$

The factor omitted at $s$ increases the ratio. Since $4a/\pi>0.31>H$, at least $(4a/\pi-H-o(1))\Pi_XW_U$ degree-one pairs have order greater than $\sqrt p$. Mertens' product theorem and the bound of ten pairs per prime give the asserted dyadic prime count. The congruence exclusions themselves have density tending to zero as $U$ grows.

## A fast multiplier and all of its tested masks

For each good pair take $x=z^{M^{-1}\bmod\operatorname{ord}(z)}$. Then $x^M=z$ and $\operatorname{ord}(x)=\operatorname{ord}(z)>\sqrt p$. More generally consider any $x^m=z$ with $m\le n^{c+o(1)}$. Primitivity of $\eta$ gives degree $10m$ and log Mahler measure $H$ to the minimal polynomial $P(-T^m)$ of any $\alpha^m=\eta$. In fact a relative norm gives $m\mid[\mathbb Q(\alpha):K]$, which is at most $m$. At width $n$, a binary difference nonzero at $\alpha$ has log absolute norm at most $10m\ln n+(n-1)H<\ln p$. All binary equalities thus lift from $x$ to $\alpha$: a common root of $P(-T^m)$ and a difference word modulo $p$ forces divisibility of their resultant by $p$, without a discriminant restriction. Keeping $a+mj$ with $0\le a<m$ and $5\mid j$ gives at least $n/5-O(m)$ dissociated sites. Indeed $1,\ldots,\alpha^{m-1}$ are independent over $K$, and $|\eta|^5>2$ gives dominance separately within each lane.

If $q\mid m$, a nonempty $q$-periodic mask has some retained $0\le a<q$, and the sites $a+mj$ in it have constant sign. Their sums are scaled binary sums at $\eta$, reduced at $z$. At this fixed negative Salem unit, for each fixed $r$ there are $\exp(\Omega_r(\lfloor n/m\rfloor))$ distinct nonzero endpoints on a single size layer with $r$ disjoint representations. Reduction preserves the distinct endpoints by the same norm bound, or directly in $K$. For $m=M$, the prime number theorem gives $\ln M=(1+o(1))U$, and every tested $q$ divides $M$. This proves the first result. [Equal-size representations at the negative Salem unit](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md)

## Almost all periods on a positive fraction of primes

Fix $L$ containing the prime $s$ and sufficiently large in terms of $\varepsilon$. Choose $C=\prod_{\ell\le L}\ell^{v_\ell}$ over primes so that $\sum_{\ell\le L}\ell^{-v_\ell-1}<\varepsilon/2$. Put $F=\mathbb Q(\eta^{1/C})$, denoting any one chosen root by $w_0$. This field has degree $d_C=10C$, the log Mahler measure of $w_0$ is $H$, and its normal closure is unramified outside primes at most $L$. The latter follows from the discriminant of $P(-T^C)$, or successively from the discriminants of $T^C-\sigma\eta$ and pairwise resultants between these polynomials. The prime ideal theorem gives $(1+o(1))\Pi_X$ degree-one places of $F$ in the dyad, with no more than $(H+o(1))\Pi_X$ of order at most $\sqrt p$ for $w_0$, by the same norm-product estimate over all $j\le\sqrt{2X}$.

Over the degree-one places, the dyadic mean of $\sum_{L<\ell\le U,\ \ell\mid p-1}1/\ell$ tends to $\sum_{\ell>L}1/[\ell(\ell-1)]$, with primes understood in both sums. For each fixed $\ell>L$, disjoint ramification makes the conditional progression density $1/(\ell-1)$. Beyond any fixed cutoff $T>L$, bound rational primes by Brun–Titchmarsh, counting at most $d_C$ places each. This costs $O(d_C\sum_{\ell>T}1/[\ell(\ell-1)])$, since $U\le(\ln X)^{O(1)}$. First let $X$ then $T$ tend to infinity with $C$ fixed. Choose $L$ so the limiting mean is less than $\varepsilon(1-H)/8$. Markov's inequality now leaves a positive fraction of all degree-one places simultaneously having order greater than $\sqrt p$ and sum at most $\varepsilon/2$. Dividing by $d_C$ gives a positive lower dyadic prime fraction.

At such a place let $w$ reduce $w_0$, take $D_0$ to be the largest divisor of $M$ coprime to $p-1$, and set $m=CD_0$, $x=w^{D_0^{-1}\bmod (p-1)}$. Then $x^m=w^C$ reduces $\eta$ and $\operatorname{ord}(x)=\operatorname{ord}(w)$. If $q\le U$ does not divide $m$, it is divisible by some $\ell^{v_\ell+1}$ for $\ell\le L$, or by some $\ell>L$ dividing $p-1$. Counting multiples gives at most $\varepsilon U$ exceptions. The bound $m\le CM\le n^{c+o(1)}$ gives the stated uniform rank and multiplicity estimates on all remaining periods.

## Sharp leading constant for the shortest period in this radical family

On a native $n$-site word at $\alpha^m=\eta$ let $q_*(n,m)$ be the least period of an unsigned mask retaining at least $n/9$ sites and having distinct binary sums. The same definition applies to a reduction whose original binary partition is faithful. Then

$$
 \sup_{m\ge1}q_*(n,m)=(1+o(1))\ln n
$$

for native words. On $\gg X/(\ln X\,\ln\ln n)$ primes per dyad a faithful reduction attains the same asymptotic. The conclusion also holds if distinct binary sums are relaxed to at most one nonzero repeated target per cardinality layer.

Indeed, for $m\ge n$ the first $n$ sites are a subset of a basis over $K$, so the full native word is dissociated. Otherwise some prime $q\ge5$ of size at most $(1+o(1))\ln n$ does not divide $m$. This follows uniformly by applying the prime number theorem to the product of primes between $5$ and $(1+\varepsilon)\ln n$ for each fixed $\varepsilon>0$. Along the single $m$-step cycle modulo $q$, retain $\lfloor q/5\rfloor$ residues spaced by at least five including the wrap. A translate contains at least $(\lfloor q/5\rfloor/q)n\ge n/9$ sites. In each native lane the powers of $\eta$ then have exponent gaps of at least five, so every leading term of a signed relation would dominate the earlier terms. The basis over $K$ gives a dissociated mask at every finite width. [Periodic construction](the-least-period-that-removes-repeated-nonzero-subset-sums-in-a-radical-family.md#the-period-test)

For the reverse estimate let $U$ be the largest integer such that $M=\operatorname{lcm}(1,\ldots,U)\le n/(\ln n)^2$, using the smaller of the two possible dyadic widths when necessary. Then $U\sim\ln n$ by the prime number theorem for $\ln M$. The preceding rough-order sieve still applies since the squarefree sieve moduli are at most $M\ll\ln X$. The radical norm bound now has $10M\ln n=o(n)$, and every period $q\le U$ leaves one full $\eta$-lane of length at least $\lfloor n/M\rfloor\gg(\ln n)^2$. Its mask has at least $\exp(\Omega_r((\ln n)^2))$ nonzero repeated values on one common layer for every fixed $r$. The same proof holds natively at every width. This identifies the sharp first-order period requirement within the radical family and its faithful reductions.
