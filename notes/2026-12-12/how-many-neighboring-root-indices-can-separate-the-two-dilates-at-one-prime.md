# How many neighboring root indices can separate the two dilates at one prime?

Take $n=\lfloor\log_2 p\rfloor$ and $m=\lfloor n/2\rfloor$. Write $A_j(z)$ for the ordinary subset sums of the first $j$ powers of $z$, including zero. For each mark $y$ of odd order let $x$ be its square root of the same order. With $S=A_m(y)$ consider the three conditions
```math
     |S|\lt e^{am},\qquad |S+xS|=|S|^2,\qquad
                   |S+y^mS|\le e^{-cm}|S|^2 .                       \tag{1}
```

If Lehmer fails, then for every $a>0$ there are fixed $0<u<v$, $c>0$, and $\eta>0$ with the following property. In every sufficiently large dyad a proportion at least $\eta$ of its primes admit **one** mark $\xi$ of odd order greater than $p^{1/3}$ for which (1) holds at **every** $y$ given by
```math
                 y^q=\xi,\qquad un\le q\le vn,\qquad (q,p-1)=1.
```
The root is unique and has the same order as $\xi$. Constants can be chosen so that on these primes the interval contains at least $\eta n$ odd integers $q$ for which **both** $q$ and $q+2$ are eligible indices. All the resulting marks from distinct indices are different. Hence a uniform bound $o(\log p)$ on the number of marks satisfying (1), even within each individual odd-order subgroup and along a density-one set of primes, would suffice to prove the gap for a fixed positive $a$ if the bound holds for every fixed $c>0$.

In the other direction there is an arithmetic restriction just from two neighboring indices. Fix $0<u<v$ and $0<a<(\log 2)/2$. On a density-one set of primes, any two such $q,q+2$ in this range with a common $\xi$ as above and satisfying the first condition of (1) already force $\xi$ to be the reduction of a unit from a **fixed finite list**. Some root $\gamma$ of a member of the list, also in a fixed finite list, satisfies $I(\log M(\gamma))\le a+o(1)$, where $I$ is the native binary support lower bound defined below. If one of the two indices is prime, the same inequality holds at a lift of $\xi$ itself. Thus both the production and the inverse use ordinary subset sums at a common prime.

For a finite example take $p=709$, $m=4$, and $\xi=138$ of order $59$. The two indices are $5$ and $7$. Computing the sixteen binary words for each $S$ gives the following distinct counts.

| Root index | Odd-order square root $x$ | Mark $y$ | Initial size | Far sumset size | Contiguous sumset size |
| --- | --- | --- | --- | --- | --- |
| $5$ | $322$ | $170$ | $12$ | $144$ | $88$ |
| $7$ | $471$ | $633$ | $14$ | $196$ | $104$ |

Both $170^5$ and $633^7$ equal $138$ modulo $709$. At both generators all far pairs give different values while the contiguous block loses pairs.

## An interval of indices for one seed

Take a fixed infinite-order unit of log measure below $\min(a,(\log 2)/2)$. In its field $K$ choose a unit $\beta$ primitive in the free group $\mathcal O_K^\times/\mu(K)$ on the same rational line, so that the original unit equals $\zeta\beta^k$ for a root of unity $\zeta$ and an integer $k\ge1$. Its logarithmic Weil height decreases by $k$, and its degree is at most $[K:\mathbb Q]$, so its log Mahler measure does not increase. For every positive $s$, $T^s-\beta$ is irreducible over $K$. Indeed primitivity excludes every prime power obstruction $\beta\in K^\ell$ with $\ell$ prime, and also the exceptional form $\beta=-4t^4$, which would make $-\beta$ a square. Apply the binomial irreducibility criterion. Irreducibility persists over $\mathbb Q(\beta)\subseteq K$. [Capelli's binomial irreducibility theorem](https://bibliotekanauki.pl/articles/1359644.pdf#page=1)

Write $Y_j=|A_j(\beta)|$. Fix large $h$ such that $(2h)^{-1}\log Y_{2h}<\min(a,(\log2)/2)$ and $b=\log(Y_{2h}^2/Y_{4h})>0$. The first inequality follows from the fixed-unit conjugate box and the second from a signed return translated to have just one site in the first half. Choose a sufficiently small fixed $\theta\in(0,1)$ and take $u=1/(4h+\theta)$, $v=1/(4h)$. At every integer $q\in[un,vn]$ put $r=n-4hq$ and $t=\lfloor r/2\rfloor$. One has $0\le 2t\le r\le\theta q$. Take $\alpha^{2q}=\beta$, so $y'=\alpha^2$ has relative degree $q$. Independence of the residue classes of exponents over $\mathbb Q(\beta)$ gives
```math
 \begin{split}
 \log|A_m(y')|&=q\log Y_{2h}+t\log(Y_{2h+1}/Y_{2h}),
 \\ \log|A_{2m}(y')|&=q\log Y_{4h}+2t\log(Y_{4h+1}/Y_{4h}).
 \end{split}
```
The log ratios of consecutive supports belong to $[0,\log2]$. Thus the adjacent loss is at least $q(b-\theta\log2)$ in logarithms. Also $\alpha$ has relative degree two over $\mathbb Q(\beta,y')$, so the other sum is injective. Choosing $\theta$ small relative to the strict seed margins proves (1) with fixed $c>0$. At width $n$ the supports of both $\alpha,\alpha^2$ remain bounded by $X^{1/2-\epsilon}$ for fixed $\epsilon>0$, $X=2^n$. Their logarithms are bounded by $2q\log Y_{2h}+r\log2$, since $Y_{4h}\le Y_{2h}^2$. All these estimates are uniform across the index interval. [Original comparison at one index](comparing-two-dilates-of-the-same-subset-sums-at-one-prime.md)

At a positive lower proportion of primes in every dyad the reduction $\xi$ of $\beta$ has odd order greater than $p^{1/3}$. This is the fixed-seed odd-order reduction theorem and elementary order sieve in the linked proof. If $(q,p-1)=1$, exponentiation by $2q$ is invertible on the subgroup generated by $\xi$. Send $\alpha$ to its root in that subgroup. At each $q$ one norm test for every pair of distinct native endpoint representatives excludes all unintended vertex identifications, with at most $O_K(X^{1-2\epsilon}n\log n)$ prime exclusions by the same degree and conjugate bounds. Summing over $O(n)$ possible $q$ still excludes $o(X/\log X)$ primes. All claims in (1) are therefore simultaneous across the indicated coprime indices. Equal marks for two different indices would have order at most the difference of the indices, contradicting the lower bound on their order.

## Neighboring odd indices at a positive proportion of those primes

Let $\rho>0$ be a lower bound for the initial prime proportion. Fix $B\ge3$ and first require that neither $q$ nor $q+2$ be divisible by any prime up to $B$. The fixed wheel leaves a proportion
```math
       w_B=\frac12\prod_{3\le\ell\le B\ \mathrm{prime}}(1-2/\ell)
                          \gg (\log B)^{-2}
```
of the integers in $[un,vn-2]$, up to $O_B(1)$ integers. The last inequality follows by dividing the odd-prime product by $\prod_{3\le\ell\le B}(1-1/\ell)^2$ over primes, which leaves a product bounded away from zero, and applying Mertens' theorem. Primes $\ell>B$ dividing $p-1$ can spoil at most $`2(v-u)n\sum_{\ell>B,\,\ell\mid p-1}\ell^{-1}+O(\omega(p-1))`$ further starts. Uniformly in this dyad $\omega(p-1)=O(n/\log n)$ by the product lower bound for distinct primes.

The average of the indicated reciprocal sum over all dyadic primes is $O(1/B)+o(1)$. For $B<\ell\le X^{1/2}$, Brun–Titchmarsh gives an average contribution $O(1/(\ell(\ell-1)))$ per prime $\ell$. A prime $p-1<2X$ has $O(1)$ prime factors above $X^{1/2}$, each contributing at most $X^{-1/2}$. Take $B$ sufficiently large depending on $\rho$, so that Markov's inequality leaves at least half the original prime proportion with reciprocal sum less than $w_B/8$. On these primes a fixed positive proportion of the interval gives pairs of eligible indices. This proof extends to any fixed number of indices $q,q+W,\ldots,q+(k-1)W$, with $W$ the product of the primes up to $k$; the wheel density is then $\gg_k(\log B)^{-k}$. [Brun–Titchmarsh, Theorem 3.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/07.0_pp_76_107_Principles_and_first_examples_of_sieve_methods.pdf)

For the explicit degree-ten Lehmer seed this interval theorem is unconditional at every $a>\log(1.176280818\ldots)$. The new constants, including the interval length, can depend on $a$. The construction gives no fixed positive lower bound on that length as $a$ tends to zero under hypothetical failure.

## Recovering a bounded-degree arithmetic source from two neighbors

Suppose $q,q+2$ occur with both supports less than $e^{am}$ at the two $`q`$th and $`(q+2)`$th roots of $\xi$. Write $y_1,y_2$ for these marks. Their supports at width $n$ are at most $2e^{an}$ by splitting into two halves. The product of the two supports is at most $p^{1-\delta}$ for some fixed $\delta>0$. Let $z$ be the unique $`q(q+2)`$th root of $\xi$ in the field, meaning the unique root in $\mathbb F_p^\times$. Then $z^{q+2}=y_1$, $z^q=y_2$, and $q,q+2$ are coprime. The simultaneous inverse for two deficient powered supports applies with $U=\max(1,n/(q+2))$ bounded by a constant depending on $u$. Its finite-parent conclusion puts $z^{q(q+2)}=\xi$ on a list of nontorsion units depending only on $u,v,a$. [Finite-parent theorem for two powers](../2026-12-11/when-two-deficient-powers-force-an-actual-common-radical.md)

For this finite list intersect the density-one prime sets in the fixed-source root-index theorem. That theorem supplies a root $\gamma$ of a lift of $\xi$ from a fixed finite list, and a divisor $Q$ of $q$ such that $q/Q=O(1)$. For $m=jQ+t$, $0\le t<Q$, it gives
```math
     \log|A_m(y_1)|
       =\min\big((Q-t)\log|A_j(\gamma)|+t\log|A_{j+1}(\gamma)|,\log p\big)
                  +O(\log n).
```
All constants are uniform by finiteness. The first condition of (1) excludes saturation. For $H=\log M(\gamma)$ the native binary estimate is $\log |A_i(\gamma)|\ge iI(H)$, where $`I(H)=v_0\mathop{\mathrm{arctanh}}(v_0)-H`$, $v_0=\sqrt{1-e^{-2H}}$. The displayed equality yields $I(H)\le a+O(\log n/n)$. If $q$ is prime, the bounded quotient $q/Q$ is one eventually, so $\gamma$ is the original lift of $\xi$. Interchanging the two indices proves the identical claim when $q+2$ is prime. [Uniform fixed-unit root-index theorem](../2026-12-11/which-root-indices-of-one-fixed-unit-can-lose-exponentially-many-adjacent-endpoint-pairs.md)

The argument leaves open whether these paired low-support roots can exist at arbitrarily small fixed cutoffs. The finite list in the inverse depends on the relative index range, which can shrink from one cutoff to the next.

## How small the index range must be at a low rate

The two-index estimate holds quantitatively when the relative index is allowed to vanish. On a density-one set of primes, for odd $q,q+2$ coprime to $p-1$ with $1\le q\le n$, let $y_1^q=y_2^{q+2}=\xi$ of order greater than $p^{1/3}$. Then there is an absolute constant in
```math
 s:=m^{-1}\max_{i=1,2}\log|A_m(y_i)|
 \ \gg\ \left(\frac{\log\log(e^e+U)}{\log(e^e+U)}\right)^3,
             \qquad U=\max(1,n/(q+2)).                               \tag{2}
```
Thus along any sequence with $s\to0$ these nearby reciprocal indices must satisfy
```math
        (q+2)/n\le \exp\!\left(-c\,s^{-1/3}\log(1/s)\right)
```
for a fixed positive $c$ eventually. In particular a fixed fraction of the natural width cannot support sequences tending to zero, even before testing the two sum maps.

Here is the quantitative input. If $s$ is smaller than a sufficiently small absolute constant, the width-$`n`$ supports are at most $2e^{ns}$ and their product is at most $p^{1/2}$. Use the two-power common-lift sieve at $z$ as above. It yields a nontorsion $\alpha$ with the native fair collision probabilities at $\alpha^{q}$ and $\alpha^{q+2}$ at least $e^{-ns}/4$. Consequently their log measures $H_i$ satisfy $I(H_i)\le s+(\log4)/n$, hence $H_i\ll s$ since $s\ge(\log 2)/m$. Both degrees are below $n$ by the existence of a nonzero native signed return. Write $H=\log M(\alpha)$ and $l=q(q+2)$. The power height formula gives $0<H\le\min H_i$. The degree inequality for coprime powers in the linked inverse gives, for $D=[\mathbb Q(\alpha^l):\mathbb Q]$,
```math
                D\le U H_1H_2/H^2\le C U/H^2 .
```
The relative norm $N$ of $\alpha$ to $\mathbb Q(\alpha^l)$ has degree at most $D$, is nontorsion, and has log measure at most $H$. Indeed $N^l=(\alpha^l)^{[\mathbb Q(\alpha):\mathbb Q(\alpha^l)]}$. Dobrowolski gives $H\gg (\log\log(e^e+D)/\log(e^e+D))^3$. Substituting this into the degree inequality first gives $D\ll U(\log(e^e+D))^6$, hence $\log(e^e+D)\ll\log(e^e+U)$. Substitution back into Dobrowolski proves (2) by $H\ll s$. If $s$ exceeds the fixed cutoff, (2) holds by reducing the absolute constant. Inverting (2) for $s\to0$ uses monotonicity of $v/\log v$ at $v=\log(e^e+U)$. [Two-power lift and norm degree bound](../2026-12-11/when-two-deficient-powers-force-an-actual-common-radical.md#bounding-the-parent-and-counting-possible-norms) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## Full relative degree and exact partitions when the parent varies

The finite catalogue at fixed $u$ has a quantitative replacement for growing $U$. Let $f(U)$ denote the expression on the right in (2). Retain the two measured roots at $q,q+2$ and assume $s\le s_0$ for a sufficiently small absolute constant. Put $A=I^{-1}(s+(\log4)/n)$. If every prime divisor of $q$ exceeds $C A^2/f(U)^2$ for a sufficiently large absolute $C$, there is an actual lift $\beta$ of $\xi$ with
```math
    \log M(\beta)\le A,\qquad
    [\mathbb Q(\beta):\mathbb Q]\le\frac{ns+\log4}{q\log2},\qquad
    T^q-\beta\ \text{irreducible over }\mathbb Q(\beta).                \tag{3}
```
The other index imposes no factorization condition for (3). If $q+2$ satisfies the same lower bound on its prime factors, its binomial is irreducible too. One sufficient condition on the first index alone is that $q$ is prime and $q\ge(\log n)^6$ at all sufficiently large $n$.

For the proof take $\beta=\alpha^{q(q+2)}$ from the common lift in (2), with $H=\log M(\alpha)$ and $D=\deg\beta$. The coprime-power inequality in that proof gives $\log M(\beta)\le A^2/H$. We obtained both $H\gg f(U)$ and $\log(e^e+D)\ll\log(e^e+U)$. If $\beta=w^\ell$ for a prime $\ell$ and $w\in\mathbb Q(\beta)$, then $w$ is a nontorsion unit generating the same field, with log measure $(\log M(\beta))/\ell$. Dobrowolski at degree $D$ gives $\log M(w)\gg f(U)$. This forces $\ell\ll A^2/f(U)^2$. The index $q$ is odd, so Capelli's criterion proves the full degree under the stated prime-factor restriction. Now the lift $\alpha^{q+2}$ of $y_1$ has log measure exactly $\log M(\beta)$ and degree $qD$. Its native collision probability is at least $e^{-ns}/4$. Its first $\min(n,qD)$ binary digits are independent over the integers, so the largest atom, also after convolving with the remaining bits, is at most $2^{-\min(n,qD)}$. This proves (3). Applying the argument with the two indices interchanged gives the other full degree when requested.

Suppose further that $q\ge(\log n)^2$. On a density-one set of primes there is **exact equality of the ordinary binary partitions**, through width $n$, between the observed $y_1,y_2$ and characteristic-zero roots of $T^q-\beta,T^{q+2}-\beta$, respectively, for the parent in (3). If the observed odd-order square roots $x_1,x_2$ also have slow width-$`n`$ supports $|A_n(x_i)|\le 2e^{ns_0}$, the identical statement holds for them with indices $2q,2(q+2)$. This additional size condition follows in particular from (1), since $n=2m$ or $2m+1$ and $A_{2m}(x_i)=S_i+x_i S_i$. Whenever a binomial has full relative degree, the entire observed partition splits coordinate by coordinate in the residue classes modulo its index. Thus for two indices with sufficiently large prime factors the finite observations themselves come from two genuine independent-coordinate constructions over the same arithmetic parent, even with $U\to\infty$.

Here are details of the exact sieve. At (3) the degree is $O(n/(\log n)^2)$ and the log measure is less than $(\log2)/2$, by taking $s_0$ small. Every such parent has a signed relation of width $w\le C_1D\log(2D)$. Indeed at width $t\ge D$ its ordinary support has log size at most $t\log M(\beta)+D\log(C_2t)$ by partitioning all real and complex coordinates into cells of side $1/2$ and using integral norm separation. At $t=\lceil C_1D\log(2D)\rceil$ the upper bound is strictly below $t\log2$. Hence all candidate parent polynomials occur among the factors of at most $3^{O(n/\log n)}=e^{o(n)}$ signed words, before seeing the prime. For every candidate $P$ and $j=q,q+2,2q,2(q+2)$ take the irreducible factors of $P(T^j)$ for all possible indices $q\le n$. The full catalogue still has size $e^{o(n)}$, all degrees are polynomial in $n$ and all measures are at most $\sqrt{w}$ by the signed host and substitution.

First, for every factor sample two independent uniform native endpoints at width $n$ and charge dyadic primes dividing the norm of a nonzero difference. The expected sum of charges over all primes and candidates is $e^{o(n)}$, as the logarithmic norm bound costs only a polynomial in $n$. Fix a small constant $\epsilon>0$. By Markov's inequality outside $o(X/\log X)$ dyadic primes the entire charge is at most $X^{-1+\epsilon}$. At every modular root of any candidate the collision probability of two sampled native representatives is bounded above by the reciprocal of the native size plus this charge, whereas it is bounded below by the reciprocal of the modular size. Thus every modular size at most $2e^{ns_0}$ has native size at most $3e^{ns_0}$ at each marked factor for large $n$. Next restrict the dyadic catalogue to factors with native size at most $3e^{ns_0}$. The number of exact endpoint-pair comparisons, including one-step graph edges if desired, is $\exp(2ns_0+o(n))$. All nonzero norms cost polynomially many prime divisors. Because $2s_0<\log2$, the resulting exclusions are still $o(X/\log X)$ per dyad. Thus every marked candidate in this range preserves its full width-$`n`$ partition and hence the partitions on every shorter prefix. Factoring $P(T^j)$ at a modular root selects the corresponding native root with $`j`$th power conjugate to $\beta$; conjugation identifies this with the chosen parent. For $y_1,y_2$ the two roots in the common lift above already have this property.

When both indices have full degree, the observations are close even if their losses are exponentially large. For $0\le j\le n$ one has
```math
       \big|\log |A_j(y_1)|-\log |A_j(y_2)|\big|
                    \le 2(1+j/q)\log2 .
```
In particular their normalized log adjacent losses differ by $O(1/q+1/m)$ uniformly over these recovered sources. Indeed linearly interpolate $L(t)=\log |A_t(\beta)|$ from integer $t\ge0$. Exact full degree and transfer give $\log|A_j(y_i)|=Q L(j/Q)$ at $Q=q,q+2$. At differentiability points its derivative with respect to $Q$ is $L(j/Q)-(j/Q)L'(j/Q)$. Since $0\le L(t)\le t\log2$ and $0\le L'(t)\le\log2$, its magnitude is at most $(j/Q)\log2$. Continuity and integration from $q$ to $q+2$ give the stated bound, in fact without the additive $2\log2$. A finite-prime comparison of adjacent losses can therefore be proved for neighboring large rough root indices. The fixed squaring comparison in the original criterion remains open.

For $q\ge\sqrt n$ and the fixed small cutoff $s_0$, (3) places the parent in the range $D\le\sqrt n/2$ of the bounded-degree reconstruction by lattice reduction. Thus its minimal polynomial can be recovered from $(p,\xi)$ in time polynomial in $\log p$ on these admissible inputs. For $q\ge n/(C\log n)$ and both indices full, the exact adjacent and same-width counts above can also be computed in that time. Enumerate at most $2^{\lceil n/q\rceil}=n^{O_C(1)}$ native words modulo the recovered polynomial, then use the independent-coordinate formula. This is a consequence on the density-one set and small-support class of the theorem. [Reconstructing the native polynomial](how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md)
