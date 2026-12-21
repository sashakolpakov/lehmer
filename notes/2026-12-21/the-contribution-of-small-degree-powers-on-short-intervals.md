# The contribution of small-degree powers on short intervals

Use the [binary partition test (1) and the density in (2)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md). Thus $v=D^{A\lceil\sqrt D\rceil}$, the prime bit length is $m=v^2$, and $\rho=(\ln 2)/b$ is fixed and small. At every sufficiently large $D$, a passing multiplier has a lift $\alpha$ of degree $D$ which is a nontorsion algebraic unit with $`H(\alpha)=\ln M(\alpha)<\rho`$. We use the [rank and count theorem](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#a-shorter-test-using-counts-and-ranks) and the strictness in the [proof of (4)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md#propagation-with-the-same-threshold).

Write $`q_D(B)`$ for the fraction of **all** $m$-bit primes admitting at least one passing multiplier with such a lift for which

```math
            [\mathbb Q(\alpha^j):\mathbb Q]\le B
                      \quad\text{for some integer }j\ge1.
```

This allows arbitrary radical exponents and roots of unity. In particular $`0\le q_D(B)\le q_D`$. The extra condition is finite. One can enumerate degree $D$ monic polynomials using the coefficient bound $2^{D+1}$ and test only $j=\mathrm{lcm}(1,\ldots,2D^4)$. Indeed any root-of-unity ratio of two conjugates has degree at most $D^2$, so its order $r$ is at most $2D^4$ by $\varphi(r)\ge\sqrt{r/2}$. This exponent merges every pair of conjugates that any power can merge.

Put $L(X)=\ln\ln\ln X$.

**Theorem.** Fix $\tau>0$, $`0\le\theta<1`$ and positive integers $`B_D`$ satisfying $`\limsup_{D\to\infty}(\ln B_D)/L(D)\le\theta`$. With $`T_X=\lfloor\tau L(X)\rfloor`$,

```math
 \boxed{\displaystyle
 \liminf_{X\to\infty}
       \frac1{T_X}\sum_{X\lt D\le X+T_X}q_D(B_D)
     \ \le\ \delta\exp\!\left(-\frac{1-\theta}{\tau\delta}\right)
     \ \le\ \tfrac12\exp\!\left(-\frac{2(1-\theta)}{\tau}\right).}       \tag{1}
```

Interpret $x\exp(-c/x)$ at $x=0$ as zero for $c>0$. For $`B_D\le B_{\star}`$ fixed, one can replace $\delta$ in that expression by the density $`\delta_{B_{\star}}`$ of the multiples of degrees of nontorsion units of degree at most $`B_{\star}`$ and log measure below $\rho$.

In particular, for **any** positive integer lengths $`T_X=o(L(X))`$ the lower limit of the averages on the left is zero. This identifies a limitation of the [positive short-interval estimate (3)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md#a-positive-fraction-of-primes-on-short-intervals-of-degrees). When $\delta>0$, that estimate already follows from lifts with a power of one fixed degree. Extending the positive lower bound to shorter intervals of order $o(L(X))$ would require contributions from lifts whose every power has degree larger than $(\ln\ln D)^\theta$ for any fixed $`\theta<1`$. Estimate (1) leaves these contributions to $`q_D`$ open.

## The number of small units

For each integer $B\ge1$ the number of algebraic units $\beta$ of degree at most $B$ and $`H(\beta)<\rho`$, counting all conjugates, is at most

```math
                         N_B=(1000B)^{6B}.                          \tag{2}
```

Indeed the conjugates lie in $[-2,2]^2$ in the complex plane. Put $\epsilon=(100B)^{-2}$. Two distinct irreducible monic polynomials of the same degree $a\le B$ occurring here cannot have their roots paired at distance at most $\epsilon$. The Vandermonde determinant on the combined list has absolute value at least one by integrality of the nonzero discriminant. Subtract the row of each first root $z$ from that of its partner $w$. With $`R(z)=\max(1,|z|)`$, the two resulting row norms are at most

```math
    (2a)^{1/2} R(z)^{2a-1},\qquad
    (2a)^{3/2}\epsilon (R(z)R(w))^{2a-1}.
```

Hadamard gives an upper bound $`(2a)^{2a}\epsilon^a e^{3(2a-1)\rho}<1`$. Divide the square into at most $(1000B)^4$ cells of diameter at most $\epsilon$. The list of cells with repetitions determines the polynomial, so summing $a(1000B)^{4a}$ for $a\le B$ proves (2).

If $\beta$ is nontorsion and $`q>N_B`$ is prime, then $\beta$ is no $`q`$th power in $K=\mathbb Q(\beta)$. Indeed such a root $\gamma\in K$ would be a unit there, and $\gamma,\ldots,\gamma^q$ would give $q$ distinct units counted in (2). Summing positive log moduli over the embeddings of $K$ gives $H(\gamma^i)\le iH(\beta)/q$.

## A restriction at one degree

Let $\mathcal Q$ be a set of prime divisors of $D$ with

```math
       q>Y_0>N_B,\qquad q-1\nmid D\quad(q\in\mathcal Q),
         \qquad \prod_{q\in\mathcal Q} q\le D^{1/10}.
```

Uniformly for $1\le B\le\ln\ln D$,

```math
 q_D(B)\le (1+o(1))\prod_{q\in\mathcal Q}
                  \left(1-\frac1{q-1}\right)
                     +O\left(\frac{B N_B}{Y_0}\right).              \tag{3}
```

To see this, fix a lift as above. Write $F=\mathbb Q(\alpha^j)$, $a=[F:\mathbb Q]\le B$, $e=D/a$. The unit

```math
       \beta=N_{\mathbb Q(\alpha)/F}\alpha=\zeta\alpha^e,
       \qquad \zeta^j=1,\qquad \zeta\in\mathbb Q(\alpha)
```

is nontorsion with $H(\beta)\le H(\alpha)$ by the triangle inequality for the positive log moduli in each embedding of $F$. For every $q\in\mathcal Q$, the condition $q-1\nmid D$ excludes a primitive $`q`$th root of unity from the **whole** field $\mathbb Q(\alpha)$. Since $q>B\ge a$, the condition $q\mid D$ gives $q\mid e$. The order of $\zeta$ is prime to $q$, so $\zeta$ is a $`q`$th power there. So is $\beta$.

The reduction of $\alpha$ extends to a degree-one prime of $\mathbb Q(\alpha)$ over $p$. Indeed the discriminant of its minimal polynomial has absolute value at most $`D^D e^{2(D-1)\rho}<p`$ by Hadamard, excluding any index divisor. Consequently there is a degree-one prime over $p$ in $K=\mathbb Q(\beta)$ at which $\beta$ reduces to a nonzero $`q`$th power in $`\mathbb F_p`$.

Suppose $p\equiv1\bmod q$. Consider

```math
         K'=K(\zeta_q),\qquad E=K'(\beta^{1/q})
```

with $`\zeta_q`$ primitive. We have $[K':K]\ge(q-1)/B$ and $[E:K']=q$. In fact $X^q-\beta$ is irreducible over $K$, since a root of smaller degree gives a $`q`$th root in $K$ by taking its norm and using Bézout, contrary to (2). The degree stays $q$ after adjoining $`\zeta_q`$ because $[K':K]$ divides $q-1$. At the chosen prime of $K$ the polynomial splits into distinct linear factors modulo the prime. Hensel lifting in the completion gives complete splitting in $E/K$. Hence $p$ supplies at least $q(q-1)/B$ prime ideals of norm $p$ in $E$.

For clarity, the prime estimates used here are uniform at the bit length $m$. Write $`n_E=[E:\mathbb Q]\le Bq^2`$ and $`\Delta_E`$ for its absolute discriminant. Then

```math
                    \ln\Delta_E\ll Bq^2\ln(2Bq).
```

Use Hadamard for $K$ and the discriminant tower formula. For $K'/K$ the relative discriminant divides the ideal generated by $q^q$ by the discriminant of $X^q-1$ and the monic factorization over $K$. For $E/K'$ use the discriminant of $X^q-\beta$ and that $\beta$ is a unit.

Apply [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2) to the trivial extension $E/E$. The number of prime ideals of norm at most $2^m$ is $O(2^m/m)$, since $`\ln(\Delta_E n_E^{n_E})`$ is polynomially bounded in $D$ and $m$ dominates every fixed power of $D$. The possible exceptional term has absolute value at most the main term. Dividing by the number of $m$-bit primes and summing first over the at most $`N_B`$ units in (2) and then over $`q>Y_0`$ gives the error in (3), using $`\sum_{q>Y_0}1/(q(q-1))\ll1/Y_0`$.

For the remaining primes we need $p\not\equiv1\bmod q$ simultaneously for all $q\in\mathcal Q$. Their proportion is the product in (3) up to a relative $o(1)$. Indeed take the cyclotomic field of conductor dividing $`M=\prod_{q\in\mathcal Q}q`$. For $M>1$ use the same theorem for $`\mathbb Q(\zeta_M)/\mathbb Q`$ at $2^m$ and $2^{m-1}$. The degree is at most $M$ and the discriminant at most $M^M$, so by [the exceptional-zero bound (1.4)](https://arxiv.org/pdf/1803.02823#page=1) the reciprocal distance of a possible exceptional zero from one is at most $\exp(O(M\ln(2M)))=o(m)$. The relative errors tend to zero uniformly for every reduced class, and counting the allowed classes gives (3).

## Assigning prime divisors to an interval

For any $B$ write $`\mathcal D_B`$ for the union of multiples defining $`\delta_B`$ in the theorem. The norm $\beta$ above shows that $`q_D(B)>0`$ requires $`D\in\mathcal D_B`$ for large $D$. Also $`\delta_B\le\delta`$. Indeed for each unit counted in defining $`\mathcal D_B`$ take a unit of minimum positive log measure in its field. Its degree divides the original one. The [full-degree radical construction](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md#a-positive-fraction-of-primes-on-short-intervals-of-degrees) gives $`c_D=1`$ for all sufficiently large multiples of this smaller degree. Now use the logarithmic mean in (2) of the linked note for the finite union. This argument needs no uniform threshold as $B$ varies.

Fix $`\theta<\theta'<1`$. For a parameter $Y$ tending to infinity choose

```math
 \begin{aligned}
     T&=\lfloor\tau\ln\ln Y\rfloor,\qquad
     B=\lceil(2\ln Y)^{\theta'}\rceil,\qquad Y_0=(1000B)^{10B},
     \\ S&=\sum_{Y_0\lt q\le Y,\ q\ {\rm prime}}\frac1q
       =(1-\theta'+o(1))\ln\ln Y .
 \end{aligned}                                                       \tag{4}
```

The last equality follows by the prime number theorem and $`\ln\ln Y_0=(\theta'+o(1))\ln\ln Y`$. We will take $e^{100Y}\le X\le 2e^{100Y}$. Thus $`B_D\le B\le\ln\ln D`$ for $`X<D\le X+T+1`$ and $`T_X=T+O(1)`$.

First choose a residue $a$ modulo $B!$ so that

```math
       J=\{1\le j\le T:a+j\in\mathcal D_B\},
           \qquad N=|J|\le\delta_B T\le\delta T.
```

This is possible by averaging over one period. In the fixed-bound version use $`\mathcal D_{B_{\star}}`$ here instead, keeping the growing $B$ in (4) and (3). We impose $X\equiv a\bmod B!$. Only the offsets in $J$ can contribute. If $N/T$ tends to zero along a subsequence there is nothing to prove. We may therefore suppose $N\ge cT$ for a fixed $c>0$.

Fix $R\ge3$ and let $P$ be the product of all primes $\ell\le R$, so that $P\mid B!$ eventually. For a prime $q$ in (4) put $`g_q=\gcd(q-1,P)`$. Allow assignment of $q$ to an offset $j\in J$ only if $`g_q\nmid a+j`$. When assigned, impose $X\equiv-j\bmod q$. This gives both $q\mid X+j$ and $q-1\nmid X+j$. The forbidden reciprocal mass at $j$ is

```math
           s_j=\sum_{\substack{Y_0\lt q\le Y,\ q\ {\rm prime}
                                      \\ g_q\mid a+j}}\frac1q .
```

For each $q$ at most $`T/g_q+1`$ offsets are forbidden. Hence

```math
      \sum_{j\in J}s_j\le T(\eta_R+o_R(1))S+S,\qquad
                     \eta_R=\prod_{\ell\mid P}(1-1/\ell).
                                                                    \tag{5}
```

Indeed by the prime number theorem in the fixed reduced classes modulo $P$, the reciprocal-weighted mean of $`1/g_q`$ tends to its mean over these classes. For each $\ell\mid P$ the local factor is $1/\ell$ with probability $1/(\ell-1)$ and one otherwise. The mean factors by the Chinese remainder theorem, giving $`\eta_R`$, which tends to zero as $R\to\infty$.

Independently for each prime in (4), choose a uniformly random member of $J$. Assign the prime there if allowed and discard it otherwise. For the resulting sets $`\mathcal Q_j`$, independence gives

```math
 \mathbb E\prod_{q\in\mathcal Q_j}\left(1-\frac1{q-1}\right)
                 \le \exp\!\left(-\frac{S-s_j}{N}\right)
                 \le e^{-S/N}+s_j/N .
```

Fix an assignment for which the sum of these products is at most the sum of the displayed bounds. The assigned primes are distinct and exceed $B$. The joint modulus is at most $`B!\prod_{q\le Y,\ q\ {\rm prime}}q\le e^{2Y}`$ by the prime number theorem. Thus the Chinese remainder theorem gives an $X$ in the promised interval and each product of assigned primes is at most $(X+j)^{1/10}$.

Apply (3) at $D=X+j$, using $`B N_B/Y_0=o(1)`$, and sum over $J$. Equation (5) gives

```math
 \frac1T\sum_{j=1}^{T}q_{X+j}(B_{X+j})
       \le \frac NT e^{-S/N}
             +\frac SN(\eta_R+o_R(1))+o(1).
```

The first term increases with $N$ and $S/N$ stays bounded independently of $R$. Let $Y\to\infty$, then $R\to\infty$ and finally $\theta'\downarrow\theta$. Replacing $T$ by $`T_X`$ changes the average by $o(1)$. This proves (1).

For prescribed shorter positive lengths $`T_X=o(L(X))`$, take intervals witnessing (1) at any fixed $\tau>0$. Partition each greedily from the left into successive intervals of lengths $`T_{X'}`$ at the current left endpoint $X'$, stopping before the first overrun. The leftover length is $o(L(X))$ uniformly since $L(X')\sim L(X)$ throughout. Some complete interval has average at most the original average plus $o(1)$ by nonnegativity. Sending $\tau$ to zero proves the last assertion.
