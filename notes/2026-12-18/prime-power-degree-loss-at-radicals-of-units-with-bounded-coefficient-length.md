# Prime-power degree loss at radicals of units with bounded coefficient length

Let $\beta$ be a nontorsion algebraic unit with monic minimal polynomial $f$, coefficient length $L=\sum_i|f_i|$ and Mahler measure $M=M(f)$. Put $K=\mathbb Q(\beta)$. For every $j\ge1$ and every $\alpha$ satisfying $\alpha^j=\beta$, write $e=[K(\alpha):K]$. Every prime power $q^s$ exactly dividing $j/\gcd(j,e)$ satisfies

~~~math
                             q^s\le L M^{1/q}.                          \tag{1}
~~~

This applies to each irreducible factor of $f(T^j)$ by choosing a conjugate of $\beta$. The bound is independent of the degree of $f$, the exponent $j$, and the number of roots of unity in $K$. In particular, if $L\le6$ and $M<2$, then $j/\gcd(j,e)$ divides $120$ and

~~~math
                     \ln M(\alpha)\ge\frac{\ln(17/6)}{1020}.
~~~

The proof first recovers a prime-power root of $\beta$ or $-\beta$ in $K$ from the degree defect, then bounds that exponent using an integer congruence.

## Recovering a root in the ground field

Fix $q^a\Vert j$ and put $\eta=\alpha^{j/q^a}$. For odd $q$ take $F=K(\mu_q)$, and for $q=2$ take $F=K(i)$. The Galois group of $F(\mu_{q^a},\eta)/F$ acts faithfully on the $q^a$ roots of $T^{q^a}-\beta$. Label them $\eta\zeta^z$ for $z\in\mathbb Z/q^a\mathbb Z$ and a primitive $`q^a`$th root $\zeta$. Each automorphism acts by $z\mapsto uz+b$ with $u\equiv1\bmod q$ for odd $q$. For $q=2$ one may choose an integer representative $u\equiv1\bmod4$, including at $a=1$. This affine group is a $q$-group. Write $[F(\eta):F]=q^t$, the size of the orbit of zero.

The $`r`$th iterate of an individual element sends zero to $b(1+u+\cdots+u^{r-1})$. The parenthesized sum has $q$-adic valuation $v_q(r)$: for $u=1$ it equals $r$, and otherwise this is the lifting-the-exponent identity for the indicated congruence class of $u$. A nonzero translation parameter $b$ therefore gives a cycle of length $q^{a-v_q(b)}$. Its length is at most $q^t$. Thus $q^{a-t}$ divides every $b$, including zero. In fact the full orbit is the subgroup of multiples of $q^{a-t}$, by its size. In particular $\theta=\eta^{q^t}$ lies in $F$ and $\theta^{q^{a-t}}=\beta$.

Write $s=\max(0,a-v_q(e))$; it suffices to consider $s>0$. Put $E=K(\eta)\subseteq K(\alpha)$. Since $F/K$ is Galois, $[E:K]=q^t[E\cap F:K]$. Hence $s\le a-t$. For odd $q$ the degree $[F:K]$ is prime to $q$. Taking the norm of $\theta$ gives a $`q^{a-t}`$th power equal to $\beta^{[F:K]}$ in $K$; Bézout supplies a $`q^{a-t}`$th root of $\beta$ in $K$.

For $q=2$ the same root is already in $K$ if $\theta\in K$. Otherwise $\theta\in E\cap F$ generates the quadratic extension $F/K$, so $[E:K]=2^{t+1}$ and $s\le a-t-1$. Write $N=N_{F/K}\theta$. The identity $N^{2^{a-t}}=\beta^2$ gives $N^{2^{a-t-1}}=\pm\beta$. Thus in all cases a $`q^s`$th root of $\beta$ or $-\beta$ lies in $K$, with the possible sign needed only at two.

For an odd prime power $j=q^a$ the smallest $q$-valuation of any factor degree over $K$ is exactly $a-b$, where $b$ is the largest integer through $a$ for which $\beta$ has a $`q^b`$th root in $K$. The preceding argument gives the lower bound. If $b<a$, such a root $w$ is not a $`q`$th power in $K$, so $T^{q^{a-b}}-w$ is irreducible by the binomial irreducibility criterion and realizes the degree $q^{a-b}$. If $b=a$, a linear factor realizes it. [Binomial irreducibility criterion, Theorem 8.2](https://arxiv.org/pdf/0904.3057#page=27)

## Bounding a root exponent by a coefficient congruence

Let $z$ be either sign of $\beta$, let $f_z$ be its monic minimal polynomial, and take $w\in K$ with $w^{q^s}=z$. The polynomial $f_z$ has the same length, degree $d$ and measure as $f$. All the elements here are units, including $v=w^{q^{s-1}}$. Multiplication by $w$ on the integers of $K$ has an integral matrix $A$. The characteristic polynomials of $A^{q^s}$ and $A^{q^{s-1}}$ agree coefficientwise modulo $q^s$.

Indeed $\mathop{\mathrm{tr}}(B^{q^s})\equiv\mathop{\mathrm{tr}}(B^{q^{s-1}})\bmod q^s$ for every integral matrix $B$. Group the closed words in the trace expansion by their least cyclic period. A primitive cycle of length $q^r$ with weight $u\in\mathbb Z$ contributes $q^r(u^{q^{s-r}}-u^{q^{s-r-1}})$ to the difference if $r<s$. This is divisible by $q^s$ by the integer prime-power Fermat congruence. Newly occurring cycles have length $q^s$ and contribute a multiple of $q^s$. Applying this to each exterior power of $A$ proves the characteristic-polynomial congruence. [Earlier application to a sparse multiple and the full root multiplicities](../../research/lehmer-mahler-measure/sparse-multiples-and-primitive-unit-lines.md#a-trace-congruence-for-the-full-root-multiplicities)

Since $z$ generates $K$, the first characteristic polynomial is $f_z$. Evaluating at $v$ gives $f_z(v)\in q^s\mathcal O_K$. This value is nonzero: $v$ has absolute logarithmic height $h(z)/q$, which differs from the positive height $h(z)$ shared by the roots of $f_z$. At every embedding $\sigma$ its modulus is at most $L\max(1,|\sigma v|)^d$. The product of $\max(1,|\sigma v|)$ equals $M^{1/q}$. Taking the absolute norm and its $`d`$th root proves (1).

More generally, if the only input is a $`q^s`$th root in a finite extension of degree $b$ over $K$, the same congruence on its integer lattice has $f_z^b$ as the characteristic polynomial for $z$. The identical argument gives $q^s\le(LM^{1/q})^b$. In the quadratic step above the norm loses at most one power of two, which the actual extension degree already supplies. This yields (1) with exponent one.

## Uniform measures and an explicit six-term-length bound

Let $B(L,M)$ be the least common multiple of the prime powers $q^s\le LM^{1/q}$, including $1$ in the lcm. Then $j/\gcd(j,e)\mid B(L,M)$ and

~~~math
       \ln M(\alpha)=\frac ej\ln M
                       \ge\frac{\ln M}{B(L,M)}.                        \tag{2}
~~~

Indeed $\mathbb Q(\alpha)$ contains $K$ and $h(\alpha)=h(\beta)/j$. Since $M\le L$, one may replace $B(L,M)$ by $\mathop{\mathrm{lcm}}(1,\ldots,\lfloor L^{3/2}\rfloor)$ for a bound using length alone. Also, for any prime $l>L$, the integer polynomial $f$ satisfies $f(\beta^l)\equiv f(\beta)^l=0\bmod l\mathcal O_K$. This value is nonzero by heights. Its norm gives $l\le LM^l$, so $\ln M\ge \ln(l/L)/l$. These two facts give a uniform positive log measure for every factor throughout each bounded-length family.

With $L\le6$ and $M<2$, no prime $q\ge7$ contributes since $6\cdot2^{1/7}<7$. At $q=3,5$ the respective maximal powers are at most $3,5$, and $6\sqrt2<16$ leaves at most $8$ at two. Thus $B(L,M)\mid120$. When $M<16/9$ one has $6\sqrt M<8$ and $B(L,M)\mid60$. Using $l=17$ gives $\ln M(\alpha)\ge\ln(17/6)/(17\cdot60)$ in this latter range. For $16/9\le M<2$ one has $\ln M(\alpha)\ge \ln(16/9)/120$, a larger lower bound. Here $L\le6$ bounds the coefficient sum; arbitrary magnitudes on six occupied positions would be a different assumption.

## The original prime-field binary sums

Let $n=\lceil\log_2 p\rceil$ and let $E$ be the negative logarithm of the largest atom of $\sum_{t=0}^{n-1}\epsilon_t x^t$ for independent fair binary digits at $x\in\mathbb F_p^\times$. Fix a length cap $L_0$. At every sufficiently large prime, simultaneously for every $f$ as above with $L\le L_0$ and every $j\ge1$ with $f(x^j)=0$ modulo $p$,

~~~math
                     E\gg_{L_0} n\min\left(1,\frac{n}{j\deg f}\right).
~~~

Indeed when $E/n$ is sufficiently small in terms of $L_0$, the all-order inverse supplies a marked monic irreducible unit polynomial $P$ with $H_P=\ln M(P)\ll E/n$ and $\deg P\ll E$. Equation (2) and the positive seed height bound make $H_P$ smaller than every factor's log measure, so $P$ and $f(T^j)$ are coprime. Their nonzero integer resultant is divisible by $p$ and has logarithm at most $\deg(P)\ln L+j(\deg f) H_P$. The displayed bound follows, and larger $E/n$ already satisfies it. In particular $j\deg f=O(n)$ gives exponentially many ordinary binary sums, with uniform constants for the prescribed length and width bounds. This removes the free-unit-content assumption from the earlier result for centers of bounded length. [Inverse estimate at the observed atom, equations (3) and (4)](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Bounded-free-content estimate](one-radical-level-for-all-units-of-bounded-free-content.md#a-uniform-exponential-bound-at-every-prime-for-sparse-centers)
