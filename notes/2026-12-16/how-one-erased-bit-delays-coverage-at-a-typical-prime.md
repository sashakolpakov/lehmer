# How one erased bit delays coverage at a typical prime

Let $p$ be an odd prime with $n=\lceil\log_2p\rceil$. The subset sums of $1,2,\ldots,2^{n-1}$ cover $\mathbb F_p$. Write $D(p)$ for the least $t\ge0$ such that every deletion of one site from $1,2,\ldots,2^{n+t-1}$ still permits every residue. This property persists at larger widths. Write $R(p)$ for the longest run of equal digits in the ordinary $n$-digit binary expansion of $p$, including its leading digit.

At every odd prime,

~~~math
                     R(p)-2\ \le\ D(p)\ \le\ R(p)+1.                  \tag{1}
~~~

For a uniformly chosen prime in $(2^{n-1},2^n)$ the random variables $D(p)-\log_2 n$ are tight as $n\to\infty$. Thus a typical prime needs $\log_2 n$ extra sites up to bounded fluctuations, with the deletion chosen **after** the prime. More precisely, for absolute constants $C,c>0$ and all integers $1\le L\le n/4$,

~~~math
 \Pr(R(p)\ge L)\le Cn2^{-L},\qquad
 \Pr(R(p)<L)\le C\exp(-cn2^{-L}).                                   \tag{2}
~~~

## How missing residues determine the binary digits of the prime

Write $m=n+t$, and suppose erasing position $k$ loses a residue $y$, represented in $[0,p)$. Necessarily $t\le k<n$. Otherwise the surviving positions include $n$ consecutive bits, whose sums contain a nonzero dilate of all residues. Each nonnegative lift $y+jp<2^m$ has bit $k$ set, since otherwise its ordinary binary expansion represents $y$ on the surviving sites. There are at least $J=\lfloor 2^m/p\rfloor\ge2^t$ consecutive such lifts.

Suppose $t\ge2$ and put $H=2^{k+1}$. The representatives of all the lifts modulo $H$ lie in the integer interval $[H/2,H-1]$. Each consecutive difference lies strictly between $-H/2$ and $H/2$ and equals $p$ modulo $H$. Thus all these differences equal the same signed integer $E$, and

~~~math
               (J-1)|E|\le H/2-1,\qquad |E|<2^{k-t+1}.
~~~

For $E>0$ the $t$ bits of $p$ at positions $k-t+1,\ldots,k$ are all zero. For $E<0$ they are all one. Since $p$ is odd, $E\ne0$. Taking $t=R(p)+1$ rules out a missing residue and gives the upper bound of (1).

Conversely, take a longest run and discard its highest bit if this is the leading bit of $p$. The remaining run has length $L\ge R(p)-1$ and occupies positions $b-L,\ldots,b-1$ with $b\le n-1$. We may assume $R(p)\ge4$, since $D(p)\ge1$ by counting the words at width $n$ after one deletion. Put $H=2^b$. For a zero run we have $p\equiv E\pmod H$ with $0<E<H/2^L$, and for a one run we may take $-H/2^L\le E<0$. Choose $y=H/2$ in the first case and $y=H-1$ in the second. In both cases $y<p$. For $m=n+L-2$ every lift $y+jp<2^m$ with $j\ge0$ has $j<2^{L-1}$. Therefore $j|E|<H/2$, so $y+jE$ stays in $[H/2,H-1]$. After erasing bit $b-1$ the residue $y$ is missing. This gives $D(p)\ge L-1\ge R(p)-2$.

## Counting primes with and without a long run

Fix the $L$ positions $b-L,\ldots,b-1$ of a possible run, where $L\le b\le n$. Put $H=2^b$ and $h=2^{b-L}$. A run places $p\bmod H$ in $[0,h)$ or $[H-h,H)$. For $b\le n/2$ there are at most $2h$ allowed odd classes. In each class the Brun–Titchmarsh inequality, on an interval of length $2^{n-1}$ with modulus $H$, counts $O(2^n/(Hn))$ primes since $\varphi(H)=H/2$ and $\ln(2^{n-1}/H)\gg n$. Thus this run position contributes $O(2^{n-L}/n)$ primes.

For $b>n/2$, the same restrictions place $p$ in $O(2^{n-b})$ intervals of length $h$. Here $L\le n/4$ gives $\ln h\gg n$. The modulus-one form of Brun–Titchmarsh bounds each interval by $O(h/n)$ primes, again giving $O(2^{n-L}/n)$ altogether. End intervals may be extended to full length $h$. Summing over $b$ and using the prime number theorem in $(2^{n-1},2^n)$ proves the first estimate in (2). [Montgomery and Vaughan, *The large sieve*, Theorem 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)

For the second estimate, use the bottom $s=\lfloor n/2\rfloor$ binary positions. Brun–Titchmarsh with modulus $2^s$ shows that any family of residues in these positions has prime probability at most an absolute constant times its probability under independent fair bits. Indeed each odd class has $O(2^{n-s}/n)$ primes in the dyad and each even class has none.

In an independent fair string of length $B=2^{L+2}$ count occurrences of the specified pattern consisting of a one followed by $L$ zeroes. The mean is $\mu=(B-L)2^{-L-1}\ge1$. Distinct starts at distance at most $L$ are incompatible, and starts at greater distances are independent. Thus the count $Z$ has variance at most $\mu$. Cauchy–Schwarz gives $\Pr(Z>0)\ge\mu^2/\mathbb E Z^2\ge1/2$. Apply this estimate to $\lfloor s/B\rfloor$ disjoint blocks in the bottom bits. The probability of avoiding all runs of length $L$ is at most $2^{-\lfloor s/B\rfloor}\ll\exp(-cn2^{-L})$. The residue-class comparison transfers this bound to the primes. Taking $L$ on either side of $\log_2 n$ now gives tightness via (1).

## The largest delays

For every sufficiently large $n$, Baker, Harman and Pintz give a prime $p$ between $2^n-2^{0.525n}$ and $2^n$. The leading $\lfloor0.475n\rfloor$ digits of $p$ are all one. Hence $D(p)\ge0.475n-O(1)$ along such primes. Every prime in the dyad has $\operatorname{ord}_p(2)\ge n$, since $2^j-1<p$ for $1\le j<n$. [Baker, Harman and Pintz, *The difference between consecutive primes, II*, Theorem 1](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=1)

By (1), a sequence of primes requiring $(2-o(1))n$ total sites exists exactly when there are primes whose binary expansions have a constant run of length $n-o(n)$. Equivalently they must have the form $p=A2^b+E$ with $b=n-o(n)$, $1\le b\le n$, and $\log_2(1+|E|)=o(n)$. A long run supplies this expression at its upper endpoint. Conversely the small signed remainder forces all but $o(n)$ of the lowest $b$ bits to agree. The infinitude of such primes is unproved here.

## The unmasked parity threshold for fixed expanding bases

For comparison, fix an algebraic integer $\beta$ of absolute norm two with every conjugate outside the unit circle. At a scalar root $x$ of its minimal polynomial modulo an odd prime $p$, let $S_m(x)$ consist of the ordinary binary subset sums through position $m-1$. Earlier work proves $S_m(x)=\mathbb F_p$ for $m\ge n+C_\beta$, including a more general bound for power preimages. If at most $e$ bits are removed, $(e+1)(n+C_\beta)$ positions always suffice by taking one intact consecutive block. [Fixed expanding norm-two bases and their power preimages](../../research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md#fixed-expanding-norm-two-bases)

Enlarge the integer $C_\beta$ so that $|S_m(x)|=2^m$ for $m<n-C_\beta$. Indeed the first nonzero coefficient of a signed difference is $\pm1$, so its value at $\beta$, after an initial power is removed, is nonzero modulo $\beta\mathbb Z[\beta]$. Its original value has nonzero integral norm at most $2^m\prod_\sigma(|\sigma\beta|-1)^{-1}$, over all complex embeddings. A modular collision forces $p$ to divide that norm, which is impossible at these widths.

For any fixed prime $q$, let $J_q$ be the first width among $1,q,q^2,\ldots$ with odd support size. For $n>C_\beta+1$,

~~~math
 q^{\lceil\log_q(n-C_\beta)\rceil}\le J_q
                   \le q^{\lceil\log_q(n+C_\beta)\rceil}.
~~~

In particular $J_q=q^{\lceil\log_q n\rceil}$ outside a set of primes with convergent reciprocal sum. The exceptional widths must be within $C_\beta$ of some $q^j$, and each of the corresponding $O_\beta(1)$ binary dyads has prime reciprocal sum $O_\beta(q^{-j})$. For odd $q$, $J_q$ gives the least modular level of the associated parity section. [Parity and modular level](the-least-modular-level-detected-by-the-parity-of-ordinary-binary-supports.md)
