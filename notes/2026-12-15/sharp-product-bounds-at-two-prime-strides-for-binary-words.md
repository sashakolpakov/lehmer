# Sharp product bounds at two prime strides for binary words

Put $n=\lceil\log_2p\rceil$. For $y\in\mathbb F_p^\times$, let $K_n(y)$ count the distinct sums of subsets of its first $n$ powers, starting at 1. Let $C_n(y)$ be the probability that two independent uniform binary words give the same sum there. Use $E_n(y)=-\log_2 C_n(y)$, in bits. Fix $A\ge1$. At a relative-density-one set of primes the following holds simultaneously for distinct prime indices $q,r\le n^A$ and any $u,v$ of orders greater than $2n^2$ with $u^q=v^r$:

| Hypothesis | Conclusion |
| --- | --- |
| $\min(q,r)\ge t_K n$, with $t_K=0.02095394\ldots$ | $K_n(u)K_n(v)\ge p/n^{O_A(1)}$ |
| $\min(q,r)\ge t_E n$, with $t_E=0.03677861\ldots$ | $E_n(u)+E_n(v)\ge\log_2p-O_A(\log n)$ |

Both proportions are sharp for their respective conclusions. In the ordinary count, if one reading has at most $p^\delta$ endpoints, the other has at least $p^{1-\delta}/n^{O_A(1)}$. For example, for every $g$ of order greater than $\sqrt p$ the conclusions apply with $u=g^r$ and $v=g^q$. The previous bound on the larger of the two support sizes applied already when just the larger index exceeded $t_K n$. Here measuring one support gives a lower bound on the other, and the two readings may be arbitrary roots of the same value. [Larger-support estimate and ordinary cutoff](the-critical-proportion-for-square-root-growth-at-two-prime-strides.md)

## The first width below half the collision entropy

Write $C_h(\alpha)$ for the same probability at a nontorsion algebraic unit. In every degree one has $C_h(\alpha)\le2^{-h/2}$ for $1\le h\le27$. At width 28 the only exceptions are the plastic root $\rho$ of $T^3-T-1$, its conjugates, and their signs and inverses. For this class the numbers of ordered pairs of words with equal endpoints are

~~~math
 4^{27}C_{27}(\rho)=1{,}535{,}795{,}098{,}224,\qquad
 4^{28}C_{28}(\rho)=4{,}637{,}087{,}995{,}344 .
~~~

There is an unconditional **degree-nine cutoff** for this calculation. If the degree is $d$ and $h\le3d$, divide the word into three consecutive blocks of at most $d$ positions, allowing empty blocks. Integrate $\prod_{j<h}\cos^2(\pi\chi(\alpha^j))$ over the additive characters of $\mathbb Z[\alpha]$ with Haar probability. Orthogonality makes the integral $C_h(\alpha)$. In each block the powers are rationally independent, so their phases have product Haar measure. Hölder with three exponents equal to three and $`\int_0^1\cos^6(\pi x)\,dx=5/16`$ give

~~~math
                     C_h(\alpha)\le(5/16)^{h/3}<2^{-h/2}.
~~~

This disposes of every degree $d\ge10$ at the required widths. The Gaussian collision estimate gives $C_h(\alpha)<(2/3)^h$ at measure at least $8/5$. In the remaining degrees the existing integer census gives 216 representatives up to sign and inversion. For each of the 215 other than the plastic class, choose an integer $a$ and project endpoints to $\mathbb Z/|P(a)|\mathbb Z$ by evaluating at $a$, where $P$ is its minimal polynomial. The projected collision count bounds the native count above. Starting with one empty word, add each successive binary digit by adding a translate of the residue counts to themselves. If the resulting counts are $b_i$, the check is $(\sum_i b_i^2)^2\le2^{3h}$. For the plastic class compute the native counts in the power basis with $T^3=T+1$. Conjugacy, reversing the word for inversion, and complementing odd digits for a change of sign all preserve collision probabilities. [Gaussian estimate and complete low-degree census](binary-subset-sum-minima-through-width-48.md#the-uniform-mahler-cap-for-the-surviving-degrees) · [Integer verifier](verify_half_collision_entropy.cpp)

To reproduce the finite check on macOS with the repository's Boost installation, run from this directory:

~~~sh
clang++ -O3 -std=c++17 -I/opt/homebrew/include verify_small_measure_support_candidates.cpp -o /tmp/lehmer-measure-census
clang++ -O3 -std=c++17 verify_half_collision_entropy.cpp -o /tmp/lehmer-half-entropy
/tmp/lehmer-measure-census | /tmp/lehmer-half-entropy
~~~

## Splitting the two word lengths

For ordinary counts let $h=47$, $e_h=\log_2(12{,}432{,}332)$ and $e_{h+1}=\log_2(16{,}479{,}802)$. These are the global minimum log supports at 47 and 48, attained by $\rho$. All smaller widths have log support at least half the width. For collision entropy let $h=27$ and set $e_i=-\log_2 C_i(\rho)$ at $i=27,28$. Every other class has at least half the width in bits through 28. In either case the critical proportion is

~~~math
             t=\frac{1/2-e_{h+1}+e_h}{(h+1)e_h-h e_{h+1}} .
~~~

Indeed, if $b$ is an index such that $\beta^b=\alpha$ and $T^b-\alpha$ is irreducible over $\mathbb Q(\alpha)$, the $b$ exponent classes use independent basis coordinates. Their log supports add, as do their collision entropies. When $n/(h+1)\le b\le n/h$, the interpolated statistic from the two endpoint values is $((h+1)b-n)e_h+(n-hb)e_{h+1}$. It equals $n/2$ at $b=tn$ and increases with $b$. At $b\ge n/h$ all nonempty lanes have width at most $h$. Consequently every such binomial root with $b\ge tn$ gives at least $n/2$ for the associated statistic. More generally when both indices lie in the interpolation interval the same **sum** bound of $n$ holds already at $q+r\ge2tn$. [Certified endpoint counts at 47 and 48](binary-subset-sum-minima-through-width-48.md)

Here is why full binomial degrees can be used. Suppose $\beta^q=\gamma^r=\alpha$ for nontorsion roots $\beta,\gamma$ of nonzero signed word differences of width $n$. Each root has degree below $n$ and $\log M\le(\log n)/2$ by Jensen and Parseval after stripping the initial monomial. In the unit group of $K=\mathbb Q(\gamma)$ modulo torsion write $[\gamma]=t_0[\xi]$ with $[\xi]$ primitive. The absolute height power law gives $t_0\log M(\xi)\le\log M(\gamma)$. Thus $t_0=O(\log^4(3n))$ by Voutier. Taking the relative norm of $\beta^q=\gamma^r$ down to $K$ and evaluating an integer unit-lattice homomorphism sending $[\xi]$ to one gives $q\mid rt_0[K(\beta):K]$. For distinct prime indices both at least a fixed positive fraction of $n$, this forces $[K(\beta):K]=q$ for large $n$. The polynomial $T^q-\alpha$ is therefore irreducible over $\mathbb Q(\alpha)\subseteq K$. Interchange the two roots for the other index. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

## Transfer of the product to the original prime

For ordinary supports write $u=w^r$, $v=w^q$. Such a $w$ exists by an integer Bézout identity for $r,q$, even when they divide the group order. We detail the polynomial loss in the transfer since the two modular supports can differ greatly.

On a dyad $2^{n-1}<p\le2^n$ draw a random difference $F$ of two independent fair words. For nonzero $F$ strip its initial monomial and normalize its sign to get $F_0$. For each $i\le n^A$ and each monic irreducible factor $P$ of $F_0(T^i)$ take a root $\omega$. For each $j\le n^A$ choose one word per native endpoint at $\omega^j$. Draw two of these representatives independently and uniformly, and let $G$ be their difference. If $G(\omega^j)\ne0$, charge the prime divisors in the dyad of the nonzero integer resultant of $P$ and $G(T^j)$. Let $L_p$ be the expected total charge at $p$ over these tests. Then $\sum_p L_p\le n^{O_A(1)}$. Indeed $\deg P<ni$, $M(P)\le\sqrt n$, and the log absolute resultant is at most $\deg(P)\log n+nj\log M(P)$. The number of tests per first difference is polynomial in $n$.

Write $Z=K_n(u)K_n(v)$ and let $`K_*`$ be the smaller support. If $Z\le 2^n/8$, a nonzero first return at the smaller reading has probability at least $`1/K_*-2^{-n}\ge1/(2K_*)`$. On each return select a first factor $P$ at the corresponding exponent $i$ with $P(w)=0\bmod p$. Its root $\omega$ is nontorsion. Otherwise $\omega^i$ would be a root of unity of degree below $n$ as a root of $F_0$, with order at most $2n^2$. Its reduction is the smaller reading, of larger order. If a native support at either exponent $j=q,r$ exceeds twice its modular size $K$, the second draw makes a charged modular collision with conditional probability at least $1/K-1/(2K)=1/(2K)$. If every selected factor had at least one such failure, $L_p\ge1/(4Z)$, since $`K_*K\le Z`$. Otherwise a single factor simultaneously gives both native supports at most twice their modular sizes. Both native supports are then below $2^n$. Their nonzero signed differences give the two roots needed for the binomial argument. At the asserted indices their native product is at least $2^n$, which contradicts $4Z<2^n$. Thus primes with a violation at budget $Z_0\le2^n/8$ number at most $4Z_0 n^{O_A(1)}$. Choosing $Z_0=2^n/n^{C_A}$ with $C_A$ large enough gives the first conclusion. [Canonical-representative transfer for ordinary products](../2026-12-11/a-product-bound-for-ordinary-binary-sums-at-two-strides.md#transferring-actual-support-sizes-through-a-common-marked-factor)

For collision probabilities draw two independent signed differences $F,G$ from fair words. An identically zero difference in either draw costs at most $2^{1-n}$. For two nonzero differences use the roots of their stripped monic forms. Over every ordered pair of roots $\beta,\gamma$ with $\beta^q\ne\gamma^r$ form the product of $\beta^q-\gamma^r$, retaining multiplicities. It is a nonzero rational integer by Galois invariance. Its log absolute value is bounded by $O(n^2+(q+r)n\log n)$, using $|\beta^q-\gamma^r|\le2\max(1,|\beta|)^q\max(1,|\gamma|)^r$. Summing the dyadic prime-divisor counts over $q,r\le n^A$ costs $n^{O_A(1)}$ for each draw. After averaging and discarding a density-zero set of primes, the probability of any such divisibility at the given prime is at most $n^{O_A(1)}/p$.

For a simultaneous nonzero return outside this divisibility event choose roots of $F,G$ reducing to $u,v$ at the same place. They must satisfy $\beta^q=\gamma^r=\alpha$ exactly, and the order hypothesis excludes torsion. The binomial degree argument applies. A nonempty coefficient lane of $F$ gives a nonzero signed relation at $\alpha$ of width at most 28, since $q\ge n/28$ in the collision tests. Thus $\alpha$ belongs to a fixed finite list of possible roots. For any one entry, $F(\beta)=0$ is equivalent to divisibility by the minimal polynomial of $\alpha$ evaluated at $T^q$, regardless of the chosen radical. The same holds for $G$ at $r$. For fixed $q,r$ the probability of both events is the product of their native collision probabilities, bounded by $2^{-n}$ by the lane calculation. Summing over the fixed list and adding back the exceptional divisibility probability proves $C_n(u)C_n(v)\le n^{O_A(1)}/p$. All prime exclusions were uniform in the readings and indices.

## Sharpness and the remaining single reading

For either statistic and any proposed smaller proportion, choose $b$ strictly between that proportion and the stated critical value, with $1/(h+1)<b<t$. In each dyad take the first two primes above $bn$. Both divided by $n$ tend to $b$ by the prime number theorem. A positive proportion of dyadic primes split the fixed plastic polynomial completely. Exclude $p\equiv1$ modulo either moving index, which costs a vanishing proportion by Brun–Titchmarsh. A scalar reduction $x$ of $\rho$ then has roots $u^q=v^r=x$. Its order exceeds $2n^2$ apart from a vanishing proportion, by counting prime divisors of the norms of $\rho^j-1$ through $2n^2$. Reduction can only decrease both log support and collision entropy. Splitting at the indicated indices over $\rho$ therefore bounds each modular reading above by the plastic interpolation at $b$, times $n$, with error $o(n)$. The interpolated value is strictly below $1/2$. This gives failure by a fixed power of $p$ for every proposed smaller proportion. [Dyadic splitting and prime-index construction](the-critical-proportion-for-square-root-growth-at-two-prime-strides.md#ordinary-words-giving-the-matching-upper-bound)

The finite degree cutoff here settles the two-reading boundary. The proof allows one multiplier to have small support while every other tested reading at its common value has almost full support. Bounding that individual exception at all sufficiently high orders remains open.
