# Which prime strides detect sparse collisions in the original word

Let $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y=|S_n(x)|$ for the number of ordinary binary subset sums, $s=\ln Y$, $\lambda=\ln(n/s)\ge4$, and $m=\lceil s/\lambda\rceil$. A signed relation is a nonzero polynomial $B$ on the sites $0,\dots,n-1$ with coefficients in $`\{0,\pm1\}`$ and $B(x)=0$. It is mixed modulo $q$ if at least one of its sums $\sum_{i\equiv a\bmod q} B_i x^i$ is nonzero.

**The primes missing every mixed relation on at most $2m$ sites all divide one integer $g<m$.** In fact the same $g$ describes every modulus, including prime powers. Moreover, for any set $\mathcal P$ of $t\ge1$ distinct primes, the product of the primes in $\mathcal P$ failing either of the following tests is less than $m^2$.

- Some relation on at most $2m$ sites is mixed modulo $q$.
- Two independent fair binary words agree at $x$ and have unequal sums in at least one class modulo $q$ with probability at least $Q/(2t)$, where $Q$ is their ordinary collision probability at $x$.

In particular $Q\ge1/Y$. Take all odd primes through $C\ln m$ for fixed $C>2$. As $m\to\infty$, at least a fraction $1-2/C-o(1)$ pass both tests. This follows from the prime number theorem, or by counting the small primes below $o(\ln m)$ separately and comparing logarithms. The tests concern the original multiplier and word width. [Original odd-prime test and the partition inequality](how-one-parity-collision-detects-ordinary-subset-sum-growth.md#keeping-the-multiplier-fixed)

## The common divisor of the minimal relations

Call a signed zero sum minimal if it contains no nonempty proper zero subsum with its given signs. Every signed relation decomposes into disjoint minimal zero sums by successively removing one. A minimal relation is separable modulo an integer $D$ exactly when all its exponents lie in a single class modulo $D$. If more than one class occurred and all class sums vanished, an occupied class would be a proper zero subsum.

Take the gcd $g$ of all differences of exponents belonging to the same minimal signed relation of weight at most $2m$. Every such relation has at least two terms. Consequently every signed relation of weight at most $2m$ is separable modulo $D$ if and only if $D\mid g$. Initially put $g=0$ if there are no such relations.

Suppose $g\ge m$. Necessarily $g<n$ in this case. Choose one position in each of $m$ distinct residue classes modulo $g$, varying both the classes and the positions. Two different choices have distinct endpoints. Their difference would otherwise be separable modulo $g$. In each class a single power cannot vanish, and equality between two powers in the range forces identical positions by the order hypothesis. The same conclusion holds for all $m$-element subsets if $g=0$. Therefore either case would give

```math
 Y\ \ge\binom{g}{m}\lfloor n/g\rfloor^m
      \ \ge\left(\frac{n}{2m}\right)^m,                                  \tag{1}
```

using $\binom nm$ instead of the first expression when $g=0$. Here $s\ge\ln(n+1)>\lambda$ because all single powers are distinct, so $u=s/m\in[\lambda/2,\lambda]$. We have $(n/(2m))e^{-u}=e^{\lambda-u}u/2\ge\lambda/2>1$ by monotonicity for $u\ge2$. This contradicts $Y=e^s$ and proves $1\le g<m$. The minimal relation supplied for $q\nmid g$ need not have equally many terms of each sign.

One can use a smaller weight threshold. For an integer $h\le n$, distribute $n$ sites as evenly as possible into $h$ classes of sizes $c_1,\ldots,c_h$. Whenever $\prod_{i=1}^h(1+c_i)>Y$, the common divisor for the relations on at most $2h$ sites is positive and strictly below $h$. Indeed for any $g\ge h$ the number of ways to select at most $h$ distinct classes modulo $g$ and one site in each is at least this product. To see it, pad the $h$ class sizes by $g-h$ zeros. Transfer one site from a class of size $A$ to a class of size $B$ while $A\ge B+2$. Each coefficient of the generating polynomial $\prod_i(1+c_i z)$ can only increase, since the two affected factors keep their constant and linear coefficients and increase their quadratic coefficient. The terminal list has the balanced sizes of the actual $g$ classes. Summing through degree $h$ proves the comparison. When there are no circuits, use $g=n$ in this counting argument.

In particular $h=\lceil s/(\lambda+\ln\lambda)\rceil$ suffices. The balanced product exceeds $(n/h)^h$, and for $1\le u=s/h\le\lambda+\ln\lambda$ one has $\lambda+\ln u-u>0$ by monotonicity and evaluation at the right endpoint. Once $1\le g<h$, all selections of zero or one point from each of the $g$ classes are distinct, yielding $g\ln(n/g)<s$. Equivalently $g<s/\tau$, where $\tau>1$ solves $\tau-\ln\tau=\lambda$. Thus the weight in the first test can be replaced by $2h$, keeping the original $m$ for the fair-pair argument.

## The prime tests under fair sampling

Let $F_D$ be the probability of fair-pair agreement in every original residue class modulo $D$. We claim $F_D\le e^{-s}/2$ for every $D\ge m$. For $D\ge n$ the probability is $2^{-n}$, giving the claim since $n\ge e^4s$. For $D<n$, each class contains at least $b=\lfloor n/D\rfloor$ distinct weights.

For $b$ distinct weights in an abelian group the largest atom of their fair sum is at most $2/(b+1)+2^{-b}$. Indeed, condition on selecting exactly $r\ge1$ sites, and reveal $r-1$ selected sites, keeping a uniformly marked selected site hidden. Its $b-r+1$ possible weights are distinct. Average the resulting bound with the binomial weights using $\binom br/(b-r+1)=\binom{b+1}r/(b+1)$, and add the empty word probability. Adding further independent summands cannot increase the largest atom or the collision probability. Every nonempty class also has largest atom at most $1/2$ by exposing a single fair bit.

For $m\le D\le2s$ one has $b\ge3$, hence $F_D\le(2.5D/n)^D$ by independence across classes. The function $D\ln(n/(2.5D))$ is increasing here since $n/s\ge e^4$. At $D=m$ its excess over $s$ is at least $m\ln(\lambda/2.5)>\ln2$, using $m\ge2$ and the same decreasing expression as in (1). For $2s<D<n$, the bound $F_D\le 2^{-D}\le e^{-s}/2$ suffices since $s>4$. This proves the claim.

Let $R_q$ denote the fair-pair probability in the second test, so $R_q=Q-F_q$. The partition inequality gives $Q-F_D\le\sum_{q\in\mathcal B}R_q$ for any set of primes $\mathcal B$ with product $D$. If every $q\in\mathcal B\subseteq\mathcal P$ has $R_q<Q/(2t)$, this sum is less than $Q/2$. The claim forces $D<m$. The primes failing the first test have product at most $g<m$. The product bound for the union follows. [Supermodularity proof for the probabilities](how-one-parity-collision-detects-ordinary-subset-sum-growth.md#keeping-the-multiplier-fixed)

Allowing weight $W=\lceil\sqrt{n(s+\ln(8t))}\rceil$ reduces the product bound for the union to $m$. Indeed if no mixed relation of weight at most $W$ exists, every move of at most $W$ bits preserving the sum at $x$ also preserves all lane sums. The probability of a colliding fair pair that cannot be connected by such moves is at most $2\exp(-W^2/n)\le Q/(4t)$ for $W\le n$. For $W>n$ every colliding pair is connected directly. Thus any prime passing the fair-pair test also passes this larger sparse test. [Connectivity bound for ordinary collision fibers](how-many-bit-flips-connect-two-words-at-one-ordinary-endpoint.md#antipodal-components-on-the-disagreement-positions)

## Independent lane constraints at one modulus

For any $1\le q\le n$ let $V_q\subset\mathbb F_p^q$ be the linear span of the vectors of $q$ residue-class sums of all signed relations on at most $2m$ sites. Put $k_q=q-\dim V_q$ and $b=\lfloor n/q\rfloor$. The observed rank gives the entirely finite bound

```math
          Y\ \ge\sum_{j=0}^{\min(k_q,m)}\binom{k_q}{j}b^j.                 \tag{2}
```

Choose $k_q$ coordinate vectors independent in the quotient by $V_q$. Make any selection on at most $m$ of their classes, taking one of $b$ positions in each. If two selections had the same endpoint, their difference of weight at most $2m$ would map into $V_q$. Independence forces the two selections to agree in each class and then at each position. This proves (2).

For example, $k_q\le\max(m-1,m e^{s/m}/b)$ by the term with $j=m$ when $k_q\ge m$. At $q=n$ the sparse relation vectors span a space of dimension at least $n(1-2/\lambda)$, since $m\le 2s/\lambda$ and $e^{s/m}\le n/s$. The coefficients in this span are in $\mathbb F_p$. Equation (2) itself counts binary words.

## Combining constraints from different prime moduli

Use a prefix of length $N<n$ satisfying the counting hypothesis above for a weight threshold $2h$, and write $g_N<h$ for its exceptional divisor. Take distinct primes $q\ne p$ in a set $\mathcal T$ with $K=\sum_{q\in\mathcal T}(q-1)\le n-N+1$. In $\mathbb F_p[Z]$ put $A(Z)=\prod_{q\in\mathcal T}\Phi_q(Z)$. Reading $B(xZ)$ modulo $A$ records all the corresponding prime lane sums after quotienting by the constant vector at each prime. The image of all signed relations of weight at most $2h$ in the full word spans dimension at least

```math
                    \sum_{q\in\mathcal T,\ q\nmid g_N}
                                    \mathop{\mathrm{ord}}_q(p).            \tag{3}
```

For every $q\nmid g_N$ choose a mixed prefix relation $B_q$. Its lane polynomial in $\mathbb F_p[Z]/(Z^q-1)$ vanishes at one and is nonzero. Its image modulo $\Phi_q$ is therefore nonzero since $q\ne p$. The $K$ translations of each $B_q$ by $0,\ldots,K-1$ sites fit in the full word and preserve its weight. Their images give all polynomial multiples of $B_q(xZ)$ modulo $A$. The polynomials $\Phi_q$ are pairwise coprime and squarefree over $\mathbb F_p$. The Chinese remainder theorem identifies the ideal generated by these witnesses with the direct sum of its projections. Each nonzero projection contains at least one field factor of dimension $`\mathop{\mathrm{ord}}_q(p)`$, since Frobenius acts on primitive $`q`$th roots in orbits of that size. This proves (3).

For $n=\lceil\log_2p\rceil$, take $N=\lfloor n/2\rfloor$ and all primes $a\ln n\le q\le b\ln n$ with fixed $0<a<b$, $b-a>1$. The space condition holds for large $n$. When the prefix satisfies $\ln(N/\ln|S_N(x)|)\ge4$, the preceding construction supplies $g_N<h\le N$. At most a fraction $1/(b-a)+o(1)$ of the window primes divide $g_N$. At a proportion tending to one of dyadic primes $p$, for every fixed $\epsilon>0$ all but a vanishing fraction of window primes have $`\mathop{\mathrm{ord}}_q(p)>q^{1-\epsilon}`$. Indeed the number of bad invertible residues modulo $q$ is at most $q^{1-\epsilon}d(q-1)$, by summing the possible element orders in a cyclic group. The divisor count $d(q-1)=q^{o(1)}$ and Brun–Titchmarsh make the expected proportion of bad window primes $o(1)$ as $p$ varies in the dyad. Markov's inequality proves the assertion, and the exceptional primes are independent of $x$. Thus (3) is $\gg_{a,b,\epsilon}(\ln n)^{2-\epsilon}/\ln\ln n$ at those primes. [Brun–Titchmarsh inequality, Lemma 2.6](https://api.repository.cam.ac.uk/server/api/core/bitstreams/6d8f793e-1ea0-4b81-bb1c-ee3037f19c29/content#page=6)

## Why an exceptional divisor can have order comparable to the bound

Suppose Lehmer's conjecture fails. Choose a fixed nontorsion algebraic unit $\beta$ of sufficiently small log measure and a fixed $L$ sufficiently large that $h=L^{-1}\ln|S_L(\beta)|<e^{-4}$. The usual lattice count $|S_L(\beta)|\ll_\beta (L+1)^{\deg\beta}M(\beta)^L$ makes this possible. For $z\to\infty$ let $D$ be the product of all primes in $[z,2z]$, set $N=LD$ and take $X=2^{N-1}$. All primes $X<p<2X$ have $n=\lceil\log_2p\rceil=N$.

Write $K=\mathbb Q(\beta)$ and take $\gamma^D=\beta$. For all sufficiently large $z$ the extension has degree $D$ over $K$. Indeed $\beta$ is not a $`q`$th power in $K$ for any sufficiently large prime $q$, by bounded-degree finiteness and the height formula. If the degree $j<D$, at least one $q\mid D$ does not divide $j$, as $D$ is squarefree. The relative norm of $\gamma$ raised to $D$ equals $\beta^j$, and Bézout would give a $`q`$th root of $\beta$ in $K$. Therefore the $D$ lanes are independent over $K$, and the number of native endpoints at $\gamma$ is exactly $Y_0=|S_L(\beta)|^D=e^{Nh}$.

At a positive proportion of primes in these dyads, $\beta$ reduces to $y\in\mathbb F_p$ and $\gcd(p-1,D)=1$. To see this, first use primes splitting completely in the fixed normal closure of $K$, then remove $p\equiv1\bmod q$ for $q\mid D$. Brun–Titchmarsh and $\sum_{q\mid D}(q-1)^{-1}=o(1)$ show that this removes a vanishing proportion of all primes. We may also discard the prime factors of the norms of $\beta^i-1$ through $i=N$, whose product has log absolute value $O_\beta(N^2)$. The unique $`D`$th root $x$ of $y$ is then a scalar reduction of $\gamma$ and has order greater than $n$. [Split-prime and Brun–Titchmarsh estimates for this construction](what-all-prime-strides-in-a-short-logarithmic-interval-can-miss.md#producing-the-marked-primes)

Choose one binary representative for each of the $Y_0$ native endpoints. Each difference between distinct representatives has nonzero integral norm of absolute value at most $N^{D\deg\beta} M(\gamma)^{N-1}$, with $M(\gamma)=M(\beta)$. Each norm therefore has $O_\beta(\ln N)$ prime factors in the dyad. All $Y_0^2 O_\beta(\ln N)$ charges together remove a vanishing proportion of its primes, since $2h<\ln2$. At the remaining primes the full native binary partition is preserved. In particular every ordinary collision at $x$ separates modulo each $q\mid D$ and $Y=Y_0$.

Here $\lambda=\ln(1/h)$ is fixed and $m=\lceil D\ln|S_L(\beta)|/\lambda\rceil$. Thus the exceptional divisor $g$ is a multiple of $D\asymp_{\beta,L}m$, and its bad primes carry logarithmic weight $\ln D=\ln m+O_{\beta,L}(1)$. This example attains the leading logarithmic budget for the first test on a sequence of dyads, and it defeats every prime in a window with endpoints $(1+o(1))\ln m$ and $(2+o(1))\ln m$. It is conditional on failure of the gap and does not give a small unit.

There is also an obstruction for a single preset stride at each width. Still assuming failure of Lehmer, let $q=q(N)\to\infty$ be any prescribed prime with $q=o(N)$. On a positive proportion of primes in every sufficiently large bin $2^{N-1}<p<2^N$ one can have $R_q=0$ with $N^{-1}\ln Y$ arbitrarily small. Take $D=q$. The fixed-degree lattice count at the lane lengths $\lfloor N/q\rfloor,\lceil N/q\rceil$ bounds the number of native endpoints by $\exp(N\ln M(\beta)+O_\beta(q\ln(2N/q)))$. The error is $o(N)$ and $\ln M(\beta)$ can be chosen arbitrarily small. The same count of norms of representative differences and the same split-prime argument apply. More generally $D$ can be any prescribed squarefree product with $D=o(N)$, smallest prime divisor tending to infinity, and $\sum_{q\mid D}(q-1)^{-1}=o(1)$. All primes dividing $D$ then give $R_q=0$ at the same multipliers.
