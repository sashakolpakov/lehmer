# Where reversal matchings lose exponential growth near the plastic number

For a prime $p$, put $n=\lfloor\log_2p\rfloor$. Let $Y=|S_n(x)|$ count the ordinary binary sums on $1,x,\ldots,x^{n-1}$. Let $\nu$ be the largest number of words with pairwise different sums both at $x$ and at $x^{-1}$. Write $\theta=1.324717957\ldots$ for the real root of $T^3-T-1$, and $b=\log_2\theta=0.40568523\ldots$.

For each $\eta>0$ there is a constant $c_\eta>0$ and a set of primes of relative natural density $2/3$ with the following property. At a multiplier of order greater than $p^{1/3}$ at each such large prime,
```math
       p^{b-o(1)}\le Y\le p^{b+\eta},\qquad \nu\le Yp^{-c_\eta}.
```

The deficit occurs at the original binary width. The support exponents in this construction converge, for each choice of a fixed block length $l$, to $b_l=l^{-1}\log_2|S_l(\theta)|$, and $b_l\to b$ as $l\to\infty$. On a density-one set of primes a single disagreement on reversal already forces $Y\gg p^{0.40361289}$ at these orders. A deficit $\nu\le Yp^{-\delta}$ forces the stronger $Y\gg p^{\min(0.45,0.40361289+\delta)}$ there. The examples above show that the infimum of exponents allowing an exponential deficit on a positive-density prime set is at most $b$. Together these results place that infimum in $[0.40361289,0.40568524]$. [Lower bound from fair-word collisions and its prime quantifiers](optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md)

## Two uniquely represented endpoints at every width

Read bit strings from the highest exponent to the lowest. Start with
```text
000000101
111110100
```
and append the same infinite periodic string to each, stopping after any desired number of bits. One period is $1010010100101$ (thirteen digits). At every resulting length $l\ge9$, the strings represent two different sums at $\theta$, each with a unique binary representation at that length. Their readings at $\theta^{-1}$ agree. Consequently two vertices on one side of the width-$`l`$ bipartite incidence graph have, between them, just one neighbor.

Here is a finite certificate of the assertion for infinitely many lengths. Represent $a+b\theta+c\theta^2$ by its triple of integers. Appending a digit difference $e$ updates the triple to $(c+e,a+c,b)$. For a prescribed string keep the number of alternative prefixes giving each difference, capped at two. On appending a prescribed digit try both alternative digits. A difference $z$ with $|z|>4$ can never return to zero: if it could, the remaining digits, after division by the corresponding power of $\theta$, would give $|z|\le1/(\theta-1)<4$. The verifier discards a triple only when the entire rational enclosure from $13247/10000<\theta<13248/10000$ lies outside $[-4,4]$. Counts at zero therefore give the exact uniqueness answer. For each seed that count is one after the seed and after each of the next 52 bits. For each seed the entire dictionary of 62 triples and counts after three periods is identical to its dictionary after four. The digit transitions are deterministic, proving all subsequent widths. Direct enumeration checks uniqueness at width nine. The two seeds have different evaluations at $\theta$ and their reversals have equal evaluations there by reduction modulo $T^3-T-1$. Appending common bits multiplies their polynomial difference by a power of $T$, preserving both assertions. [Runnable integer certificate](verify_plastic_reversal_words.py)

## The cost of using both readings on independent blocks

Let $Y_l=|S_l(\theta)|$. Use the normalized reversed reading $\theta^{l-1}U(\theta^{-1})$, whose support also has size $Y_l$. Let $u$ be the uniform distribution on this support. For the two endpoint marginals $P,Q$ of any law on attainable edges, the two-vertex set $L$ above satisfies $P(L)\le Q(N(L))$ and $|N(L)|=1$. Thus the total variation distances satisfy
```math
 \|P-u\|_{\rm TV}+\|Q-u\|_{\rm TV}\ge1/Y_l .
```

On $m$ independent copies of the incidence graph, take the uniform law on an arbitrary matching of size $K$. Each complete left or right tuple then has entropy $\ln K$. Summing the marginal entropy bounds on both sides and applying Pinsker's inequality in natural logarithms to each coordinate gives
```math
 \ln K\le m\left(\ln Y_l-\frac{1}{2Y_l^2}\right).
```

The ordinary support for the same product is $Y_l^m$. At a single block, the positive real powers of $\theta<2$ have ordinary subset sums with maximum gap at most one: if the first $j$ weights reach total $S$, adding the next weight leaves a gap bounded by the larger of the old gap and $\theta^j-S\le1$. Their range has length $(\theta^l-1)/(\theta-1)$, giving $Y_l\ge\theta^l$ for $l\ge1$. The two other conjugates have common modulus $\rho=\theta^{-1/2}$. A nonzero difference of two endpoints is an algebraic integer. At either of those embeddings its magnitude is at most $1/(1-\rho)$, so its absolute magnitude at the real embedding is at least $(1-\rho)^2$ by the integer norm. Packing the real interval gives $Y_l\le256\theta^l$. The lower and upper bounds prove the stated limit for $b_l$. Also $Y_l<2^l$ for $l\ge4$ because $\theta^3=1+\theta$.

## Transfer at the logarithmic prime width

Fix $l\ge9$. On the dyad $X=2^n\le p<2X$, take the largest prime $m\le n/l$. The prime number theorem gives $s=n-ml=o(n)$. For all sufficiently large $m$, the positive root $\alpha=\theta^{1/m}$ has degree $m$ over $K=\mathbb Q(\theta)$. Indeed, if $\theta$ were an $`m`$th power in $K$, its root would be an algebraic unit whose conjugate absolute values are bounded independently of $m$. Finiteness at bounded degree and height leaves only finitely many such roots; a nontorsion root cannot serve two different $m$. A proper monic factor of $T^m-\theta$ of degree $0<j<m$ would give the product $z$ of its roots in $K$ with $z^m=\theta^j$. Since $m$ is prime, Bézout's identity would make $\theta$ an $`m`$th power in $K$. Thus the integral minimal polynomial is $T^{3m}-T^m-1$ and its Mahler measure is $\theta$.

The first $ml$ positions split into $m$ lists according to their exponents modulo $m$. The powers $1,\alpha,\ldots,\alpha^{m-1}$ are a basis over $K$, as are the corresponding inverse powers. Therefore the bipartite graph on these positions, up to coordinate bijections on either side, is precisely the product considered above. At width $n$ the remaining $s$ bits give at most $2^s$ translates. Write $A_n,B_n$ for the native support and the native maximum matching at width $n$. A matching restricted to any one translate is a matching there, so
```math
 Y_l^m\le A_n\le 2^sY_l^m,\qquad
 B_n\le 2^s\exp\left(m\ln Y_l-m/(2Y_l^2)\right).
```

Choose one native word per forward endpoint. For any two representatives, their nonzero integral difference has absolute norm at most $n^{3m}\theta^{n-1}$ and can vanish at a reducing prime in the dyad only when that prime divides the norm. Thus each pair contributes at most $O_l(\ln n)$ candidate primes, simultaneously for all reducing roots. Since $A_n=X^{b_l+o(1)}$ and $b_l<1$, choose $2\delta<1-b_l$. Apart from $O_l(X^{1-\delta})$ primes after reducing $\delta$ slightly, at most $A_n X^{-\delta}$ pairs collide. Deleting one representative per colliding pair gives $Y\ge(1-X^{-\delta})A_n$ at every reducing mark there. Also $Y\le A_n$, and $\nu\le B_n$ as a modular matching lifts to word representatives whose native endpoints remain distinct on both sides. The previously proved product construction gives an exact matching limit for the three-place golden-ratio blocks. Here the Hall inequality already gives the needed strict deficit. [Tensor matchings and prime transfer](how-many-ordinary-sums-can-be-matched-under-reversal-at-the-binary-width.md)

The cubic is irreducible with discriminant $-23$ and Galois group $S_3$. The primes with at least one cubic root $y$ have relative density $2/3$ by Chebotarev (three transpositions and the identity). Remove $p\equiv1\pmod m$, costing $O(X/(m\ln X))$ primes in each dyad by Brun–Titchmarsh. Then each such $y$ has a unique $`m`$th root $x$ in the prime field. A root $y$ of order at most $(2X)^{1/3}$ forces $p$ to divide one of the nonzero norms $N_{K/\mathbb Q}(\theta^j-1)$ for $j\le(2X)^{1/3}$. Their logarithms total $O(X^{2/3})$, so these exceptional primes too have density zero. At the remaining primes every such $x$ has order greater than $p^{1/3}$. The discarded sets have density zero also in partial dyads, since their full-dyad counts are $o(X/\ln X)$. [Milne, Chebotarev's theorem and cubic splitting types](https://www.jmilne.org/math/CourseNotes/ANTc.pdf#page=149) · [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

Take $l$ large enough that $b_l<b+\eta$. Since $m/n\to1/l$, the estimates give $\nu/Y\le p^{-c_\eta}$ for all sufficiently large retained primes with, for instance, $c_\eta=1/(4lY_l^2\ln2)$. Varying $\eta$ may change the prime set and this constant. This construction has positive ordinary growth throughout. Uniform exponential ordinary growth over every high-order multiplier remains open.
