# How many states the least binary representatives of a Salem number need

Let $`1<\beta<\sqrt2`$ be a fixed Salem number of degree $`d`$. Let $`A_n(\beta)`$ be the values of the binary polynomials on sites $`0,\ldots,n-1`$, including leading zeros. Suppose a deterministic finite automaton accepts a set $`L_n`$ of length-$`n`$ words representing every one of these values. The automaton may be chosen separately at each width. If it has $`q`$ states, choose any one unit-circle conjugate $`z`$ and put $`\delta_q=\min_{1\le j\le q}|1-z^j|>0`$. There are positive constants depending only on $`\beta`$ such that

```math
 \ln\frac{|L_n|}{|A_n(\beta)|}\ \ge\ \frac{c_\beta n\delta_q^4}{q^2}-C_\beta q^2.                  \tag{1}
```

An automaton choosing precisely one representative per value therefore satisfies

```math
 n\ \le\ C_\beta q^4\delta_q^{-4}.               \tag{2}
```

This forces $`q\gg_\beta n^{\epsilon_\beta}`$ with some $`\epsilon_\beta>0`$ at every width. At an unbounded sequence of widths the stronger bound $`q\gg_\beta n^{1/8}`$ holds with an absolute exponent. Both conclusions apply in either reading direction, in particular to lexicographic representatives. For every fixed finite dictionary of genuine lexicographically forbidden binary blocks, its avoiding words have exponential growth rate strictly larger than $`\beta`$. Indeed all the lexicographically first representatives avoid each such block, since a smaller equal factor can replace any occurrence. A finite dictionary admits a deterministic avoidance automaton. Equation (1) then gives exponential redundancy at every sufficiently large width. The full endpoint count has growth rate $`\beta`$. [Native cardinality for fixed Salem numbers, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md) · [Earlier bounds for a prescribed number of forbidden blocks](../2026-12-09/how-many-concrete-forbidden-blocks-can-explain-slow-normal-words.md)

## A rotated sum along a uniformly sampled accepted word

Write $`z`$ for any nonreal conjugate of $`\beta`$ on the unit circle. It has infinite multiplicative order. Read the digits in order, and set $`S(z)=\sum_{j<n}b_jz^j`$. Reversing the reading order conjugates this quantity and multiplies it by $`z^{n-1}`$, preserving its modulus.

In a strongly connected component containing a cycle let $`B`$ count its labeled edges, let $`\lambda`$ be its Perron eigenvalue and let $`h>0`$ be a right Perron vector. Each internal edge from state $`i`$ to state $`j`$ receives probability $`h_j/(\lambda h_i)`$. These probabilities give a Markov transition matrix $`P`$. Its paths conditional on their two endpoints and length are uniform, since the probabilities telescope. Also $`1\le\lambda\le2`$, and $`\max h/\min h\le2^{q-1}`$ by following paths of length at most $`q-1`$.

For any complex vector $`f`$ with $`\|f\|_\infty=1`$, rotate so that $`f_i=1`$ at some state. The $`q+1`$ phases $`z^{-t}`$, $`0\le t\le q`$, have mutual distances at least $`\delta_q`$. At least one of their open disks of radius $`\delta_q/2`$ contains none of the at most $`q`$ state values of $`f`$. For that $`t`$, the inequality $`|1-u|^2\le2(1-\mathop{\mathrm{Re}}u)`$ on the unit disk gives $`1-\mathop{\mathrm{Re}}(z^t P^t f)_i\ge\delta_q^2/8`$. Telescoping also bounds this quantity above by $`t\|(I-zP)f\|_\infty`$. Consequently for every stochastic transition matrix on at most $`q`$ states,

```math
                \|(I-zP)^{-1}\|_\infty\le 8q/\delta_q^2=:W_q.          \tag{3}
```

Write $`g_i`$ for the expected next digit from state $`i`$ and take $`f=(I-zP)^{-1}g`$. At successive states $`X_j,X_{j+1}`$ the variable $`D_{j+1}=b_j-f(X_j)+zf(X_{j+1})`$ has conditional mean zero and modulus at most $`1+2W_q`$. On a component segment of length $`k`$,

```math
 \sum_{j\lt k} b_j z^j = f(X_0)-z^k f(X_k)+\sum_{j\lt k}z^jD_{j+1}.        \tag{4}
```

Applying the bounded-increment martingale inequality to both real coordinates gives an upper bound $`4\exp(-t^2/(CkW_q^2))`$ for the probability that the modulus exceeds $`2W_q+t`$ before conditioning on the terminal state. Here and below unadorned constants are absolute.

Every feasible terminal state, at any prescribed feasible length $`k`$, has probability at least $`2^{-Cq^2}`$. For a proof fix a terminal state $`y`$ and choose shortest paths from and to $`y`$ at each component vertex. Form return walks at $`y`$ by joining these two paths at one vertex, and by joining them across each directed edge. Their positive lengths are at most $`2q`$ and have gcd equal to the component period $`h_0`$. Indeed modulo their gcd the distance from $`y`$ increases by one along every edge, hence every return length is divisible by this gcd. The opposite divisibility holds since all the chosen walks are returns.

Every multiple of $`h_0`$ beyond $`4q^2`$ is a sum of those lengths. After division by their gcd, take the smallest generator $`a`$. Any residue modulo $`a`$ can be reached from zero in at most $`a-1`$ generator steps, and copies of $`a`$ fill every larger integer in that residue. Thus for $`J=\lceil 6q^2\rceil`$ every remaining length $`J`$ of the appropriate residue from a state to $`y`$ admits a path, by first using a shortest path and then return walks. If $`k>J`$, all states reachable at time $`k-J`$ have the required residue by the cyclic classes. A single path in the last $`J`$ steps has probability at least $`2^{-J-q}`$. For $`k\le J`$ use any feasible path directly. This proves the conditioning cost.

Now fix the component itinerary of an accepted path, its crossing edges, its segment lengths and all segment endpoints. Uniform words with these data correspond to uniform paths since the automaton is deterministic. Sample the component chains independently from their given starting states, and condition on all their terminal states. This conditioning costs at most $`\exp(Cq^2)`$ since the component sizes $`q_j`$ satisfy $`\sum q_j^2\le q^2`$. Components without an internal edge have zero internal length. Use the known global phase for each segment in (4). All the martingale increments together form one bounded-increment martingale before conditioning. The at most $`q-1`$ crossing digits and the telescoping boundary terms have total modulus at most $`q(2W_q+1)`$. Hence for a uniform accepted word from any nonempty $`L_n`$,

```math
 \Pr\{|S(z)|\ge T\}\le
       \exp\!\left(C q^2-\frac{cT^2}{nW_q^2}\right).                    \tag{5}
```

Above twice the total boundary bound apply the martingale inequality before conditioning and multiply by the conditioning cost. Below that cutoff the display holds on increasing $`C`$. Averaging over the conditioned data completes the estimate.

## Counting the distinct endpoints that the automaton must reach

Write $`a=d-2`$ for the number of real dimensions in the neutral coordinates. The native lower bound gives $`|A_n(\beta)|\ge c_\beta\beta^n n^a`$. The number of integral endpoints with every neutral conjugate of modulus at most $`R`$ is at most $`C_\beta(1+\beta^n R^a)`$. Indeed the expanding coordinate lies in an interval of length $`O_\beta(\beta^n)`$ and the contracting coordinate in one of length $`O_\beta(1)`$. In the box obtained by scaling to unit lengths, two distinct points are at sup-norm distance at least $`c_\beta(\beta^n R^a)^{-1/d}`$ by the nonzero integral norm of their difference. Volume packing gives the claim.

For the single chosen conjugate, requiring $`|S(z)|\le R`$ and using the trivial bound $`n`$ at the other neutral pairs gives $`O_\beta(1+\beta^n n^{a-2}R^2)`$ by the same packing argument. Choose a fixed $`\eta_\beta>0`$ small enough that at least half the native endpoints have $`|S(z)|\ge\eta_\beta n`$ at this one conjugate. This holds at all sufficiently large widths. For a surjective language each such endpoint requires an accepted word. Compare (5) at $`T=\eta_\beta n`$ with half the native endpoint count. Substituting (3) gives (1) after adjusting the constants for bounded widths. If the representatives are unique, (1) gives (2).

For a fixed nontorsion algebraic $`z`$ the linear forms in logarithms bound gives $`|1-z^\ell|\ge c_z\ell^{-B_z}`$ with some positive $`B_z`$ for every $`\ell\ge1`$. In particular (2) yields $`q\gg_\beta n^{1/(4+4B_z)}`$ at every width. [Baker–Wüstholz bound in multiplicative form, Corollary 5.2.4](https://webspace.science.uu.nl/~beuke106/diophantine/LinearForms.pdf#page=3)

The subsequence exponent uses only elementary continued fractions. Write $`z=e^{2\pi i\theta}`$ and take $`Q=b_{j+1}-1`$ for successive convergent denominators $`b_j,b_{j+1}`$ of the irrational $`\theta`$. The best approximation property and the convergent error bound give $`\|\ell\theta\|\ge\|b_j\theta\|>1/(b_j+b_{j+1})`$ for $`1\le\ell\le Q`$. Hence $`\delta_Q\gg1/Q`$. Every width handled with at most $`Q`$ states obeys $`n\le C'_\beta Q^8`$ by (2). Take $`n=\lfloor C'_\beta Q^8\rfloor+1`$ for these unbounded $`Q`$.

For a fixed automaton a second consequence holds even if it represents only part of the support. If evaluation on its accepted words is injective at width $`n`$, at least half those words lie in a common neutral box of radius $`C_{\beta,L}\sqrt n`$ by (5). Hence $`|L_n|\ll_{\beta,L}\beta^n n^{a/2}`$. If evaluation is arbitrary and the language growth rate is at most $`\beta`$, the number of distinct represented endpoints is $`O_{\beta,L}(\beta^n (n\ln(2n))^{a/2})`$. Indeed a fixed regular language of this growth rate has $`|L_n|\le C_L n^{q}\beta^n`$ by its trimmed transition matrix. Taking $`T=C_{\beta,L}\sqrt{n\ln(2n)}`$ makes the expected fraction outside the box smaller than $`n^{-q-1}`$.

## Conjugates close to the unit circle

For a general algebraic unit and a conjugate $`rz`$ with $`r>0`, $`|z|=1`$, the same argument applies when $`z^\ell\ne1`$ for $`1\le\ell\le q`$. In (3) use $`W=8q\max_{1\le\ell\le q}|1-z^\ell|^{-2}`$. With $`D_{j+1}`$ as before, summing (4) with weights $`r^j`$ gives a martingale part with squared-increment bound $`(1+2W)^2\sum_{j<n}r^{2j}`$. The endpoint and variation terms have modulus at most $`2W\max(1,r^{n-1})`$ on each segment, including its initial radial weight, by summation by parts for the monotone sequence $`r^j`$. Thus (5) holds with $`n`$ in the denominator replaced by $`\sum_{j<n}r^{2j}`$ and $`W_q`$ replaced by $`W`$ when the digits are read from low exponents to high. Reversal uses the reverse sequence of radial weights and gives the same estimate. For $`n|\ln r|\le1`$, this coordinate still has fluctuations of order at most $`\sqrt n`$ for a fixed automaton and an angle bounded away from its finitely many resonances. This supplies a restriction on regular representatives across all widths. A positive lower bound on $`n^{-1}\ln|A_n|`$ uniform over nontorsion units remains open.

## The membership test at the two prescribed prime strides

Let $`\gamma`$ be a fixed nontorsion unit with a binary collision, and choose $`k+1`$ as its first collision width. Put $`Y_j=|A_j(\gamma)|`$. Then $`Y_k<Y_{k+1}<2Y_k`$ because a finite subset of a torsion-free group cannot equal its translate by $`\gamma^k\ne0`$. Read words from high exponents to low, and let $`F_i`$ be the set of $`k`$-digit suffixes making a canonical word after the digit $`i`$. A leading zero preserves canonicality of its suffix, and every suffix of a canonical word is canonical. Thus $`F_1\subset F_0`$, with $`|F_0|=Y_k`$ and $`|F_1|=Y_{k+1}-Y_k`$. Fix $`v_+\in F_1`$ and $`v_-\in F_0\setminus F_1`$.

Suppose $`\theta^b=\gamma`$ and $`[\mathbb Q(\theta):\mathbb Q(\gamma)]=b`$. At every width $`n\ge b(k+1)`$ a word at $`\theta`$ is canonical exactly when the subsequence in each exponent class modulo $`b`$ is canonical at $`\gamma`$. Indeed equality means separate equality in all the independent coordinates $`1,\ldots,\theta^{b-1}`$. In a product of word fibers, taking each separate lexicographic minimum gives the lexicographic minimum of the interleaving.

Set all high digits to zero except for the $`b`$ sites just before the final $`bk`$ digits. Put ones in these sites according to a subset $`S`$ of the residue classes. In the low digits choose $`v_-`$ in a set $`T`$ of lanes and $`v_+`$ elsewhere. The complete word is canonical precisely when $`S\cap T=\varnothing`$. Consequently every exact recognizer, even nondeterministic and with transition rules varying from site to site, needs at least **$`2^b`$ distinct states at this single cut**. For each $`S`$ take an accepting path on the pair $`(S,S^c)`$. If two distinct such paths shared the cut state, both crossed pairs would be accepted, whereas at least one has a nonempty intersection.

A randomized one-pass recognizer with worst-case error $`\epsilon<1/2`$ needs at least $`b(1-h_2(\epsilon))`$ bits of memory at the same cut, where $`h_2`$ is binary entropy in bits. With $`T=\{i\}`$ the suffix reads the $`i`$th bit of the prefix set. For uniform independent high bits and public randomness, the conditional entropy of each high bit given the memory and randomness is at most $`h_2(\epsilon)`$ by the binary error bound. Subadditivity of conditional entropy bounds the total missing information by $`b h_2(\epsilon)`$. Giving both sides all random bits in advance includes algorithms with private randomness.

For Lehmer's Salem number $`\gamma=1.176280818\ldots`$, take $`m=\lceil\log_2p\rceil`$ and the first two primes $`r,s>\sqrt m`$. At the compatible centers with $`w^{rs}`$ reading $`\gamma`$, the two stride lifts have relative degrees $`b=s,r`$. A signed difference at width $`m`$ with nonzero native value has absolute norm at most $`m^{10b}\gamma^{m-1}<p`$ for all sufficiently large primes. Consequently the entire labeled word partition is native at both strides, and so are their canonical languages. At the same high-order centers, the two supports have size $`p^{\log_2\gamma+o(1)}`$, yet testing membership in either set of canonical words needs $`2^{(1+o(1))\sqrt m}`$ or more states at the indicated cut. This last claim concerns the canonical representatives specifically. [Degree, compatibility and simultaneous existence of the centers](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#the-first-width-at-the-two-prescribed-strides-for-lehmers-number)
