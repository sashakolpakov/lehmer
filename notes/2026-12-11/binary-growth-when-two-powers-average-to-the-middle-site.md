# Encoding two with three forward powers forces nearly full binary growth

Write $`S_n(x)=\{\sum_{0\le j<n}b_jx^j:b_j\in\{0,1\}\}`$, and let $K_2(x)$ be the reciprocal collision probability for two independent fair words. A signed representation of $2$ by three distinct strictly positive powers forces original binary growth of exponent one, apart from a small-order condition. Four forward powers can already give exponent $\log_2\theta=0.405685\ldots$, where $\theta^3=\theta+1$ and $\theta>1$. The same exponent is the sharp lower bound when two signed powers on opposite sides of a site replace two copies of that site. Their sharp collision exponent is slightly smaller.

More precisely, fix $A>0$ and put $n=\lfloor\log_2p\rfloor$. On a set of primes of relative natural density one the following statements hold simultaneously for $x\in\mathbb F_p^\times$, integers $1\le a,b\le n^A$ and signs $\epsilon,\delta$. In each two-site relation exclude the case where both signed summands individually equal one.

1. If $\epsilon x^a+\delta x^b=2$ with $a\ne b$, then $K_2(x)\gg_A p/n^{3A+4}$. This also holds with both exponents negated, and for the one-site equation $x^a=\pm2$.
2. If $\epsilon x^a+\delta x^{-b}=2$, then $|S_n(x)|\ge\lceil\theta^n\rceil$ for all sign choices.
3. In the same opposite-side relation, $K_2(x)\ge(1-o(1))(4/\lambda)^n$, where $3.01951905264<\lambda<3.01951905266$. Both exponents are attained on a density-$`2/3`$ set of primes with $a=2,b=5$ and both signs positive. The support and collision exponents are respectively $0.40568523\ldots$ and $0.40568122\ldots$.

There are stronger bounds away from primitive span seven. Put $g=\gcd(a,b)$ and $h=(a+b)/g$. If $h\ne7$ and $\epsilon^{b/g}\ne\delta^{a/g}$, then $K_2(x)\gg_A p/n^{3A+4}$. For arbitrary signs, $h\ge4$ and $h\ne7$, one has $|S_n(x)|\gg_A p\exp(-3n/h^{3/2})/n^{3A+4}$. In particular every sequence of these relations with $h\to\infty$ has support exponent one. The Shannon entropy of the ordinary fair word is also $(1-o(1))n\ln2$ on every such sequence.

For arbitrary signs $\epsilon,\delta,\rho$, integers $0<a<b<c\le n^A$ and $`\mathop{\mathrm{ord}}_p(x)\nmid6\gcd(a,b,c)`$, the three-site conclusion is

```math
 \epsilon x^a+\delta x^b+\rho x^c=2
 \quad\Longrightarrow\quad K_2(x)\gg_A p/n^{4A+4}.
```

An unrestricted exponent taking $x$ to $2$ exists for every primitive root. The same-side statement uses the specified range of exponents. Earlier work treats the one-site case at every prime for short exponents and on density-one sets with larger exponents. [Every-prime estimate for a power equal to two](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-at-roots-of-doubling-in-prime-cycles.md) · [Bounds through power-sized exponents](when-a-rational-power-of-an-original-multiplier-forces-a-square-root-of-distinct-sums.md)

## What happens at an algebraic root

A complex root of unity in either two-site relation must have both signed summands equal to one, by equality in the triangle inequality. The same argument shows that any root on the unit circle is a root of unity. A nontorsion algebraic unit has a conjugate of modulus strictly below one by Kronecker's theorem. At that conjugate two strictly positive powers cannot sum to two, even with sign changes. A nonunit cannot be a root of a nonzero signed difference of binary words, since trimming the lowest monomial leaves unit extreme coefficients. This proves native binary injectivity at every nondegenerate same-side factor. It also holds for the nonunits with a power equal to $\pm2$. When both exponents are negative, apply the assertion to $x^{-1}$, since reversing a word preserves its collision partition up to the common scalar $x^{1-n}$.

In the opposite-side case the cleared polynomial is monic up to sign with constant term $\pm1$. Every nontorsion root $\alpha$ is nonreciprocal. Indeed, if both $\alpha$ and $\alpha^{-1}$ satisfied the relation, $U=\epsilon\alpha^a$ and $V=\delta\alpha^{-b}$ would satisfy $U+V=U^{-1}+V^{-1}=2$. This gives $UV=1$ and then $U=V=1$. Thus $M(\alpha)\ge\theta$ by Smyth's theorem. [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

## Why the three forward sites can be anywhere

Let $F(T)=-2+\epsilon T^a+\delta T^b+\rho T^c$. It is monic up to sign, with constant term $-2$ and $`M(F)\le\|F\|_2=\sqrt7`$ by Jensen and Parseval. Some irreducible factor is a nonunit with measure at least two. Thus each unit factor has measure at most $\sqrt7/2<\theta$, so Smyth would make any nontorsion unit factor reciprocal.

Take a conjugate $\alpha$ of a putative nontorsion unit root with $|\alpha|<1$. Write $U=\epsilon\alpha^a$, $V=\delta\alpha^b$, $W=\rho\alpha^c$. All three have modulus strictly below one. Since their sum is two, each real part is positive, as the other two real parts are each strictly below one. Hence

```math
 \mathop{\mathrm{Re}}(U^{-1})=\mathop{\mathrm{Re}}(U)/|U|^2>\mathop{\mathrm{Re}}(U)
```

and likewise for $V,W$. But reciprocity requires $U^{-1}+V^{-1}+W^{-1}=2$, contradicting the strict increase of the sum of real parts. This rules out every nontorsion unit factor, independently of the exponents and their common divisor.

At a torsion root the three signed monomials $U,V,W$ are roots of unity of sum two. Every conjugate of $U$ has $|2-U|\le2$ and hence real part at least $1/4$. Averaging its primitive conjugates gives $\mu(q)/\phi(q)\ge1/4$ for $`q=\mathop{\mathrm{ord}}(U)`$. This leaves $q=1,6,10$ by $\phi(q)\le4$ and $\mu(q)>0$. A primitive tenth root has a conjugate of negative real part. Applying this to each summand gives one $1$ and the two conjugate primitive sixth roots. In particular the original root has order dividing $6g$.

Consequently every nondegenerate reduction is a root of a nonunit factor. One may replace the order condition by the sharper exclusion of a permutation of $(1,\zeta,\zeta^{-1})$ as the three signed summands, with $\zeta$ of order six. As a finite check, for all $`231\,008`$ signed primitive triples of span at most $60$ the gcd of the host and its reversal divides $T^6-1$. [Exact gcd check](verify_three_positive_sites_for_doubling.py)

## An integer target with one extra summand

The same argument applies to every integer $k\ge2$ represented by $k+1$ signed powers at distinct strictly positive sites $a_i\le J=\lfloor n^A\rfloor$. Put $g=\gcd_i a_i$ and $N_{J,k}=2^{k+1}\binom{J}{k+1}$. On a single density-one prime set for fixed $A$, simultaneously over these $k$, the choices of sites and signs, and all $x$ with $`\mathop{\mathrm{ord}}_p(x)\nmid6g`$, one has

```math
 \sum_{i=1}^{k+1}\epsilon_i x^{a_i}=k
 \quad\Longrightarrow\quad
 K_2(x)\gg_A \frac{p}{n^4 J k^2 N_{J,k}} .
```

In particular the exponent is one for every fixed $k$, and also whenever $\ln N_{J,k}=o(n)$. For the monic host up to sign with constant $-k$, the product of the measures of its nonunit factors, counted with multiplicity, is at least $k$ by the product of their absolute constant coefficients. Each unit factor has measure at most $\sqrt{k^2+k+1}/k\le\sqrt7/2<\theta$. At a contracting conjugate of a nontorsion unit root, each signed summand has positive real part because the other $k$ summands each have real part less than one. Inversion would strictly increase their sum of real parts, contradicting reciprocity. With at most $k$ forward summands a contracting conjugate already excludes every nontorsion unit by the triangle inequality.

For a torsion root, each signed summand $U$ satisfies $|k-U|\le k$ at every conjugate. Thus every conjugate has real part at least $1/(2k)>0$. Only roots of unity of order one or six have this property. At odd order $q\ge3$ use the primitive exponent $(q-1)/2$. At $4\mid q$ use $q/2-1$, with real part zero for $q=4$. At $q\equiv2\bmod4$, $q\ge10$, use $q/2-2$, which is coprime to $q$ and gives negative real part. Order two is excluded directly. The total real deficit from $k+1$ copies of one is exactly one, so two summands are conjugate primitive sixth roots and the others equal one. In particular the order of the original root divides $6g$.

To obtain the simultaneous estimate when $k$ varies, use the dyadic prime charges of the transfer argument below. For one host the sum of its factor degrees is at most $J$ and the sum of their log measures is at most $\ln(2k+1)$. The total expected charge for this host is $O(J\ln n/n+\ln(2k+1))\ll J\ln n$. Give each host of this arity weight $1/(k^2 N_{J,k})$ and sum over $k$. The total is still $O(J\ln n)$. Markov at $2^{-n}Jn^4$ removes $O(2^n\ln n/n^4)$ primes. Undoing each weight bounds the excess collision probability there by $2^{-n}Jn^4 k^2 N_{J,k}$. All eligible factors are nonunits and contribute native probability $2^{-n}$.

## Binary representatives from a directed chip-firing relation

For every opposite-side relation with $\epsilon^{b/g}=\delta^{a/g}$, where $g=\gcd(a,b)$, and every nontorsion root $\alpha$ we have

```math
 \lim_{N\to\infty}\frac{\ln|S_N(\alpha)|}{N}=\ln M(\alpha),
 \qquad |S_n(\alpha)|\ge M(\alpha)^n\quad(n\ge1).
```

Choose $`\omega\in\{1,-1\}`$ with $\omega^{a/g}=\epsilon$ and $\omega^{b/g}=\delta$. Such a choice exists precisely under the sign condition, since $a/g,b/g$ are coprime. Let $N$ run through multiples of $2g$ exceeding $2(a+b)$. Work in the finite additive group

```math
                   H_N=\mathbb Z[\alpha]/(\alpha^N-1).
```

For $j=r+gt$, $0\le r<g$, let $v_j=\omega^t\alpha^j$ in this group. The $v_j$ are periodic modulo $N$, generate the group, and obey $2v_j=v_{j+a}+v_{j-b}$. Binary sums of the $v_j$ are translates of the ordinary binary sums because changing the sign at a site complements its bit.

View the sites modulo $N$ as vertices with directed edges $j\to j+a,j-b$. The graph has $g$ strongly connected components, one for each $r$ modulo $g$. Indeed on a finite cyclic group the directed steps generate their additive subgroup, and $\gcd(N,a,b)=g$. Mark one sink in each component. A firing subtracts two chips from a vertex and adds one at each successor. It preserves the value in $H_N$ and the total number of chips in that component.

Start with any integral vector representing an element of $H_N$. If $P$ is the minimal polynomial of $\omega\alpha^g$, then $P(1)\ne0$. Adding its coefficient vector on the sites $r,r+g,\ldots$ leaves the represented value unchanged. For sufficiently large $N$ this lets us put each component total in $[0,|P(1)|-1]$. Next use integral combinations of firing vectors to make all nonsink entries nonnegative, allowing a negative sink entry. To justify this operation, delete the sink row and column from the firing matrix of each component. The resulting integer matrix has full rank. A vector in its left kernel extends by zero at the sink to a function equal to the mean of its two successors at every nonsink vertex. The maximum principle and reachability of the sink force this function to vanish. The reduced integer column lattice therefore contains a positive multiple of the all-ones vector, as required.

Now fire any nonsink vertex carrying at least two chips. Nonsink entries stay nonnegative, and their total can only decrease. The process terminates. An infinitely fired vertex would send infinitely many chips to each successor, forcing every nonsink successor to fire infinitely since nonsink entries are bounded. A directed path to the sink would then send infinitely many chips there, contradicting the bound on the nonsink total. The final nonsink entries are all binary. Each sink entry is the prescribed component total minus a number between zero and $N/g-1$. There are $O_\alpha(N)$ choices per sink, with constants allowed to depend on the fixed relation. Consequently

```math
                     |H_N|\le O_{\alpha,a,b}(N^g)|S_N(\alpha)|.
```

Multiplication by $\alpha^N-1$ on the power basis has determinant of absolute value $\prod_i|\alpha_i^N-1|$. No conjugate is on the unit circle, so $N^{-1}\ln|H_N|\to\ln M(\alpha)$. In the other direction the embeddings bound the coordinates of every binary sum by $O_\alpha(\max(1,|\alpha_i|)^N)$. Packing a fundamental cell of the fixed power-basis lattice around each sum gives $|S_N(\alpha)|\ll_\alpha M(\alpha)^N$. Finally $\ln|S_N(\alpha)|$ is subadditive by splitting into consecutive blocks. Its rate is its infimum over all widths, proving both claims. This directed argument uses the ordinary binary digits at each individual algebraic factor. [Sandpiles and algebraic dynamical systems](https://arxiv.org/abs/1707.02281)

## A measure gap for the two opposite sites

For every choice of signs, each nontorsion factor of the opposite-side host either has measure greater than $4/3$, or its minimal polynomial is obtained from $T^3-T-1$ by substituting $\pm T^k$ and possibly reversing and normalizing the leading sign. To see this, first put $g=\gcd(a,b)$, $h=(a+b)/g$ and $i=b/g$. The whole host has the measure of $F=2-\epsilon T^{a/g}-\delta T^{-b/g}$, since power substitution and clearing a monomial preserve the circle integral.

For $h\ge4$, expand $\ln|2-r(\epsilon T^{a/g}+\delta T^{-b/g})|$ for $0<r<1$ on the unit circle. Only multiples $h\ell$ in the power series have a constant term. Its absolute value before division by $h\ell$ is at most $2^{-h\ell}\binom{h\ell}{i\ell}$. For every $s\ge1$ the largest binomial probability $2^{-s}\binom{s}{\lfloor s/2\rfloor}$ is at most $1/\sqrt{s}$. For $s=2j$, induct on $j$ to get the stronger bound $1/\sqrt{2j+1}$ using the ratio $(2j+1)/(2j+2)$, and for $s=2j+1$ use the equal maximum at $2j+2$. Letting $r\uparrow1$ by continuity of polynomial Mahler measure gives

```math
 \ln M(F)\ge\ln2-\frac{1}{h^{3/2}}\sum_{\ell\ge1}\ell^{-3/2}
 >\ln2-3/8>\ln(4/3).
```

The middle inequality follows from the integral test, and $\ln(3/2)>2/5$. For $h=3$, sign change of $T$ and reversal reduce the host to $T^3-2T^2\pm1$. With positive constant its factors are $T-1$ and $T^2-T-1$, giving measure $(1+\sqrt5)/2$. With negative constant it has a root greater than two. For $h=2$ there is either only torsion or the measure is $1+\sqrt2$. Thus whenever the noncyclotomic part is irreducible its measure is greater than $4/3$.

For reducible noncyclotomic part, the classification of Filaseta, Murphy and Vincent gives four factorizations, with changes of the signs of the variable $U=T^k$, leading signs and reversals of individual factors allowed. Their nontorsion factors are generated by the three seeds

```math
       U^3-U-1,\qquad U^3+U+1,\qquad U^4+U^3+U^2+1 .
```

The first seed has measure $\theta$. The second has one real root in $(-3/4,-2/3)$ and a nonreal pair, so its measure lies in $(4/3,3/2)$. To bound the quartic, choose $3/2<t<8/5$ such that $(v-1)(v^2-4)=1$ for $v=t+1/t$. The left side increases from less than one to more than one on this interval. With $s=t^2/(t^2-1)$ and $u=-1/(t^2-1)$ the seed factors over the reals as $(U^2+sU+t)(U^2+uU+1/t)$. Both discriminants are negative, so its measure is $t$. All three measures are less than $\theta^2$ and all three seeds have no unit-circle roots. Every substitution in the classified factorizations still has no unit-circle roots, and every one of its irreducible factors is nonreciprocal by the inverse-sum argument at the original host. Two such factors would have product measure at least $\theta^2$ by Smyth. Hence each substituted seed is irreducible, including after reversal. This proves the gap. [Filaseta, Murphy and Vincent, p. 248](https://doi.org/10.4064/bc118-15)

When $M\ge4/3$ the two-group Gaussian estimate gives a native collision exponent per bit at least $\frac12\log_2(\Theta(1/2)/\Theta(128/81))$, where $\Theta(s)=\sum_{j\in\mathbb Z}e^{-sj^2}$. This exceeds $\log_2(53/40)>\log_2\theta$. Indeed the terms through $|j|=3$ give $\Theta(1/2)>5/2$, and with $q=e^{-128/81}<207/1000$ one has $\Theta(128/81)\le1+2q+2q^4/(1-q^5)<71/50$. This also bounds the support from below. [Two-group Gaussian estimate, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

In the remaining class we can pass to a conjugate, change signs and reverse the word to arrange $\alpha^k=\pm\theta$. Irreducibility gives relative degree $k$, so the $k$ residue classes of sites have independent coordinates over $\mathbb Q(\theta)$. Consequently support and reciprocal collision probability both multiply across lanes. Sign changes within a lane only complement bits and translate its endpoint. At $\theta$ the chip-firing relation below at $a=2,b=5$ gives at least $\theta^m$ values at every width $m$ by the preceding section. The certified returning-state matrix at $\theta$ gives a collision probability asymptotic to a positive constant times $(\lambda/4)^m$. Joining two independent colliding blocks shows that these probabilities are supermultiplicative. Thus the reciprocal collision probability is at least $(4/\lambda)^m$ at every width, including the empty lane. Multiplying proves the claimed native bounds uniformly in $k,n$. [179-state matrix and Perron root enclosure](how-often-a-binary-collision-at-a-prime-survives-reversal.md#counting-both-readings-at-the-plastic-number)

## A signed difference cannot contain the whole incompatible host

Suppose $\epsilon^{b/g}\ne\delta^{a/g}$. If a signed word were divisible by the cleared host, it would have Laurent form $W=(2-\epsilon T^a-\delta T^{-b})Q$ with a nonzero integral Laurent polynomial $Q=\sum q_jT^j$. At an index $j$ with $|q_j|=L=\max_t|q_t|$, the inequality $|2q_j-\epsilon q_{j-a}-\delta q_{j+b}|\le1$ forces at least one of $\epsilon q_{j-a},\delta q_{j+b}$ to equal $q_j$, by integrality. Following one such index each time produces a cycle among the finitely many indices of maximal modulus. Each move is either $-a$ with sign $\epsilon$ or $+b$ with sign $\delta$.

A closed walk on these steps has length a multiple of $h$ and fraction $b/(a+b)$ of its moves equal to $-a$. The number of $-a$ moves in a cyclic window of $h$ consecutive moves therefore averages $b/g$. Sliding the window one place changes this integer by at most one, so one window has exactly $b/g$ such moves. Its displacement is zero, but its sign is $\epsilon^{b/g}\delta^{a/g}=-1$. This contradicts return to the same nonzero coefficient. The whole incompatible host thus divides no nonzero signed word.

An incompatible host has no cyclotomic factor, since equality at a unit-circle point would require both signed terms to equal one. Every reducible case in the cited classification has primitive span seven. Indeed the classified factors after substitution have degrees in the variable $T^k$, even after reversing any factor, and the total degree is $7k$. A trinomial with a strictly intermediate power consequently has normalized span seven, since seven is prime. Away from $h=7$ the incompatible host is therefore irreducible and all native words are distinct. For compatible signs away from $h=7$, the unique nontorsion factor, if present, has the full host measure. The circle bound and the directed chip-firing argument give at least $2^n\exp(-3n/h^{3/2})$ native endpoints when $h\ge4$.

## Transferring the bounds to every qualifying mark on a good prime

On $2^n<p<2^{n+1}$ form the host polynomials, first using word reversal for an entirely negative list and clearing the denominator in the opposite-side relation. There are $O_A(n^{2A})$ two-site hosts and $O_A(n^{3A})$ three-site hosts of degree at most $2n^A$, with coefficient one-norm at most five. Remove cyclotomic factors, with multiplicities, and normalize the leading sign. A root of a removed two-site factor satisfies both signed monomial equalities identically in characteristic zero, hence at every nonzero modular reduction. The order test removes every cyclotomic factor of a three-site host. Thus each eligible finite-field mark is a root of a remaining factor. For the one-site equation there are no cyclotomic factors. Distinct monic irreducible factors of a host have total degree $O(n^A)$ and total log measure at most $\ln5$.

For each such factor $P$ and a random fair difference $W$ of width $n$, charge a prime whenever $P\nmid W$ and $p$ divides $`\mathop{\mathrm{Res}}(P,W)`$. Its log absolute value is at most $(\deg P)\ln n+n\ln M(P)$. Counting dyadic prime divisors and summing over factors and hosts with at most two sites gives total expected charge $O_A(n^{3A+1})$. Markov at $2^{-n}n^{3A+4}$ removes $O_A(2^n/n^3)$ primes, simultaneously for all the marks. At every remaining prime the modular collision probability at a marked factor is at most its native probability plus this threshold. For three sites the extra exponent choice multiplies the charge and threshold by $n^A$. In the forward cases the native probability is $2^{-n}$. For assertion 3 the uniform native collision bound is $(\lambda/4)^n$. The same transfer threshold is $o((\lambda/4)^n)$, which gives the stated relative error.

For assertion 2, choose $\lceil\theta^n\rceil$ words with different native sums at each nontorsion factor. Every pair has a nonzero difference resultant with that factor. The same log bound puts all primes where any chosen pair coalesces in a set of size $O_A(\theta^{2n} n^{3A+1})=o(2^n/n)$, since $\theta^2<2$. The remaining primes preserve at least $\lceil\theta^n\rceil$ original endpoints. Summing the dyadic exceptional counts gives relative natural density one.

To transfer the stronger support bound for growing $h$, choose one representative binary word per native endpoint of each factor. Draw two independent representatives uniformly from this factor's list. The expected native collision probability is exactly $1/|S_n(\alpha)|$, and every resulting difference satisfies the same deterministic resultant bound. Summing its charge over factors and hosts and applying Markov once more gives a modular collision probability at most $1/|S_n(\alpha)|+2^{-n}n^{3A+4}$ simultaneously. The reciprocal is a lower bound for ordinary modular support by Cauchy–Schwarz. For incompatible signs outside span seven the ordinary fair-word transfer already gives the stronger collision conclusion.

For any additive map $f$ from binary inputs to an abelian group, nearly full support also forces nearly full Shannon entropy for a fair input $B$. Put $\varepsilon=n^{-1}\ln(2^n/|S|)$ for its image $S$. Select one representative per endpoint, forming a subset $U$ of uniform cube mass $e^{-n\varepsilon}$. The Hamming distance $D$ from $B$ to $U$ changes by at most one per bit. The bounded-differences inequality gives $e^{-n\varepsilon}=\Pr(D=0)\le\exp(-2(\mathbb ED)^2/n)$, so $\delta=\mathbb ED/n\le\sqrt{\varepsilon/2}$. For each $B$ choose a closest representative $u$ and put $Z=B-u$. Given $f(B)$ and $Z$, the endpoint $f(B)-f(Z)$ identifies $u$ and hence $B$. Subadditivity of entropy, followed by concavity of the binary entropy function $h_{\mathrm b}$ in nats, gives $H(Z)\le n(h_{\mathrm b}(\delta)+\delta\ln2)$ by coding the nonzero coordinates and their signs. It follows that

```math
 H(f(B))\ge n\ln2-n\bigl(h_{\mathrm b}(\delta)+\delta\ln2\bigr).
```

For the two-site marks above, $\varepsilon\le 3h^{-3/2}+O_A((\ln n)/n)$, proving the Shannon conclusion.

At the plastic number, $\theta^7=2\theta^5-1$, so $\theta^2+\theta^{-5}=2$. Its other conjugates have modulus less than one. The embedding upper bound just proved gives $|S_n(\theta)|\ll\theta^n$, and reduction can only decrease support. The polynomial $T^3-T-1$ has a root at a density-$`2/3`$ set of primes by its $S_3$ Galois group, and the two summands are nondegenerate outside finitely many primes. In fact the native and modular collision partitions agree on every pair for all sufficiently large such primes. Each nonzero resultant at the plastic polynomial has absolute value at most $n^3\theta^n<p$. The returning-state asymptotic therefore attains the collision exponent as well. Intersecting with the good set preserves density $2/3$. [Plastic root primes and their binary sums](the-last-shifted-power-that-can-return-to-a-small-ordinary-binary-set.md#the-density-of-primes-at-the-two-consecutive-exponents)

Each of the four sign choices separately attains both opposite-side exponents. Put $z=\theta^{-1}$. Since $\theta^3-\theta^{-4}=2$, one has $-z^4+z^{-3}=2$. Replacing $z$ by $-z$ gives two negative signs at $(a,b)=(4,3)$. Inverting $z$ and interchanging the two terms gives a positive forward and negative backward sign at $(3,4)$. Sign change and inversion preserve both endpoint counts and collision probabilities. The same density-$`2/3`$ reductions work simultaneously.

Four strictly positive sites can already encode two with much smaller original support, even when every coefficient is positive. At $\beta=\theta^{-1}$ one has

```math
                    \beta+\beta^2+\beta^3+\beta^5=2,
```

since $T^5+T^3+T^2+T-2=(T^3+T^2-1)(T^2-T+2)$. Reversal gives $|S_n(\beta)|=|S_n(\theta)|$. The same positive-density reductions thus have original support of exponent $\log_2\theta$. If the target site itself is allowed with coefficient $+1$, an encoding $2=1+U(x)$ is exactly the ordinary signed collision $1-U(x)=0$ on those sites.
