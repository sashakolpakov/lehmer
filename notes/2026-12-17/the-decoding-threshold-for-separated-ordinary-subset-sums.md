# The decoding threshold for separated ordinary subset sums

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Take independent fair bits and write $`X=\sum_{j=0}^{n-1}\epsilon_jx^j`$, with endpoint law $`\mu`$, Shannon entropy $`H`$ in nats, and support size $`Y`$. For $`k`$ independent copies $`X_0,\ldots,X_{k-1}`$ the receiver sees just

~~~math
 W=\sum_{i=0}^{k-1}x^{i n^2}X_i\quad\text{in }\mathbb F_p .
~~~

Let $`s_k(p,x)`$ be the maximum probability of recovering the whole ordered tuple of endpoints from $`W`$. The decoder knows $`p,x,k`$. Several bit strings may represent the same endpoint.

Explicitly, for a stride $`b`$ the optimal success probability is the following finite sum, taking zero for an empty fiber. The notation $`s_k`$ uses $`b=n^2`$.

~~~math
 s_{k,b}(p,x)=\sum_{w\in\mathbb F_p}\max_{\sum_i x^{ib}z_i=w}
                   \prod_{i=0}^{k-1}\mu(z_i).
~~~

**Theorem.** On a set of primes of relative natural density one, uniformly over every eligible multiplier and every positive integer $`k`$, for each fixed $`\epsilon>0`$,

~~~math
 kH\le(1-\epsilon)\ln p\ \Longrightarrow\ s_k(p,x)=1-o(1),
 \qquad
 kH\ge(1+\epsilon)\ln p\ \Longrightarrow\ s_k(p,x)=o(1).
~~~

The second implication holds at every prime. In the first the stride and transmitted sum are prescribed in advance. Uniformity includes multipliers with large support and uneven endpoint probabilities.

More precisely put $`L=\ln p`$. For some absolute $`C`$ and every sufficiently large prime of the stated set, for $`t>0`$ and $`2\le k\le n`$,

~~~math
 1-s_k\le\frac{2kH}{t^2}+
       \exp\!\left(kH+t-L+C\frac{L}{\ln L}\right).                    \tag{1}
~~~

For every $`k`$ at every prime,

~~~math
 s_k\le\frac{2kH}{t^2}+\exp(L-kH+t).                                 \tag{2}
~~~

For example, if $`kH\le L-(C+2)L/\ln L`$, substituting $`t=L/\ln L`$ gives error $`O((\ln L)^2/L)`$. If $`kH>L`$ with $`(kH-L)/\sqrt{kH}\to\infty`$, (2) gives success $`o(1)`$. For $`k=1`$ the observation gives the endpoint exactly. Since $`H\ge\ln2`$ by convolution with the first fair bit, $`k>n`$ is impossible on the subcritical side.

## A weighted collision estimate for all the blocks

Write $`K_-`$ for the reciprocal fair collision probability of the first $`n-1`$ bits. On a dyad $`Q=2^{n-1}\lt p\lt2Q`$, outside $`o(Q/\ln Q)`$ primes, if

~~~math
 K_-\le \frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p},
~~~

each eligible $`x`$ is a reduction of a nontorsion algebraic unit $`\alpha`$ of degree $`d\lt n`$ and bounded log Mahler measure $`H_\alpha`$. The possible minimal polynomials number at most $`\exp(O(\ln Q/\ln\ln Q))`$ on the dyad. We use only the existence of a reduction. Distinct algebraic endpoints may have equal reductions. [Square-root catalogue and exclusion of torsion](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

Put $`h=n^2`$. Over $`\mathbb Q(\alpha)`$, any two distinct tuples of algebraic endpoints have distinct encodings by the powers of $`\alpha^h`$, for every $`k`$ at sufficiently large $`n`$. Indeed, suppose $`\beta=\alpha^h`$ is a root of a nonzero polynomial $`\sum_{i=0}^s c_i T^i`$, with $`c_s\ne0`$ and each $`c_i`$ a difference of endpoints. Each coefficient is an algebraic integer represented by a signed polynomial of degree below $`n`$ and coefficient one-norm at most $`n`$. At every place where $`|\beta|>1`$, the Cauchy root bound gives $`|\beta|\le 2\max_i|c_i|/|c_s|`$ at archimedean places and the same bound with constant one at finite places. At the other places the ratio already bounds one. Multiplying over the places cancels the leading coefficient by the product formula. At each conjugate $`z`$ the numerator is at most $`n\max(1,|z|)^{n-1}`$. We get

~~~math
 (h-n+1)H_\alpha\le d\ln(2n).
~~~

Voutier's bound gives $`H_\alpha\gg(\ln\ln n/\ln n)^3`$ uniformly for $`d\le n`$ at large $`n`$, including bounded degrees by finiteness. This contradicts the display. The root bound is independent of the number of blocks. [Degree-height inequality](https://arxiv.org/abs/1211.3110) · [Three-endpoint precursor](three-ordinary-subset-sums-at-one-prescribed-stride.md)

For two independent tuples $`Z,Z'`$ of modular endpoints, let their encoded sums be $`W,W'`$. On a density-one set of primes, uniformly over the eligible catalogue marks and all $`1\le k\le n`$,

~~~math
 \Pr(W=W',\,Z\ne Z')\le \exp(-L+C L/\ln L).                            \tag{3}
~~~

To see this, sample two independent arrays of fair bits at a fixed catalogue source. If the modular endpoint tuples differ at any reduction, the algebraic tuples differ as well. For such an algebraic pair, equality of the sums at a reduction forces $`p`$ to divide the nonzero norm of the difference of their encodings. Its log absolute norm is at most $`d\ln(kn)+(kh+n)H_\alpha=O(n^3+n\ln n)`$. Hence the total prime weight $`\ln p`$ for this pair is at most that bound, counting a prime once over all reductions. Average over the original bit arrays, then sum over $`k\le n`$ and the catalogue. This bounds the prime-weighted sum of the maximum left side of (3) by $`\exp(O(\ln Q/\ln\ln Q))`$. Markov's inequality removes $`o(Q/\ln Q)`$ further primes when the constant in (3) is sufficiently large. The dyadic exclusions give relative natural density one.

## Decoding a tuple of fair endpoints

The random information $`-\ln\mu(X)`$ has variance at most $`2H`$ for any sum of independent fair two-point increments. The proof applies the Efron–Stein inequality to the conditional probability of one bit given the sum. By independence the tuple information $`I=-\ln\mu^{\otimes k}(Z)`$ has mean $`kH`$ and variance at most $`2kH`$. [Binary varentropy and the support inequalities](varentropy-and-support-size-for-sums-of-independent-binary-choices.md)

Decode among the tuples with $`I\le kH+t`$. The probability that the transmitted tuple falls outside is at most $`2kH/t^2`$. Every competitor inside has probability at least $`e^{-kH-t}`$. Thus the probability that a different competitor in this set produces the same residue is at most $`e^{kH+t}\Pr(W=W',Z\ne Z')`$, by drawing the independent second tuple. This proves (1) whenever $`K_-`$ satisfies the catalogue threshold. For the other multipliers, $`\ln K_-\le H`$ by the Shannon bound on collision entropy and monotonicity of entropy on adding an independent bit. For $`k\ge2`$ these multipliers satisfy $`kH>L-\ln L-2\ln\ln L`$. The exponential on the right of (1) is then at least one for all sufficiently large $`p`$. This proves (1) with the stated uniformity.

For (2), a deterministic decoder succeeds on at most $`p`$ tuples. Randomization cannot improve the optimum. The tuples with $`I\ge kH-t`$ each have probability at most $`e^{-kH+t}`$, and the probability on the other tuples is at most $`2kH/t^2`$. This proves (2) and the two threshold implications.

## Entropy of the transmitted residue

For the multipliers satisfying the square-root condition on $`K_-`$, the entropy of the actual transmitted residue satisfies a further estimate, uniformly over all $`k`$,

~~~math
 \min(kH,L)-O(L/\ln L)\le H(W)\le\min(kH,L).
~~~

Use $`j=\min(k,\lceil L/H\rceil)\le n`$ and discard all but the first $`j`$ blocks. Adding the remaining independent terms only increases entropy. The retained tuple has mean information $`jH\le2L`$. Set $`t=L^{2/3}`$ and condition on the event $`T`$ that its information is at least $`jH-t`$. This event has probability $`1-\eta`$ with $`\eta\le4L/t^2`$. Two independent conditioned tuples have equal outputs with probability at most

~~~math
 \frac{\exp(-jH+t)+\exp(-L+C L/\ln L)}{(1-\eta)^2}.
~~~

Indeed coincident tuples in $`T`$ contribute at most $`e^{-jH+t}`$ before normalization, and for distinct tuples use (3). Shannon entropy bounds the negative logarithm of collision probability from above, so the conditional output entropy is at least $`\min(jH-t,L-C L/\ln L)-\ln2+2\ln(1-\eta)`$. Concavity of entropy gives at least $`1-\eta`$ times this lower bound for the unconditioned output. Since $`\eta L=O(L^{2/3})`$, the claimed error follows. The upper bound comes from the input entropy and the size of the field. Here near-maximal entropy is an additive estimate in nats.

## A fixed number of blocks for the original problem

On any density-one prime set supporting the theorem, the uniform exponential lower bound $`Y\ge p^\delta`$ for some $`\delta>0`$ holds exactly when there is one integer $`k\ge2`$ such that $`s_k(p,x)\le1/2`$ for every eligible $`x`$ at all sufficiently large primes of the set.

Indeed $`\ln Y\le2\sqrt{nH}`$, so a positive support rate implies $`H\ge c\ln p`$ uniformly for some $`c>0`$. Choose a fixed $`k>1/c`$ and apply (2). Conversely, a fixed $`k`$ with $`s_k\le1/2`$ forces $`kH\ge L-O(L/\ln L)`$ by (1). Since $`\ln Y\ge H`$, it follows that $`Y\ge p^{1/k}\exp(-O(L/(k\ln L)))`$. In this direction even an error bounded below by any fixed positive constant suffices. Establishing such an error for one fixed number of blocks at every eligible multiplier remains open.

There are unconditional bounds in both directions on the number of blocks needed for this test. Four blocks cannot suffice. For the degree-ten Salem unit $`\tau`$ of measure $`\tau<1.1763<2^{1/4}`$, the number of algebraic endpoints at width $`n`$ is at most $`C n^C\tau^n`$ with a fixed $`C`$. At primes splitting completely in its normal closure the reductions have no more endpoints. These primes have positive relative density. At all but a density-zero subset their reductions have order at least $`n`$: in a dyad the excluded primes divide one of the norms of $`\tau^j-1`$ for $`j<n`$, whose total log size is $`O(n^2)`$. Thus $`4H\le(4\log_2\tau+o(1))L`$ at those marks. The decoding theorem gives $`s_k=1-o(1)`$ there for every $`k\le4`$. [Native endpoint bound and split primes, Lemmas 5 and 6](https://arxiv.org/pdf/1810.13363#page=4) · [Degree-ten measure bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

In the other direction, a number of blocks of order $`(\ln n/\ln\ln n)^3`$ already suffices uniformly. Indeed if $`Y\ge p^{1/3}`$ the entropy-support inequality gives $`H\gg n`$. Below this cutoff, on a density-one set, a nontorsion catalogue source has exactly the modular partition of the binary words, by the endpoint sieve. The fair entropy at width $`n`$ over this source is at least $`n`$ times its asymptotic entropy rate by subadditivity. The algebraic Bernoulli entropy bound makes that rate at least an absolute constant times $`\min(1,H_\alpha)`$, and Voutier gives $`H_\alpha\gg(\ln\ln n/\ln n)^3`$. Hence a sufficiently large absolute multiple of $`(\ln n/\ln\ln n)^3`$ makes $`kH\ge2L`$ in both cases and (2) gives $`s_k=o(1)`$. The remaining question is whether a constant $`k\ge5`$ suffices. [Faithful endpoint sieve](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve) · [Algebraic Bernoulli entropy bound](https://arxiv.org/abs/1510.04043) · [Degree-height bound](https://arxiv.org/abs/1211.3110)

## Almost consecutive blocks suffice for the conjecture

Replace the stride $`n^2`$ by $`b=n+\lceil(\ln(2n))^2\rceil`$ and write $`s_{k,b}`$ for the optimal success probability. The total span for fixed $`k`$ is now $`kn+O_k((\ln n)^2)`$. The following characterization uses only these almost consecutive ordinary words.

**Theorem.** An exponential lower bound for $`Y`$ uniform in the eligible multipliers on a density-one set of primes holds if and only if there is a fixed integer $`k\ge2`$ with

~~~math
             s_{k,b}(p,x)\le1/2
~~~

for every eligible multiplier at all sufficiently large primes of a density-one set. Every such $`k`$ satisfies $`k\ge5`$. It implies $`M(\alpha)\ge2^{1/k}`$ for every nontorsion algebraic unit, and $`Y\ge p^{1/k}`$ uniformly on a density-one set. The same statement holds for any integer guard $`b-n=o(n)`$ with $`(b-n)/\ln n\to\infty`$.

For the forward implication, $`\ln Y\le2\sqrt{nH}`$ gives $`H\ge cL`$. Inequality (2) applies to every encoding into one residue. Taking $`k>1/c`$ gives $`s_{k,b}=o(1)`$ independently of the spacing.

For the converse, fix a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ and log measure $`H_\alpha>0`$. Let $`a(\alpha)`$ be the entropy rate in nats of its fair binary sums. By subadditivity, the entropy at length $`n`$ is $`n(a(\alpha)+o(1))`$ and is at least $`na(\alpha)`$ for every $`n`$. Suppose $`k a(\alpha)\lt\ln2`$. At primes splitting completely in the normal closure, reduction cannot increase the endpoint entropy. Hence $`kH\le(1-\epsilon)L`$ there for some fixed $`\epsilon>0`$ and all sufficiently large $`p`$. These primes have positive relative density and the order test holds outside density zero, by the norm argument above applied to this fixed unit.

The root-bound proof of (3) works at this new stride for the fixed source. An algebraic collision between distinct tuples would require $`(b-n+1)H_\alpha\le d\ln(2n)`$, which now fails eventually for this $`d,H_\alpha`$. For the fixed $`k`$ the nonzero norms used by the weighted sieve have log size $`O_{\alpha,k}(n+\ln n)`$ since $`b=O(n)`$. For instance Markov with threshold $`Q^{-1}(\ln Q)^3`$ on each dyad removes $`o(Q/\ln Q)`$ primes. Thus the off-diagonal collision probability at every remaining reduction is at most $`p^{-1}(\ln p)^{O(1)}`$. The typical-set proof of (1) then gives $`s_{k,b}=1-o(1)`$ at this positive-density family of eligible reductions. This contradicts the proposed fixed-block error on a density-one set. Consequently $`a(\alpha)\ge(\ln2)/k`$ for every fixed nontorsion unit.

The algebraic endpoint bound $`|S_n(\alpha)|\le C_\alpha n^{C_\alpha}M(\alpha)^n`$ implies $`a(\alpha)\le\ln M(\alpha)`$, giving the asserted measure bound. Since $`\tau^4<2`$, it also forces $`k\ge5`$. Finally, at every eligible multiplier on the density-one catalogue prime set with $`Y\lt p^{2/5}`$, the faithful endpoint sieve transfers the full fair entropy from a nontorsion source. Its finite-width entropy is at least $`n(\ln2)/k`$. Therefore $`Y\ge e^H\ge2^{n/k}\ge p^{1/k}`$. The larger supports already exceed that lower bound. The proof uses fixed sources to test the almost consecutive blocks, and yields no uniform subcritical decoding bound for varying sources at this shorter stride. [Endpoint bound and split primes](https://arxiv.org/pdf/1810.13363#page=4) · [Faithful endpoint sieve](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

## One guess from an unbroken ordinary word

Set the stride to $`b=n`$. Thus $`W`$ is the fair ordinary subset sum of the first $`kn`$ powers with every site available. Put $`\ell_n=\lceil\exp((\ln(2n))^2)\rceil`$.

**Theorem.** The original uniform exponential support question on a density-one set is equivalent to asking whether there exists a fixed $`k`$ for which

~~~math
                         s_{k,n}(p,x)\le 1/\ell_n
~~~

at every eligible multiplier at all sufficiently large primes of a density-one set. Alternatively one may allow the decoder $`\ell_n`$ guesses and require that its probability of including the true tuple be at most $`1/2`$. Either condition implies $`a(\alpha)\ge(\ln2)/k`$ and $`M(\alpha)\ge2^{1/k}`$ for every nontorsion algebraic unit and $`Y\ge p^{1/k}`$ on a density-one set. In particular $`k\ge5`$. More generally the proofs use only $`(\ln\ell_n)/\ln n\to\infty`$ and $`\ln\ell_n=o(n)`$.

This asks for an inequality solely about integer counts. Let $`r(z)`$ count the subsets of the first $`n`$ powers that sum to $`z`$ in the prime field. The one-guess condition is exactly

~~~math
 \sum_{w\in\mathbb F_p}\max_{z_0+x^nz_1+\cdots+x^{(k-1)n}z_{k-1}=w}
                 \prod_{i=0}^{k-1}r(z_i)
       \ \le\ 2^{kn}/\ell_n .
~~~

First suppose the original support rate is uniformly positive. Then $`H/n`$ is bounded below, and so is the min-entropy rate $`-n^{-1}\ln m_*`$ for $`m_*=\max_z\mu(z)`$. To see this, let $`D`$ be the Hamming distance from the random bit string to the largest endpoint fiber. Bounded differences gives

~~~math
 m_*=\Pr(D=0)\le\exp(-2(\mathbb ED)^2/n).
~~~

Put $`r=\mathbb ED/n`$. Subtracting a nearest word in that fiber gives a signed error vector that determines $`X`$ and has mean weight $`nr`$. By coordinate entropy subadditivity and concavity its entropy is at most $`n(h_2(r)+r\ln2)`$, where $`h_2`$ is binary entropy in nats. If $`H/n`$ is bounded below, this forces $`r`$ bounded away from zero, hence $`m_*\le e^{-cn}`$. There are $`p`$ possible observed residues and each input tuple has mass at most $`m_*^k`$. For a sufficiently large fixed $`k`$, $`p m_*^k\le e^{-c'n}`$. This proves both upper bounds, multiplying by $`\ell_n`$ for the list decoder. [Bounded differences inequality](https://web.stanford.edu/class/ee377/lecture-notes.pdf#page=90)

Conversely, fix a unit $`\alpha`$ with $`k a(\alpha)\lt\ln2`$ as in the almost consecutive argument. At positive-density eligible reductions the single algebraic endpoint of the entire $`kn`$-bit word can be decoded from $`W`$ with probability $`1-o(1)`$. Its entropy is $`kn(a(\alpha)+o(1))\le(1-\epsilon)L`$. For any two unequal algebraic endpoints the difference is a nonzero algebraic integer with log absolute norm at most $`d\ln(kn)+knH_\alpha`$. Average its prime divisors over two independent fair words as in (3). Outside a density-zero set the probability of unequal algebraic endpoints with equal reductions is at most $`p^{-1}(\ln p)^{O(1)}`$. Apply the typical-set decoding argument to this single algebraic endpoint using its variance bound of twice its entropy.

For each value of that endpoint, the number of decompositions into $`k`$ consecutive algebraic block endpoints is at most $`O_{\alpha,k}(n^{s(k-1)})`$, where $`s`$ counts conjugates on the unit circle, two per complex pair. Fix one such decomposition and let $`D_i`$ be the difference between another block value and its reference value. Then $`\sum_{i=0}^{k-1}\alpha^{in}D_i=0`$. The carries

~~~math
 C_j=\alpha^{-jn}\sum_{i\lt j}\alpha^{in}D_i
       =-\sum_{i\ge j}\alpha^{(i-j)n}D_i,\qquad C_0=C_k=0
~~~

belong to the order $`\mathbb Z[\alpha]`$ since $`\alpha`$ is a unit. At a conjugate $`z`$ with $`|z|>1`$, the prefix bounds $`|C_j|`$ by $`1/(|z|-1)`$, summing signed powers at negative exponents. For $`|z|<1`$ the suffix gives $`1/(1-|z|)`$. At $`|z|=1`$ either expression gives $`kn`$. The Minkowski embedding of the fixed order is a lattice. The indicated box contains $`O_{\alpha,k}(n^s)`$ lattice points, by placing disjoint fixed small balls around them. The $`k-1`$ interior carries determine all the differences through $`D_j=\alpha^n C_{j+1}-C_j`$.

Return the modular reductions of this polynomial-size list after decoding the algebraic endpoint. It contains the true tuple with probability $`1-o(1)`$ and eventually fits in $`\ell_n`$ guesses. Picking one entry uniformly gives success at least $`(1-o(1))/O_{\alpha,k}(n^{s(k-1)})`$, strictly above $`1/\ell_n`$ eventually. Both proposed universal estimates therefore rule out this $`\alpha`$. The measure and original-support conclusions follow from the preceding section. Proving either estimate uniformly for one fixed $`k`$ remains open.

## How many multipliers remain for five blocks

At every prime, at most $`(n+1)p^{1/k}\ell_n^{2/k}`$ nonzero multipliers violate the one-guess inequality at a fixed $`k`$. On a density-one set of primes, at $`k=5`$ all eligible violations lie among the roots of a common dyadic catalogue of $`\exp(O(L/\ln L))`$ monic irreducible unit polynomials of degree strictly below $`n/13`$ and bounded log Mahler measure. This restricts both the number of exceptions and the degrees carrying them at the first possible block count.

Indeed put $`\kappa_x=\sum_z\mu(z)^2`$. Cauchy–Schwarz over the $`p`$ outputs, then enlarging from the heaviest tuple in each fiber to all tuples, gives $`s_{k,n}\le\sqrt{p\kappa_x^k}`$. Any violation therefore has $`\kappa_x>p^{-1/k}\ell_n^{-2/k}`$. Over all nonzero multipliers the sum of $`\kappa_x`$ is at most $`n+1`$. The diagonal word pairs contribute $`(p-1)2^{-n}\le1`$ and each off-diagonal word difference is a nonzero polynomial of degree below $`n`$ over the field, with at most $`n-1`$ roots. This proves the all-prime count.

For five blocks the reciprocal collision probability of the shorter word is at most $`1/\kappa_x\lt p^{1/5}\ell_n^{2/5}`$, below the square-root inverse threshold. At a catalogue source $`\alpha`$, write $`\kappa_\alpha`$ for its native collision probability at width $`n`$. The excess from distinct native endpoints colliding modulo $`p`$ is at most $`\exp(-L+O(L/\ln L))`$ simultaneously for all reductions of the catalogue outside density zero. This is the same weighted norm estimate as (3), now applied to distinct native endpoints of one block, whose differences have log norm at most $`d\ln n+nH_\alpha`$. Consequently every such source marking a violation satisfies

~~~math
                -\ln\kappa_\alpha\le (L+2\ln\ell_n)/5+o(1).
~~~

The first $`d`$ native powers are linearly independent, so $`\kappa_\alpha\le2^{-d}`$, giving $`d/n\le1/5+o(1)`$. More precisely let $`m=\lfloor n/d\rfloor`$. The collision probability obeys

~~~math
 \kappa_\alpha\le\left(4^{-m}\binom{2m}{m}\right)^d
                        \le (3m+1)^{-d/2}.
~~~

For the first inequality discard the last incomplete block, which can only increase collision probability. Integrate the squared characteristic function of the sum of the $`m`$ full blocks on the character torus of $`\mathbb Z[\alpha]`$. Apply Hölder with exponent $`m`$ to the squared characteristic functions of the individual blocks. Each block of $`d`$ consecutive powers is an integer basis of the order since $`\alpha`$ is a unit. Its characteristic function is thus the product of $`d`$ independent one-bit factors in Haar coordinates, and the integral of its $`2m`$th power in absolute value is $`(4^{-m}\binom{2m}{m})^d`$. The last inequality follows by induction from the ratio $`(2m+1)/(2m+2)`$ of consecutive central binomial probabilities.

Write $`v=d/n`$. The two estimates give $`(v/2)\ln(3/v-2)\le(\ln2)/5+o(1)`$. The left side is increasing on $`0\lt v\le1/4`$ because its derivative has the sign of $`\ln(3/v-2)-3/(3-2v)>0`$. At $`v=1/13`$ it already exceeds $`(\ln2)/5`$, since $`37^5>2^{26}`$. Hence $`d<n/13`$ at all sufficiently large retained primes. The catalogue has $`\exp(O(L/\ln L))`$ possible roots per prime after including the degree factor. The remaining task is to control the listed low-degree reductions uniformly.
