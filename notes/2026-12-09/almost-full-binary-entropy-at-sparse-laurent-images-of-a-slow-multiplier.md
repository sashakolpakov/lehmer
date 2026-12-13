# Almost full binary entropy at sparse Laurent images of a slow multiplier

Let $n=\lceil\log_2p\rceil$. Write $b_n(x)$ for the largest number of the sites $1,x,\ldots,x^{n-1}$ with distinct binary subset sums, and $E_n(y)$ for minus the logarithm of the fair collision probability on the $n$ powers of $y$.

There is a density-one set of primes with the following property. Fix an integer $s$. Along these primes take any $x\ne0$ of order greater than $K b_n(x)$ with $b_n(x)=o(n)$, where $K$ is the absolute order cutoff of the native source theorem. Take a nontorsion unit $\alpha$ supplied by that theorem, reducing to $x$, with degree $d\le n$ and logarithmic Mahler measure $H\ll b_n(x)/n$. Let $f(T)=\sum_{i=1}^m c_iT^{a_i}$ have $1\le m\le s$ distinct integer exponents and nonzero integral coefficients of magnitude $p^{o(1)}$. If $f$ is not a signed monomial and $D=\max_i|a_i|$ satisfies $DH/d=o(1)$, then

    Eₙ(f(x)) = (1−o(1)) ln p.                                                (1)

The source, exponents and coefficients may be selected after the prime. In particular every bounded-sparsity choice throughout $|a_i|\le d$ qualifies because $H=o(1)$. This includes all polynomials of fixed degree with the stated coefficient bound, except zero and signed monomials. The binary support of the image has at least $\exp E_n(f(x))$ elements.

The archived theorem gives nearly full growth for each fixed nonsigned-monomial Laurent polynomial and every finite family. Varying coefficients and widely separated moving exponents require uniform control of the conjugate phases. [Fixed Laurent images](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-at-the-sum-and-difference-of-a-multiplier-and-its-inverse.md#images-of-a-slow-original-multiplier) · [Native source and catalogue](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad)

## A large conjugate

Write $h=H/d$ and $z_\sigma=\sigma\alpha/|\sigma\alpha|$, summing over the $d$ embeddings. For every fixed $M$, as $Dh\to0$,

    max_{0<|r|≤MD} |d⁻¹ Σ_σ z_σ^r| = o(1).                                (2)

An empty maximum is zero. Indeed every nonzero power tested has height at most $MDh$ and is nontorsion. Along a countersequence its conjugate degrees tend to infinity by Northcott finiteness. Bilu's theorem gives convergence of its first phase average to zero. The embeddings of $\alpha$ count the conjugates of each power with constant multiplicity, even when degrees drop. Taking a maximizing power proves (2). Also $\sum_\sigma |\ln|\sigma\alpha||=2H$. Outside $o(d)$ embeddings, $D|\ln|\sigma\alpha||=o(1)$ by Markov with threshold $\sqrt{2Dh}$. On these good embeddings $|f(\sigma\alpha)-f(z_\sigma)|=o(\|f\|_1)$. For $D=0$ take all embeddings. [Bilu, *Limit Distribution of Small Points on Algebraic Tori*, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Expand the second and fourth moments of $f(z_\sigma)$. Their sums over the good embeddings divided by $d$ equal the corresponding circle Haar integrals up to $o(\|f\|_1^2)$ and $o(\|f\|_1^4)$: use (2) at $M=4$ and bound the discarded fraction. The second Haar moment is $\sum c_i^2\ge\|f\|_1^2/s$. Thus diverging coefficient norm supplies an archimedean value of $f(\alpha)$ of diverging modulus. For bounded coefficients we get modulus at least $2-o(1)$ whenever $\sum c_i^2\ge4$.

The other allowed cases have two or three unit coefficients. For two, the phase of $\alpha^{a_2-a_1}$ tends to Haar by Bilu. An arc aligning the signs to any fixed accuracy has positive measure and is met among the good embeddings. For three exponents in arithmetic progression apply the same argument to their common step. The circle maximum of $\pm1\pm z\pm z^2$ is at least $\sqrt5$: align equal outer signs and take $z=i$ for opposite outer signs. For three exponents outside arithmetic progression the three positive differences are distinct, so the Haar fourth moment is $3^2+2\cdot3=15$ by Parseval on $|f|^2$. The ratio of fourth to second good-embedding sums implies maximum squared modulus at least $5-o(1)$. Accordingly

    max_σ |f(σα)| ≥ 2−o(1)     as DH/d→0,                                   (3)

uniformly for fixed sparsity. Any purported countersequence has a subsequence of bounded or diverging coefficient norm. A constant $|f|\ge2$ already meets (3).

Fix $k\ge2$ and omit one class modulo $k$ from the indices of the word. If $R=|f(\sigma\alpha)|\ge2$, the remaining positions have distinct subset sums by leading-term dominance. This still holds sufficiently close to 2 from below: the sum of available weights below the largest differing position, normalized by its weight, is at most $1/(R-1)-R^{-k}/(1-R^{-k})<1$. This infinite backward sum with one class omitted bounds the finite prefix and is strictly less than one at $R=2$. Conditional on the other bits the native atom, and hence its collision, is at most $2^{-(1-1/k)n+O(1)}$. First take the margin in (3) small at fixed $k$, then let $k$ grow.

## Transfer to the prime field

On $X<p\le2X$ first prescribe envelopes tending to zero for $b_n(x)/n$, $\ln(2+\max|c_i|)/\ln p$ and $DH/d$. The cited native theorem supplies $X^{o(1)}$ candidates, including conjugates. Dobrowolski gives $H\gg(\ln(2d))^{-3}$, hence $D\ll n\ln^3(2n)$. At fixed $s$ the list of sparse maps also has size $X^{o(1)}$. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

For a difference $W$ of two independent uniform binary words with $W(f(\alpha))\ne0$, the value is an algebraic integer because $\alpha$ is a unit. Its log absolute norm from $\mathbb Q(\alpha)$ is at most $d\ln n+(n-1)[d\ln\|f\|_1+2DH]$, since $|f(\sigma\alpha)|\le\|f\|_1\exp(D|\ln|\sigma\alpha||)$. Each nonzero norm permits only $X^{o(1)}$ prime divisors in the dyad. Sum over the entire list and average over the word, handling the two possible widths separately. The sum over primes of the maximum extra collision probability from distinct native endpoints is $X^{o(1)}$: at each prime fix a maximizing mark and map before drawing the word, then bound its event by the union over the list. Markov gives extra probability $X^{-1+o(1)}$ outside $o(X/\ln X)$ primes by choosing the exponent margin sufficiently slowly. The native probability is $2^{-n+o(n)}$ by (3). Their sum and the elementary modular lower bound $u_n(y)\ge1/p$ prove (1).

One can take the density-one set independently of the envelopes and of fixed $s$. For any fixed $j\ge2$ and each $s\le j$, choose a sufficiently small fixed threshold on $DH/d$ in (3) for native loss at most $1/j$ in the exponent of $p$. The catalogue exponent at $b_n(x)/n\le t$ is $O(t^2/\sqrt{\ln(1/t)})+o(1)$ for small fixed $t$. Choose $t$ and the coefficient exponent sufficiently small to make the combined count at most $X^{1/(4j)+o(1)}$. The log norms remain polynomial in $\ln X$. Markov excludes $O_j(X^{1-1/(2j)})$ primes at the extra collision threshold $X^{-1+1/j}$. On successive dyads enforce all the tests for $j\le J_X$ with $J_X\to\infty$ sufficiently slowly to preserve density one. Every sequence in the statement eventually qualifies for each fixed $j$, proving the common-set claim.
