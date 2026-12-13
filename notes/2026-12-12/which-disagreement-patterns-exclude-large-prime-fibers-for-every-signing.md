# Which disagreement patterns exclude large prime fibers for every signing

Let $J$ be the set of positions where two distinct binary words of length $m$ disagree. For a uniformly sampled pair this is a uniform nonempty subset of $[0,m)$. The positions alone give a certificate with an explicit limiting frequency. At least $3/4-o(1)$ of all $J$ pass the certificate below. For every passing $J$, draw a uniform $m$-bit prime $p$. With probability $1-e^{-c m}$ the following holds simultaneously for **every** pair of words with this disagreement pattern, even if the pair is chosen after seeing the prime. Whenever the pair agrees at a multiplier of order greater than $m^{4/3}$, **each** endpoint at that multiplier has at most

```math
                         2^m e^{-m/6}
```

binary representations. The positive constant $c$ is absolute. For any fixed $t<(\log2)/4$ one can replace $1/6$ by $t>0$ and allow $c$ to depend on $t$. There is also a certificate with limiting frequency $1-2^{-k}$ for each fixed positive integer $k$, with a smaller positive exponent that can depend on $k$.

The published minimal measures through degree 54 give a larger explicit range. For a fraction $1-2^{-28}+o(1)$ of disagreement patterns, every compatible signing, multiplier and endpoint satisfies the bound $2^m e^{-m/8}$ outside an exponentially small fraction of the $m$-bit primes for that pattern. The last section gives the degree cutoff and constants. [Mossinghoff, Rhin and Wu, Table 1](https://www.tandfonline.com/doi/abs/10.1080/10586458.2008.10128872)

## The exact degree distribution from the disagreement positions

Over $\mathbb F_2$ put $J(T)=\sum_{i\in J}T^i$. Let $R(J)$ be its maximal reciprocal monic divisor with constant coefficient one. Equivalently, factor out the initial monomial from $J(T)$ and take the monic gcd with its reversal. To form $R(J)$ take every occurrence of each self-reciprocal irreducible, and for every pair of distinct reciprocal irreducibles take both to the minimum of their two multiplicities. In particular multiplying a polynomial by a monic reciprocal polynomial multiplies $R$ by that same polynomial.

There are $r_d=2^{\lfloor d/2\rfloor}$ monic reciprocal polynomials of degree $d$ and constant coefficient one, including the constant polynomial at $d=0$. Every nonzero polynomial decomposes uniquely into its maximal reciprocal divisor and a residual monic polynomial with no nonconstant reciprocal divisor. The residual polynomial can have a factor $T$. Its degree generating function is therefore

```math
 C(z)=\frac{1}{1-2z}\frac{1-2z^2}{1+z}.
```

Indeed the generating function of the reciprocal polynomials is $(1+z)/(1-2z^2)$. The residual count is $c_0=1$ and $c_j=(2^j-(-1)^j)/3$ for $j\ge1$. For each prescribed reciprocal polynomial of degree $d<m$, the number of words whose maximal reciprocal divisor is exactly this polynomial is $\sum_{j<m-d}c_j=(2^{m-d}+O(1))/3$. The error is absolute. Hence for every fixed $k\ge1$,

```math
 \Pr\{\deg R(J)<2k\}=1-2^{-k}+O(2^{k-m}).
```

This follows by summing $r_d2^{-d}/3$ over $0\le d<2k$, then dividing the finite count by $2^m-1$. The same bound with a universal implied constant applies for $2k\le m$. In particular degrees below four account for three quarters of all patterns in the limit. [Earlier bound from reduction modulo two](../../solved-conjectures/research/lehmer-mahler-measure/how-many-reciprocal-factors-one-signed-return-can-carry.md#the-entire-reciprocal-divisor-of-a-single-return)

The finite count for every individual reciprocal polynomial was also checked by enumeration of all 131,054 nonempty patterns over widths one through sixteen. At width sixteen exactly 49,155 of the 65,535 nonempty patterns have reciprocal degree below four.

## Uniformity over the signs and over endpoint residues

A signed difference $D$ with support $J$ reduces to $J(T)$ modulo two. Every nontorsion reciprocal integral irreducible factor of $D$, after stripping its monomial, reduces to a reciprocal divisor of $J(T)$ of the same degree. Thus $\deg R(J)<4$ allows only degree two for any such factor. A reciprocal nontorsion quadratic has the form $T^2+aT+1$ with $|a|\ge3$ and has Mahler measure at least $(3+\sqrt5)/2$. Every nonreciprocal irreducible unit factor has measure at least the real root $\theta$ of $T^3-T-1$ by Smyth. Consequently all eligible factors have log measure at least $\log\theta$, uniformly over the signs of $D$. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

Write $N=2^m$. For such a factor $F$ every native endpoint contains at most $Ne^{-m I(\log\theta)}$ words by the maximum-atom estimate. Here $`I(s)=v\,\mathop{\rm arctanh}(v)-s`$ with $v=\sqrt{1-e^{-2s}}$. The positive series for $I$ in $v$ starts with $v^2/2$, so $I(\log\theta)\ge (1-\theta^{-2})/2>(\log2)/4$, using $\theta>1.3$. Fix any $0<t<(\log2)/4$, and put $K=Ne^{-tm}$. Every native list thus has size at most $K/2$ when $m$ is large. [Maximum-atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For this signed $D$, count ordered pairs of arbitrary words which agree at an eligible root $x$ of a factor $F$ but have distinct native values modulo $F$. Sum the incidences over eligible roots and distinct factors of $D$. For any fixed pair of these arbitrary words, the nonzero resultants over the factors have total logarithm at most $O(m\log m)$ by the signed resultant bound. Prime averaging as in the one-pair estimate gives expected total incidences $O(N^2m\log m/P)$ for primes in $[P,2P)$. If there is a fiber of size $L\ge K$ at an eligible $x$ of $D$, choose any $F\mid D$ supplying $x$. It is nontorsion since the order cutoff excludes all cyclotomic factors of $D$. The native classes of that fiber have sizes $L_i\le K/2$, so the number of incidences just there is $L^2-\sum_iL_i^2\ge K^2/2$. Markov's inequality bounds the failure probability for a fixed signing by $O(m\log m)e^{2tm}/P$. [Signed resultant bound and prime averaging](how-many-alternative-words-a-single-integral-factor-of-the-first-collision-explains.md)

Choose $\eta>0$ so that $2t<(1/2-\eta)\log2$. The certificate also requires $|J|\le(1/2+\eta)m$, which loses only $e^{-c_\eta m}$ of all patterns by the binomial tail. There are at most $2^{|J|}$ signed differences to test. For an $m$-bit prime $P=2^{m-1}$, their combined failure probability is $\exp[-m((1/2-\eta)\log2-2t)+O(\log m)]$. The bound is uniform across every $J$ that passes the two conditions. Common bits outside $J$ can be chosen freely because the bound covered all endpoint residues.

With $\deg R(J)<2k$, replace $\log\theta$ by the smaller of $\log\theta$ and the least log measure of a nontorsion reciprocal unit of degree below $2k$, ignoring the latter set when it is empty. This minimum is positive by finiteness at bounded degree and bounded measure. The proof gives every fixed $t$ smaller than both $I$ of this bound and $(\log2)/4$. The constants are uniform over all patterns with this degree cutoff. Increasing $k$ makes the covered proportion arbitrarily close to one. A single positive exponent controlling the entire prime experiment remains unproved.

## An explicit cutoff from the degree-54 minimum

Take $k=28$. A reciprocal nontorsion irreducible dividing a signing at a passing pattern has even degree below 56, hence degree at most 54. The minimal-measure computation of Mossinghoff, Rhin and Wu gives $M(F)\ge1.17628\ldots>7/6$ throughout this range. Their tables treat primitive polynomials in the sense that the exponents have no common divisor above one. Substitution $T\mapsto T^j$ preserves the Mahler measure and reduces the imprimitive case to smaller degree. Nonreciprocal unit factors still satisfy Smyth's bound. Therefore $I(\log M(F))\ge(1-(6/7)^2)/2=13/98>1/8$. The signing union also permits $1/8<(\log2)/4$. For example, the certificate $\deg R(J)<56$ and $|J|\le0.51m$ gives the asserted simultaneous estimate. Its complement has probability $2^{-28}+O(2^{28-m}+e^{-c_0m})$. This is a fixed positive remainder when the width tends to infinity. [Degree-by-degree minimal measures](https://www.tandfonline.com/doi/abs/10.1080/10586458.2008.10128872)

## How the exceptional fraction depends on the target

For all sufficiently small fixed $t>0$, the upper limit, as $m$ grows, of the probability over both $J$ and $p$ that **some orientation** admits a matching eligible multiplier with an endpoint of size at least $2^m e^{-tm}$ is at most

```math
 C\exp\!\left[-c\exp\!\left(c' t^{-1/3}\log(1/t)\right)\right]
```

with positive absolute constants. To see this, let $D(t)=\lfloor\exp(c't^{-1/3}\log(1/t))\rfloor$. Dobrowolski's lower bound, decreasing in degree for large degrees, yields $\log M(F)\ge 3t$ for all nontorsion unit factors of degree at most $D(t)$ after choosing $c'$ sufficiently small. The finitely many small degrees also satisfy this for small $t$. In fact $\log\log D(t)/\log D(t)$ is asymptotic to $t^{1/3}/(3c')$. Nonreciprocal factors have the fixed stronger bound. Since $I(3t)>t$ for small $t$, every pattern with reciprocal degree at most $D(t)$ and at most $0.51m$ sites permits the simultaneous estimate proved above. The degree law bounds the remaining limiting fraction by $O(2^{-D(t)/2})$. This establishes the stated dependence on $t$ while retaining an exceptional fraction independent of $m$ for each fixed $t$. A width-exponential bound for that fraction at a single fixed target would suffice for Lehmer. [Dobrowolski's lower bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

There is a sharper estimate for the divisibility condition itself. Let $d_h$ be the smallest degree of a nontorsion irreducible unit polynomial with $\log M\le h$, when one exists. Say the pattern passes the divisibility test at $h$ if $J(T)$ is divisible over $\mathbb F_2$ by the reduction of at least one such polynomial. Along any $h\downarrow0$ for which $d_h$ exists, uniformly for $m>d_h$, its probability $b_{m,h}$ satisfies

```math
         -\log b_{m,h}=d_h\log2+o(d_h).
```

Indeed $d_h\to\infty$ by bounded-degree finiteness. A minimizing polynomial has $(2^{m-d_h}-1)/(2^m-1)\ge2^{-d_h-1}$ probability of dividing the nonempty mask after reduction. In the other direction the bounded-measure catalogue gives at most $\exp(O(d/\log(2d)))$ possible irreducibles at degree $d$, uniformly for $h\le1$. Each reduction costs at most $2^{-d}$ in probability. Summing the geometric upper tail from $d_h$ proves the claim. Consequently the first degree supporting a small measure controls the logarithm of the exceptional pattern density with leading constant $\log2$. Passing this mod-two test is a necessary condition for lifting such a factor with a choice of integer signs. [Bounded-measure irreducible count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)
