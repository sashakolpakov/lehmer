# Recovering a binary word from short squaring chains at every prime

Let $n=\lceil\log_2 p\rceil$, where $p$ is a sufficiently large prime. There is an explicit set $E_n$ of $O((\ln n)^2)$ positive integers, all $O(n\ln n)$, with the following property. For every $x\in\mathbb F_p^\times$ of multiplicative order greater than $2n^2$, the readings $F(x^e)$ for $e\in E_n$ determine every bit of a polynomial $F$ of width $n$ with coefficients zero or one. The same set works for every such multiplier and all $2^n$ words.

Take $B=32\lceil\ln(2n)\rceil$, $J=\lceil\log_2(4n)\rceil$ and use

```math
 E_n=\{(2b-1)2^j:1\le b\le B,\ 0\le j\le J\}.
```

In fact $E_n$ still recovers every word after erasing every reading on any $B/2$ chains. Any two different words consequently differ on at least $B/2$ of the displayed coordinates for large $n$. The ordinary subsets at these multipliers satisfy $\prod_{e\in E_n}|S_n(x^e)|\ge2^n$. This joint estimate alone leaves the ordinary growth exponent at the prescribed root $x$ open. The construction places the discriminant argument for one long doubling orbit on several disjoint chains, so the largest exponent stays of order $n\ln n$. [The single-orbit discriminant argument](../../solved-conjectures/research/lehmer-mahler-measure/which-binary-words-agree-along-repeated-squaring-at-a-prime.md)

## Proof

Take the nonzero signed difference of two words. Remove its initial monomial and normalize its leading sign to obtain a monic integral polynomial $G$ of degree $d<n$ with unit constant term. A constant cannot vanish at any reading. Every root of $G$ has modulus less than two by leading-term dominance. Jensen and Parseval give $M(G)\le\sqrt n$. Let $H$ be the monic polynomial on the squares of its roots, including multiplicity, and $C$ the monic squarefree part over $\mathbb Q$ of $GH$. These polynomials are integral, $\deg C\le2n$ and $M(C)\le M(G)^3\le n^{3/2}$.

Call a residue bad if it is a repeated root of $C$ modulo $p$. Their total number is at most $\ln|\mathop{\mathrm{disc}} C|/\ln p$. Indeed multiplication by $C'$ on $\mathbb Z[T]/C$ has determinant the discriminant up to sign, and its cokernel modulo $p$ surjects onto independent evaluation coordinates at the distinct repeated roots. For $D=\deg C$, Hadamard on the Vandermonde matrix gives $|\mathop{\mathrm{disc}} C|\le D^D M(C)^{2D-2}$. Therefore the number of bad residues is at most $(8/\ln2+o(1))\ln n<B/2$.

The exponents in $E_n$ are distinct as integers and less than $16Bn<2n^2$ for large $n$, so their labels $x^e$ are distinct as well. Thus fewer than $B/2$ chains meet a bad residue. At the beginning of every chain, $x^{2b-1}$ has order $r>n^2/B$. Its totient satisfies $\varphi(r)\gg r^{2/3}>n$ for large $n$. For example, $(\ell-1)\ge\ell^{2/3}$ at primes $\ell\ge5$, and the primes two and three cost only an absolute factor in the product formula. A cyclotomic factor of $G$ vanishing there would have conductor divisible by $r$ and degree at least $\varphi(r)$, which is impossible.

Suppose all readings on a chain avoiding bad residues vanish. Let $P_0$ be an irreducible factor of $G$ vanishing at its first residue and $\alpha$ a complex root. The preceding order argument makes $\alpha$ nontorsion. The minimal polynomial of $\alpha^2$ is an irreducible factor of $H$ and vanishes at the next residue: the polynomial on all squared conjugates is a power of that minimal polynomial and reduces to a polynomial on the squared modular roots. At a simple root of $C$ only one of its rational irreducible factors can vanish modulo $p$. Since $G$ vanishes there, this minimal polynomial must divide $G$. Iteration puts the minimal polynomial of $\alpha^{2^J}$ in $G$.

Dimitrov's theorem applied to the reverse polynomial of $P_0$, normalized to have constant term one, gives a conjugate of $\alpha$ of modulus at least $2^{1/(4\deg P_0)}$. Its $`2^J`$th power has modulus at least two, contradicting the root bound for $G$. Each clean chain must therefore contain a reading on which the words differ. This proves the assertion, including the erasure bound. [Dimitrov, The Schinzel–Zassenhaus conjecture](https://annals.math.princeton.edu/articles/22975)

More generally the proof uses only distinct labels, and that sufficiently many starts have totient greater than $n$ to leave a clean chain. For example the same list works when the order exceeds $C n\ln n\ln\ln(3n)$ for a sufficiently large absolute $C$. Indeed every start then has order $r\gg C n\ln\ln(3n)$, and the standard estimate $\varphi(r)\gg r/\ln\ln(3r)$ gives $\varphi(r)>n$. The maximum exponent remains $O(n\ln n)$. [Totient lower bound used in the finite-field formulation](https://arxiv.org/pdf/1810.13363#page=5)
