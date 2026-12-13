# How many repetitions of the original binomial factors reach each residue?

At a finite minimizing mark let $b_j=1+x^j$ for $1\le j<n$. Assume these residues are nonzero and write $G=\langle b_1,\ldots,b_{n-1}\rangle$ and $N=|G|$. Let $V$ be the random product using each factor independently with probability $1/2$. For independent copies set $B=N\Pr(V=V')$. This is at least one. On the strengthened selection of minimizing primes the collision estimate gives $B\le n^{O(1)}$. [Collision estimate for the prescribed binomials](a-single-product-of-two-term-sums-at-the-minimizing-prime.md#independent-products-of-the-ordinary-two-term-sums)

Every element of $G$ is a product of the original factors using each at most $\lceil 2B\rceil$ times. There is also a single independent choice of multiplicities, capped at $O(B)$ per factor, for which **every** element has probability between $1/(2N)$ and $3/(2N)$. With an $O(B\log(2/\epsilon))$ cap the two constants can be replaced by $1-\epsilon$ and $1+\epsilon$, for $0<\epsilon\le 1/2$. The prime selection can ensure $G=\mathbb F_p^\times$. At these marks this includes every nonzero ordinary endpoint in $S_n(x)$ at its original location, with no translation or extra generator. The results below apply to any list generating a finite abelian group. [Full generation at true short-prefix minimizers](ordinary-subset-sums-in-every-small-multiplicative-quotient.md)

## Representing every residue

Let $A$ be the support of $V$. Cauchy–Schwarz gives $|A|\ge N/B$. The set $A^r$ of products of $r$ members of $A$ is exactly the set obtained by allowing each multiplicity to run from zero to $r$. Let $H$ be its stabilizer. If $H$ is proper then $A$ contains the identity and generates $G$, so $AH$ contains at least two cosets of $H$. Kneser's addition theorem gives

```math
 |A^r|\ge r|AH|-(r-1)|H|\ge r|A|/2+|H|.
```

For $r=\lceil 2B\rceil$ this exceeds $N$. Thus $H=G$ and $A^r=G$. [DeVos, *A short proof of Kneser's addition theorem for abelian groups*](https://arxiv.org/abs/1303.3539)

## How many characters are almost constant on the factors?

Let $\nu$ be the law of $V$ and $\widehat\nu(\chi)=\mathbb E\chi(V)$. Write $\chi(b_j)=e^{2\pi i\theta_j}$ with $`u_j=\|\theta_j\|_{\mathbb R/\mathbb Z}`$. Put $\tau(\chi)=(\sum_j u_j^2)^{1/2}$ and $`T(v)=\{\chi:\tau(\chi)\le v\}`$. This function is subadditive under multiplication of characters. Parseval and independence give

```math
 \sum_\chi |\widehat\nu(\chi)|^2=B,\qquad
 |\widehat\nu(\chi)|=\prod_j|\cos(\pi u_j)|.
```

Fix $v_0=1/8$. For $\tau\le v_0$ the product is bounded below by an absolute positive constant, using $\log\cos(\pi u)\ge-Cu^2$ on this interval. Hence $|T(v_0)|\le C B$. Moreover $T(v_0)$ contains no nontrivial subgroup. A nonidentity character has nontrivial image at some generator. Some power of that image has distance at least $1/3$ from zero on the circle.

For $0<v\le v_0$ take $k=\lfloor v_0/v\rfloor$. The product set $T(v)^k$ contains the identity and lies inside $T(v_0)$. Its stabilizer lies inside it and is consequently trivial. Kneser's theorem now gives $k(|T(v)|-1)+1\le |T(v_0)|$. As $k\ge v_0/(2v)$, this proves

```math
  |T(v)|-1\le C B v,\qquad 0\lt v\le v_0.
```

In particular the smallest positive value of $\tau$ is at least $c/B$ when $G$ is nontrivial, after adjusting the absolute constant for values exceeding $v_0$. Summing in dyadic intervals with endpoints $2^s c/B$ gives

```math
 \sum_{0\lt\tau(\chi)\le v_0}\tau(\chi)^{-2}\le C B^2.
```

Indeed an interval with lower endpoint $v$ contributes at most $CB/v$ by the counting bound at $\min(2v,v_0)$.

## Nearly uniform products with bounded independent multiplicities

Fix an integer $L\ge2$. For each factor choose two independent fair bits and two independent uniform digits in $`\{0,\ldots,L-1\}`$. Use their sum as its multiplicity, with independent choices at the different factors. The largest multiplicity is $2L$. Write $\eta_L$ for the law of this product and $D_L$ for that of a product using a single uniform digit at each factor. Thus $`\eta_L=\nu^{*2}*D_L^{*2}`$, where $`*`$ denotes convolution.

For $`u=\|\theta\|_{\mathbb R/\mathbb Z}`$ the modulus $f_L(u)$ of the Fourier transform of one uniform digit satisfies

```math
 f_L(u)^2=\left|L^{-1}\sum_{k=0}^{L-1}e^{2\pi i k\theta}\right|^2
 \le (1+c L^2u^2)^{-1}
```

with an absolute $c>0$. For $Lu\le1$, expand $1-f_L(u)^2$ as $(2/L^2)\sum_{k=1}^{L-1}(L-k)(1-\cos(2\pi ku))$. Restricting to $1\le k\le\lfloor L/2\rfloor$ gives a lower bound $cL^2u^2$, since $ku\le1/2$ and $1-\cos(2\pi ku)\ge 8k^2u^2$. For $Lu\ge1$, the geometric sum gives $f_L(u)\le1/(2Lu)$. These inequalities imply the display after decreasing $c$. Taking the product over factors gives $|\widehat D_L(\chi)|^2\le(1+cL^2\tau(\chi)^2)^{-1}$.

In Fourier inversion the characters with $0<\tau\le v_0$ now contribute at most $CB^2/L^2$ to the relative pointwise error, by the dyadic sum above. The remaining nonidentity characters contribute at most $CB/L^2$ by Parseval applied to $\nu$. Consequently

```math
 \max_{a\in G}|N\eta_L(a)-1|
 \le\sum_{\chi\ne1}|\widehat\eta_L(\chi)|
 \le C B^2/L^2.
```

Taking $L=\lceil C_0 B\rceil$ with sufficiently large absolute $C_0$ bounds the Fourier sum by $1/2$. In $k$ independent repetitions of this law, the sum of the $`k`$th powers of these Fourier moduli is at most $2^{-k}$. Setting $k=\lceil\log_2(1/\epsilon)\rceil$ proves the stated cap. In particular, for any specified $E\subseteq G$ this construction puts probability between $(1-\epsilon)|E|/N$ and $(1+\epsilon)|E|/N$ on $E$ itself.

## What the cap costs

In a cyclic group of order $N=2^s b$ take a generator $g$ and the $s$ factors $g,g^2,\ldots,g^{2^{s-1}}$, with $s\ge1$ and integer $b\ge2$. A single binary pass makes the exponent uniform on $[0,2^s-1]$, so $B=b$. If the cap per generator is $r$, every integer exponent before reduction is at most $r(2^s-1)$. Reaching $g^{N-1}$ requires $r\ge(N-1)/(2^s-1)>B$. Thus a bound of smaller order than $B$ fails for general generating lists even to hit every target. This example concerns abstract cyclic lists. Whether exponentially many ordinary sums in a minimizing prime field already arise with cap **one** remains open. [Known untranslated intersections at cap one](how-many-products-of-two-term-sums-are-ordinary-before-reduction.md)
