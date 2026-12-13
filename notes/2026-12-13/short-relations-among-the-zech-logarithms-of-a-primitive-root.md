# Short relations among the Zech logarithms of a primitive root

Let $`g`$ be a primitive root at an odd prime $`p`$, let $`Q=\ln p`$ and $`m=\lceil\log_2p\rceil`$, and let $`Y`$ be the number of ordinary binary subset sums on $`1,g,\ldots,g^{m-1}`$. For $`j\ge1`$ such that $`1+g^j\ne0`$ write $`Z_g(j)=\log_g(1+g^j)`$ in $`\mathbb Z/(p-1)`$. Given integers $`e_j`$ of finite support and $`v\in\mathbb Z`$, set

```math
 B=\sum_j |e_j|,\qquad D=1+\frac{|v|+\sum_j j|e_j|}{Q}.
```

At every sufficiently large prime, with an absolute implied constant,

```math
 \sum_j e_j Z_g(j)=v\bmod(p-1),\qquad \sum_j je_j\ne2v
 \quad\Longrightarrow\quad
          \ln Y\gg\frac{Q}{D(1+B+\ln(2D))}.                             \tag{1}
```

The second test in (1) is an equality test in the integers. **For a single nonzero coefficient $`e_j`$, (1) holds even when $`je_j=2v`$.** In particular, for fixed $`C,B_0`$, if any of the first $`C\ln p`$ two-site sums has a nonzero multiple of its discrete logarithm of multiplicity at most $`B_0`$ within $`C\ln p`$ of zero on the exponent circle, then $`Y\ge p^{c(C,B_0)}`$. A test with $`e_j=1`$ is a sparse signed return. Higher powers and products allow multiplicities and logarithmic windows that vary with the prime. [Earlier all-prime result for sparse signed returns](../../solved-conjectures/research/lehmer-mahler-measure/lattice-slopes-and-sparse-returns-of-binary-powers-at-every-prime.md)

## Simultaneously lifting short relations with bounded coefficient sum

We use a scalar form of the evaluation-lattice dichotomy. Let $`D_0\ge1`$, $`W\ge1`$ and fix an absolute log measure cap $`h_0>0`$ smaller than both $`\ln2`$ and the nonreciprocal gap of Smyth. The constant $`h_0`$ will be decreased once below. At a mark of order greater than $`\sqrt p`$, one of the following holds.

- The ordinary support satisfies $`\ln Y\gg_{h_0} Q/[D_0(W+\ln(2D_0))]`$.
- There is one nontorsion reciprocal unit $`\alpha`$ with $`\ln M(\alpha)<h_0`$, reducing to the mark, at which **every** integral Laurent relation vanishing there of exponent span at most $`D_0 Q`$ and coefficient one-norm at most $`e^W`$ vanishes natively.

Here exponent span means largest exponent minus smallest. To justify the constants put $`w=4(W+1)`$ and $`N=\lceil A Q\rceil`$ with $`A=C_{h_0}D_0`$ and $`C_{h_0}`$ sufficiently large. If $`A(w+\ln(2A))\ge Q`$, the claimed support bound follows from $`Y\ge2`$. Otherwise $`w<Q`$ and we use the Euclidean stable filtration of the evaluation lattices at cutoff $`w`$ through width $`N`$. If its low spaces fill no prefix, the last pair of consecutive equal codimensions gives a primitive integral polynomial $`P`$ vanishing at the mark with

```math
     \deg P\le q\le Q/w,\qquad (N-2q)\ln M(P)+wq\lt Q.
```

Indeed the prefix lattice has determinant $`p`$. Its positive high codimensions are at most $`Q/w`$; past this bound they are nonincreasing. The low space at the last equal pair consists of polynomial multiples of the primitive common factor. The determinant estimate for its lattice of multiples gives the stated inequality. The one-mark version has no unmarked coordinate since that would already cost $`Q`$ in the determinant. These finite estimates hold at the chosen $`w,N`$ since $`N>4Q/w+4`$. Pass to an irreducible factor vanishing at the mark, retaining the degree and measure bounds. Its measure is less than $`e^{h_0}`$, so the extreme coefficients make it a unit polynomial, and Smyth gives reciprocity if it is nontorsion. A cyclotomic factor of degree at most $`Q`$ cannot contain a scalar root of order greater than $`\sqrt p`$ for large $`p`$, by the totient bound. [Finite determinant estimate at the last equal pair](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md#joint-binary-support-in-a-product-of-prime-cycles) · [Smyth's gap for nonreciprocal units](https://www.pure.ed.ac.uk/ws/portalfiles/portal/1874954/Smyth240707.pdf)

Let $`F`$ be any tested relation, shifted to start at exponent zero. If $`F(\alpha)\ne0`$, its integer norm is divisible by $`p`$ and has log absolute value at most $`(\deg\alpha)W+D_0 Q\ln M(\alpha)`$. With the chosen $`w,A`$ this is strictly below $`Q`$. Thus all relations in the box lift at once.

If a prefix fills, the same lattice covering estimate represents every scalar as an integer word at this mark supported in the first $`N`$ sites, of coefficient one-norm at most $`C e^w N`$ for an absolute $`C`$. Write each coefficient in signed remainder form modulo $`2^b`$, with remainders in one fixed interval of $`2^b`$ consecutive integers centered at zero. The quotient vector has one-norm at most $`uN`$ for $`u=2^{1-b}C e^w`$. The number of such vectors is at most $`\exp(N F(u))`$, where

```math
 F(u)=\inf_{0\lt z<1}\left(\ln\frac{1+z}{1-z}-u\ln z\right).
```

This follows by multiplying the one-dimensional generating series. At small $`u`$, choosing $`z=u`$ gives $`F(u)\ll u\ln(e/u)`$. An integer $`b=O(w+\ln(2A))`$ with a sufficiently large absolute constant makes $`NF(u)\le Q/2`$. The remainders are a fixed translate of $`b`$ scaled binary words at width $`N`$. Each such word is a sum of at most $`\lceil N/m\rceil`$ scaled width-$`m`$ words. Hence $`p\le e^{Q/2}Y^{b\lceil N/m\rceil}`$, as required. [Lattice covering and digit recoding](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md#joint-binary-support-in-a-product-of-prime-cycles)

## The reciprocal identity and the single logarithm

Clear the tested Zech congruence to get a Laurent polynomial difference between $`\prod_{e_j>0}(1+T^j)^{e_j}`$ and $`T^v\prod_{e_j<0}(1+T^j)^{|e_j|}`$. Its span is at most $`DQ`$ and its coefficient one-norm is at most $`2^{B+1}`$. Apply the dichotomy with $`D_0=D`$ and $`W=(B+1)\ln2+1`$. In the second case the identity holds at $`\alpha`$. All its binomials are nonzero, since $`\alpha`$ is nontorsion. The field automorphism $`\alpha\mapsto\alpha^{-1}`$ converts each $`1+\alpha^j`$ to $`\alpha^{-j}(1+\alpha^j)`$. Dividing the two identities gives $`\alpha^{2v-\sum_j j e_j}=1`$. This proves (1). The same proof works for products and ratios of any integral palindromes nonzero at the mark, with their reflection indices in place of $`j`$ and with $`W`$ determined by the coefficient one-norm of the cleared difference.

For the single term put $`y=\alpha^j`$ with $`e=e_j\ne0`$. In the balanced case squaring the identity gives $`((1+y)^2/y)^{|e|}=1`$. Thus $`y+y^{-1}+2`$ is a root of unity. The field $`\mathbb Q(y)`$ has relative degree at most two after adjoining $`\mathbb Q^{\rm ab}`$, since $`y`$ satisfies the quadratic equation over that cyclotomic field. Let $`u=N_{\mathbb Q(\alpha)/\mathbb Q(y)}(\alpha)`$ and $`k=[\mathbb Q(\alpha):\mathbb Q(y)]`$. All the relative conjugates of $`\alpha`$ differ from it by roots of unity, so the nontorsion unit $`u`$ has absolute logarithmic height $`h(u)=k h(\alpha)`$. The one-variable relative Dobrowolski theorem gives an absolute $`c_2>0`$ for $`h(u)`$ whenever $`u`$ has degree at most two over $`\mathbb Q^{\rm ab}`$. One may take a finite cyclotomic field realizing that relative degree. Consequently $`\ln M(\alpha)=[\mathbb Q(y):\mathbb Q] h(u)\ge c_2`$. Take $`h_0<c_2`$. This rules out the balanced case for one Zech logarithm without any bound on $`|e|`$. [Amoroso and Delsinne, Theorem 1.3](https://www.esi.ac.at/preprints/esi1848.pdf#page=4)

The same dichotomy immediately tests ordinary rational numbers. If $`g^a=r/s`$ with $`r,s`$ nonzero coprime integers, $`p\nmid rs`$ and $`r/s\ne\pm1`$, use $`F=sT^a-r`$. A non-torsion rational number cannot be a power of an algebraic unit, since the only rational units are $`\pm1`$. Therefore

```math
  \ln Y\gg\frac{Q}{(1+|a|/Q)
          \bigl(1+\ln(|r|+|s|)+\ln(2+|a|/Q)\bigr)} .
```

There is also an elementary limit on searching for these witnesses. At fixed $`B_0,C`$, only $`O_{B_0,C}((\ln p)^{B_0+2})`$ elements of $`\mathbb F_p^\times`$ can have an unbalanced witness with $`\sum|e_j|\le B_0`$, all active indices $`j\le C\ln p`$ and $`|v|\le C\ln p`$. Indeed, list the signed indices with repetitions and then the exponent $`v`$. Each cleared polynomial has degree $`O_{B_0,C}(\ln p)`$ and is formally nonzero by inversion at the indeterminate. Its coefficients have bounded magnitude, so it remains nonzero at large $`p`$. The same root count includes the balanced single terms since the binomial power cannot equal a monomial identically. This is a vanishing fraction of the primitive roots. Establishing a positive exponent at every primitive mark from the group order alone remains open.

## The quadratic logarithmic scale of the first relation

Let $`\mathcal W(g)`$ be the minimum of $`|v|+\sum_j j|e_j|`$ over all nonzero choices $`(v,(e_j))`$ giving a Zech relation. This section includes balanced relations and imposes no bound on multiplicities. At each sufficiently large prime, all but a vanishing fraction of primitive roots satisfy

```math
       \mathcal W(g)\ge \left(\frac1{\pi^2}-o(1)\right)(\ln p)^2.
```

Every primitive root satisfies $`\mathcal W(g)\le(2/\pi^2+o(1))(\ln p)^2`$. The upper bound holds even when requiring $`v=0`$ and $`\sum_j j e_j=0`$. Thus the existence argument produces a balanced relation, whereas (1) tests for an unbalanced one.

For integer $`1\le W<(p-1)/2`$, the number of primitive roots with $`\mathcal W(g)\le W`$ is at most

```math
                   W(2W+1)\exp(\pi\sqrt W).                             \tag{2}
```

For $`s>0`$ the number of integer vectors of cost $`\sum j|e_j|\le W`$ is bounded by $`e^{sW}\prod_{j\ge1}(1+e^{-sj})/(1-e^{-sj})`$. The log of this product without its leading exponential is at most $`2s^{-1}\sum_{k\ {\rm odd}}k^{-2}=\pi^2/(4s)`$ by expanding the logarithms and using $`e^{sk}-1\ge sk`$. Choose $`s=\pi/(2\sqrt W)`$ and include the at most $`2W+1`$ choices for $`v`$. Every nontrivial choice gives a nonzero polynomial after clearing and shifting, of degree at most $`W`$. Indeed if $`j`$ is the largest index with $`e_j\ne0`$, a primitive $`2j`$th root in the algebraic closure of the prime field is a zero of $`1+T^j`$ and of none of the smaller binomials. Such a root exists since $`2j<p`$. If there is no active index, $`T^v=1`$ is nonconstant at $`v\ne0`$. The degree bound gives (2). Taking $`W=\lfloor((Q-7\ln Q)/\pi)^2\rfloor`$ makes (2) negligible compared with $`\varphi(p-1)\gg p/\ln\ln p`$.

Conversely, an integer vector with $`\sum j|e_j|=L`$ is an overpartition of $`L`$: at each part size of positive multiplicity its sign gives the two possible choices. Their number is asymptotic to $`e^{\pi\sqrt L}/(8L)`$. Take $`L=\lceil((Q+5\ln Q)/\pi)^2\rceil`$. All the factors $`1+g^j`$ in these tests are nonzero since $`L<(p-1)/2`$ for large $`p`$. Record for each vector both the product $`\prod(1+g^j)^{e_j}`$ in the field and its integer signed sum $`\sum j e_j`$. There are at most $`(p-1)(2L+1)`$ records and strictly more overpartitions. The difference of two distinct vectors with the same record gives the claimed balanced relation of cost at most $`2L`$. [Overpartition asymptotic](https://lovejoy.perso.math.cnrs.fr/Weightedoverpartitions_revised.pdf#page=4)
