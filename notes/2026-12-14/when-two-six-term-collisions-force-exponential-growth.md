# When two six-term collisions force exponential growth

There is an absolute $\delta>0$ with the following property. Let $x_1,x_2$ be nontorsion algebraic units whose quotient is a root of unity. Suppose each is a zero of a signed polynomial $W_i$ with exactly six terms. Normalize each word by translating its least exponent to zero and making its constant coefficient one. Write $H_i=\ln M(x_i)$. If both $H_i<\delta$, the following hold.

* The two words have the same long shift $m$. Writing them as $`W_i=A_i+\sigma_i T^m A_i^*`$ and putting $`R_i=-\sigma_i A_i/A_i^*`$, their rational functions satisfy $R_2(\omega T)=\omega^m R_1(T)$ for $\omega=x_2/x_1$.
* If $g_i$ is the gcd of the exponents of $W_i$, then $\omega^{2g_1}=\omega^{2g_2}=1$. In particular, for primitive words ($g_i=1$) the multipliers differ at most by sign.
* At the **same** multiplier there are at most two distinct normalized six-term words. If two occur, one is the other multiplied by $1+sT^u+T^{2u}$, $s=\pm1$. The complete list of possible end trinomials in this case is given below.

Consequently **three distinct normalized six-term collisions at one eligible prime-field multiplier force exponential binary subset growth** with an absolute positive exponent, in every signature. Two suffice unless the words form the specified doublet. In each admissible multiplicative coset there are at most two primitive exceptions, including when the common lift has no real conjugate. The value of the new exponent is unspecified. A single primitive six-term relation can still occur in the unresolved case.

## A bounded integer relation between the two shifts

Argue by contradiction along a sequence on which both $H_i\to0$. The six-term classification and separation bound give, for all sufficiently late inputs,

```math
 W_i=A_i+\sigma_i T^{m_i} A_i^*,\qquad
 A_i=1+c_iT^{a_i}+e_i T^{D_i},\qquad
 0\lt a_i\lt D_i,\qquad m_i/D_i\longrightarrow\infty ,
```

where $\sigma_i,c_i,e_i$ are signs, $`A_i^*=T^{D_i}A_i(1/T)`$, and $A_i$ is nonreciprocal up to sign. Put $x_i=\xi_i x$ with $\xi_i$ roots of unity and let $h=h(x)$ be their common absolute logarithmic height. The common zeros of $`A_i,A_i^*`$ are torsion, since $`A_i-e_i A_i^*=c_i(T^{a_i}-e_iT^{D_i-a_i})`$ is a nonzero binomial or monomial. Thus $x_i^{m_i}=R_i(x_i)$. The projective height of the two evaluations gives $(m_i-D_i)h\le\ln3$, so $(D_1+D_2)h\to0$. [Six-term classification](../../research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md) · [Finite separation bound (4)](how-wide-a-six-term-return-must-be-for-a-small-mahler-factor.md#five-and-six-terms)

Use four low coordinates $(U_1,V_1,U_2,V_2)$ and two high coordinates $Y_1,Y_2$. The marked point has $(U_i,V_i,Y_i)=(x_i^{a_i},x_i^{D_i},x_i^{m_i})$. It lies on both graphs

```math
 Y_i=-\sigma_i\frac{1+c_iU_i+e_iV_i}{e_i+c_iV_i/U_i+V_i}.
```

The closure of their joint graph on the open set where both rational functions are defined and nonzero is irreducible of codimension two. The rank-one intersection theorem of Bombieri, Masser and Zannier, as stated by Amoroso, Leroux and Sombra, applies to each such fixed closure. If the coordinates of a point on it are $\zeta_j x^{v_j}$, the theorem gives a nonzero integral vector $b$ of bounded size for which the product of the coordinates raised to $b_j$ is one. The bound depends on the variety alone. Since $x$ is nontorsion, $\sum_j b_jv_j=0$. Arbitrary roots of unity $\zeta_j$ are allowed. [Amoroso, Leroux and Sombra, Theorem 3.1 and Remark 3.2](https://www.maia.ub.edu/~sombra/publications/Surdetermine/SparsePolys.pdf#page=11)

We need a relation involving a high coordinate. If the relation furnished by the theorem uses only low coordinates, write its vector as $k b'$ with $b'$ primitive and $k>0$. The product of the low coordinates raised to $b'_j$ is one of the $`k`$th roots of unity. For each choice, a unimodular monomial change of low coordinates makes this product a single fixed coordinate. Delete that coordinate and keep both high coordinates free. Each remaining low coordinate at the marked point is again a root of unity times an integer power of $x$. Its exponent is an integral linear combination of the old low exponents. The original low coordinates are recovered by the inverse monomial change and the fixed torsion coordinate.

In this smaller low torus take the closure of the two restricted graphs on the same nonvanishing open set. The marked point ensures the open set is nonempty. Both $Y_i$ are still independent ambient coordinates prescribed by rational functions on the low torus, so the graph is still irreducible of codimension two. At each node only finitely many vectors, torsion values, and chosen coordinate changes are needed. A low-only step drops the low dimension by one. The original positive exponents can be recovered from the remaining low exponents, so these cannot all be zero. At low dimension one a nonzero low-only relation is therefore impossible. This gives a finite tree depending only on the finite list of signs.

Returning to the original coordinates, for each input some terminal branch gives integers $b_1,b_2$ of bounded size, at least one nonzero, satisfying

```math
                L=b_1m_1+b_2m_2,\qquad |L|\le C(D_1+D_2),            \tag{1}
```

with an absolute $C$. Indeed, all the low exponents in a terminal relation are fixed integer combinations of the four original ones. This argument gives existence of absolute constants. No numerical value for the intersection constants is needed here.

## From an equality at one root to a rational identity

Define $S_i(T)=\xi_i^{-m_i}R_i(\xi_iT)$. The equality

```math
                         T^L=S_1(T)^{b_1}S_2(T)^{b_2}                \tag{2}
```

holds at $T=x$. Clearing the denominators and shifting exponents produces a polynomial of span at most $|L|+|b_1|D_1+|b_2|D_2$, having at most $2\cdot3^{|b_1|+|b_2|}$ terms counted before collection. Every term has a root-of-unity coefficient. The number of terms is bounded absolutely and the span times $h$ tends to zero.

For each fixed $k$ a nonzero polynomial of span $N$ with at most $k$ such terms vanishing at a nontorsion algebraic unit must have $Nh\ge c_k>0$. To see this, use the angular mean-square proof for eighteen terms, with angular error less than $1/(2k^2)$ for every mixed term. Its discriminant bound gives that error at sufficiently small height and sufficiently large degree. Northcott finiteness gives a positive height floor at the remaining bounded degrees. The equal-exponent blocks still contribute at least one by the integral norm, whereas the entire mean square is at most $2k^2Nh$. Thus (2) is a rational identity for all sufficiently late inputs. [Angular mean-square proof](sparse-relations-with-eighteen-root-of-unity-terms.md#a-signed-angular-sum)

At zero, both $S_i$ are finite and nonzero, so $L=0$. This makes $b_1,b_2$ nonzero with opposite signs. Each $R_i$ is nonconstant by nonreciprocity and has a simple finite nonzero zero. Indeed $A_i$ and its reversal have the same degree, and the roots of each are simple. A common nonzero zero $z$ of $A_i,A_i'$ would have $|z|^{D_i-a_i}=a_i/D_i<1$ and $|z|^{a_i}=D_i/(D_i-a_i)>1$, a contradiction. Cancellation of common factors preserves simplicity. The divisors of $S_1^{|b_1|}$ and $S_2^{|b_2|}$ coincide by (2), so the orders at one of their zeros give $|b_1|=|b_2|$. It follows that $m_1=m_2=m$ and $S_1/S_2$ is constant. At $x$ their quotient is one. Substituting $T/\xi_1$ gives the first assertion. The contradiction argument establishes a single positive threshold $\delta$ for all choices.

The identity at zero gives $\omega^{2m}=1$ since $R_i(0)$ is a sign. Complex conjugation of the coefficients then gives $R_2(\omega^2 T)=R_2(T)$. For a normalized seed $A=1+cT^a+eT^D$, the rotations $v$ preserving $`A/A^*`$ are exactly those satisfying $v^a=v^D=1$. Cross-multiply using $`eA^*=1+ceT^{D-a}+eT^D`$ and compare degrees $a,D-a$. If $a=D-a$, nonreciprocity forces $e=-1$ and the degree-$`a`$ coefficient suffices. Interchanging the two inputs proves the stated divisibility by both $2g_i$. [Single-word rotation proof](sparse-relations-with-eighteen-root-of-unity-terms.md#the-rotations-of-a-root-of-a-six-term-return)

## The two possible words at one multiplier

For $x_1=x_2$ we have $R_1=R_2$. The rotation stabilizer just calculated recovers $u=\gcd(a_i,D_i)$ from the function, so $u$ is the same for both seeds. Work in $Y=T^u$. Each primitive seed is now $C=1+cY^a+eY^b$ with $\gcd(a,b)=1$. The gcd of $C$ and its reversal, normalized to constant one, is one of $1,1+Y+Y^2,1-Y+Y^2$. This follows by subtracting the constant-normalized reversal, which gives a signed monomial times $Y^{|b-2a|}-e$ when $b\ne2a$. At a common zero, $cY^a$ is a primitive cube root. Since $\gcd(a,|b-2a|)=1$, the binomial-root map $Y\mapsto cY^a$ is injective there, and any such $Y$ has order dividing six and is nonreal. The two conjugate zeros thus form $\Phi_3$ or $\Phi_6$. For $b=2a$ the difference is a nonzero monomial. [Exact gcd calculation](../../research/lehmer-mahler-measure/short-end-triples-and-exact-resultants-in-the-six-term-residual.md#the-exact-trinomial-resultant)

Normalize the rational function to value one at zero. Its reduced numerator $P$ with constant one is unique, so each seed is one of $P$, $P(1+Y+Y^2)$ and $P(1-Y+Y^2)$. The last two cannot both be signed trinomials. They have identical constant and leading coefficients and their difference is $2YP$. If their middle exponents differ, the difference has odd coefficients. If the exponents coincide, $P$ would be a monomial, contradicting nonreciprocity. This leaves at most two seeds.

For a distinct pair, replace $Y$ by $-Y$ if needed so the multiplier is $1+Y+Y^2$. Write $P=1+cY^a+eY^b$. If $a>2$, the first three coefficients of $(1+Y+Y^2)P$ all survive and the leading term gives a fourth. The reversed argument forces $b-a\le2$. Coprimality leaves $(a,b)=(1,2),(1,3),(2,3)$. At $(1,2)$ nonreciprocity forces $e=-1$, and the three middle coefficients are $1+c,c,c-1$, which cannot all be signed or zero. At $(1,3)$ the coefficients at degrees one and two are both $1+c$, forcing $c=-1$. The remaining degree-three coefficient $c+e$ forces $e=1$. The case $(2,3)$ follows by reversing and normalizing the constant term. Hence all doublets come from

```math
          (1-Y+Y^3)(1+Y+Y^2)=1+Y^4+Y^5
```

by simultaneous reversal, the substitution $Y\mapsto-Y$, and $Y=T^u$. The two seeds in a pair have the same leading sign because the quadratic cofactor is monic with constant one. Equality of $R_i(0)$ therefore also forces the same host sign $\sigma_i$. Since the quadratic is reciprocal, the two full words differ by exactly that cofactor. [Earlier positive-real case](the-only-two-distinct-trinomials-sharing-a-positive-root.md)

## Binary sums at a prime

Put $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $S_a(y)$ be the sums of subsets of $1,y,\ldots,y^{a-1}$ in $\mathbb F_p$. Assume $y$ has order at least $n$ and all tested words have degree less than $a$ after translation. At a sufficiently large prime one six-term word selects a nontorsion unit lift $x$. Every signed equality among these positions holds at $x$ precisely when it holds at $y$, by the integer norm bound. For a coset of a subgroup of order $t$ with $4a\varphi(t)\le\ln p$, lifts for all the tested multipliers can be chosen simultaneously as $\xi_y x$, with $\xi_y\in\mu_t$, by taking the same norm over the cyclotomic extension. The scalar binary bound gives $\ln |S_a(y)|/a\ge (1-e^{-2H_y})/2$ at each such lift. [Norm bounds and the binary transfer](how-many-slow-six-term-multipliers-can-share-a-coset.md#lifting-an-entire-coset-at-one-prime)

Choose any fixed $c$ with $0<c<(1-e^{-2\delta})/2$. Every multiplier with $|S_a(y)|\le e^{ca}$ has $H_y<\delta$. At one such multiplier the doublet classification applies to all normalized six-term words, so three distinct words, or two outside the doublet, force $|S_a(y)|>e^{ca}$. This also holds in characteristic zero at every binary width containing the words.

In a coset, choose one relation at each exceptional multiplier and let $g_y$ be its exponent gcd. Ratios to any one exception belong to $\mu_t$ and have order dividing $2g_y$ for either member of the pair. Take an exception minimizing $k_y=\gcd(t,2g_y)$. There are at most $k_y$ exceptions, all in its translate of the subgroup of order $k_y$, and each contributes at most $1/k_y$ to the following sum:

```math
           \sum_{y\,\mathrm{exceptional}}\frac{1}{\gcd(t,2g_y)}\le1 .
```

In particular there are at most two primitive exceptions. Negating a multiplier preserves the binary support size, since complementing the bits in odd positions translates the entire set of values.
