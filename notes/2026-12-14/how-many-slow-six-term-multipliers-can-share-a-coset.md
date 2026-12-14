# How many slow six-term multipliers can share a coset?

For a prime $p$ put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$. Let $S_a(y)$ consist of the sums of subsets of $1,y,\ldots,y^{a-1}$ in the additive group of the prime field. Call a signed relation primitive here if, after shifting its least exponent to zero, the gcd of its positive exponents is one.

Let $G\subseteq\mathbb F_p^\times$ be a multiplicative subgroup of order $t$ with $4a\varphi(t)\le\ln p$. In **every coset of $G$**, consider the multipliers $y$ of order at least $n$ having a primitive six-term signed relation among the original $a$ positions. For every sufficiently large prime, **all but at most $24{,}444{,}444{,}446$ of them satisfy**

```math
                         |S_a(y)|>\exp(10^{-12}a).
 \tag{1}
```

The bound is independent of the subgroup size, the width and the relation. Each multiplier can use a different relation. If one multiplier failing (1) has a lifted irreducible polynomial with a real root, every failure in this class is that multiplier or its negative. In particular this gives a bound of two when the lift at one failure is a Salem polynomial.

There is a version that counts nonprimitive relations as well. Let $E$ consist of every $y$ in the coset with order at least $n$, a six-term signed relation at width $a$, and $|S_a(y)|\le\exp(10^{-12}a)$. Choose one such relation at each $y$ and write $g_y$ for its exponent gcd after shifting. Then

```math
             \sum_{y\in E}\frac{1}{\gcd(2g_y,t)}
                         \le 12{,}222{,}222{,}223 .
 \tag{2}
```

## Lifting an entire coset at one prime

Suppose $E$ is nonempty. Write each chosen relation as a polynomial $W_y$ with six coefficients in $`\{-1,1\}`$, nonzero constant term, positive leading coefficient and degree below $a$. Choose $y_0\in E$ and an irreducible monic factor of $W_{y_0}$ vanishing at $y_0$ modulo $p$. Take a root $\alpha$ and a prime above $p$ reducing it to $y_0$. Its degree is less than $a$ and $M(\alpha)\le\sqrt6$ by Jensen and Parseval. It is a nontorsion unit, since a cyclotomic polynomial of degree below $a$ has conductor at most $2a^2<n$ and the residue order would divide that conductor. [Factor selection and natural-width transfer](a-19-position-test-for-the-high-degree-mahler-count.md#what-one-prime-certifies)

Extend the prime to $K=\mathbb Q(\alpha,\mu_t)$. Reduction identifies the group $\mu_t$ of complex $`t`$th roots of unity with $G$, since $t\mid p-1$. For each $y$ let $\xi_y$ be the unique element reducing to $y/y_0$, and put $\beta_y=\xi_y\alpha$. The algebraic integer $W_y(\beta_y)$ vanishes modulo the chosen prime. Its absolute norm to $\mathbb Q$ is bounded above by

```math
      \big(6^{\deg\alpha} M(\alpha)^{a-1}\big)^{\varphi(t)}
          \le \exp\big((3/2)\ln(6)\,a\varphi(t)\big)\lt p ,
```

where $\deg\alpha=[\mathbb Q(\alpha):\mathbb Q]$. Each finite place contributes integrality, and each complex embedding bounds the value by six times the largest power modulus. Thus $W_y(\beta_y)=0$ exactly. Each $\beta_y$ is now a nontorsion unit of degree less than $a$ and measure at most $\sqrt6$. For any signed word $V$ of width $a$, its value at $\beta_y$ has absolute norm in its own field at most $a^a(\sqrt6)^a<p$. Hence every binary equality at $y$ holds at $\beta_y$ and conversely. The minimal polynomial is intrinsic to $y$: two different candidate factors of degree below $a$ and measure at most $\sqrt6$ have nonzero resultant bounded by $2^{a^2}6^a<p$ for large $p$.

Write $H_y=\ln M(\beta_y)$ and $h=h(\alpha)$ for absolute logarithmic Weil height. All the $\beta_y$ have the same positive $h$ because they differ by roots of unity. The all-width binary Gram bound gives

```math
      (1-e^{-2H_y})/2\le \ln |S_a(\beta_y)|/a\le10^{-12}.
```

In particular $H_y<2\cdot10^{-12}<\ln(1+0.31/(70\cdot12!))$. At this threshold the six-term classification gives, up to overall sign,

```math
 W_y=A_y+\sigma_y X^{m_y} A_y^*,\qquad
 A_y=1+c_yX^{b_y}+e_y X^{D_y},
 \qquad 0\lt b_y\lt D_y,\qquad m_y>4\cdot10^{15}D_y .
```

Here the three coefficients are signed, $`A_y^*=X^{D_y}A_y(1/X)`$, and $A_y$ is nonreciprocal up to sign. The exponent gcd is $g_y=\gcd(b_y,D_y,m_y)$. [Binary Gram bound (1)](counting-common-refinements-of-binary-sums-at-prime-roots.md#passing-from-a-joined-reading-to-a-product-polynomial) · [Classification and separation bound](how-wide-a-six-term-return-must-be-for-a-small-mahler-factor.md)

## Separation of the shift indices

Define $`R_y=-\sigma_y A_y/A_y^*`$, so $\beta_y^{m_y}=R_y(\beta_y)$. A common root of the two trinomials is torsion, by taking the difference of their constant-normalized forms. Evaluation of their ratio gives $m_y h\le D_y h+\ln3$. Consequently

```math
                  D_y h<2.75\cdot10^{-16},\qquad 0\lt m_y h<1.1 .
```

Take two of these equations, indexed by $i,j$, with $m_j\ge m_i$. Eliminating the common power of $\alpha$ and clearing denominators gives a Laurent polynomial vanishing at $\alpha$, from the identity at $X=\alpha$

```math
 X^{m_j-m_i}\xi_i^{-m_i}R_i(\xi_i X)
                  =\xi_j^{-m_j}R_j(\xi_j X).
 \tag{3}
```

After clearing denominators it has at most eighteen root-of-unity terms, with exponent span at most $m_j-m_i+D_i+D_j$. If $m_j>m_i$ this polynomial is nonzero by its constant term. The height bound for eighteen terms forces

```math
                  (m_j-m_i)h>10^{-10}-(D_i+D_j)h>9\cdot10^{-11}.
```

Thus there are at most $\lfloor1.1/(9\cdot10^{-11})\rfloor+1=12{,}222{,}222{,}223$ different positive indices $m_y$. When $m_i=m_j=m$, the same height bound forces (3) to hold identically as a rational function of $X$. [Eighteen-term height bound (1)](sparse-relations-with-eighteen-root-of-unity-terms.md)

For equal indices set $\omega=\xi_j/\xi_i$. Substituting $Z=\xi_i X$ in (3) gives $R_j(\omega Z)=\omega^m R_i(Z)$. The values at zero are signs, hence $\omega^{2m}=1$. Complex conjugation of coefficients and substitution now give $R_j(\omega^2 Z)=R_j(Z)$. The rotations preserving the rational function $`A_j/A_j^*`$ are exactly the roots $v$ with $v^{b_j}=v^{D_j}=1$. Indeed cross-multiply using $`e_j A_j^*=1+c_j e_j X^{D_j-b_j}+e_j X^{D_j}`$. If $b_j\ne D_j-b_j$, the coefficients at those two exponents force $v^{b_j}=v^{D_j-b_j}=1$. If they agree, nonreciprocity gives $e_j=-1$ and the coefficient at $b_j$ forces $v^{b_j}=1$. This reasoning allows a common cyclotomic factor in the trinomials. Interchanging the indices gives

```math
                      \omega^{2g_i}=\omega^{2g_j}=1 .
```

In each group with common $m$, choose $i$ minimizing $k_i=\gcd(2g_i,t)$. Every ratio $y/y_i$ in the group belongs to the subgroup of size $k_i$. There are at most $k_i$ members and every member has weight at most $1/k_i$ in (2). This proves the weighted bound. A primitive relation has $g_y=1$ and costs at least $1/2$, giving (1) with its stated number of exceptions.

## When one lift has a real conjugate

There is a positive estimate at a single multiplier in every signature. Suppose $y$ has a primitive six-term signed relation of degree below $a$, and a positive power of its lifted root generates a proper subfield of the field of that root. With $\eta=0.31/(70\cdot12!)$, one has

```math
                   |S_a(y)|\ge \exp\big(a[1-(1+\eta)^{-2}]/2\big).
```

Indeed a measure below $1+\eta$ forces the stated pair of trinomials, and the single-word rotation theorem with $g_y=1$ then forces every power to generate the same field. The binary Gram bound and the exact lift give the inequality. In characteristic zero this estimate applies at every binary width for a nontorsion root with such a relation.

Choose the embedding of $\mathbb Q(\alpha)$ making $\alpha$ real and extend it to $K$. For every $y\in E$, the roots $\xi_y\alpha$ and $\xi_y^{-1}\alpha$ in this embedding are conjugates at the same signed word $W_y$. Their quotient is $\xi_y^2$. The single-word rotation theorem gives $\xi_y^{2g_y}=1$, because $H_y<2\cdot10^{-12}$. In particular every primitive member of $E$ is $y_0$ or $-y_0$. The anchor itself can have a nonprimitive relation. More generally, for any automorphism of $K$ fixing $\alpha$, the same argument with the quotient of the two images of $\xi_y\alpha$ gives $\xi_y^{g_y}\in\mathbb Q(\alpha)$. [Single-word rotation theorem (3)](sparse-relations-with-eighteen-root-of-unity-terms.md#the-rotations-of-a-root-of-a-six-term-return)

The coset bound also works around a fixed eligible six-term anchor for the union of all ratios $u$ with $`4a\varphi(\mathop{\mathrm{ord}}_p u)\le\ln p`$. Use a common prime in $\mathbb Q(\alpha,\mu_{p-1})$ and take the norm for each word only in $\mathbb Q(\alpha,\xi_y)$. The anchor can be chosen with a six-term relation irrespective of its binary growth. The packing proof gives the same cardinality bound for primitive members, using $2g_y$ in place of $\gcd(2g_y,t)$ in the weighted estimate. The argument leaves open a single slow primitive member and the total number of slow members distributed across unrelated cosets. Those cases still enter the unrestricted prime mean.
