# A bounded number of exceptions at polynomial powered measure

## The probability with exponent minus one

Let $F$ be monic integral with unit constant term and $H=\ln M(F)>0$. Fix an integer $q\ge2$. Write $E$ for the largest number of distinct expanding roots with the same $`q`$th power. Put $b=qH/E$. For these roots let $`m_\alpha`$ be their multiplicities and $`\mu(\alpha)=m_\alpha\ln|\alpha|/H`$. For $k$ independent uniform residues $`a_i\in[0,q)`$ and an integral Laurent polynomial $`P(T,Z_1,\ldots,Z_k)`$ put

~~~math
   P_a(X)=P(X^q,X^{a_1},\ldots,X^{a_k}),\qquad
   l_a(P)=\sum_{\alpha}\mu(\alpha)
          \min\{1,\mathop{\mathrm{ord}}_\alpha P_a/m_\alpha\}.
~~~

Use order $+\infty$ at the zero polynomial, exponent span for each variable's degree, and logarithmic Mahler measure $m(P)$ on the full unit torus.

**Theorem.** Fix $k\ge1$ and $\delta>0$. There is an $A=A(k,\delta)$ such that for $D,V\ge1$, $`0<\rho\le1`$, and $B=2+D+V+1/\rho$,

~~~math
 b\ge B^A q^\delta
 \quad\Longrightarrow\quad
 \boxed{\displaystyle
 \Pr\{\exists P\ne0:\ m(P)\le V,
           \ \deg_{Z_i}P\le D\ (1\le i\le k),\ l_a(P)\ge\rho\}
       \le B^A/q .}                                                  \tag{1}
~~~

There is no bound on the $T$-degree. At $k=1$ at most $B^A$ residues admit any such witness. In general at most $B^A q^{k-1}$ ordered tuples do. This strengthens the [previous estimate](eliminating-one-random-residue-from-a-polynomial-relation.md#a-uniform-estimate-with-no-degree-cost-in-the-time-variable) with probability exponent $-1+\epsilon$ when the powered measure grows at least as a fixed positive power of $q$. We use that estimate on an intermediate set of $(k-1)$-tuples.

## Packing roots in a rational span

Write $`Z=(Z_1,\ldots,Z_{k-1})`$, $`Y=Z_k`$, $K=\mathbb Q(T,Z)$. Consider the quotient of $\overline K^\times$ by the subgroup of elements $U$ satisfying $U^m=T^e Z^w$ for some integer $m>0$ and integral exponents $e,w$. This quotient is a rational vector space in additive notation, since all roots exist and the subgroup is closed under extracting roots. Denote classes by $[U]$ and the log measure of a primitive minimal polynomial over the base Laurent ring by $`m_U`$.

Suppose each member $a$ of a finite list has a nonempty set of at most $D$ possible roots $U$ above it, with $[K(U):K]\le D$ and $`m_U\le V`$. Suppose for distinct members $a,a'$ that **every** pair of roots $U,U'$ above them satisfies

~~~math
                    m_{U/U'}\ge c/D^2                               \tag{2}
~~~

for an absolute $c>0$. For any fixed integer $r$ the following two statements hold.

* For every subspace of dimension less than $r$, at most $`B^{O_r(1)}`$ members have some root whose class belongs to this subspace.
* If the list has more than $`B^{C_r}`$ members for a sufficiently large $`C_r`$, then one can choose $r$ distinct members for which **every selection** of one root per member gives linearly independent classes.

To prove the first, select one such root per qualifying member. In their span of dimension $`s<r`$ choose a basis from the selected classes of largest absolute determinant in fixed rational coordinates. Write the basis as $`[W_1],\ldots,[W_s]`$. All selected classes have rational coordinates in $[-1,1]$ by the determinant comparison. For a pair of distinct members with coordinate differences $`d_i`$, clearing denominators and then killing the subgroup element gives, for some $N\ge1$ with $`Nd_i`$ integral,

~~~math
                  (U/U')^N=T^e Z^w\prod_{i=1}^s W_i^{Nd_i}.
~~~

Use [the power and product formulas](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#powers-and-products). The log measure of the primitive minimal polynomial on the left is at least $Nc/D^4$. Indeed the polynomial of all powered roots has measure $`N m_{U/U'}`$ and is a power of the minimal polynomial with exponent at most $D^2$. On the right an integral monomial multiplier leaves this measure unchanged by the torus substitution. Each individual power has degree at most $D$ and measure at most $`N|d_i| V`$, including negative powers by reversal. Successive product resultants thus give the upper bound $`D^s N V\sum_i |d_i|`$. When $s=0$ the right side has measure zero, so there is at most one member. Otherwise

~~~math
                  \max_i|d_i|\ge c/(sD^{s+4}V).
~~~

Packing the coordinate cube proves the first statement. For the second, after $`i<r`$ members have been chosen there are at most $D^i$ possible spans from choosing their roots. The first statement excludes only polynomially many members over all of these spans. Choose the next member outside this excluded list, and iterate. This avoids requiring a consistent choice of roots in different resultant identities.

## Two bounds for one fixed base

We give the part of the argument at a fixed base $`u=(a_1,\ldots,a_{k-1})`$. Write $S=S(u)$ for the possible final residues in (1). For $`M_0\ge1`$ and $\lambda>0$ use the condition

~~~math
 \mathcal G(M_0,\lambda):\qquad
      l_u(R)<\lambda\quad
      \text{for every nonzero integral Laurent polynomial } R(T,Z)
      \text{ with }m(R),\ \deg_{Z_i}R\le M_0 .                       \tag{3}
~~~

We claim that for each fixed integer $r\ge10$, some $C=C(k,r)$ gives

~~~math
 \begin{aligned}
   \mathcal G(B^C,B^{-C}) &\ \Longrightarrow\ |S|\le B^C q^{2/r},
   \\ \mathcal G(B^C q^{1/r},B^{-C}) &\ \Longrightarrow\ |S|\le B^C .
 \end{aligned}                                                       \tag{4}
~~~

In both lines we may increase $C$. We describe the common preparation, including which constants depend on $q$.

Use [the fixed-base argument](eliminating-one-random-residue-from-a-polynomial-relation.md#the-induction-hypothesis) with its parameter $r$ and set

~~~math
               \eta=\rho/(4D),\qquad \theta=\eta^{16r+8}.
~~~

All the tests in that argument have polynomial bounds in $B$ at fixed $k,r$ and loss threshold $\theta\eta^2/(100D)$, so they follow from the first condition in (4) for $C$ sufficiently large. The [conditional digit bound](eliminating-one-random-residue-from-a-polynomial-relation.md#encoding-several-independent-digits) proves the first line. We recall the intermediate conclusions used in proving the second.

Unless $`|S|\le B^{O_{k,r}(1)}`$, we obtain a subset $`S_1`$ with $`|S_1|\ge |S|^{1/2}/B^{O_{k,r}(1)}`$. Each $`a\in S_1`$ has an irreducible factor $P^{(a)}(T,Z,Y)$ of a witness, normalized to smallest $Y$-exponent zero and of positive $Y$-degree at most $D$. Its log measure is at most $V$ and all $Z$-degrees are at most $D$. Its roots over $K$ are the possible roots for the packing argument. The [deletion of related residues](eliminating-one-random-residue-from-a-polynomial-relation.md#bounding-the-number-of-related-residues) excludes every pair from distinct members satisfying $(U/U')^m=T^e Z^w$ for $1\le m\le2D^4$. Thus (2) holds by [the one-variable bound (1)](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md). Moreover, writing

~~~math
    E_a=\{\alpha:\ \mathop{\mathrm{ord}}_\alpha
             P^{(a)}(X^q,X^u,X^a)\ge\eta m_\alpha\},
~~~

every intersection of up to $2r$ of the $`E_a`$ has mass at least $\theta$ by [the simultaneous specialization step](eliminating-one-random-residue-from-a-polynomial-relation.md#finding-simultaneous-specializations).

If $`|S_1|`$ exceeds the polynomial threshold in the packing argument, choose $r$ members $`a_1',\ldots,a_r'`$ giving independent classes for every root selection. Let $L=\lfloor q^{1/r}\rfloor$. Since $(L+1)^r>q$, differences of two words in $`\{0,\ldots,L\}^r`$ give integers $`n_i`$, not all zero, with

~~~math
                  \sum_i n_i a_i'=qe,\qquad |n_i|\le L.              \tag{5}
~~~

Use $`P^{(a_i')}`$ for each nonzero $`n_i`$, reversing in $Y$ first for negative $`n_i`$. Power the roots by $`|n_i|`$ and form $`D_*(Y)`$ with all products of these roots by the [integral product resultants](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#powers-and-products). Put $`R(T,Z)=D_*(T^e)`$. It is nonzero. Otherwise there would be choices of roots satisfying $`\prod U_i^{n_i}=T^e`$, contradicting independence.

The degree of $`D_*`$ in $Y$ is at most $D^r$. The degree in each $`Z_i`$ and the log measure of $`D_*`$ are at most $rD^r L(D+V)$, since each initial powering costs at most $L$ times the original bound and each product uses the input degree in $Y$ to weight the other polynomial's contribution. For degrees this follows from homogeneity of the resultant in each set of coefficients. Evaluating at $T^e$ leaves the $Z$-degree bounds unchanged as upper bounds and adds at most $D^r\ln2$ to the measure bound by Jensen in $Y$ and the unit modulus of $T^e$ on the base torus. All tests thus fit the second line of (4).

On every $\alpha$ in the common set for the participating residues, $R(X^q,X^u)$ vanishes to order at least $`\eta m_\alpha`$. Indeed, modulo $`(X-\alpha)^{\lceil\eta m_\alpha\rceil}`$ the specified roots $`X^{a_i'}`$ are units and are inverted and powered as prescribed. For a product resultant at the product of two specified roots, both input polynomials in the eliminated variable vanish at the first root, so the resultant vanishes by its Bézout identity. The final product is $X^{qe}$ by (5). We conclude $`l_u(R)\ge\theta\eta>B^{-C}`$, a contradiction. Hence $`|S_1|`$ and then $`|S|`$ are polynomially bounded. This proves (4).

## Paying for the intermediate bases

We prove (1) by induction on $k$. At $k=0$ a nonzero $R(T)$ satisfies $`m(R)\ge b\,l_\varnothing(R)`$ by the [base estimate](eliminating-one-random-residue-from-a-polynomial-relation.md#the-induction-hypothesis), since at most $E$ distinct expanding roots have a given power. This gives the assertion for sufficiently large $A$. At $k=1$, the second base condition in (4) follows directly from the same inequality for $`1/r<\delta`$ and $A$ large enough.

Now let $k\ge2$ and fix the exponent $`A_0`$ in the [earlier probability estimate (1)](eliminating-one-random-residue-from-a-polynomial-relation.md#a-uniform-estimate-with-no-degree-cost-in-the-time-variable) at $k-1$ and $\epsilon=1/4$. Choose $r\ge10$ such that

~~~math
                       A_0/r<\min(1/4,\delta)
~~~

and choose $C$ as in (4). Increase $A$ in (1) as needed below, using only $k,\delta$. There are three sets of bases.

* Failure of $\mathcal G(B^C,B^{-C})$ has probability at most $`B^{O_{k,\delta}(1)}/q`$ by induction at $k-1$ with the same $\delta$. Indeed the new size parameter is $2+3B^C$, so the assumption on $b$ suffices by increasing $A$.
* For bases passing the first test but failing $\mathcal G(B^C q^{1/r},B^{-C})$, apply the earlier probability estimate to the failure of the second test. The new size parameter is at most $5B^C q^{1/r}$, so its $`A_0`$th power is at most $b$. The probability of this set of bases is at most $`B^{O_{k,\delta}(1)}q^{-3/4+A_0/r}\le B^{O_{k,\delta}(1)}q^{-1/2}`$. On each such base the conditional probability is at most $B^C q^{-1+2/r}$ by the first line of (4). The product is at most $`B^{O_{k,\delta}(1)}/q`$.
* On each base passing the second test the second line of (4) bounds the conditional probability by $B^C/q$.

Adding gives (1). Only the second test used the extra power of $q$ in the hypothesis on $b$. Obtaining the same conclusion for $b$ merely above a fixed power of $B$ remains open.
