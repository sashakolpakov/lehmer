# The rank and span of a signed relation near the inverse linear bound

## From the height to a single integer direction

Let $\alpha$ be a nontorsion algebraic unit, with absolute logarithmic Weil height $h(\alpha)$. Suppose a Laurent polynomial $F$ with $k$ nonzero coefficients, all signs, vanishes at $\alpha$ and **no proper nonempty subsum** vanishes there. Write $D$ for its exponent span, $g$ for the gcd of its exponent differences and $b$ for its root multiplicity at $\alpha$. Normalize by writing

~~~math
 F(X)=X^{s_*} f(X^g),\quad
 f(X)=\sum_{i=0}^{k-1} c_i X^{s_i},\quad
 0=s_0\lt s_1<\cdots\lt s_{k-1}=M=D/g,\qquad \beta=\alpha^g .
~~~

Here $`s_*`$ is the least original exponent. The relation at $\beta$ remains primitive in the subsum sense and has the same multiplicity, since the power map has nonzero derivative at $\alpha$. Put

~~~math
 Q=\frac1{D h(\alpha)}=\frac1{M h(\beta)},\qquad
 L=\ln(2k),\qquad d=[\mathbb Q(\beta):\mathbb Q],\qquad
 H=d h(\beta)=\frac{d}{MQ}.
~~~

The [inverse linear estimate](an-inverse-linear-bound-for-sparse-signed-relations-at-any-unit.md#a-bound-for-each-individual-root) gives $Q\ll k$. We consider all sufficiently large $k$ in the range

~~~math
                          bQ\ge A k/L^{1/3}                          \tag{1}
~~~

with $A$ a sufficiently large absolute constant. We also assume $Q\ge1$. In particular we can take any fixed positive lower bound on $Q/k$ as $k$ tends to infinity.

**Theorem.** The simultaneous model below has rank one. With absolute implied constants,

~~~math
 \boxed{\displaystyle
      QL\ll\ln M\ll kL,\qquad
      b^2 Q\ll M/d\ll k^3/Q .}                                      \tag{2}
~~~

There is a subset of at least $cQ$ of the positive normalized positions with **no** nonzero integer relation having all coefficient moduli at most $\exp(c QL/k)$, for an absolute $c>0$.

There is also a loss in the dimension of the rational span of products of the $k$ powers. It is quantified in (8) below. All these conclusions apply at the individual root, irrespective of other factors of $F$.

## The primes that vanish

The $k$ logarithmic derivatives of orders $0,\ldots,k-1$ at $\beta$ use an invertible Vandermonde matrix in the $`s_i`$, so $1\le b\le k-1$. Put

~~~math
     Y=b Q L/48,\qquad
     \mathcal P=\{q\in[Y,2Y]:q\text{ prime},\ f(\beta^q)=0\}.
~~~

All but $O(k^{1/8}L)$ primes in this interval belong to $\mathcal P$. Indeed the [block estimate (5)](a-stronger-distance-bound-for-binary-collisions-by-blocks.md#assembling-the-blocks) with one block and multiplicity $b$ gives

~~~math
       \sum_{\substack{q\ \mathrm{odd\ prime}\\ f(\beta^q)\ne0}}
                q^{2b-1}e^{-3q/Q}
                \le \frac{3k^2}{2Q}+k\ln(2Q) .                      \tag{3}
~~~

In (1) we have $Y/k\to\infty$. The terms in this interval are at least $k^{2b-1}(2k)^{-b/8}$. For $b=1$ the right hand side of (3) is $O(kL)$, giving the assertion. For $b\ge2$ it is $O(k^2)$ and even one such term is impossible for large $k$. Since $\ln Y\asymp L$, the prime number theorem yields

~~~math
                |\mathcal P|\asymp b Q,\qquad
                \sum_{q\in\mathcal P}\ln q\asymp b Q L .             \tag{4}
~~~

## The model and its lattice

Use $k-1$ generators $`s_1,\ldots,s_{k-1}`$, with words the coordinate vectors and zero. Apply the [rotation estimate (6)](counting-rotations-of-a-short-relation-in-a-progression.md#a-single-relation-at-several-powers) to $f$ at $\beta$ and all the primes in $\mathcal P$. Its cost parameter is $k$ and one can take a fixed exponent bound since $2Y\ll k^2 L$. If the rank $a$ there is at least two, we get

~~~math
             (b Q)^3 L^2\ll\sum_{q\in\mathcal P}q^2
                   \le \sum_{q\in\mathcal P}q^a\ll k^3 L .
~~~

This contradicts (1) for sufficiently large $A$. The rank must therefore be one.

In this presentation the labels generate the entire quotient, since the nonzero words are the coordinate vectors. Hence the lattice in the [simultaneous model](a-polynomial-bound-on-the-last-lattice-minimum.md#a-simultaneous-model-and-a-separating-direction) equals

~~~math
             \Lambda=\{x\in\mathbb Z^{k-1}:\sum_{i=1}^{k-1}x_i s_i=0\}.
~~~

Indeed it is saturated, is contained in this kernel and has the same rank. The model gives $k-2$ independent rows of $\Lambda$ with entries bounded by $`k^{C_0}`$ for an absolute $`C_0`$. Its surjective separating direction on the quotient agrees up to sign with the $`s_i`$, since their gcd is one. Thus $\ln M\ll kL$.

The [one-variable bound](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives $H\gg k^{-3}$ since $d\le M$ and $\ln(3M)\ll kL$. Here one uses the full factor $(\ln\ln(3d)/\ln(3d))^3$, bounded below by a constant times $k^{-3}$ by eventual monotonicity and the bound on $d$. Thus $M/d\ll k^3/Q$.

## Discarding the primes which lower the degree

For $q\in\mathcal P$ put $`e_q=[\mathbb Q(\beta):\mathbb Q(\beta^q)]`$. We show that at most $O(L)$ of these primes have $`e_q>1`$. First $`e_q<q`$, since otherwise grouping the terms by exponent modulo $q$ gives separate zero sums by linear independence over $\mathbb Q(\beta^q)$. There are at least two groups by the gcd condition.

Write $K=\mathbb Q(\beta)$ and $`K_q=\mathbb Q(\beta^q)`$. If $`1<e_q<q`$, the norm of $\beta$ from $K$ to $`K_q`$ has $q$-th power $`(\beta^q)^{e_q}`$. By Bézout there is an element $`\beta\omega_q`$ of $`K_q`$ with $`\omega_q\in\mu_q`$. Here $`\omega_q\ne1`$, so $`K=K_q(\mu_q)`$. In particular $`G_q=\mathop{\mathrm{Gal}}(K/K_q)`$ has order $`e_q`$ and acts faithfully on $`\mu_q`$.

For clarity, take the product $B$ of the primes under consideration with $`e_q>1`$. The subgroup generated by the $`G_q`$ acts faithfully on $`\beta\mu_B`$ by affine permutations of $\mathbb Z/B\mathbb Z$. Its translation subgroup is trivial. Otherwise a power of a nontrivial translation would have prime order $q\mid B$, giving $q$ distinct conjugates of $\beta$ over $`K_q`$. The projection onto the multiplier group is therefore injective, so all these groups commute. For distinct $q,l\mid B$, if $`\sigma\in G_q`$ and $`\tau\in G_l`$ send $\beta$ to $`\beta\xi_q`$ and $`\beta\xi_l`$, respectively, then

~~~math
                     \sigma(\xi_l)/\xi_l=\tau(\xi_q)/\xi_q
                                    \in\mu_q\cap\mu_l=\{1\}.
~~~

Taking nonidentity $\tau$ shows that $`G_q`$ fixes $`\mu_l`$. Thus the groups generate a direct product by their faithful actions on the separate $`\mu_q`$. They all fix $`\gamma=\beta\prod_{q\mid B}\omega_q`$. Consequently

~~~math
       [\mathbb Q(\gamma):\mathbb Q]\le d/\prod_{q\mid B} e_q,\qquad
       k^{-3}\ll \ln M(\gamma)\le H/\prod_{q\mid B} e_q ,
~~~

where $\ln M(\gamma)$ denotes logarithmic Mahler measure. The lower bound uses the same degree estimate as for $\beta$, and the height is unchanged by the twist. Since $H\le 1/Q\le1$, this proves the claimed exclusion count.

Write $`\mathcal P_0`$ for the remaining primes and $`J=\prod_{q\in\mathcal P_0}q`$. Equation (4) remains true with $`\mathcal P_0`$, so $\ln J\asymp b Q L$. For $`q\in\mathcal P_0`$ the minimal polynomial $`P_q`$ of $\beta^q$ has log measure $qH$. These polynomials are pairwise distinct by their roots' absolute heights and divide $f$. Additivity of measure and the coefficient bound give

~~~math
           H(bQ)^2 L\ll H\sum_{q\in\mathcal P_0} q
                      \le m(f)\le L .
~~~

This gives $M/d\gg b^2 Q$ as claimed.

## The derivative and the lower span

Let $P$ be the minimal polynomial of $\beta$ and put $`\partial=X\,d/dX`$. We have $`P^b\prod_{q\in\mathcal P_0}P_q\mid f`$ integrally by distinctness, monicity and the multiplicity. For such $q$, $`P_q\equiv P\bmod q`$, since its roots are the $q$-th powers of the roots of $P$ without repetitions and Frobenius applies to the elementary symmetric polynomials. In particular $`P_q(\beta)\in q\mathbb Z[\beta]`$. In the derivative of order $b$ all $b$ copies of $P$ must be differentiated at least once for a nonzero contribution at $\beta$. Thus

~~~math
    0\ne w=(\partial^b f)(\beta)=\sum_i c_i s_i^b\beta^{s_i}
                         \in J\mathbb Z[\beta].                      \tag{5}
~~~

Averaging logarithms over all embeddings of $\beta$ yields

~~~math
           bQL\ll\ln J\le \ln k+b\ln M+M h(\beta)
                            =\ln k+b\ln M+1/Q .
~~~

By (1) the additive terms are negligible. This proves the lower span in (2).

## Many positions with no short integer relation

Take $V=\lfloor\exp(\delta Q L/k)\rfloor$ with a small absolute $\delta>0$. Choose a maximal subset of the positive $`s_i`$ having no nonzero integer relation with coefficient moduli at most $V$, and let $u$ denote its size. Each omitted $`s_i`$ supplies a row of $\Lambda$ supported on that position and the chosen set with nonzero entry at $i$ and all entries bounded by $V$. These $k-1-u$ rows are independent by their distinct omitted positions. Complete them to rank $k-2$ with $u-1$ of the bounded rows obtained from the model.

Every maximal minor has size at most

~~~math
                         V^{k-1-u} k^{O(u)} .
~~~

Indeed in a nonzero term of its determinant expansion, all but at most $u$ of the first $k-1-u$ rows must use their own omitted columns. There are at most $k^{O(u)}$ choices for the exceptional rows and their columns and for the columns used in the final $u-1$ rows. Each of the first rows costs at most $V$, and each final row costs at most $`k^{C_0}`$.

The signed minors form a nonzero integer vector proportional to the primitive vector of positive $`s_i`$, so their largest magnitude is at least $M$. Consequently

~~~math
                  \ln M\le \delta Q L+O(uL).
~~~

By (2), choosing $\delta$ sufficiently small forces $u\gg Q$. This argument includes $V=1$ and gives the asserted subset after reducing the constant $c$.

For example, sums using the chosen positions with multiplicities from $0$ to $V$ are all distinct integers. The corresponding powers of $\beta$ have rational span of dimension at least

~~~math
             \frac{(V+1)^u}{1+uVM/d} .
~~~

Indeed the sums lie in $[0,uVM]$, which is covered by at most $1+uVM/d$ intervals of $d$ consecutive integers. Powers from any one such interval are linearly independent.

## A dimension loss for products of the powers

For an integer $m\ge1$ put

~~~math
  r_m=\dim_{\mathbb Q}\mathop{\mathrm{span}}
              \{\beta^{s_{i_1}+\cdots+s_{i_m}}:0\le i_1,\ldots,i_m\lt k\}.
~~~

The $b$ derivatives of orders $0,\ldots,b-1$ give $b$ independent rational linear relations on the original $k$ powers by Vandermonde. Counting degree-$`m`$ monomials in the remaining coordinates yields

~~~math
                  r_m\le B_m=\binom{m+k-b-1}{m}.
~~~

There is a further estimate. For every $`q\in\mathcal P_0`$ at least $b+2$ residues of the $`s_i`$ occur modulo $q$. Otherwise the relations of orders $0,\ldots,b$ modulo $q$ from (5) isolate each residue subsum by Vandermonde over $`\mathbb F_q`$. Every such subsum is nonzero in characteristic zero by primitivity, since the gcd ensures at least two residue classes. Yet each would belong to $q\mathbb Z[\beta]$ while the geometric mean of its conjugate moduli is at most $`k\exp(1/Q)<q`$, a contradiction.

Thus the reductions of the $k$ powers in $\mathbb Z[\beta]/q\mathbb Z[\beta]$ satisfy $b+1$ independent linear equations over $`\mathbb F_q`$, independently of whether the ring is reduced. Their degree-$`m`$ products span at most

~~~math
                         B'_m=\binom{m+k-b-2}{m}
~~~

dimensions over $`\mathbb F_q`$. Choose $`r_m`$ independent products over $\mathbb Q$ and an $`r_m`$-square nonzero minor of their embedding matrix. Such a minor exists because the embeddings give an invertible matrix on the power basis. The minor, in a finite Galois closure, is divisible as an algebraic integer by $`q^{(r_m-B'_m)_+}`$. Indeed one can subtract integer combinations of at most $`B'_m`$ chosen columns so that all other columns are in $q\mathbb Z[\beta]$ before taking embeddings. Applying this for each $`q\in\mathcal P_0`$ and multiplying the coprime divisors gives divisibility by $`J^{(r_m-B'_m)_+}`$.

Hadamard bounds the norm of a row at a conjugate $z$ by $`\sqrt{r_m}\max(1,|z|)^{mM}`$. Averaging over the Galois group takes each fixed row uniformly over the $d$ embeddings of $\beta$. The norm lower bound on the nonzero minor now yields

~~~math
       \boxed{\displaystyle
          (r_m-B'_m)_+\ln J
                 \le r_m\left(\tfrac12\ln r_m+m/Q\right).}           \tag{6}
~~~

In particular for $m=k$ we have $`\ln B_k\ll k`$ and

~~~math
           r_k\le\left(1+O\left(\frac{k}{bQL}\right)\right)B'_k
                        \le (1/2+o(1)) B_k .                         \tag{7}
~~~

Even at smaller degrees there is a loss. For some absolute $`c_1>0`$ and every integer

~~~math
                  k\exp(-c_1 bQL/k)\le m\le k
~~~

we have

~~~math
                \boxed{\displaystyle
                      B_m-r_m\ge\tfrac12(B_m-B'_m).}                 \tag{8}
~~~

Indeed $`\ln B_m\le m\ln(2 e k/m)`$ and $`1-B'_m/B_m=m/(m+k-b-1)\ge m/(2k)`$. By (1), $bQL/k\to\infty$. Taking $`c_1`$ small enough in (6) makes $`(r_m-B'_m)_+/r_m\le m/(4k)`$ on this range, which gives (8). For $Q$ at least a fixed positive multiple of $k$ the range includes $m=\lceil k^{1-\eta}\rceil$ for some fixed $\eta>0$.

The dimension estimates do not show that all the rational relations on these products are generated by the $b$ original linear equations. In fact (8) rules that out in its range. Excluding the additional relations as $k$ grows remains open.

## Consequences for a collision in a prime cycle

Let $p$ be an odd prime, $`n=\lceil\log_2 p\rceil`$ and $x$ a multiplier of order at least $n$ modulo $p$. Put

~~~math
               S_j=\ln\left|\sum_{i=0}^{j-1}\{0,x^i\}\right|,
                    \qquad s=S_n/n .
~~~

Take a signed relation $F(x)=0\bmod p$ of span $1\le D\le n$ with no vanishing proper nonempty subsum at $x$. As in the [all-prime transfer for signed relations](an-inverse-linear-bound-for-sparse-signed-relations-at-any-unit.md#what-this-forces-in-a-prime-cycle), suppose $s$ and $s\ln(2k)$ are sufficiently small. There is a nontorsion unit $\alpha$ of log measure at most $2s$ and degree $`d_0`$ with minimal polynomial vanishing at $x$ modulo $p$. The resultant lifts this relation to $F(\alpha)=0$, and no proper subsum can vanish there since it would reduce to one at $x$.

Here $`Q=d_0/(D\ln M(\alpha))\ge d_0/(2Ds)`$. Whenever $Q\ge1$ and (1) hold, all the conclusions above apply with the indicated normalization, and every prime in $\mathcal P$ gives $F(x^q)=0\bmod p$ by reduction. The multiplicity $b$ used above is at the lifted root.

In particular suppose this is a collision at the **first** span $D$. Then $`S_D=D\ln2`$. A proper vanishing subsum could only contain both endpoints by firstness, but its complementary subsum would then have smaller span and vanish. Thus primitivity is automatic. By [boxing the conjugates](an-inverse-linear-bound-for-sparse-signed-relations-at-any-unit.md#what-this-forces-in-a-prime-cycle) we have $`d_0\gg D/\ln(2D)`$, so

~~~math
                s\le\frac{c_2 L^{1/3}}{k\ln(2D)}                    \tag{9}
~~~

with small enough absolute $`c_2`$ suffices for (1) and $Q\ge1$. The first $M$ positions at $\beta$ are also binary injective, since a collision there reduces to one at positions $0,g,\ldots,g(M-1)$ at $x$. Hence the same box count gives $M\ln 2\le MH+O(d\ln(2M))$. By (2) we have $H\ll1/(b^2Q^2)$, which tends to zero under (1). Consequently in this first-span case

~~~math
                          b^2 Q\ll M/d\ll kL .
~~~

In particular $b\ll\sqrt L$ when $Q$ is at least a fixed positive multiple of $k$, with the implied constant depending on that multiple. These restrictions leave the uniform positive growth problem open.
