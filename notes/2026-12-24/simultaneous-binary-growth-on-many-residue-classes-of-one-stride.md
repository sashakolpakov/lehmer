# Simultaneous binary growth on many residue classes of one stride

## A selection in the original word

Fix an odd $n$-bit prime $p$ and $x$ of order at least $n$ in its multiplicative group. For sites $`J\subseteq\{0,\ldots,n-1\}`$ write

~~~math
       S_J(x)=\ln\left|\sum_{j\in J}\{0,x^j\}\right|.
~~~

For a stride $q$ a row consists of the sites in one residue class modulo $q$. The retained rows use **independent** bits and their contributions are added at the **same** multiplier. We use a sumset of the row labels to bound the number of independent relations.

**Theorem.** Take $Q=(\ln n)^5$. Apart from $O(\ln n/\ln Q)$ primes $q\in[Q,2Q]$, the following holds. Pick $m=\lfloor\ln q\rfloor$ distinct row labels uniformly. With probability $1-o(1)$ one can retain at least $c m$ of these rows so that **every** nonempty subset $J$ of the sites in the retained rows satisfies

~~~math
                    S_J(x)\ge\frac{\ln2}{68}|J| .                    \tag{1}
~~~

Here $c>0$ is absolute. The exceptions in the stride are allowed to depend on $p,x$.

A larger stride gives the following stronger conclusion. Take

~~~math
       Q=\exp((\ln\ln n)^2),\qquad
       \lfloor\ln q\rfloor\le m,\qquad
       \ln m=o(\sqrt{\ln q}).
~~~

With the same exceptional count and probability we can retain $(1-o(1))m$ rows in (1). If the log count divided by $n$ for the whole interval tends to zero, we have on **all** these subsets

~~~math
                 S_J(x)\ge(\ln2-o(1))|J| .                            \tag{2}
~~~

For example $m$ can be any fixed power of $\ln q$ of exponent at least one. The proportion $m/q$ still tends to zero. This leaves the positive constant proportion needed for uniform exponential growth open.

## A deterministic inequality for the row labels

Let $\alpha$ be a nontorsion algebraic unit, $q\ge2$, $\beta=\alpha^q$ and $b=\ln M(\beta)$. Take a set $A$ of $m$ distinct labels modulo $q$ and representatives from $0$ through $q-1$. Let $k\ge1$ and let $B$ be the number of translates in any cover of $\mathbb Z/q$ by translates of $kA$. Put

~~~math
                    N_r=\binom{r+k-1}{k},\qquad N_0=0 .
~~~

Fix a finite width and use all sites there with row in $A$. Write $\Lambda$ for the integer lattice of relations on these sites at $\alpha$. Group the coefficients by row into vectors $f$ of integral polynomials satisfying

~~~math
                  \sum_{a\in A}\alpha^a f_a(\beta)=0.
~~~

For a price $u\ge1$ take a greatest-rank minimizer $M\subseteq\Lambda$ of log covolume plus $u$ times codimension in the coefficient space. Let $s$ be the rank of the rows of $M$ over the rational function field $\mathbb Q(T)$, so $r=m-s$.

**Rank bound.** Either $s=0$, or

~~~math
        \boxed{\displaystyle
         b\le B\max(1,N_r)(k+1)\big(su+\tfrac12\ln m\big) .}          \tag{3}
~~~

In all cases we may retain $r$ labels so that for every nonempty selection $J$ of sites in these labels

~~~math
           S_J(\alpha)\ge |J|\big(\ln2-o_{u\to\infty}(1)\big),       \tag{4}
~~~

with a uniform error. In particular all nonzero signed relations on the retained rows have at least $e^{2u}$ occupied positions. No dependence on the width occurs in (3).

For (4) take $s$ pivot columns for the formal span and retain the others. A polynomial vector in $M$ vanishing in the pivots is zero. The minimizer is saturated in $\Lambda$, so the same holds in $`\Lambda\cap\mathop{\mathrm{span}}_{\mathbb R}M`$. The orthogonal projection of $\Lambda$ off $M$ has all rank-$`j`$ subdeterminants at least $e^{uj}$ in the sense of lattice covolume, by lifting and adjoining to $M$ in the minimization. On the lattice of relations supported on $J$ the projection is injective on the real span by rationality and the pivot property. It cannot increase volumes. Thus this last lattice scaled by $e^{-u}$ is weakly stable. This proves the length lower bound $e^u$ and excludes signed words of weight less than $e^{2u}$. All differences from a fixed representative in one binary fiber have norm at most $`\sqrt{|J|}`$. Using the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on the scaled lattice with Gaussian width $e^{-u/2}$ gives (4) with error at most

~~~math
             \tfrac12 e^{-u}-\ln(1-\exp(-e^u/(4\pi\mathrm e))).
~~~

## The cost of a common system of polynomial relations

Assume $s>0$. Let $V$ be the $\mathbb Q(T)$-span of $M$. Consider the module

~~~math
       \mathcal U=\left\{f\in V\cap\mathbb Q[T]^m:
                    \sum_a\alpha^a f_a(\beta)=0\right\}.
~~~

This is a submodule over the principal ideal domain $\mathbb Q[T]$, of rank $s$ since it contains $M$. Choose a module basis as rows of $W$, scaling by rational constants to obtain integral polynomials. Divide its $s$-column minors by the positive gcd $g$ of all their **integer coefficients**, keeping polynomial factors. Denote the resulting tuple of integral polynomials by $P$ and put $`h=\int\ln\|P(T)\|_2`$ with normalized integration on the unit circle. We claim

~~~math
                         h\le su.                                     \tag{5}
~~~

First set $`M_l=\sum_{j=0}^{l-1} T^j M`$. As in the [determinant estimate for two rows](../2026-12-22/a-rational-relation-between-two-rows-at-a-large-prime-stride.md#a-determinant-bound-for-formal-relations), we have $`\ln\det M_l\le u\mathop{\mathrm{rank}} M_l`$. Each added shift has the same quotient bound as $M$ by optimality on its sublattices. Projecting further onto the orthogonal complement of the preceding sum only decreases the quotient volume. The enlarged lattice in the preceding span has covolume at most the preceding one.

Let $`W_L`$ be the integer lattice generated by the $L$ consecutive shifts of the $s$ rows of $W$, starting at shift zero. Its rank is $sL$. Let $`\widehat W_L`$ be its saturation in integer coefficient space. We can choose $L=l+C$ with $C$ fixed as $l\to\infty$ so that

~~~math
       M_l\subseteq\widehat W_L,\qquad
       \ln\det\widehat W_L\le usL+O(1).
~~~

Indeed every generator of $M$ is a polynomial combination of $W$ over $\mathbb Q$, and $`\mathop{\mathrm{rank}}M_l\ge sl`$ by the $s$ formally independent vectors in $M$. Adjoin at most $sC$ shifts of basis rows of $W$ to fill the span, at bounded extra cost before saturation.

On the other hand

~~~math
                   \ln\det W_L\ge L(h+\ln g).
~~~

Orthogonalize the successive blocks of $s$ shifts against earlier blocks. At step $j$ the residual has polynomial matrix $`R=(T^j I_s+\text{lower powers})W`$. Its coefficient Gram matrix is $`\int RR^*`$ by Parseval. Concavity of log determinant bounds the log volume from below by $`\tfrac12\int\ln\det(RR^*)`$. Cauchy–Binet and the nonnegative log measure of the monic determinant multiplying $W$ give $h+\ln g$ per step.

It remains to see that $`[\widehat W_L:W_L]`$ divides $g^L$. For any prime $\ell$ take Smith form over the valuation ring of $\mathbb Q(T)$ for the Gauss valuation at $\ell$. This valuation takes on a polynomial the minimum of the coefficient valuations, and the residue field is $`\mathbb F_\ell(T)`$. If $`a_i`$ are the valuations of the $s$ invariant factors, then $`\sum_i a_i=v_\ell(g)`$ by maximal minors. For each $j\ge1$ reduce modulo $\ell$ the set of integral polynomial rows $f$ of $s$ entries of degrees below $L$ such that $fW$ has coefficients divisible by $\ell^j$. By the Smith form these reductions lie in a subspace over $`\mathbb F_\ell(T)`$ of dimension $`d_j=\#\{i:a_i\ge j\}`$. Projection onto $`d_j`$ pivot coordinates is injective on this subspace, so the dimension of the reductions over $`\mathbb F_\ell`$ is at most $`L d_j`$. By ordinary integer Smith form of the coefficient map $f\mapsto fW$, this latter dimension counts its invariant factors divisible by $\ell^j$. Summing over $j$ proves the index claim. Combining the estimates and letting $l\to\infty$ gives (5).

## Products of labels and one circulant matrix

If $h\ge b$ there is nothing to prove. Otherwise some $s$-column minor $`P_I`$ is nonzero at $\beta$, since divisibility of every minor by the minimal polynomial of $\beta$ would give $h\ge b$. This also gives $r>0$, since the evaluated rows annihilate the nonzero column $`(\alpha^a)_{a\in A}`$.

Write $`D=P_I`$. Cramer's rule gives linear forms $`L_a(T;Y)`$ in $r$ variables, with integral polynomial coefficients, such that

~~~math
      L_a(\beta;Y_*)=D(\beta)\alpha^a,\qquad
                        Y_*=(\alpha^i)_{i\in A\setminus I}.
~~~

Each coefficient vector has Euclidean norm at most $`\|P(T)\|_2`$, since the nonzero entries used in each form come from distinct minors up to sign. For $a\notin I$ the form is $`D Y_a`$. For one $a\in I$ use the equation $`D(\beta)\alpha^a-L_a(\beta;Y_*)=0`$ to obtain a nonzero polynomial row $f$ satisfying $`\sum_i f_i(\beta)\alpha^i=0`$ and $`\|f(T)\|_2\le\|P(T)\|_2`$ by the same distinctness.

For each $`0\le j<q`$, choose a representation

~~~math
           j+\nu_j q=t_j+a_1+\dots+a_k
~~~

with $`t_j`$ one of the $B$ translating labels represented in $[0,q)$, and $`a_i\in A`$. Form a matrix $\Psi(T)$ with $q$ rows and $`B N_r`$ columns. Row $j$ contains the coefficients of $`T^{-\nu_j}\prod_{i=1}^k L_{a_i}`$ in the degree $k$ monomials of $Y$, in the column block for $`t_j`$, with zeros elsewhere. At $T=\beta$ its image contains the vector $`v=(\alpha^j)_{0\le j<q}`$ by using the monomial evaluations at $`Y_*`$ times $`\alpha^{t_j}/D(\beta)^k`$ in each block. On the circle each row has one-norm at most $`(\sqrt r\,\|P(T)\|_2)^k`$.

Let $U$ send a column $`(v_0,\ldots,v_{q-1})`$ to $`(v_1,\ldots,v_{q-1},T v_0)`$. Define $`C=\sum_{a\in A} f_a(T) U^a`$. The minimal polynomial $X^q-T$ of $U$ is irreducible over $\mathbb Q(T)$ by Eisenstein at $T$, so $C$ is invertible there. But $C(\beta)v=0$. Thus $C\Psi$ has the same formal rank $l\ge1$ as $\Psi$, and its rank at $\beta$ is strictly less than $l$.

A nonzero minor of order $l$ is an integral Laurent polynomial vanishing at $\beta$, so has log measure at least $b$. Every row of $C\Psi$ on the unit circle has Euclidean norm at most $`\sqrt m\,r^{k/2}\|P(T)\|_2^{k+1}`$. Hadamard and (5) give

~~~math
     b\le l\left(\tfrac12\ln m+\tfrac k2\ln r+(k+1)h\right),
                      \qquad l\le B N_r .
~~~

This proves (3).

## From many sums of labels to many retained rows

Suppose $q$ is prime, $m\ge\lfloor\ln q\rfloor$ and $\ln m=o(\sqrt{\ln q})$. Take $k$ largest with $`N_m\le q`$. Then

~~~math
       \frac q{m+1}\le N_m\le q,\qquad
           \frac{\ln q}{\ln m}-1\le k\ll\ln q .
~~~

Use the ratio of consecutive binomial coefficients for the first estimate, and $`N_m\le m^k`$ for the lower bound on $k$. The upper bound follows already by taking $k=4\lceil\ln q\rceil$, when the binomial coefficient exceeds $q$ for large $q$ by Stirling.

With probability $1-o(1)$ over the $m$ labels,

~~~math
                  |kA|\ge N_m/(2\ln q).
~~~

Indeed sample independent uniform labels first. For each pair of different multiplicity vectors of sum $k$ the probability of equal readings is $1/q$, since $`k<q`$. The mean number of ordered coincidences including the diagonal is at most $`2N_m`$. Apply Markov and Cauchy–Schwarz, then condition on distinct labels, an event of probability $1-o(1)$. A greedy cover now gives $B\ll(m+1)\ln^2 q$. Each new translate can cover at least the fraction $`|kA|/q`$ of what remains by averaging.

Choose $u=\ln\ln q$. Suppose first that $b\ge q^{1/3}$ and $m=\lfloor\ln q\rfloor$. If $s>0$ then (3) forces $`\ln\max(1,N_r)\ge(1/3-o(1))\ln q`$. Since $`\ln N_r\le r\ln(\mathrm e(1+k/r))`$ for $r>0$, we obtain $r\gg m$. This is automatic for $s=0$.

Next suppose $\ln(q/b)\le o(k)$ in the indicated larger range of $m$. Then

~~~math
                 \ln N_m-\ln N_r=o(k).
~~~

Indeed (3) gives the claim since $\ln m+\ln\ln q=o(k)$, also excluding $r=0$ when $s>0$. But

~~~math
         \ln(N_m/N_r)=\sum_{i=0}^{k-1}\ln\frac{m+i}{r+i}
                     \ge\frac{k(m-r)}{m+k}.
~~~

Hence $r=(1-o(1))m$ here.

## Returning to the prime cycle

If every nonempty mask satisfies (1), keep all rows. Otherwise take a mask minimizing $`S_J(x)/|J|`$, with minimum $\rho$. The [common lift from one sparse count (1)](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) gives one nontorsion algebraic unit $\alpha$ of degree $d\le n$ such that simultaneously on every mask

~~~math
          S_J(x)\ge S_J(\alpha)-\epsilon|J|,\qquad
          0<\epsilon\le 0.000006,\qquad \epsilon\to0
                                    \ \text{if }\rho\to0 .
~~~

Its log measure $H$ is at least $`c_0/(\ln n)^3`$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and bounded-degree finiteness.

Except for $O(\ln n/\ln Q)$ primes $q\in[Q,2Q]$ we have $\mathbb Q(\alpha^q)=\mathbb Q(\alpha)$ and hence $b=qH$. Indeed omit primes dividing $d$. If $\alpha^q$ gives a proper subfield $F$, the splitting field of $X^q-\alpha^q$ over $F$ acts on the root labels by affine transformations of $`\mathbb F_q`$. A nontrivial translation would force $[F(\alpha):F]=q$, impossible now. Thus the group injects into $`\mathbb F_q^\times`$ and has a common fixed point by averaging an orbit. The corresponding root lies in $F$ and differs from $\alpha$, so $\mathbb Q(\alpha)$ contains the $q$-th roots of unity. For all such primes together the product of $q-1$ divides $d$ by the degree of the compositum of cyclotomic fields. This proves the exception estimate.

For the first choice of $Q$ we get $b\ge q^{1/3}$ eventually. For the second, $\ln(q/b)\le 3\ln\ln n+O(1)=o(k)$. Apply the rank conclusions and (4) at width $n$. If the log count per site on the whole list tends to zero, so does $\rho$. This proves (1) and (2).

## Exact injectivity at slow inputs

With the second choice of $Q$, assume the whole log count per site $`a=S_{[0,n)}(x)/n`$ satisfies

~~~math
                      a\to0,\qquad
          a^{4/3}\ln n/\ln(1/a)\to0.
~~~

Alternatively use the [retained near-minimizers with the degree bounds (3)](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors) whenever their rate tends to zero. Fix any constant $C\ge1$.

With the same exceptional stride count and probability, one can retain $(1-o(1))m$ of the rows so that **all digit sums on these rows with digits from zero through $\lfloor n^C\rfloor$ are distinct**. There is a second conclusion with fewer rows and no deletion. For a uniform set of $`m_0=\lfloor(\ln\ln n)/10\rfloor`$ labels, the same injectivity holds with probability $1-o(1)$ on all $`m_0`$ rows.

Indeed we may choose a reducing nontorsion unit $\alpha$ of log measure $H=o(1)$ with degree $d$ satisfying $d\ln n=o(n)$, by the [common lift (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) or the retained inequalities. Thus every digit collision lifts. A nonzero algebraic value of a difference has log absolute norm at most $`nH+d(C+1)\ln n<\ln p`$ eventually, whereas reduction to zero would require divisibility by $p$. Use the same stride exclusions for this $\alpha$ as above, taking the union if needed. For $u=(C+1)\ln n$ the rank argument for the second choice of $Q$ is unchanged since $\ln u=o(k)$. A nonzero digit difference has Euclidean norm at most $`n^{C+1/2}<e^u`$. The projection argument for (4) proves the first claim.

For the second take $`m=2m_0`$ and again use the largest $k$ with $`N_m\le q`$. Here

~~~math
       (\ln n)^{5-o(1)}\le k\le (\ln n)^{5+o(1)} .
~~~

Indeed $`N_m=\binom{k+m-1}{m-1}`$ lies between $(k/(m-1))^{m-1}$ and $(k+m)^{m-1}$, with $\binom{k+m}{m-1}>q$. In particular $`k<q`$. The same random-label argument gives $B\ll(m+1)\ln^2 q$ with probability tending to one. If $s\ge2$, then

~~~math
       \max(1,N_r)\le N_{m-2}
            =\frac{(m-1)(m-2)}{(k+m-1)(k+m-2)}\, N_m
                 \le qm^2/k^2 .
~~~

The right side of (3) is then at most $q(\ln n)^{-4+o(1)}$, contradicting $b\gg q/(\ln n)^3$. Thus with high probability $s\le1$.

Finally draw two independent $`m_0`$-sets. They are disjoint with probability $1-o(1)$ and conditionally their union is uniform. A collision on each yields two formally independent vectors by disjointness. Both must lie in the optimizer on the union, since any vector of length below $e^u$ has zero projection by the quotient bound and the optimizer is saturated. Thus the square of the single-set failure probability tends to zero, as required.
