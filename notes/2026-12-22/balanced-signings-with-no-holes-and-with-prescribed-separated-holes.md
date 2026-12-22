# Balanced signings with no holes and with prescribed separated holes

Let $\beta$ be a nontorsion algebraic unit with monic minimal polynomial $P$ of degree $d$. Put $H=\ln M(\beta)$ and assume $H\le1/1000$. Constants and starting lengths below may depend on the fixed unit.

For $K\subseteq[0,n)\cap\mathbb Z$ write $`S_K(X)=\sum_{i\in K}X^i`$. A balanced signing uses every site of $K$, with

~~~math
           t_i\in\{-1,1\},\qquad
           \sum_{i\in K}t_i=\sum_{i\in K}t_i\beta^i=0 .
~~~

The [near-full moment bound](../2026-12-20/a-complex-disk-for-balanced-signings-near-the-full-size.md#uniform-bounds-near-the-full-size) averages over masks and allows an extra trial at the very last sizes. We give a pointwise existence and multiplicity theorem there, including the last size. Its error in the exponent is larger and its starting length depends on the unit.

## The pointwise theorem

There are integers $B,C$ such that for all sufficiently large $n$ the following holds. Put $D=[0,n)\setminus K$ for the holes. Prescribe either sign at each position in $F\subseteq K$. Require distinct positions in $D\cup F$ to be at least $B$ apart and every position in $F$ to be at least $B$ from each end of the word. Holes may include the ends.

**Theorem.** A balanced signing with those prescriptions exists if and only if

~~~math
                   (X-1)\overline P\mid \overline{S_K}
                                  \quad\text{in }\mathbb F_2[X].      \tag{1}
~~~

When (1) holds, the number of signings is at least

~~~math
                  \boxed{2^{\,|K|-|F|-160Hn-C}.}                    \tag{2}
~~~

In particular, with $\tau$ the order of $X$ modulo $(X-1)^2\overline P$ over $`\mathbb F_2`$, there are at least $2^{n-160Hn-C}$ balanced Littlewood multiples of $P$ of length $n$ for every sufficiently large multiple of $\tau$. There are none at any other length. Indeed $`S_{[0,n)}=(X^n-1)/(X-1)`$, and $X$ is invertible in this finite quotient.

The proof has two parts. A triangular rounding matrix can have a different polynomial in each column. This allows it to skip isolated holes without spreading the errors over a growing interval. We use this matrix only on a small fraction of the sites. A fixed finite set of other sites corrects the resulting bounded error exactly.

## Rounding past an omitted position

Let $\gamma$ be any nontorsion unit of log measure at most $1/80$. On a set $I$ obtained from $[0,N)$ by deleting positions at mutual distances at least $`B_\gamma`$, the signs can approximate all the following targets simultaneously to an absolute error at most $`C_\gamma`$ per coordinate.

* At each conjugate $z$ of modulus greater than one prescribe a target for $`\sum_{i\in I}t_i z^i`$ of modulus at most $`c_\gamma |z|^N`$.
* At each conjugate of modulus one and at $z=1$ prescribe a target of modulus at most $`c_\gamma N`$.

Targets respect complex conjugation. The constants $`B_\gamma,C_\gamma,c_\gamma>0`$ work for all large $N$.

To see this, take the set $\mathcal L$ of reciprocals of expanding conjugates and the set $\mathcal U$ of reciprocals of neutral conjugates together with $1$. For $r$ just below one use

~~~math
        \prod_{\lambda\in\mathcal L}
             \frac{1-z/\lambda}{1-\bar\lambda z}
        \prod_{\mu\in\mathcal U}
             \frac{1-z/\mu}{1-rz/\mu}.
~~~

It has constant term one, real coefficients and boundary modulus at most $`e^{1/80}(2/(1+r))^{|\mathcal U|}`$. Since $`e^{1/40}-1<1/36`$, Parseval gives a norm strictly below $1/6$ for its nonconstant coefficients when $r$ is close enough to one. We may use a **polynomial** $`A(z)=1+\sum_{j=1}^m a_jz^j`$ with these same zeros on $\mathcal L\cup\mathcal U$ and the same strict norm bound. Truncate the convergent Taylor series and correct the vanishing values on these finitely many distinct nonzero points by a polynomial with no constant term. The coefficients of the correction tend to zero by Vandermonde inversion, and are real by conjugation.

Order the occupied positions from high to low. For the column starting at $i$ use the coefficients of $A$ at decreasing positions $i,i-1,\ldots$, except that if $i-k$ is missing with $1\le k\le m$ and $i-k\ge0$, use

~~~math
                  A_i(z)=A(z)(1-a_k z^k).
~~~

In the other columns put $`A_i=A`$. Choose $`B_\gamma>2m`$. No other hole can then occur down to $i-2m$, and the coefficient at the single missing index is zero. Every column still has diagonal one, the same vanishing values, and off-diagonal norm at most

~~~math
              \|A-1\|_2+\|A-1\|_2^2<7/36<1/5 .
~~~

Here the linear term at $k$ cancels before taking norms, and the norm is the Euclidean coefficient norm. Truncate each column at the end of the list. The [triangular rounding theorem (1)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md) applies since $`1/25<211/5000-1/128^2`$. For inputs $`|v_i|\le1/500`$ it gives signs with $t-v$ equal to this matrix times a vector bounded by $300$ in maximum norm. In $`\sum_{i\in I}(t_i-v_i)z^i`$ every column starting at $i\ge2m$ contributes zero by $`A_i(1/z)=0`$. The remaining columns give a bounded error.

For completeness, the real inputs can reach the required targets up to bounded errors. First set the neutral and count targets using all but the top $2a+1$ positions, where $`a=|\mathcal L|`$. The rows $`(z^i)_i`$ for these unit-modulus points on the full interval have Gram matrix $`N\mathrm{Id}+O_\gamma(1)`$ by geometric summation. Missing columns reduce it in operator norm by at most $`|\mathcal U|(1+N/B_\gamma)`$ in addition to the bounded end loss. Enlarge $`B_\gamma`$ so the remaining Gram matrix is at least $N/2$ times the identity for large $N$. The right inverse of the remaining evaluation matrix, given by its adjoint times the inverse Gram matrix, produces real inputs of maximum norm $`O_\gamma(c_\gamma)`$.

At the expanding points the contributions divided by $z^{N-1}$ are then $`O_\gamma(c_\gamma)`$. Among the top $2a+1$ positions there are $a$ consecutive occupied positions, by enlarging $`B_\gamma`$ again. A Vandermonde inverse there gives the normalized expanding targets with further inputs of size $`O_\gamma(c_\gamma)`$, changing the neutral and count coordinates by a bounded amount. Choose $`c_\gamma`$ small enough. This proves the approximation assertion.

## Reserving a small fraction of the positions

First assume $\mathbb Q(\beta^2)=\mathbb Q(\beta)$. We allow the required signed count to be any bounded integer $b$ in place of zero. Put

~~~math
 \begin{aligned}
       O&=\mathbb Z[\beta],\qquad v_i=(\beta^i,1),
       \\ G&=\sum_{i\in\mathbb Z}\mathbb Z v_i
            =\{(z,k)\in O\times\mathbb Z:z-k\in(\beta-1)O\}.
 \end{aligned}
~~~

The formula follows by taking differences of adjacent powers. Negative powers belong to $O$. The necessary congruence for a signed sum $(0,b)$ is

~~~math
                  \sum_{i\in K} v_i-(0,b)\in2G.                      \tag{3}
~~~

At $b=0$ this is (1), since the map $U\mapsto(U(\beta),U(1))$ on $\mathbb Z[X]$ has image $G$ and kernel generated by $(X-1)P$. Translating the indices preserves (3) by multiplication by a unit in the first coordinate.

For a power of two $q$ write $`r_q=[\mathbb Q(\beta):\mathbb Q(\beta^q)]`$. The log measure of $\beta^q$ is $`qH/r_q`$ by counting embeddings. As $q$ doubles this measure stays unchanged or doubles. It tends to infinity since $`r_q\le d`$. Choose a dyadic $q$ such that

~~~math
         1/160\lt qH/r\le1/80,\qquad r=r_q,\qquad\gamma=\beta^q .
~~~

In particular $q$ is even and $`r/q<160H`$. The powers $\beta^{2a}$ for $`0\le a<r`$ form a basis over $\mathbb Q(\gamma)$ by our field assumption.

Center the indices at a position in the middle third of the word. Later we specify a fixed interval about this position to keep free of holes and prescriptions. In these centered coordinates reserve the **available** positions

~~~math
            i=2a+qj,\qquad 0\le a\lt r,\quad j\in\mathbb Z              \tag{4}
~~~

for approximation. Available means occupied and without a prescribed sign. These progressions are disjoint, all even, and use at most $`160Hn+O_\beta(1)`$ sites. Let the full centered interval be $[-L,R]$.

There exist $`c_0,C_0>0`$ such that the reserved sites can approximate any real target in the following box to error at most $`C_0`$ in every coordinate, respecting conjugation. For the embedding with $\beta\mapsto z$ the bounds on the target are

~~~math
                \begin{cases}
                 c_0 |z|^R & |z|>1,
                 \\ c_0 |z|^{-L} & |z|<1,
                 \\ c_0 n & |z|=1 ,
                \end{cases}
          \qquad c_0 n\quad\text{for the count}.                    \tag{5}
~~~

Indeed, for each embedding of $\mathbb Q(\gamma)$, split the target over its $r$ extensions using the matrix $`(z^{2a})_{z,a}`$. It is invertible by the basis property, or by distinctness of the $z^2$. All these extensions have the same modulus. The inverse costs a fixed factor and gives values respecting conjugation. Assign the count to the first progression and zero counts to the others. On each progression use the approximation assertion on $j\ge0$ at $\gamma$ and on $j=-1,-2,\ldots$ at $\gamma^{-1}$, absorbing the fixed factor $\gamma^{-1}$ on the latter. The first half supplies the expanding, neutral and count targets and the second supplies the contracting targets with zero neutral and count targets. The opposite halves have bounded contributions at each nonneutral place by geometric summation. The two lengths are $R/q+O(1)$ and $L/q+O(1)$, and each is comparable with $n$ at this fixed unit. Choose $`c_0`$ sufficiently small and $B$ sufficiently large for both applications, since successive unavailable positions on a progression are separated by at least $B/q$ in its own indices.

## A fixed finite correction

The odd sites generate a finite-index subgroup $`L_1`$ of $G$. In fact $`L_1`$ is the image of the corresponding group for $\beta^2$ under $(z,k)\mapsto(\beta z,k)$, and the two fields agree. Choose a finite set $U$ of even sites whose binary subset sums represent every class modulo $`L_1`$. This is possible since even sites generate the quotient, and shifting by two acts invertibly on it. Thus each generator occurs repeatedly and negative coefficients may be replaced by nonnegative ones.

Suppose signs have been chosen at all occupied sites and their residual from the required pair $(0,b)$ has norm at most $`C_0`$ in the maximum over the embeddings and the count. The half residual belongs to $G$ by (3). Replacing the signs on $U$ changes their sum by twice the difference of two subset sums there. Thus we can put the half residual into $`L_1`$, with norm now at most

~~~math
                    C_1=C_0/2+\sum_{i\in U}\|v_i\| .
~~~

This requires $U$ to be available, as we ensure below. The set $`V=\{w\in L_1:\|w\|\le C_1\}`$ is finite.

There is a finite set $J$ of odd sites and a baseline choice of signs there whose sum can be changed by $2w$ for **every** $w\in V$ by varying only those signs. To see this, take a long centered interval of odd sites. Its binary sums contain a translate of $V$ by the exact midpoint box for [a neutral conjugate](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md) or [a hyperbolic unit](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements), applied at $\beta^2$ of log measure $2H\le1/400$. In centered coordinates all box radii tend to infinity, including the count radius. A lattice point of $`L_1`$ lies within bounded distance of the midpoint by a fundamental cell. Its translates by $V$ are therefore all realized. Use a representation of this lattice point as the baseline, changing bits to signs. This proves the assertion.

The sets $U,J$ are fixed before choosing the center. Increase $B$ so that one can always find a center in the middle third with a whole interval containing $U\cup J$ in centered coordinates free of holes and prescriptions. Indeed, if the required radius is $A$ and $B>4A+4$, forbidden intervals about distinct unavailable sites are disjoint with gaps. The constants in (5) were uniform over all such centers.

## Counting the choices outside the reserved set

Impose the baseline on $J$. Outside (4) and the prescribed sites we also fix a bounded number of signs at the two ends. We explain how to ensure that the remaining choices have negligible effect in (5) at every nonneutral place.

For each residue class modulo $q$ outside (4), take the last $M$ sites of that progression, allowing holes. Use the approximation assertion with zero inputs at $\gamma$ to choose signs there, reading from low to high exponent. After division by $`|z|^R`$ the contribution at any expanding $z$ is $`O_\beta(|z|^{-qM})`$. All earlier positions on that progression together satisfy the same bound with arbitrary signs. At the low end use $\gamma^{-1}$ in reverse order for the contracting places. Choose $M$ so large that the combined contributions are smaller than half the respective allowances in (5). Increase $B$ to exclude prescribed signs on these end pieces. The separation condition on holes suffices for the rounding even if the very last position is missing. Prescribed sites lying in a residue of (4) are outside the reserved set too. Their distances at least $B$ from the ends make their total normalized contributions as small as desired by geometric summation.

Choose all still free signs outside the reserved set independently and fairly. At each neutral place and for the count the random contribution has second moment at most $n$. The fixed contributions, including the prescriptions, have modulus at most $`O_\beta(1)+n/B`$ since $`|F|\le1+n/B`$. Increase $B$ so $`1/B<c_0/4`$. With probability at least one half for large $n$, the target left to the reserved set lies in (5), by the second moment bound in these finitely many coordinates and boundedness of $b$.

Use (5) and then the changes on $U,J$ to hit the target exactly. Apart from the fixed sets and the end pieces, only the reserved signs have to be chosen for this completion. The changes on $U$ can identify at most $`2^{|U|}`$ initial choices. The resulting count is at least (2), with a constant also allowed to depend on the fixed bound for $`|b|`$. This proves sufficiency of (3) when the square generates the field.

## When the square loses degree

If $\alpha=\beta^2$ has smaller degree, the extension is quadratic, $`P(X)=P_\alpha(X^2)`$ and $\ln M(\alpha)=H$. We use induction on degree for the version with bounded signed count $b$ and (3). Split $K$ into the two parities and denote by $`S_0,S_1`$ the sums of the corresponding powers of $\alpha$ after removing the factors $1,\beta$ respectively. Let the two sizes be $`m_0,m_1`$.

Condition (3) says that

~~~math
         z=(S_0+\beta S_1)/2\in O,\qquad
         k=(m_0+m_1-b)/2\in\mathbb Z,\qquad
         z\equiv k\pmod{(\beta-1)O}.
~~~

Thus $`z_i=S_i/2\in\mathbb Z[\alpha]`$ by the direct sum decomposition of $O$. Reduction at one identifies the count quotient for either unit with $`\mathbb Z/|P(1)|\mathbb Z`$. The two classes of $`z_i`$ sum to that of $k$. Choose an integer $`k_0`$ in the class of $`z_0`$ within $`|P(1)|`$ of $`m_0/2`$ and put $`k_1=k-k_0`$. Now $`b_i=m_i-2k_i`$ are bounded, sum to $b$ and give (3) for the two shorter lists at $\alpha$. The separation and distance hypotheses on each list follow on taking $B$ sufficiently large. Multiplying the two inductive counts gives (2), since the two lengths sum to $n$. This completes the proof.

## Exact minimum and all small numbers of holes

Let $`A=\mathbb F_2[X]/((X-1)\overline P)`$ and let $u$ be the class of $X$ in $A$. Let $`\ell_n`$ be the least number of distinct elements of $\langle u\rangle$ with sum $1+u+\cdots+u^{n-1}$ in $A$. We have $`\ell_n\le d+1`$ by using the first $d+1$ powers and cancelling equal pairs. The sequence is periodic with period dividing $\tau$.

For all sufficiently large $n$ the minimum number of holes in a balanced return is **exactly** $`\ell_n`$. In fact for some $`c_\beta>0`$ every integer $h$ with

~~~math
              \ell_n\le h\le c_\beta n,\qquad h\equiv n\pmod2
~~~

can occur on a single mask admitting at least $2^{n-h-160Hn-C}$ balanced signings. Necessity of the minimum follows from (1) for any signing, regardless of separation, cancelling repeated residue classes in pairs. Evaluation at one gives $`\ell_n\equiv n\bmod2`$. Pad a shortest sum to $h$ terms with pairs of equal residues. With $t$ the order of $u$, each new position in a required residue class can be placed at distance at least $B$ beyond the last in at most $B+t$ further steps. This fits for $`c_\beta`$ sufficiently small, so (2) applies.

## A finite test using the constant term alone

At an odd prime $p$ let $`n=\lceil\log_2 p\rceil`$ and write

~~~math
 Q_{p,x}(z)=\sum_{j=0}^{\lfloor n/2\rfloor}N_j z^{n-2j},
~~~

where $`N_j`$ counts ordered disjoint pairs of $j$-sets with the same sum of powers of $x$ modulo $p$. Thus $`Q_{p,x}(0)`$ counts balanced signings with no holes. The following are equivalent.

1. Some $c>0$ gives at least $e^{cn}$ distinct binary sums of the first $n$ powers at every sufficiently large prime and every $x$ of order at least $n$.
2. Some $`0<\eta<1`$ gives $`Q_{p,x}(0)\le(2-\eta)^n`$ at every sufficiently large prime of **even bit length** and every $x$ of order greater than $p^{1/3}$.
3. The bound in assertion 2 holds when restricted further to bit lengths $n=j!$ for infinitely many integers $j$, with the same $\eta$ for all of them.

Indeed the first assertion forces a dissociated subset of size $\gg n$ by [binary shattering](../2026-12-21/the-degree-and-measure-forced-by-one-large-sampling-probability.md#the-inverse-estimate). With signs fixed outside it, there is at most one completion, by cancellation of two modulo $p$. This proves the second assertion.

Assertion 2 implies assertion 3. If growth fails, take [units with log measures tending to zero](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs). For each fixed unit **every** $n=j!$ with $j\ge\tau$ is divisible by $\tau$. There are [prime reductions](../2026-12-21/the-degree-and-measure-forced-by-one-large-sampling-probability.md#reductions-with-growing-degree) of order greater than $p^{1/3}$ at every sufficiently large such bit length. Every signing transfers, so

~~~math
                  Q_{p,x}(0)\ge 2^{n-160Hn-C}.
~~~

Thus the maximum of $`Q_{p,x}(0)^{1/n}`$ over these primes and multipliers tends to two along the entire factorial sequence. Indeed its lower limit is at least $2^{1-160H}$ for each fixed unit, and $H$ may be arbitrarily small. This contradicts assertion 3. More generally the least possible number of holes at **every** sufficiently large width for that unit is preserved under reduction at that width. A nonzero signed sum has absolute norm at most $`n^d e^{nH}<p`$ for all sufficiently large $n$, so no additional returns appear.

This replaces the [central coefficient of a transformed square](one-central-coefficient-for-the-real-parts-of-the-roots.md#a-single-integer) by one count of exact complementary pairs. The uniform saving in the second assertion remains open. The dependence of $B,C$ and the starting length on the fixed unit is essential to the order of quantifiers in this proof.
