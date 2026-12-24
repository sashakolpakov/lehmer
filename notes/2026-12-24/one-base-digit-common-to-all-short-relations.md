# One base digit common to all short relations

## Which digit must change

Let $\alpha$ be any nontorsion algebraic unit with monic minimal polynomial $P$. Let $g$ be the gcd of the positive exponents occurring in $P$. For a prime $q$ write $`a=v_q(g)`$.

A relation is a sum $`\sum_i c_i\alpha^{e_i}=0`$ with distinct integer exponents and nonzero integer coefficients. Call it minimal if no proper nonempty selection of terms gives zero. Fix integers $2\le k\le L$. Bound the number of terms by $k$ and the sum of the absolute coefficients by $L$.

**Theorem.** Simultaneously for every prime

~~~math
                      q\ge\max(2L,1024 k^3\ln L)
~~~

every such minimal relation satisfies

~~~math
      \boxed{\displaystyle
                 v_q\big(\gcd_{i>1}|e_i-e_1|\big)=v_q(g).}             \tag{1}
~~~

Thus the exponents have identical digits below digit $a$ in base $q$, and digit $a$ is **not** constant. Digit zero is the units digit. In particular the $q$ classes obtained by fixing this single digit each contain no relation at those bounds, even without minimality. One can take the exponent list arbitrarily long.

This gives a width-independent version of the [large-prime part of the exponent gcd](../2026-12-14/reading-the-large-prime-divisors-of-the-exponent-gcd-from-one-subset-collision.md). It also extends the [single prime argument](../2026-12-23/one-prime-power-to-remove-short-relations.md) to arbitrary torsion quotients between distinct conjugates. The new digit can lie above the units digit. The proof below only needs an elementary discriminant estimate and Frobenius descent for the algebraic statement.

## At the same prime and the same length

Let $`p>2^{n-1}`$ be an odd prime and $x$ of order at least $n$ modulo $p$. Write $`S_n(x)`$ for the natural logarithm of the number of binary sums of its first $n$ powers, and put $`s=S_n(x)/n`$. If $\delta$ is the maximum fraction of positions with all binary sums distinct, then $\delta\ln2\le s\le\delta\ln(\mathrm e/\delta)$ by the [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum).

Suppose $s\to0$. For each prime $q$ as in (1) with $q s\le1/2$, there is a **single** digit $a$ giving (1) for the minimal relations on the original $n$ positions modulo $p$. More importantly put $`M=q^a`$ and

~~~math
                         x'=x^{qM}\pmod p .
~~~

Uniformly in this range,

~~~math
 \boxed{\begin{gathered}
    S_n(x')\le(1+o(1))qS_n(x),\qquad
                \mathop{\mathrm{ord}}_p(x')\ge n ,
    \\ F(x')\ne0\pmod p\quad
    \left(0\ne F\in\mathbb Z[X],\quad\deg F\lt n,\quad
           |\mathop{\mathrm{supp}} F|\le k,\quad\|F\|_1\le L\right).
 \end{gathered}}                                                      \tag{2}
~~~

The new list has all $n$ positions, even if $M$ is large. When the original list has even one short relation in the specified range, one can read $a$ from any minimal one. When it has none, digit zero already gives a partition into lists without short relations, though (2) uses the digit from the lift.

For example take any prime between $`s^{-1/2}`$ and $`2s^{-1/2}`$. Then $`S_n(x')/n=O(\sqrt s)`$ and every nonzero relation on that list has coefficient one-norm greater than

~~~math
                c\left(\frac{1}{\sqrt s\ln(1/s)}\right)^{1/3}          \tag{3}
~~~

for a small absolute $c>0$. Take $k=L$ equal to the floor of the displayed quantity. More generally any primes $q\to\infty$ with $qs\to0$ give a vanishing rate and an exclusion through cost $`c(q/\ln q)^{1/3}`$. This applies to every slow input. It does not exclude short relations on the original list across the different digit classes.

## Removing the full degree drops

Write $`P(X)=P_0(X^M)`$ where $`M=q^a`$ and $`P_0`$ is irreducible by irreducibility of $P$. Set $`\theta=\alpha^M`$. Then $`P_0`$ is its minimal polynomial and

~~~math
         [\mathbb Q(\alpha):\mathbb Q(\theta)]=M,\qquad
          \ln M(\theta)=\ln M(\alpha)=H ,
~~~

where $M(\cdot)$ denotes Mahler measure. Indeed each root of $`P_0`$ contributes all its $M$-th roots to $P$. A minimal relation therefore uses just one residue modulo $M$, by independence of $`1,\alpha,\ldots,\alpha^{M-1}`$ over $\mathbb Q(\theta)$.

Put $`K=\mathbb Q(\theta^q)`$ and $e=[\mathbb Q(\theta):K]$. Then $e\lt q$ since equality would give $`P_0(X)=P_1(X^q)`$ for the minimal polynomial $`P_1`$ of $`\theta^q`$, contrary to maximality of $a$. With $u e+v q=1$ put

~~~math
         \beta=\mathrm N_{\mathbb Q(\theta)/K}(\theta)^u(\theta^q)^v .
~~~

This is a unit in $K$ with $`\beta^q=\theta^q`$, because the norm raised to $q$ is $`(\theta^q)^e`$. In particular $`\mathbb Q(\beta)=\mathbb Q(\beta^q)`$. If all exponents of the original relation were congruent modulo $qM$, then after removing its first power we would have a minimal relation $`G(\beta^q)=0`$ with the same terms, where $G$ has least exponent zero. We rule this out next.

## Frobenius descent and the sizes of the powers

Write $D=\deg\beta$, $h=\ln M(\beta)/D$ and $N=\deg G$. Across each gap of length $b$ in $G$ the [partial-sum norm bound](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#gaps-in-a-minimal-relation) gives $bqh\le\ln L$. In fact divide the nonzero sum on the lower side by its last power. At embeddings with $`|\sigma\beta|\ge1`$ its modulus is at most $L$. At the others the negative of the upper side gives the bound $`L|\sigma\beta|^{bq}`$. The absolute norm is at least one. Summing over gaps gives

~~~math
               D\le N,\qquad U:=Nh\le \frac{k\ln L}{q}
                                      \le\frac{1}{1024 k^2}.           \tag{4}
~~~

The monic minimal polynomials of $`\beta^q`$ and $\beta$ are congruent modulo $q$ since both have degree $D$ and the elementary symmetric polynomials commute with Frobenius modulo $q$. Hence $G(\beta)\in q\mathbb Z[\beta]$, while its absolute norm is at most $`(L e^U)^D\lt q^D`$. Thus $G(\beta)=0$.

We supply the angular bound to make explicit why arbitrary **other** power degrees are allowed. For every nontorsion unit $\gamma$ of degree $r$,

~~~math
                        \ln(2r)/r\le108\ln M(\gamma).                   \tag{5}
~~~

Indeed the [three-list Vandermonde proof of (2)](../2026-12-23/one-prime-power-to-remove-short-relations.md#an-angular-estimate-uniform-in-the-power) needs only degree preservation at primes $`3r\lt p_1\lt 6r\lt p_2\lt 12r`$, available by Bertrand's postulate. For any prime $p'>r+1$, the same norm and Bézout argument as above gives a $p'$-th root of $`\gamma^{p'}`$ inside $`\mathbb Q(\gamma^{p'})`$, since the relative degree is at most $r$. This root equals $\gamma$, as otherwise $\mathbb Q(\gamma)$ would contain a primitive $p'$-th root of unity of degree $p'-1>r$. So these powers preserve degree. Explicitly the Vandermonde on the three disjoint lists has modulus at least $`(p_1p_2)^r`$ by Frobenius on the two cross resultants with the original list and integrality of the other resultant and discriminants. The lists are disjoint by their different log measures. Hadamard gives the upper bound $`(3r)^{3r/2}M(\gamma)^{(3r-1)(1+p_1+p_2)}`$, implying (5).

For $`0\lt |j|\le N`$ let $r$ now denote the degree of $`\beta^j`$. The relative norm of $\beta$ down to $`\mathbb Q(\beta^j)`$ is a nontorsion unit of degree at most $r$, since its $j$-th power is $`(\beta^j)^{D/r}`$. Its log measure is at most $Dh$ by grouping conjugates. Hence by (5) and monotonicity for degrees at least two,

~~~math
                         \ln(2r)/r\le108Dh\le108U .
~~~

On a uniform embedding let $`V_j=\sigma(\beta^j)/|\sigma(\beta^j)|`$. The [angular discriminant calculation](../2026-12-23/one-prime-power-to-remove-short-relations.md#an-angular-estimate-uniform-in-the-power) on the $r$ distinct conjugates of $`\beta^j`$, sampled with equal multiplicities, gives

~~~math
       |\mathbb E V_j|\le 2|j|h+
           \sqrt{4|j|h+2(1+\ln r)/r}\le 2U+\sqrt{436U}.
~~~

Here the absolute logarithmic height of $`\beta^j`$ is $`|j|h`$. This argument uses the discriminant only of the minimal polynomial of the actual power.

Choose an exponent $i$ with $`|G_i|`$ maximal, writing $`G_j`$ for the coefficients. At each embedding divide $G(\sigma\beta)=0$ by $`V_i\max(1,|\sigma\beta|)^N`$. Each resulting phase $`V_{j-i}`$ has a radial multiplier between zero and one differing from one by at most $`N|\ln|\sigma\beta||`$, of mean $2U$ for this upper bound. Taking $`V_0=1`$, averaging and dividing by $`|G_i|`$ gives

~~~math
                   1\le k(4U+\sqrt{436U})\lt 1
~~~

by (4). This proves (1).

## Transfer without losing length

Use the [common lift, including (1) and the choice before (5)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) at $x$, taking for $\alpha$ the nontorsion unit called $\beta$ there. Its minimal polynomial divides the stated gcd and is marked at $x$. Thus with $d=\deg\alpha$,

~~~math
      H\le s,\qquad d\ln(1/s)\ll n s^{4/3},
                  \qquad S_n(\alpha)\le(1+o(1))S_n(x).
~~~

For the last claim that proof gives an additive error $O(n\exp(-c'/s))$. These choices are independent of $q,k,L$. In particular $d\ln L=o(n)$ uniformly since $L\le q\le1/(2s)$. Every relation under consideration at $x$ therefore lifts by the bound $\exp(nH+d\ln L)\lt p$ on the absolute norm of a nonzero discrepancy, and minimality persists by reduction. This gives (1) on the original positions.

For (2) use $`\theta=\alpha^M`$ directly. A nonzero $`F(\theta^q)`$ has absolute norm in $\mathbb Q(\theta)$ at most

~~~math
                \exp\big(nqH+(d/M)\ln L\big)
                       \le \exp(n/2+o(n))\lt p .
~~~

So a modular relation at $x'$ would lift to $`\theta^q`$. The algebraic proof excluded every such relation, by taking a minimal subsum if necessary. This includes binomials and gives the order bound.

Finally the $M$ residues in the length-$`qMn`$ list at $\alpha$ add independently over $\mathbb Q(\theta)$. The powers at $`\theta^q`$ form a sublist of one residue, and concatenation bounds the long log count by $qM$ times the original one. Thus

~~~math
            S_n(x')\le S_n(\theta^q)\le
             S_{qMn}(\alpha)/M\le qS_n(\alpha).
~~~

This proves (2) and (3). No comparison with the prime is needed for dense words at length $qMn$.
