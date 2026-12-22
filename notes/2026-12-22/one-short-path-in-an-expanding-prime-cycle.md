# One short path in an expanding prime cycle

## The finite graph and the target

Let $p$ have $n$ bits, let $`x\in\mathbb F_p^\times`$ have order at least $n$, and let $q\mid p-1$ be prime with $q\ge p^{10^{-9}}$. Let $B$ be the subgroup of $`q`$th powers in $`\mathbb F_p^\times`$. Require $x\notin B$. Form the **ordinary** binary sums and write

~~~math
  A=\left(\sum_{i=0}^{n-1}\{0,x^i\}\right)\setminus\{0\},\quad M=|A|,
  \qquad
  S=\{\pm j\bmod q:A\cap x^jB\ne\varnothing\}\setminus\{0\}.
~~~

Join two vertices in $\mathbb Z/q\mathbb Z$ if their difference belongs to $S$. This is a simple undirected Cayley graph. Retain just the graphs with

~~~math
        \rho=\max_{1\le l\lt q}
          \frac1{|S|}\left|\sum_{j\in S}e^{2\pi i lj/q}\right|
                           \le M^{-49/100}.                          \tag{1}
~~~

The quantity $\rho$ is the largest absolute eigenvalue of the normalized adjacency operator on the complement of the constants. Each monomial is a binary sum, so the graph has every positive step from $1$ through $n-1$ for large $n$. Put

~~~math
                     L_n=\left\lceil\ln n\,(\ln\ln n)^2\right\rceil.
~~~

**Theorem.** Uniform exponential growth of the ordinary binary sums is equivalent to the following assertion.

> There is a fixed positive integer $k$ such that, at arbitrarily large bit lengths, every retained graph has a path of length at most $k$ from $0$ to $`k(n+L_n)`$.

It even suffices to find **some** vertex at distance at most $k$ in the integer interval

~~~math
                [\,k(n+L_n),\,\lfloor\sqrt q\rfloor\,] .              \tag{2}
~~~

One may omit an $O(n^{-1/2})$ proportion of the primes at each tested bit length. The required path is open. The interval already reached by monomials extends through $k(n-1)$.

The forward implication uses only (1). Under uniform growth $M\ge e^{cn}$ for some $c>0$ at all large lengths. For a fixed $k$ with $49kc/100>\ln2$, we have $`(q-1)\rho^k<1`$. Fourier inversion gives positive $k$-step probability at every vertex.

## What a failure forces

For the converse assume uniform growth fails. Use [the ordinary quotient walk](pointwise-mixing-of-binary-sums-in-prime-quotients.md#a-multiplicative-walk-with-ordinary-binary-steps) with $\epsilon=1/200$. In its notation $X=2^n$, $H\to0$ is the log Mahler measure of the maximizing unit $\alpha$ of degree $`d\le\lfloor\log_2\log_2n\rfloor`$, $V=nH$, and $\ln M=V+O(d\ln n)$. At least $`\gg\pi_n/D`$ of the $n$-bit primes admit a prime $q$ as in (1) of that proof. Here $D\le d!=n^{o(1)}$ is the splitting field degree. This range gives $q\ge X^{1/(200\cdot10^5\cdot16)}>p^{10^{-9}}$. Choose a maximizing reduction $x$ of index at most $\exp(\sqrt{\ln\ln n})$, so $q$ does not divide the index and $x\notin B$.

We retain this many primes while imposing (1) **after removing repeated edges**, and simultaneously the following condition for all integers $1\le k\le(1-2\eta)\ln q/V$, with $\eta=1/10$,

~~~math
 \boxed{\displaystyle
  \mathop{\mathrm{dist}}(0,j)>k\quad
     \left(k(n+L_n)\le j\le q^{1-\eta}e^{-kV}\right).}               \tag{3}
~~~

For each fixed $k$ this interval eventually contains (2) since $V=o(\ln q)$. Thus neither version of the proposed assertion can hold under failure, even with the allowed deletions.

## Passing to simple graphs

Fix $q$ in the indicated range, and sample places as in [the centered moment proof](pointwise-mixing-of-binary-sums-in-prime-quotients.md#the-centered-moment). Work in $F=\mathbb Q(\alpha)$ with the native set $`A_0`$ of nonzero binary readings. It reduces bijectively to $A$. Keep a set $`U\subseteq A_0`$ of representatives modulo ratios that are roots of unity. Since the number of roots of unity in $F$ is at most $2d^2$, we have $`M/(2d^2)\le |U|\le M`$. Torsion is killed by every label $`\chi:\mathbb F_p^\times\to\mathbb F_q`$ since $q>2d^2$.

The [character moment (8)](pointwise-mixing-of-binary-sums-in-prime-quotients.md#the-spectrum-of-the-ordinary-walk) applies with $U$ replacing $`A_0`$. Indeed the tuple upper bound is unchanged, and replacing $M$ by $`|U|`$ in the denominator of the moment costs at most $(2d^2)^s=\exp(o(V))$, where $s=2\lceil2\ln q/(\epsilon V)\rceil$. Thus outside a conditional probability $o(1)$ all nontrivial Fourier coefficients of the uniform projection of $U$ are at most $e^{-(1/2-\epsilon)V}$ in absolute value.

The same place can be required to separate all nontorsion quotients and products of two representatives from label zero. Each has absolute logarithmic height $O(n^3)$ and hence cannot be a $`q`$th power in the splitting field by the height bound in the centered moment proof. By the one-variable label law the probability of label zero is $(1+O(X^{-1/50}))/q$. There are at most $2M^2=q^{o(1)}$ tests. In particular distinct representatives have distinct labels. Two labels are opposite only if the representatives have torsion product, in which case both are units by integrality. The number of such units is at most $\exp(O(d\ln n))$ by [the log-coordinate packing bound](pointwise-mixing-of-binary-sums-in-prime-quotients.md#counting-tuples-with-no-independent-entry).

Therefore passing from the multiset of the labels of $U$ and their negatives to its nonzero support discards at most $\exp(O(d\ln n))$ terms. This changes each normalized Fourier coefficient by at most $\exp(-V+O(d\ln n))$. Rescaling by $\chi(x)^{-1}$ when $\chi(x)\ne0$ gives exactly $S$. Since $\ln M\sim V$ and $1/2-\epsilon>49/100$, this proves (1).

## The missing interval beyond the monomials

For $u\in F^\times$ write $`H_F(u)`$ for its absolute logarithmic height multiplied by $d$. Every $`u\in A_0`$ satisfies

~~~math
                 H_F(u)\le(n-1)H+d\ln n.
~~~

Indeed $u$ is integral and its image at $\sigma$ has modulus at most $`n\max(1,|\sigma\alpha|)^{n-1}`$. The [degree bound](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $H\gg\ln^{-3}(2d)$, so $`d\ln n=o(HL_n)`$. Consequently for $`j\ge k(n+L_n)`$ and any product $w$ of at most $k$ elements of $`A_0`$ or their inverses,

~~~math
                H_F(w)\le k((n-1)H+d\ln n)\lt jH=H_F(\alpha^j).
~~~

In particular $w\alpha^{-j}$ is nontorsion. We need to bound the probability that it has label zero, including for $j$ much larger than $n$. We adjoin one radical to $`K(\mu_q)`$, with radicand in $F$ and $K$ the splitting field of the unit. For $j$ in (3), its absolute logarithmic height is at most $2jH/d\le 2q^{1-\eta}H/d$. A $`q`$th root in the splitting field would have absolute logarithmic height at most $2q^{-\eta}H/d$, contradicting the lower bound $\gg 1/(D\ln^3(2D))$ for nontorsion elements of that field. The nonpower remains a nonpower upon adjoining $`\mu_q`$ by the norm since the degree is prime to $q$.

The splitting calculation in [the label law (4)](quotients-of-the-collision-exponents-at-one-prime.md#the-law-for-several-multiplicative-labels) still gives probability $(1+O(X^{-1/50}))/q$. To check the larger exponents explicitly, write $w\alpha^{-j}=a/b$ with $a,b$ products of at most $k$ binary readings each and with the additional unit power in the numerator. Their positive log sizes at each embedding are $O(kn^2+jH)=O(qn^3)$. In the tower above the splitting field use $T^q-1$ and $T^q-ab^{q-1}$. The final degree is at most $Dq^2$. By the tower formula and the polynomial discriminants, the log absolute discriminant is at most $Dq^2$ times $`O(q^3 n^3)+\ln|\mathop{\mathrm{disc}}K|`$, well below $X^{1/150}$ in (1) of the walk theorem. The reductions of $a,b$ are nonzero throughout. The [uniform prime ideal count](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md) therefore applies.

A path to $j$ with at most $k$ edges requires exactly such a label-zero event for some $w$, by multiplying the step labels in the multiplicative quotient. There are at most $(2M+1)^k$ choices after including a stay at the initial position for padding. Summing the probability over $w$ and all candidate $j$ in (3) gives at most

~~~math
 \frac{2}{q}(2M+1)^k q^{1-\eta} e^{-kV}
                         \le q^{-\eta}\exp(O(kd\ln n))=o(1).
~~~

This remains negligible summed over $k=O(1/H)$ and all the conjugates. All conditions hold independently of the choice of scale of $\chi$ and, when imposed on every conjugate, of the place above $p$. The [prime selection by the second moment of the number of divisors](pointwise-mixing-of-binary-sums-in-prime-quotients.md#retaining-a-large-quotient-at-the-selected-prime) therefore retains $`\gg\pi_n/D`$ primes with all the stated properties. This proves (3) and the equivalence.
