# The exact Abel derivative and an integer count at equal sizes

There is a sharp extremal problem for the entropy gained by adding the sets of binary readings one at a time. A single derivative of a polynomial suffices. The reverse implication uses the fact that **every fixed number of sets from 68 onward** would realize the extremal distribution to arbitrary accuracy if uniform growth failed. The number of sets is fixed before any accuracy requirement.

One can avoid both entropy and differentiation in the question left open. The last section gives the resulting integer inequality.

## The finite experiment

Take an odd prime $p$ of bit length $n=\lceil\log_2 p\rceil$. For each multiplier $y$ of order at least $n$ write

~~~math
              B(y)=\left\{\sum_{j=0}^{n-1} e_j y^j:
                                   e_j\in\{0,1\}\right\}\subseteq\mathbb F_p .
~~~

Uniform growth means $|B(y)|\ge p^\delta$ for some absolute $\delta>0$ at every sufficiently large prime and every eligible multiplier. Let $Y$ be any nonempty set of eligible multipliers. Take independent $X_y$ uniform on the **distinct elements** of $B(y)$. Write $\mathsf H$ for Shannon entropy with natural logarithms. Average over a uniformly random ordering $y_1,\ldots,y_m$ of $Y$, computing the entropy at each fixed ordering before averaging.

~~~math
 \begin{aligned}
     h_j&=\frac1{\ln p}\mathbb E_{\rm order}
                       \mathsf H\left(\sum_{i=1}^j X_{y_i}\right),
                 && h_0=0,\quad 1\le j\le m,
     \\ a_j&=h_j-h_{j-1}, && A(z)=\sum_{j=1}^m a_j z^j,
     \\ D_t&=t A'(1-t), &&0\lt t<1 .
 \end{aligned}
~~~

We will also use families satisfying both of the following restrictions.

1. The maps from binary words to residues have **the same equality relation** for every $y\in Y$. That is, any two words agree at one multiplier precisely when they agree at all the others.
2. No two different members satisfy $y^a=z^b$ with $1\le |a|,|b|\le n^6$.

Neither restriction is needed for the upper bound.

## One Abel derivative

Set

~~~math
    w_j=tj(1-t)^{j-1},\qquad U_l(t)=\frac1l\sum_{j=1}^l w_j
        =\frac{1-(1+lt)(1-t)^l}{lt},\qquad U(t)=\max_{l\ge1}U_l(t).
~~~

**Theorem.** At every prime, $D_t\le U(t)$. For $t=1/k$ and every fixed integer $k\ge68$, let $m_k$ be the unique maximizing length. If uniform growth fails, then for every $\epsilon>0$, a positive proportion of primes in every sufficiently large bit length admit a family with both restrictions, of size exactly $m_k$, satisfying

~~~math
                              D_{1/k}>U(1/k)-\epsilon .                \tag{1}
~~~

If uniform growth holds then there exists an absolute $\epsilon>0$ such that for every sufficiently large $k$ and every sufficiently large prime, **all** families satisfy $D_{1/k}\le U(1/k)-\epsilon$.

Consequently it suffices to improve the upper bound by **any** positive amount depending on $k$ for arbitrarily large integers $k$, on a set of primes of density one. The weaker test with just the restricted families of size $m_k$ suffices as well.

### The Abelian bound and its converse

The entropy gain on adding $X_y$ to a previous independent sum $S$ equals the mutual information between $X_y$ and $X_y+S$, since conditioning on $X_y$ leaves the entropy of $S$. Adding another independent variable to $S$ can only decrease this information by data processing. Averaging over a random ordering, compare the gain of the variable in position $j+1$ with its gain before position $j$ is included. The latter has expectation $a_j\ln p$ by exchangeability. Thus $a_1\ge\cdots\ge a_m\ge0$ and $\sum a_j\le1$.

Extend $a_j$ by zero for $j>m$. Put $b_l=l(a_l-a_{l+1})$ for $l\ge1$ and $b_0=1-h_m$. These are probabilities, and with $U_0=0$,

~~~math
       a_j=\sum_{l\ge j}\frac{b_l}l,\qquad
       D_t=\sum_{l\ge0} b_l U_l(t).                                  \tag{2}
~~~

This proves the upper bound. For $t=1/k$ with $k\ge3$, the weights increase through $k-1$, tie at $k$, and then decrease strictly. Thus the averages increase through $k$ and start to decrease as soon as the next term is below the running average. A tie of successive averages would give

~~~math
       l(l+1)z^l-\sum_{j=1}^l jz^{j-1}=0,\qquad z=(k-1)/k .
~~~

This is impossible by the rational root test since the constant coefficient is $-1$. Thus $m_k\ge k$ exists and is unique, and the formula determines it by a finite calculation.

The Tauberian conclusion at fixed $k$ has a quantitative form. Write $q=m_k$, $\Delta_k=U(1/k)-\max_{l\ne q} U_l(1/k)>0$, counting $l=0$ as well. By (2),

~~~math
       |1-h_m|+\sum_{j\ge1}\left|a_j-\frac{\mathbf 1_{j\le q}}q\right|
                    \le \frac{2(U(1/k)-D_{1/k})}{\Delta_k}.           \tag{3}
~~~

Indeed the left side is at most $2(1-b_q)$ by the mixture representation. In particular a single derivative approaching its maximum recovers the whole list of entropy gains in absolute sum.

If uniform growth holds, $a_1\ge\delta$. Put $J=\lceil2/\delta\rceil$. Since $a_1=\sum_{l\ge1} b_l/l$, the mass on $1\le l\le J$ is at least $\delta/2$. On this range $U_l(1/k)\le J/k$, whereas $U(1/k)\ge U_k(1/k)\to1-2/e>0$. This proves the asserted uniform deficit.

## Attainment at every fixed size from 68 onward

Suppose uniform growth fails. For **each fixed** $m\ge68$ and each $\epsilon>0$ we will obtain families with both restrictions such that, writing $B$ for the common cardinality and $P$ for the collision probability of the full sum,

~~~math
           \left|\frac{\ln B}{\ln p}-\frac1m\right|<\epsilon,\qquad
                    -\frac{\ln P}{\ln p}>1-\epsilon .                \tag{4}
~~~

In particular $h_m\ge1-\epsilon$ by Jensen's inequality for entropy, while $a_j\le a_1=(\ln B)/\ln p$. The sum of positive deviations from $1/m$ is at most $m\epsilon$ and the total shortfall at most $(m+1)\epsilon$. Taking $m=m_k$ and decreasing the tolerance proves (1).

### Choice of conjugates

The [all-prime lower bound](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) implies the existence of nontorsion units $\gamma$ of arbitrarily small positive log measure $H_0$. We may assume that no two distinct conjugates have a root of unity as quotient by choosing the least degree below a given positive measure threshold in logarithmic units. Indeed taking the [product of one class modulo roots of unity](short-multiplicative-relations-and-injective-binary-readings-between-minimizers.md#orbit-counting-and-small-dimensional-subsets) would otherwise decrease degree and preserve log measure. The degrees $d$ go to infinity by coefficient finiteness.

Put

~~~math
        v=\left\lfloor\frac{\ln 2}{m H_0}\right\rfloor,\quad
        \alpha=\gamma^v,\quad H=\ln M(\alpha)=vH_0 .
~~~

Taking $H_0$ small makes $v\ge1$. The degree stays $d$ and $H\to(\ln2)/m$ from below or at equality. Choose $m$ conjugates $\alpha_i$ with no two multiplicatively dependent. This is possible when $d\ge2m$. Indeed a dependence between two numbers of equal positive height forces equal absolute exponents. Distinct conjugates cannot have torsion quotient and each one has at most one partner with torsion product.

The [dimension independent binary support bound](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) applies since
$(\ln2)/68<\tfrac12\ln(49/48)$. For $B_n(\alpha_i)$ the set of length-$`n`$ binary readings in characteristic zero, we have the same cardinality $B$ for each conjugate, with

~~~math
             nH\le \ln B\le nH+d\ln(10n).                            \tag{5}
~~~

The upper bound follows by packing in the embedding box as in [the fiber estimate](additive-separation-of-small-binary-readings-at-one-prime.md#the-size-of-a-fiber), using the whole field for the subspace.

### Passing to one prime

Use independent uniform choices on the distinct algebraic readings. By [the dimension estimate and fiber packing](additive-separation-of-small-binary-readings-at-one-prime.md#how-many-additive-dependencies-can-the-fields-have), their sum has collision probability at most

~~~math
      B^{-m}\exp\left(C_m\ln^{36}(3d)
                       \left(\ln(3n)+\frac{nH}d\right)\right).        \tag{6}
~~~

Indeed the argument of (6) in that note uses only pairwise independence and $\sum_i H_i=O(1)$. In particular we use the factor $\ln^{36}(3d)/d$ itself. At fixed $m$ the rate $H$ need not tend to zero.

Fix the chosen numbers before taking $n$ large. A positive proportion of primes of each sufficiently large bit length split completely in their common normal closure. For example use the [prime ideal theorem in this fixed field](a-positive-proportion-of-root-degrees-in-the-same-prime-field.md#a-common-set-of-primes), discarding ramified primes and prime ideals of residue degree greater than one. At these primes reduce all numbers at the same prime above $p$. The individual binary partitions are preserved since a nonzero difference has log absolute norm at most $nH+d\ln n<\ln p$. The partitions coincide by conjugacy. For all sufficiently large $n$ we can also exclude any failure of the order condition or the short power test at a cost of only polynomially many primes in $n$. Indeed use the nonzero norms of $\alpha_i^a-1$ for $1\le a<n$ and of $\alpha_i^a-\alpha_j^b$ for the tested pairs and exponents. The degrees are fixed, and the logs of the absolute norms are polynomially bounded in $n$ including negative exponents since we have units.

Finally the [average over norm divisors](additive-separation-of-small-binary-readings-at-one-prime.md#one-exceptional-set-before-choosing-the-family) shows that the extra collision probability after reduction is at most $2^{-n}e^{\sqrt n}$ outside $o(2^n/n)$ primes. In fact here each fixed nonzero difference of the two sums has only $O_{\alpha,m}(1)$ prime divisors of its norm in this bit length, by the fixed degree and linear log norm bound. Average and apply Markov's inequality.

Take $d$ large with $H$ close enough to $(\ln2)/m$, then $n$ sufficiently large depending on the numbers chosen. Equations (5) and (6) and this last error prove (4), with a positive proportion allowed to depend on $m,\epsilon$.

## The remaining integer inequality

Keep both restrictions, and use $m$ distinct multipliers. Write $B=|B(y_i)|$ and let $C$ count ordered pairs of tuples of **residues** satisfying

~~~math
     x_i,x_i'\in B(y_i),\qquad
                        \sum_{i=1}^m x_i=\sum_{i=1}^m x_i' .
~~~

Only distinct readings within a single set are used to form the Cartesian product. All pairs of tuples, including identical tuples, contribute when the sums agree.

**Open question.** For arbitrarily large fixed integers $m$, is there an $\eta_m>0$ such that on a density-one set of primes all these families satisfy

~~~math
                  \boxed{\displaystyle p C^2\ge p^{\eta_m} B^{3m}\ ?} \tag{7}
~~~

The elementary lower bound is $p C^2\ge B^{3m}$ since $C\ge B^m$ by the diagonal and $C\ge B^{2m}/p$ by Cauchy–Schwarz. Their product yields the stated bound. The left side divided by $B^{3m}$ is at least both $B^m/p$ and $p/B^m$, so only sizes near $p^{1/m}$ are at issue.

Uniform growth implies (7) for all sufficiently large $m$ by $B\ge p^\delta$. Conversely, under failure, at **each** fixed $m\ge68$, (4) gives

~~~math
              \frac{p C^2}{B^{3m}}=p B^m P^2
                        \le p^{(m+2)\epsilon}
~~~

at a positive proportion of primes for every $\epsilon>0$. Thus even improvements tending arbitrarily fast to zero with $m$ suffice, provided each one saves a fixed positive power of $p$ at its chosen $m$. Such a saving has yet to be proved.
