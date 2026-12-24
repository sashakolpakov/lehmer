# The total degree lost to nonfull prime collisions

Let $`F=\prod_i P_i^{a_i}`$ be a nonempty product of distinct monic irreducible polynomials of nontorsion algebraic units with positive multiplicities. Write

~~~math
 d_i=\deg P_i,\qquad f=\sum_i a_i d_i,\qquad
 H_i=\ln M(P_i),\qquad R=\frac{\sum_i H_i}{h_f},
~~~

where $`h_f`$ is the least positive log Mahler measure of an algebraic unit of degree at most $f$. This minimum exists by finiteness at bounded degree and measure. In $R$ we count each factor just once.

Take any nonempty set $\mathcal P$ of primes in $[Q,2Q]$ with $Q>2$. For a root $\alpha$ of $`P_i`$ put $`e_i(q)=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]`$. Call $`P_i`$ full at $q$ if $`e_i(q)=q`$, equivalently if $`P_i`$ is a polynomial in $T^q$. Let $F^{(q)}$ retain precisely the nonfull factors of $F$, with their multiplicities.

## The loss at all primes together

Let $`U_q`$ be the first [powered layer](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) of $F^{(q)}$. At $y$ it has the largest multiplicity of a root $x$ of $F^{(q)}$ with $x^q=y$, using zero for an empty fiber. Put

~~~math
     l_q=\deg F^{(q)}-\deg U_q .
~~~

Let $`c_q`$ be the smallest degree one must delete from $F^{(q)}$, deleting whole irreducibles with all their copies, so that distinct remaining roots have distinct $`q`$th powers. Then

~~~math
       \boxed{\displaystyle
         \sum_{q\in\mathcal P}l_q\le f\ln R,\qquad
         l_q\le c_q\le 2l_q .}                                       \tag{1}
~~~

This measures the lost degree directly. The [earlier graph estimate (2)](many-distinct-factors-in-a-short-common-collision.md#the-primes-with-collisions-outside-full-substitutions) counts primes with even one collision.

### The nonfull primes of a root

Partition the factors by the set $J\subseteq\mathcal P$ of primes where they are nonfull. At $q\in\mathcal P$, two roots $x,y$ of $F^{(q)}$ with $x^q=y^q$ belong to the same part. Indeed, if distinct, their ratio is a primitive $`q`$th root of unity. For $p\ne q$ in $\mathcal P$ the field $\mathbb Q(x^p,y^p)$ is obtained from either individual field by adjoining that root of unity. The extension degrees divide $q-1$, prime to $p$ by size and parity. If $x$ has degree $p$ over $\mathbb Q(x^p)$ it still has degree $p$ over the compositum. Adjoining $y$ gives the same extension, so fullness at $p$ agrees in both directions.

Fix one part and put $`b=\prod_{q\in J}q`$. For a root $x$ in this part put $E=\mathbb Q(x^b)$ and $e=[\mathbb Q(x):E]$. We have

~~~math
                   e\mid\varphi(b),\qquad e\le H_i/h_f               \tag{2}
~~~

when $x$ belongs to $`P_i`$. In fact the splitting field of $T^b-x^b$ over $E$ is $`E(\mu_b,x)`$. The subgroup fixing $`E(\mu_b)`$ embeds in the cyclic group $`\mu_b`$ via $\sigma\mapsto\sigma(x)/x$. If nontrivial, it contains a rotation of order $q$ for some $q\in J$. This gives $q$ distinct conjugates over $\mathbb Q(x^q)$, contrary to nonfullness. Thus $`\mathbb Q(x)\subseteq E(\mu_b)`$, proving the divisibility. Since $(b,\varphi(b))=1$ by the same size and parity argument, the identity

~~~math
             N_{\mathbb Q(x)/E}(x)^b=(x^b)^e
~~~

and Bézout give a $`b`$th root of $x^b$ in $E$. It generates $E$ and is a unit with the same absolute logarithmic height as $x$. Its log measure is therefore $`H_i/e`$. This proves (2), also when $b=1$. Each fiber over a given $x^b$ in this part has at most $`\sum_i H_i/h_f=R`$ distinct roots, by summing (2) over the factors.

### Conditional entropy in the torsion coordinates

In a part of total degree $m$ choose a root $X$ with probability proportional to its multiplicity. Given $X^b$, choose a reference root in the fiber. The ratio to that reference has one coordinate $`Z_p`$ in $`\mu_p`$ for each $p\in J$. Given $X^b$, knowing $X^q$ is equivalent to knowing all coordinates except $`Z_q`$. Thus with entropy in nats,

~~~math
 \begin{aligned}
  \sum_{q\in J}\mathsf H(X\mid X^q)
     &=\sum_{q\in J}\mathsf H(Z_q\mid X^b,(Z_p)_{p\in J\setminus\{q\}})
     \\ &\le \mathsf H(X\mid X^b)\le\ln R .
 \end{aligned}
~~~

The first inequality uses the chain rule in any ordering and conditioning on all other coordinates. In each fiber of $X^q$, with largest conditional mass $u$, the conditional entropy is at least $-\ln u\ge1-u$. Multiplying by $m$ and averaging gives at least the degree lost in that part at $q$. The parts do not collide at their nonfull primes. Summing proves the first bound of (1).

For the second, fix a conjugacy class of powered roots. Over each point of it the total multiplicity is $`s=\sum_i e_i(q)a_i`$, summing over factors mapping to that class. The first layer retains $`a=\max_i a_i`$. To obtain injectivity by entire factors retain a largest multiplicity $a'$ among those with $`e_i(q)=1`$, using zero if there are none. If $`a'\lt a`$ then $s\ge2a$, so in all cases $s-a\le s-a'\le2(s-a)$. This proves (1).

### An alternative bound from abelian subfields

Assume each $`H_i\le1`$ and write

~~~math
      \psi(u)=\left(\frac{\ln\ln(5u)}{\ln(2u)}\right)^3 .
~~~

For an absolute constant $C$ we also have

~~~math
 \boxed{\displaystyle
       \sum_{q\in\mathcal P}c_q
          \le B:=\sum_i a_i d_i
                     \frac{\ln(C H_i/\psi(d_i))}{\ln(Q-1)} .}          \tag{1a}
~~~

For a root $x$ of $`P_i`$ let $`K_i=\mathbb Q(x)`$. At each prime $q$ delete from $F^{(q)}$ the factors with $`\mu_q\subseteq K_i`$. For a remaining root, $`e_i(q)`$ is prime to $q$ by nonfullness. The norm argument of (2) gives a $`q`$th root of $x^q$ in $\mathbb Q(x^q)$. It must equal $x$, since otherwise their ratio generates $`\mu_q`$ in $`K_i`$. Hence $`K_i=\mathbb Q(x^q)`$. If two remaining roots have the same $`q`$th power, each generates the field of that power. Distinct roots would again give a primitive $`q`$th root of unity in that field.

For fixed $i$ the compositum of the cyclotomic fields for the deleted primes is abelian of degree equal to the product of their $q-1$, by the degree formula for a squarefree conductor. The [abelian subfield estimate, Theorem 1 (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) bounds that product by $`C H_i/\psi(d_i)`$. Taking logarithms and charging the degree with multiplicity proves (1a).

## Separating distinct prime powers

Write $`N=|\mathcal P|`$. For any integer $1\le k\le N$ there is a subset $\mathcal S\subseteq\mathcal P$ of size $k$ and, for each $q\in\mathcal S$, a product $`W_q`$ of whole factors of $F^{(q)}$ such that powering by $q$ is injective on its distinct roots. The polynomials $`V_q`$ on these powered roots, keeping the multiplicities, are pairwise coprime. We can achieve

~~~math
 \boxed{\displaystyle
    \sum_{q\in\mathcal S}(\deg F^{(q)}-\deg W_q)
          \le k f\,\frac{\ln R}{N}\left(2+\frac{k-1}{\ln Q}\right).}   \tag{3}
~~~

For each $i$ let $`D_i`$ consist of the primes $p\in\mathcal P$ for which a root $x$ of $`P_i`$ has a $`p`$th root in $\mathbb Q(x)$. This property is invariant under conjugacy. For $`a=\prod_{p\in D_i}p`$, Bézout applied to the exponents $a/p$ gives an $`a`$th root of $x$ in $\mathbb Q(x)$ when $a>1$. This unit generates the field and has log measure $`H_i/a`$, so $`|D_i|\le\ln R/\ln Q`$.

Choose $\mathcal S$ uniformly among the $k$-subsets. At a selected $q$, delete degree $`c_q`$ for injectivity, then delete every remaining factor with $`D_i\cap(\mathcal S\setminus\{q\})\ne\varnothing`$. If $x^q=y^p$ for two remaining roots at distinct selected primes, degree preservation gives

~~~math
             \mathbb Q(x)=\mathbb Q(x^q)=\mathbb Q(y^p)=\mathbb Q(y).
~~~

Since $(p,q)=1$, the equation makes $x$ a $`p`$th power in this field, a contradiction. The expected first deletion costs at most $2kf\ln R/N$ by (1). For any selected set the second deletion costs at most $`(k-1)\sum_{p\in\mathcal S}\sum_{i:p\in D_i}a_i d_i`$, whose expectation is at most $k(k-1)f\ln R/(N\ln Q)$. This proves (3).

When (1a) applies one may replace the first contribution $2kf\ln R/N$ in (3) by $k\min(2f\ln R,B)/N$, by the same averaging.

If coprimality to $F$ itself is also needed, delete each remaining factor whose powered image is a factor of $F$. The additional degree lost in total is at most

~~~math
           \boxed{\displaystyle
                    \sqrt{f k\sum_i a_i^2d_i}.}                       \tag{4}
~~~

Indeed all these images are distinct irreducibles, of the same degrees as their sources. Thus the sum of the deleted degrees without multiplicities is at most $f$. The sum weighted by squared multiplicities is at most $`k\sum_i a_i^2d_i`$. Apply Cauchy–Schwarz.

For example, if $\ln R=O(\ln Q)$ and $\mathcal P$ contains all primes of the interval, for every fixed $\epsilon>0$ one can choose $`k\gg_\epsilon N`$ so that (3) costs at most $\epsilon kf$ for large $Q$, with the constant also depending on the bound for $\ln R/\ln Q$. Here $N\asymp Q/\ln Q$ by the prime number theorem. The extra loss (4) is $o(kf)$ provided $`\sum_i a_i^2d_i=o(kf)`$. These estimates concern the nonfull factors only. They do not bound the total degree in full substitutions.
