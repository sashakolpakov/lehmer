# Recovering the unit from short balanced relations

Even after arbitrary erasures leaving any fixed fraction above one half of the powers, equalities of very small subset sums recover the same irreducible polynomial. The threshold one half is sharp. At exactly half the positions there can be a second irreducible factor.

## The finite operation and the theorem

Suppose uniform exponential growth fails. Use the [selected multipliers in their original primes](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). Write $n=2^j$ for the bit length of $p$, $x$ for the selected multiplier and $M$ for the natural log of the number of ordinary binary sums on the full list. Write $H=M/n\to0$. Let $P$ denote the minimal polynomial of the [lifting unit](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) $\beta$ reducing to $x$. Its log measure is $(1+o(1))H$, and every binary equality lifts.

Fix $\eta>0$. Keep a set $I\subseteq[0,n)\cap\mathbb Z$. Form the monic gcd over $\mathbb Q$ of all nonzero polynomials

~~~math
      \sum_{i\in A}T^i-\sum_{i\in B}T^i,\qquad
      A,B\subseteq I,\qquad |A|=|B|\le\eta M,\qquad
          \sum_{i\in A}x^i=\sum_{i\in B}x^i\pmod p .                 \tag{1}
~~~

Remove powers of $T$ and all cyclotomic factors. Denote the result by $G_I$, retaining multiplicities. This operation uses only the prime, the multiplier and the binary count.

**Theorem.** Uniformly for $|I|\ge\delta n$ with fixed $\delta>0$, the list (1) is nonempty eventually, $P\mid G_I$ and

~~~math
   \boxed{\displaystyle
        |I|\ln M(G_I)\le (1+o(1))M,\qquad
        \Omega(G_I)\le(1+o(1))\frac n{|I|}.}                       \tag{2}
~~~

Here $M(G_I)$ denotes Mahler measure, and $\Omega$ counts irreducible factors with multiplicity over $\mathbb Q$. In particular for every fixed $\epsilon>0$,

~~~math
        \boxed{\quad |I|\ge(1/2+\epsilon)n
                          \quad\Longrightarrow\quad G_I=P .\quad}    \tag{3}
~~~

On the set of even positions $G_I$ is exactly the monic associate of $P(T)P(-T)$. The two factors are distinct.

More generally one may assign auxiliary labels to the subsets used in (1), imposing equality of the labels as one further condition. For at most $\exp(\sigma M+o(M))$ labels with fixed $\sigma\ge0$, both right sides of (2) acquire the factor $1+\sigma$. In particular (3) is unchanged when the log number of labels is $o(M)$.

## A lower bound for every possible factor

At these particular widths **all** nontorsion units $\gamma$ of degree at most $n$ satisfy

~~~math
                  \ln M(\gamma)\ge(1-o(1))H.                         \tag{4}
~~~

The larger degree range matters here. The gcd in (1) need not have the small degree known for the full minimum.

Indeed let $s_i$ be the least native binary log count per site at width $2^i$, and $d_i=s_i-s_{i+1}$. The [selection (4)](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#a-relative-upper-cutoff-on-a-substantial-decrease) uses $j=i+1$ with $d_i\ll s_i/i$ and $d_{i+t}\le t d_i$ for **every** integer $t\ge1$. Also $s_j\sim H$ and $H\gg(\ln j/j)^3$. Take $l=\lceil 7\log_2 j\rceil$. By summation,

~~~math
       s_{j+l}\ge s_j-O(l^2s_j/j)=(1-o(1))H .
~~~

At width $N=2^{j+l}$ the log count at $\gamma$ is at least $N s_{j+l}$ and at most $N\ln M(\gamma)+n\ln(6(N+1))$ by the [embedding count](sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). The second term divided by $N$ is $O(j^{-6})=o(H)$. This proves (4).

## The entropy available to the common roots

Let $m=|I|$. For $k=\lfloor\eta M/2\rfloor$, the number of $k$-subsets has log at least $k\ln(m/k)$, whose ratio to $M$ tends to infinity. There are only $\exp((1+\sigma)M+o(M))$ pairs of field readings and labels. This proves nonemptiness. By exact lifting $P$ divides every difference. The first and last nonzero coefficients of a difference are signs, so after removing powers of $T$ every monic irreducible factor is integral with constant term $\pm1$. Hence all the factors left in $G_I$ are nontorsion unit polynomials.

Take independent Bernoulli digits on $I$ of mean $p_0=cH$ for fixed $0<c<\eta/2$ and put $W=\sum_{i\in I}B_iT^i$. On the event of weight at most $\eta M$ the reading modulo $G_I$ is determined by the field reading, the weight and the label. The complementary probability is at most $\exp(-c_\eta M)$ by the binomial bound. On that event use the whole binary word. As $\ln n=o(M)$,

~~~math
               \mathsf H(W\bmod G_I)\le(1+\sigma)M+o(M).            \tag{5}
~~~

This holds also for any projection of the reading, including any submultiset of roots with the indicated multiplicities.

Let $S$ be the multiset of roots of $G_I$ of modulus less than one. The sum $g$ of $-\ln|z|$ over $S$ equals $\ln M(G_I)$ since the constant term has absolute value one. First the largest individual summand tends to zero. Otherwise at a root with modulus at most $e^{-a}$ for fixed $a>0$, take a residue class modulo an integer $b$ with $e^{-ab}<1/2$, chosen to contain at least $m/b$ of the positions. The binary words on that class have distinct readings by the geometric tail bound at the first disagreement. Condition on all other bits. The resulting lower bound $(m/b)p_0\ln(1/p_0)$ contradicts (5).

The [entropy lower bounds for a multiset](sparse-entropy-for-a-finite-list-of-contracting-roots.md#statement) hold per available site on $I$. Indeed for fixed roots and digit law, the entropy of the sum on a set is translation invariant and submodular. Each added independent digit contributes its mutual information with the total, which can only decrease under further independent addition. Intersect all translates of $I$ with an interval of length $N$. Each position is covered $m$ times, so summing the entropies of the intersections gives at least $m$ times the interval entropy by the chain rule for increments. The sum is bounded above by $(N+n)$ times the entropy on $I$. Send $N$ to infinity at fixed roots.

If $g/H$ were unbounded, pass to a subsequence with $g/H\to\infty$. Select roots, in conjugate pairs where needed, until their total $g'$ first reaches $\min(g,\sqrt H)$. Then $g'\to0$ by the individual bound, while $g'/H\to\infty$. Equation (2) of the multiset theorem says that the entropy divided by $m p_0$ tends to infinity, contradicting (5). Thus $g=O(H)$. Also $g\ge(1-o(1))H$ by $P\mid G_I$. We may apply (1) of that theorem to all of $S$, since $p_0/g$ stays in a compact subinterval of $(0,\infty)$. This gives

~~~math
               (1-o(1))m g\le(1+\sigma)M+o(M).
~~~

Each factor contributes at least $(1-o(1))H$ by (4). This proves the assertions for arbitrary $I$ and auxiliary labels. The argument applies to any sequence of choices, giving the stated uniformity.


## The boundary and a consequence for second readings

For the even positions each difference in (1) is unchanged under $T\mapsto-T$. It is divisible by both $P(T)$ and $P(-T)$. The factors are distinct up to sign because [squaring preserves the degree](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions) of the selected lifting unit. Equation (2) with $\sigma=0$ allows at most two factors for all sufficiently late inputs. This proves the boundary assertion.

At full width take a second reading of the sparse words at any other nontorsion algebraic unit of degree at most $n$ with minimal polynomial different from $P$. The log number of values of the second reading **in some single fiber of the first reading and the weight** is at least $(1-o(1))M$. Otherwise one could use the index of the second value within each such fiber as an auxiliary label with $\sigma<1$ along a subsequence. Every surviving difference would then have both factors, contradicting (2). The same conclusion holds for the derivative $W'(\beta)$, since in this case the extra information forces divisibility by $P^2$.

In the original field one may, for example, use $W(-x)$ as the second reading. Indeed equality lifts at $-\beta$ by applying the binary lift at $\beta$ to the signed difference with alternating signs, and $P(-T)$ is distinct from $P(T)$. Thus a first sparse sum together with its exact weight can admit $\exp((1-o(1))M)$ different alternating sums. The upper bound $e^M$ follows by complementing the bits on odd positions in unrestricted binary words.

These are consequences of a hypothetical failure of growth. Proving that a required fiber or a required short relation cannot occur would give a route to a contradiction.

## Recovery on arbitrarily thin periodic sets

The threshold in (3) allows completely arbitrary erasures. More is possible with prescribed progressions. Fix an integer $q\ge1$ and denote the minimal polynomial of $\beta^q$ by $P_q$. A class modulo $q$ always means its part in $[0,n)$.

**One progression.** If $I$ is contained in one class modulo $q$ and includes at least a fraction $q/(q+1)+\epsilon$ of that class for a fixed $\epsilon>0$, then eventually

~~~math
                        G_I(T)=P_q(T^q).                              \tag{6}
~~~

Indeed write a difference as $T^a D(T^q)$, $0\le a<q$. Its lifting forces $P_q\mid D$. The substitution $P_q(T^q)$ has only nonzero nontorsion roots and log measure $q\ln M(\beta)=(q+o(1))H$ by degree preservation. Any additional factor would contribute at least $(1-o(1))H$ by (4). This is impossible by (2) since $|I|/n$ stays strictly above $1/(q+1)$. This proves (6). It also holds with $\exp(o(M))$ auxiliary labels.

**Coprime steps.** Suppose $I$ contains such a partial progression for each of two fixed coprime integers $q,r$. Then $G_I=P$. To see this, restrict the relations to each progression separately. By (6) the gcd divides both $P_q(T^q)$ and $P_r(T^r)$. Their roots are simple. Any common root $w$ satisfies $w^q=\beta_i^q$ and $w^r=\beta_j^r$ for conjugates $\beta_i,\beta_j$ of $\beta$. Degree preservation at $qr$ implies $\beta_i=\beta_j$ by raising both equalities to the common power. Coprimality now gives $w=\beta_i$. Thus the two polynomials have gcd $P$. Taking $q$ and $q+1$ large but fixed makes the density of the union arbitrarily small.

**Several classes of one modulus.** There is also an exact rule for fixed periodic sets. Take a nonempty set $`R\subseteq\{0,\ldots,q-1\}`$, choose $a\in R$, and put

~~~math
                  g=\gcd(q,\{b-a:b\in R\}).
~~~

Suppose $I$ lies in those classes, contains a fraction at least $q/(q+1)+\epsilon$ of class $a$, and the two retained fractions in classes $a,b$ sum to at least $1+\epsilon$ for each $`b\in R\setminus\{a\}`$. Then

~~~math
                            G_I(T)=P_g(T^g).                          \tag{7}
~~~

The divisibility by the right side follows from containment in one class modulo $g$. For the reverse, (6) on class $a$ forces every root of $G_I$ to have the form $\zeta\beta_i$ with $\zeta^q=1$, without multiplicity. If $\zeta^{b-a}\ne1$, restrict to classes $a,b$. The two readings at $\beta_i$ and $\zeta\beta_i$ separately determine the two class sums at $\beta_i$ by an invertible two-by-two matrix. Both readings are determined by the field sum and the weight on sparse words, since each difference in (1) vanishes there. With auxiliary labels include the label as before.

Use independent digits of mean $cH$ as in (5), supported on those two retained classes. Their class sums are independent. Each has entropy at least $(1-o(1))qH$ per retained site by the arbitrary-set argument above applied to $\beta_i^q$ of log measure asymptotic to $qH$. Together this is at least $(1+\epsilon-o(1))M$, contradicting the budget $M+o(M)$ of (5). Thus $\zeta^{b-a}=1$ for every $b$, giving $\zeta^g=1$ and proving (7). In particular two complete consecutive residue classes recover $P$ at every fixed modulus $q\ge2$.
