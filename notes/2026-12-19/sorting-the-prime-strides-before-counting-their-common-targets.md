# Sorting the prime strides before counting their common targets

At a small binary count we obtain a polynomial with no cyclotomic factor, of controlled shift volume, whose **entire degree** has the fourth-root bound. The dependence on the lower measure cutoff remains only in the range of applicability.

Use the [two readings and notation of the interior layer construction](removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md#statement). Thus $x$ is either a nontorsion algebraic unit or an element of order at least $N$ in $\mathbb F_p^\times$ with $p$ odd and $N\le\lceil\log_2p\rceil$. Write $S_b(N)$ for the logarithm of the number of sums on $1,x,\ldots,x^{N-1}$ with digits in $`\{0,\ldots,b-1\}`$. Put

~~~math
        S=S_2(N),\quad R=N/S,\quad L=\ln R,\qquad
        T=10+\ln^+(1/H_N^*),
~~~

where $`H_N^*`$ is the least positive log Mahler measure among algebraic units of degree at most $N$. Write $T_A(k)$ for the Euclidean volume of the first $k$ coefficient shifts of a polynomial $A$.

**Theorem.** Suppose $R$ sufficiently large and

~~~math
                             R^{2/3}\ge C T                             \tag{1}
~~~

with $C$ a sufficiently large absolute constant. There exists a monic integer polynomial $A$ of unit constant term with no root of unity, vanishing at $x$ in the given reading, such that

~~~math
           \boxed{\displaystyle \deg A\ll \frac{S}{R^{1/3}L},
                      \qquad \ln T_A(N)\ll S .}                        \tag{2}
~~~

Consequently for every integer $b\ge2$,

~~~math
            S_b(N)\ll S\left(1+\frac{\ln b}{R^{1/3} L}\right).        \tag{3}
~~~

The [alternative range (10)](#a-wider-range-using-the-abelian-subfields) gives (2) and (3) whenever $R^{2/3}\ln R\ge C_3(1+\ln\ln(3N))$. The previous argument required $R^{2/3}\ge C T L$ and paid an additional factor $\sqrt{1+T/L}$ on the degree. For instance at $R\asymp T^{3/2}$ in the range (1), the alphabet can have log size of order $\sqrt T\ln T$ at a constant multiple of the original cost.

We use two sorts by multiplicity. First we sort the polynomials obtained by raising roots to different primes. This lets us test a target at a rank proportional to the number of incoming powers of at least the specified multiplicity. Then we sort the divisors from the interior layer construction. At a central rank we only need to count factors which fail to be full substitutions at a fixed proportion of the primes.

## A bound on factors visible at many primes

For a monic integer polynomial $F$ of degree $D\le w$ and unit constant term write

~~~math
       t_w(F)=\ln T_F(w-D),\qquad Z_w(F)=D+t_w(F)
~~~

with zero costs for $1$. Suppose $D\ge1$, $w\le N$ and

~~~math
               Z=Z_w(F)\le C_0 w/R                                    \tag{4}
~~~

for the fixed absolute $C_0$ in the [starting construction (4)–(5)](removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md#beginning-at-a-primitive-exponent-list). We allow repeated and cyclotomic factors in $F$. Denote root multiplicity in $F$ by $f(z)$, zero off its roots. The [quadratic multiplicity bound (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots), Jensen on orthogonalized shifts and subadditivity give

~~~math
      D\le\sum_z f(z)^2\ll Z/L,\qquad
      H_F=\ln M(F)\ll R^{-1},\qquad \ln T_F(w)\ll Z .                  \tag{5}
~~~

Here $D\le Z$ already gives $\ln(w/D)\ge L-O(1)$.

Take $Q=c_0 R^{2/3} L$ with $c_0$ a sufficiently small fixed positive constant, and use the more numerous of the primes in $[Q,2Q)$ and $[2Q,4Q)$, forming a set $\mathcal Q$ of size $s\asymp c_0 R^{2/3}$ by the [prime counts](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). In particular no test prime divides another test prime minus one. Choose $C$ in (1) after fixing $c_0$, so that $T/s$ is sufficiently small.

For a nontorsion root $z$ of $F$ let $m(z)$ be the gcd of the positive exponents in its minimal polynomial. Take

~~~math
    \mathcal A=\{z:\ f(z)>0,\ z\text{ nontorsion},
                      \ \#\{q\in\mathcal Q:q\nmid m(z)\}\ge s/8\}.
~~~

We will prove

~~~math
        \boxed{\displaystyle
                   D_{\mathcal A}:=\sum_{z\in\mathcal A} f(z)
                                    \ll \frac{Z}{\sqrt s\,L}.}         \tag{6}
~~~

### The sorted polynomials

For $q\in\mathcal Q$ put $B_q$ equal to the monic polynomial giving $y$ multiplicity $\max_{z^q=y} f(z)$. These polynomials are integral by Galois invariance. Put $W=\lfloor w/(4Q)\rfloor$. The [degree estimate (2) and restriction (3)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) give

~~~math
       \deg\mathop{\rm lcm}_{q\in\mathcal Q} B_q\le W/4,\qquad
                            Z_W(B_q)\ll Z .
~~~

In fact the minimum of this degree and $w/Q$ is $`O(\sqrt s\, Z/L)`$ by (5). Its ratio to $w/Q$ is $O(C_0 c_0^{3/2})$. By the same choice of small $c_0$ we have $`100\sqrt s\,D\le W/4`$.

Sort all $B_q$ in decreasing order of multiplicity at each root, obtaining monic integral polynomials $`V_1,\ldots,V_s`$. Use comparisons by lcm and gcd in a fixed sorting network. Throughout, the polynomials divide the initial lcm. The [shift volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) and conservation of degree give $`\sum_i Z_W(V_i)\ll s Z`$, since all nonzero resultants are integers.

For each dyadic $h=1,2,4,\ldots\le s$ choose $`h/2<i\le h`$ with $`Z_W(V_i)\ll s Z/h`$. In the next two steps fix this $h$ and put

~~~math
        V=V_i,\qquad b(y)=\mathrm{ord}_y V,\qquad
                  \lambda=\lceil\sqrt{s/h}\rceil.
~~~

In particular at every $y$ with $`b(y)>0`$, at least $i$ different primes give a predecessor $z$ with $z^q=y$ and $f(z)\ge b(y)$.

### Comparing both signs of a multiplicity difference

For rational $1\le r\le40\lambda$ take any lists $\mathcal H_q$ of pairs $(z,y)$ with $`f(z)>0`$, $z^q=y$ and **distinct targets at each single prime**. With the positive part denoted by a subscript $+$, we have

~~~math
          \sum_q\sum_{(z,y)\in\mathcal H_q}
               (r f(z)-b(z))_+ (b(y)-r f(y))_+
                                      \ll \frac{sZ}{hL} .              \tag{7}
~~~

This is the [simultaneous resultant proof (4)](simultaneous-resultants-at-overlapping-prime-strides.md#counting-several-primes-in-the-same-resultant) with a sorted polynomial, allowing a rational threshold. Write $r=a/c$ with $a,c$ positive integers. Compare $F^a$ and $V^c$ at width $cW$. Their total degree fits since $\lambda\le2\sqrt s$. The [scaled Toeplitz inequality (7)](the-size-of-many-cyclotomic-resultants-at-one-small-binary-count.md#repeating-both-sides-for-a-list-of-orders) gives

~~~math
         t_{cW}(F^a)\le t_{aW}(F^a)\le a^2 Z_W(F)\le a^2 Z,\qquad
         t_{cW}(V^c)\le c^2 Z_W(V)\ll c^2 sZ/h .
~~~

Divide both polynomials by their gcd. The shift volume inequality bounds the log absolute resultant of the two quotients by $O(c^2 s Z/h)$. For a contributing pair at $q$ the respective multiplicities are $c$ times the two positive parts in (7). For the minimal polynomials $`P_z,P_y`$, the reduction of $P_y$ divides that of $P_z$ modulo $q$ by Frobenius applied to the full list of conjugates of $z$. Thus $q^{\deg P_y}$ divides their nonzero resultant. At most $\deg P_y$ of these pairs use this ordered pair of minimal polynomials at this prime. Multiplicativity and separate valuations at different primes give (7) on dividing by $c^2\ln Q$.

### Large multiplicities coming from predecessors

We claim

~~~math
         \sum_{\substack{z:\ f(z)>0\\ b(z)\ge16\lambda f(z)}} f(z)^2
                           \ll \frac{Z}{L\sqrt{s h}} .                 \tag{8}
~~~

The [predecessor argument (5)](simultaneous-resultants-at-overlapping-prime-strides.md#controlling-large-incoming-multiplicities) now uses at least $h/2$ predecessors for each target. For each $j\ge0$ define $\theta_j=8\lambda(1+2^{-j})$ and let $M_j$ denote the sum on the left with $16\lambda$ replaced by $\theta_j$. For each target $y$ in that sum select $i$ distinct primes and one predecessor $z$ per selected prime with $f(z)\ge b(y)\ge\theta_j f(y)$.

Take $`r=(\theta_j+\theta_{j+1})/2`$ in (7). If $`b(z)<\theta_{j+1} f(z)`$ the contribution is at least a constant times $4^{-j}\lambda^3 f(y)^2$, by the two distances from $r$ to the thresholds and $f(z)\ge8\lambda f(y)$. Otherwise $f(y)^2\le f(z)^2/(64\lambda^2)$, and any such $z$ is used at most $s$ times. Thus

~~~math
       i M_j\le C_2 \frac{4^j s Z}{h L\lambda^3}
                     +\frac{s}{64\lambda^2} M_{j+1},
~~~

and hence

~~~math
       M_j\le C_1\,\frac{4^j Z}{L\sqrt{s h}}+\frac{M_{j+1}}{32}
~~~

since $`i>h/2`$ and $\lambda^2\ge s/h$. Iterate to infinity using (5) for the bounded remainder. This proves (8), including when the thresholds are arbitrarily close.

### Selecting the power pairs

Start with all pairs $z\to y=z^q$ for $z\in\mathcal A$ and $q\nmid m(z)$ in the test list. Give each weight $f(z)$. Delete a pair when a different $z'\in\mathcal A$ has $(z')^q=y$ and $f(z')\ge f(z)$. The retained targets are distinct at each single prime.

The total weight deleted is $O(T D_{\mathcal A})$. Indeed for each integer $l\ge1$ apply the [entropy bound (5)–(6)](counting-all-the-degrees-in-a-common-binary-relation.md#losses-within-a-stride) to the union of conjugacy classes $`\{z\in\mathcal A:f(z)\ge l\}`$. Its parameter $U$ in that bound is at most $`H_F/H_N^*`$ when nonempty. The number of pairs with $q\nmid m(z)$ colliding at this level is at most the cardinality of the set times $T/\ln 2$. A deleted pair collides at every level through $f(z)$. Sum over the levels. Hence under (1) the retained weight is at least $sD_{\mathcal A}/16$.

There are two properties of a retained pair.

1. The fields of $z$ and $y$ are equal. Any degree drop would give another conjugate at the same multiplicity. Consequently a given $y$ receives at most $J=1+\lceil T/\ln Q\rceil$ pairs. In fact if $y=z^q=(z')^p$ at another retained prime, then $z$ is a $p$-th power in $\mathbb Q(z)$ by Bézout. The [product bound (3)](counting-all-the-degrees-in-a-common-binary-relation.md#an-estimate-before-taking-determinants) bounds the product of these other primes by $`H_F/H_N^*`$.
2. If $`f(y)>0`$ then $y\in\mathcal A$. Indeed for any test prime $p\nmid m(z)$, the exponent $pq$ is coprime to $m(z)$, including when $p=q$. The [cyclotomic containment and degree divisibility (4)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) give
   $[\mathbb Q(z):\mathbb Q(z^{pq})]\mid 2\varphi(\mathrm{rad}(pq))$.
   The right side is prime to $p$ by the choice of interval. Thus $p\nmid m(y)$, since a full substitution would give $[\mathbb Q(y):\mathbb Q(y^p)]=p$. This proves the assertion.

### Charging the pairs by rank

At each $y$ order its retained pairs by decreasing source multiplicity $f(z)$, breaking ties arbitrarily. Group ranks $h$ through $2h-1$ for powers of two $h\le\min(J,s)$. Use the preceding $i,V,b,\lambda$ for this $h$. On every pair in the group we have $b(y)\ge f(z)$ by the choice $i\le h$.

* If $b(z)\ge16\lambda f(z)$, the sum of the weights in this group is at most $s$ times (8), since $f(z)\le f(z)^2$ and there are at most $s$ targets per source.
* Otherwise if $f(z)\ge64\lambda f(y)$, use $r=32\lambda$ in (7). The product of the two positive parts is at least $8\lambda f(z)^2$. The total weight here is $O(sZ/(h\lambda L))$.
* In the remaining case $`f(z)<64\lambda f(y)`$ and $y\in\mathcal A$. The contribution is at most $64h\lambda D_{\mathcal A}$ since there are at most $h$ incoming pairs in the group at any one target.

Thus the weight at rank group $h$ is

~~~math
                   \ll \sqrt{s/h}\,Z/L+\sqrt{s h}\,D_{\mathcal A}.
~~~

Summing these geometric series over dyadic $h$ gives

~~~math
      sD_{\mathcal A}\ll \sqrt s\,Z/L+\sqrt{sJ}\,D_{\mathcal A}.
~~~

Since $J/s\ll 1/s+T/(s\ln Q)=o(1)$ under (1), we may absorb the second term. This proves (6). The same target can enter at all its incoming primes, including when it is itself a root of $F$.

## Returning to the marked root

We adapt the [one-step construction (8)–(11)](removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md#one-step-with-a-marked-root). At a stage with (4) let $\beta$ be the marked nontorsion root of $F$. Exclude the test primes for which $\beta$ is a $q$-th power in its own field. The product bound just used excludes at most $T/\ln Q=o(s)$ primes. Denote the other primes by $\mathcal Q'$.

For each $q\in\mathcal Q'$ let $G_{j,q}$ record the $j$-th largest multiplicity in each fiber of $z\mapsto z^q$ in $F$, including zeros. In particular $`G_{1,q}=B_q`$. Set $w_q=\lfloor w/q\rfloor$ and choose $i_q$ minimizing $`Z_{w_q}(G_{i_q,q})`$ over $2\le i_q\le q-1$. The interleaving inequality (8) in the one-step construction gives

~~~math
             Z_{w_q}(G_{i_q,q})\le Z/(q-2).
~~~

If any chosen polynomial vanishes at $\beta^q$, continue the construction at the state $`(\beta^q,G_{i_q,q},w_q)`$ for one such prime.

Otherwise for **every** $q\in\mathcal Q'$ take $A_q$ to be the gcd of $F$ with the numerator in lowest terms of

~~~math
                  \frac{F(X)G_{i_q,q}(X)^2}
                  {G_{1,q}(X)G_{q,q}(X)G_{i_q,q}(X^q)} .
~~~

As in the [proof of (11)](removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md#one-step-with-a-marked-root), each $A_q$ is monic integral with unit constant term, retains $\beta$, has no cyclotomic factor, divides $F$, and satisfies $`Z_w(A_q)\ll Z`$. These facts use only (4), the order of magnitude of $q$, the interior index bound and the two conditions at $\beta$. In particular the volume proof there uses only degrees $O(Z)$ of the factors in the quotient. Its separate estimate on the sum of nonfull degrees is not needed here.

Sort the $A_q$ by decreasing multiplicity at each root. All intermediate polynomials divide $F$, so the shift volume inequality at width $w$ gives total $Z_w$ cost $O(sZ)$ for the sorted list. Select a polynomial $A_0$ of cost $O(Z)$ at some rank between $s/2$ and $3s/4$. All outputs retain $\beta$ and have no cyclotomic factor. At the roots of $\mathcal A$ its total degree contribution is bounded by (6).

For a remaining root $z$ of $A_0$ let $`a=\mathrm{ord}_z A_0`$. At least $s/2$ inputs $A_q$ have multiplicity at least $a$ there. Fewer than $s/8$ test primes have $q\nmid m(z)$. At each of the other primes the full set of $q$ rotations of $z$ occurs in $F$ at multiplicity $f(z)$. Thus $G_{i_q,q}(X^q)$ cancels the entire contribution from $F$ at $z$, giving

~~~math
          a\le 2\,\mathrm{ord}_z G_{i_q,q}
               \quad\text{at at least }s/4\text{ primes}.
~~~

Summing first over the primes and then over these roots bounds their contribution by $8s^{-1}\sum_{q\in\mathcal Q'}\deg G_{i_q,q}\ll Z/Q$. This is smaller than the right side of (6). We have proved the terminal bounds

~~~math
            \deg A_0\ll Z/(\sqrt s\,L),\qquad Z_w(A_0)\ll Z.          \tag{9}
~~~

## Completion of the iteration

Use the [initial primitive exponent list (4)](removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md#beginning-at-a-primitive-exponent-list). There is a nontorsion unit $\alpha$ whose minimal polynomial vanishes in the original reading, with $\gamma=\alpha^m$ having exponent gcd one after removing the maximal substitution. At $w_0=\lfloor N/m\rfloor$ we start with a polynomial vanishing at $\gamma$ of cost $Z_0\ll S/m$.

With $a$ the product of the primes used so far, the current marked root is $\gamma^a$, the width is $w=\lfloor N/(ma)\rfloor$ and the current cost is at most

~~~math
          \frac{Z_0}{a}\prod_{\mathrm{steps}}\frac q{q-2}.
~~~

The [iteration proof (12)](removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md#iterating-without-a-fixed-factor-per-step) still applies under (1). Indeed while (4) holds the log measure of $\gamma^a$ lies between $`H_N^*\sqrt{a/2}`$ and $`H_F<1`$, so there have been $O(T/L)$ steps. The log of the displayed product including one proposed next step is

~~~math
                 O((1+T/L)/Q)=o(1)
~~~

since $Q\asymp R^{2/3}L$ and $T\ll R^{2/3}$. Also $w/q\gg R^{1/3}D$ at every step by (5), so the proposed next width is large, with one floor applied to $N/(maq)$. This maintains (4) with a fixed $C_0$ chosen sufficiently large initially. The bound on $a$ forces termination.

At that stage take $A(X)=A_0(X^{ma})$. It vanishes at $\alpha$, so its divisibility by the minimal polynomial gives vanishing at the original $x$ as well. Its roots are nontorsion. By (9) its degree is $`O(S/(\sqrt s\,L))`$, and splitting the shifts modulo $ma$ bounds $\ln T_A(N)$ by $ma\ln T_{A_0}(w+1)\ll ma Z\ll S$, using subadditivity and $\deg A_0\le w/2$. This proves (2). The [projected cube estimate used for (3)](removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md#iterating-without-a-fixed-factor-per-step) now gives (3) here.

The count still uses $T$ to keep enough pairs after the within-stride collisions are deleted and to bound the number of incoming primes. The argument also uses it to select the primes at the marked root and to bound the length of the iteration. It does not give a uniform positive lower bound for $S/N$.

## A wider range using the abelian subfields

In place of (1) it also suffices to assume

~~~math
       \boxed{\displaystyle R^{2/3}\ln R\ge C_3(1+\ln\ln(3N))}         \tag{10}
~~~

with $C_3$ sufficiently large and absolute. More precisely write $k(z)=[\mathbb Q(z)\cap\mathbb Q^{\rm ab}:\mathbb Q]$, where $\mathbb Q^{\rm ab}$ is the abelian closure of the rationals, and set

~~~math
       K_N=\max\{\ln k(z): z\text{ a nontorsion algebraic unit},
                      \ \deg z\le N,\ \ln M(z)\le1\}.
~~~

Then the right side of (10) may be replaced by $`C_4(T+K_N)`$. Indeed $T+K_N\ll1+\ln\ln(3N)$ by the [abelian degree bound (1)](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate), taking $k(z)\ge1$ there for the bound on $T$.

Only the deletion estimate needs a new argument. For each level $l\ge1$ consider the set $`\mathcal A_l=\{z\in\mathcal A:f(z)\ge l\}`$ and a fiber over $y$ of the $q$-th power map on this set. Suppose the fiber contains a $z$ with $q\nmid m(z)$. Then $`[\mathbb Q(z):\mathbb Q(y)]<q`$, since equality would force the minimal polynomial of $z$ to be that of $y$ evaluated at $X^q$ by degrees.

Write $K=\mathbb Q(y)$. Taking the relative norm of $z$ gives an element of $K$ whose $q$-th power is $y^{[\mathbb Q(z):K]}$. Bézout gives $v\in K$ with $v^q=y$. Every preimage is of the form $v\zeta$ for $\zeta\in\mu_q$, so has relative degree at most $q-1$ over $K$. In particular **no full substitution can share this fiber**. Also every preimage other than $v$ generates a field containing $\mu_q$, since its field contains $K$ and the quotient by $v$ is a primitive $q$-th root of unity.

If this fiber contains $a\ge2$ elements at level $l$, at least $a-1\ge a/2$ of them have $\mu_q\subset\mathbb Q(z)$. Thus we can charge the full count $a$ to at most twice the number of these latter incidences. For a fixed $z$, the product of $q-1$ over such primes divides $k(z)$, by taking the compositum of the cyclotomic fields of pairwise coprime orders. Every root in $\mathcal A_l$ has log measure at most one by (5), so the number of such primes is $O(K_N/L)$. Summing over $z$ and $l$ gives

~~~math
         \text{total weight deleted}\ \ll\ (K_N/L)D_{\mathcal A}.
~~~

Here a pair deleted by a competitor of at least its multiplicity occurs at every level through its own multiplicity. In particular unequal multiplicities in a fiber do not require charging any level above that of the competitor.

Now $(T+K_N)/(sL)$ can be made sufficiently small by the choice of $C_4$. The retained weight is again at least $sD_{\mathcal A}/16$. In the rank sum $J/s$ is sufficiently small for absorption, and at the marked root we exclude at most $T/\ln Q\le s/8$ primes. This leaves enough ranks between $s/2$ and $3s/4$ in the second sort. The log of the product in the iteration is $O((1+T/L)/Q)=O(1/L)$. Thus (2) and (3) hold unchanged under (10).
