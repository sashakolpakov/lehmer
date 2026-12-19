# Counting all the degrees in a common binary relation

Suppose one binary word is read at several nontorsion algebraic units. How much of the **sum** of their degrees can be counted in a determinant lower bound? Raising roots to prime powers can identify several roots at one stride. Different strides can also produce the same root. The first loss admits an entropy bound, and the second forces actual roots of the units inside their own fields.

Let $P_i$ be distinct monic irreducible polynomials of nontorsion units $z_i$. Write $d_i=\deg P_i$, $h_i=\ln M(P_i)$, and let $m_i$ be the gcd of the positive exponents in $P_i$. Write $H_d$ for the least positive log measure through degree $d$ among algebraic units. Put

~~~math
     D=\sum_i d_i,\qquad U=\sum_i\frac{h_i}{H_{d_i}},
     \qquad R=N/D .
~~~

Use independent fair bits $B_j$ and the vector $V_N=(\sum_{j=0}^{N-1} B_j z_i^j)_i$. All the coordinates use the same bits.

**Theorem.** Suppose $m_i=1$ for every $i$ and $U\le R^C$ for a fixed $C>0$. For sufficiently large $R$,

~~~math
 \boxed{\displaystyle
    -\ln\max_v\Pr(V_N=v)\gg_C D R^{1/4}(\ln R)^{3/4}.}                 \tag{1}
~~~

The log support and Shannon entropy have the same lower bound. No restriction on quotients of conjugates is needed. The determinant version applies to a multiple with arbitrary other factors. Below we give a criterion allowing $m_i>1$ and an estimate retaining the individual field data without the polynomial bound on $U$.

## An estimate before taking determinants

Take a set $\mathcal Q$ of $s$ primes in $[Q,2Q)$ with $Q\ge3$. Write $B=\prod_{q\in\mathcal Q}q$. For each $i$ put

~~~math
   a_i=\#\{q\in\mathcal Q:q\mid m_i\},\qquad
   b_i=\#\{q\in\mathcal Q:z_i\in(\mathbb Q(z_i)^\times)^q\}.
~~~

Let $Z$ consist of all the roots of the $P_i$, and $`Z^{[q]}=\{z^q:z\in Z\}`$. Then

~~~math
 \boxed{\displaystyle
    \left|\bigcup_{q\in\mathcal Q} Z^{[q]}\right|
       \ \ge\ \sum_i\frac{d_i(s-a_i)}{1+b_i}
                          -\frac{D\ln U}{\ln2}.}                    \tag{2}
~~~

Also

~~~math
                         Q^{b_i}\le h_i/H_{d_i}.                    \tag{3}
~~~

In fact if an element of a field is both an $r$-th and a $t$-th power there for coprime $r,t$, it is an $rt$-th power by Bézout. Thus $z_i=w^l$ in its own field, where $l$ is the product of the $b_i$ primes. The element $w$ is a unit and generates the same field, so $h_i=l\ln M(w)$. This proves (3).


### Losses within a stride

Write $g_i=\gcd(B,m_i)$ and $e_i=[\mathbb Q(z_i):\mathbb Q(z_i^B)]$. The [factorization of a stride](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) gives

~~~math
                       e_i/g_i\le h_i/H_{d_i}.                       \tag{4}
~~~

Indeed after taking the $g_i$-th power the remaining exponent $B/g_i$ is odd, squarefree and coprime to the remaining exponent gcd. No prime of $\mathcal Q$ divides $\varphi(B)$, since no prime in the interval divides another prime minus one. In (3)–(4) of that proof the remaining degree loss divides $\varphi(B)$ and the integer $u$ equals one. The resulting unit has degree at most $d_i$ and log measure at most $h_i/(e_i/g_i)$.

Take $X$ uniform on $Z$, and let $I$ index its polynomial. Conditional on $I=i$ and $X^B$, the possible conjugates number $e_i$. Thus

~~~math
 \begin{aligned}
  \mathsf H(X\mid X^B)
     &\le \mathsf H(I)+\sum_i (d_i/D)\ln e_i
     \\ &\le \sum_i(d_i/D)\ln g_i+\ln U .
 \end{aligned}                                                       \tag{5}
~~~

The last step uses concavity of the logarithm with weights $d_i/D$ on the numbers $(h_i/H_{d_i})/(d_i/D)$.

We have the reverse bound

~~~math
          \sum_{q\in\mathcal Q}\mathsf H(X\mid X^q)
                               \le \mathsf H(X\mid X^B).             \tag{6}
~~~

Condition on $X^B$, choose one $B$-th root and label the others by residues modulo $B$. The Chinese remainder theorem gives one label coordinate per prime. Knowing $X^q$ fixes exactly the coordinates other than $q$, and includes the value of $X^B$. The entropy of each coordinate given all the others is at most its entropy given the preceding ones in any ordering. Sum and use the chain rule to get (6).

For a root $z$ of $P_i$ and $q\mid m_i$ the whole set of $q$ rotations of $z$ consists of roots of $P_i$. Thus that occurrence contributes $\ln q$ to the conditional log fiber size, before averaging over $Z$. These contributions exhaust the first term on the right of (5). For $q\nmid m_i$, discard the pair $(z,q)$ if there is any other member of $Z$ with the same $q$-th power. Its conditional log fiber size is at least $\ln2$. By (5)–(6) at most $D\ln U/\ln2$ such pairs are discarded in total.

### Losses across strides

Keep only the remaining pairs with $q\nmid m_i$. Give $(z,q)$ weight $1/(1+b_i)$. Every kept pair has $\mathbb Q(z)=\mathbb Q(z^q)$, since any loss of degree would already give a collision with another conjugate. If $y$ receives $k$ kept pairs, they use $k$ distinct primes. For any one of them, $y=z^q$, and every other one writes $y=w^r$ with $w\in\mathbb Q(y)=\mathbb Q(z)$. Bézout on $q,r$ shows that $z$ is an $r$-th power in that field. Thus $b_i\ge k-1$ for each pair received at $y$. Their total weight is at most one. Each discarded pair cost at most one, proving (2).


## From the union to the word

Let $F$ be any monic integer multiple of $\prod_i P_i$ with nonzero constant term, $f=\deg F$, and $T_F(N)$ the Euclidean volume of the coefficient vectors of its first $N$ shifts. We have

~~~math
  \min\left\{N/Q,\left|\bigcup_{q\in\mathcal Q}Z^{[q]}\right|\right\}
       \ll\sqrt s\left(f+\frac{\ln T_F(N)}{\ln Q}\right).             \tag{7}
~~~

Indeed the union consists of roots of the least common multiple in the [successive resultant inequality (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots). Its degree dominates the number of distinct roots here.

Take $Q_0=\sqrt{R\ln R}$. One of the two intervals $[Q_0,2Q_0)$ and $[2Q_0,4Q_0)$ has $s\asymp Q_0/\ln Q_0$ primes by the [elementary prime estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Use it with left endpoint $Q$. Whenever

~~~math
                     \left|\bigcup_q Z^{[q]}\right|\ge\eta sD       \tag{8}
~~~

for fixed $\eta>0$, we obtain

~~~math
                  f+\ln T_F(N)\gg_\eta D R^{1/4}(\ln R)^{3/4}.       \tag{9}
~~~

In fact $N/Q\asymp sD$. When $f\le N/\sqrt Q$, the [disjoint block estimate](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#a-multiple-with-one-prescribed-factor) gives $\ln T_F(N)\ge(f/4)\ln Q$. Thus (7) gives a lower bound of order $D\sqrt s\ln Q$. For larger $f$, the degree alone suffices.

Under the hypotheses of (1) we have $a_i=0$, $b_i\le2C$ by (3), and $\ln U=o(s)$. These suffice for (8) by (2). The same proof allows $\sum_i d_i a_i\le(1-\delta)sD$ with any fixed $\delta>0$, at a cost depending also on $\delta$. More generally, it suffices that the right side of (2) be at least $\eta sD$. If every $b_i$ vanishes and $m_i=1$, the weaker hypothesis $\ln U\le s(\ln2)/2$ suffices.

Finally put $A=-\ln\max_v\Pr(V_N=v)$. If $A$ exceeds a small absolute multiple of $N$, (1) follows directly. Otherwise the [shift extraction (10)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#returning-to-ordinary-binary-words) gives an $F$ as above with

~~~math
                      f+\ln T_F(\lfloor N/4\rfloor)\ll A .
~~~

Indeed the relation kernel now consists of multiples of $\prod_i P_i$, its image group is torsion-free and shifting is multiplication by an invertible diagonal map. These give exactly the saturation and padding properties in that proof. Apply (9) at the shorter width. The change of width keeps $R$ comparable and $U$ is bounded by the $(C+1)$-st power of the new ratio for large $R$. For the variants using (8), take the prime interval at the shorter width.

The estimate still permits a small rate when $D/N$ tends to zero. It rules out counting a large family of these factors at the cost of only one of them.
