# Ordinary word recovery from a vanishing fraction of small power readings

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, $L=\ln n$, $\ell=\ln L$, and $M=L\ell^3$. We write $M(\alpha)$ or $M(F)$ with an argument for Mahler measure. Partition the primes in $[M,2M]$ into three disjoint lists $A,B,C$ of equal size $s$, discarding at most two. Thus $s\sim M/(3\ln M)$. Use the strides
~~~math
                 E=\{abc:a\in A,\ b\in B,\ c\in C\}.
~~~
There are $s^3$ distinct strides and the largest is at most $8L^3\ell^9$. Write $Y_m(y)$ for the number of ordinary subset sums of $1,y,\ldots,y^{m-1}$. Take any $x\in\mathbb F_p^\times$ of order $r\ge n$.

**Recovery at every prime.** For every two binary words of width $n$ with difference polynomial $F$, exactly one of the following holds for all sufficiently large $n$.

* $F$ vanishes at a primitive complex $`r`$th root of unity. The words agree at $x^e$ for all but $O(s^3/\ell^3)$ of the strides.
* The words agree at $x^e$ for at most $O(s^3/\sqrt\ell)$ of the strides.

The constants are uniform. If $\varphi(r)\ge n$ the first case requires identical words. Thus, for an absolute $K$, **any** more than $K s^3/\sqrt\ell$ readings determine the word in this range. At lower totient they determine its sum at a primitive complex $`r`$th root. For comparison, [the squaring-chain construction](../2026-12-12/recovering-a-binary-word-from-short-squaring-chains-at-every-prime.md) uses fewer readings, with maximum stride of order $n\ln n$ and a smaller guaranteed fraction of disagreements.

**Individual growth at every prime.** For all but $O(s^2/\ell^3)$ of the pairs $(a,b)\in A\times B$,
~~~math
          Y_m(x^{ab})\ge\exp(c_0 m\ell/L)\qquad (1\le m\le n)            \tag{1}
~~~
simultaneously, with $c_0>0$ absolute.

**Individual exponential growth on a density-one set of primes.** Uniformly for every $x$ of order at least $n$, all but $O(s^3/\ell^3)$ of the strides in $E$ satisfy
~~~math
       Y_n(x^e)\ge
        \begin{cases}
        2^{n/2}/n^6 & \varphi(r)\ge n,
        \\ e^{0.2265n}& \varphi(r)\lt n.
        \end{cases}                                                     \tag{2}
~~~
Furthermore, if $Y_n(x)<2^{n/2}/n^6$ and $\varphi(r)\ge n$, then outside the same size exception we get $Y_n(x^e)\ge p^{1-o(1)}$. The proof also works if this initial small count is at one of the retained strides specified below.

These results allow the original $x$ to be exceptional. The distinction matters for the uniform positive gap.

## Orders and a norm argument

If $r\le2n^2$, discard primes from the lists dividing $r$. This costs $O(L/\ln M)$ per list and a fraction $O(\ell^{-3})$ of the pairs or triples. Every retained stride preserves the order, and $p>2n^2$. A cyclotomic factor of degree below $n$ has conductor $q\le2\varphi(q)^2<2n^2$, and modulo $p$ its roots have exact order $q$ by separability of $T^q-1$. Thus the only possible cyclotomic factor at a retained reading is $\Phi_r$. If $r>2n^2$, discard nothing. All retained orders are then at least $2n^2/(8M^3)$ and have totient greater than $n$ for large $n$ by $\varphi(t)\ge t/(1+\log_2 t)$. The same conclusions hold for the empty product $e=1$ in both cases. We keep $s$ for the size before discarding.

Here is the norm argument we will use twice. Suppose $\alpha,\beta$ are algebraic units and $\alpha^{q'}$ and $\beta^q$ are conjugate for primes $q>q'$. If $q\nmid\deg\beta$, then $\alpha$ is a $`q`$th power in $\mathbb Q(\alpha)$. After replacing $\beta$ by a conjugate, the two powers are equal. By Bézout we have $\gamma^q=\alpha$, $\gamma^{q'}=\beta$ for a product $\gamma$ of integer powers of the two units. Since $[\mathbb Q(\gamma):\mathbb Q(\beta)]\le q'<q$, the degree of $\gamma$ is prime to $q$. Taking the norm of $\gamma$ down to $\mathbb Q(\alpha)$ gives a $`q`$th root of $\alpha^h$ there with $h$ prime to $q$. Another Bézout identity proves the assertion.

If $\alpha$ of degree at most $n$ is nontorsion and a $`k`$th power in its own field, then
~~~math
                        \ln M(\alpha)\gg k(\ell/L)^3.                   \tag{3}
~~~
Indeed any such root is also a unit generating that field. Its log measure is $\ln M(\alpha)/k$, so [Dobrowolski's bound](https://arxiv.org/pdf/1211.3110#page=2) proves (3) by eventual monotonicity and finiteness in bounded degrees.

## Separating two different words

If $\Phi_r$ divides $F$, the assertion holds on every retained stride. Otherwise trim the initial monomial and choose sign to make the nonzero difference monic with unit constant term, still denoted by $F$. A constant has no collisions. For every colliding retained triple $e=abc$ choose an irreducible factor $P_e$ of $F$ vanishing at $x^e$ modulo $p$. Its root $\alpha_e$ is a nontorsion unit by the order discussion. Jensen and Parseval give $\ln M(F)\le L/2$.

Connect two colliding triples when they differ in one coordinate. Consider first $abc,abc'$ with $c\ne c'$. Write $F^{[q]}$ for the monic integer polynomial on the $`q`$th powers of the roots, with multiplicity, and take the monic squarefree part $D$ of $F^{[c]}F^{[c']}$ over $\mathbb Q$. Then $\deg D\le2n$ and $\ln M(D)\le2ML$. Both minimal polynomials of $\alpha_{abc}^{c'}$ and $\alpha_{abc'}^c$ divide $D$ and vanish at $x^{abcc'}$ modulo $p$. This follows by powering the roots before reduction, or by the polynomial identity for $F^{[q]}(T^q)$ as a product over the $`q`$th roots of unity.

Call the edge bad when those minimal polynomials differ. Its label is then a repeated root of $D$ modulo $p$. For fixed $c,c'$ the labels are distinct over $a,b$ since the positive exponents are distinct and less than $n\le r$. By Hadamard on the Vandermonde determinant,
~~~math
       \ln|\mathrm{disc}(D)|
          \le 2n\ln(2n)+4n\ln M(D)\ll nML.
~~~
Each distinct repeated root contributes a factor $p$ to this nonzero discriminant. Indeed multiplication by $D'$ on $\mathbb Z[T]/D$ has determinant the discriminant up to sign. Its cokernel modulo $p$ maps onto the product of evaluation coordinates at the repeated roots, by interpolation. The claimed divisibility follows by Smith normal form. Thus at most $O(ML)$ edges are bad for fixed $c,c'$. Summing over pairs and directions, at most $O(s^2 ML)=O(s^4/\ell)$ edges are bad.

Suppose at least $\delta s^3$ retained triples collide, where $\delta=K_0/\sqrt\ell$ and $K_0$ is sufficiently large and fixed. Remove vertices incident to more than $\delta s/12$ bad edges. This removes $O(s^3/(\delta\ell))\le\delta s^3/4$ vertices. Next, whenever a coordinate line has between one and $\delta s/6$ remaining vertices, remove those vertices. There are at most $3s^2$ lines and each can be emptied only once, so at most $\delta s^3/2$ vertices are removed. Each survivor has at least $\delta s/12-1\ge\delta s/13$ neighbors along good edges in each direction.

In the graph of good edges each remaining component has at least $(\delta s/13)^3$ vertices, by starting at one vertex and varying the first, second and third coordinates in order. The endpoints so obtained are distinct. On each good edge the absolute logarithmic Weil heights satisfy
~~~math
                 h_{\rm W}(\alpha_e)/e=h_{\rm W}(\alpha_{e'})/e'.
~~~
This follows from conjugacy of the corresponding powers and $h_{\rm W}(\alpha^q)=q h_{\rm W}(\alpha)$. As the heights are positive, all vertices of a component give distinct irreducible factors of $F$.

In a component of size $N$, orient each good third-coordinate edge from $c$ to $c'$ with $c>c'$. There are at least $N\delta s/26$ edges. Discard edges for which $c\mid\deg\alpha_{abc'}$. This costs at most $NL/\ln M$ by counting incoming primes at each vertex, which is $o(N\delta s)$. Since outdegree is at most $s$, at least a constant times $\delta N$ vertices start a remaining edge. For each such vertex the norm argument makes $\alpha_e$ a $`c`$th power in its own field. Summing (3) over the distinct factors gives
~~~math
         L/2\ge\ln M(F)\gg\delta^4 s^3 M(\ell/L)^3
                              \asymp\delta^4 L\ell^{12},
~~~
a contradiction. Restoring the discarded strides proves the recovery assertion.

In particular if the two words are sampled by any law and $e$ is an independent uniform stride, the probability of agreement at $x^e$ differs from the probability of agreement at a primitive complex $`r`$th root by $O(1/\sqrt\ell)$. This includes words conditioned to agree at the original $x$. In particular, for independent fair words let $F$ be their difference, let $q_n(x)=\Pr(F(x)=0)$ and suppose $\varphi(r)\ge n$. Then
~~~math
    \Pr\big(F(x^e)=0\mid F(x)=0\big)
             \le \frac{2^{-n}}{q_n(x)}+O(1/\sqrt\ell)
             \le \frac{Y_n(x)}{2^n}+O(1/\sqrt\ell).
~~~
A fixed positive conditional probability would therefore force a fixed positive fraction of $2^n$ sums at the original multiplier. Here $e$ is sampled independently of the words even after conditioning.

At every sufficiently large prime and every eligible order, the joint vector on **any** more than $K s^3/\sqrt\ell$ strides thus has at least $e^{0.2265n}$ possible values. Indeed it determines the ordinary sum on $n$ distinct complex roots of unity, to which the [distinct-root entropy bound](a-discrete-gaussian-lower-bound-for-binary-sums-of-roots-of-unity.md) applies. When $\varphi(r)\ge n$ the vector has exactly $2^n$ possible values.

## Individual growth for pairs at every prime

Suppose (1) fails at some width $m\le n$. By concatenating $\lceil n/m\rceil$ blocks and using monotonicity on the final short block,
~~~math
               \ln Y_n(x^{ab})/n\le2c_0\ell/L.
~~~
For every failing retained pair the [measured inverse theorem (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) therefore gives a nontorsion unit $\alpha_{ab}$ with minimal polynomial vanishing at $x^{ab}$, degree at most $C c_0 n/L$ and log measure at most $C c_0\ell/L$. Indeed the logarithm of the reciprocal rate is at least $\ell/2$ eventually. The constant $C$ is absolute.

Consider two failures in one row, at $b>b'$. The minimal polynomials of $\alpha_{ab}^{b'}$ and $\alpha_{ab'}^b$ share the reduction root $x^{abb'}$. If different, their nonzero integer resultant is divisible by $p$. Both degrees are at most $C c_0 n/L$ and both log measures at most $2C c_0 M\ell/L$. Hadamard on the combined Vandermonde matrix, dropping the two individual discriminants of absolute value at least one, bounds the log magnitude of their resultant above by
~~~math
       O\left(\frac{c_0 n}{L}\left(L+\frac{c_0 M\ell}{L}\right)\right)
                         =O(c_0 n)<\ln p
~~~
for sufficiently small fixed $c_0$, since $\ell^4=o(L)$. Hence the powers are conjugate.

In each row use the smallest failing $b'$ as reference, if any. Outside that entry and at most $L/\ln M$ primes dividing $\deg\alpha_{ab'}$, every failing entry is a $`b`$th power in its own field by the norm argument. In columns the same holds for $a$. Any failure outside both sets of exceptions gives a unit which is an $`ab`$th power in its own field by coprimality. Formula (3) forces its log measure to be $\gg M^2(\ell/L)^3=\ell^9/L$, contradicting the upper bound. The exceptions number at most $2s(1+L/\ln M)$ plus the earlier discards. This proves (1).

## Individual exponential rates on a density-one set

We first show that on a density-one prime set, simultaneously for every $y$ with $\varphi(\mathrm{ord}_p(y))\ge n$,
~~~math
  Y_n(y)<2^{n/2}/n^6
       \quad\Longrightarrow\quad
  y\text{ is a root modulo }p\text{ of a nontorsion unit polynomial }
        Q,\quad \deg Q\lt n,\quad \ln M(Q)<0.4,                           \tag{4}
~~~
where $Q$ is monic and irreducible over $\mathbb Q$.

Sample two independent differences $U,V$ of fair binary words of length $n$. Write $q(y)=\Pr(U(y)=0)$, so $q(y)\ge1/Y_n(y)$. For a uniform prime in the dyad $(2^{n-1},2^n)$ the expected total number of common nonzero modular roots of nonzero $U,V$ without a shared irreducible factor vanishing there is $`O(n^3 L\,2^{-n})`$. Indeed for each of at most $n$ factors $P$ of $U$ not dividing $V$, a joint prime divides the nonzero resultant bounded by $n^{\deg P}M(P)^{n-1}$ with $M(P)\le\sqrt n$. This gives $O(L)$ primes per factor, with at most $n$ roots per prime. By Markov, outside a fraction $O(L/n^5)$ of the primes the conditional expectation of this total is at most $n^8 2^{-n}$.

At a putative counterexample to (4) every irreducible factor of nonzero $U$ vanishing at $y$ is, after normalization, a unit polynomial of log measure at least $0.4$. Torsion is impossible since the order of $y$ divides the order of any marked root of unity and $\varphi$ is nondecreasing under divisibility. The [Gaussian estimate (7)](an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) bounds the probability that such a factor divides $V$ by $e^{-\lambda n}$, with
~~~math
              \lambda=I(0.4)\ge\ln(\sqrt\pi/1.25)>(\ln2)/2.
~~~
Fixing $U$ before exposing $V$ gives
~~~math
        (q(y)-2^{-n})^2\le n^8 2^{-n}+n q(y)e^{-\lambda n}.
~~~
This contradicts $q(y)>n^6 2^{-n/2}$ for large $n$, proving (4).

If $\varphi(r)<n$ then $r<2n^2$ and the retained strides preserve it. The [distinct-root entropy bound and prime transfer](a-discrete-gaussian-lower-bound-for-binary-sums-of-roots-of-unity.md) give the second line of (2) since $r\le\sqrt p$ eventually.

Now suppose $\varphi(r)\ge n$. If none of the retained readings or the original $x$ has support below the threshold of (4), the first line of (2) already holds. Otherwise fix a stride $e_0$ giving such a small reading, allowing $e_0=1$. By (4), $x$ is a reduction of a root $\alpha$ of an irreducible factor of $Q(T^{e_0})$. Indeed some factor vanishes at $x$. This is a nontorsion unit of degree $d\le8nM^3$ and log measure below $0.4$ by multiplicativity and invariance of measure under power substitution.

The following transfer is simultaneous even though this choice depends on the prime. On each dyad list every such $Q$, every possible $e_0$, every irreducible factor of $Q(T^{e_0})$, and for a root $\alpha$ of each factor the minimal polynomials of $\alpha^e$ for every $e\in E$. The [subexponential polynomial count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) gives $\exp(O(n/L))$ choices of $Q$. The total of degrees and log measures for the enlarged list is still $\exp(O(n/L))=p^{o(1)}$, since the additional degrees, log measures and multiplicities are polynomial in $n$. The [simultaneous full-width transfer (2)](../2026-12-15/the-full-width-binary-count-at-radicals-of-the-golden-ratio.md#comparing-full-width-supports-at-many-polynomials-at-once) gives
~~~math
                      \ln Y_n(x^e)\ge\ln Y_n(\alpha^e)-o(n)
~~~
uniformly on a density-one set. All prime exclusions used here can be intersected, since each costs a vanishing proportion per dyad.

For completeness, there are only $O(L/\ln M)$ primes $q\in[M,2M]$ across the three lists for which powering can lower the degree, even when done successively. Put $K=\mathbb Q(\alpha)$ and $w=|\mu(K)|$, so $\varphi(w)\le d$ and $w\le2d^2$. Exclude the prime divisors of $dw$ in this interval. For any generator $\beta$ of $K$ and remaining prime $q$, let $h=[K:\mathbb Q(\beta^q)]$. Then $h\mid d$ so $(q,h)=1$. Taking the norm of $\beta$ yields a $`q`$th root of $(\beta^q)^h$ in the smaller field. By Bézout the smaller field contains a $`q`$th root of $\beta^q$, which must equal $\beta$ since $q\nmid w$. This proves preservation at every step.

Outside $O(s^3/\ell^3)$ triples we therefore have, again by Dobrowolski,
~~~math
          \ln M(\alpha^e)=e\ln M(\alpha)
               \gg M^3(\ell/L)^3=\ell^{12}.
~~~
By the [one-site collision bound (2)](a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md), every one-step ratio of native collision probabilities is at most $(1+\exp(-(M(\alpha^e)^2-1)/2))/2=1/2+o(1)$. Multiplying through width $n$ and using Cauchy–Schwarz yields $\ln Y_n(\alpha^e)\ge n(\ln2-o(1))$ uniformly. This proves the near-full conclusion and (2).
