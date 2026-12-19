# Abelian subfields and the relations at all later powers

The ordinary rate controls the degree of the largest abelian subfield of a minimizing unit's field. At the scale $(\ln j/j)^3$ in width $2^j$, these degrees stay bounded. A bounded list of exponents then determines **all** degree losses under powering the minimizing unit.

There is also a consequence at every later width. A decrease of the ordinary rate forces long intervals of powers to be linearly independent even over the entire abelian closure of the rationals. This gives injective arrays with several coefficient directions in the same prime cycle.

## The height estimate

Let $\mathbb Q^{\rm ab}$ be the union of the finite abelian extensions of $\mathbb Q$ in a fixed algebraic closure. Write

~~~math
              \psi(x)=\left(\frac{\ln\ln(5x)}{\ln(2x)}\right)^3
                    \qquad(x\ge1).
~~~

For a nontorsion algebraic unit $\alpha$ write $H(\alpha)=\ln M(\alpha)$ for its log Mahler measure. Put

~~~math
       K=\mathbb Q(\alpha),\qquad d=[K:\mathbb Q],\qquad
       F=K\cap\mathbb Q^{\rm ab},\qquad k=[F:\mathbb Q],
       \qquad e=[K:F]=d/k .
~~~

Thus $F/\mathbb Q$ is finite abelian and $e=[\mathbb Q^{\rm ab}(\alpha):\mathbb Q^{\rm ab}]$. Indeed for any finite abelian extension $L/\mathbb Q$ containing $F$ the Galois compositum formula gives $[KL:L]=[K:K\cap L]=e$. Any polynomial relation over $\mathbb Q^{\rm ab}$ has coefficients in some such $L$.

**Theorem 1.** For $H(\alpha)\le1$ we have, with absolute implied constants,

~~~math
       \boxed{\displaystyle
              H(\alpha)\gg k\psi(d),\qquad
              h(\alpha)=H(\alpha)/d\gg\psi(e)/e .}                    \tag{1}
~~~

Here $h$ is the absolute logarithmic Weil height. In particular the first inequality applies with $k$ replaced by the degree of any abelian subfield of $K$.

The argument uses the [confluent determinant of Cantor and Straus](https://matwbn.icm.edu.pl/ksiazki/aa/aa42/aa4219.pdf#page=2) and the unramified Frobenius comparison in the relative height method of [Amoroso and Zannier](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/) and [Amoroso and Delsinne, Proposition 3.3](https://iris.unito.it/retrieve/2342a197-c1ea-4cca-9494-25db736adef5/RelativoII16.pdf). For the general relative problem see also [Rovera, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2), which gives an explicit fourth-power bound. Here **the absolute log measure is at most one**. That restriction lets us discard all primes ramified in $F$ before the determinant argument. We include the proof and make no claim about priority for this restricted estimate.

### Enough unramified primes

Let $\Delta_E$ denote the field discriminant of a number field $E$. The discriminant tower, the index of the power order in the ring of integers and the ordinary Vandermonde determinant give

~~~math
        \frac{\ln|\Delta_F|}{k}\le\frac{\ln|\Delta_K|}{d}
           \le\ln d+\frac{2(d-1)}{d}H(\alpha)\le\ln d+2 .             \tag{2}
~~~

Indeed the row of the power basis at a conjugate $z$ has Euclidean norm at most $\sqrt d\max(1,|z|)^{d-1}$. For each prime $p$ ramified in $F$, its discriminant valuation is at least $k/2$. To see this, all primes above it have common ramification index $a\ge2$ and residue degree $f$. With $g$ such primes, $afg=k$ and the different has local exponent at least $a-1$ at each one. Thus the contribution is at least $gf(a-1)\ge k/2$. Consequently at most $O(\ln(2d))$ rational primes are ramified.

Also at most $\log_2 e$ primes $p$ have $`[F(\alpha^p):F]<e`$. For each such prime two distinct conjugates over $F$ have quotient of order $p$. When the conjugates have already been raised to the product of any other distinct primes, these two images are still distinct conjugates with quotient of order $p$. Raising to $p$ now reduces the current degree by an integer factor at least two. Apply this successively to any finite list of exceptional primes.

For $d$ sufficiently large put

~~~math
       T=\ln d,\qquad m=\left\lceil\frac{4T}{\ln T}\right\rceil,
              \qquad Q=8m^2\ln m .
~~~

There are at least $2m^2$ primes in $[Q,4Q]$ by the [elementary prime counts](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). As $\ln d=o(m^2)$, after both exclusions we can choose a set $\mathcal P$ of exactly $m^2$ remaining primes.

### Frobenius and the determinant

Let $P$ be the monic minimal polynomial of $\alpha$ over $F$. For $p\in\mathcal P$ form the monic polynomial $R_p$ on the $p$-th powers of its roots. It is irreducible of degree $e$ by our selection. Let $\sigma_p$ be arithmetic Frobenius in $F/\mathbb Q$ and set $`P_p=\sigma_p^{-1}R_p`$, acting on coefficients. These polynomials have coefficients in $\mathcal O_F$. The same $\sigma_p$ works at **every** prime of $F$ over $p$ by abelianity. Reduction of the elementary symmetric functions in characteristic $p$ gives $`R_p\equiv\sigma_p P`$ at each such prime. Their product is $p\mathcal O_F$ since $p$ is unramified. Thus

~~~math
                  P_p\equiv P\bmod p\mathcal O_F,\qquad
        \mathop{\mathrm{Res}}(P,P_p)\in p^e\mathcal O_F .                \tag{3}
~~~

The second assertion follows by evaluating $P_p=P+pB$ at all $e$ roots of $P$. The product of the $B$ values is integral over $\mathbb Z$ and belongs to $F$. All these resultants and those between distinct $P_p$ are nonzero. Their respective roots have different positive absolute logarithmic heights $h(\alpha),p h(\alpha)$ as the power changes, since a coefficient automorphism extends to an automorphism of the algebraic closure.

For every embedding $\tau$ of $F$ take the confluent Vandermonde on the roots of $\tau P$ with multiplicity $m$ and the roots of all $\tau P_p$ with multiplicity one. Its size is $N=e(m^2+m)$. The row of order $r$ at $z$ has entries $\binom{i}{r}z^{i-r}$ for $`0\le i<N`$, interpreted as zero for $`i<r`$. The absolute determinant is

~~~math
       |\tau\mathop{\mathrm{disc}}(P)|^{m^2/2}
       \prod_{p\in\mathcal P}|\tau\mathop{\mathrm{disc}}(P_p)|^{1/2}
       \prod_{p\in\mathcal P}|\tau\mathop{\mathrm{Res}}(P,P_p)|^m
       \prod_{\substack{p,q\in\mathcal P\\p\lt q}}
                         |\tau\mathop{\mathrm{Res}}(P_p,P_q)| .
~~~

This follows also by coalescing groups of ordinary Vandermonde nodes after dividing by the within-group Vandermonde factors. The normalized derivatives give exactly the binomial entries. Here $`\mathop{\mathrm{disc}}`$ denotes the polynomial discriminant.

Average the log determinant over the $k$ embeddings. Every factor before the absolute value is the image of a nonzero algebraic integer, so its mean log absolute value is nonnegative. By (3) each central resultant contributes at least $me\ln p$ to the average including its multiplicity. The lower bound is therefore $m^3 e\ln Q$.

For the upper bound each row has norm at most $N^{r+1/2}\max(1,|z|)^N$. For the central polynomial the sum of the exponents $r+1/2$ per root is $m^2/2$. The other polynomials contribute $m^2 e/2$ in total. The mean log measure of $\tau P$ is $H(\alpha)/k$ because its roots over the $k$ embeddings exhaust the $d$ conjugates once. The mean log measure of $\tau P_p$ is $p H(\alpha)/k$ since the inverse Frobenius permutes those embeddings. Hadamard gives

~~~math
       m^3e\ln Q\le e m^2\ln N+
                 N\left(m+\sum_{p\in\mathcal P}p\right) H(\alpha)/k.   \tag{4}
~~~

Now $\ln N\le\ln d+O(\ln\ln d)$ and $m\ln Q/\ln d\to8$. Thus for sufficiently large $d$ the first term on the right is at most half the left side. Also $N\le2em^2$ and $m+\sum p\le5m^2 Q$. In particular

~~~math
             H(\alpha)/k\ge\frac{\ln Q}{20mQ}
                               \ge\frac1{80m^3}\gg\psi(d).
~~~

At bounded degree the condition $H(\alpha)\le1$ leaves finitely many possibilities, since the integer coefficients are bounded by $\exp(1)\binom d i$. All nontorsion units have positive log measure by Kronecker's theorem. This proves the first part of (1) with an absolute constant throughout. It also gives $k\ll1/\psi(d)$, so $\ln e\sim\ln d$ uniformly as $d$ tends to infinity. Therefore $\psi(d)\asymp\psi(e)$ in this range. This proves the second part of (1).

## Consequences for ordinary minimizing words

At $n_j=2^j$ choose a prime $p_j$ of bit length $n_j^2$ and a multiplier $x_j$ of order at least $n_j^2$ minimizing $`Y_{n_j}(x_j)`$, the number of distinct subset sums on the exponents $0,\ldots,n_j-1$. Set

~~~math
       S_j=\ln Y_{n_j}(x_j),\qquad s_j=S_j/n_j,\qquad
       A_j=s_j\left(\frac{j}{\ln(2j)}\right)^3 .
~~~

We use the [ordinary lifting theorem](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). For sufficiently large $j$, $S_j$ is also the minimum over nontorsion algebraic units. The rates $s_j$ are then nonincreasing. Any minimizing pair has such a minimizing lift $\alpha$ reducing to $x_j$. All the following assertions hold at ties.

For sufficiently small $s_j$, take the full gcd of the minimizing lattice at threshold $\ln\sqrt2$ in width $n_j$ at $\alpha$. This is the [common polynomial in (5)](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths), of degree below $n_j$, with log measure at most $s_j$. It is monic with unit constant term. List its distinct nontorsion irreducible factors with roots $\alpha_i$ and multiplicities $m_i$. Write

~~~math
       k_i=[\mathbb Q(\alpha_i)\cap\mathbb Q^{\rm ab}:\mathbb Q].
~~~

**Corollary 2.** Uniformly at these minima,

~~~math
             \boxed{\displaystyle
                 \sum_i m_i k_i\ll A_j .}                             \tag{5}
~~~

Indeed $\psi(v)\gg(\ln(2j)/j)^3$ throughout $1\le v\le2^j$ by eventual monotonicity and positivity. Apply (1) to every factor, multiply by its multiplicity, and use $\sum_i m_i H(\alpha_i)\le s_j$. Thus any growth of the weighted sum improves the ordinary lower bound by that same factor. This argument permits the sum in (5) to stay bounded.

This gives an upper bound on accumulated rate decreases. Let $\kappa_j$ be the largest left side of (5) over minimizing choices at $j$. For $s_j\to0$ and sufficiently late $J$,

~~~math
    \sum_{j=j_0+1}^J\ln(s_{j-1}/s_j)
      \le 3\ln J-3\ln\ln(2J)
           -\ln\!\left(\max_{J\le l\le 2J}\kappa_l\right)+O(1).       \tag{5a}
~~~

Indeed for every such $l$ we have $s_J\ge s_l\gg\kappa_l(\ln(2J)/J)^3$ and the sum telescopes. The maximum can involve an index later than the one at which the accumulated decrease is measured.

### The period of the degree losses

For the minimizing lift itself put $K=\mathbb Q(\alpha)$, $w=|\mu(K)|$ for the number of roots of unity in $K$, and use $d,k,e$ as in Theorem 1. Then for every nonzero integer $v$,

~~~math
 \boxed{\begin{aligned}
    \mathbb Q^{\rm ab}(\alpha^v)&=\mathbb Q^{\rm ab}(\alpha),
    \\ \mathbb Q(\alpha^v)&=\mathbb Q(\alpha^{\gcd(|v|,w)}),
    \\ [K:\mathbb Q(\alpha^v)]&\mid k,\qquad
                \varphi(w)\mid k,\qquad k\ll A_j .
 \end{aligned}}                                                       \tag{6}
~~~

First, the minimal polynomial of the lift cannot have the form $R(T^a)$ with $`a>1`$. This is the [block-boundary argument](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#why-one-fixed-prime-stride-suffices), using only minimality and $`Y_{n_j}(\alpha)<2^{n_j}`$. Indeed the residue classes modulo $a$ give independent readings at $\alpha^a$ over its field, so their support sizes multiply. Concatenating blocks of those same lengths at $\alpha^a$ can only reduce the count and hence gives equality by minimality. But a shortest nonzero signed relation there fits in the word and can be shifted across the first interior block boundary. Its first part has nonzero value by shortest length. This produces two distinct tuples of block readings giving the same concatenated sum, a contradiction.

It suffices to take $`v>0`$. The extension of $\mathbb Q^{\rm ab}(\alpha^v)$ generated by $\alpha$ is Galois, with automorphisms injecting into the $v$-th roots of unity via $\sigma\mapsto\sigma(\alpha)/\alpha$. This uses the presence of all roots of unity in the base. Any nontrivial subgroup contains the $p$-th roots of unity for some prime $p$. Thus all $p$ rotations of $\alpha$ would be rational conjugates, and conjugating this statement gives every $p$ rotation at every root. The rational minimal polynomial would be a polynomial in $T^p$, which was excluded. This proves the first line of (6).

Consequently $K$ lies inside the abelian extension $\mathbb Q^{\rm ab}(\alpha^v)/\mathbb Q(\alpha^v)$, which is abelian by restriction to $\mathbb Q^{\rm ab}$. Thus $K/\mathbb Q(\alpha^v)$ is Galois. All rational conjugates $z$ of $\alpha$ with $z^v=\alpha^v$ therefore belong to $K$. Each such ratio $z/\alpha$ has order dividing both $v$ and $w$, so the same conjugates occur for the exponent $\gcd(v,w)$. The two nested power fields have the same relative degree in $K$ and are equal. The relative degree over $\mathbb Q^{\rm ab}$ is $e$ at both powers, so $[\mathbb Q(\alpha^v):\mathbb Q]$ is a multiple of $e$ by the compositum formula. This proves the first divisibility in (6). The cyclotomic field of order $w$ lies in $F$, giving the second one. Finally (5) bounds $k$.

In particular, if the order of the ratio of two conjugates of the minimizing lift is a finite integer $q$, then $q\mid w$ by applying an automorphism taking one of them to $\alpha$. Thus the rate satisfies

~~~math
                   s_j\gg\varphi(q)\left(\frac{\ln(2j)}j\right)^3 .
~~~

There is a simultaneous bound on all these orders,

~~~math
                    w\ll k\ln\ln(3k)
                        \ll A_j\ln\ln(3+A_j).                        \tag{7}
~~~

Here is an elementary verification of the totient estimate. We have $w\le2\varphi(w)^2$ by multiplying the local factors. Put $y=\ln(3w)$ for large $w$. The primes above $y$ dividing $w$ have reciprocal sum at most $\log_2(w)/y=O(1)$. For the smaller primes compare the product of $(1-1/p)^{-1}$ with the product of $(1-p^{-1-1/\ln y})^{-1}$. The difference of their logarithms is at most $2\sum_{p\le y}(\ln p)/(p\ln y)=O(1)$ by the elementary prime bound and dyadic summation. The second product is at most $\zeta(1+1/\ln y)\le1+\ln y$. Thus $w/\varphi(w)\ll\ln\ln(3w)$, proving (7) by $w\le2k^2$. One can use the last bound alone for finiteness.

### All exponents at the lower rate scale

Suppose along some sequence of indices that $A_j$ stays bounded and $`1-s_{j+1}/s_j\to0`$. Then at every sufficiently late index in this sequence, for **every** choice of minimizing lift, the full gcd has exactly one nontorsion factor with multiplicity one. Moreover one of the following holds.

* Every positive power acts injectively on the distinct nontorsion roots.
* There is one integer $q$ bounded in terms of the bound on $A_j$ such that precisely the multiples of $q$ fail injectivity, among **all** positive exponents.

For the first assertion, write $`X=S_j-n_j H_{\rm full}`$ with $H_{\rm full}$ the log measure of the full gcd. For each of its nontorsion factor degrees $d_i$, the [shorter-width degree argument (6)](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess) and [two-block estimate (21)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) give

~~~math
       d_i\ll X\,s_j^{1/3}/\ln(1/s_j),\qquad
                         X\ll n_j(s_j-s_{j+1}).
~~~

The degree argument restricts the shifts of the full gcd to width $\lceil X/s_j\rceil$, as detailed in [the earlier degree comparison](the-rate-before-a-doubling-of-the-relation-length.md#charging-the-previous-maximum). Therefore $`d_i\ln(2n_j)=o(S_j)`$, since $`j s_j^{1/3}/\ln(1/s_j)`$ is bounded when $A_j$ is bounded. Test each root at $n_j$ by the [embedding upper bound (2)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact). We get

~~~math
                  S_j\le n_j H(\alpha_i)+d_i\ln(2n_j).
~~~

So every such factor has $`H(\alpha_i)\ge(1-o(1))s_j`$. Their sum with multiplicities is at most $s_j$ and one of them is the minimal polynomial of $\alpha$. This proves the assertion.

The two-block loss $`1-\ln Y_{2n_j}(\alpha)/(2S_j)`$ tends to zero by the trial at the next width. By (6)–(7) every failure of injectivity forces a failure at a divisor of $w$ in a bounded range. Indeed the relative degree counts the number of conjugates over $\mathbb Q(\alpha^v)$, and any collision of two nontorsion roots can be conjugated to one involving $\alpha$. The [uniqueness theorem for a fixed initial interval](uniqueness-of-the-first-colliding-exponent.md#statement) now proves the stated dichotomy for all exponents. It still allows one first collision, whose value can vary between indices.

## Relations at all later powers

Assume $s_j\to0$. For every sufficiently large $h$ set

~~~math
           q_h=\frac{n_h}{2\ln(2n_h)}(s_{h-1}-s_h) .
~~~

Use the indices with $q_h\ge n_h/h^7$. These include all the indices in [the retained set (12)](the-rate-before-a-doubling-of-the-relation-length.md#ordinary-decreases-and-all-later-prime-cycles). The omitted smaller decreases have summable logarithmic size since $`\ln(s_{h-1}/s_h)\ll h^{-6}/s_h\ll h^{-3}`$ by (5).

**Theorem 3.** There is an absolute $`c>0`$ such that for every nontorsion algebraic unit $\gamma$ with $H(\gamma)\le s_h$ and every nonzero integer $v$,

~~~math
       \boxed{\displaystyle
           [\mathbb Q^{\rm ab}(\gamma^v):\mathbb Q^{\rm ab}]
                        \ \ge\ c\, q_h/A_h .}                         \tag{8}
~~~

In particular, for $`1\le m\le c q_h/A_h`$ all $m$ powers beginning at one with step $\gamma^v$ are linearly independent over **every abelian extension of the rationals**, simultaneously at all later minimizing lifts. When $A_h$ is bounded the length in (8) is a constant fraction of $q_h$.

To prove this, group the rational conjugates of $\gamma$ into classes by equality modulo roots of unity. Let $r$ be the number of classes and $a$ their common size by transitivity. Take $\beta$ to be the product of the conjugates in the class containing $\gamma$. The products over the different classes form a single orbit and have no torsion quotients between distinct members, since each is the $a$-th power of a representative times a root of unity. Thus $\beta$ has degree $r$ and is a nontorsion unit, and its log measure equals $H(\gamma)$ since each class has constant modulus. This is the [class product identity](short-multiplicative-relations-and-injective-binary-readings-between-minimizers.md#orbit-counting-and-small-dimensional-subsets).

Test $\beta$ at width $u=n_h/2$ by ordinary minimality and the embedding estimate as above. It follows that

~~~math
        q_h\ln(2n_h)=u(s_{h-1}-s_h)\le r\ln(2u),
                 \qquad r\ge q_h\ge n_h/h^7.
~~~

The field $\mathbb Q^{\rm ab}(\gamma^v)$ contains $\beta^v$ since $\beta=\xi\gamma^a$ for a root of unity $\xi$. Every nonzero power of $\beta$ generates $\mathbb Q(\beta)$ over $\mathbb Q$ by absence of torsion quotients. By (1),

~~~math
       [\mathbb Q^{\rm ab}(\gamma^v):\mathbb Q^{\rm ab}]
       \ge [\mathbb Q^{\rm ab}(\beta):\mathbb Q^{\rm ab}]
       \gg r\psi(r)/s_h\gg q_h/A_h .
~~~

The last step uses eventual increase of $x\psi(x)$ by differentiation and $\ln q_h\asymp h$ from $n_h/h^7\le q_h\le n_h$. No upper bound on the degree of $\gamma$ was used. Every ordinary minimizing lift at every $l\ge h$ has log measure at most $s_l\le s_h$, proving the simultaneous assertion.

### Many coefficient directions in one prime cycle

For $l\ge h$ take any minimizing pair $`(p_l,x_l)`$, set $N=n_l$, and let $t$ be any positive divisor of $p_l-1$ with $\varphi(t)\le N/\ln N$. Choose any element $\eta$ of order $t$ in $\mathbb F_{p_l}^\times$. For all positive integers $v,m$ with

~~~math
          m\le c q_h/A_h,\qquad (m-1)v\varphi(t)\lt N^2 ,
~~~

we have the injective map

~~~math
 \boxed{\displaystyle
 (a_{ib})_{\substack{0\le i\lt m\\0\le b<\varphi(t)}}
         \ \longmapsto
       \ \sum_{i=0}^{m-1}\sum_{b=0}^{\varphi(t)-1}
                       a_{ib}\eta^b x_l^{vi}\pmod{p_l},
       \qquad 0\le a_{ib}\le\lfloor 2^{N/\varphi(t)}\rfloor .}        \tag{9}
~~~

The digits are integers. In particular all $2^{m\varphi(t)}$ binary sums on the indicated array are distinct. The assertion uses the same prime for every choice of $t,\eta,v,m$. Shrink $c$ in (8) if necessary so $m\le n_h$ by (5).

Let $\gamma$ be the minimizing lift reducing to $x_l$, of degree $d$. A place giving this reduction extends to $\mathbb Q(\gamma,\zeta_t)$ for a primitive $t$-th root $\zeta_t$, by lying over for the rings of integers. More explicitly, extend the kernel of the reduction from $\mathbb Z[\gamma]$ to a prime above it and use a residue embedding in the algebraic closure of $\mathbb F_{p_l}$. The image of $\zeta_t$ has order $t$ because all roots of $T^t-1$ stay distinct in characteristic $p_l$. By choosing a suitable primitive power we obtain a root $\zeta$ reducing to $\eta$.

Subtract two distinct arrays in (9) and replace $x_l,\eta$ by $\gamma,\zeta$. The coefficients of the resulting polynomial over $\mathbb Q(\zeta)$ are not all zero, since the first $\varphi(t)$ powers of $\zeta$ are rationally independent. By (8) its value at $\gamma^v$ is a nonzero algebraic integer. The log absolute value of its norm to $\mathbb Q$ is at most

~~~math
        \varphi(t)\left(
            d\ln\big(m\varphi(t)\,2^{N/\varphi(t)}\big)
                           +(m-1)vH(\gamma)\right)=o(N^2).
~~~

Indeed each embedding of $\mathbb Q(\gamma)$ extends at most $\varphi(t)$ times, and all conjugates of $\zeta$ have modulus one. The coefficient term is $O(dN)$ by the assumed range of $\varphi(t)$. We have $d=o(N)$ since the first $d$ powers are independent and $d\ln2\le Ns_l$, using $`d<N`$ at an ordinary minimum. The last term is at most $N^2s_l$. These estimates are uniform over $l\ge h$ as $h$ increases. A modular collision would make the nonzero norm divisible by $p_l$, whose log is greater than $(N^2-1)\ln 2$. This proves (9).

One can enlarge the digits if the degree $d$ is known. In the same ranges the upper digit limit can be replaced by $\lfloor 2^{N^2/(4d\varphi(t))}\rfloor$, since then the norm bound is at most $(N^2/4)\ln2+o(N^2)$.

The gain in (1) and (5) depends on the abelian degrees. For bounded abelian degrees and a bounded sequence of $A_j$, the all-power conclusions still allow the ordinary rate to tend to zero. The uniform exponential growth assertion remains open.
