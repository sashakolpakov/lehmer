# Every coset and many targets with simultaneous Hasse readings

## One test with a common domain

Take an odd prime $p$, $`N=\lceil\log_2 p\rceil`$, $`V=\{0,\ldots,N-1\}`$ and $x$ of order at least $N$ in the prime field. Fix an integer $t\ge16$. For sufficiently large $N$ put

~~~math
        b=\lfloor N/t\rfloor,\qquad k=\lfloor b/t^2\rfloor,\qquad
        L=\lfloor N^{1/5}\rfloor .
~~~

Choose $J$ uniformly among the $b$-subsets of $V$, and independently choose a uniform $k$-dimensional subspace $C$ of $`\mathbb F_2^J`$. Identify subsets with their binary words. Require all nonzero words of $C$ to have weights in $[(1/2-1/t)b,(1/2+1/t)b]$.

We ask for an exceptional set $E\subseteq V\setminus J$ of at most $N/t^2$ sites with the following property. Choose **any** set $T\subseteq V\setminus(J\cup E)$ of at most $t$ sites and, separately for every vector $`\epsilon\in\{0,\pm1\}^T`$, **any** coset $`D_\epsilon`$ of $C$. There must be one domain $`U\subseteq\mathbb F_2^J`$ of size at least $(1-1/t)2^b$ and injections $`f_\epsilon:U\longrightarrow\mathbb F_2^J`$. For every $u\in U$ and every $\epsilon$, write $`v=f_\epsilon(u)`$ and form the integer polynomial

~~~math
        F(X)=\sum_{j\in J}(u_j-v_j)X^j
                          -\sum_{j\in T}\epsilon_j X^j .
~~~

Require all of

~~~math
 \boxed{\begin{aligned}
       u+v&\in D_\epsilon &&\text{in the binary space},
       \\ (X-x^a)^t&\mid F(X) &&\text{over }\mathbb F_p,\quad 1\le a\le t,
       \\ (X^\ell-1)^L&\mid F(X) &&\text{over }\mathbb Z,\quad 1\le\ell\le L .
 \end{aligned}}                                                        \tag{1}
~~~

Thus all the partners for as many as $3^t$ different signed targets must exist on the **same** source words. The domain may depend on the chosen targets and cosets. The exceptional set must work before either choice. The second line records the vanishing of the first $t$ Hasse derivatives, starting with the value itself, at every indicated power.

Let $`P_t(p,x)`$ be the probability of passing the test, including the weight condition.

**Theorem.** The following two implications hold.

* If the ordinary binary subset sums grow uniformly exponentially, then for every sufficiently large fixed $t$, the supremum of $`P_t(p,x)`$ over eligible inputs of bit length $N$ tends to zero as $N$ tends to infinity.
* If uniform growth fails, then for **each** fixed $t\ge16$ there are arbitrarily large inputs of order greater than $p^{1/3}$ with $`P_t(p,x)\ge1-1/t`$. We can require that every nonempty integer relation on the $N$ powers have cost greater than $2t$, with cost the sum of absolute coefficients. On the constructed inputs every polynomial in (1) also has a zero of multiplicity at least $t$ at each of the first $t$ powers of one nontorsion algebraic unit in characteristic zero, unless it vanishes identically.

Consequently, to prove uniform growth it suffices to exclude the second conclusion along any unbounded sequence of $t$. This exclusion remains open. A [stronger version on the original prime](#a-growing-depth-on-the-original-prime) increases the number of powers and the derivative depth to the inverse fifth root of the ordinary rate. The statement adds restrictions to the [binary space test](matching-with-a-small-binary-space-of-allowed-changes.md#one-probability-at-a-prescribed-dimension) and permits choosing the targets after seeing the sample.

### What the integer tests force

Write $`F(X)=\sum_j c_j X^j`$. For each modulus $\ell$ the third line of (1) is equivalent to

~~~math
       \sum_{j\equiv r\bmod\ell}
                   c_j\binom{(j-r)/\ell}{s}=0
            \quad(0\le r<\ell,\ 0\le s\lt L).                             \tag{2}
~~~

Indeed group by the residue $r$, writing $`F=\sum_{r<\ell} X^r F_r(X^\ell)`$, and expand $`F_r`$ at one. The remainder after terms of order at least $L$ are removed has degree below $\ell L$, and distinct residue classes occupy disjoint positions. In particular every residue class meeting the support of $F$ must meet it in at least $L+1$ sites, by the Vandermonde determinant on the distinct quotients $(j-r)/\ell$ in the binomial basis.

On the inputs with no short relation, if $\epsilon\ne0$ and $`D_\epsilon=C`$, every partner changes between $(1/2-1/t)b$ and $(1/2+1/t)b$ sites. Indeed the target has nonzero ordinary reading, so the binary change is a nonzero word of $C$. Distinct signed targets also have distinct ordinary readings since their differences have cost at most $2t$.

## Small joint support and all targets

Here is a finite estimate that does not use an algebraic lift. Record the remainders of a polynomial in all the rings in (1), and write $`w_j`$ for the joint reading of $X^j$. Multiplication by $X$ is an automorphism in every ring. In the integer rings the defining polynomials have unit constant terms, and in the prime field $x^a$ is nonzero. Let $S$ be the log in bits of the number of joint readings of all binary words on $V$. On a given $J$ let $`\mu_J`$ be the law of the reading of a uniform word on $J$. Write

~~~math
            d_i(J)=\|\mu_J-\tau_{w_i}\mu_J\|_{\rm TV}
                         \qquad(i\notin J)
~~~

for the total variation distance to its translate. Uniformly in $i$,

~~~math
               \mathbb E[d_i(J)\mid i\notin J]\ll\sqrt{S/b}.           \tag{3}
~~~

To prove this take an independent mask of density $q=b/(2(N-1))$. On any consecutive interval of length $l\le N$ let $`A_l`$ be the expected entropy in bits of the uniform subset reading given the mask. Translation of the interval applies an invertible map to the reading, so the position of the interval does not matter. We have $`A_0=0`$ and $`A_l\le S`$ by inclusion of supports. The increments $`A_l-A_{l-1}`$ are nonincreasing. Indeed the increment is $q$ times the expected mutual information of a forced fair bit at one endpoint with the sum of that bit and the sampled noise on the other sites. Keeping the endpoint fixed and adding another independent noise site can only lower the information. Either choice of endpoint gives the same increment.

Use the longer of the two intervals ending or starting at $i$, so $l\ge N/2$. The expected mutual information for the forced bit with all the other $N-1$ sites available at density $q$ is at most

~~~math
                    (A_l-A_{l-1})/q\le S/(ql).
~~~

For a fair bit and two conditional output laws at total variation distance $`d_0`$, the information in bits is at least $`d_0^2/(2\ln2)`$ by Pinsker applied to either conditional law and their average. This gives the desired bound for the independent mask by Cauchy–Schwarz. Its size is at most $b$ with probability at least $1/2$ by Markov. Couple masks of all sizes by prefixes of one random order. Adding sites decreases the distance by convolution, so the average distance at size $b$ is at most twice the independent-mask average. This proves (3).

Choose

~~~math
                           \eta=1/(4\cdot3^t t^2).
~~~

By (3) and Markov, except with probability $O(t^2\eta^{-1}\sqrt{S/b})$, at most $N/t^2$ sites off $J$ have $`d_i(J)>\eta`$. Use these as $E$. For every allowed $T$ and $\epsilon$, the distance of $`\mu_J`$ from its translate by $`\sum_{j\in T}\epsilon_j w_j`$ is at most $t\eta$ by the triangle inequality and symmetry under reversing a shift.

For a uniform binary word on $J$ let $\nu$ denote the joint law of its reading and its coset in the quotient by $C$. Write $\lambda$ for uniform probability on that quotient. The [random space estimate (4)](matching-with-a-small-binary-space-of-allowed-changes.md#a-single-random-space-works-for-all-cosets) applies to any deterministic reading with at most $2^S$ values. Thus

~~~math
                \mathbb E_C\|\nu-\mu_J\otimes\lambda\|_{\rm TV}
                         \le 2^{(S-k)/2}/2 .
~~~

Except with probability at most $2^{(S-k)/2}/(2\eta)$ this distance is at most $\eta$. On that event every requested translation of $\nu$, by the signed target and the chosen coset, has distance at most $(t+2)\eta$ from $\nu$. This holds simultaneously since the uniform quotient law is unchanged by every coset shift.

For any one choice of $T$ and the entire coset list, in each source fiber take the minimum of its size and all the required partner fiber sizes. The words so retained can be injected into the corresponding partner fibers separately for each target, since translation is bijective on the pairs of readings. The lost fraction is at most the sum of the individual total variation distances, hence at most $3^t(t+2)\eta\le 1/t$. This gives the common domain in (1).

The probability of a weight violation in $C$ is at most $2^{k+2}\exp(-2b/t^2)$ by the binomial tail bound on each uniform nonzero word and the union bound. We have proved

~~~math
       1-P_t(p,x)\ll
            t^2\eta^{-1}\sqrt{S/b}
              +\eta^{-1}2^{(S-k)/2}
              +2^{k+2}\exp(-2b/t^2).                                 \tag{4}
~~~

## A growing depth on the original prime

A stronger finite version works at every sufficiently small ordinary rate, with the original $p,N,x$. Write

~~~math
         s=\frac1N\ln\#\left\{\sum_{j\in A}x^j\bmod p:A\subseteq V\right\},
         \qquad R=\lfloor s^{-1/5}\rfloor .
~~~

For every integer $16\le t\le\ln(1/s)/32$, keep all the requirements, replacing the prime-field line in (1) by

~~~math
         F\in (p,X-z_a)^R\subseteq\mathbb Z[X]
             \qquad (1\le a\le R),\qquad z_a\equiv x^a\pmod p .         \tag{5}
~~~

The test passes with probability at least $1-O(s^{1/32})$. The ideal is independent of the chosen integer representative. In particular every partner preserves the requested shift at all these powers with every derivative of index $`j<R`$ taken in the Hasse sense modulo $p^{R-j}$. Indeed expansion in $`X-z_a`$ identifies this condition with ideal membership. It holds simultaneously for every integer lift $`z_a`$.

To prove this, use (4) with the enlarged joint reading. Multiplication by $X$ is still invertible in each new quotient, since $`z_a`$ is invertible modulo $p^R$ and $`X-z_a`$ is nilpotent. At any multiplier $y$ with small ordinary log count per site, the [derivative upper bound (1)](../2026-12-18/derivative-upper-bounds-from-ordinary-sums-and-their-square.md) bounds the log count modulo $(p,X-z)^R$, for $z$ representing $y$, by an absolute constant times $R^2$ times the ordinary log count. Indeed the extra parameter there is bounded by an absolute constant since $u(1+\ln(1+\ln(2/u))+\ln(2/u))$ is bounded for $`0<u\le2`$.

At $y=x^a$ the ordinary log count is at most $aNs$ by padding to length $aN$ at $x$ and splitting into $a$ intervals of length $N$. Thus the derivative estimate applies to all the required powers since $Rs\to0$. For the integer moments use (2), each between zero and $N^L$ for an ordinary binary word, with $O(L^3)$ moments altogether. In bits the combined log count satisfies

~~~math
        S/N\ll R^4s+N^{-1/5}\ln N\ll s^{1/6},
~~~

using $Ns\ge\ln2$. Therefore $S\le k/2$ for small $s$, since $k\asymp N/t^3$. The first term of (4) is at most

~~~math
             C t^{9/2}3^t s^{1/12}
                  \ll s^{1/32},
~~~

as $1/12-(\ln3)/32>1/32$. The other two terms decay faster than any fixed power of $s$ since $N\ge(\ln2)/s$ and $t\le\ln(1/s)/32$. This proves the asserted test bound. In this version $R\ge t$ for all sufficiently small $s$, so it implies (1) at those inputs.

## Realizing the small joint support

Assume failure of uniform exponential growth. Fix $t$. By the [single prime power construction](one-prime-power-to-remove-short-relations.md#consequences-in-a-prime-cycle) we can take a nontorsion algebraic unit $\beta$ with $H=\ln M(\beta)$ arbitrarily small, having no nonzero integer polynomial relation of cost at most $2t$. Take [arbitrarily long reductions](../2026-12-22/what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) with order above $p^{1/3}$. The reduction sends $\beta$ to $x$. Put $d=\deg\beta$ and require $`tH<(\ln2)/2`$.

For each $1\le a\le t$, the values of the first $t$ Hasse derivatives of a binary polynomial at $\beta^a$ are algebraic integers in $\mathbb Q(\beta)$. For derivative index $`0\le r<t`$ the absolute value at embedding $\sigma$ is at most

~~~math
              N^{r+1}\max(1,|\sigma(\beta)|)^{aN}.
~~~

This follows immediately by summing the terms $\binom jr\sigma(\beta)^{a(j-r)}$ with $j\ge r$. The embedded ring of integers is a fixed lattice with one coordinate at each real place and one plane at each complex place. The number of lattice points in this box is at most

~~~math
                  C_\beta N^{d(r+1)}\exp(aNH).
~~~

Indeed the radii are at least one. Enlarge the box by a fixed bounded fundamental cell and compare volumes, counting a complex radius twice in the product. Reduction gives the corresponding Hasse derivatives at $x^a$, so multiplying these bounds over $a,r$ bounds the prime readings. Conversely a nonzero derivative of a difference polynomial in (1) has absolute norm at most

~~~math
                   N^{td}\exp(tNH)\lt p
~~~

for all sufficiently large $N$ on this sequence, since its coefficients before differentiation have magnitude at most one. Its reduction cannot vanish. Thus all the asserted derivative equalities lift. The same norm bound with $2t$ replacing $N^t$ preserves absence of short integer relations on the prime list.

Each moment in (2) for an ordinary binary word lies between zero and $N^L$. There are $`L\sum_{\ell\le L}\ell=O(L^3)`$ such moments. Consequently, in bits,

~~~math
            \frac SN\le
               \frac{tH}{\ln 2}\sum_{a=1}^t a
                    +O_{\beta,t}\left(\frac{\ln N}{N}\right)
                    +O\left(\frac{L^4\ln N}{N}\right).                \tag{6}
~~~

The last term tends to zero by the choice of $L$. At fixed $t$ take $H$ so small that the first term in (4) is eventually below $1/(2t)$ including its implied constant, and $S\le k/2$. This is possible by (6) since $b/N\to1/t$ and $k/N\to1/t^3$. The other two terms then tend to zero, proving the second assertion of the theorem.

## The bound under uniform growth

Suppose the ordinary subset sums have size at least $\exp(cN)$ for all sufficiently large eligible inputs with a fixed $c>0$. Their largest dissociated size $m$ then satisfies $m\ge c' N$ by the [binary Sauer bound](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail). Choose a uniform target $i$ outside $J$. Conditional on passing the test, the chance it is outside the exceptional set is at least $1-N/(t^2(N-b))\ge1/2$. There one may use the single target $x^i$ and the coset $C$. Because the target is nonzero, every changed support is a nonzero codeword. This gives a matching of at least half the words using at most $2^k$ supports, each changing at least $b/3$ positions.

The joint law of $i,J$ is equivalently given by choosing the target first and sampling off it. By the [upper bound for the restricted matching probability](matching-with-a-small-binary-space-of-allowed-changes.md#one-probability-at-a-prescribed-dimension) with parameters $1/t$ and $1/t^2$,

~~~math
                 P_t(p,x)\le 2(C_0 b/m)^{c_1 b}
~~~

for absolute constants $`C_0,c_1>0`$. This tends uniformly to zero for every sufficiently large fixed $t$, proving the first assertion.
