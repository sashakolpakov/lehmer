# One cyclic group where nonunit binary differences detect the full rate

For each length $n$ there is a deterministic cyclic group $\mathbb Z/m_n\mathbb Z$ and one multiplier $t_n$. Independently choose two fair binary words $U,V$ of length $n$ and form their ordinary subset sums at this multiplier. The event to count is

~~~math
                \gcd\big(m_n,U(t_n)-V(t_n)\big)>1 .                     \tag{1}
~~~

No prime or multiplier is sampled. The same group is used for every word pair. Write $P_n$ for the probability in (1). Then $-n^{-1}\log P_n$ tends to the infimum of the ordinary collision exponents at nontorsion algebraic units. In particular a bound $P_n\le e^{-cn}$ for one $c>0$ on even one unbounded sequence of lengths would give the full uniform cyclic subset-sum bound. The construction also measures the worst **support** exponent separately, and almost every pair counted by (1) collides at exactly one of the marked polynomials, in a quantitative relative sense.

One equivalent problem in this group asks for a list of exponentially many length-$`n`$ binary words for which **every pair of sums differs by a unit modulo $m_n$**. An explicit list of subexponential rate and a stronger existence bound are given below. A fixed positive rate remains open. [Binary collision exponent and finite-field transfer](../2026-12-14/the-exact-exponential-rate-of-a-gcd-with-one-short-random-word.md) · [Ordinary subset-sum formulation and the original prime widths](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md) · [Published broader-width finite-field equivalence, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## The modulus and the exact integer identity

Take any integer $3\le k\le n$. Make the list $\mathcal Q_k$ of all distinct monic noncyclotomic irreducible factors of the nonconstant polynomials

~~~math
              1+\sum_{j=1}^{k-1}e_jX^j,\qquad e_j\in\{-1,0,1\}.
~~~

These include all trimmed signed relations of width at most $k$, up to sign. Every listed polynomial has constant coefficient $\pm1$ and all its roots have modulus strictly below two, by leading-term domination in the signed polynomial. Set $F=\prod_{Q\in\mathcal Q_k}Q$. The following closed formula uses a large factorial to give a simple proof. For $k=O(\log n)$ a separate construction gives the identical collision graph with a squarefree modulus of polynomial bit length and exactly one prime per polynomial. Use degree cutoff $k-1$ in that construction. [Small squarefree realization](short-signed-factors-in-one-squarefree-cyclic-group-of-polynomial-bit-length.md)

~~~math
      B=4^{kn^2},\qquad t=1+|F(1)|B!,\qquad
      m_Q=\left|\frac{Q(t)}{Q(1)}\right|,\qquad m=\prod_Q m_Q .
~~~

There are no roots of unity in the list, so $F(1)\ne0$. All these quantities are integers. Indeed $Q(t)/Q(1)\equiv1\pmod{B!}$, since $Q(1)$ divides $F(1)$. Also $m_Q>1$ since $|Q(t)|\ge(t-2)^{\deg Q}$ and $|Q(1)|\le3^{\deg Q}$. Every prime factor of $m$ exceeds $B$, and $t$ is a unit modulo $m$ since $Q(0)=\pm1$.

For any two binary words of length $n$, put $W=U-V$. There is an **exact equality of integers**

~~~math
               \gcd(m,W(t))=\prod_{Q\in\mathcal Q_k:\,Q\mid W} m_Q.    \tag{2}
~~~

If $Q\nmid W$, their nonzero resultant has absolute value at most $4^{kn}$ because their roots have modulus less than two and their leading coefficients have magnitude one. Constant and monomial differences also satisfy the bound. Any prime dividing both $m_Q$ and $W(t)$ would divide that resultant, an impossibility. If $Q\mid W$ then $m_Q$ divides $W(t)$. Distinct factors of $F$ have a nonzero resultant bounded by $4^{k^2}$, so their blocks $m_Q$ are pairwise coprime. These facts prove (2), also for $W=0$. Further, at **every** prime divisor $p$ of $m$, the multiplicative order of $t\bmod p$ exceeds $n^2$. Otherwise some $Q$ and $X^j-1$ with $1\le j\le n^2$ would have a common root there, although their nonzero resultant has magnitude at most $3^{k n^2}$.

## Two limiting exponents in the same cyclic group

For a nontorsion unit with minimal polynomial $Q$, let $q_n(Q)=\Pr(Q\mid U-V)$ and let $Y_n(Q)$ count its ordinary binary sums. Put

~~~math
 h_2(Q)=\inf_{n\ge1}-n^{-1}\log q_n(Q),\qquad
 s(Q)=\inf_{n\ge1}n^{-1}\log Y_n(Q).
~~~

Both infima are limits, by concatenating equal words for the probability and splitting words for the support. Write $\gamma=\inf_Q h_2(Q)$ and $`s_*=\inf_Q s(Q)`$ over all nontorsion units. If there is no signed relation, both rates equal $\log2$. Otherwise $Q$ eventually appears in the short list. Now take $k=k(n)\to\infty$ with $k=o(n)$, for example $k=\max(3,\lfloor\log_3 n\rfloor)$ for $n\ge3$. For the cyclic pair $m_n,t_n$ just constructed,

~~~math
 \lim_{n\to\infty}\frac{-\log P_n}{n}=\gamma,\qquad
 \lim_{n\to\infty}\frac1n\log
   \min_{p\mid m_n,\ p\ {\rm prime}}
      \#\{U(t_n)\bmod p:U\in\{0,1\}^n\}=s_* .                          \tag{3}
~~~

In the support count the word denotes its coefficient polynomial. By (2) each individual prime coordinate has precisely the endpoint partition for its $Q$, including all fiber sizes. The first formula follows from
$\max_{Q\in\mathcal Q_k}q_n(Q)\le P_n\le |\mathcal Q_k|e^{-n\gamma}$ and $|\mathcal Q_k|\le k3^k$; for the opposite rate bound keep each fixed $Q$ eventually present. For the second, every normalized log support is at least $`s_*`$, and each fixed source with a signed relation appears at every sufficiently late stage. The golden ratio supplies a source of rates less than $\log 2$.

Let $L_n$ be the maximum size of a binary word list with all pairwise differences of its sums units modulo $m_n$. On the graph of words joined by a nonunit difference, a vertex preceding all its neighbors in a random ordering is in an independent set. Summing the reciprocal closed-neighborhood sizes and applying Cauchy–Schwarz gives $L_n\ge1/P_n$, since the sum of those sizes is $4^nP_n$. Every such list projects injectively at every prime factor. Thus

~~~math
 \gamma\le\liminf_n n^{-1}\log L_n\le\limsup_n n^{-1}\log L_n\le s_* .
~~~

Positivity of the two outside rates is equivalent by the binary atom and embedding bounds. This proves the single-list criterion. There is a deterministic list at each finite $k$: allow exactly the bits at positions divisible by $4k$ to vary. Dimitrov's house bound supplies for each $Q$ a conjugate $z$ with $|z|^{4k}\ge2$. Leading-term domination separates all words on those positions at every such $Q$ and hence in every prime coordinate. This gives $L_n\ge 2^{\lceil n/(4k)\rceil}$. [Dimitrov's theorem](https://annals.math.princeton.edu/articles/22975) · [Binary atom and support comparison](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md)

## Relative frequency of collisions at more than one polynomial

Take $k\to\infty$ with $k=O(\log n)$. Write $u_k=\min_{Q\in\mathcal Q_k}\log M(Q)$ and let $J$ be the number of blocks $m_Q$ dividing $W(t)$. In the squarefree realization $J$ is simply the number of distinct primes in the gcd. For some absolute $c>0$ and all sufficiently large $n$,

~~~math
 \Pr(J\ge2\mid J\ge1)\le e^{-c n u_k},\qquad
 P_n=\left(1+O(e^{-c n u_k})\right)\sum_{Q\in\mathcal Q_k}q_n(Q).     \tag{4}
~~~

This holds even if $\gamma=0$. At a minimizing source, the standard embedding count gives $Y_n(Q)\le(8n)^k e^{nu_k}$. Hence $P_n\ge (8n)^{-k}e^{-nu_k}$. A collision at distinct $Q,S$ makes $QS\mid W$. The atom estimate for a monic polynomial of log measure $H$ gives probability at most $e^{-nI(H)}$ for a binary difference to be divisible by that polynomial. The increasing continuous function $I$ satisfies $I(v)/v\to1$ at zero and $I(v)>v/2$ for $0<v\le\log3$. For $k\ge11$ the degree-ten example gives $u_k<\log(6/5)$. Compactness therefore gives $I(2u_k)-u_k\ge c_0 u_k$ with absolute $c_0>0$. Summing at most $|\mathcal Q_k|^2$ pair probabilities bounds both $\Pr(J\ge2)$ and $\mathbb E[J]-P_n$. The logarithm of the prefactors is $O(k\log n)$, which is $o(nu_k)$ by the effective degree bound for log measure. Division proves (4). [Atom estimate for reducible moduli](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Embedding count](the-exponential-rate-of-a-large-gcd-of-random-digit-words.md) · [Voutier's effective bound](https://arxiv.org/abs/1211.3110)

The same estimates and the bounded-degree height bound give $L_n\ge\exp(c'n(\log\log k/\log k)^3)$ for large $k=O(\log n)$: use $P_n\le |\mathcal Q_k|e^{-n I(u_k)}$ and $L_n\ge1/P_n$. Even after multiple hits have been removed by (4), the total probability of a single hit still needs a uniform exponential upper bound.

## An eight-position example

At $k=3$ the two factors are $Q_-=X^2-X-1$ and $Q_+=X^2+X-1$. For $n=8$ one can take the small cyclic group of order $64769=239\cdot271$ and multiplier $16$. Indeed $Q_-(16)=239$ and $Q_+(16)=271$. The orders of $16$ at these primes are respectively $119$ and $135$. Direct enumeration of the $256^2$ ordered pairs gives

| gcd of the difference with $64769$ | Ordered pairs |
| --- | ---: |
| 1 | 63968 |
| 239 | 656 |
| 271 | 656 |
| 64769 | 256 |

The equality partitions at the two primes agree with their native partitions at this width, as can also be verified by reducing the $256$ binary coefficient polynomials modulo $Q_-$ and $Q_+$. There is a reason for the last row of the table at *every* width of the general construction for $k=3$. If $W$ vanishes at both $\varphi=(1+\sqrt5)/2$ and $-\varphi$, its even and odd parts each vanish separately at $\varphi^2>2$. Neither signed part can do so unless it is zero. Thus $\Pr(J\ge2)=2^{-n}$ exactly, and $P_n=2q_n(Q_-)-2^{-n}$ by reflection symmetry of the fair differences. [Exact check of all 65,536 pairs](verify_cyclic_nonunit_differences.py)

## How many bits does one simultaneous cyclic realization require?

The compact construction has $\log_2 m=O(n k^3 3^k)$ for $k=O(\log n)$. In particular one may take $k\to\infty$ so slowly that $\log_2 m\le n g(n)$ eventually for any prescribed $g(n)\to\infty$, while retaining both limits (3). There is an intrinsic cost to realizing **all** the partitions at prime divisors of the same modulus. Every such realization, with one multiplier for the whole list, satisfies

~~~math
                     \log_2 m\gg n\,3^k/k                              \tag{5}
~~~

for all sufficiently large $k\le n$. Thus even the exponential dependence on $k$ in the construction has the correct base.

Put $d=k-1$. Over $\mathbb F_3$, take the monic irreducibles of degree $d$ congruent to $1-X-X^2-X^3-X^4\pmod {X^5}$. This residue is a unit. The prime polynomial theorem in arithmetic progressions at fixed modulus counts $(1+o(1))3^d/(162d)$ such irreducibles, since the unit group modulo $X^5$ has order $3^5-3^4=162$. Take the reciprocal of each and lift its coefficients uniquely into $`\{-1,0,1\}`$. The resulting $Q$ is monic, has constant term one, and is irreducible over $\mathbb Q$ by its reduction. Its leading four lower coefficients are all $-1$. At $y=3/2$,

~~~math
       Q(y)/y^d\le 1-\sum_{i=1}^4y^{-i}
                          +\sum_{i>4}y^{-i}
                  =\frac{y-2+2y^{-4}}{y-1}<0 .
~~~

It has a real root $\alpha>3/2$. In particular it belongs to $\mathcal Q_k$, and its even positions alone give $2^{\lceil n/2\rceil}$ distinct sums since $\alpha^2>2$. Different such irreducibles yield different length-$`n`$ partitions: the signed relation $Q$ itself distinguishes its partition from every other one, and fits within the first $k$ positions. A single multiplier at a given prime realizes at most one of these partitions. Each required prime has at least $2^{\lceil n/2\rceil}$ elements to hold its endpoints. Multiplying the distinct primes proves (5). [Prime polynomial theorem in progressions, Theorem 2](https://nyjm.albany.edu/j/2004/10-2.pdf#page=3)
