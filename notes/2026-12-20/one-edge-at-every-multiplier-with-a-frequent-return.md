# One edge at every multiplier with a frequent return

The [averaged test with one translation](one-copy-of-the-next-power-and-the-variance-of-the-last-phase.md#one-translation) has an individual version. There is no exceptional set of primes. The order condition can be the original bit length. A short list of frequencies on one interval and **one** nonzero frequency on twice that interval force a common algebraic lift.

## A test in one prime field

Let $p$ be an $n$-bit prime and $x$ have order at least $n$. Set $L=n^8$. Let $\mu$ be the distribution of a sum of $L$ independent uniform binary sums of $1,x,\ldots,x^{n-1}$. Define

~~~math
  \begin{aligned}
       w&=\sum_{y\bmod p}\mu(y)^2,\qquad a=-\frac{\ln w}n ,
    \\ E&=\frac{L}{2w}\sum_{y\bmod p}\big(\mu(y)-\mu(y-x^n)\big)^2,
                    \qquad b=\tfrac12\ln(1+E).
  \end{aligned}
~~~

**Theorem.** For all sufficiently large $n$, at every such pair satisfying $a\le1/5$, there is a monic irreducible polynomial $P$ of a nontorsion unit, of degree $d$ and log Mahler measure $H$, with $P(x)=0\bmod p$ and

~~~math
 \boxed{\begin{aligned}
                nH+(4\ln n-O(1))d &\le na ,
             \\ H-O(n^{-6})\ \le\ b
                  &\le H+(2+o(1))\,d\ln n/n .
 \end{aligned}}                                                       \tag{1}
~~~

In particular, $b\le a$ eventually, and even $b\le H+(\tfrac12+o(1))(a-H)$. The errors are uniform in the input.

Here is a sufficient and necessary assertion **using only the finite sums**. For some $\epsilon>0$ and arbitrarily large $n$, every eligible pair at that bit length satisfies

~~~math
               w\ge e^{-n/5}\quad\Longrightarrow\quad E\ge\epsilon .  \tag{2}
~~~

We prove the equivalence below. The uniform lower bound in (2) remains open.

## Extracting a polynomial from the short rows

At width $j$ use the same $L$ and write $w_j$ for the collision probability, so $w_n=w$. In particular $w_{2n}\ge w^2$ by two independent returns. For $j=n,2n$ put

~~~math
    t_j(\xi)=\big(\langle\xi x^i/p\rangle\big)_{0\le i\lt j},
             \qquad B_j=\{\xi:\|t_j(\xi)\|_2\le n^{-3}\} ,
~~~

where the brackets center turns modulo one. By Fourier inversion $p w_j$ is the sum of the products $\prod_{i<j}\cos^{2L}(\pi\xi x^i/p)$. The part outside $B_j$ is at most $p e^{-\pi^2 n^2}$ by the Gaussian bound on the cosine. Thus $|B_j|\ge p w_j/2$ for large $n$. Both sets contain nonzero frequencies since $2a<\ln2$.

Write $W$ for the real span of the rows at width $n$ in $B_n$, of dimension $r\ge1$. Put $\Gamma=W\cap\mathbb Z^n$ and $V=W^\perp\cap\mathbb Z^n$. They are primitive complementary lattices with equal covolumes in their spans, by complementary minors of a primitive basis or by projecting $\mathbb Z^n$ onto $W$ and using duality. By [the frequency volume inequality (5)](entropy-and-the-volume-of-a-short-frequency-set-in-a-prime-cycle.md#the-two-determinants), with $Q=n^{-6}I_W$,

~~~math
       |B_n|\det\Gamma\le p(Cn^{-3})^r,\qquad
                 \ln\det V+(3\ln n-O(1))r\le na .                    \tag{3}
~~~

For clarity, the short rows lie in the lattice $\Gamma+\mathbb Z t_n(\xi_0)$ of covolume $\det\Gamma/p$ for any nonzero $\xi_0\in B_n$. After dilation by $n^3$ they span $W$ and have length at most one, so the dilated lattice has covering radius at most $\sqrt r/2$ by successive rounding in a basis of independent short rows. Comparing the disjoint Voronoi cells with a ball of radius $1+\sqrt r/2$ gives the stated bound.

In particular $r=O(n/\ln n)$ and $V$ has positive rank. View its members as polynomials of degree below $n$. Let $R$ be their primitive gcd over the rationals, taken with positive leading coefficient. We claim $R(x)=0\bmod p$ even though taking a polynomial gcd need not in general preserve vanishing in a residue field.

Indeed choose one nonzero $\xi\in B_{2n}$. All its consecutive subwords of length $n$ are short rows at width $n$, with frequencies multiplied by powers of $x$. The real word $t_{2n}(\xi)$ therefore annihilates the shifts by $0,\ldots,n$ of every element of $V$. Their rational span contains $R$. To see this divide an integral basis of $V$ by $R$ and choose a quotient $A$ of largest degree. For nonconstant $A$, the other quotients generate the whole ring modulo $A$, as the gcd is one. Express $1$ modulo $A$ using multipliers of degree below $\deg A$, and then subtract a multiple of $A$ to obtain $1$ exactly. All products after restoring $R$ have degree below $2n$ and use only shifts of degree below $n$ in their multipliers. For constant $A$ no reduction is needed. Thus the real pairing with $R$ vanishes, and taking it modulo one proves the claim.

Take a primitive irreducible factor $P$ of $R$ vanishing at $x$. Its degree $d$ is at most $r$ since $V$ has rank $n-r$ and consists of multiples of $P$. Also

~~~math
                    (n-r)H\le\ln\det V .
~~~

Choose an integral basis in echelon form with increasing last positions. Each orthogonal residual remains a real multiple of $P$ and retains its leading coefficient, which is an integer multiple of the leading coefficient of $P$ by Gauss's lemma. The quotient therefore has leading coefficient of magnitude at least one. Jensen and Parseval bound the coefficient norm of the residual below by $e^H$.

Combining with (3) gives $H\le1/5+o(1)$ and

~~~math
                         nH+(3\ln n-O(1))d\le na .                  \tag{4}
~~~

Since $e^H<2$ and the factor is not $T$, both extreme coefficients are units. The factor cannot be cyclotomic. Indeed if its order is $s$, then $s\ge n$ and
$\varphi(s)\gg s/\sqrt{\ln(2s)}$. To see the latter bound arrange the distinct primes in increasing order. After the first, the $j$-th is at least $2j-1$, so the product of $p/(p-1)$ over these primes is at most a constant times the square root of their number, which is at most $\log_2 s$. This would contradict $d=O(n/\ln n)$.

## Exact transfer and the stronger rank charge

Let $\beta$ be a root of $P$. For any integer polynomial $A$ of degree at most $n$ and coefficient sum in absolute value at most $n^9+1$, the absolute norm of a nonzero $A(\beta)$ is at most

~~~math
             (n^9+1)^d e^{nH}
                        \le \exp(3na+o(n))\lt p
~~~

by (4) and $3/5<\ln2$. Thus $A(x)=0\bmod p$ if and only if $A(\beta)=0$. In particular this applies to every difference in $w$ and to the difference after subtracting the single power $x^n$ in the expression for $E$.

The [rank contribution (4) for one factor](the-mahler-infimum-from-two-consecutive-common-root-probabilities.md#a-single-factor-and-a-pair-of-factors) applied to $w$ now gives $nH+(4\ln n-O(1))d\le na$. Also the [Gaussian lower comparison for one translation](one-copy-of-the-next-power-and-the-variance-of-the-last-phase.md#a-finite-comparison-at-an-individual-reduction) gives $E\ge e^{2H}-1-O(n^{-6})$. Indeed the requisite transfer at zero and one has just been proved, $H<1/3$, and $w\ge e^{-n/5}$ bounds the normalization. These are the only ingredients of that lower comparison.

## The upper bound on the edge

We spell out the parameters for the [deterministic last coordinate argument](one-copy-of-the-next-power-and-the-variance-of-the-last-phase.md#a-deterministic-last-coordinate), since the present degree bound allows $d\ln n$ comparable to $n$. Use $m=\lfloor n/2\rfloor$ and all nonzero multiples of $P$ of degree below $m$ and height at most $k=\lceil(\ln n)^2\rceil$. The list contains a ternary polynomial. The log binary count at $\beta$ is at most

~~~math
               mH+d\ln(6(1+m))
                        \le m\big(H+(\tfrac12+o(1))(a-H)\big)
                        < m\ln2.
~~~

Let $R_1$ be the monic gcd of this list. It has unit ends. On $\max_{i<n}|\langle \xi x^i/p\rangle|\le n^{-3}$ the next turn is at most $m n^{-3}$ in absolute value by the ternary word. Every fitting shift of every listed relation annihilates the turns over the reals, by integrality and $2km n^{-3}<1$.

Their shifts span all multiples of $R_1$ of degree at most $n$. Indeed after dividing out $R_1$ the maximal quotient degree is $b_0\le m-1-\deg R_1$. Reduce modulo one such quotient as in the proof of (3). Products representing a residue have degree below $2b_0\le n-\deg R_1$, so the lifted representation fits even at this larger choice of $m$. This includes multiplication by arbitrary fitting shifts of the listed words, which still annihilate the turns. If a word has smaller degree than $m-1$, use its actual degree to determine its last fitting shift.

Take the least coefficient norm $e^\lambda$ of a monic real multiple of $R_1$ of degree $n$. Compare a word of length $m$ and digits $`\mathop{\mathrm{Binomial}}(2k,1/2)-k`$ at $P$ and $R_1$. The vanishing events coincide by the definition of the list. The same embedding and Gram comparison gives

~~~math
                \Phi_{\pi^2 k}(\lambda)
                           \le H+\frac dm\ln(6(1+mk))
                           \le H+(2+o(1))\frac{d\ln n}n .
~~~

This upper bound is at most $1/5+o(1)$, so $\lambda\le1$ eventually and the Gaussian truncation error is smaller than every inverse power of $n$. We conclude $\lambda\le H+(2+o(1))d\ln n/n$.

The least multiple gives the real prediction of the next turn with squared coefficient norm $e^{2\lambda}-1$. The [sine estimate and upper comparison](one-copy-of-the-next-power-and-the-variance-of-the-last-phase.md#bounding-each-linear-combination-before-the-last-site) use only this prediction on the small-turn event and its bounded norm. Hence $E\le e^{2\lambda}-1+O(n^{-4})$, proving (1).

## The limiting minimum at a single bit length

Let $h$ be the infimum of log Mahler measures over nontorsion units. Then

~~~math
                    \boxed{\displaystyle
                   \lim_{n\to\infty}\min_{p,x:\ a\le1/5} b=h .}       \tag{5}
~~~

Take the same prime and order constraints as in the test. The [degree-ten example](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure) gives $h<1/5$. For any fixed unit of log measure $H_0<1/5$ there are [eligible reductions at each sufficiently large bit length](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question). At those reductions $a\le H_0+o(1)$ by the embedding lower bound on the collision probability at the unit, since reducing can only add collisions. Thus the minimum exists eventually and has upper limit at most $H_0$ by $b\le a$. Take $H_0$ down to $h$. The lower bound follows from (1) at every eligible input. This proves (5) and the equivalence of (2) to a positive gap.

The frequent-return cutoff is essential to the argument. For example if $\mu$ is close to uniform, a translation may have small cost just because it preserves that uniform distribution. Here $w$ is exponentially larger than $1/p$. The proof allows an arbitrary prime and order in the indicated range, including the smallest eligible orders.
