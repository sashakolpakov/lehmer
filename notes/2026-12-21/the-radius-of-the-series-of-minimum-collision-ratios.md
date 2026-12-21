# The radius of the series of minimum collision ratios

## A series with finite rational coefficients

Take independent uniform binary polynomials $f,g$ on positions $0,\ldots,m-1$. For a prime $p$ and nonzero $x$ modulo $p$ put

~~~math
     C_a=\Pr\{(T-x)^a\mid f-g\text{ over }\mathbb F_p\}.
~~~

Include identical pairs. For each integer $k\ge2$ form a power series

~~~math
    \begin{aligned}
    D_k(m)&=\min_{p,x}\frac{C_k}{C_1^k},\qquad
    \mathcal D_k(z)=\sum_{m\ge1}D_k(m)z^m,
    \\ n&=\lceil\log_2p\rceil>4m^2,\qquad
                   \mathop{\mathrm{ord}}_p(x)\ge n .
    \end{aligned}                                                       \tag{1}
~~~

This restricts the prime size in the [collision test](zeros-of-the-generating-polynomial-for-binary-collisions.md#a-dichotomy-in-one-prime-cycle). Each coefficient is a positive rational given by a finite calculation below. For a fixed $m$ the same minimum holds at **every sufficiently large bit length** $n$, restricting to primes at that length. The threshold for this last assertion may depend on $m$.

**Theorem.** Write $\rho_k$ for the radius of convergence. Then

~~~math
  \boxed{\displaystyle
       \rho_k=\lim_{m\to\infty}D_k(m)^{-1/m}
                     =\sup_{m\ge1}D_k(m)^{-1/m}.}                      \tag{2}
~~~

In particular $\mathcal D_k(\rho_k)$ diverges since every term is at least one. For the uniform growth assertion that ordinary binary sums of length $n$ have cardinality at least $e^{cn}$ at all sufficiently large eligible primes and multipliers, the alternatives are as follows.

* If uniform growth holds, $\rho_k<1$ for all sufficiently large fixed $k$.
* If uniform growth fails, $\rho_k>1$ for **every** fixed $k\ge2$.

For an Abel test that always converges inside the unit disk put

~~~math
        A_k(z)=\sum_{m\ge1}\frac{D_k(m)}{1+D_k(m)}z^m .
~~~

Uniform growth is equivalent to

~~~math
           \boxed{\displaystyle
                \exists k\ge2:\qquad
                    \lim_{z\uparrow1} A_k(z)=+\infty.}                \tag{3}
~~~

Indeed under failure every $A_k$ is analytic on a disk of radius greater than one since its coefficients are at most $D_k(m)$. Under growth, for every sufficiently large fixed $k$,

~~~math
                   A_k(z)=\frac{z}{1-z}-E_k(z)
~~~

where $E_k$ has radius greater than one, since its coefficients $1/(1+D_k(m))$ are at most $\rho_k^m$ by (2). Thus even slow divergence for one order would imply a simple pole with this principal term at every sufficiently large order.

There is also a Tauberian converse at the **same order**. For each fixed $k\ge2$,

~~~math
   \begin{aligned}
      \lim_{z\uparrow1}A_k(z)=+\infty
       &\quad\Longleftrightarrow\quad \sum_{m\ge1}D_k(m)=+\infty
       \\ &\quad\Longleftrightarrow\quad \rho_k\le1
       \\ &\quad\Longleftrightarrow\quad D_k(m)\ge1\quad\text{for every }m .
   \end{aligned}
~~~

Indeed divergence of $A_k$ forces divergence of the larger sum and hence $\rho_k\le1$. By the supremum in (2) this gives every coefficient inequality. In turn those inequalities give $A_k(z)\ge z/(2(1-z))$ for $0<z<1$. This passage from an unbounded average to a pointwise bound uses the repetition argument below. For arbitrary positive coefficients such a converse fails.

For example, proving just $D_k(m)\ge\exp(-o(m))$ along any unbounded sequence of lengths suffices by the limit in (2). Establishing (3) remains open.

## Computing the minimum with finitely many polynomials

For a monic irreducible integer polynomial $P$ of constant term $\pm1$ with no root of unity among its roots, define

~~~math
     C_a(m;P)=\Pr\{P^a\mid f-g\text{ in }\mathbb Z[T]\},
      \qquad R_k(m;P)=\frac{C_k(m;P)}{C_1(m;P)^k}.
~~~

We claim that

~~~math
                  D_k(m)=\min_P R_k(m;P).                             \tag{4}
~~~

For this minimum, list the distinct eligible factors of all nonzero ternary polynomials of length $m$, and include the value $2^{(k-1)m}$. Indeed any unlisted $P$ permits only identical pairs at every depth. That value is always available, for instance from $T^2-3T+1$, which has a root greater than two. The list and pair counts are finite, including for $m<k$.

First take a pair in (1) with a nonidentical ordinary collision. Removing a power of $T$ from its difference and changing sign if necessary gives a monic ternary polynomial with constant term $\pm1$. Choose an irreducible factor $P$ which vanishes at $x$ modulo $p$. Its degree $d$ is less than $m$. It cannot be cyclotomic since a primitive root of order $v$ has degree $\varphi(v)\ge\sqrt{v/2}$, so reduction would give order at most $2d^2<n$. The totient bound follows by multiplying the prime power factors of $\varphi(v)^2/v$, each at least one except possibly the factor $1/2$ from two.

Take a root $\alpha$ of $P$. Each conjugate has modulus at most two by the ternary relation. For every possible difference $h=f-g$ consider the integer polynomials $h_j(T)=[u^j]h(T+u)$. At each conjugate their values have modulus at most $m4^m$ by the binomial formula. Thus

~~~math
              |N_{\mathbb Q(\alpha)/\mathbb Q}h_j(\alpha)|
                      \le (m4^m)^d\le2^{3m^2}\lt p .
~~~

If $h_j(x)=0$ the norm is divisible by $p$ by the resultant formula, so $h_j(\alpha)=0$. The converse follows by monic division. Simultaneous vanishing for $0\le j<a$ is equivalent to divisibility by $P^a$ in characteristic zero by separability. This proves equality of the entire collision table with one of the listed tables, without any restriction on $k$.

Conversely fix $P,m$ and put $K=\mathbb Q(\alpha)$. By the [prime ideal theorem for a fixed field, equation (1.3)](https://arxiv.org/pdf/1508.00887#page=2), the number of degree-one prime ideals above primes in $(2^{n-1},2^n]$ is asymptotic to $2^{n-1}/(n\ln2)$. Indeed the prime ideals of larger residue degree and norm at most $2^n$ number $O_K(2^{n/2})$. Reducing $\alpha$ at a degree-one prime gives an element $x$ of the prime field. Those with order below $n$ lie above primes dividing

~~~math
                  \prod_{1\le t\lt n}|N_{K/\mathbb Q}(\alpha^t-1)|.
~~~

This is nonzero with log $O_P(n^2)$ by the conjugate product, so removing these primes costs only $O_P(n^2)$ ideals. The finitely many nonzero norms of the $h_j(\alpha)$ at length $m$ rule out only finitely many additional primes. All remaining reductions have exactly the same table. This proves (4) and the assertion at each sufficiently large bit length. In fact a positive fraction of primes at each such length admit the minimizing table, with the fraction allowed to depend on $m$.

## Repeating a finite table at every long length

Fix $m,P$ in (4), write $d=\deg P$, $H=\ln M(P)>0$, and let $h_d$ be the smallest positive log Mahler measure of an algebraic unit of degree at most $d$. Its positivity at fixed $d$ follows by bounding the coefficients at bounded measure. Put $Q$ equal to the product of the primes at most $H/h_d$, with the empty product one. Then

~~~math
                   P(T^b)\text{ is irreducible if }b\equiv1\bmod Q,
                   \qquad b\ge1.                                      \tag{5}
~~~

To see this take $\beta^b=\alpha$, let $e=[K(\beta):K]\le b$ and $u=N_{K(\beta)/K}(\beta)$. Then $u^b=\alpha^e$. If $e<b$, let $g=\gcd(e,b)$. Bézout gives an algebraic unit $\gamma=u^s\alpha^t$ in $K$ with $\gamma^b=\alpha^g$ by choosing $se+tb=g$. Sum the positive parts of the log moduli over all embeddings of $K$. This gives

~~~math
           [K:\mathbb Q(\gamma)]\ln M(\gamma)=gH/b\lt h_d
~~~

since every prime divisor of $b/g>1$ exceeds $H/h_d$. The unit $\gamma$ is nontorsion, a contradiction. Hence $e=b$, proving (5).

For a large target length $M$ choose the largest such $b\le\lfloor M/m\rfloor$. Then $s=M-bm<mQ$ and eventually $s<b$. Write a difference as

~~~math
                       h(T)=\sum_{i=0}^{b-1} T^i h_i(T^b).
~~~

Divisibility by $P(T^b)^a$ holds exactly when each $h_i$ is divisible by $P^a$. This follows by decomposing the quotient in the same residue classes. The independent pairs on those classes have length $m$ on $b-s$ classes and $m+1$ on $s$ classes. Thus

~~~math
     D_k(M)\le R_k(M;P(T^b))
                 =R_k(m;P)^{b-s}R_k(m+1;P)^s .                         \tag{6}
~~~

In particular one strict violation at a single width forces exponential decay at every sufficiently large width. Dividing the log by $M$ and taking the upper limit gives at most $m^{-1}\ln R_k(m;P)$. Minimize over $P$ and take the infimum over $m$. The reverse lower bound is immediate from the infimum. Since $2^{-m}\le D_k(m)\le 2^{(k-1)m}$, the resulting limit is finite. The root test proves (2).

## Why the sign decides growth

Under growth, the [ordinary collision bound after (3)](zeros-of-the-generating-polynomial-for-binary-collisions.md#a-bound-from-positive-real-evaluations) gives $C_1\le e^{-cm/192}$ for each fixed $m$ at all sufficiently large eligible bit lengths. Identical pairs give $C_k\ge2^{-m}$. Using the eventual bit length assertion in (4),

~~~math
                   \rho_k\le 2\exp(-kc/192).
~~~

If growth fails, fix $k\ge2$. At the selected lengths in [the separated zeros formula (7)](zeros-of-the-generating-polynomial-for-binary-collisions.md#locating-all-the-zeros-under-failure), the ratio is $\exp((-k(k-1)+o(1))Z)<1$ eventually. Those inputs need not satisfy $n>4m^2$. The [simultaneous lift at the original prime](the-cost-of-each-gap-in-colored-binary-sums-and-their-derivatives.md#all-the-derivative-equalities-lift-at-the-selected-prime) identifies their full table through order $k$ with a nontorsion unit table in (4). Choose just one such finite table. Now (2) gives $\rho_k>1$. This is the step which rules out a radius equal to one for any fixed $k$ under failure.
