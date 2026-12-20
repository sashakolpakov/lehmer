# Near-capacity subset sums on every selection of reciprocal translates

Consider the ordinary binary support in a prime cycle. Multiply copies of it by the reciprocals of distinct translates $x^q-a$. A large family of these copies adds without any loss through a prescribed number of rows. When the lifted unit has small log measure, **every selection of that many rows** already gives at least $p^{1-o(1)}$ different sums. The individual rows may have many internal collisions.

## Inputs and statement

Use the [finite interval test](one-integer-weight-for-every-relation-at-a-prescribed-power.md#a-finite-interval-test). For every sufficiently large integer $D$ let $q$ be the first prime above $D^2$, let $p$ be an $8Dq$-bit prime and take $x\in\mathbb F_p^\times$ of order at least $8Dq$. Require a monic integer polynomial of degree at most $D$, constant term $\pm1$ and coefficient maximum at most $2^{D+1}$ that vanishes at $x$ modulo $p$.

Choose a monic irreducible factor vanishing there, let $y$ be a root, and write $d$ for its degree and $H$ for its log Mahler measure. The [lifting argument](one-integer-weight-for-every-relation-at-a-prescribed-power.md#proof-of-the-finite-interval-test) gives a nontorsion unit, $d\le D$, $H\le D$, and $\mathbb Q(y^q)=\mathbb Q(y)$. Set

~~~math
 \begin{aligned}
    L&=D^{10},\qquad B=D^7,\qquad
    r_a=(x^q-a)^{-1}\quad(2\le a\le L+1),
    \\ S_v&=\left\{\sum_{j=0}^{v-1}\epsilon_j x^j:
                              \epsilon_j\in\{0,1\}\right\}.
 \end{aligned}
~~~

The inverses exist. Indeed $y^q-a$ is nonzero since $y$ is a unit, and its log absolute norm is at most $qH+d\ln(L+2)<\ln p$. At any interval hit $(x^q-a)V_a(x)=w_a\ne0$ the scalar in this test is exactly $V_a(x)/w_a$. The result also works without choosing hits.

**Theorem.** There is an absolute $C>0$ such that, with

~~~math
 t=\left\lfloor q-\frac{C d(\ln D)^2}{H}\right\rfloor,\qquad
 m=\left\lfloor\frac{\ln p-1}{qH+C d\ln D}\right\rfloor,
~~~

some interval of $B$ consecutive permitted weights contains a set $\mathcal A$ of at least $(1-O(1/\ln D))B$ weights satisfying

~~~math
             \boxed{\displaystyle
              \left|\sum_{a\in A}r_a S_t\right|
                           =|S_t|^{|A|}\qquad
                  (A\subseteq\mathcal A,\ |A|\le m).}               \tag{1}
~~~

In particular the map from tuples of row sums to their total is injective. At full width $q$, in any identity

~~~math
                \sum_{a\in A}r_a F_a(x)=0,\qquad
             F_a(T)=\sum_{j=0}^{q-1}c_{a,j}T^j,\quad
             c_{a,j}\in\{-1,0,1\},
~~~

every row with $F_a(x)\ne0$ must have its nonzero coefficients spanning **more than** $t$ consecutive positions. The starting positions may differ between rows.

The [degree lower bound](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error) gives $H\gg(\ln D)^{-3}$. Thus $t=q-O(D(\ln D)^5)$ and $1\le m\ll D(\ln D)^3$. When $H\le(\ln2)/68$, every $A\subseteq\mathcal A$ of size $m$ satisfies

~~~math
          \boxed{\displaystyle
          p^{1-O((\ln D)^5/D)}
                       \le \left|\sum_{a\in A}r_a S_t\right|\le p.}  \tag{2}
~~~

## Removing the primes that can divide differences

Let $z=y^q$, $O=\mathbb Z[y]$, and $G_a=O/(z-a)O$ as an additive group. Its order is $|P(a)|$, where $P$ is the monic minimal polynomial of $z$, by the determinant of multiplication. Let $`G'_a`$ be the quotient by the sum of the primary components for primes at most $B$. The order of $`G'_a`$ has no prime divisor at most $B$.

We first show

~~~math
                \frac1L\sum_{a=2}^{L+1}
                     \ln\frac{|G_a|}{|G'_a|}\ll d\ln D .             \tag{3}
~~~

Put $M=qH+d\ln(L+2)=O(D^3)$, an upper bound on $\ln |P(a)|$. For each prime $\ell\le B$ the [local root estimate](one-integer-weight-for-every-relation-at-a-prescribed-power.md#most-integer-weights-lose-little-in-the-index) gives

~~~math
      \frac1L\sum_{a=2}^{L+1}v_\ell(P(a))
                 \le \frac d{\ell-1}+\frac{dM}{L\ln\ell}.
~~~

Indeed each root $\xi$ over the algebraic closure of the local field contributes at most one residue class modulo $\ell^j$ on the condition $v_\ell(a-\xi)>j-1$. Sum through $\lfloor M/\ln\ell\rfloor$ and over the $d$ integral roots. This bounds the integer valuation from above even for fractional individual valuations. Multiply by $\ln\ell$ and sum. The first terms cost $O(d\ln B)$ using $\sum_{\ell\le B}(\ln\ell)/(\ell-1)\ll\ln B$ over primes, for instance by counting factors of $B!$. The others cost at most $dBM/L=O(d)$, proving (3).

Except for at most $2d$ integers $a$, every conjugate $z_i$ of $z$ satisfies $|a-z_i|\ge1$. At such weights $|a-z_i|\ge\max(1,|z_i|)/(2a)$ by splitting at $|z_i|=2a$. Therefore $\ln|P(a)|\ge qH-d\ln(2a)$. By (3) and Markov's inequality, outside a fraction $O(1/\ln D)$ of the entire range we have

~~~math
                     \ln|G'_a|\ge qH-C_0 d(\ln D)^2                 \tag{4}
~~~

for an absolute $C_0$. Partition the range into $D^3$ consecutive blocks of length $B$. Take a block with at least the overall proportion of good weights and let $\mathcal A$ consist of its good weights. Each nonzero difference of two weights in this block acts invertibly on every $`G'_a`$.

## Isolating one row at a time

Fix $A\subseteq\mathcal A$ with $1\le k=|A|\le m$ and a full-width identity as in the theorem. Clearing denominators gives a polynomial vanishing at $x$,

~~~math
         R(T)=\sum_{a\in A}F_a(T)
                          \prod_{b\in A\setminus\{a\}}(T^q-b).
~~~

Its degree is below $kq$ and its coefficient sum in absolute value is at most $kq(L+2)^{k-1}$. If $R(y)\ne0$, its log absolute norm is bounded by

~~~math
            kqH+d\ln(kq)+d(k-1)\ln(L+2)
                         \le k(qH+C d\ln D)<\ln p
~~~

for $C$ large enough. But reduction forces $p$ to divide this nonzero norm. Hence $R(y)=0$.

Reduce the identity in $O$ modulo $(z-a)O$ and pass to the additive quotient $`G'_a`$. It gives

~~~math
                       F_a(y)\prod_{b\in A\setminus\{a\}}(a-b)=0
                                      \quad\text{in }G'_a.
~~~

The scalar product is invertible there, so $F_a(y)$ has zero class. The whole ideal $F_a(y)O$ also has zero image, by applying the same argument to $R(y)$ multiplied by any element of $O$. If $F_a(y)\ne0$, we conclude

~~~math
                        |G'_a|\mid |\mathrm N(F_a(y))| .
~~~

If the row fits in $t$ consecutive positions, remove its initial power of the unit $y$. The log absolute norm would be at most

~~~math
                (t-1)H+d\ln q\lt qH-C_0d(\ln D)^2
~~~

by choosing $C$ large enough, contradicting (4). Thus $F_a(y)=0$ and consequently $F_a(x)=0$ for every such row. Applying this to differences of two tuples proves (1).

At full width the number of tuples of row **values** giving any prescribed total is at most $|S_{q-t}|^k$. Indeed choose a decomposition of each value as a prefix plus $x^t$ times a tail. Once the tails are fixed, (1) determines the prefix values. Separate one tail bit to allow for rounding $t$ down, with $`S_0=\{0\}`$. The [embedding bound](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#realizing-the-bound) gives

~~~math
       \ln |S_{q-t}|\le\ln 2+(q-t-1)H+d\ln(1+2(q-t-1))=O(d(\ln D)^2).
~~~

This bounds the loss in log support at the original width by $O(kd(\ln D)^2)$.

## Capacity and the remaining interaction problem

Through width $q$ an ordinary signed difference vanishes at $x$ exactly when it vanishes at $y$. The lifting proof above with $k=1$ applies. Therefore the [ordinary binary lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) gives

~~~math
                 \ln |S_v|\ge v\min\{H,(\ln2)/68\},\qquad 1\le v\le q .
~~~

For $H\le(\ln2)/68$ the log count in (1) with $k=m$ is at least $mtH$. Here $t/q=1-O((\ln D)^5/D)$ and $mqH/\ln p=1-O((\ln D)^4/D)$ by the degree lower bound, including the loss from rounding $m$. This proves (2). In particular any injective addition of copies of $S_t$ at this input can use at most $\ln p/(tH)=(1+o(1))m$ copies.

A consequence stated entirely in the prime cycle is that [uniform exponential growth](one-integer-weight-for-every-relation-at-a-prescribed-power.md#a-finite-interval-test) is equivalent to the following assertion.

> There exists an absolute $K>0$ such that at every sufficiently large $D$ and every eligible input, every set of $\lceil D^7/2\rceil$ permitted weights contains a selection $A$ of $\lceil KD\rceil$ weights for which two distinct tuples in $S_{\lfloor q/2\rfloor}^{A}$ give the same total $\sum_{a\in A} r_a s_a$.

Indeed if the infimum of $h_D$ is positive, the last binary lower bound has a fixed positive rate. Taking $K$ large enough gives more tuples than $p$ on **every** selection of that size. Conversely if $h_D\to0$, use the [realization in the interval test](one-integer-weight-for-every-relation-at-a-prescribed-power.md#proof-of-the-finite-interval-test) with $H=h_D$. Now $m/D\to\infty$ and $t\ge\lfloor q/2\rfloor$ eventually. Choose the supplied set inside $\mathcal A$. By (1) no selection of the required size gives such an interaction. Proving the assertion for some fixed $K$ remains open.
