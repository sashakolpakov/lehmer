# How an ordinary collision splits across its disagreement positions

Fix an odd prime, a multiplier in its prime field, and a width $m$. Take two independent fair binary words $U,V$ and write $W=U-V$. A collision means that $W$ evaluates to zero at the multiplier. Put $\rho=\Pr(\text{collision})$ and $K=|S_m|$, the number of distinct ordinary subset sums. Cauchy–Schwarz gives $\rho\ge1/K$. The results also hold for arbitrary prescribed weights in an abelian group in which doubling is injective, including the powers of an algebraic number in characteristic zero. All logarithms are natural.

On a collision, let $\nu(W)$ be the largest number of nonempty parts into which its entire disagreement set can be partitioned so that the **original signs** sum to zero on each part. Set $\nu(0)=0$. For every positive integer $r$ and power of two $q>r$,

```math
 \Pr(\text{collision},\ \nu(W)\le r)
 \le {q\choose r}^{1/(q-1)}
 \left(\frac{1+(r/q)^{1/(q-1)}}2\right)^m.
 \tag{1}
```

In particular the right side can be replaced by $4\exp(-m/(16r))$. A collision that admits at most one nonempty part has unconditional probability at most $2(3/4)^m$. If $0<\eta<1$ and

```math
 1\le r\le \frac{m}{16(\log(1/\rho)+\log(4/\eta))},
 \tag{2}
```

at least a fraction $1-\eta$ of colliding ordered pairs have **more than** $r$ parts. Each part can be switched independently between the two original words. This gives at least $2^{r+1}$ words at their common endpoint. The denominator in (2) can be enlarged by replacing $\log(1/\rho)$ with $\log K$.

## Coloring a signed relation

Condition on the disagreement set $J$. Its positions were selected independently with probability $1/2$. Given $J$, their signs are independent and fair. Choose $k$ independent uniform bit strings on $J$, where $q=2^k$. The column of these strings at a position is its color $c$ in the binary vector space of dimension $k$. These colors are independent and uniform. If $A_c$ is the original signed sum on color $c$, flipping the signs in the directions specified by a vector $v$ gives a word of total

```math
                       \sum_c (-1)^{v\cdot c} A_c .
```

All $q$ totals vanish exactly when every $A_c$ vanishes. Multiply by each character and sum over $v$ to get $qA_c=0$. Injectivity of doubling gives $A_c=0$.

For a set of signings of density $a$, the probability that every vertex of a random affine $k$-cube of signings lies in that set is at least $a^q$. Indeed fix the first $k-1$ directions. The two origins of its opposite faces are independent uniform points after averaging over the last direction. Jensen's inequality gives the square of the previous cube probability as a lower bound. Start the induction at $a$. This is the elementary density bound for Gowers cubes. [Tao, Higher Order Fourier Analysis, Section 1.3](https://terrytao.wordpress.com/wp-content/uploads/2011/03/higher-book.pdf)

Take the set of signings that return and have $\nu\le r$, with density $a_J$. A cube in this set has its origin in the set and uses at most $r$ colors. The origin and the color choices are independent. Consequently

```math
 a_J^{q-1}\le \Pr(\text{at most }r\text{ colors on }J)
       \le {q\choose r}(r/q)^{|J|}
```

when $a_J>0$. Averaging the resulting bound on $a_J$ gives (1). For the simple estimate choose the least power of two $q\ge2r$. Then $q<4r$, the binomial prefactor is at most four, and $1-2^{-1/(q-1)}\ge1/(2(q-1))$ by concavity. Divide by $\rho$ for (2).

## Requiring the pieces to meet the same intervals

The argument controls how the positions of a given collision can be distributed among its parts. Prescribe any test on $J$ and its $q$ colors, depending only on the occupied positions and the colors. Write $b$ for the failure probability under independent fair site occupation and independent uniform colors. Then

```math
 \Pr(\text{no all-zero color partition passes the test}\mid\text{collision})
              \le \rho^{-1} b^{1/(q-1)} .
 \tag{3}
```

For fixed $J$, take the set of returning signings with no passing partition. Its density to the power $q-1$ is at most the failure probability conditional on $J$, by the same origin and cube argument. Average and use concavity of the power $1/(q-1)$.

For example take a prescribed family of $N$ intervals of size at least $L$, and $0<\delta<1$. In a random coloring the count of any particular color on an interval of length $l$ has law $`\mathop{\mathrm{Bin}}(l,1/(2q))`$. The probability, conditional on an ordinary collision, that there is no partition for which **every** color count on **every** interval lies between $(1-\delta)l/(2q)$ and $(1+\delta)l/(2q)$ is at most

```math
 \rho^{-1}\left(2qN\exp[-\delta^2 L/(6q)]\right)^{1/(q-1)} .
 \tag{4}
```

This follows from the multiplicative Chernoff bound and a union bound before applying (3). For instance take all intervals of length at least $L$, so $N\le m(m+1)/2$. With $b_m=\log(1/\rho)+\log(2m)$ and $m/b_m\to\infty$, choose $q$ as the largest power of two below or equal to $(m/b_m)^{1/4}$ and $L=\lceil m^{3/4}b_m^{1/4}\rceil$. Then $q\to\infty$, $L=o(m)$, and the right side of (4) tends to zero for every fixed $\delta>0$. Thus a typical collision at a mark with subexponential support can be split into a growing number of disjoint exact equalities, each represented throughout the word.

The pieces need not be minimal signed relations. This distinction matters for Lehmer's question. Geometric powers can have many translated copies of a signed relation, and an upper bound on their multiplicative order has played no part in (1)–(4). To infer exponential growth from (1) alone, one sufficient arithmetic input would be constants $r$ and $\tau>0$ such that at least a fraction $\tau$ of collisions have at most $r$ parts at the marks under consideration. That hypothesis gives $K\ge(\tau/4)\exp(m/(16r))$. Its validity for the required high-order marks has not been established.

## Many disjoint parts also occur at high-order marks with exponential growth

There is an explicit test of the converse at the golden ratio $\beta=(1+\sqrt5)/2$. For a positive-density set of primes, at width $m=\lfloor\log_2 p\rfloor$ there is a mark of order greater than $(\log p)^2$ with both properties below.

- At least $2^{\lfloor m/2\rfloor}$ ordinary sums are distinct.
- Conditional on a collision, its disagreement set admits at least $cm$ disjoint nonempty parts with probability $1-O(e^{-c'm})$, for absolute constants $c,c'>0$.

Indeed the even powers have ratio $\beta^2>2$ and their binary sums are distinct by leading-term dominance. For a native collision let $c_i=\beta^{-i}\sum_{j<i}W_j\beta^j$. It starts and ends at zero and satisfies $c_{i+1}=(c_i+W_i)/\beta$. At the expanding embedding the finite prefix gives $|c_i|<\beta$. At the conjugate $\beta'=1-\beta$ the finite suffix gives $|c_i'|<\beta^2$. In the first inequality the empty prefix has value zero, and the empty suffix gives zero in the second. Writing $c_i=a+b\beta$ with integers $a,b$, these bounds imply $|b|<(\beta+\beta^2)/\sqrt5<2$. For $b=1$ the two inequalities give $-2<a<0$, and $b=-1$ follows by symmetry. The five possible states are therefore $0,\pm1,\pm(\beta-1)$.

From each of these states one can reach zero in at most two steps, and each can be reached from zero in at most two. Indeed $0,\beta-1,1,0$ is a path using the digits $1,1,-1$ and the sign-reversed path gives the other states. Use the zero loop to pad either connection to length two. Given any two boundary states of a seven-site block there is consequently a filling with the signed return $(1,1,-1)$ on its middle three sites. There are at most $4^7$ ordered binary-pair fillings. Conditional on the states at the boundaries of all the disjoint seven-site blocks, the fillings are independent and uniform among their respective allowed ordered pairs. The count of middle triples carrying that return stochastically dominates a binomial variable with $\lfloor m/7\rfloor$ trials and success probability $4^{-7}$. Its lower tail gives the assertion. What remains after removing those triples still sums to zero.

For every sufficiently large split prime, the scalar reduction has the same labeled partition as the native word. A nonzero difference has nonzero integer norm of absolute value at most $m^2\beta^{m-1}<p$. Moreover all but a density-zero subset of split primes have order greater than $(\log p)^2$ at both roots. Up to $X$ the others divide a nonzero product of norms of $\beta^j-1$ for $j\le (\log X)^2$. The logarithm of its absolute value is $O((\log X)^4)$, which also bounds its number of distinct prime divisors up to an absolute factor. The split classes $p\equiv\pm1\pmod5$ have positive prime density by the prime number theorem for arithmetic progressions.

The same block argument works at a fixed algebraic unit with all conjugates off the unit circle whenever it has a nonzero signed return. The two geometric bounds at contracting and expanding embeddings give finitely many carries on paths from zero to zero. Each such state has a path to zero and one from zero, with lengths bounded over this finite set. Insert the given signed return between two padded connections. Thus the *number* of disjoint parts can grow linearly even at a source with a fixed positive growth rate. Any use of that number to prove the uniform gap must distinguish the arithmetic of the parts or further restrict the sources.
