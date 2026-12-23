# Simultaneous growth from small dilates of one binary row

One can add the individual log gains of many specifically chosen dilates, up to nearly the full log size of the prime cycle. The multipliers can be reciprocals of ordinary sums from the same word. Their costs can be prescribed at different scales. A second use of those same rows gives **exact coverage** of the prime cycle by dilates whose individual log gains are negligible compared with the log size of the row.

## The amplification

Let $p$ be an $n$-bit prime and $x$ of order at least $n$. Write

~~~math
   A_l=\sum_{j=0}^{l-1}\{0,x^j\},\quad A=A_n,\quad S=\ln|A|,
   \qquad g(y)=\ln\frac{|A+yA|}{|A|}.
~~~

Suppose $n\to\infty$, $S=o(n)$ and $g(1)\ln(8n)=o(S)$. Use the [ordinary lift](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#in-one-prime-cycle) $\theta$ of degree $d$ with $H=\ln M(\theta)\le S/n$ and put $D=d\ln(8n)=o(S)$. For this argument one can start with a nontorsion algebraic unit reducing to $x$, with $H\le S/n$ and $D=o(S)$, without a doubling assumption. In either setting $nH=S+O(D)$.

Choose any list of lengths $`1\le j_i\le n`$, $1\le i\le k$ with $k\ge1$. Set $`T_i=j_iH`$ and put

~~~math
     R_i=\sqrt{(D+n^{1/4})T_i}
                   +\frac{T_i}{\ln n}\ln\frac{en}{T_i}.
~~~

Assume

~~~math
 \begin{gathered}
       T_{\min}=\min_i T_i=n^{1-o(1)},\qquad D=o(T_{\min}),
       \\ S+\sum_{i=1}^k T_i+10(k+1)D<\ln p .
 \end{gathered}                                                       \tag{1}
~~~

In particular $`R_i=o(T_i)`$ uniformly. There exist nonzero $`v_i\in A_{j_i}`$ and lengths $`m_i\le j_i`$ with $`m_iH=T_i-O(R_i)`$ such that, for $`y_i=1/v_i`$, the map

~~~math
   \boxed{\displaystyle
       A\times\prod_{i=1}^k A_{m_i}\longrightarrow\mathbb F_p,\qquad
               (a_0,\ldots,a_k)\longmapsto a_0+\sum_i y_i a_i
                \quad\text{is injective}.}                            \tag{2}
~~~

For **all** choices of lengths $`0\le l_i\le n`$ we have

~~~math
  \boxed{\displaystyle
       \ln\left|A+\sum_i y_i A_{l_i}\right|
           = S+\sum_i\min(l_iH,T_i)
                            +O\left(\sum_{i:l_i>0} R_i\right).}        \tag{3}
~~~

For every nonempty subset $I$ and arbitrary signs $`\epsilon_i=\pm1`$, the scalar $`z=\sum_{i\in I}\epsilon_i y_i`$ is nonzero, and

~~~math
       g(z)=\min\left(S,\sum_{i\in I}T_i\right)
                                +O\left(\sum_{i\in I}R_i\right).       \tag{4}
~~~

Thus even a single signed sum of the dilates realizes their combined cost until saturation. The dilates have $2^k$ distinct subset sums, by (2). The [exact covering consequence](#covering-the-entire-prime-cycle) below uses a list with $`T_i=o(S)`$ and $`k\sim(\ln p)/T_i`$ at a common scale.

## Counting possible common divisors

Use the ring of integers $O$ of $F=\mathbb Q(\theta)$, with absolute ideal norm $\mathrm N$. The following estimate keeps the dependence on the field small enough for many choices made in succession. Let $\mathfrak v$ be an integral ideal of log norm at most $n$. For $`T_{\min}\le T\le S`$ the number of its ideal divisors of log norm at most $2T$ is at most

~~~math
   \exp\left(C\sqrt{(D+n^{1/4})T}
                    +C\frac{T}{\ln n}\ln\frac{en}{T}\right).          \tag{5}
~~~

First, the total number of prime ideals of $O$ of norm at most $B=n^{1/8}$ is $O(B^2+D)$. Indeed let $L=\mathbb Z[\theta]$. The discriminant of the power basis has absolute value at most $d^d e^{2(d-1)H}$ by applying Hadamard to the Vandermonde matrix. Thus $\ln[O:L]\ll D$.

For a rational prime $q\le B$ project $O$ onto the product of its residue fields at these small prime ideals above $q$. The projection is surjective by the Chinese remainder theorem. The image of $L$ has dimension at most $2B$ over $`\mathbb F_q`$. In fact the image is generated as an algebra by one element. Its dimension is the degree of the least common multiple of the minimal polynomials of its coordinates. Each such polynomial of degree $f$ has $q^f\le B$ and splits into distinct roots over $`\mathbb F_{q^f}`$. Their combined degree for a given $f$ is at most $q^f$. Summing over $f$ gives at most $2B$. The codimension of the image is at most the exponent of $q$ in $[O:L]$, since the additive quotient is an image of $O/L$. Summing over $q$ gives the asserted count.

For the small primes the exponent vectors of the proposed divisors have sum at most $2T/\ln2$. With $m=O(B^2+D)$ available primes their number is at most $\binom{\lfloor2T/\ln2\rfloor+m}{m}$, of logarithm $O(\sqrt{(B^2+D)T})$ by the standard binomial bound and $\ln(1+t)\ll\sqrt t$. Among larger primes at most $8n/\ln n$ occur in $\mathfrak v$ and the sum of exponents is at most $16T/\ln n$. Counting these vectors by the same binomial bound gives the second term in (5).

## Choosing the reciprocals

Use a prime ideal above the reduction of $\theta$ to $x$. Denote the binary row at $\theta$ by $`\widetilde A_l`$. For $l\le n$ every element of the row has absolute embedding values at most

~~~math
                   n\max(1,|\sigma\theta|)^l.
~~~

The log product of these bounds over all embeddings, counting both members of complex pairs, is $lH+d\ln n$. Nonzero differences have absolute norm less than $p$, so reduction preserves the binary partitions. The [ideal packing bound (4)](../2026-12-22/all-dilates-of-two-large-subsets-at-the-same-prime.md#heights-and-two-packing-estimates) gives

~~~math
              \ln|\widetilde A_l|=lH+O(D).                           \tag{6}
~~~

Indeed use its upper estimate also at $n-l$ and concatenate, since $S\ge nH$. For any nonzero integral ideal $\mathfrak a$, the log number of points in one coset inside the displayed box is at most $`(lH-\ln\mathrm N\mathfrak a)_++O(D)`$. This follows directly by packing, since every nonzero difference has absolute norm at least $\mathrm N\mathfrak a$.

We will also use that the number of nonzero elements of $`\widetilde A_{j_i}`$ with log absolute norm at most $`T_i-R`$, for $`0\le R\le T_i`$, is at most $`\exp(T_i-R+O(D))`$. Round each actual log modulus up to the next integer, with the same rounding at conjugate places. They are bounded above by $O(n)$ and below by $-O(n)$ since the absolute norm is at least one and the log product of the box radii is $O(n)$. There are $\exp(O(D))$ profiles. For each, use the packing estimate with unit ideal and the corresponding radii of log product at most $`T_i-R+d`$.

Choose $`u_i\in\widetilde A_{j_i}\setminus\{0\}`$ successively. Let $\mathfrak v$ be the product of the principal ideals of the earlier choices, initially $O$. Its log norm is at most $n$ by (1) and the embedding bounds. We can ensure

~~~math
     \ln\mathrm N(u_i)\ge T_i-C_1 R_i,\qquad
          \ln\mathrm N\gcd((u_i),\mathfrak v)\le C_1R_i               \tag{7}
~~~

with an absolute $`C_1`$. Here $`\mathrm N(u_i)`$ denotes the norm of the principal ideal. The first condition removes at most $`\exp(T_i-C_1R_i+O(D))`$ candidates. Failure of the second requires membership in some divisor ideal of $\mathfrak v$ of log norm between $`C_1 R_i`$ and $`T_i+D\le2T_i`$. By (5) and the coset bound these remove at most $`\exp(T_i-C_1R_i+O(D+R_i))`$ candidates. Take $`C_1`$ sufficiently large and use (6).

Let $`v_i`$ be the reduction of $`u_i`$, nonzero since $`\mathrm N(u_i)<p`$. Put

~~~math
     \mathfrak v_i=\prod_{a\lt i}(u_a),\qquad \mathfrak q_i=(u_i)/\gcd((u_i),\mathfrak v_i).
~~~

Thus $`\ln\mathrm N\mathfrak q_i\ge T_i-2C_1R_i`$. Choose $`m_i\le j_i`$ maximal with $`m_i H\le T_i-3C_1R_i`$. These lengths are positive for large $n$ and have the required costs.

## Recovering all the rows

After clearing the product of the denominators, any difference of two readings using $A$ in every row has log absolute norm, if nonzero, at most

~~~math
          nH+\sum_i T_i+d\ln\big(2(k+1)n^{k+1}\big)<\ln p.
~~~

Indeed $k\le n$ eventually by (1), and that condition covers the whole error. This applies to any sublist and to words with any signs on the extra rows. Consequently all collisions lift exactly.

At a collision in (2), let $`a_i`$ be the difference in row $i$ at $\theta$. In the lifted equation, multiplication by all denominators and reduction modulo $`(u_k)`$ gives

~~~math
             a_k\prod_{i\lt k}u_i\in(u_k),\qquad
                              a_k\in\mathfrak q_k .
~~~

But a nonzero $`a_k`$ has log absolute norm at most $`m_kH+d\ln(2n)<\ln\mathrm N\mathfrak q_k`$. So $`a_k=0`$. Repeat in reverse order, deleting each recovered term before clearing the remaining denominators. This proves (2).

For the lower estimate in (3), use lengths $`\min(m_i,l_i)`$ and (6). For the upper estimate first include only active indices with $`l_i\ge j_i`$. Clear their denominators and pack the full image in the same box as in the norm estimate. This costs at most $`S+\sum_{i:l_i\ge j_i}(T_i+O(D))`$ in log size, taking $S$ directly if there are no such indices. For each other active row add at most $`l_i H+O(D)`$ by (6).

To prove (4) take the lift $`\beta=\sum_{i\in I}\epsilon_i/u_i`$ and write $\mathfrak b$ for its denominator ideal in lowest terms. We claim

~~~math
             \ln\mathrm N\mathfrak b
                  \ge \sum_{i\in I}(T_i-3 C_1R_i).                  \tag{8}
~~~

For one prime ideal let $s$ be the sum of its exponents in the $`(u_i)`$ with $i\in I$, and $m$ their maximum. The sum of the exponents in the successive gcds, counting only earlier members of $I$, is at least $s-m$. In fact inserting an exponent $h$ increases the sum minus the maximum by $`\min(h,m_{\rm old})`$, at most the gcd exponent $`\min(h,s_{\rm old})`$. Including all earlier choices can only increase the cost. If the largest exponent is unique the denominator of the sum retains exponent $m$ by the unique lowest valuation. Otherwise $s\ge 2m$. In both cases the retained exponent is at least $s-2(s-m)$. Sum with weights equal to log prime ideal norms and use (7). This proves (8). Nonvanishing of the reduction also follows from (2), since all rows in it contain zero and one.

In a fiber of the two-row map at $z$, differences of the second inputs must lie in $\mathfrak b$ by the exact lift of collisions. The first input is determined by the second. Thus the log fiber size is at most $`(nH-\ln\mathrm N\mathfrak b)_++O(D)`$. Applying (8) to the $e^{2S}$ pairs gives the lower bound in (4). For the upper bound use the trivial gain $S$ and also (3) with full rows on $I$. Indeed a negative copy of $A$ is a translate of $A$, so the signed sum of the dilated rows has the same size as its unsigned counterpart.

## Covering the entire prime cycle

There are choices of $T=jH$ with $D=o(T)$, $T=o(S)$ and $T=n^{1-o(1)}$. Indeed $S\ge nH$ and $H\gg(\ln\ln n/\ln n)^3$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and $d\le n$, with bounded degrees excluded by finiteness. One can round $\max(S/\ln n,\sqrt{DS})$ down to a multiple of $H$.

Use any such choice and let $k$ be maximal in (1) at the common cost $T$. Then $k\sim(\ln p)/T$. Set $R$ equal to the common $`R_i`$, and let

~~~math
           E=A+\sum_{i=1}^k y_i A_{m_i},\qquad
           \ell=\ln(p/|E|).
~~~

By (2), (6) and maximality,

~~~math
                  0\le\ell\ll T+k R=o(n).                            \tag{9}
~~~

In particular the full rows $`A+\sum_i y_i A`$ cover at least $p^{1-o(1)}$ elements. This can be amplified to a sum of dilates covering **every** element. We obtain a list $\mathcal Y$ of nonzero scalars, allowing repetitions, with

~~~math
  \boxed{\begin{aligned}
       \sum_{y\in\mathcal Y} y A&=\mathbb F_p,\qquad
       \max_{y\in\mathcal Y}g(y)\le 2T+O(D)=o(S),
       \\ |\mathcal Y|&\ll k(1+kR/T)=o(k^2).
  \end{aligned}}                                                      \tag{10}
~~~

Each scalar is a product of at most two ratios of nonzero elements of $`A_j`$. If $kR=O(T)$, only $O(k)$ dilates are used.

Choose $r=\lceil(5\ell+10)/T\rceil=o(k)$ by (9), so that by (2) and (6)

~~~math
               C=\sum_{i=1}^r y_i A_{m_i}
                    \quad\text{has size greater than }4e^{2\ell}.
~~~

For the uniform probability $\mu$ on $E$ write $`\widehat\mu(a)=\sum_x\mu(x)\exp(2\pi\mathrm i ax/p)`$. By Parseval, $`\sum_a|\widehat\mu(a)|^2=p/|E|`$. Thus

~~~math
     \sum_{\beta\in C\setminus\{0\}}\sum_{a\ne0}
            |\widehat\mu(a)|^2|\widehat\mu(\beta a)|^2
                                      \le (p/|E|)^2 .
~~~

Choose a nonzero $\beta\in C$ with inner sum below one. The collision probability of two independent copies of a sum of independent uniform points in $E$ and $\beta E$ is less than $2/p$. Hence $`|E+\beta E|>p/2`$ and two copies of this sum cover the cycle.

Write $`\beta=\sum_{i\le r} a_i/v_i`$ with $`a_i\in A_{m_i}`$, omitting zero terms. Since $`E\subset A+\sum_{i\le k}y_i A`$, expanding the two copies by allowing the added rows to be independent gives (10) with at most $2(k+1)(r+1)$ summands. Each resulting scalar is one of $1$, $`1/v_j`$, $`a_i/v_i`$, $`a_i/(v_i v_j)`$. After clearing denominators, the sum of $A$ and such a scalar times $A$ has lifts with embedding bounds at most $`2n^3\max(1,|\sigma\theta|)^{n+2j}`$. Packing as before gives the stated individual cost.

The number of rows in (10) necessarily grows. Even the trivial support bound requires $`|\mathcal Y|\ge(\ln p)/S`$. These joint gains do not force an exponential lower bound for the single undilated row.
