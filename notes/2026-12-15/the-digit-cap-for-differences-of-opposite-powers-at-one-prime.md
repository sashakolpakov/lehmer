# The digit cap for differences of opposite powers at one prime

Let $n=\lceil\log_2 p\rceil$, let $N=2m+1$ be the largest odd integer at most $n$, and let $x$ have multiplicative order at least $n$ in $\mathbb F_p$. Take $p$ sufficiently large. Define $B$ to be the least nonnegative digit cap for which the forward powers $1,x,\ldots,x^{N-1}$ cover every residue. Define $C$ by the same test on the shorter list

~~~math
                 x-x^{-1},\ x^2-x^{-2},\ldots,x^m-x^{-m}.
~~~

In either test the digits vary independently over all integers from zero to the cap. Let $Y$ count the distinct binary sums on the forward list. Use natural logarithms and put $\ell=\log2$. Consider marks satisfying

~~~math
                 Y\le e^{N/16},\qquad \log B\ge(\log n)^5.           \tag{1}
~~~

At **every sufficiently large prime**, these two purely cyclic covering tests satisfy

~~~math
                 C\ge B^{\,2+1/\log^3(3n)}.                          \tag{2}
~~~

In fact there is a nontorsion reciprocal unit source $P$ for each such mark. Writing $d=\deg P$, $H=\log M(P)$, the estimates, uniform over (1), are

~~~math
 \begin{aligned}
       d\log B &= \log p-NH+O(d\log n),
       \\ d\log C &= 2\log p-NH+O(d\log n),
       \\ \frac{\log C}{\log B}
          &=2+\frac{H}{\ell-H}+O\!\left(\frac{\log n}{\log B}\right).
 \end{aligned}                                                       \tag{3}
~~~

Thus an absolute improvement $C\ge B^{2+\epsilon}$ throughout (1), even just on a density-one set of primes, would imply $H\ge\min(1/16,\epsilon\ell/(1+\epsilon))$ for every nontorsion algebraic unit. Conversely a positive uniform measure gap implies such an improvement at all sufficiently large primes. In particular (2) proves a growing multiplicative gain over $B^2$; the outstanding requirement is a fixed positive gain in the exponent.

## One algebraic source controls the two forward widths

Write $B_j$ for the forward covering cap at width $j$ and $L=\log p$. At both $j=N$ and $j=m+1$ we have $B_j\ge B$. Use the single-width inverse with $w_j=\log B_j-\tfrac12\log\log(2j)-\log(3A_0)$ where $A_0>1$ is its absolute constant. It gives a primitive integer polynomial $F_j$ vanishing at $x$, with

~~~math
     1\le k_j\le L/w_j,\quad \deg F_j\le k_j,\qquad
     L>(j-2k_j)\log M(F_j)+w_j k_j.                                 \tag{4}
~~~

Indeed $w_j>2L/j$, and $B_j$ exceeds the integer cap in the inverse's hypothesis for large $n$. Each $k_j=O(n/(\log n)^5)$. Since $w_j>2L/j$, (4) also gives $\log M(F_j)<L/j$. At $j=N$ it gives $\log M(F_j)<\ell$ even when $N=n-1$, since $L\le(N+1)\ell$ and $k_j(w_j-2\ell)>\ell$. [Single-width inverse, equation (3)](how-doubling-the-width-changes-one-prescribed-digit-alphabet.md#two-estimates-for-a-digit-cap) · [Cube covering theorem used in the inverse](https://arxiv.org/abs/2610.29238)

Choose a primitive irreducible factor marked at $x$ from each $F_j$, with positive leading coefficient. The one at width $N$ has measure less than two, so its two endpoint coefficients have absolute value one. A cyclotomic factor with conductor $q$ would have $q\ge n$ and degree $\varphi(q)\ge q/(1+\log_2 q)\ge n/(1+\log_2 n)$, exceeding $k_N$. Here sorting the distinct prime divisors and multiplying their bounds $p_i/(p_i-1)\le(i+1)/i$ gives the totient inequality.

The two selected factors must coincide. Otherwise their product $D$ is squarefree, has degree $v=O(n/(\log n)^5)$ and has bounded Mahler measure by (4). Its discriminant is divisible by the square of the nonzero resultant, itself divisible by $p$. The Vandermonde bound $|\mathrm{disc}(D)|\le v^v M(D)^{2v-2}=e^{o(n)}$ contradicts $p^2\mid\mathrm{disc}(D)$. This also rules out two distinct marked factors at the same width. Denote the common one by $P$. All large-prime assertions here have absolute uniform thresholds.

At width $N$, (4) implies $L>NH+(w_N-2H)d>NH+d\log N$. Thus any native nonzero difference of binary endpoints has absolute norm at most $N^d e^{(N-1)H}<p$, so the modular and native binary partitions agree. The native binary rate bound gives $(1-e^{-2H})/2\le (\log Y)/N\le1/16$. Hence $H\le\tfrac12\log(8/7)$ and $P$ is reciprocal by Smyth. In particular $x^{-1}$ is a second, distinct root of $P$ modulo $p$. [Binary endpoint bound and full-width norm lifting](an-all-prime-binary-subset-bound-through-four-septillion-positions.md#transferring-the-entire-binary-partition) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

At either width, (4) now yields $d\log B_j\le L-jH+O(d\log\log(3n))$. In the other direction the number of native width-$`j`$ endpoints with cap $b$ is at most $e^{(j-1)H}(1+2jb)^d$. To see this, scale each embedding by $\max(1,|\sigma\alpha|^{j-1})$ for a root $\alpha$ of $P$. The scaled points lie in the ball of radius $jb$ in the maximum norm on the embedding coordinates. Integral norms separate distinct points in this metric by at least $e^{-(j-1)H/d}$. Disjoint half-radius balls give the bound. Surjectivity at $B_j$ therefore gives

~~~math
                      d\log B_j=L-jH+O(d\log n).                      \tag{5}
~~~

## Using the same digits forward and backward

Let $J$ be the least cap at which the same word of width $N$ covers all pairs of evaluations at $x,x^{-1}$. The evaluation maps from the native ring to these two fields are jointly onto since $1,X$ already span the pair modulo $p$. Each represented pair has a native endpoint. The same counting bound now gives $d\log J\ge2L-NH-O(d\log n)$.

Here is an upper bound requiring only cyclic coverage at half width. Set $k=m+1$ and $b=B_k$; reversing the word shows the covering cap at $x^{-1}$ is also $b$. For each residue $v$ choose one forward representative $W_v$ at cap $b$. If all signed polynomials of height at most $2b$ and width $k$ vanishing at $x$ also vanished at $x^{-1}$, then $v\mapsto W_v(x^{-1})$ would be additive: use $W_u+W_v-W_{u+v}$. It would fix one and send $x$ to $x^{-1}$ by comparison with the words $1$ and $X$. An additive map on the prime field fixing one is the identity, contradicting $x\ne x^{-1}$. Hence some signed polynomial $E$ at this width and height satisfies $E(x)=0$ and $E(x^{-1})\ne0$.

Given any target pair, choose $W$ for its first coordinate. Choose a width-$`k`$ word $V$ at cap $b$ whose evaluation at $x^{-1}$ corrects the second coordinate after multiplication by $E(x^{-1})$. Then $W+EV$ has both required values, width at most $2k-1=N$ and signed coefficients of magnitude at most $b+2kb^2$. Translating the common coefficient box proves $J\le2b+4kb^2$. Combining this with (5) proves $d\log J=2L-NH+O(d\log n)$.

## Computing the joint cap to a polynomial factor inside one cyclic group

Center the width at exponents $-m,\ldots,m$; this scales the two targets by invertible constants. Subtracting the two readings of any word at cap $J$ gives a signed word on the differences with coefficients in $[-J,J]$, so $C\le2J$. For the reverse bound, put $S_j=x^j+x^{-j}$ and $U_j=(x^j-x^{-j})/(x-x^{-1})$. The positive list $U_1,\ldots,U_m$ has cap $C$ as well. The identity

~~~math
                 U_j=x^{j-1}+x^{j-3}+\cdots+x^{1-j}
~~~

expresses each $U_j$ as a sum of distinct $S_i$ with $1\le i<j$, and the constant one when $j$ is odd. Thus every cyclic target is a sum using $1,S_1,\ldots,S_m$ with coefficients between zero and $mC$. For a centered target pair $(v,w)$, represent $(v+w)/2$ this way with coefficients $c_0,c_1,\ldots,c_m$. Represent $(v-w)/2$ using the differences with coefficients $s_1,\ldots,s_m$ at cap $C$. Put $c_j+s_j$ at $j$, $c_j-s_j$ at $-j$, and $c_0$ at zero. This realizes the pair. The coefficients lie in $[-C,(m+1)C]$, so translation gives $J\le(m+2)C$. This proves the second estimate of (3). Subtracting twice the first estimate from the second, and using $L=N\ell+O(1)$, yields the ratio in (3).

Voutier gives $H>2/\log^3(3d)$. Since $d\le n$ and $\log n/\log B\le(\log n)^{-4}$, the ratio in (3) is at least $2+1/\log^3(3n)$ at all sufficiently large primes. This proves (2). Also $d\log(C/B)=L+O(d\log n)$; for instance whenever $\log B\ge\sqrt n\log n$, the nearest integer to $L/\log(C/B)$ is exactly $d$, since $d=O(n/\log B)$ and $d^2\log n=o(n)$. [Voutier's height bound](https://arxiv.org/pdf/1211.3110#page=4)

## Why a fixed improvement would settle the gap

Fix a nontorsion unit with $H<1/16$. Completely split primes for its minimal polynomial have positive density. Outside a density-zero set, the reductions have order at least $n$, since on a dyadic interval the primes of smaller order divide the product of the nonzero norms of $\alpha^i-1$ through $i=O(\log p)$. The native box bound above gives $Y\le(1+2N)^d e^{(N-1)H}<e^{N/16}$ eventually. It also gives $d\log B\ge L-NH-O_d(\log n)$ from coverage. Hence these reductions satisfy (1) eventually. The marked factor of (4) must be the original polynomial by the same discriminant argument. Formula (3) converges to $2+H/(\ell-H)$ along these primes, including their intersection with any set of density one. Thus $C\ge B^{2+\epsilon}$ on that intersection implies $H\ge\epsilon\ell/(1+\epsilon)$. Conversely (3) gives a fixed improvement if all nontorsion units have $H$ bounded below by a positive constant.

One can further restrict the sufficient test to $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. Take primes completely splitting the fixed polynomial $P(X^2)$, so its residue roots for $P$ are squares. The full width-$`n`$ count for this fixed source is also below $e^{n/16}$ eventually. The density-one square-root order bound puts each such reduction above $\sqrt p$. [Square-root order estimate](ordinary-subset-sum-growth-through-orders-above-the-square-root.md)
