# Selecting a chain from all the dyadic counts

## A bound at the last power

Let $p$ be an $n$-bit prime, $y$ a nonzero residue of order at least $n$, and $K\ge0$ an integer. Use natural logarithms and set

~~~math
 \begin{aligned}
   y_i&=y^{2^i}\bmod p,\qquad
   S_n(z)=\ln\left|\sum_{j=0}^{n-1}\{0,z^j\}\right|,\qquad
   s_i=S_n(y_i)/n,
   \\ \Phi&=\sum_{i=0}^K \frac{s_i}{\ln(e/s_i)},\qquad
   D=\left(\frac{\ln n}{\ln\ln n}\right)^3 .
 \end{aligned}
~~~

**Theorem.** There are absolute constants $c,C>0$ such that, for all sufficiently large $n$, if $\Phi\le c$ then $`y_K`$ is a root modulo $p$ of the minimal polynomial of a nontorsion algebraic unit $\beta$. Its degree $`d_\beta`$ and log Mahler measure $`H_\beta`$ satisfy

~~~math
       \boxed{\displaystyle
         \frac{d_\beta}{H_\beta}
             \le C\,\frac{n s_0 D}{2^K},\qquad
                    0\lt H_\beta\le C s_K\le 1/1000 .}                 \tag{1}
~~~

Here $`s_0`$ is the actual rate at $y$. The last numerical cutoff can be replaced by any fixed positive constant by decreasing $c$. We also obtain $\beta=\alpha^{2^K}$ for a nontorsion unit $\alpha$ with $`d_\alpha\le Cn s_0`$ and $`H_\alpha\le Cs_0`$. Only the reduction at the terminal vertex is asserted.

The denominator in $\Phi$ comes from choosing how many dyadic steps to skip according to the local counts. For instance, if the conclusion fails and all $`s_i\le u`$, then

~~~math
   \frac1{K+1}\sum_{i=0}^K S_n(y_i)>
                       \frac{cn}{K+1}\ln(e/u).                       \tag{2}
~~~

This follows directly by bounding each denominator from below. It is a lower bound on the logarithm of the geometric mean of the support sizes.

## Choosing the indices

For a nonzero residue $z$ one has

~~~math
             \tfrac12 S_n(z)\le S_n(z^2)\le 2S_n(z).
~~~

For the first inequality separate the even and odd places. For the second, all the powers used at $z^2$ are among $2n$ consecutive positions at $z$, and two consecutive blocks of length $n$ give at most the product of their counts. Thus with $`L_i=\ln(e/s_i)`$,

~~~math
                         |L_i-L_{i+1}|\le\ln2 .
~~~

All rates are positive. Since $s/\ln(e/s)$ increases on $`0<s\le\ln2`$, taking $c$ small makes $`\max_i s_i`$ arbitrarily small and $`\min_i L_i`$ arbitrarily large. Assume $`L_i\ge100`$ for convenience.

Lay out consecutive half-open intervals of lengths $`8/L_i`$ for $0\le i\le K$. Take a uniform translate of the integer lattice modulo one and select every interval it meets. Also select the first and last indices. The expected sum of the selected rates is at most $`8\Phi+s_0+s_K`$, as each interval has length less than one. Choose a translate attaining at most this upper bound. Write the selected indices as

~~~math
   0=i_0\lt i_1<\cdots\lt i_k=K,\qquad
   z_j=y_{i_j},\quad a_j=s_{i_j},\qquad
   q_j=2^{i_{j+1}-i_j}\quad(0\le j\lt k).
~~~

For $K=0$ take $k=0$. If consecutive selected indices are $`i<i'`$ with $g=i'-i$ and $`L_*=\min(L_i,L_{i'})`$, the intervening intervals together have length at most one. Therefore

~~~math
       \frac{8(g-1)}{L_*+g\ln2}\le1,\qquad
           g\le\frac{L_*+8}{8-\ln2}\le L_*/6 .
~~~

In particular $`2^g\max(s_i,s_{i'})\le \exp(1-L_*+L_*\ln(2)/6)`$. We can consequently ensure both

~~~math
           \sum_{j=0}^k a_j\le\epsilon,\qquad
           q_j\max(a_j,a_{j+1})\le\epsilon\quad(0\le j\lt k)             \tag{3}
~~~

for any sufficiently small absolute $\epsilon>0$, by choosing $c$ sufficiently small. We have $`z_{j+1}=z_j^{q_j}`$ and $`\prod_{j<k}q_j=2^K`$.

## A simultaneous comparison with different strides

Use the [one-count estimate (7)](ordinary-growth-at-a-subpolynomial-stride.md#at-one-small-count-with-no-order-hypothesis) at each $`z_j`$ with length $n$ and rate $`a_j`$. It gives a monic integral polynomial $`G_j`$ with unit constant term, vanishing at $`z_j`$ modulo $p$. Put $`r_j=\deg G_j`$, and let $`Y_j`$ be the matrix of remainders of $1,T,\ldots,T^{n-1}$ in the power basis modulo $`G_j`$. In the notation of that estimate $`h_n(G_j)`$ is the log volume of these rows, since the first $`r_j`$ columns are the identity. We have

~~~math
 \begin{aligned}
   1\le r_j&\ll n a_j,\qquad \ln M(G_j)\ll a_j,
   \\ h_n(G_j)&=\tfrac12\ln\det(Y_jY_j^{\mathsf T})\ll n a_j .
 \end{aligned}                                                       \tag{4}
~~~

Every irreducible factor of $`G_j`$ vanishing at $`z_j`$ modulo $p$ is nontorsion if the order of $`z_j`$ is at least $n$. In fact every selected order is at least $n$. Otherwise just before the first drop the order $b$ satisfies $`n\le b< q_j n`$. Choose a root $\gamma$ of a marked factor at that vertex, meaning a factor vanishing at $`z_j`$ modulo $p$. The algebraic integer $\gamma^b-1$ is nonzero and its absolute norm is divisible by $p$, by evaluation in the residue field. Hence

~~~math
             \ln p\le d_\gamma\ln2+b H_\gamma
                        \ll n a_j(1+q_j)\ll n\epsilon ,
~~~

which is impossible for $\epsilon$ sufficiently small.

We give the [simultaneous matrix argument](coherent-recurrences-and-local-multiplicities-along-a-chain.md#comparing-all-the-recurrences-in-one-matrix) here with the actual rates and edge powers. In the direct sum of the free abelian groups $`\mathbb Z[T]/(G_j)`$ take the additive quotient $\mathcal A$ identifying

~~~math
     T^{q_j b}\text{ at }j\quad\text{with}\quad T^b\text{ at }j+1,
            \qquad 0\le b\lt r_j+r_{j+1},\quad 0\le j\lt k .
~~~

All these monomials occur among the $n$ columns, since $`q_j(r_j+r_{j+1})\ll n\epsilon`$. On each edge the identifications then hold for every $b\ge0$ by Cayley–Hamilton applied to the direct sum of multiplication by $`T^{q_j}`$ and by $T$ on the two summands. Evaluation at the respective $`z_j`$ gives an additive map from $\mathcal A$ to $`\mathbb F_p`$.

Let $Y$ be block diagonal on the $`Y_j`$. The relation columns form a matrix $YB$, where each column of $B$ has a $+1$ and a $-1$ and each row is used at most twice. Thus $`\|B\|\le2`$ in Euclidean operator norm. Choose a maximal independent list of relation columns and complete it with coordinate columns to a nonsingular square matrix. The coordinate columns can be taken from the initial identity blocks of $Y$. The resulting matrix is $Y$ times a matrix of operator norm at most $\sqrt5$, since the extra columns in the second factor are orthonormal. The absolute determinant of the completed matrix is at least the order of the torsion subgroup of $\mathcal A$. Indeed expansion along the added coordinate columns gives a nonzero maximal-rank minor of the relation matrix, divisible by that order by Smith normal form. Bounding the expansion of row volume gives

~~~math
              \ln|\mathcal A_{\rm tors}|
                 \le \sum_{j=0}^k
                    \left(h_n(G_j)+\tfrac12 r_j\ln5\right)
                 \ll n\sum_{j=0}^k a_j<\ln p .                      \tag{5}
~~~

The last inequality uses (3) with $\epsilon$ small. In particular the map to $`\mathbb F_p`$ kills all torsion.

## Reading the last summand

For a monic integral polynomial $G$ with unit constant term let $G^{(b)}$ have as roots the $`b`$th powers of its roots, retaining the maximum multiplicity when several give the same power. The resulting monic polynomial is integral by Galois invariance and integrality of the roots. Define

~~~math
       C_0=G_0,\qquad C_{j+1}=\gcd(C_j^{(q_j)},G_{j+1}).
~~~

Any rational linear functional on $\mathcal A\otimes\mathbb Q$ defines sequences of values on the successive monomials at each vertex. Each sequence satisfies the recurrence $`G_j`$, and the next sequence keeps every $`q_j`$th term starting with the zeroth. Inductively the sequence at $j$ satisfies $`C_j`$. Indeed over $\mathbb C$ a recurrence with nonzero roots has a basis of sequences $b^t z^b$, where $z$ runs over its roots and $0\le t$ is less than the root multiplicity. Sampling gives the powered recurrence with maximum multiplicities. The gcd with the next recurrence then follows by Bézout.

Thus the element represented by $`C_k`$ in the last summand is killed by every such functional, so it maps to torsion in $\mathcal A$. By (5), $`C_k(z_k)=0\bmod p`$. Take $\beta$ a root of an irreducible factor of $`C_k`$ vanishing at $`z_k`$ modulo $p$. It is nontorsion by the order argument, and (4) gives $`H_\beta\ll s_K`$. Following roots backwards in the gcd recursion gives a root $\alpha$ of $`G_0`$ with $\beta=\alpha^{2^K}$. This is a nontorsion unit and (4) gives $`d_\alpha\ll n s_0`$, $`H_\alpha\ll s_0`$.

Finally the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $`1/H_\alpha\ll D`$ since $`d_\alpha\le n`$, including bounded degrees by finiteness at bounded measure. Absolute logarithmic height gives

~~~math
         \frac{d_\beta}{H_\beta}
                =\frac{d_\alpha}{2^K H_\alpha}
                \ll\frac{n s_0 D}{2^K}.
~~~

This proves (1).
