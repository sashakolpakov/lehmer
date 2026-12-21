# Five copies and one residue in every prime cycle

Fix an integer $L\ge68$. At an odd prime $p$, put $n=\lceil\log_2 p\rceil$, $m=Ln$ and take $x$ of order at least $m$ in $\mathbb F_p^\times$. Write

~~~math
       A=\left\{\sum_{i=0}^{m-1}b_i x^i:b_i\in\{0,1\}\right\},
       \qquad
       \Lambda=\left\{a\in\mathbb Z^m:\sum_{i=0}^{m-1}a_i x^i=0
                                      \pmod p\right\}.
~~~

Here $qA$ means a sum of $q$ copies. The signed digits from $-3$ to $3$ give exactly $3A-3A$, a translate of $6A$.

## The fixed alphabet theorem

The following assertions are equivalent at the **same** $L$.

1. Every nontorsion algebraic unit has Mahler measure at least $2^{1/L}$.
2. At every eligible input, $5A=\mathbb F_p$.
3. At every eligible input there are integers $|b_i|\le3$ with
   $2\sum_{i<m} b_i x^i=1$ in $\mathbb F_p$.
4. At every eligible input, the words in $\Lambda$ with entries in $[-6,6]$ span $\mathbb Q^m$.
5. At every eligible input, those words generate $\Lambda$ over $\mathbb Z$.

In 3 or 4 it suffices that the assertion hold for every eligible multiplier at a proportion tending to one of the primes of each bit length, even along just one unbounded sequence of bit lengths. The same weakening works in 2 and 5.

In particular, the positive gap is equivalent to the following finite group question with a single prescribed residue.

~~~math
 \boxed{\begin{gathered}
   \text{Is there an integer } L\ge68 \text{ such that at every eligible } p,x
   \\ \exists\,b\in\{-3,-2,-1,0,1,2,3\}^{Ln}
         \quad 2\sum_{i=0}^{Ln-1}b_i x^i\equiv1\pmod p\ ?
 \end{gathered}}
~~~

The alphabet is absolute. The universal quantifier over prime sizes remains.

## The covering estimate

For a full lattice $\Gamma$ define

~~~math
       \tau(\Gamma^*)=\min_{0\ne R\subseteq\Gamma^*}
                             (\det R)^{1/\mathop{\mathrm{rank}}R},
~~~

using sublattices and covolumes in their spans. We use [Letwin, Reis and Rothvoss, *Integer programming in single-exponential time*, Theorem 4.1 and its cube example](https://hexagonmath.org/pdf/2612.01564v1#page=12). If $`t=\tau(\Gamma^*)`$ then

~~~math
          \Gamma+[-\pi/t,\pi/t]^m=\mathbb R^m .                       \tag{1}
~~~

Indeed $`(t\Gamma)^*`$ has all its normalized sublattice determinants at least one. In their theorem take a single cube $[-\pi/2,\pi/2]^m$, with the product of the cosines on that cube, extended by zero and normalized in $L^2$. Its gradient energy matrix is the identity by parity and the equal integrals of squared sine and cosine. The theorem covers by twice the cube. Rescale to get (1). The theorem uses the lower bounds on all dual sublattices and permits arbitrary full covolume.

Put $b=\ln p$. The [determinant criterion (2)](gaussian-expansion-from-one-binary-set-in-every-prime-cycle.md#a-determinant-criterion-at-all-ranks) shows that if $`t=\tau(\Lambda^*)<e^{-\lambda}`$ with $\lambda\ge2b/m$, then some monic irreducible nontorsion unit polynomial $P$ vanishes at $x$ modulo $p$ and satisfies

~~~math
     h=\ln M(P)\lt b/m,\qquad d=\deg P\lt m/2,\qquad
                      (m-2d)h+d\lambda\lt b.                            \tag{2}
~~~

Consequently, in the absence of such a polynomial at $x$ with $h<b/m$,

~~~math
         t\ge p^{-2/m},\qquad
         \pi/t\le\pi\,2^{2/L}<3.21<7/2 .                              \tag{3}
~~~

For each residue choose an integer vector reading it. By (1) it differs from some member of $\Lambda$ by a vector of sup norm strictly below $7/2$. All the new entries are integers of magnitude at most three. This gives 3 under hypothesis 1. To get 2 subtract the constant vector with entries $5/2$ from the initial integer representative before using (1). Each integer entry of the representative obtained by subtracting the lattice point from the original vector lies strictly between $-1$ and $6$, hence between zero and five. Here $b/m<(\ln 2)/L$.

For integral generation, between the origin and any $v\in\Lambda$ take a straight segment. Cover it by the closed cubes in (1). Only finitely many meet the segment, and there is an intersecting chain from the cube centered at zero to the cube centered at $v$, by connectedness. Consecutive centers differ by a member of $\Lambda$ of sup norm at most $2\pi/t<7$. Summing these differences proves 5, which implies 4.

In fact every parity occurs **inside** the short relations as well. Given $`u\in\{0,1\}^m`$, let $U(x)$ be its reading and choose an integer vector $a$ with reading $-U(x)/2$. Apply (1) to $a+u/2$ and take $v\in\Lambda$ as above. Then $2a+u-2v\in\Lambda$ has sup norm below seven and parity $u$. Thus for 4 one may equivalently require full rank after reduction modulo two.

## Why one failure propagates

Suppose a fixed nontorsion unit $\beta$ of degree $d$ has $h=\ln M(\beta)<(\ln2)/L$, with minimal polynomial $P$. For every sufficiently large prime with a root $x$ of $P$, reduction $\beta\mapsto x$ preserves all the zero tests

~~~math
      W(x)=0\pmod p\quad\Longleftrightarrow\quad W(\beta)=0,
       \qquad W\in\mathbb Z[T],\quad \deg W\lt m,\quad
                              \|W\|_\infty\le7 .                       \tag{4}
~~~

Here the last norm is the maximum coefficient magnitude. Indeed any nonzero algebraic integer $W(\beta)$ would have absolute norm at most

~~~math
                  (7m)^d e^{mh}<2^{n-1}\lt p
~~~

eventually, since $\ln2-Lh>0$ is fixed. Vanishing under reduction would force the norm to be divisible by $p$. The same argument on $T^j-1$ for $1\le j\le m$ ensures the order condition, using the bound $2^d e^{mh}$.

Now a solution in 3 would give $W=2\sum b_i T^i-1$ in (4). Its vanishing would make $1/2$ an algebraic integer. And every short relation from 4 is divisible by $P$ by (4), so their rational rank is at most $m-d$. Their rank modulo two is at most $m-d$ as well by monic division. Thus 3 and 4 both fail. This proves the converses since 2 implies 3 by $5A\subseteq6A$ and translation and 5 implies 4.

The proportion of the primes of bit length $n$ at which $P$ has a root is at least $1/d-o(1)$. Indeed its mean number of roots is $1+o(1)$ by the [prime ideal argument for a fixed polynomial](an-exact-finite-list-for-adding-positions-instead-of-repeating-the-set.md#equality-with-the-list), and it has at most $d$ roots. This proves the assertions about sequences of prime sizes.

There is a quantitative consequence in the opposite direction. If **any** test 2–5 fails at one input $p_0,x_0$, (1) and the chain argument imply $t\le2\pi/7$ there. One may take $\lambda=0.1$ in (2) since $2\ln 2/68<0.1<\ln(7/(2\pi))$. Hence one gets a fixed polynomial of degree $d<10\ln p_0$. At every sufficiently large bit length all four tests then fail simultaneously at some eligible multiplier for a proportion at least $1/(10\ln p_0)$ of primes. The starting bit length can depend on the original input.

## A finite consequence for doubling and singularities

At a single input put

~~~math
           B=\log_2(p/|A|),\qquad g=\log_2(|A+A|/|A|).
~~~

Whenever $5A=\mathbb F_p$ we have $B\le5g$. Indeed for a nonempty $X\subseteq A$ minimizing $|X+A|/|X|$, the [minimal growth inequality](one-doubling-ratio-and-the-density-of-the-binary-set.md#why-the-density-condition-involves-logarithms-of-the-doubling-ratio) gives $p=|X+5A|\le 2^{5g}|X|$.

More generally if $qA\ne\mathbb F_p$ for an integer $q\ge5$, then $\pi/t\ge(q+2)/2$. Otherwise apply (1) to an integer representative minus the constant vector with entries $q/2$. The resulting integer representative has coordinates strictly between $-1$ and $q+1$. Thus (2) applies for every $\lambda$ with

~~~math
                  2b/m\le \lambda<\ln((q+2)/(2\pi)).
~~~

Suppose $B>5g$. Here $g>0$ since $A$ is proper and contains zero and one. For $B/g\le60$ take $q=5$, $\lambda=0.1$. Otherwise use the [binary digit inequality (4)](one-doubling-ratio-and-the-density-of-the-binary-set.md#why-the-density-condition-involves-logarithms-of-the-doubling-ratio) at $j=\lfloor B/(6g)\rfloor$, $q=2^j+1$. This gives $|qA|\le2^{(3j+1)g}|A|\lt p$. Now $\lambda=(j\ln2)/2$ is admissible. In both cases $d<b/\lambda$, giving

~~~math
            \boxed{ B>5g\quad\Longrightarrow\quad
                      d\ll g(\ln p)/B,\quad \ln M(P)<(\ln p)/m .}      \tag{5}
~~~

This criterion works down to a linear threshold in $g$. The [inverse from doubling](one-doubling-ratio-and-the-density-of-the-binary-set.md#the-finite-inverse-from-doubling) gives the stronger degree bound $7g$ and exact transfer when $B$ exceeds a constant times $(1+g)\log_2(2+g)$.

Finally take the [all-prime coefficients](gaussian-expansion-from-one-binary-set-in-every-prime-cycle.md#entirety-of-the-series-over-all-prime-sizes)
$`b_L(q)=\sup_{p,x:\,qA\ne\mathbb F_p}|A|/|qA|`$, using zero for an empty class. If 1 holds, the series has degree at most four. If 1 fails, every coefficient is positive and the first singular derivative at one has order $d_L-1$, where $d_L$ is the least degree violating 1, by the [integer decay theorem](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#the-abelian-and-tauberian-statements). In particular

~~~math
             \boxed{ b_L(5)=0\quad\Longleftrightarrow\quad
                    \sum_{q\ge1} b_L(q) z^q
                      \text{ extends analytically through }1 .}
~~~

This coefficient takes a supremum over **all** prime sizes. The fifth coefficient of the series restricted to five-bit primes would give no such information. Proving the vanishing of the all-prime coefficient at a single fixed $L$ remains open.
