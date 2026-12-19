# Independent shifts in a direct sum inside the binary support

A small ordinary support can contain a large sum of dilates of the same set. We make the sum **direct** by taking the set from a sparse progression. Each summand also has its own free shift, which can be recovered from the total. The resulting product can retain a fraction tending to one of the log cardinality of the original binary support.

## A test in a prime cycle

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x$ a residue of multiplicative order at least $n$. Write $A$ for the binary sums of the first $n$ powers, starting at exponent zero, and $S=\ln|A|$. For $k\ge2$ put

~~~math
 A_j=\left\{\sum_{0\le a\lt n,\ a\equiv j\bmod k}\epsilon_a x^a:
                       \epsilon_a\in\{0,1\}\right\}\qquad (0\le j\lt k).
~~~

Thus $A=\sum_j A_j$. Use a stride $r\ge k^2$ divisible by $k$, and set $y=x^r$, $M=\lfloor n/r\rfloor$. Fix $0\le L<M$. Seek a set $T$ of binary sums of the first $M-L$ powers of $y$ and residues $z_{ij}$ for $0\le i,j<k$ with these properties.

* For each $i,j$, $t\in T$ and $0\le l\le L$, the element $y^l(z_{ij}+2^i t)$ belongs to $A_j$.
* For every permutation $\pi$ of the $k$ masks form

~~~math
              \sum_{i=0}^{k-1} y^{l_i}
                         (z_{i,\pi(i)}+2^i t_i) \ \in A .             \tag{1}
~~~

The total must determine **every pair** $(l_i,t_i)$, even without knowing $\pi$. Also require separate recovery of these pairs from $\sum_i 2^i y^{l_i}t_i$.

In particular at any one permutation we obtain a subset of $A$ of cardinality $((L+1)|T|)^k$. All multiplications by powers of two in these formulas are scalar multiplications.

**Theorem 1.** Uniform exponential growth, meaning $S\ge cn$ with an absolute $c>0$ for all sufficiently large $p$ and all eligible $x$, is equivalent to the following assertion. For arbitrarily large fixed integers $k$, at all sufficiently large primes depending on $k$ and all eligible multipliers, there is no such construction with

~~~math
        M\ge k^2,\qquad L=\lfloor M/k\rfloor,\qquad
                           k\ln|T|\ge S/2 .                            \tag{2}
~~~

If growth fails, for **every sufficiently large fixed** $k$ there are arbitrarily large primes admitting the construction with $M$ arbitrarily large and

~~~math
                  k\ln|T|\ge (1-O((\ln k)/k))S .                      \tag{3}
~~~

The same estimate holds at the initial alphabet level of the [common-prime experiment](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#a-finite-experiment) under failure, there with a growing $k$ and with $n$ the experiment's word length. The exclusion in (2) remains open.

## A quantitative construction

Take a nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $H$. Suppose that $\alpha^k$ and $\alpha^r$ both have degree $d$, where

~~~math
       kH\le\tfrac12\ln(49/48),\qquad
       q=2^k,\qquad
       r=k\left\lceil\frac{\ln q+\ln k}{kH}\right\rceil .
~~~

In particular $r\ge k^2$. Use $x=\alpha$ with the same notation, at a word length $n$ with $M>L$. Whenever the right side below is positive, the construction gives

~~~math
 \boxed{\displaystyle
   \ln|T|\ \ge\ (M-L)\ln2
     - C\left(\frac{M\ln(2k)}{k^2}
              + k^2 d\ln(2nq)+ k\ln(2k(L+1))\right).}                \tag{4}
~~~

All constants are absolute. For example $L=\lfloor M/2\rfloor$ allows independent shifts through half the sparse progression. For the application with $L=\lfloor M/k\rfloor$ almost all its sites remain available.

### A common set for every mask

Write $N=n-rL$ and let $A_j'$ denote the restriction of $A_j$ to $[0,N)$. Since $\alpha^k$ retains degree, its log measure is $kH$ by counting conjugates. The [binary support bound (8)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives

~~~math
                 \ln|A_j'|\ge\lfloor N/k\rfloor kH\ge NH-kH.
~~~

Start with all $2^{M-L}$ binary words $w$ of length $M-L$. Use $w(X)$ for the polynomial with those coefficients. For each pair $i,j$ in turn, keep words for which $a-2^i w(y)$ takes a common value $z_{ij}$ for some $a\in A_j'$. For any set of surviving words the number of possible values of this difference is at most

~~~math
                           \exp(NH+Cd\ln(2nq)).                        \tag{5}
~~~

Indeed the expressions have degree below $N$ in $\alpha$ and coefficient magnitudes at most $q$. At each conjugate $\beta$ scale by dividing by $\max(1,|\beta|)^{N-1}$. The scaled values have moduli at most $Nq$. For distinct outputs the product of scaled distances over all embeddings is at least $e^{-(N-1)H}$ by the algebraic norm. Thus some distance is at least $e^{-(N-1)H/d}$. Partition the $d$ real coordinates, using real and imaginary parts at one embedding of each complex pair, into cubes of side $e^{-(N-1)H/d}/2$. This proves (5). It also gives $S\le nH+Cd\ln(2n)$ for the original binary sums.

For each word there are $|A_j'|$ distinct differences. Averaging therefore loses at most $O(d\ln(2nq))$ in log word count per pair. This works on words even if there are repeated readings. The same $z_{ij}$ now works throughout the shift range since $r$ is divisible by $k$ and $y^l A_j'\subseteq A_j$ for $0\le l\le L$. Both estimates used the shortened width $N$, so the loss from averaging has no term proportional to $L$.

### Counting the possible difference vectors

For any fixed value $b$ in the field, the number of integer vectors $v$ with $M$ coordinates, $|v_a|<q$ and $v(y)=b$ is at most

~~~math
                         \exp(C M\ln(2k)/k^2).                         \tag{6}
~~~

Here $v(X)$ uses those coordinates as polynomial coefficients. Subtract one solution if there is any. The resulting vectors $u$ have norm squared at most $4q^2M$ and vanish at $y$. Let $P$ be the minimal polynomial of $y$. If $M\le d$ then $u=0$. Otherwise write $u=\sum_{j=0}^{M-d-1}c_j X^jP$ with integer coefficients $c_j$ by monic division.

Orthogonalize the shifts of $P$ starting with the lowest. Each orthogonal residual $g_j$ is $P$ times a monic real polynomial. By Jensen and Parseval its norm is at least $e^{rH}\ge kq$, since $y$ retains degree and has log measure $rH$. The coefficient of $g_j$ in $u$ is $c_j+\theta_j$, where $\theta_j$ depends only on $c_i$ with $i>j$. Hence

~~~math
                 \sum_j |c_j+\theta_j|^2\le 4M/k^2 .
~~~

Encode $u$ by the integers $`b_j=c_j-\mathop{\mathrm{round}}(-\theta_j)`$ with a fixed tie rule. Reading backwards recovers all $c_j$. By nearest integer rounding $|b_j|\le 2|c_j+\theta_j|$. Thus $\sum_j |b_j|\le\sum_j b_j^2\le16M/k^2$. With $D=\lfloor16M/k^2\rfloor$ there are at most $2^D\binom{M+D}{D}$ codes by counting absolute values and their signs. The usual binomial bound gives (6), including $D=0$.

### Decoding even the shifts

For a collision between two instances of (1), fix the two permutations and both shift lists. In the untranslated case just use zero translation constants. Then

~~~math
     v(X)=\sum_{i=0}^{k-1} 2^i
       \left(X^{l_i}w_i(X)-X^{l'_i}w'_i(X)\right)
~~~

has one fixed value at $y$, given by the difference of the translation terms. Its coefficients have magnitude below $q$ and its degree is less than $M$. Thus (6) applies before any words are chosen.

Suppose some input pair consisting of a shift and a word differs. At the first such index $i$ the coefficients of $v$ are divisible by $2^i$, and in $\mathbb F_2[X]$ we must have

~~~math
                 X^{l_i}w_i+X^{l'_i}w'_i=(v/2^i)\bmod 2 .             \tag{7}
~~~

For each fixed set of data including $v$ and $i$, join two **different** surviving words by an edge if they satisfy (7) in either order. Each word has at most two neighbors from these data, since multiplication by a monomial is injective. If $l_i\ne l'_i$, also forbid a word that satisfies (7) paired with itself. There is at most one, since $X^{l_i}+X^{l'_i}$ is a nonzero polynomial over the field. Equal shifts and equal words cannot give the first difference.

The total number of data sets is at most

~~~math
             B=2k(k!)^2(L+1)^{2k}\exp(CM\ln(2k)/k^2).
~~~

Remove at most $B$ forbidden words and take a greedy independent set in the graph of maximum degree at most $2B$. Positivity of the right side of (4) with a sufficiently large absolute constant ensures that at least $2B$ words had survived averaging. Thus the cost of this step in log size is at most $\ln(2(2B+1))$.

The independent set excludes any collision changing even one input pair. In particular it gives distinct values $w(y)$, by changing just one word in an untranslated sum. Taking these values as $T$ proves (4).

## Consequences for the prime tests

Any reduction of $\alpha$ to a residue $x$ preserving the partition of readings with digits from zero through $q-1$ at width $n$ preserves every conclusion. For (1) use the binary representatives on the disjoint masks. For the untranslated sums the digits on the sparse progression are at most $q-1$. The translation constants are differences of algebraic integers and reduce as well.

If uniform growth holds, (2) would give $cn/2\le k\ln|T|\le kM\ln2\le n(\ln2)/k$, impossible for sufficiently large fixed $k$.

If growth fails, there exist nontorsion units of arbitrarily small log measure by the [ordinary comparison (5)](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). For each sufficiently large fixed $k$ choose one satisfying the displayed smallness condition, of least degree among such units. Every positive power retains the degree. Indeed the norm to the field generated by that power has log measure at most $H$ by grouping conjugates and is nontorsion, since raising the norm to the power gives a positive power of the unit. A proper subfield would contradict minimal degree.

There are arbitrarily large primes with a root of the minimal polynomial modulo $p$. Otherwise let $D$ be the product of the finitely many such primes. The values of this polynomial at multiples of $D$ are congruent to its unit constant term modulo each of them and grow unboundedly in magnitude, a contradiction. For these primes take $n=\lceil\log_2 p\rceil$. A nonzero native difference through digit bound $q-1$ has log absolute norm at most $nH+d\ln(2nq)<\ln p$ eventually. This proves preservation, and applying it to $\alpha^j-1$ for $0<j<n$ gives the required order.

With $L=\lfloor M/k\rfloor$, we have $M\to\infty$ for fixed $k$, and

~~~math
       rH=k\ln2+\ln k+O(kH),\qquad
       nH\le S\le nH+O(d\ln(2n)).
~~~

The lower bound is again the binary support theorem. In (4) the terms $k^2d\ln(2nq)+k\ln(2k(L+1))$ are eventually at most $M/k^2$. This proves (3) and the equivalence.

Finally take the [initial-level winner](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#every-degree-is-a-strict-record) at $n=8^J$ under failure. Its lift has $d\le 2^J$, all powers retain degree, $H\to0$ and $H\gg(\ln J/J)^3$ by the [intercept bounds](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#the-total-cost-of-switching-minimizers). Choose $k=\lfloor \ln(49/48)/(2H)\rfloor$. Then $k\to\infty$, $k=O(J^3)$ and $M\asymp n/k^2$. Again the two error terms are eventually below $M/k^2$. The [digit transfer](one-prime-and-the-decreases-of-rounded-doubling-ratios.md#lifting-a-single-minimum) covers $q-1$, giving (3) at every such winner for large $J$.

## A test using only two affine maps

We can discard the masks and the simultaneous shifts in (1). The next test works directly at each prime, without selecting a minimizer. The map involving $x$ certifies that the powers at stride $k$ retain the full field. The map involving $2$ gives four distinct differences per digit.

Take $n=\lceil\log_2 p\rceil$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$ as in Theorem 1. Use

~~~math
     b=\lfloor n/(8\log_2 n)\rfloor,\qquad
     2\le k\le b,\qquad m=\lfloor b/k\rfloor,\qquad
     B=\left\{\sum_{i=0}^{m-1}\epsilon_i x^{ki}:
                                  \epsilon_i\in\{0,1\}\right\}.
~~~

Write $`a\cdot B=\{a t:t\in B\}`$. Define

~~~math
 \begin{aligned}
       U(p,x,k)&=\max_{z,w}
                 |B\cap(z+2\cdot B)\cap(w+x\cdot B)|,

       \\ R(k)&=\sup_{p,x}\frac{\ln U(p,x,k)}{\ln|B|} .
 \end{aligned}                                                        \tag{8}
~~~

The supremum is over the stated range, so $m\ge1$. Let $h$ be the infimum of log measures over nontorsion algebraic units and $\gamma=\tfrac12\ln(49/48)$.

**Theorem 2.** For every integer $k\ge2$,

~~~math
 \begin{aligned}
        kh<\gamma &\quad\Longrightarrow\quad R(k)=1,
        \\ kh\ge 10 &\quad\Longrightarrow\quad
                           R(k)\ll (1+kh)e^{-2kh}.
 \end{aligned}                                                         \tag{9}
~~~

The first conclusion holds also with a limsup over primes tending to infinity. Thus **one fixed stride** with $R(k)<1$ proves $h\ge\gamma/k$. By the ordinary comparison this is equivalent, as an existence test, to uniform exponential growth. The power series $\sum_{k\ge2} R(k)z^k$ is either exactly $z^2/(1-z)$ or has radius at least $e^{2h}>1$. Determining which holds is open.

There is an absolute-scale alternative. If growth fails, there are arbitrarily large fixed strides $k$ at which arbitrarily large primes admit

~~~math
                         \ln U(p,x,k)\ge \gamma m/4 .                 \tag{10}
~~~

If growth holds, (10) is impossible for every sufficiently large $k$. Thus an upper bound strictly below this linear rate for all large strides would suffice even without comparing to the size of $B$.

### Lifting the two maps

Assume $U>1$. Two points of the triple intersection yield

~~~math
                f(x^k)=xg(x^k)\ne0
~~~

for signed polynomials $f,g$ of degree less than $m$. Since the two residue classes modulo $k$ are different, $f(X^k)-Xg(X^k)$ is nonzero, with coefficients in $`\{0,\pm1\}`$ and degree less than $b$. Remove initial zeros and choose a monic irreducible factor vanishing at $x$ modulo $p$. Its root $\alpha$ is a unit of degree $d<b$. It is nontorsion. Indeed a cyclotomic order $t$ would satisfy $t\ge n$ by reduction, hence $\varphi(t)\ge t/(1+\log_2 t)>b$. For the totient bound, the $j$-th distinct prime dividing $t$ is at least $j+1$, and there are at most $\log_2 t$ of them.

By Jensen and Parseval, $M(\alpha)\le\sqrt b$. Every polynomial $F$ of degree below $b$ with coefficient magnitudes at most three vanishes at $x$ precisely when it vanishes at $\alpha$. Indeed a nonzero native value has absolute norm at most

~~~math
           (3b)^d M(\alpha)^b\le(3b^{3/2})^b\lt p ,
~~~

by the choice of $b$, so cannot reduce to zero. The converse is monic divisibility. This is the short-prefix argument of the [residue-class test](../2026-12-13/a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#what-a-failed-comparison-implies-at-the-original-width). In particular $\alpha=f(\alpha^k)/g(\alpha^k)$, so $y=\alpha^k$ has log measure $t=kH$, where $H=\ln M(\alpha)$.

For each point of the intersection fix one binary representative $u$ of that point in $B$ and one representative $v$ of its preimage in $B$ under the map $a\mapsto z+2a$. The vectors $u-2v$ are distinct since each coordinate determines both bits, and all have the same value at $y$ by transfer of differences. After subtracting a fixed vector, each has squared norm at most $9m$. The rounding proof of (6), with $e^t$ in place of $kq$, gives

~~~math
           U\le 2^D\binom{m+D}{D},\qquad D=\lfloor36m e^{-2t}\rfloor .
                                                                         \tag{11}
~~~

Indeed the squared orthogonal coefficients sum to at most $9m e^{-2t}$, and nearest integer coding costs a factor four. The same bound holds for every fiber of the ordinary binary reading on the $m$ sites. For $t\ge10$, the log of (11) is at most $36m e^{-2t}(2t+2)$ by the binomial bound. Hence $\ln|B|\ge m\ln2-36m e^{-2t}(2t+2)\ge m/2$. This proves the second part of (9), and excludes (10) at large $k$ when $h>0$.

### The large intersections

If $kh<\gamma$, choose a nontorsion unit with $kH<\gamma$ of least degree under this condition. As before, all powers retain degree. Reduce at arbitrarily large primes as above. The binary support bound at $\alpha^k$ and the embedding count (5) give

~~~math
 \begin{aligned}
     mkH &\le \ln |B|\le mkH+O(d\ln(2mk)),
     \\ \ln |B-2\cdot B|,\quad \ln |B-x\cdot B|
         &\le mkH+O(d\ln(2mk)).
 \end{aligned}
~~~

Every triple $(u,v,a)\in B^3$ contributes the point $u$ to the intersection at $z=u-2v$, $w=u-xa$. At fixed translations the point determines the triple. Thus

~~~math
       U\ge\frac{|B|^3}{|B-2\cdot B|\,|B-x\cdot B|},\qquad
       \ln U\ge mkH-O(d\ln(2mk)).
~~~

Sending $p$ to infinity with this unit fixed proves the first part of (9). If $h=0$, take units with $H\to0$ having least degree among units of log measure at most their own, and take $k=\lfloor\gamma/H\rfloor$. Then $kH\ge\gamma/2$ eventually and the support bound allows equality at $\gamma$. The estimate for $\ln U$ proves (10).

### At the initial common-prime winner

At the winner used for (3) we can take $m=\lfloor n/k\rfloor$ and omit the map involving $x$. Indeed all powers retain degree and the digit transfer through three already holds. With $B$ on these $m$ sites and $U'=\max_z|B\cap(z+2\cdot B)|$, (11) holds directly. In the opposite range $kH\le\gamma$, averaging gives

~~~math
        \ln U'\ge 2\ln|B|-\ln|B-2\cdot B|
                        \ge mkH-O(d\ln(2n)).
~~~

If growth fails then for every fixed $k$ the ratio $\ln U'/\ln|B|$ tends to one. At the growing stride $k=\lfloor\gamma/H\rfloor$ we have $\ln U'\ge\gamma m/4$ eventually. These assertions use $d\le2^J$ and $H\gg(\ln J/J)^3$ as before.
