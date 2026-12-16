# Sparse rational combinations in a cyclotomic field

Let $K=\mathbb Q(\zeta_N)$ for a primitive $N$th root of unity and use the norm
~~~math
                 \|Z\|_2^2=\frac{1}{[K:\mathbb Q]}
                           \sum_{\sigma:K\hookrightarrow\mathbb C}
                                  |\sigma Z|^2.
~~~
This norm is invariant under multiplication by a root of unity. Passing to a larger number field does not change it. Suppose $Z$ is given as a sum of $k\ge1$ rational multiples of $N$th roots, with arbitrary coefficients. For every fixed $1/2<a<1$ there is a representation
~~~math
         Z=\sum_{v=0}^{N-1} b_v\zeta_N^v,\qquad
         \sum_v|b_v|
           \le C_a k^a(\log(2k))^{C_a}\|Z\|_2 .                      \tag{1}
~~~
Each $b_v$ is an integer combination of the original coefficients, so any common denominator still works. The roots used can change. Equivalently for every $\epsilon>0$ the right side can be replaced by $C_\epsilon k^{1/2+\epsilon}\|Z\|_2$. The exponent $1/2$ is necessary. Take the sum of distinct powers $1,\zeta,\ldots,\zeta^{k-1}$ with $\zeta$ of order $2^b$ and $k\le 2^{b-1}$. Its norm is $\sqrt k$. The powers are orthonormal and constitute part of a basis in which all $2^b$th roots are signed basis vectors, so the least coefficient sum in that field using those roots is $k$.

## Removing one prime from the conductor

At any stage there is a list of $m$ terms, each a rational coefficient times a root of unity. We call $m$ the budget and allow empty lists to have budget zero and value zero. Use $m^a\|F\|_2$ for the value $F$ of the list. Zero coefficients may be discarded. When a branch has zero value we may terminate that branch.

Write $N=p^b M$ with $(M,p)=1$. Each term splits into a $p^b$th root and an $M$th root, and embeddings of the two cyclotomic fields run independently. If $b>1$, partition terms by the exponent of the $p^b$th root modulo $p^{b-1}$. Terms in different classes are orthogonal after averaging over the $p^b$ component: the sum of the $p^b$th character over units vanishes at any index not divisible by $p^{b-1}$. This follows by grouping lifts of a unit modulo $p^{b-1}$, which gives a complete sum over the $p$th roots. Factor out a common $p^b$th root in each class. There only $p$th roots remain in that component. If the new blocks have budgets $m_i$ and squared norms $Q_i$, the sum of their weighted norms is at most
~~~math
      \Big(\sum_i m_i^{2a}\Big)^{1/2}\Big(\sum_i Q_i\Big)^{1/2}
             \le m^a\|F\|_2,
~~~
by orthogonality and $2a\ge1$. All phases factored out are recorded so the final representation is for $Z$ itself. The step is empty for $b=1$. At $p=2$ the remaining roots are signs, absorbed into the rational coefficients at zero loss.

For an odd prime write a remaining block as $F=\sum_{i=0}^{p-1}\zeta_p^i f_i$ over $\mathbb Q(\zeta_M)$, where the coefficient lists have budgets $a_i$ with $\sum a_i=m$. Reindexing labels, denote a largest budget by $a_1$, and put $s=m-a_1$. All vector norms below are over the embeddings of the remaining field. The local Gram matrix of $r$ distinct $p$th roots has diagonal entries $1$ and off-diagonal entries $-1/(p-1)$. Independence of the two fields gives the same Gram formula on vector-valued $f_i$. We will replace this block by an expansion in $p$th roots with coefficient lists over the smaller field so that
~~~math
       \sum_{\text{children }i} b_i^a\|F_i\|_2
              \le (1+C_a/p)m^a\|F\|_2,                              \tag{2}
~~~
where $b_i$ is the new budget. A single occupied digit merely factors out a root and costs exactly one.

## Fewer than half the digits

Let $2\le r<p/2$ be the number of occupied digits. Keep the nonempty $f_i$. The inverse of the scalar Gram is $(1-1/p)(I+\mathbf1\mathbf1^*/(p-r))$. By dual Cauchy–Schwarz the squared sum of the weighted child norms is at most
~~~math
        \|F\|_2^2\left(\sum_i a_i^{2a}
                 +\frac{(\sum_i a_i^a)^2}{p-r}\right).                \tag{3}
~~~
Indeed take the Hilbert-space vectors of length $a_i^a$ in the direction of $f_i$, using zero for a zero vector. Pair this tuple with the tuple of the $f_i$ in the Gram inner product, using the inverse Gram on the dual tuple. The displayed inverse and the triangle inequality give (3).

There is slack in the first sum. Since $0<2a-1<1$,
~~~math
          \sum_i a_i^{2a}\le m a_1^{2a-1}
                \le m^{2a}-(2a-1)m^{2a-1}s .                          \tag{4}
~~~
Concavity gives $\sum a_i^a\le m^a+p^{1-a}s^a$. Thus the second term in (3) is $O(m^{2a}/p+p^{1-2a}s^{2a})$. For sufficiently large $p$ depending only on $a$, the term involving $s^{2a}\le m^{2a-1}s$ is absorbed by (4). Taking square roots proves (2).

## At least half the digits, including all of them

Include the empty digits with zero coefficients. Set $\bar f=p^{-1}\sum_i f_i$, $v_i=f_i-\bar f$ and $S=\sum_i\|v_i\|_2^2$. The Gram formula on all $p$ digits gives $\|F\|_2^2=pS/(p-1)$. Among the $\lfloor p/2\rfloor$ smallest budgets discard index $1$ if it occurs, and choose a remaining index $h$ minimizing $\|v_h\|_2$. With $q=\lfloor p/2\rfloor-1$, $R=S-\|v_1\|_2^2$ and $t=a_h$, for $p\ge7$,
~~~math
                  \|v_h\|_2^2\le R/q,\qquad t\le 3s/p.
~~~
For the second bound at least $\lceil p/2\rceil-1$ of the other budgets distinct from $a_1$ are at least $t$. Replace the original coefficients by $F_i=f_i-f_h=v_i-v_h$ for $i\ne h$ and omit digit $h$. Their weighted sum with the original phases still equals $F$ because $\sum_i\zeta_p^i=0$. Each new budget is bounded by $b_i=a_i+t$, even when $f_i$ was empty.

Write $w_i=b_i^a$, $L=\sum_{i\ne h}w_i$ and $T=\sum_{i\ne h,1}w_i^2$. The triangle inequality and Cauchy–Schwarz give
~~~math
 \begin{aligned}
  \sum_{i\ne h}w_i\|v_i-v_h\|_2
     &\le w_1\|v_1\|_2+(\sqrt T+L/\sqrt q)\sqrt R,\\
  \Big(\sum_{i\ne h}w_i\|v_i-v_h\|_2\Big)^2
     &\le S\left(\sum_{i\ne h}w_i^2+2\sqrt T\,L/\sqrt q+L^2/q\right).
 \end{aligned}                                                       \tag{5}
~~~
For $b=2a\in(1,2)$ use $(z+t)^b\le z^b+C_b(t z^{b-1}+t^b)$, from integration of the derivative. Concavity gives $\sum_i a_i^{b-1}\le p^{2-b}m^{b-1}$. With $t\le3s/p$ we get
~~~math
             \sum_{i\ne h}w_i^2
             \le\sum_i a_i^{2a}+O_a(p^{1-2a}m^{2a-1}s).
~~~
Also $\sum_{i\ne h,1} b_i\le4s$, so $\sqrt T\le(4s)^a$ and $L\le m^a+p^{1-a}(4s)^a$. Set $y=s/m$. Subtracting $m^{2a}$ from the bracket in (5) and dividing by $m^{2a}$ gives an upper bound
~~~math
 -(2a-1)y+
 O_a\!\left(p^{1-2a}y+p^{-1/2}y^a
                 +p^{1/2-a}y^{2a}+p^{-1}\right).
~~~
Here (4) supplies the negative term. For any fixed $\eta>0$, Young's inequality gives $p^{-1/2}y^a\le\eta y+C_{a,\eta}p^{-1/(2(1-a))}$. The exponent on $p$ is greater than one. Choose $\eta$ small enough, use $y^{2a}\le y$, and then take $p$ large enough in terms of $a$ to absorb all terms proportional to $y$. The bracket is at most $m^{2a}(1+O_a(1/p))$. Since $S\le\|F\|_2^2$, this proves (2).

For the finitely many smaller odd primes, one uniform estimate per prime suffices. With at least two occupied digits choose any pivot and use $f_i-f_h$. Every child norm is at most $\sqrt{2S}$ and each budget at most $m$. Thus the weighted sum is at most $\sqrt2(p-1)m^a\|F\|_2$. Enlarging $C_a$ over this fixed set of primes gives (2) as stated.

## Total cost over the prime factors

Process one prime at a time until no conductor remains. Each terminal list then represents one rational scalar times the recorded root of unity. A nonzero terminal contribution has budget at least one, so its absolute coefficient is at most its weighted norm. Whenever different terminal phases coincide, combining their coefficients only decreases the sum of absolute values.

The total weighted norm at the terminal nodes is at most the initial weighted norm times the largest product of the local factors in (2) on a single path. This follows inductively by dividing child weights by their parent's allowed growth factor before summing. Each prime $p\le k$ occurs at most once on a path and their factors have product $O_a((\ln(2k))^{C_a})$ by the reciprocal-prime sum estimate. Budget never increases along a path: in the pivot expansion each child uses only the terms from two different original index groups. For sufficiently large $k$, at every prime $p>k$ with at least two active digits, the path budget decreases by at least one. In the sparse case the other group costs a term. In the dense case $r\ge p/2$ ensures at least three occupied digits, and at least one group outside the two in the child is lost. Thus each path has at most $k$ nontrivial factors from primes $p>k$, of total logarithm at most $C_a$. Orthogonal splits and single occupied digits require no factor. For bounded $k$, the same reasoning applies to primes above a fixed absolute threshold where the large-prime argument applies; the remaining finite set contributes a constant depending on $a$. This proves (1). [Reciprocal-prime sum, Cochrane, §11.5](https://www.math.ksu.edu/~cochrane/m706/m706s20/m706s20notes.pdf#page=111)
