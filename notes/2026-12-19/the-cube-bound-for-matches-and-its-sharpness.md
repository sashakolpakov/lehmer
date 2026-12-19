# The cube bound for matches and its sharpness

The [match counts](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) satisfy

~~~math
 \boxed{\displaystyle
 J(m)\ \ge\ 2^{-\sum_{i=0}^{m-1} d_i}\ \ge\ 2^{-mD(m)},\qquad
 d_i=1-\frac{\sum_s L_s(y^i)}{Z}.}                                      \tag{1}
~~~

In particular, for $m\ge2$,

~~~math
           J(m)+D(m)\ge\frac{1+\ln(m\ln2)}{m\ln2}.                    \tag{2}
~~~

This follows by minimizing $2^{-mx}+x$ on $0\le x\le1$. It gains a logarithm over the triangle inequality. The proof uses only that the translations are sums of independent fair bits and that matches use the smaller of two counts. With these assumptions alone the bound has the best possible leading term, even for powers in prime fields.

## Proof by counting the edges that stay inside

Let $F_s$ be any nonnegative integer arrays on a finite abelian group with positive total $Z$. Use arbitrary displacements $v_i$ in place of $y^i$. Write $S(b)=\sum_{i<m} b_i v_i$ for a binary vector $b$. For each $s,x$ and integer $t\ge1$ form the subset of the binary cube

~~~math
          A=A_{s,x,t}=\{b:F_s(x+S(b))\ge t\},\qquad
                  a=2^{-m}|A|.
~~~

All sums below use the nonempty sets, counted with their indices. Summing $a$ gives $Z$. Summing $a^2$ gives $ZJ(m)$, by counting two independent vertices, changing variables by one of their sums and then summing the levels $t$. Thus under the probabilities $a/Z$,

~~~math
                           J(m)=\mathbb E a .
~~~

For a nonempty set $A$ let $e_i(A)$ be the fraction of its vertices that leave it on flipping bit $i$. Then $\mathbb E e_i(A)=d_i$. Indeed summing the mass that stays in $A$ counts pairs of neighboring vertices with a common level. They give the matches for either $v_i$ or $-v_i$, with equal totals.

For a uniform vertex $B$ of $A$, the entropy in bits of $B_i$ given the other coordinates equals $1-e_i(A)$. The two possible choices are equally likely whenever both are available. Summing these conditional entropies gives at most the joint entropy $\log_2 |A|$, by conditioning on just the earlier coordinates in the chain rule. Thus

~~~math
          -\log_2 a\le\sum_i e_i(A).
~~~

Jensen's inequality gives $-\log_2 J(m)\le\sum_i d_i$. The sum of the $m$ losses at each cut is at most $m$ times the maximum there. This proves (1).

## Where special information on returns is needed

For any $0\le k\le m$ we can approach $D(m)=k/m$ and $J(m)=2^{-k}$ with a single indicator array and the required powers $1,y,\ldots,y^{m-1}$. This shows exactly why the special form of the arrays in the match test matters.

Take $m$ boxes in $\mathbb Z^m$. In box $j$ the $k$ coordinates starting at $j$ in cyclic order are fixed at zero. Each other coordinate ranges from zero through $B-1$, for an integer $B\ge2$. Encode vectors by summing their coordinates times $y^i$ with an integer $y>2B+2$. Add $3j y^m$ to the code of box $j$, for $0\le j<m$. Take the union of the codes in a prime field with $p>10(m+1)y^m$. The encoding still separates the boxes and is injective after extending every coordinate by one unit in both directions. This follows by taking residues successively modulo $y$ in differences, whose lower digits have absolute values at most $B+1$. For fixed $m,B$ and all sufficiently large primes there is such a $y$ of order at least $\lceil\log_2 p\rceil$. The smaller orders exclude at most $\sum_{j\le\lceil\log_2 p\rceil}j$ residues by polynomial root counting, fewer than the available integers.

Use the indicator of the union. Each displacement $y^i$ loses fraction one on a fixed coordinate and $1/B$ on a free one. A random subset difference must vanish on all fixed coordinates to contribute, and on each free coordinate the expected retained fraction is $1-1/(2B)$. Therefore

~~~math
         D(m)=k/m+(1-k/m)/B,\qquad
                   J(m)=2^{-k}(1-1/(2B))^{m-k}.
~~~

Let $B$ grow, and take $k=\lceil\log_2 m\rceil$ to attain the leading term of (2). This construction imposes no return constraint on the array. For the actual counts the [square root test](a-square-root-test-for-matches-at-every-large-block-length.md) describes a larger lower bound that would suffice.
