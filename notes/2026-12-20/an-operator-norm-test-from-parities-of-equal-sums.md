# An operator norm test from parities of equal sums

The [cube of neighbouring positions](independent-signs-on-a-cube-of-neighbouring-positions.md#a-random-box-of-masks) allows a test in which **no signs have to be found**. It asks how closely a matrix of cyclic characters can approximate prescribed binary rows, with the error measured in real operator norm. Its threshold is $\sqrt 2$ for $k-1$ rows on $k$ sites.

## A finite matrix inequality

Use an odd prime $p$, $n=\lceil\log_2 p\rceil$ and a multiplier $x$ of order at least $n$. Write $k$ for the least even integer at least the base-two log of the number of binary sums of the first $n$ powers. Use $k$-sets $S$ with line gaps greater than $\lfloor(1-\delta)n/k\rfloor$ for a fixed $0<\delta<1$, and write $s_1<\cdots<s_k$ for their positions. Assume $k\le n$. Put $w_i$ equal to the integer representative in $[0,p)$ of $x^{s_i}$.

Fix a binary matrix $B$ with $h\le k-1$ independent rows over the two-element field, all of even weight. Fix $h$ bits $q_j(S)$, each a polynomial modulo two of bounded degree in the membership bits of $S$. Constant zero bits are allowed. For instance one can use the $k-1$ rows testing adjacent pairs, with either choice of constant bit on each row.

After seeing $S$ allow any integer matrix $A$ and any $c\in\mathbb Z^h$ such that

~~~math
              A\equiv B\pmod 2,\qquad
              \sum_{i=1}^k A_{ji}\equiv 2q_j(S)\pmod4 .
~~~

Define the real error and its least possible Euclidean operator norm by

~~~math
             E=A-\frac4p c w^{\mathsf T},\qquad
             \Lambda(S)=\min_{A,c}\|E\|_{2\to2}.                     \tag{1}
~~~

This is a finite minimization. Reduce $c$ modulo $p$ and absorb multiples of four into $A$. A single admissible matrix gives an upper bound on the minimum and hence a bound on every entry of an error matrix worth testing.

Call $S$ successful if it splits into equal halves with equal sums of the powers modulo $p$. Take the [sequence forced by failure of uniform growth](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-single-coefficient-in-the-prime-cycle). For every fixed $\epsilon>0$, uniformly over $B$ and the functions $q_j$ of any one fixed degree bound, on that sequence we have

~~~math
        \boxed{\displaystyle
          \Pr\left(\Lambda(S)^2\le 2h/k-\epsilon
                   \ \middle|\ S\text{ successful}\right)
                                   \le e^{-\Omega_\epsilon(k)} .}    \tag{2}
~~~

Here $S$ is uniform among the spaced sets. The implicit constant can also depend on $\delta$ and the degree bound. The same conclusion allows choosing the best of $e^{o(k)}$ such specifications by the union bound. In particular at $h=k-1$ the lower threshold for the norm tends to $\sqrt2$.

To prove growth it would suffice, for some fixed $\delta,\epsilon>0$ with $\delta<1$, to beat the squared threshold $2h/k-\epsilon$ on all the spaced sets at every sufficiently sparse eligible input with $k$ large. One can also allow an exceptional fraction exponentially small in $k$, since the success probability on the failure sequence is $e^{-o(k)}$. This sufficient approximation bound is open. In particular, there is no assertion here that rounding each entry separately gives a small operator norm.

## Why a small norm predicts parities

Write a successful signing as $e_i=(-1)^{b_i}=1-2b_i$. Then $w^{\mathsf T}e$ is an integer multiple of $p$. Consequently for each admissible choice in (1),

~~~math
                      (Ee)_j\equiv 2(q_j(S)-(Bb)_j)\pmod4 .
~~~

Each mismatch forces absolute error at least two. Hence

~~~math
           4\,\#\{j:(Bb)_j\ne q_j(S)\}
                         \le \|Ee\|_2^2\le k\|E\|_{2\to2}^2 .        \tag{3}
~~~

There is a useful strengthening from balance. Put $\Pi=I-\mathbf1\mathbf1^{\mathsf T}/k$. In (3) one can replace the operator norm of $E$ by that of $E\Pi$ since $\Pi e=e$. Thus (2) also holds for the smaller minimum obtained by centering each error row at its mean. This is still a finite calculation. After reducing $c$ modulo $p$, add a common multiple of four to all entries of each integer row to put the first error entry in $[0,4)$. A bound on the centered operator norm bounds all differences within each row and hence all entries in this normalization.

The argument allows the choices of $A,c$ to depend on the successful signing itself. Only the predicted parities and their check rows must be specified in advance. If the squared norm is at most $2h/k-\epsilon$, the number of correct parity predictions is at least $h/2+\epsilon k/4$.

The same calculation works with any real matrix $V$ in place of $4cw^{\mathsf T}/p$ if $Ve\in4\mathbb Z^h$ on the signings under consideration. For example at a lift preserving binary equalities, any real linear combinations of the rows of real and imaginary parts of the conjugate powers give zero on all these signings. Thus the same obstruction applies to approximation by such matrices.

## A change of sign coordinates

We justify the needed prediction bound. It matters that (3) involves parities of possibly very many signs. Independence of the pattern at a single site would not suffice.

For each input fix **any bijection** $T$ of the cube $`\{\pm1\}^k`$. Read the signs in order of the positions. For any fixed $r$, use the random box with $m=2^r$ vertices from the [cube proof](independent-signs-on-a-cube-of-neighbouring-positions.md#a-random-box-of-masks). At each vertex $\nu$ apply $T$ to the entire ordered sign vector, obtaining $f^\nu$. For an arbitrary fixed subset $I$ of the output ranks and any fixed $\tau>0$, except with probability exponentially small in $k$, every choice of successful signings at all vertices satisfies, for every table $`a\in\{\pm1\}^m`$,

~~~math
        \left|\#\{i\in I:(f_i^\nu)_\nu=a\}-|I|2^{-m}\right|
                                                       <\tau k .     \tag{4}
~~~

The estimate is uniform over the fixed choices of $T,I$. The order of signs entering $T$ is the increasing order of the centres since the offsets preserve that order.

Here are the extra details for (4). If a violation has probability $e^{-o(k)}$ on a subsequence, condition on it and select violating signings deterministically as in the [entropy budget](independent-signs-on-a-cube-of-neighbouring-positions.md#the-entropy-budget-for-the-box). That argument through the [induction on projections](independent-signs-on-a-cube-of-neighbouring-positions.md#from-a-pair-to-every-projection) uses only the cost of conditioning and the zero vector sum. It yields conditional divergence $D_V=o(k)$ for the suffix labels and sign tables relative to independent uniform ones given the full prefix and suffix positions. Write $j=k-o(k)$ for the suffix length.

Give also the set of missing sorted ranks, at cost at most $\ln\binom kj=o(k)$, and the missing full sign tables, at cost at most $(k-j)m\ln2=o(k)$. Conditional divergence on the suffix increases on average by at most these costs, by the mutual information identity. The suffix positions and missing ranks suffice to put the suffix in sorted order. Complete the signs using the supplied tables. Relative to independent uniform signs on the whole $k$ by $m$ array, the conditional divergence is still $o(k)$ on average, because specifying the missing entries costs at most another $(k-j)m\ln2$ and dropping labels cannot increase divergence.

Under the uniform reference, applying $T$ separately at every vertex preserves the joint uniform distribution. For each $a$ the count in (4) therefore has independent Bernoulli summands, and the chance of a deviation of size $\tau k$ is at most $2e^{-2\tau^2 k}$ when $I$ is nonempty. Take a union bound over the fixed number of tables. The conditional law supported on a violation costs divergence $\Omega(k)$, a contradiction. This proves (4). Allowing $T$ to depend arbitrarily on the missing positions would invalidate this argument.

Complete $B$ to an invertible binary matrix and apply the corresponding bijection on sign bits. Use $I$ consisting of the first $h$ output ranks. The predicted signs $(-1)^{q_j(S)}$ belong on every box to the [small family of polynomial truth tables](independent-signs-on-a-cube-of-neighbouring-positions.md#why-the-tables-obstruct-prediction). For a uniform table the mean best agreement fraction is at most $1/2+\epsilon/16$ for sufficiently large fixed $r$. Choose $\tau$ with $2^m\tau<\epsilon/16$. By (4), averaged over vertices, the number of correct predictions is at most

~~~math
                     h(1/2+\epsilon/16)+k\epsilon/16
                                \lt h/2+\epsilon k/4 .
~~~

Hence the box in which every vertex reaches the bound required by (3) has exponentially small probability. By the [box inequality (2) and preimage count](independent-signs-on-a-cube-of-neighbouring-positions.md#a-random-box-of-masks), the fraction of original sets with such a signing is exponentially small. Explicitly, given the centres let $\alpha$ be the fraction of masks with such a signing. Then $\mathbb E\alpha^m\le e^{-c k}$, hence $\mathbb E\alpha\le e^{-ck/m}$. Passing back to sets costs at most $e^{o(k)}$. Conditioning on success costs another $e^{o(k)}$, proving (2).

## An explicit matrix of differences of exponents

The proof only used that $q_j$ becomes a bounded-degree polynomial in the mask bits when the centres are fixed. For example $q_j$ may be an arbitrary sum modulo two of functions each depending on two sorted positions. Each summand then depends on at most two bits and has degree at most two. The number of summands is unrestricted.

This gives a version with a single explicit matrix and no prescribed row sums. Fix any $a_j\in\mathbb F_p$ and distinguished ranks $\ell_j\in[1,k]$ before drawing $S$. For $b=0,1$ let $R_b(y)$ be the nearest integer congruent to $b$ modulo two, using the lower one in a tie. For a residue $v$ write $[v]_p$ for its representative in $[0,p)$. Form

~~~math
 \begin{aligned}
         y_{ji}&=\frac4p [a_j x^{s_i-s_{\ell_j}}]_p,
             \\ E_{ji}&=R_{B_{ji}}(y_{ji})-y_{ji}.
 \end{aligned}                                                       \tag{5}
~~~

Then the same bound (2) holds with $`\|E\|_{2\to2}`$ in place of $\Lambda(S)$. Indeed use $`c_j=[a_j x^{-s_{\ell_j}}]_p`$. The expression $4c_j w_i/p$ differs from $y_{ji}$ by a multiple of four. Accordingly add that multiple of four to the rounded entry to get $A_{ji}$. Its row sum divided by two modulo two is

~~~math
             q_j(S)=\frac12\sum_i B_{ji}
                  +\sum_i\frac{R_{B_{ji}}(y_{ji})-B_{ji}}2
                     \pmod2 .
~~~

This has the required form. One may even choose $c_j$ by a fixed function of any bounded number of sorted positions per row, increasing the degree bound by at most that number.

For example take $B$ to check adjacent pairs, $\ell_j=j$ and $a_j=a$ common to all rows. Each row rounds the same function of the differences $s_i-s_j$ to odd integers at $i=j,j+1$ and to even integers elsewhere. The matrix can be evaluated from the input and the positions alone. The result concerns its norm on successful sets. Proving a uniform upper bound below the threshold outside an exponentially small exceptional family of sets is a separate problem.
