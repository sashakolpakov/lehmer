# A summable error for signed cycles

## The count

Use the [ordinary minimum](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) at $n=2^i$. Take any minimizing minimal polynomial $P$ of a nontorsion algebraic unit. Write $S=ns$ for its binary log count, $G$ for the primitive gcd with positive leading coefficient of the ordinary lattice minimizer at $u=\ln\sqrt2$, $D=\deg G$, $H=\ln M(G)$, and $X=S-nH$. Work at sufficiently small $s$. Thus $P\mid G$, $G$ is monic with unit constant term, $0\lt H\lt s$, and $D\le k\ll X$ where $k$ is the codimension of that minimizing lattice.

For any integer $q\ge1$ put $N=qn$. Count binary words of length $N$ modulo both relations $G(T)=0$ and $T^N=-1$, writing

~~~math
  L(q)=\ln\#\left\{\sum_{a=0}^{N-1} b_a T^a
                \bmod (G,T^N+1): b_a\in\{0,1\}\right\}.
~~~

The ambient ring is over the integers. Define

~~~math
   W=\max_{\substack{n^2\le q\le2n^2\\q\ \mathrm{prime}}} L(q)/q .
~~~

**Theorem.** Uniformly over the minimizing polynomials,

~~~math
   \boxed{\displaystyle
    W=nH+O(s^{1/20}X),\qquad S-W=(1+O(s^{1/20}))X .}                 \tag{1}
~~~

The same estimate holds for $L(q)/q$ at all but at most $D$ of the primes in the maximum. For every integer $q\ge1$, including fixed $q$,

~~~math
  0\le\ln|\mathop{\mathrm{Res}}(G,T^{qn}+1)|-L(q)
                            \ll q s^{1/20}X .                         \tag{2}
~~~

The prime choice in (1) controls how small the resultant can be. Estimate (2) alone gives no such lower bound at a fixed $q$.

## All directions of the signed cycle

Let $U$ be the signed cyclic permutation representing multiplication by $T$ modulo $T^N+1$. Its rational irreducible factors are all of the form $B(T^n)$. Indeed $T^q+1$ is the product of $`\Phi_m(T)`$ for $m\mid 2q$, $m\nmid q$. Each $m$ is even and $`\Phi_m(T^n)=\Phi_{mn}(T)`$ since $n$ is a power of two. In particular all factors have degree at least $n>D$. Thus the relation lattice $\Lambda=G(U)\mathbb Z^N$ has full rank with determinant $`|\mathop{\mathrm{Res}}(G,T^N+1)|`$.

The greatest-rank minimizer of $`\ln\det R+u(N-\mathrm{rank}\,R)`$ over $R\subseteq\Lambda$ is $\Lambda$ itself. Indeed uniqueness by [lattice submodularity](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) makes the optimizer invariant under $U$. If its orthogonal complement $V$ has dimension $h>0$, $`U|_V`$ has characteristic polynomial $A=B(T^n)$ of degree $h$ by rationality and the factorization above. With $\pi$ the projection onto $V$, $\pi\mathbb Z^N$ has determinant at most one by Hadamard on independent projected coordinates. Since $U$ commutes with $\pi$,

~~~math
       \det(\pi\Lambda)\le |\mathop{\mathrm{Res}}(G,A)|
                 \le\exp\big(h(H+D\ln2/n)\big)\lt e^{uh}.
~~~

The second bound uses $`|A(z)|\le 2^{h/n}\max(1,|z|)^h`$ at every root of $G$. The optimizer is primitive in $\Lambda$, so replacing it by $\Lambda$ would strictly decrease the cost. This proves the claim.

## The error at length $qn$

Write $`S_G(m)`$ for the binary log count modulo $G$ alone. The [full shift argument](the-lattice-cost-above-the-fitted-measure.md#returning-to-the-full-shift-lattice) bounds the excess of the log covolume of the first $n$ shifts of $G$ over $nH$ by $`O(B_u(n)-nH+uk)=O(X)`$, using the [binary lattice bound (1)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence) at $P$. The [zonotope upper bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives $`S_G(n)\le nH+O(X)`$. By concatenation $`s'=S_G(N)/N\ll s`$. The fitted gcd at $G,N$ is divisible by $G$, so its excess $X'$ in the binary lattice bound obeys

~~~math
           0\lt X'\le S_G(N)-NH\le q(S_G(n)-nH)\ll qX.
~~~

Use the [entropy estimate (2)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#entropy-before-the-final-quotient) at $G,N$ with parameter $(s')^{-1/20}$. In that notation the early shift lattice $`T_N`$ lies in $\Lambda$. In the [final quotient calculation](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#raising-the-last-threshold) use $\Lambda$ for both the final kernel and its optimizer, at threshold $u$. The projected lattice $`\Gamma=P_N\Lambda`$ there has full rank in the early projection space and $e^u\Gamma^\vee$ is weakly stable by the optimizer claim. There is no residual theta factor from unfilled directions. Condition on the **bit** class modulo $\Lambda$ when using signs. At fixed bit class two sign words differ by an element of $2\Lambda$, and the projected sign word determines the bit class since $`T_N`$ is saturated and contained in $\Lambda$. Thus the same Gaussian comparison gives

~~~math
          L(q)\ge \ln\det\Lambda-O((s')^{1/20}X').
~~~

Counting all classes gives the opposite inequality without error. This proves (2) directly at the long width.

## Choosing the prime

For each root $\alpha$ of $G$ put $z=-\alpha^n$ when $`|\alpha|\le1`$ and $z=-\alpha^{-n}$ otherwise. For $`|z|\le1`$ the inequality

~~~math
        |1+z+\cdots+z^{q-1}|\lt c n^{-4}                                 \tag{3}
~~~

holds for at most one prime $q$ in the stated interval, with a small absolute $c>0$. Otherwise for distinct such primes $q,r$ both $z^q$ and $z^r$ are within $2c n^{-4}$ of one. Choose positive $a\le r$ and $b\le q$ with $aq-br=1$. Comparing $z^{aq}$ and $z^{br}$ with one, using $`z^{aq}=z\,z^{br}`$, gives $`|1-z|\le 2(a+b)c n^{-4}\le8c n^{-2}`$. Thus the sum in (3) differs from $q$ by at most $`q(q-1)|1-z|/2<q/2`$, impossible.

The interval contains more than $D$ primes for all large $n$ by the prime number theorem. Outside at most $D$ exceptions every root avoids (3). Since $q$ is odd, after extracting the exterior growth, the factors of $T^{qn}+1$ at each root split as $1-z$ times the sum in (3). The first factors together contribute $`\ln|\mathop{\mathrm{Res}}(G,T^n+1)|-nH\ge-nH`$. Consequently

~~~math
   qnH-nH-O(D\ln n)\le\ln|\mathop{\mathrm{Res}}(G,T^{qn}+1)|
                           \le qnH+D\ln2 .
~~~

The upper bound holds for all $q$. After division by $q\ge n^2$ the errors are $O(s^{1/20}X)$ since $D\ll X$, $X\gg1$ and $s\ge(\ln2)/n$. This proves (1).

## The series

At the dyadic indices use subscripts $i$ and put $`X_i=0`$ and $`S_i-W_i=0`$ in the following series outside the small-rate range. The [two-block estimate and summation](a-summable-doubling-bound-at-every-ordinary-minimum.md#the-summation-and-its-limit) give, for $`0\le\eta<1/20`$ and all sufficiently large $J$,

~~~math
  \sum_{i\ge J}\frac{|S_i-W_i-X_i|}{2^i s_i^{1+\eta}}
                          \ll_\eta s_J^{1/20-\eta}.
~~~

Indeed $`X_i\ll2^i(s_i-s_{i+1})`$ and one integrates $t^{1/20-\eta-1}$ over the disjoint intervals of decrease. Conversely $`S_G(n/2)\le nH/2+O(X)`$ by the same zonotope estimate and monotonicity of shift excess. Since $P\mid G$, $`s_{i-1}-s_i\ll X_i/2^i`$ on the small-rate range. Hence uniform exponential growth is equivalent to boundedness as $z\uparrow1$ of

~~~math
                     \sum_i \frac{S_i-W_i}{S_i}\,z^i .
~~~

Use a sufficiently small cutoff so (1) makes the coefficients nonnegative, and omit finitely many initial indices. Under failure the rates decrease to zero and the sum of the relative decreases diverges, forcing divergence here. With a positive lower limit the two-block bound gives summability. The comparison thus recovers the excess up to a summable error. It leaves boundedness of this last series open.
