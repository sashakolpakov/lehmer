# A shorter prefix upper bound for the list at a minimizing multiplier

We bound the number of guesses in the [list-size test](the-list-size-beyond-the-injective-digit-block-in-one-prime-cycle.md) using just the entropy of a much shorter prefix at the **same** multiplier. The alternative gives another algebraic unit whose ordinary entropy per site is smaller by a fixed fraction at an explicit width. If this width is at most the original one, minimality rules the alternative out.

In particular, it suffices for uniform growth to establish one comparison of two ordinary entropy rates with a fixed factor $11/10$. The shorter width is almost the original width divided by its logarithm. No asymptotic entropy rate of a fixed algebraic source has to be estimated.

## The bound

At $n=2^j$ use the minimizing prime and multiplier from the list-size test. Thus $p$ has bit length $4n^2$, $`\mathop{\mathrm{ord}}_p(x)\ge 4n^2`$, $h_w$ is the ordinary fair binary entropy in nats on $w$ consecutive powers at this pair, and $b=h_{2n}/(2n)$ is minimal at width $2n$. Write $A,B$ for the two half readings, $T=\mathsf H(A\mid A+B)=2h_n-h_{2n}$, and $L_j$ for the least list size giving probability at least $1/2$ of recovering $A$ from $A+B$. Put $\lambda=\ln(1/b)$.

**Theorem.** For sufficiently large $j$ and sufficiently small $b$, take any integer $u$ satisfying

~~~math
                  1\le u\le n/4,\qquad
                        h_u/u\le 11b/10 .                             \tag{1}
~~~

For an absolute constant $C$ one has the upper bounds

~~~math
       \boxed{\displaystyle
             \max(T,\ln L_j-\ln 2)
               \le C u b\left(1+\frac{\ln(n/u)}{\lambda}\right)}         \tag{2}
~~~

or there is a nontorsion algebraic unit $\beta$ of degree at most $Cub/\lambda$ with $\ln M(\beta)\le 3b/5$, for which the entropy of the ordinary binary sum on the first $v$ powers is at most $4bv/5$ at

~~~math
                  v=\left\lceil C u\ln(2u)/\lambda\right\rceil .       \tag{3}
~~~

In this alternative $v>2n$. In particular (2) holds whenever $u\ln(2u)=o(n\lambda)$. For the excess log list size $E_j$ of the earlier test, with its same digit parameters $k,m$, (2) gives

~~~math
          E_j\le\left[Cub\left(1+\frac{\ln(n/u)}{\lambda}\right)
                                    +\ln2-k\ln m\right]_+ .
~~~

The exceptional case in (3) can arise at only $O((\ln J)^2)$ indices $j\le J$, even if $u$ varies arbitrarily subject to (1).

## A sufficient entropy comparison in the prime cycle

For example, fix $\epsilon>0$. For all sufficiently large $j$ choose

~~~math
               u_j=\left\lfloor
                      \frac{n}{j(\ln j)^{2+\epsilon}}
                    \right\rfloor .
~~~

It suffices for uniform exponential growth that the selected pairs eventually satisfy

~~~math
                 \boxed{\displaystyle
                     \frac{h_{u_j}}{u_j}\le \frac{11}{10}
                                      \frac{h_{2n}}{2n}.}            \tag{4}
~~~

Here uniform growth means at least $\exp(c l)$ ordinary subset sums of the first $l$ powers of every multiplier of order at least $l$ at every sufficiently large prime of bit length $l$, for an absolute $c>0$. The comparison uses the prefix of the chosen minimizer. Selecting another minimizer at the shorter length would give a different condition.

Indeed suppose uniform growth fails. By the [finite minimum theorem](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence), the minimizing rates $a_j$ at width $2^j$ eventually decrease to zero and agree with the native minima over all nontorsion units. Here $b=a_{j+1}$. Because $u_j\ln(2u_j)=o(n)$, (4) implies (2) eventually. By the native minimum at $n$ the selected pair satisfies $h_n\ge n a_j$. Hence

~~~math
       0\le\ln(a_j/a_{j+1})
            \le \frac{T}{2nb}
            \ll \frac{1}{j(\ln j)^{1+\epsilon}} .
~~~

Summing contradicts $a_j\to0$. Thus in the failure case (4) must be violated infinitely often.

For the sparsity assertion, (3) gives $v\ll 2^j j$ and the native minimum rate at $v$ is at most $4a_{j+1}/5$. The rate is nonincreasing since each fixed unit has decreasing binary entropy increments. Thus, at every such mark $j\le J$, one has $a_{j+1+D}\le 4a_{j+1}/5$ with a common $D=O(\ln J)$ large enough. Summing $\ln(a_{j+1}/a_{j+1+D})$ over all marks is at most $O(D\ln J)$ by telescoping the one-step log drops and using the bound $a_i\gg(\ln i/i)^3$ from the [first-bit test](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error). This proves the assertion.

## A short polynomial with a rate close to the minimum

For the given prime and multiplier let $\Lambda_w$ be the lattice of integer coefficient vectors of length $w$ vanishing at $x$ modulo $p$. For $s>0$ put

~~~math
       B_s(w)=\min_{M\subseteq\Lambda_w}
          \big((w-\mathop{\mathrm{rank}}M)s+\ln\det M\big).
~~~

Use Euclidean covolume in the span, with $\det 0=1$. Select the largest-rank minimizer and write $r_w$ for its codimension at $s=t=\ln\sqrt2$.

For $u\le w\le 2u$ one has $h_w/w\le11b/10$ by decreasing increments. By the [binary atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $B_t(w)\le48 h_w$. Now the much sharper [entropy comparison (2)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) gives

~~~math
           B_t(w)\le(1+o(1))h_w\le(11/10+o(1))bw                     \tag{5}
~~~

uniformly as $b\to0$. The minimizing spans are nonzero and $1\le r_w\ll ub$ since the full kernel has determinant $p$ and the zero lattice would cost $wt$. The codimensions are nonincreasing by padding at both ends. Thus $r_w=r_{w+1}=r$ at some $w\in[u,2u)$. By the [consecutive shift description and its determinant estimate (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), there is a primitive integer polynomial $F$ of degree $r$ with positive leading coefficient, $F(0)\ne0$ and $F(x)=0\bmod p$ such that

~~~math
         B_t(w)=rt+\ln T_F(w-r),\qquad
              \ln T_F(w-r)\ge\frac r2\ln\lfloor w/r\rfloor .         \tag{6}
~~~

Here $T_F(l)$ is the Euclidean covolume of the first $l$ coefficient shifts of $F$. Since $r/w\ll b$, (6) gives $r\ll ub/\lambda$. Write $H_F=\ln M(F)$. Orthogonalizing shifts in increasing order of degree gives $\ln T_F(l)\ge l H_F$ by Jensen and Parseval. Thus

~~~math
               H_F\le B_t(w)/(w-r)\le 6b/5 .                         \tag{7}
~~~

In particular $F$ is monic with $|F(0)|=1$ since $H_F<\ln 2$.

Let $P$ be the minimal polynomial of the native minimizing unit $\alpha$ from the [finite minimum theorem](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence), chosen with $P(x)=0\bmod p$ and the same partition at width $2n$. Write $d=\deg P$ and $H=\ln M(P)$. Then $H<0.4$ eventually and $d\le 2nb/\ln2$ by injectivity on the first $d$ bits.

We record the lifting range needed below. For any integer vector of length $\le2n$ and maximum norm at most $\exp(2na)$, where $a=\ln32$, vanishing at $x$ implies vanishing at $\alpha$. Indeed a nonzero value at $\alpha$ would have absolute norm at most

~~~math
                 (2n e^{2na})^d e^{2nH}\lt p ,
~~~

for sufficiently small $b$ and large $n$, yet this integer norm would be divisible by $p$. This applies to $F$ since each coefficient is at most $2^r e^{H_F}$ in magnitude. Hence $P\mid F$.

## A second positive factor gives a faster decrease

If $F$ has at least two noncyclotomic factors, counted with multiplicity, one has log measure at most $3b/5$ by (7). Take a root $\beta$ of this factor, of degree $D\le r$. For $v\ge D$ the ordinary binary sum at $\beta$ has entropy at most

~~~math
                      v\ln M(\beta)+\tfrac D2\ln v+O(D).             \tag{8}
~~~

Indeed take the integer coordinates in the power basis and add an independent uniform vector on the centered unit cube. The differential entropy equals the discrete entropy. If $G_v$ is the sum of the outer products of the power columns then $G_v\succeq I$ and the new covariance is $G_v/4+I/12\preceq G_v/3$. Gaussian maximal entropy and the [Vandermonde bound (2)](../2026-12-18/a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) prove (8).

In (1) we necessarily have $u\ge 10\ln2/(11b)$ from $h_u\ge\ln2$. Thus (3) has $v\ge u$ for large enough $C$, and $\ln v\le O(1)+\ln C+2\ln(2u)$. Since $D\ll ub/\lambda$, increasing the absolute $C$ in (3) bounds the last two terms of (8) by $bv/5$. This gives the asserted entropy saving at $v$. If $v\le 2n$ then the entropy per site of this same unit at $2n$ would also be at most $4b/5$, contrary to the native minimum there.

## Cancelling the linear term in the list estimate

It remains to treat $F$ with only one noncyclotomic factor. Then $H_F=H$ since $P\mid F$. All the extra cyclotomic factors are retained.

At the threshold $a=\ln32$ the [exact lattice drop estimate (8)](../2026-12-18/one-lattice-drop-bounds-every-earlier-ordinary-binary-carry.md#exact-domination-by-a-second-fixed-threshold) and Markov's inequality give

~~~math
           \max(T,\ln L_j-\ln 2)\le 2B_a(n)-B_a(2n).                 \tag{9}
~~~

The estimate applies since the threshold-$`t`$ lattice at width $n$ is nonzero by padding the one at width $w$. The shifts of $F$ are competitors at $n$. Writing $E_F(l)=\ln T_F(l)-lH_F$, we have

~~~math
                   B_a(n)\le ra+(n-r)H+E_F(n-r).                     \tag{10}
~~~

For the other side we claim

~~~math
                               B_a(2n)\ge 2nH .                     \tag{11}
~~~

Indeed a minimizing lattice $M$ has determinant at most $e^{2na}$ by comparison with zero. If it has positive rank $s$, choose a basis as rows and let $U$ be a nonsingular $s$-column minor matrix. Left multiplication of the row matrix by the adjugate of $U$ gives $s$ independent lattice vectors, all of whose entries are signed minors and hence bounded by $\det M$. By the lifting range all of these are multiples of $P$. Therefore every vector of $M$ is a multiple of $P$ over the reals, by linearity of the remainder map.

Use integral basis operations to obtain a basis of $M$ of strictly increasing degrees. Orthogonalization of each row against the preceding ones preserves its nonzero integer leading coefficient. Each orthogonalized vector remains a real polynomial multiple of $P$, so its coefficient norm is at least $e^H$ by Jensen and Parseval. Consequently $\ln\det M\ge sH$. The zero lattice satisfies the same inequality, and $a>H$ gives (11).

Finally use the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) for $F$ from $w-r$ to $n-r$. It applies since $w/r\gg \lambda/b$. It gives

~~~math
 \begin{aligned}
         E_F(n-r)
           &\ll \big(E_F(w-r)+r\big)
                     \frac{\ln((n-r)/r)}{\ln((w-r)/r)}
           \\ &\ll ub\left(1+\frac{\ln(n/u)}{\lambda}\right)
 \end{aligned}
~~~

by (5) and (6). Combining (9)–(11) proves (2). In particular no error proportional to $n$ times the difference between log measure and the limiting binary entropy rate occurs. The uniform shorter-prefix comparison (4) remains open.
