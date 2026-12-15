# The shortest support and a finite-field moment matrix for binary subset sums

Let $p$ be an odd prime and $x$ a nonzero residue of order $r$. Write $V_b$ for the set of sums of subsets of $1,x,\ldots,x^{b-1}$ in $\mathbb F_p$ and $Y_b=|V_b|$. Let $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$ and assume $r\ge n$. At width $b=a-1$, the shortest nonzero complex solution of the four-term equation below has support **exactly** $Y_b$, and is unique up to scalar multiplication. This holds at every eligible order and $Y_b\le Y_a\le2Y_b$. A finite-field matrix of size $N=2^b$ computes $Y_b$ by its rank and $Y_a$ by one more polynomial gcd. [The four-term equation and its binary solution](the-smallest-support-in-a-four-term-equation-for-binary-subset-sums.md)

## Support of a space of solutions

In the group algebra $R_K=K[T]/(T^p-1)$ use residues modulo $p$ as exponents. Define $\sigma F=F(T^x)$ and consider, for any width $b\ge0$,

~~~math
 (1+T^{x^b})F=(1+T)\sigma F,
 \qquad G_b=\prod_{j=0}^{b-1}(1+T^{x^j}).
~~~

**Theorem.** Over either $K=\mathbb C$ or $K=\mathbb F_p$, the union of the supports of a $k$-dimensional space of solutions, $k\ge1$, has size at least $(k-1)r+1$. If every solution in that space has total coefficient sum zero, the union has size at least $kr+1$.

In characteristic $p$, set $t=T-1$. Then $R_K=K[t]/(t^p)$ and $G_b$ is a unit since $G_b(1)=2^b$. The four-term equation for $F$ is equivalent to $\sigma(F/G_b)=F/G_b$ by cancellation of units and the product formula for $G_b$. On the coefficient of the first nonzero term of degree $j$ in $t$, the substitution $\sigma$ acts by multiplication by $x^j$, because $(1+t)^x-1=xt+O(t^2)$. Thus the order of any nonzero solution at $t=0$ is a multiple of $r$, from $0$ through $p-1$. Multiplication by $G_b$ preserves this order.

A $k$-dimensional space has a basis with $k$ distinct leading degrees by elimination in the ordered basis $1,t,\ldots,t^{p-1}$. Its largest leading degree is at least $(k-1)r$, or at least $kr$ when the total coefficient sum vanishes. On the other hand, a nonzero vector of support $h$ has leading degree at most $h-1$. Indeed, on its distinct occupied residues $s_1,\ldots,s_h$ the first $h$ coefficients in powers of $t$ have matrix $`\big(\binom{s_i}{j}\big)_{0\le j<h,\;1\le i\le h}`$. Its determinant is the Vandermonde determinant times $\prod_{j=0}^{h-1}1/j!$, nonzero in $\mathbb F_p$. This proves both bounds in characteristic $p$.

For a complex solution space with union of supports $S$, restrict the integer equation matrix to the columns indexed by $S$. Append the row of ones if imposing zero total coefficient sum. Reduction modulo $p$ can only decrease the rank of this restricted integer matrix, so the dimension of its modular kernel is at least $k$. All those modular solutions are supported in $S$. This gives the same bounds over $\mathbb C$.

Both estimates are sharp for the entire respective solution spaces. In either field the space is $G_b$ times the $\sigma$-fixed subspace, since the factors $1+T^u$ are units (over $\mathbb C$, $p$ is odd). The substitution permutes residues with one fixed zero and $(p-1)/r$ nonzero orbits. The total coefficient sum of $G_b$ is nonzero, so the zero-sum space has codimension one. At these two dimensions both bounds equal $p$.

Over $\mathbb C$, $G_b$ has support $Y_b$ at every width. Any solution independent of it has support at least $r+1-Y_b$ by the case $k=2$. Thus $r\ge2Y_b-1$ already gives minimum support $Y_b$, and $r\ge2Y_b$ also gives uniqueness up to a scalar. At $b=a-1$ one has $2Y_b\le2^{b+1}=2^a\le n\le r$. The inclusion $V_a=V_b\cup(V_b+x^b)$ proves the comparison of counts.

## One moment matrix at the shorter width

Take $b\ge0$, $N=2^b$ and $2N\le r$. In particular $N<p$. Define $w_0=1$ and compute $w_j$ successively in $\mathbb F_p$ up to $j=2N-1$ by

~~~math
 2(1-x^j)w_j=
 \sum_{i=0}^{j-1}\binom ji
 \left(x^i-(x^b)^{j-i}\right)w_i.
~~~

The denominators are nonzero for $1\le j<2N$. With $u=x^b$ and $G_b=\sum_s g_sT^s$, these are the moments $w_j=N^{-1}\sum_s g_s s^j$. Indeed the four-term equation equates the weighted $`j`$th moments at the pairs of sites $(s,s+u)$ and $(xs,xs+1)$, giving exactly the displayed recurrence.

**Theorem.** For $H=(w_{i+j})_{0\le i,j<N}$ one has $`\mathop{\mathrm{rank}}_{\mathbb F_p} H=Y_b`$. Set $`D=\mathop{\mathrm{rank}}H`$. The equations

~~~math
 \sum_{i=0}^{D-1}q_iw_{j+i}=-w_{j+D},
 \qquad 0\le j\lt D
~~~

uniquely define the monic polynomial $Q(T)=T^D+\sum_{i<D}q_iT^i$. Then

~~~math
 Y_{b+1}=2D-\deg\gcd\big(Q(T),Q(T-u)\big).
~~~

For the proof, each $s\in V_b$ has an integer weight $1\le g_s\le N<p$. With $B_{i,s}=s^i$, the matrix factors as $`H=B\mathop{\mathrm{diag}}(g_s/N)B^{\mathsf T}`$. Its rank is at most $Y_b$, and its leading square block of size $Y_b$ is invertible by the Vandermonde determinant. The displayed linear system for $Q$ is therefore invertible. The polynomial $\prod_{s\in V_b}(T-s)$ solves it by the moment formula, so this is $Q$. The common roots of $Q(T)$ and $Q(T-u)$ are precisely the intersection $V_b\cap(V_b+u)$ and are simple. The gcd formula follows.

For example, $p=41$ and $x=7$ of order $40$ permit $b=4$ in this theorem. Here $x^2=x+1$. The $16$ by $16$ matrix has rank $12$, the gcd has degree $4$, and $Y_5=20$.

At the original parameters $b=a-1$, a uniform bound $Y_a\ge\exp(ca)$ for some $c>0$ and all sufficiently large eligible $p,x$ is equivalent to $`\mathop{\mathrm{rank}}H\ge N^\delta`$ for some $\delta>0$ on those same inputs. Indeed the two counts are within a factor two and $a=1+\log_2 N$. The recurrence and the support bounds establish the equivalence. A uniform positive rank exponent remains to be proved.
