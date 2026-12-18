# A rank-only lower bound for the sum of squared minors

Take a prime $p$, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ of order $r$ with $\varphi(r)\ge n$. Let $A$ be any integer matrix of size $h$ by $n$, with linearly independent rows, satisfying
~~~math
                      A(1,x,\ldots,x^{n-1})^{\mathsf T}=0\pmod p.
~~~
Then, as $h\to\infty$, uniformly in the other data,
~~~math
 \boxed{\displaystyle
     \ln\det(AA^{\mathsf T})\ge
     \frac{(\ln h)^2-2\ln h\ln\ln h}{\ln 2}-O(\ln h).}                \tag{1}
~~~
The same estimate holds if only $j\le\min(n,\varphi(r))$ consecutive columns are used, with $h\le j$. All logarithms without a base are natural. The [full matrix question, (8)](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#a-version-without-any-minimization) asks for a lower bound linear in $h$ on this logarithmic scale.

The proof counts nonzero minors after a reduction to a sublattice. The main input is an estimate for the number of powers in a rational subspace. Its parameter is the dimension of that subspace, even if the field degree and the period modulo two are both much larger.

## How many powers fit in one subspace?

Let $\alpha$ be a nontorsion algebraic unit. Put
~~~math
        R=\mathbb Z[\alpha],\qquad
        q=\mathop{\rm ord}(\alpha\bmod 2R),\qquad
        e=[\mathbb Q(\alpha^{2q}):\mathbb Q].
~~~
For a rational linear subspace $U\subseteq\mathbb Q(\alpha)$ of dimension $k<e$,
~~~math
       |\{i\ge0:\alpha^i\in U\}|
          \le 4k\min(q,2^k-1).                                       \tag{2}
~~~
The assertion is immediate at $k=0$. For positive $k$, the group $R\cap U$ is free abelian of rank $k$. Its reduction modulo $2R$ has at most $2^k$ elements, of which zero cannot represent a unit. Thus at most $\min(q,2^k-1)$ exponent classes modulo $q$ occur. Each splits into at most two classes modulo $2q$.

Fix one class $i=a+2qj$ with $0\le a<2q$. Write $\beta=\alpha^{2q}$. All the selected $\beta^j$ lie in $\alpha^{-a}U\cap\mathbb Q(\beta)$ of dimension at most $k$. Choose any $k+1$ distinct embeddings of $\mathbb Q(\beta)$ into a finite splitting field over $\mathbb Q_2$. Write $\beta_0,\ldots,\beta_k$ for the images of $\beta$. Each belongs to $1+4\mathcal O$, where $\mathcal O$ is the local ring of integers, because $\alpha^q\in 1+2R$ and the embeddings extend to $\mathbb Q(\alpha)$ in an algebraic closure. The vectors $(\beta_0^j,\ldots,\beta_k^j)$ for the selected $j$ lie in a subspace of dimension at most $k$ over the splitting field. Hence there are coefficients $c_i$, not all zero, with
~~~math
       f(z)=\sum_{i=0}^k c_i\exp(zL_i)
           =\sum_{b\ge0} m_b z^b/b!,\qquad
       L_i=\log\beta_i,\qquad m_b=\sum_{i=0}^k c_i L_i^b
~~~
vanishing at each selected $j$. The logarithm and exponential are inverse on $1+4\mathcal O$ and $4\mathcal O$. Thus the $L_i$ are distinct with $|L_i|_2\le 1/4$. Vandermonde gives $C=\max_{0\le b\le k}|m_b|_2>0$. The recurrence with characteristic polynomial $\prod_i(T-L_i)$ has its coefficient of lag $s$ bounded in absolute value by $4^{-s}$ in this norm. Induction gives
~~~math
         |m_b|_2\le 4^{k-b} C\quad(b>k),\qquad
         |m_b/b!|_2\le 2^{2k-b}C\quad(b>k).
~~~
In particular the largest index at which the coefficient norm attains its maximum is at most $2k$. By [Strassmann's theorem](https://kconrad.math.uconn.edu/blurbs/gradnumthy/strassmannapplication.pdf), there are at most $2k$ selected $j$. Summing over classes proves (2). This adapts the [period argument for spanning the field of a power](../2026-12-14/when-the-period-modulo-two-forces-growth-on-sparse-visits-to-a-progression.md#the-field-spanned-by-one-sufficiently-occupied-class) by selecting only $k+1$ embeddings and counting occupied classes.

## Selecting a large sublattice and a unit

Use $j$ columns, with exponents starting at zero after division by an invertible power of $x$. Write $L$ for the row lattice of $A$, $D=\det(AA^{\mathsf T})$ and $\det M$ for the covolume of a lattice $M$ in its real span. Thus $\det L=\sqrt D$. Put $u=\ln h$. It suffices to treat $h$ sufficiently large and $\ln D\le u^2/\ln 2$. At the threshold $t=2u^2/h$, choose a sublattice $M\subseteq L$ minimizing
~~~math
                    (h-\mathop{\rm rank}M)t+\ln\det M .
~~~
The minimum exists since squared covolumes are positive integers. Comparison with $L$ and $\det M\ge1$ give
~~~math
         b=\mathop{\rm rank} M\ge h-\frac{\ln D}{2t}\ge h/2,
                           \qquad (\det M)^2\le D.                    \tag{3}
~~~
For any primitive sublattice of $M$ of corank $s$, the quotient obtained by orthogonal projection off its span has covolume at most $e^{st}$. This follows by comparing the objective with that of the sublattice and factoring the covolume of $M$.

We claim that every row in $M$ vanishes at the same nontorsion algebraic unit $\alpha$ with $H(\alpha)=\ln M(\alpha)<t$, where $M(\alpha)$ denotes Mahler measure. Here are the details of the transfer. At width $j$ minimize the same objective in the full modular kernel with $j$ in place of $h$ and take a greatest-rank minimizer $N$. The projection of the kernel off the span of $N$ has every positive rank-$`s`$ sublattice of determinant strictly larger than $e^{st}$. Otherwise lifting its basis and adjoining $N$ contradicts the choice of $N$. The image of $M$ under this projection is a contraction of an orthogonal quotient as above. It must be zero. The lattice $N$ is primitive in the kernel by minimization, so $M\subseteq N$.

Now use the [consecutive-shift construction, (6)–(7)](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#one-later-increment-comes-from-a-polynomial) with weight $t$ in place of $\tfrac12\ln 2$. For large $h$ this decreases the weight, so all width bounds ensuring saturation still hold. Since $N\ne0$, at some width from $j$ to $2j-2$ the padded $N$ is contained in a lattice of shifts of a primitive polynomial $G$ with $G(x)=0\bmod p$ and $\deg G<j$. The increment there is strictly larger than $\ln M(G)$ and at most $t$ by concavity from width zero. A marked irreducible factor is noncyclotomic by $\varphi(r)\ge j$ and has measure below $e^t<2$. Its root is the required unit.

In particular every positive power of $\alpha$ has degree larger than $10u$. Indeed, if $K=\mathbb Q(\alpha^v)$ with $v\ge1$, the relative norm $\gamma=N_{\mathbb Q(\alpha)/K}\alpha$ is a nontorsion unit, since $\gamma^v=(\alpha^v)^{[\mathbb Q(\alpha):K]}$. Multiplying over embeddings and using $\ln^+|zw|\le\ln^+|z|+\ln^+|w|$ gives $H(\gamma)\le H(\alpha)$. If $[K:\mathbb Q]\le10u$, [Voutier's Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) gives $H(\gamma)>2/(\ln(30u))^3>t$ for large $h$, a contradiction.

## Counting the complementary bases

Let $E$ be the set of positions used by $M$, and work in $\mathbb R^E$. Set $m=|E|$, $d=m-b$, and let $P$ be orthogonal projection onto the span of $M$. Write $v_i=(1-P)e_i$ for the complementary projections of the coordinate vectors. For each $i\in E$, the coordinate functional has nonzero image $g_i\mathbb Z$ on $M$ with $g_i\ge1$. The quotient by its kernel has covolume $`g_i/\|Pe_i\|`$. The rank-one quotient bound gives
~~~math
                 \|v_i\|^2\le 1-e^{-2t}\le 2t.                         \tag{4}
~~~
For a row basis matrix $B$ of $M$ and a $d$-set $I\subseteq E$,
~~~math
           \det(\langle v_i,v_j\rangle)_{i,j\in I}
                    =\frac{\det(B_{E\setminus I})^2}{(\det M)^2}.      \tag{5}
~~~
Indeed, orthonormalize the rows of $B$, then complete them to an orthogonal matrix and take complementary minors. Thus every basis of the $v_i$ contributes at least one to $(\det M)^2$ by Cauchy–Binet. Also, choosing any one basis in (5) and using Hadamard and (4) gives
~~~math
                     d\ln(1/(2t))\le \ln D,\qquad d\le 3u              \tag{6}
~~~
for sufficiently large $h$.

The rational linear map $e_i\mapsto\alpha^i$ kills the rational span of $M$. The projection $P$ has rational entries, so the same map sends $v_i$ to $\alpha^i$. By (2) any rank-$`s`$ subset of the $v_i$ has at most $4s(2^s-1)$ elements since $s\le d<e$. In particular $d\ge1$. Put
~~~math
               a=\left\lfloor\log_2\frac{h}{64u}\right\rfloor .
~~~
Every subset of rank less than $a$ has size at most $4a2^a<h/4$ for large $h$. Since $m\ge h/2$, this also proves $d\ge a$. Build an ordered independent $a$-tuple of columns one at a time. At each step at least $h/4$ choices lie outside the span of those already chosen. Each tuple extends to a basis, and one unordered basis contains at most $d^a$ such tuples. Consequently
~~~math
       D\ge(\det M)^2\ge\left(\frac{h}{4d}\right)^a
          \ge\left(\frac{h}{12u}\right)^{\lfloor\log_2(h/(64u))\rfloor}.
~~~
Taking logarithms gives (1). A flat of dimension $s$ can still have exponentially many positions under (2). The estimate reaches dimension of order $\ln h$ in the greedy count. A positive constant times $h$ in (1) remains open.
