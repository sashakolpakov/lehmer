# A common polynomial factor in the optimal determinant at one prime

Let $x\ne0$ in $\mathbb F_p$, let $n\ge1$, and identify integer vectors of length $n$ with polynomials of degree less than $n$. Put $`\mathcal H_x=\{V\in\mathbb Z[T]_{\lt n}:V(x)=0\bmod p\}`$. For a real rank penalty $w>1$, define

~~~math
 J_w=\min_{L\subseteq\mathcal H_x}
       \big((n-\mathop{\mathrm{rank}}L)\log w+\log\det L\big).
~~~

Here $L$ ranges over all sublattices. The determinant is Euclidean covolume in the lattice's own span, with $\det 0=1$. At each rank its square is a positive integer, so a minimizer exists. The full lattice $\mathcal H_x$ has index $p$ and the zero lattice has rank zero, giving $J_w\le\min(\log p,n\log w)$. This quantity is the logarithm of $`w^n\min_{L\subseteq\mathcal H_x}\det L/w^{\mathop{\mathrm{rank}} L}`$.

**Whenever $J_w<\min(n\log w,\tfrac12\log p)$, every minimizing lattice $L$ has a common nonconstant primitive irreducible factor $P$ with $P(x)=0\bmod p$.** For $`r=n-\mathop{\mathrm{rank}}L`$ and $d=\deg P$,

~~~math
    d\le r,\qquad r\log w+(n-r)\log M(P)\le J_w,\qquad
    d\log w+(n-d)\log M(P)\le J_w.                              \tag{1}
~~~

The divisibility $P\mid V$ holds in $\mathbb Z[T]$ for **every** $V\in L$, with no bound on its coefficients. If $1\lt w\le2$, $P$ can be chosen monic with constant term $\pm1$: the bound gives $M(P)\lt w$, and the magnitudes of both end coefficients are at most $M(P)$. If the marked factor is cyclotomic, necessarily $`\varphi(\mathop{\mathrm{ord}}_p x)\le d`$. Indeed write its conductor as $p^e h$ with $p\nmid h$. The roots of the reduction of $\Phi_{p^e h}$ all have order $h$, by the factorization of $T^h-1$ into separable cyclotomic factors and, for $e\ge1$, the identity $\Phi_{p^e h}(T)\equiv\Phi_h(T)^{\varphi(p^e)}\pmod p$. Thus $`h=\mathop{\mathrm{ord}}_p x`$ and $\varphi(h)\le\varphi(p^eh)=d$.

The same factor divides every modular relation $V$ of Euclidean coefficient norm strictly below $w$. Otherwise $V$ lies outside the rational span of $L$. Adjoining it raises rank by one and multiplies the determinant by the length of its orthogonal projection, which is at most its norm. This would strictly improve the objective. In particular, if $w>\sqrt n$ and the two cost thresholds hold, two length-$`n`$ binary words agree at $x$ precisely when they agree at a complex root of $P$. One direction uses the bound $\sqrt n$ on the norm of their difference. The other follows from divisibility over the integers and $P(x)=0\bmod p$.

For $w=2$ this is the integer determinant test for ordinary subset sums at the original prime. To see the identification, take the saturation $`L^0=\mathop{\mathrm{span}}_{\mathbb Q}(L)\cap\mathbb Z^n`$. If it contains an element evaluating nontrivially at $x$, the evaluation maps $L^0$ onto $\mathbb F_p$ and $p\mid[L^0:L]$. Then $\det L\ge p$. Otherwise saturation preserves the modular relation and can only decrease the determinant. For a saturated relation lattice its primitive orthogonal lattice has the same determinant, by complementary primitive exterior products. Modulo $p$ the two reductions retain their ranks and are orthogonal complements: a primitive lattice basis extends to an integral unimodular basis. The orthogonal reduction therefore contains $(1,x,\ldots,x^{n-1})$. Conversely the orthogonal lattice of any saturated admissible row space consists of relations. Together with the option $J_w=\log p$ this gives exactly the admissible-matrix minimum, with $r\log w$ as rank cost. [Integer determinant test and comparison to binary support](an-integer-determinant-test-for-slow-binary-subset-sums-at-one-prime.md)

## Shifting the whole minimizing lattice

Fix a nonzero minimizer $L$ of rank $m=n-r$, and write $D=\det L$. For any sublattice $U\subseteq L$ of rank $u$, minimality at the same original prime gives

~~~math
                       D/\det U\le w^{m-u}.                       \tag{2}
~~~

Trim coordinates identically zero on $L$ from both ends, dividing out the initial common power of $T$. This preserves rank, determinant and vanishing at $x$; inequalities (2) still hold for its sublattices by shifting them back into the original positions. Let $n'$ be the remaining length and $r'=n'-m\le r$. The polynomials now have some nonzero constant coefficient and their largest occurring degree is $n'-1$. Let $F$ be their primitive polynomial gcd, with positive leading coefficient, and set $f=\deg F$. Gauss's lemma gives integral quotients and $F(0)\ne0$. In particular $f\le r'$.

For $t\ge0$, form the actual integral sum $L_t=L+TL+\cdots+T^t L$ in length $n'+t$. Write $`m_t=\mathop{\mathrm{rank}}L_t`$. Then

~~~math
                    \det L_t\le D\,w^{m_t-m}.                    \tag{3}
~~~

For the induction use the determinant inequality $\det(A+B)\det(A\cap B)\le\det A\det B$ for integral lattices in Euclidean space. To verify it put $`S=\mathop{\mathrm{span}}_{\mathbb R} A\cap\mathop{\mathrm{span}}_{\mathbb R} B`$, $A_0=A\cap S$ and $B_0=B\cap S$. These last two lattices have full rank in the rational space $S$. Their intersection and sum satisfy the exact index identity for covolumes. The projections of $A,B$ off $S$ have disjoint spans, so the volume of their combined basis is at most the product of their projected covolumes. Also $(A+B)\cap S=A_0+B_0$. Multiplying the factors gives the inequality, including when the lattice intersections are unsaturated. Apply it to $A=L_{t-1}$ and $B=T^tL$. The intersection shifts back to a sublattice of $L$ of rank $m+m_{t-1}-m_t$. Equation (2) bounds the determinant increment by $w^{m_t-m_{t-1}}$, proving (3).

For some $0\le t\le r'-f$, the rational span of $L_t$ consists of **all** multiples of $F$ of degree less than $n'+t$. To prove this divide its elements by $F$, forming a rational space $V_t$ of gcd one and maximum occurring degree $b_t=n'+t-f-1$. It satisfies $V_{t+1}=V_t+TV_t$. For any nonzero polynomial space $V$ of dimension $s$ and maximum degree $b$, this operation increases dimension by at least one. If it increases by exactly one, all vectors in $V+TV$ of degree at most $b$ lie in $V$: adjoining the shift of a degree-$`b`$ vector already supplies the additional dimension.

Starting with an element $v$ of minimum degree $a$, its shifts through $T^{b-a}v$ therefore lie in $V$. They span $V$, since recording coefficients $a$ through $b$ is injective on $V$ and gives the dimension bound $b-a+1$. Thus $V$ consists of $v$ times all polynomials of degree less than $s$. In particular for gcd one an increment of one requires that $V$ contain all polynomials of degree at most $b$. Until that point the deficit $b_t+1-\dim V_t$ decreases at least by one per shift. Its starting value is $r'-f$, proving the assertion. At the resulting $t$, the rank gain $m_t-m=r'-f+t$ is at most $2(r'-f)$.

## The determinant cost of a gcd that misses the multiplier

Any rank-$`l`$ lattice of integral multiples of $F$ has determinant at least $M(F)^l$. Choose an integral basis in degree-echelon form, using integer elimination starting with the largest coefficient position. Its elements $FQ_i$ in increasing degree have integral $Q_i$ with nonzero integral leading coefficient. Subtract any real linear combination of earlier elements from $FQ_i$. The quotient by $F$ retains its leading coefficient, so the coefficient norm of the residual is at least $M(F)$ by Parseval, Jensen and multiplicativity of Mahler measure. Multiplying the Gram–Schmidt distances proves the bound.

Set $H=\log M(F)$ and $q=\log D-mH\ge0$. Since the zero lattice is available, optimality gives $H\le\log w$. At the complete span found above, the saturation of $L_t$ is $F\mathbb Z[T]_{\lt m_t}$ by Gauss's lemma. If $F(x)\ne0\bmod p$, this saturated lattice maps onto $\mathbb F_p$ under evaluation, while $L_t$ lies in its kernel. Consequently

~~~math
 p M(F)^{m_t}\le\det L_t\le D w^{m_t-m},\qquad
 \log p\le q+2(r'-f)(\log w-H).
~~~

As $J_w=nH+r(\log w-H)+q$, this proves the more precise obstruction

~~~math
 J_w\ \ge\ f\log w+(n-f)\log M(F)
            +\tfrac12\mathbf1_{\{F(x)\ne0\bmod p\}}\log p.      \tag{4}
~~~

If $J_w$ lies strictly below both thresholds in (1), its minimizer is nonzero and (4) forces $F(x)=0$. One primitive irreducible factor $P$ of $F$ then vanishes at $x$. It has $\deg P\le f\le r$ and $\log M(P)\le H$. The bound $D\ge M(F)^m$ proves (1).

In particular, suppose that every nontorsion unit of degree below $n$ reducing at $x$ has measure at least $\mu$, with $1<\mu\le w\le2$. Without computing the optimizer, one obtains

~~~math
 J_w\ge\min\{\tfrac12\log p,\ n\log\mu,
                          \ \varphi(\mathop{\mathrm{ord}}_p x)\log w\}.
~~~

The three alternatives come from (4), a marked nontorsion factor in (1), and a marked cyclotomic factor in (1), respectively. At width $n=\lceil\log_2p\rceil$, the first alternative alone gives an absolute positive normalized determinant. At orders at least the width one can dispose of the cyclotomic alternative uniformly, as follows.

## Removing cyclotomic factors from the slow case

Fix $w>1$. There is a constant $c_w>0$ such that, for all sufficiently large $n$ with $\mathop{\mathrm{ord}}_p x\ge n$, no optimizing relation lattice of cost $J_w<c_wn$ can have a marked cyclotomic common factor. For $1<w\le2$, if in addition $J_w<\tfrac12\log p$, every such optimizer therefore has a marked nontorsion unit polynomial dividing all its relations. A uniform positive normalized determinant in this last case remains open.

Suppose the common factor is $\Phi_q$ and $\Phi_q(x)=0$, so $q\ge n$. For a primitive complex $`q`$th root $\zeta$, there is an absolute $c_0>0$ such that its native binary support has $\log K_n(\zeta)\ge c_0 n$ for all sufficiently large $n$. Indeed choose a fixed sufficiently large $A$, put $m=\lfloor n/A\rfloor$, and apply the finite high-order root-of-unity entropy bound to this prefix. The ratio $q/m\ge A$ makes the binary entropy error less than $(\log 2)/2$. The largest atom is at most $4\exp(-m(\log 2)/2)$, and the entire support contains the prefix. [Uniform binary entropy bound at a root of unity](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md)

Use an integral basis matrix $B$ of the primitive orthogonal lattice of $L$. Equal integer endpoints $B\epsilon$ give word differences in the rational span of $L$, which consists of multiples of $\Phi_q$. Hence the native evaluations agree at $\zeta$. The count of integer endpoints from the zonotope bound is at most $D\sqrt{2^r\binom{n+r}{r}}$, since the determinant of the primitive orthogonal is at most $D$. With $u=J_w/n$ and $v=u/\log w$, we obtain

~~~math
                   c_0\le u+\tfrac12 v\log(2e(1+v)/v).
~~~

Here $r/n\le v$, $\log D\le nu$, and the displayed function of $v$ is increasing for $v>0$. Its limit at zero is zero. Taking $c_w$ sufficiently small proves the assertion. This argument also excludes any cyclotomic common factor whose conductor is at least $n$, regardless of where it reduces.

At the natural width $n=\lceil\log_2p\rceil$ this gives an unconditional estimate at every multiplier of order at least $n$. For $n\ge3$ one has

~~~math
          J_2\ge\frac{2n}{\log^3(3n)},\qquad
          \liminf_{n\to\infty}\frac{J_w}{n}
                    \left(\frac{\log n}{\log\log n}\right)^3
                    \ge\frac94\quad(1\lt w\le2\text{ fixed}).
~~~

For the finite bound, a marked nontorsion unit has degree at least two, and Voutier gives $\log M(P)>2/\log^3(3d)$. Its degree is at most $n$. For the cyclotomic alternative, the distinct primes dividing $h$ are at least $2,3,\ldots$ in their increasing order, so $h/\varphi(h)\le1+\log_2 h$. With $h\ge n\ge3$, monotonicity gives $\varphi(h)\ge n/(1+\log_2n)$. Both $n\log2/(1+\log_2 n)$ and $(n-1)\log2/2$ exceed $2n/\log^3(3n)$ for $n\ge3$, by evaluation at three and differentiation. These cover the other branches. For the liminf it suffices to consider sequences on which the displayed normalized quantity is bounded. Then $J_w/n\to0$, so (1) and the cyclotomic exclusion give a nontorsion marked unit with $\log M(P)\le J_w/n$. Its degree $d$ tends to infinity by the finite bound on its coefficients in each bounded degree. The function $\log\log d/\log d$ eventually decreases and $d\le n$. Louboutin's refinement of Dobrowolski now gives the constant $9/4$. [Voutier, Corollary 2 and the stated bound of Louboutin](https://arxiv.org/pdf/1211.3110#page=2)

## Two exact width-three optimizers

For an exact example with $n=3,w=2$, take $p=101$ and $x=23$. The list is $(1,23,24)$. The relation $T^2-T-1$ gives $e^{J_2}\le4\sqrt3<\min(8,\sqrt{101})$. A better rank-one relation lattice would require an integer vector of squared norm below three, hence a monomial or signed binomial, impossible on this list. A rank-two relation lattice of lower cost would have a primitive integral normal of norm below $2\sqrt3$ proportional to $(1,23,24)$ modulo 101. Its first coordinate would be one of $\pm1,\pm2,\pm3$, while none of their products by 23 is within three of zero modulo 101. Hence $e^{J_2}=4\sqrt3$.

For $p=5,x=2$ in the same width, $L=\langle T-2,T^2+1\rangle$ has primitive normal $(1,2,-1)$ and gives $e^{J_2}=2\sqrt6$. Indeed a rank-one relation has norm at least $\sqrt2$, and the shortest nonzero integer normal proportional to $(1,2,-1)$ modulo five has squared norm six, by checking its four nonzero scalar multiples. The full lattice gives five and the zero lattice eight. Here $F=1$ and $L+TL$ has rank four and determinant five, as computed from the four coefficient vectors. This example realizes the modular index obstruction in (4).
