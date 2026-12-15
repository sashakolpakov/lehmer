# The smallest support in a four-term equation for binary subset sums

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$ have order $r$, and take any width $a\ge1$. On functions $f:\mathbb F_p\to\mathbb C$, write $F=\sum_s f(s)T^s$ in the group algebra $\mathbb C[T]/(T^p-1)$. Its support size is the number of nonzero values of $f$. Consider the homogeneous linear equation

~~~math
            (1+T^{x^a})F(T)=(1+T)F(T^x).                              \tag{1}
~~~

Each column of its $p$ by $p$ matrix has at most four nonzero entries. The column for $s$ puts positive entries at $s,s+x^a$ and negative entries at $xs,xs+1$, combining entries that coincide. There is always a solution

~~~math
 G(T)=\prod_{i=0}^{a-1}(1+T^{x^i}).
~~~

Its coefficients are the multiplicities of the ordinary binary subset sums. Its support size is their number $Y=Y_a(x)$. Write $`m_*`$ for the minimum support size of any nonzero complex solution of (1).

* At any width, $r\ge2Y^2$ implies $`m_*=Y`$, and every minimizing vector is proportional to $G$. In particular $r\ge 2\cdot4^a$ suffices before any endpoints are counted.
* At the original width $a=\lfloor\log_2 n\rfloor$, $n=\lceil\log_2 p\rceil$, suppose $r\ge n$ and $a\ge18$. **Every solution of support at most $n/(512(a+1))$ is proportional to $G$.** Thus $`m_*=Y`$ if either $`m_*`$ or $Y$ is at most that threshold. On all remaining inputs both exceed the threshold, already exponential with limiting exponent $\ln2$ per position.
* Consequently the full positive growth bound is equivalent to exponential lower bounds on the sizes of dependent column sets of this explicit matrix. On the square-root order interval $\sqrt p<r\le(p-1)/2$, $`m_*=Y`$ identically for every sufficiently large $p$. At every eligible order, the normalized logarithms of $`m_*`$ and $Y$ differ by at most $\ln(512(a+1))/a$. Lower bounds on $`m_*`$ for all multipliers in the required range remain open. [Reduction to the square-root order interval](one-order-interval-for-near-maximal-exponential-sums.md) · [A related graph criterion using almost invariant sets](almost-invariant-sets-for-the-two-binary-affine-maps-at-the-square-width.md)

In particular the sparse solutions have fixed multiplicities up to a common scalar. The uniqueness statement also excludes every nonzero solution of total sum zero below the same support threshold.

## An uncertainty inequality on the prime cycle

Write $\sigma F=F(T^x)$. Multiplication by $1+T^y$ is invertible over $\mathbb C[T]/(T^p-1)$ for every $y$, since no $`p`$th root of unity raised to $y$ equals $-1$. Telescoping proves that $G$ satisfies (1). Since $G$ is invertible, the full solution space is $G$ times the subspace fixed by $\sigma$. This subspace has dimension $1+(p-1)/r$, counting multiplicative orbits.

If $F,H$ are two linearly independent solutions, they obey $F\sigma^j H=H\sigma^j F$ for every $j\ge0$. Let $m,k$ be their support sizes. Choose an ordered pair $(u,v)$ with $f(u)h(v)-h(u)f(v)\ne0$. There are at most $2mk$ ordered pairs with a nonzero coefficient of this form. For each $x^j$, the coefficient at $u+x^jv$ in the zero difference must have another contributing pair $(s,t)$. Necessarily $t\ne v$, and the equality $u+x^j v=s+x^j t$ fixes $x^j$ once the second pair is chosen. It follows that

~~~math
                       r\le 2mk-1 .                                    \tag{2}
~~~

Apply (2) to a candidate of size at most $Y$ and the canonical solution. This proves the first assertion. The same argument on any characteristic-zero field with a nontorsion multiplier $\alpha$ gives an even simpler statement. In its additive group algebra, the only finite-support solutions of (1) with $x$ replaced by $\alpha$ are scalar multiples of the corresponding $G$. Indeed that group algebra is a domain: the union of the finite supports of any two factors generates a finitely generated torsion-free abelian group, whose group algebra is a Laurent polynomial ring. Division in its fraction field again gives $F\sigma^jG=G\sigma^jF$. Linearly independent solutions would bound the number of distinct $\alpha^j$ by (2).

## Lifting a sparse complex solution with its coefficients unchanged

We give the details for the lower orders. Only site labels will move. Let $`S=\{s_1,\ldots,s_m\}`$ be the support of a nonzero solution in the prime field, with complex coefficients $f_1,\ldots,f_m$. At each site form its four labels $s_i,s_i+x^a,xs_i,xs_i+1$. Record all equalities among these labels. Viewed as equations in unknown site positions, each equates two expressions of the form $T^e s_i+c$ with $`e\in\{0,1\}`$, $`c\in\{0,1,T^a\}`$, specialized at $T=x$.

Draw an edge between the site variables in each equality, permitting loops and parallel edges. In each connected component use a spanning tree and one root variable $u$. Solving along the tree expresses every site variable as

~~~math
                 T^{k_i}u+b_i(T),\qquad |k_i|\le m .
~~~

Here the $b_i$ are integral Laurent polynomials of coefficient one-norm at most $2m$, with exponents in $[-m-1,a+m]$. Indeed traversing one edge substitutes $T^{e-e'}s_i+T^{-e'}(c-c')$ at the next site; it shifts previous exponents by at most one and adds at most two monomials. Each unused edge now imposes $A_e u=B_e$, where $A_e$ is a difference of two monomials with exponents in $[-m,m+1]$ and $B_e$ has one-norm at most $4m+2$ and exponents in $[-m-1,a+m+1]$. Whenever $A_e$ is a nonzero polynomial, $A_e(x)\ne0$ if $r>2m+1$.

In a component with a nonzero $A_e$, choose one such pivot $e_0$ and keep all the Laurent polynomial conditions $A_{e_0}B_e-A_e B_{e_0}=0$. If every $A_e$ is identically zero, keep the conditions $B_e=0$. Taking all components together and clearing Laurent monomials gives integer polynomials $L$ of degree at most $D=a+4m+8$ and one-norm at most $B=24(m+1)$. Each vanishes at $x$ modulo $p$.

If all these polynomials are identically zero, use an indeterminate $\alpha$. Otherwise take one nonzero $L$. Its integer content is less than $p$ under the bounds below. Choose a primitive irreducible factor $P$ whose reduction vanishes at $x$, discarding monomial factors. Then $M(P)\le M(L)\le B$. For every remaining nonzero condition $Q$, the integer resultant with $P$ is divisible by $p$. The root product estimate gives

~~~math
           |\mathop{\rm Res}(P,Q)|\le M(P)^{\deg Q}\|Q\|_1^{\deg P}
                                 \le B^{2D}.
~~~

If $B^{2D}<p$, all these resultants are zero, so a single root $\alpha$ of $P$ satisfies every condition. This allows nonmonic $P$. A cyclotomic $P=\Phi_q$ would give $r\mid q$. One has $\varphi(q)\ge q/(1+\log_2 q)$: if $q$ has $j$ distinct prime divisors, their ordered values are at least $2,3,\ldots,j+1$, so $\varphi(q)/q\ge1/(j+1)$ and $j\le\log_2 q$. For $r\ge n\ge4$, this gives $\deg P\ge n/(1+\log_2 n)$, using monotonicity on this range. Hence $D<n/(1+\log_2 n)$ ensures nontorsion.

For clarity, $m\le n/(512(a+1))$, $2^a\le n<2^{a+1}$, $a\ge18$ imply all the preceding inequalities. We have $a+8\le n/(8(a+2))$ since $8(a+2)(a+8)<2^a$ on this range, and $4m\le n/(64(a+2))$. Thus $D\le9n/(64(a+2))$, $r>2m+1$, and $\log_2 B\le a+6$. In particular $2D\log_2B<n-1<\log_2p$.

The ring generated by $\alpha,\alpha^{-1}$ over the integers admits specialization at $x$ modulo $p$. In the algebraic case this follows from primitivity of the irreducible polynomial and $P(x)=0$. Inverting every pivot $A_{e_0}(\alpha)$ preserves the map, since its specialization is nonzero. For a pivot component take $u=B_{e_0}(\alpha)/A_{e_0}(\alpha)$. For a free component take any integer lifting its root site modulo $p$. The lifted site variables $s'_i$ specialize to the original $s_i$. They are therefore distinct. The recorded equations hold by construction, and any equality of lifted labels also specializes to the original equality. All cancellation groups and their complex coefficients in (1) are preserved.

Now apply the nontorsion uniqueness argument in the additive group of $\mathbb Q(\alpha)$ (or the rational function field for the indeterminate). It makes the lifted solution a scalar multiple of the canonical binary multiplicity vector. The additive specialization maps the finite supports of both sides back to the original prime cycle, retaining the identity of their complex coefficients. This proves the second assertion. For the normalized comparison, $`m_*\le Y\le2^a\le n`$, so $`Y/m_*<512(a+1)`$ whenever $`m_*`$ exceeds the threshold.

The order and width matter if they are allowed to vary freely: at $p=5,x=2,a=3$ the five canonical coefficients in residue order are $2,2,2,1,1$. Subtracting twice the constant solution gives support two. This example concerns a width outside the stated short-width theorem.
