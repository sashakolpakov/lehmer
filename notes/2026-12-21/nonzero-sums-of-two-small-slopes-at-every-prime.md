# Nonzero sums of two small slopes at every prime

Use the [projection experiment and its hypotheses](the-height-and-distribution-of-all-projection-slopes.md#recovering-all-widths-from-a-single-width). Thus $p$ is an $n$-bit prime, $x$ has order at least $n$, the log number of binary sums on its first $n$ powers is $ns$, and $`s\sim h_n\to0`$ for the minimum log measure $`h_n`$ through degree $n$. Assume the lift there has degree $d$ with $d\ln n=o(n)$. Put $M=\lfloor(\ln p)/s\rfloor$ and

~~~math
 Z_c=\left\{z\in\mathbb F_p^\times:
       \left|\left\{\sum_{i\lt M} b_i(x^i+zx^{M-1-i}):
                     b_i\in\{0,1\}\right\}\right|\le p^{(1+c)/2}\right\}.
~~~

**Theorem.** Fix $`c_1,c_2>0`$, $\epsilon>0$. Uniformly over integers $j,k$ with

~~~math
                  S=c_1+c_2+|j-k|/M\le 1-\epsilon,
~~~

one has

~~~math
 \boxed{\displaystyle
   \max_{w\in\mathbb F_p^\times}
     \#\{(z_1,z_2)\in Z_{c_1}\times Z_{c_2}:
                    x^j z_1+x^k z_2=w\}\le p^{(3S/2-1)_++o(1)}.}                \tag{1}
~~~

The same bound holds with a minus sign since negating a norm-one lift preserves both its height and its norm-one condition. In particular two of these dilates have intersection of size at most $p^{o(1)}$ after **any nonzero translation** when $S\le2/3$.

Consequently for $S\le2/3$ one has $`|x^j Z_{c_1}+x^k Z_{c_2}|=p^{c_1+c_2+o(1)}`$. In particular for each fixed $`0<c\le1/3`$ the additive energy of $`Z_c`$ is $p^{2c+o(1)}$. For $`1/3<c<1/2`$ we obtain additive energy at most $p^{5c-1+o(1)}$, and $`|Z_c+Z_c|\ge p^{2/3-o(1)}`$ by containment of $`Z_{1/3}`$. This applies to **every** minimizing pair on the regular dyadic scales under failure of uniform growth. It needs no selection of the prime from a larger list. Compare the [exact uniqueness below one quarter](the-height-and-distribution-of-all-projection-slopes.md#a-restriction-entirely-in-the-prime-field) and the [additive energy at selected primes](the-product-moments-of-the-small-projection-slopes.md#additive-energy-at-the-same-primes).

## A projective height observation

Use $K=\mathbb Q(\beta)$ of the lift, $H=\ln M(\beta)\sim s$, $\iota(\beta)=\beta^{-1}$, and $F=K^\iota$. Thus $[K:F]=2$. Write $\mathfrak p$ for the prime at $x$ and $\mathfrak q$ for its restriction to $F$, both of norm $p$. Use all embeddings into $\mathbb C$ separately and the norms $`|a|_v=(N\mathfrak l)^{-\mathop{\mathrm{ord}}_{\mathfrak l}(a)}`$ at finite primes. For a nonzero vector or matrix put

~~~math
        \mathcal H_F(X)=\prod_v \|X\|_v,\qquad
               \|X\|_v=\max_i |X_i|_v .
~~~

This is independent of scalar multiplication over $F$ by the product formula. For a scalar $u$, $`\mathcal H_F(u)`$ means the height of $(1,u)$. Use the same convention over $K$, where the height of a vector over $F$ is squared.

Suppose $A$ is an invertible two by two matrix over $F$ of height at most $p^{O(1)}$. If projective points $X$ satisfy

~~~math
        \mathcal H_F(X)\le Y_1,\qquad \mathcal H_F(AX)\le Y_2,
        \qquad \mathcal H_F(A)\ge p^{\eta}Y_1Y_2                     \tag{2}
~~~

for fixed $\eta>0$, there are at most $p^{o(1)}$ such points. All errors are uniform at a fixed upper exponent for the matrix height.

Indeed put $`a_v(X)=\|AX\|_v/(\|A\|_v\|X\|_v)`$. At finite places

~~~math
               |\det A|_v/\|A\|_v^2\le a_v(X)\le1
~~~

by the adjugate. Thus the finite choices of the list of $`a_v`$ are bounded by the number of divisors of the integral ideal with local exponents $`\mathop{\mathrm{ord}}_{\mathfrak l}(\det A)-2\min_{i,j}\mathop{\mathrm{ord}}_{\mathfrak l}(A_{ij})`$. Its norm is at most $`2^d\mathcal H_F(A)^2`$ by the product formula and the archimedean determinant bound. Its divisor count is $p^{o(1)}$ by the [small and large prime ideal argument](the-product-moments-of-the-small-projection-slopes.md#the-two-costs-in-an-exact-product). Explicitly for fixed $R>2$ the log count from primes of norm at most $R$ is $`O_R(d\ln n)=o(n)`$, and from larger primes is $O(n/\ln R)$. Send $R$ to infinity.

At infinity $`a_v\le2`$, and the product of all $`a_v`$ is $`\mathcal H_F(AX)/(\mathcal H_F(A)\mathcal H_F(X))\ge 2^{-d}\mathcal H_F(A)^{-2}`$ by the adjugate and the fact that its entries are the entries of $A$ up to order and signs. Thus all $`\ln a_v`$ at infinity have size $O(n)$. Group these logs by their integer parts, at cost $\exp(O(d\ln n))=p^{o(1)}$.

If $X,X'$ in the same group are distinct, choose at each place a row of $A$ containing an entry of largest modulus. Expanding its two evaluations against a coordinate of $X,X'$ gives

~~~math
 \frac{|\det(X,X')|_v}{\|X\|_v\|X'\|_v}
               \le C_v\max(a_v(X),a_v(X')),
~~~

where $`C_v=1`$ at finite places and $2$ at infinity. The finite data agree and the archimedean ratios are at most $e$. Multiplication gives

~~~math
 1\le (2e)^d\,\mathcal H_F(X')\mathcal H_F(AX)/\mathcal H_F(A).
~~~

This contradicts (2), proving the observation.

## Planes forced by the residue sum

Divide the equation in (1) by $x^k$. The [height formula](the-height-and-distribution-of-all-projection-slopes.md#the-intrinsic-quantity) gives norm-one lifts $`u_1,u_2`$ of $`x^{j-k}z_1,z_2`$, by multiplying the first lift by $\beta^{j-k}$. Choose them deterministically for each input. They satisfy

~~~math
     \mathcal H_K(u_i)\le p^{e_i+o(1)},\qquad
     e_1=c_1+|j-k|/M,\quad e_2=c_2.
~~~

Here $`\mathcal H_K(\beta)=\exp H`$. Write $D=\beta-\beta^{-1}$, so $D\notin F$, $D^2\in F$, $`\mathcal H_K(D)\le2^d e^{2H}=p^{o(1)}`$ and $D$ is a unit at $\mathfrak p$. Omit the at most two solutions where either reduced entry is $-1$. As in the [count of exact products](the-product-moments-of-the-small-projection-slopes.md#counting-products-at-one-prescribed-residue) put

~~~math
         t_i=\frac{u_i-1}{D(u_i+1)}\in F,\qquad
             \mathcal H_F(t_i)\le p^{e_i/2+o(1)} .
~~~

This height bound follows by taking maxima of the two homogeneous coordinates at every place, since forming $`u_i-1,u_i+1`$ costs at most $2^d$ and division by $D$ costs $p^{o(1)}$. The $`t_i`$ are integral at $\mathfrak q$ and the reduced parameter determines the reduced entry by $`u_i=(1+Dt_i)/(1-Dt_i)`$.

Put $w'=w/x^k\ne0$. The triples

~~~math
                        (1,t_1+t_2,t_1 t_2)
~~~

have height at most $`p^{(e_1+e_2)/2+o(1)}`$ over $F$, and modulo $\mathfrak q$ lie in the plane with coefficient vector

~~~math
             (2-w',\ w'\bar D,\ -(2+w')\bar D^2),
                  \qquad \bar D=x-x^{-1}.                            \tag{3}
~~~

Indeed this is the equation $`u_1+u_2=w'`$ after reduction and clearing denominators. Put $f=[F:\mathbb Q]$ and $`b=(3S/2-1)_+`$. For any fixed $\xi>0$ partition the triples into cells at infinity as follows. At each real place and one embedding of each complex pair, normalize the triple by dividing by an entry of largest modulus. Record the chosen coordinate and the other two entries to accuracy

~~~math
                             \delta=p^{-(b+\xi)/(2f)}.
~~~

In each disk or real interval use cells of diameter at most $\delta$. There are at most $C^d\delta^{-2f}=p^{b+\xi+o(1)}$ combined cells, since the two free coordinates use two real dimensions at a real place and four at a complex pair.

Within a cell, any three triples have determinant zero **over $F$**. At each embedding, after normalizing, subtract the first row from the other two. The local determinant is at most $6\delta^2$ times the product of the original row maxima. This includes the conjugate embeddings since their normalized coordinates are conjugate. At finite places use just the product of the row maxima, with an extra factor $p^{-1}$ at $\mathfrak q$ since the entries are integral there with a unit in each row. A nonzero determinant would give

~~~math
 1\le 6^d\delta^{2f}p^{-1+3S/2+o(1)}\le p^{-\xi+o(1)}
~~~

by the product formula, a contradiction.

Fix one nonempty cell. If all its ordered solutions give just one unordered pair after reduction, there are at most two. Otherwise take the cross product $`(A_0,A_1,A_2)`$ of two triples distinct after reduction. Its height over $F$ is at most $`p^{e_1+e_2+o(1)}`$ and it reduces to a nonzero scalar multiple of (3). Every pair in the cell therefore satisfies

~~~math
                 A_0+A_1(t_1+t_2)+A_2t_1t_2=0
                          \quad\text{over }F.
~~~

The matrix
$`A=\left(\begin{smallmatrix}-A_1&-A_0\\ A_2&A_1\end{smallmatrix}\right)`$ is invertible since $`A_1^2-A_0 A_2`$ reduces to the same scalar squared times $4\bar D^2$. It sends $`(t_1,1)`$ to $`(t_2,1)`$ projectively.

Crucially $`\mathcal H_F(A)\ge p^{1/2-o(1)}`$. Indeed the element

~~~math
                       2A_1+D(A_0+A_2/D^2)
~~~

vanishes modulo $\mathfrak p$ by (3). It is nonzero because $`A_1`$ is nonzero and $D\notin F$. Taking local maxima, the height of the coefficient vector $(2,D,1/D)$ over $K$ is $p^{o(1)}$ by the bound on $D$. The product formula thus gives $`p\le p^{o(1)}\mathcal H_F(A)^2`$, since one of the $`A_i`$ and also $D$ are local units at $\mathfrak p$.

Apply (2) with $`Y_i=p^{e_i/2+o(1)}`$. Since $`e_1+e_2\le1-\epsilon`$, the margin is fixed. Each first parameter determines the first residue, hence also the second one and both original slopes. There are thus $p^{o(1)}$ solutions per cell. Sum over the cells and then let $\xi\downarrow0$ to prove (1).

## Consecutive binary words

The cardinalities of $`Z_{c_i}`$ are $`p^{c_i+o(1)}`$ by the [slope count](the-height-and-distribution-of-all-projection-slopes.md#counting-the-slopes). At most $`\min(|Z_{c_1}|,|Z_{c_2}|)`$ pairs give zero. Counting all other sums with (1) gives the lower bound $`p^{c_1+c_2-(3S/2-1)_+-o(1)}`$ on the sumset, as claimed. For $`c_1=c_2=c\le1/3`$ and no shifts, the zero sum costs at most $`|Z_c|^2`$ in the energy and the nonzero sums cost at most $`p^{o(1)}|Z_c|^2`$. The reverse bound follows from equal pairs. For $`1/3<c<1/2`$ the same calculation gives the stated upper bound on energy using the maximum of $p^{3c-1+o(1)}$ for nonzero sums.

One can take the input slopes directly from consecutive binary words. For $`0<c\le1/3`$ take $m=\lfloor cM\rfloor$. For a word of length $m$ with nonzero native reading, divide its ordinary sum at $x$ by the sum for the reversed word, and negate. The resulting set $`R_m`$ has size $p^{c+o(1)}$ by the [lower count of slopes](the-height-and-distribution-of-all-projection-slopes.md#counting-the-slopes) at $`t_0=c`$. Every such slope has a norm-one lift of height at most $p^{c+o(1)}$ by the same proof. Thus (1) applies also with both sets replaced by $`R_m`$ for all $`|j-k|\le(2/3-2c)M`$. In particular the nonzero sums of two such ratios, separated by any of these consecutive shifts, have at most $p^{o(1)}$ representations **by ordered pairs of input ratios**, allowing equal entries. This does not bound the multiplicity of individual words defining one ratio.

This proves a necessary condition under small growth. Whether the $p^{o(1)}$ bound continues throughout $`1/3<c<1/2`$ for unshifted equal thresholds remains open, as does the uniform growth gap.
