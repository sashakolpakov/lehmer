# The sharp dilate constant at a prescribed prime-field set size

For $y\in\mathbb F_p^\times$ write

~~~math
 k_{p,m}(y)=\min_{A\subseteq\mathbb F_p,\ |A|=m}\frac{|A+yA|}{m}.
~~~

For a primitive irreducible integer polynomial $F$ with positive leading coefficient $f_d$, degree $d\ge1$ and nonzero constant coefficient, put

~~~math
 D(F)=f_d\prod_{F(\alpha)=0}(1+|\alpha|).
~~~

For every real $K\ge1$ there is $T_K$ such that, whenever $T_K\le m\le p/T_K$ and $k_{p,m}(y)\le K$, the slope $y$ is a root of a polynomial in the following **explicit finite catalogue**:

~~~math
                         \mathcal D_K=\{F:D(F)\le K\}.
~~~

Every entry has degree at most $\lfloor\log_2 K\rfloor$ and sum of absolute coefficients at most $K$. These bounds give a finite enumeration including at equality, with algebraic real numbers used in the comparison. The degree bound follows from convexity of $\ln(1+e^t)$, which gives $D(F)\ge(f_d^{1/d}+|f_0|^{1/d})^d\ge2^d$. The coefficient bound follows by expanding the product of the linear factors.

There are two sharp converse statements. Write $1\ll m\ll p$ below to mean that both $m$ and $p/m$ tend to infinity. At every sequence of roots $y$ modulo primes tending to infinity of any **fixed** $F$,

~~~math
                        k_{p,m}(y)\longrightarrow D(F)
               \qquad\text{at every prescribed size }1\ll m\ll p .
~~~

Moreover, at every prescribed growing size scale $m_0=o(p)$ there is some actual size $m=(1+o(1))m_0$ for which $k_{p,m}(y)\le D(F)$, including the endpoint. All these assertions are independent of the particular root chosen at each prime. Thus if a slope has one set with dilation ratio at most $K$ and both its size and its inverse density sufficiently large in terms of $K$, a root from $\mathcal D_K$ accounts for it. Every root from this catalogue in turn admits a witness with ratio at most $K$ at all sufficiently large reducing primes. [Bounded polynomial inverse theorem](a-finite-polynomial-list-for-small-sums-of-dilates-in-prime-fields.md) · [Conlon and Lim, sharp algebraic dilate bound, Theorem 1.2](https://arxiv.org/pdf/2508.18586#page=2)

## Transferring the entire mixed sum

The inverse theorem first puts $y$ on a finite list depending only on $K$. We need to retain every point of $A$ to get the optimal constant. Fix one of these polynomials $F$, with coefficients $f_i$, and translate $A$ to contain zero. Put $S=\bigcup_{j=0}^d y^jA$. Its doubling and the ratio $|S|/m$ are bounded in terms of $d,K$. Indeed $S$ is contained in the sum of the $d+1$ sets since each contains zero. Iteration bounds that sum by $K^{O(d+1)}m$, and the same bound with a changed exponent holds for the doubled sum. For the latter one may apply the iterated bound to $B=2A-2A$ (which contains $A$ and $2A$ since $0\in A$). [Iterated sum bound and proof](when-a-set-with-a-small-sum-of-dilates-forces-binary-growth.md#a-progression-inside-four-copies)

At sufficiently small $m/p$, Green–Ruzsa rectification puts $S$ after one nonzero scalar dilation in an interval of length less than $\eta p$, where $\eta$ is any fixed positive number. Since $0\in S$, the dilated elements can all be lifted to integers of absolute value at most $\eta p$. Write $u_j(a)$ for the lift of the common scalar times $y^ja$. Choose $\eta<1/(4+\sum|f_j|)$. Then $\sum f_j u_j(a)=0$ over the integers by reduction and the size bound. Similarly a field equality $a+yb=a'+yb'$ gives $u_i(a)+u_{i+1}(b)=u_i(a')+u_{i+1}(b')$ for every $0\le i<d$. Conversely equality in the first of these coordinates implies the field equality. [Green and Ruzsa, Theorem 1.2](https://arxiv.org/pdf/math/0403338#page=2)

In the rational coordinate space the vector $(u_0(a),\ldots,u_{d-1}(a))$ maps to $(u_1(a),\ldots,u_d(a))$ by the companion transformation of $F/f_d$. Its minimal polynomial is $F/f_d$, so a rational change of coordinates identifies it with multiplication by a complex root $\alpha$. The original set lifts injectively by its first coordinate. Consequently there is a set $B'$ of $m$ elements in $\mathbb Q(\alpha)$ for which

~~~math
                             |A+yA|=|B'+\alpha B'|.
~~~

The sharp algebraic dilate theorem bounds this last number below by $(D(F)-o_F(1))m$ as $m\to\infty$. For the initial finite list the error and the required small density can be chosen simultaneously. Every value $D(F)>K$ on the list is separated from $K$ by a positive amount, so increasing $T_K$ excludes all those polynomials. This proves the stated catalogue. The same lifting argument at a fixed $F$ proves the lower limit for its reductions whenever the ratios stay bounded.

## Constructing a witness and attaining the endpoint

In the real space of the archimedean embeddings of $\mathbb Q(\alpha)$ take the power-basis lattice $L=\langle1,\alpha,\ldots,\alpha^{d-1}\rangle_{\mathbb Z}$. The lattice $L'=L+\alpha L$ contains it with index $f_d$: the class of $\alpha^d$ generates the quotient and has exact order $f_d$ by primitivity of $F$. Let $\Omega$ be a product of centered intervals in the real coordinates and centered disks in the complex coordinates, all of radius one. The volume ratio of $\Omega+\alpha\Omega$ to $\Omega$ is $\prod(1+|\sigma\alpha|)$, counting conjugate embeddings separately. Hence the leading lattice counts in the two bodies at radius $R$ differ by the factor $D(F)$. More precisely the counts in their translates are their volumes divided by the corresponding covolumes, with error $O_F((R+1)^{d-1})$, uniformly in the translation. Cover with translates of a bounded fundamental domain and compare the inner and outer boundary neighborhoods.

At prescribed $m$ take $`R=(m\,\mathrm{covol}(L)/\mathrm{vol}(\Omega))^{1/d}+O_F(1)`$, choosing the positive additive constant large enough to enclose at least $m$ lattice points. Take any $m$ of them. They have at most $D(F)m+O_F(m^{1-1/d})$ mixed sums by the outer lattice count. Reduction at $y$ is well-defined on $L+\alpha L$ and intertwines the needed sums after excluding finitely many primes dividing $f_d$. The selected points stay distinct: a fixed integer multiple of every element of $L$ is integral, and each nonzero difference of those multiples has absolute norm $O_F(R^d)<p$ when $m=o(p)$. A coincidence would make the norm divisible by $p$. The bound is independent of the chosen root. Together with the lower limit this proves convergence.

To attain the exact inequality at a nearby size, average over $v$ on the real torus modulo $L$. The expected count of $(v+R\Omega)\cap L$ is its volume divided by $\mathrm{covol}(L)$. The mixed sums lie in the intersection of $L'$ with $(1+\alpha)v+R(\Omega+\alpha\Omega)$. If $\alpha\ne-1$, multiplication by $1+\alpha$ is surjective from the first torus to the torus modulo $L'$, since $(1+\alpha)L\subseteq L'$ and the real linear map is invertible. The expected outer count is therefore exactly $D(F)$ times the expected first count. Some translate gives a mixed count at most $D(F)$ times its own size. Its size differs from the prescribed leading count by $O_F((R+1)^{d-1})$ and reduction preserves it as above. For $\alpha=-1$ an interval of $m$ points has $2m-1$ differences at large primes. The endpoint statement follows.
