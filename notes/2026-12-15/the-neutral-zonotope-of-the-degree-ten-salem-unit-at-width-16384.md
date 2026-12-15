# The neutral zonotope of the degree-ten Salem unit at width 16384

Let $n=16384$. Write $z_1,\ldots,z_4$ for the four roots in the upper unit semicircle of

~~~math
 P(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1 .
~~~

Set $u_j=(\Re z_t^j,\Im z_t^j)_{t=1}^4$. Draw eight indices independently and uniformly from $0,\ldots,n-1$, and let $V$ be the determinant whose rows are the corresponding $u_j$. Then

~~~math
 \mathbb E|V|>\frac{433}{100},\qquad
 \mathop{\mathrm{vol}}_8\!\left(\sum_{j=0}^{n-1}[-b,b]u_j\right)
    > \frac{433}{100}\frac{(2bn)^8}{8!}\quad (b>0).
~~~

Indeed, the volume of the zonotope is the sum of the absolute generator determinants over all eight-element index sets. This follows by adjoining the segments successively, since adjoining a segment increases volume by its length times the volume of the perpendicular projection. Repeated indices have determinant zero and each eight-element set contributes $8!$ ordered tuples. All numerical comparisons below use integer and rational arithmetic. [Verifier](verify_degree_ten_neutral_zonotope.py)

## Comparing two Fourier Gram matrices

Let $\mu$ assign mass $1/n$ to each of the indexed points $(z_t^j)_{t=1}^4$ on the four-torus, and let $\nu$ be its normalized Haar measure. On a finite set of torus characters consider their Gram matrix in $L^2(\mu)$. The Haar Gram matrix is the identity. The linear characters needed for the real coordinate functions have exponent vectors of $\ell^1$ norm one. The quadratic characters needed for their products have norm zero or two. These two lists have eight and 33 entries.

For distinct exponents $a,b$ the finite geometric sum bounds the corresponding Gram entry in absolute value by

~~~math
                  \frac{2}{n\,|1-\prod_t z_t^{a_t-b_t}|}.
~~~

The maximum of the off-diagonal absolute row sums is below $1/1000$ for the linear list and below $6/1000$ for the quadratic list. These are also operator norm bounds for the differences from the respective Haar matrices since the matrices are Hermitian.

Here are details of the finite comparisons. In units of $1/S$ with $S=10^6$, the four rational approximants to $(\Re z_t,\Im z_t)$ are

~~~math
 (-943305,331927),\quad(-734439,678675),\quad
 (456865,889535),\quad(-292332,956316).
~~~

For each pair $(a,b)$, the trace polynomial $T^5+T^4-5T^3-5T^2+4T+3$ has opposite signs at $2a/S$ and $2(a+1)/S$. Its relation to $P$ is $P(X)=X^5 Q(X+X^{-1})$ with $Q$ this trace polynomial. Its four intervals are disjoint and it has a fifth root above two by signs at two and three. The positive sine corresponding to each isolated cosine lies between $(b-5)/S$ and $(b+5)/S$ by squaring. The complex error is below $6/S$. A monomial in at most four factors, using the conjugate for every negative exponent, has error below $(1+6/S)^4-1<25/S$ by a telescoping product. The verifier evaluates each monomial at the rational approximants, rounds its distance from one down to the $1/S$ grid by an integer square root, then subtracts $25/S$. All lower bounds are positive. Summing the geometric bounds using these denominators gives the two stated comparisons.

## The second and fourth determinant moments

Write $`C=\int uu^{\mathsf T}\,d\mu`$. Passing from real sine and cosine pairs to the complex character pairs shows that $2C$ is unitarily equivalent to the linear Gram matrix. Its eigenvalues are in $[1-a,1+a]$ with $a=1/1000$, and their sum is eight because every $u$ has squared norm four. The chord lower bound for $\log x$ on that interval gives $\det(2C)\ge(1-a^2)^4$. Expanding two determinants and integrating over independent rows gives

~~~math
                  \mathbb E_\mu V^2=8!\det C
                      \ge \frac{8!}{2^8}(1-a^2)^4 .
~~~

Here each expectation samples all eight rows independently from its indicated measure. For Haar rows the exact fourth moment is

~~~math
                        \mathbb E_\nu V^4
                         =\frac{8!\,338049}{16^4}.
~~~

To compute it, replace each pair of real columns by the complex columns $z_t,\overline z_t$. The determinant gains a factor of absolute value 16, and its fourth power gains the factor $16^4$, since the column change has real determinant factor $(-2i)^4=16$. Expand the fourth power as four permutations. A term survives Haar integration precisely when the four labels in each row cancel in opposite pairs. Normalize the first permutation to the identity by permuting the rows, giving a multiplicity of $8!$. Label opposite characters by adjacent integers, with the opposite of $s$ denoted by $s'=s\mathbin{\mathrm{xor}}1$. Once the second permutation is chosen, let $a,b$ be the two labels already present in a row. If $a=b'$, the remaining ordered pair can be $(c,c')$ for any label $c$. Otherwise it is $(a',b')$ in either order, counting it once if the labels coincide. Retain completions using every label once in each of the last two permutations. Their signed sum over the second permutation and both completions is 338049. The verifier enumerates permutations up to simultaneous relabelings preserving opposite pairs, which preserve each signed count.

For the empirical fourth moment, write the quadratic Gram matrix as $I+D$, where $`\|D\|<e=6/1000`$. The polynomial $V^2$ belongs to the tensor product of the eight quadratic character spaces. Its Haar squared norm is $\mathbb E_\nu V^4$. To get its empirical squared norm, apply $(I+D)^{\otimes8}$ in this same quadratic form. Every summand containing exactly one $D$ vanishes. Indeed, fix the corresponding row and integrate over the other seven Haar rows. Independently rotating all four coordinate planes of all rows takes any fixed torus row to any other, preserves the determinant, and preserves the joint law of those seven rows. The conditional fourth moment is therefore constant, and integrates to zero against $\mu-\nu$. Each summand containing $k$ copies of $D$ has absolute value bounded by $e^k\mathbb E_\nu V^4$ by the tensor operator norm. Thus

~~~math
             \mathbb E_\mu V^4
                  \le \mathbb E_\nu V^4\big((1+e)^8-8e\big).
~~~

Finally Hölder's inequality gives $(\mathbb E_\mu |V|)^2\ge(\mathbb E_\mu V^2)^3/\mathbb E_\mu V^4$. Inserting the two rational bounds makes the right side greater than $(433/100)^2$.
