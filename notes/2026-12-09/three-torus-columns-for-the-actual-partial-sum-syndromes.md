# Three torus columns for the actual partial-sum syndromes

Let $q=2^r$, and take either $A=\mathbb F_q\times\mathbb F_q$ with the two coordinates exchanged, or $A=\mathbb F_{q^2}$ with the involution $z\mapsto z^q$. Write $n(z)=z\bar z$, identified with an element of $\mathbb F_q$. The norm-one torus $T$ has $q-1$ or $q+1$ rational points, respectively. Fix $H=\langle\zeta\rangle\subset T(\mathbb F_q)$ of order $N>5$ and index $I$. In particular $I$ is odd. A syndrome is an element of the additive group of $A$. Its length is the minimum number of distinct columns from $H$ summing to it. Write $D(j)$ for the length of $S_j=1+\zeta+\cdots+\zeta^{j-1}$, with $S_0=0$.

For every syndrome $z$ with $n(z)\notin\{0,1\}$, the number $R_3(z)$ of **ordered** three-column representations satisfies
$$
 \left|R_3(z)-\frac{q+1}{I^3}\right|
 \le \frac{2[1+3I^2(I-1)]}{I^3}\sqrt q+\frac6I.                     \tag{1}
$$
The three columns in every such representation are distinct. Thus $R_3(z)>0$ whenever $q+1>2[1+3I^2(I-1)]\sqrt q+6I^2$, in particular if $\sqrt q\ge10I^3+10$. In this range $\max_j D(j)=3$. For a proper subgroup the maximum length over the whole ambient additive group is exactly four. The different maxima come from the norm-one targets outside $H$.

## The cubic and its covers

Over an algebraic closure the two coordinates of $z$ are $a,b$ with $c=ab\notin\{0,1\}$. A torus column is $(u,u^{-1})$. Three columns with target $z$ obey $u+v+w=a$ and $u^{-1}+v^{-1}+w^{-1}=b$. Put $S=U+V+W$ and take the projective cubic
$$
 S(UV+UW+VW)=cUVW .                                                    \tag{2}
$$
Away from $UVWS=0$ the two descriptions are isomorphic by $(u,v,w)=a(U,V,W)/S$, with inverse $(u,v,w)\mapsto[u:v:w]$. A repeated column would make $z$ the remaining column, of norm one.

To check smoothness at an interior point, all three coordinates must be distinct by the preceding observation. For the defining form $F=S(UV+UW+VW)+cUVW$ in characteristic two,
$$
 F_U+F_V=(U+V)(S+cW).
$$
Cyclic permutations show that a singular point with distinct coordinates would have $cU=cV=cW$. The boundary consists of the three coordinate vertices and the three permutations of $[0:1:1]$. On $U=0$ the equation restricts to $(V+W)VW$, with three simple zeros. Each boundary point lies on such a coordinate line, hence is smooth. The smooth projective plane cubic is geometrically integral of genus one, since two projective plane components would meet.

Pull back this open curve under the $I$th power map on each of the three torus coordinates, and take its smooth projective completion. The geometric function field adjoins the $I$th roots of $u,v,w$. Their valuation vectors at the three vertices are $(0,1,1),(1,0,1),(1,1,0)$. At the three remaining points the vectors are the corresponding negatives. Indeed each coordinate line meets the cubic simply at its three points, as does $S=0$ by the restriction $cUVW$ there. There are no further zeros or poles. The first three valuation vectors form a matrix of determinant two. It is invertible modulo $I$, so a product $u^i v^j w^k$ can be an $I$th power only if all three exponents vanish modulo $I$. Kummer theory gives a connected geometric cover of degree $I^3$. At each of the six points the ramification index is exactly $I$. In the local field over algebraically closed constants every unit has an $I$th root, and some function has valuation $1$ or $-1$. The cover is unramified elsewhere. Riemann–Hurwitz gives genus $1+3I^2(I-1)$ and exactly $6I^2$ geometric points above the boundary. [Kummer ramification and the Hurwitz genus formula](https://link.springer.com/book/10.1007/978-3-540-76878-4)

The open curve and the pullback are defined over $\mathbb F_q$ before choosing coordinates. They are given by the addition map from three copies of the torus into the two-dimensional algebra $A$, and by the three power maps over $\mathbb F_q$. Thus their smooth completions descend also in the nonsplit case, where Frobenius exchanges the geometric coordinates. At a rational open point the three entries are rational torus points. Each ordered solution in $H$ has exactly $I^3$ rational lifts, and all rational open points arise from such solutions. Applying Hasse–Weil and deleting at most $6I^2$ boundary points proves (1). [Hasse–Weil bound for curves](https://alco.centre-mersenne.org/item/10.5802/alco.377.pdf#page=4)

## The partial sums and their two-column count

In the following formulas a torus element in geometric coordinates is denoted by its first coordinate. For $t=\zeta^j$ one has
$$
 n(S_j)=\frac{t+t^{-1}}{\zeta+\zeta^{-1}}.
$$
It vanishes only at $j=0\pmod N$ and equals one only at $j=\pm1\pmod N$, where the syndromes are $1,\zeta^{-1}$. Every other partial sum is a target of (1).

There is also an exact formula for the number $N_2$ of widths modulo $N$ whose least length is two. Define
$$
 M(u)=\frac{1+(1+\zeta)u}{\zeta u+1+\zeta},\qquad
 J=\#\{u\in H:M(u)\in H\},\qquad e=\mathbf1_{3\mid N}.
$$
A pole or zero of $M$ contributes nothing to $J$. Then
$$
 N_2=\frac{J-1}{2}-2e,\qquad
 \left|J-\frac{q+1}{I^2}\right|\le\frac{2(I-1)^2}{I^2}\sqrt q+\frac4I.   \tag{3}
$$
Indeed for $t\ne1$ the two equations $u+v=(1+t)/(1+\zeta)$ and $u^{-1}+v^{-1}=(1+t^{-1})/(1+\zeta^{-1})$ force $uv=t/\zeta$. Substitution yields $v=M(u)$. Conversely every $u,v=M(u)$ in $H$ gives $t=\zeta uv\in H$ satisfying the two equations. For $t=1$ the graph counts only its unique fixed point $u=v=\zeta^{-1/2}$, which yields no pair of distinct columns. At every other target an unordered pair is unique since its sum and product are prescribed. Each singleton $z\in H$ has a pair exactly when $3\mid N$, the two summands being $z\omega,z\omega^2$ for $\omega$ a primitive cube root. Subtract the two singleton widths to obtain the first identity in (3).

The zero and pole of $M$ are distinct from each other and from $0,\infty$, since $N>5$. Its graph in the two tori descends to $\mathbb F_q$ in both models. In the nonsplit case replacing $(\zeta,u)$ by $(\zeta^{-1},u^{-1})$ replaces $M(u)$ by its inverse. Pull back the graph under the two $I$th power maps. The valuations at zero and the zero of $M$ show that $u,M(u)$ are independent modulo $I$th powers. The connected geometric cover of the projective line has degree $I^2$, with four branch sites each of index $I$ for $I>1$. Riemann–Hurwitz gives genus $(I-1)^2$, including $I=1$. At most $4I$ geometric boundary points are deleted, and each pair counted by $J$ has exactly $I^2$ rational preimages. This proves the second bound in (3).

Consequently, under the positivity condition following (1), the histogram of $D(j)$ at lengths $0,1,2,3$ over one full period is
$$
                        1,\quad 2,\quad N_2,\quad N-3-N_2.                 \tag{4}
$$
The last entry is positive since $J\le N$ and $N>5$. Uniformly if $I=o(q^{1/6})$, the proportion with least length two is $1/(2I)+O(I/\sqrt q)$.

## Parity and the ambient covering radius

Each nonzero syndrome $z$ has an even representation of size at most four under the same positivity condition. Choose $g\in H$ with $n(z+g)\notin\{0,1\}$ and use (1) on $z+g$. If $z=(a,b)$ in geometric coordinates, $n(z+g)=0$ excludes at most two $g=(u,u^{-1})$, and $n(z+g)=1$ implies $bu^2+abu+a=0$, which is not identically zero for $z\ne0$. Thus at most four columns are excluded. Cancel any repetition in the resulting four-column sum. Every target also has an odd representation of size at most five by first subtracting one column and using the even bound, including the empty even representation for zero.

For a proper $H$, any $z\in T(\mathbb F_q)\setminus H$ has least length four. A pair summing to $z$ would consist of $z\omega,z\omega^2$, forcing both $\omega$ and $z$ into $H$. A triple summing to $z$ would give two distinct unordered pairs of elements of the full torus with the same nonzero sum. This is impossible since the coordinates of a nonzero pair sum specify its product and sum. Indeed, a sum of two distinct columns has both coordinates nonzero. These targets also have least odd length five.

For the partial-sum problem with augmented columns $(g,1)\in A\times\mathbb F_2$, define $D^{=}(j)$ as the least length for $(S_j,j\bmod2)$. Since $N$ is odd, each partial-sum residue occurs with each parity over $2N$ widths. Nonzero nonsingle partial sums have least odd length three. A singleton has least even length two when $e=1$, and four otherwise. The least odd length at zero is three when $e=1$ and five otherwise, since a zero triple is exactly a multiplicative coset of the cube roots in the torus. Thus the counts at lengths $0,1,2,3,4,5$ are
$$
                1,\quad 2,\quad N_2+2e,\quad N-3+e,\quad
                N-1-N_2-2e,\quad 1-e.                                     \tag{5}
$$

When the reduction modulo two of the order of a fixed Salem number $1<\beta<\sqrt2$ is the displayed algebra $A$, carrying $\beta$ to $\zeta$, these are the eventual histograms of its actual minimum omissions, both unrestricted and balanced. Here $\zeta-1$ is a unit, so the augmented quotient splits as $A\times\mathbb F_2$. The width threshold in this application depends on the fixed Salem number. Equations (1)–(5) are finite-field statements and impose no existence assumption on a Salem polynomial with prescribed reduction. [Native completion at fixed Salem sources, (1) and (2)](exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md) · [The full-index trace formulas](the-omission-fraction-at-the-growth-rate-of-a-salem-unit.md)
