# Every integer projection of the compact interlacing simplex has an interior integer

Let $\beta$ be Salem, $1<\beta\le5/4$, of degree $2d$ with $d\ge10^6$. Its trace $t=\beta+\beta^{-1}$ has conjugates $-2<t_1<\cdots<t_{d-1}<2<t_d=t$ and monic minimal polynomial $p$. Set $T=t_d+2\le81/20$ and $\delta=1/200$. Put
$$
 V_i(X)=\frac{p(X)}{(X-t_i)(X-t_d)},\qquad
 \Delta=\mathop{\rm conv}\{V_i:1\le i<d\}.
$$
The vertices are monic of degree $d-2$. At positive integral level $k$, identify the real affine space of leading coefficient $k$ with $\mathbb R^{d-2}$ using the coefficients of degrees $0,\ldots,d-3$, with lattice $\mathbb Z^{d-2}$. An integral affine functional has an integer constant and an integer coefficient vector, and is primitive when the gcd of that vector is one. For every $k\ge1$ and every nonconstant integral affine functional $L$, its image on the closed simplex $k\Delta$ is an interval $[a,b]$ containing an integer $m$ with
$$
 a+\delta<m<b-\delta.                                                    \tag{1}
$$
In particular (1) applies to every surjection onto a rank-one quotient of the coefficient lattice. An integral interior point in the *full* simplex would give an interlacer of the compact traces with leading coefficient $k$, and hence a Pisot association of constant coefficient $k$ by the fixed-pad theorem. Statement (1) concerns the one-coordinate images.

To check the simplex description, write $r=p/(X-t_d)$. Interpolation expresses a polynomial $K$ of degree $d-2$ and leading coefficient $k$ as $\sum_{i<d}[K(t_i)/r'(t_i)]V_i$, with coefficients summing to $k$. The $V_i$ are affinely independent. All these coefficients are positive exactly when $K$ strictly interlaces the compact nodes: alternating signs produce one zero in every successive gap, and the positive leading coefficient fixes all those signs.

## The integral functionals

Write $p(X)=\sum_{j=0}^d p_j X^j$. The coefficient of $X^h$ in $(p(X)-p(Y))/(X-Y)$ is $B_h(Y)=\sum_{j>h}p_jY^{j-h-1}$, monic integral of degree $d-h-1$. Taking the difference at $Y=t_d$ and $Y=t_i$ and dividing by $t_d-t_i$ gives $V_i$. Thus, after removing its integer constant, the functional with coefficients $c_h$ has values on the vertices of $k\Delta$ equal to
$$
 k\frac{A(t_d)-A(t_i)}{t_d-t_i},\qquad A(Y)=\sum_{h=0}^{d-3}c_h B_h(Y). \tag{2}
$$
Every nonconstant functional gives $2\le\deg A\le d-1$ by the distinct leading degrees. Conversely, these $B_h$ together with $1,Y$ form a unimodular basis. Adding an integral affine polynomial to $A$ translates all the slopes by an integer.

## A finite first-moment bound on an interval

Suppose a totally real algebraic integer $y$ has $e\ge2$ distinct conjugates in an interval $[c-L/2,c+L/2]$ of length $L\ge4$. Its normalized trace $\bar y$ satisfies, for $0<q<1$,
$$
 |\bar y-c|\le \frac L4\sqrt{\frac2q\left[
 \left(1-\frac1e\right)\ln\!\left(\frac{L}{4q}\right)
 +\frac2e\ln\!\left(\frac1{1-q}\right)\right]}.                        \tag{3}
$$
For a proof write the normalized values $4(y_i-c)/L=2\cos\theta_i$. For $i\ne j$, the distance between these normalized values is the product of $|1-e^{i(\theta_i-\theta_j)}|$ and $|1-e^{i(\theta_i+\theta_j)}|$. Each factor is at most $q^{-1/2}|1-qe^{i\phi}|$ at its respective angle $\phi$. The ordered off-diagonal logarithms of the unnormalized distances sum to the logarithm of the absolute nonzero integer discriminant, which is nonnegative. After smoothing, the full sum over all $i,j$ of the two log kernels $\ln|1-qe^{i(\theta_i\pm\theta_j)}|$ is
$$
 -2\sum_{s\ge1}\frac{q^s}{s}\left(\sum_i\cos(s\theta_i)\right)^2.
$$
The omitted diagonal contributes at least $2e\ln(1-q)$. Keeping the $s=1$ term yields (3). The corresponding capacity-one convergence to the arcsine law is classical. [Pritsker, Distribution of algebraic numbers](https://doi.org/10.1515/crelle.2011.049).

A second bound holds for every nonrational totally real algebraic integer, without an interval assumption:
$$
 \max_i y_i-\bar y\ge\tfrac12.                                           \tag{4}
$$
The geometric mean of the unordered pair distances is at least one by the same discriminant. With $u_i=\max y_j-y_i\ge0$, each distance is at most $u_i+u_j$ whose average over the pairs is $2(\max y_i-\bar y)$. Apply the arithmetic-geometric mean inequality.

## Ruling out a whole unit slab

Suppose all the values in (2) lie in $[j-\delta,j+1+\delta]$ for some integer $j$. Set
$$
 \eta=kA(t)-jt,\qquad \xi=t-\eta .
$$
Both elements are integral and nonrational: their polynomials in $t$ have degrees between two and $d-1$. Since $t=\eta+\xi$, at least one of their degrees is $e\ge\sqrt d$. For either element $v$ and every embedding of $\mathbb Q(t)$ we have
$$
 -\delta T\le v(t_d)-v(t_i)\le(1+\delta)T .
$$
Here $v(t_i)$ denotes the image under $t\mapsto t_i$. These inequalities use the nonnegative multiplier $t_d-t_i\le T$ and remain valid for $i=d$. Hence its conjugates lie in an interval of length $(1+2\delta)T$ centered at $v(t_d)-T/2$, and its maximum exceeds the distinguished value by at most $\delta T$. The mean over $\mathbb Q(t)$ equals its mean over $\mathbb Q(v)$ because each distinct conjugate occurs equally often.

Use (3) on the element of degree $e\ge1000$ with $q=0.999$ and $L\le1.01(4.05)=4.0905$. Dropping $1-1/e$ in the positive term gives error less than $0.284$. Its distinguished value minus its mean is at least $T/2-0.284$. By (4) the same difference for the second element is at least $1/2-\delta T$. The sum is the distinguished value of $t$ minus its mean. On the other hand (3) for $t$ on $[-2,t_d]$, with $q=0.9999$, $d\ge10^6$ and $T\le4.05$, bounds that same difference from above by $T/2+0.162$. This contradicts $0.284+0.162+4.05/200<1/2$.

Finally, given the actual interval $[a,b]$ (restoring the integer constant), put $j=\lfloor a+\delta\rfloor$. The exclusion of $[j-\delta,j+1+\delta]$ forces $b>j+1+\delta$, so $m=j+1$ proves (1). In particular, at these sources simultaneous coefficient rounding is the remaining issue even at level one.
