# Two large affine overlaps force a period on a separated exponent interval

Let $S$ be a nonempty subset of $\mathbb F_p$, let $x\in\mathbb F_p^\times$, and choose integers $b,L\ge1$. Put $I=\{0,\ldots,L-1\}$,
$$
 \psi(z)=\left(\frac{|S\cap(S+z)|}{|S|}\right)^b,\qquad
 H(z)=\frac{1}{L}\sum_{r\in I}\psi(x^{-r}z),\qquad
 z_j=x^js-t,\quad f(j)=H(z_j).
$$
Here $s,t\in\mathbb F_p$ are arbitrary and $j\in\mathbb Z$. Taking $S$ to be the original binary support gives the support overlap from the affine-orbit observation.

**Two large values.** If $f(a),f(a+h)\ge1-\epsilon$ at any positive integer gap $h\le L$, then for every integer $j$,
$$
                  |f(j+h)-f(j)|\le h/L+2\epsilon.                       \tag{1}
$$
Indeed, write $d(z)=1-\psi(z)$. This is the relative size of half the symmetric difference between the product set $S^b$ and its diagonal translate by $(z,\ldots,z)$. Thus $d(-z)=d(z)$, $d(z+w)\le d(z)+d(w)$, and $|\psi(z)-\psi(w)|\le d(z-w)$.

In $f(j+h)$ and $f(j)$ match the terms at $r$ and $r-h$ for $r\in O=I\cap(h+I)$. The difference of their arguments is
$$
 x^{-r}(z_{j+h}-x^h z_j)=x^{-r}(x^h-1)t
                         =x^{-r}z_{a+h}-x^{-(r-h)}z_a .
$$
Summing its $d$-values on $O$ costs at most
$$
 \sum_{r\in O}d(x^{-r}z_{a+h})+\sum_{r\in O}d(x^{-(r-h)}z_a)
 \le L\big[(1-f(a+h))+(1-f(a))\big]\le2L\epsilon .
$$
Each sum has $h$ unmatched terms with values in $[0,1]$, so the difference of the two unmatched sums has absolute value at most $h$. Division by $L$ gives (1).

**A separated interval.** Let $J$ consist of $K\ge1$ consecutive integers. Suppose $0<\delta<1/4$ and $f(j)\in[0,\delta]\cup[1-\delta,1]$ on $J$. Write $A=\{j\in J:f(j)\ge1-\delta\}$. Whenever $A$ contains two sites at distance $h<(1-4\delta)L$, equation (1) with $\epsilon=\delta$ gives a uniform jump strictly less than $1-2\delta$. Hence $1_A(j+h)=1_A(j)$ whenever $j,j+h\in J$.

If $|A|\ge2$, take its smallest positive spacing $h$. If $h<(1-4\delta)L$, this period makes $A$ a union of residue classes modulo $h$ restricted to $J$. The interval contains $h$ consecutive sites. They meet every class, so two active classes would yield a smaller positive spacing. Thus $A$ is exactly one residue class restricted to $J$. In the other case every pair of successive sites of $A$ is separated by at least $(1-4\delta)L$, and therefore
$$
                 |A|\le1+\left\lfloor\frac{K-1}{(1-4\delta)L}\right\rfloor. \tag{2}
$$
The empty set and a singleton satisfy this bound as well. For $\delta\le1/16$ and $K\le4L$, the right side is at most six, since $(K-1)/((1-4\delta)L)<16/3$. In particular the high set is one progression or a union of at most seventeen singletons, with the stronger bound of six at the same parameters. All assertions are uniform in the prime, the multiplier, the affine shift and the tensor power.

The separation condition concerns every site of $J$. On a progression of step $h$ joining a value at least $1-\delta$ to a value at most $\delta$, (1) instead guarantees at least $(1-2\delta)/(h/L+2\epsilon)-1$ consecutive strictly intermediate values along that progression, provided two large values with error $\epsilon$ occur at gap $h$ somewhere. To count these sites, use the first low value after the specified high, and the last high before it. A lower bound below one is vacuous.
