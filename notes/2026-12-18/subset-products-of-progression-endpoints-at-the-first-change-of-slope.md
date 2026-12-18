# Subset products of progression endpoints at the first change of slope

Let $z$ be a nontorsion algebraic unit and $j\ge1$. Alternatively take $z\in\mathbb F_p^\times$ of order at least $n=\lceil\log_2p\rceil$ with $1\le j\le n$. Assume the following relation lattice is nonzero and write
~~~math
  \Lambda_j(z)=\left\{a\in\mathbb Z^j:\sum_{i=0}^{j-1}a_i z^i=0\right\},
  \qquad
  \lambda=\min_{0\ne A\subseteq\Lambda_j(z)}
                  \frac{\ln\det A}{h(A)} .
~~~
Here $h(A)$ is the rank and $\det A$ denotes covolume in the real span.

**Theorem.** Every lattice $M$ attaining $\lambda$, of rank $h>0$, satisfies
~~~math
             \boxed{\displaystyle
                \ln\det M\gg h^{4/7}(\ln(2h))^{3/7}.}                 \tag{1}
~~~
More generally let $M\subseteq\Lambda_j(z)$ have rank $h>0$ and put $\varepsilon=\ln\det M-\lambda h$. If $\lambda+\varepsilon\le1/200$, then
~~~math
         h\gg \frac{\ln(1/\lambda)}
                       {\lambda^{4/3}(\lambda+\varepsilon)}.          \tag{2}
~~~
All constants are absolute. In particular an attaining lattice has $h\gg\lambda^{-7/3}\ln(1/\lambda)$ for small $\lambda$.

The [square root bound](a-square-root-rank-bound-at-the-first-change-of-slope.md) uses one progression in a set of active positions. We use all progressions with the same length and step in that set. A few of their endpoints suffice to express the other endpoint powers by linear combinations with a common variable. Taking subset products then bounds the number of independent additive parameters needed to describe the endpoints.

## An endpoint estimate

Let $F$ be a set of $f$ distinct integer positions. Suppose $A\subseteq\mathbb Z^F$ is a lattice of relations on the powers of a nontorsion algebraic number $\alpha$, with
~~~math
                   K=f-h(A),\qquad \ln\det A\le 2f .
~~~
Fix integers $s,q\ge1$ such that $[\mathbb Q(\alpha^s):\mathbb Q]\ge q$. Let $T$ be a nonempty set of endpoints,
~~~math
              \{z,z-s,\ldots,z-(q-1)s\}\subseteq F\qquad(z\in T).
~~~
Call a set of integers dissociated if its ordinary subset sums are distinct. We claim that every dissociated subset of $T$ has size
~~~math
                         b\ll K/q+\ln(2f).                             \tag{3}
~~~

Work in the rational vector space $V=\mathbb Q^F/\mathop{\rm span}_{\mathbb Q} A$ of dimension $K$. Let $v_i$ be the image of the coordinate vector at $i$. Evaluation sends $v_i$ to $\alpha^i$. Each endpoint gives $q$ independent vectors $v_{z-is}$, $0\le i<q$, by the degree hypothesis. Choose a maximal list of endpoints $z_1,\ldots,z_r$ such that all $rq$ vectors together are independent. Thus $1\le r\le K/q$.

Put $X_0=\alpha^{-s}$ and $Y_j=\alpha^{z_j}$ for $1\le j\le r$. For every $z\in T$ there are integer polynomials $P_z,Q_{z,1},\ldots,Q_{z,r}$ of degrees below $q$ with coefficients bounded in magnitude by $\det A$ and
~~~math
       P_z(X_0)\alpha^z=\sum_{j=1}^r Q_{z,j}(X_0)Y_j,
                    \qquad P_z(X_0)\ne0.                             \tag{4}
~~~
For a chosen endpoint use the identity. Otherwise start with an integer basis of $A$ and the $rq$ chosen coordinate vectors as independent rows in $\mathbb Q^F$. Adjoin the coordinate vectors for $z$ until the first dependence. Express that last row in the preceding rows by selecting independent columns and clearing the denominator in Cramer's rule. The coefficient of the last row is nonzero. Every determinant used has magnitude at most $\det A$ by orthogonalizing the lattice basis first and then the unit coordinate vectors, with column restriction a contraction. The relation on evaluation gives (4). The nonzero polynomial $P_z$ cannot vanish at $X_0$ by its degree. This also handles progressions sharing sites.

Let $B\subseteq T$ be dissociated of size $b\ge1$. For each $I\subseteq B$, form the polynomial in $X$ and $r$ formal variables $Y_1,\ldots,Y_r$
~~~math
          R_I=\prod_{z\in B\setminus I}P_z(X)
                  \prod_{z\in I}\left(\sum_{j=1}^r Q_{z,j}(X)Y_j\right).
~~~
At the indicated values it equals $\alpha^{\sum_{z\in I} z}$ times the same nonzero scalar $\prod_{z\in B}P_z(X_0)$ for every $I$. Put these coefficient vectors into an integer matrix $C$ as columns. Its row count and individual entry magnitudes are bounded respectively by
~~~math
          W=(bq+1)\binom{b+r}{r},\qquad (rq\det A)^b .                 \tag{5}
~~~
Indeed the total degree in the $Y_j$ is at most $b$, and the coefficient one-norm is submultiplicative.

The integral kernel $N$ of $C$ has rank at least $2^b-W$ and
~~~math
                           \ln\det N\ll Wbf .                           \tag{6}
~~~
For the latter inequality take independent rows spanning the row space. Each has norm at most $2^{b/2}(rq\det A)^b$. The covolume of the integral kernel equals the covolume of the saturation of these rows, which is bounded by their product of lengths. For this equality, complete a basis of the saturation to a unimodular basis of the ambient integer lattice. The projection onto the orthogonal complement has covolume reciprocal to that of the saturation, and its dual is the integral kernel. Now use $rq\le f$ and $\ln\det A\le2f$.

By (4), the rows of $N$ are relations on $2^b$ **distinct** powers of $\alpha$. Their exponents are ordinary subset sums of $b$ parameters. The [compression bound (2)](compressing-the-parameters-of-a-system-of-sparse-relations.md) gives $\ln\det N\gg h(N)/b^3$ when $h(N)>0$. Combining this with (6), also allowing $2^b\le W$, gives
~~~math
                        2^b\ll W b^4 f .
~~~
Since $b,q\le f$ and $\binom{b+r}{r}\le(e(1+b/r))^r$, this implies
~~~math
                b\ln 2\le O(\ln(2f))+r\big(1+\ln(1+b/r)\big).
~~~
Use $\ln(1+y)\le (\ln 2)y/2+O(1)$ to get $b\ll r+\ln(2f)$, proving (3).

## Applying the estimate at the last progression

It suffices to prove (2) for sufficiently small $\lambda$. Put $L=\ln(1/\lambda)$, $\eta=\lambda+\varepsilon$ and $m=|S(M)|$, where $S$ denotes the positions used by at least one row. We recall the needed conclusions of the [intersection construction, (3)–(8)](a-square-root-rank-bound-at-the-first-change-of-slope.md).

There is a nontorsion algebraic unit $\alpha$ such that $M$ is a relation lattice at $\alpha$ and the minimum slope at width $j$ is still $\lambda$. Every $\alpha^s$ with $s\ge1$ has degree greater than $1/(100\lambda)$.

At the last step, let $A$ be the lattice before the step and $A'$ the lattice after it. They are nonzero relation lattices at $\alpha$. For a positive integer $P$ equal to the product of all previous lengths, possibly one, and last length $q\ge2$,
~~~math
      F=S(A),\quad f=|F|,\quad m\ge Pf,
              \qquad \frac1{200\eta}\lt Pq\le\frac1{100\eta}.             \tag{7}
~~~
The set $T=S(A')$ consists of the endpoints in $F$ of progressions of length $q$ with one common step $s\ge1$. Thus the degree condition for (3) holds.

For each $`D\in\{M,A,A'\}`$, the excess $\ln\det D-\lambda h(D)$ plus $\lambda$ is at most $1/100$, and
~~~math
              (|S(D)|-h(D))\ln(1/(4\lambda))\le2\ln\det D .           \tag{8}
~~~

Since $\ln\det D\ge\ln\sqrt2$ for these nonzero lattices, the excess bound gives $\ln\det D\le 2\lambda h(D)$. In particular $m\le2h$ for small $\lambda$, and $K=f-h(A)\ll\lambda f/L$. By (7),
~~~math
                        K/q\ll \lambda\eta m/L .                        \tag{9}
~~~
This bound works for both small and large final lengths. A small $q$ forces more disjoint copies of $F$ in the earlier steps.

Choose a maximal dissociated subset of $T$, of size $b$. All of $T$ is represented by signed sums of those $b$ integers with coefficients in $`\{-1,0,1\}`$, since adding any further element creates a subset-sum collision. Here $b\ge1$ since $T$ supports a nonzero relation. Apply the [compression bound (2)](compressing-the-parameters-of-a-system-of-sparse-relations.md) again, now to $A'$ on $T$. It gives
~~~math
              2\lambda\ge\frac{\ln\det A'}{h(A')}\gg b^{-3}.
~~~
Consequently (3) and (9) imply
~~~math
             \lambda^{-1/3}\ll b\ll
                      \frac{\lambda\eta m}{L}+\ln(2m).
~~~
If the logarithm gives at least half the required lower bound then $m\ge\tfrac12\exp(c\lambda^{-1/3})$, which suffices since $\eta\ge\lambda$. Otherwise the first term gives $m\gg L/(\lambda^{4/3}\eta)$. This proves (2).

For $\varepsilon=0$ we get $h\gg\lambda^{-7/3}L$. If $\lambda<h^{-1/3}$ then $L>(\ln h)/3$ and rearrangement gives (1). When $\lambda\ge h^{-1/3}$ it follows directly from $\ln\det M=h\lambda$, with bounded ranks covered by $\det M\ge\sqrt2$. The bound is still sublinear in $h$ and allows $\lambda$ to tend to zero.
