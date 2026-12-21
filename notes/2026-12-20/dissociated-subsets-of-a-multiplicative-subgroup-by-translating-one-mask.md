# Dissociated subsets of a multiplicative subgroup by translating one mask

Let $\Gamma=\langle x\rangle\subseteq\mathbb F_p^\times$ have order $r\ge2$. Write $m$ for its additive dimension, the largest size of a subset on which the $2^m$ binary subset sums are distinct. Put $M=\varphi(r)$ and $n=\lceil\log_2 p\rceil$.

**Theorem.** Uniformly for all primes, all such subgroups and all integers $k\ge2$,

~~~math
       \boxed{\displaystyle
       m\gg\min\left\{M^{1-1/k},\,\frac{\ln p}{\ln(2k)}\right\}.}        \tag{1}
~~~

There is a second bound with no loss in $k$ when few frequencies are imprimitive. With $R=r-M$,

~~~math
     \boxed{\displaystyle
      m\gg\min\{M,\ln p\}\quad\text{if}\quad
       R\le\frac{\min\{M,\ln p\}}{(1+\ln\ln(3M))^3}.}                   \tag{2}
~~~

In particular for $r\ge n$, we have $m\gg_\epsilon n$ whenever $r\ge n^{1+\epsilon}$ for any fixed $\epsilon>0$, and $m\gg n$ whenever $r$ is prime. The first assertion follows by choosing $k$ large enough and using $\varphi(r)\gg_\theta r^{1-\theta}$ for small fixed $\theta>0$, since $1-1/q\ge q^{-\theta}$ for every sufficiently large prime $q$. For prime $r$ use (2) when $r\le n^2$ and (1) otherwise. Both conclusions pass to any group containing such a subgroup.

These bounds give a choice of at most $n$ positions from the whole orbit, with an absolute positive exponential rate in the stated ranges for fixed $\epsilon$. The mask can depend on $p$ and $x$. Locating those positions among the first $O(n)$ powers of the prescribed generator would give the ordinary window bound by splitting into blocks. The proof below uses translations on the full group of exponents.

For comparison, [Shkredov, *Additive dimension and the growth of sets*, Corollary 39, (81)](https://arxiv.org/pdf/2205.07296#page=28) gives $`m\gg\min\{\ln p/\ln\ln p,\ln p/\ln r,\varphi(r)\}`$ for large $p$. In the range $r\asymp n^{1+\epsilon}$ this estimate loses a factor of order $\ln n$. The argument here uses the lattice estimate for arbitrary binary lists and an intersection bound in Fourier coordinates.

## A short mask with integral representations

Use $I=\mathbb Z/r\mathbb Z$ for the sites. For $E\subseteq I$ write

~~~math
   \Lambda_E=\left\{z\in\mathbb Z^E:\sum_{i\in E}z_i x^i=0
                                               \text{ in }\mathbb F_p\right\},
   \qquad u=\ln\sqrt2,
   \qquad C(E)=\min_{L\subseteq\Lambda_E}
                 \big((|E|-\mathrm{rank}\,L)u+\ln\det L\big).
~~~

The minimum is over integer sublattices, with Euclidean covolume in their spans and $\det 0=1$. Let $L_E$ be the greatest-rank minimizer, $\Pi_E$ orthogonal projection off its span, and $`d_E=|E|-\mathrm{rank}\, L_E`$.

We use [the binary atom comparison and Sauer bound, combined in (4)](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#a-weighted-bound), giving

~~~math
             C(E)\le48m\big(1+\ln(1+|E|/m)\big).                      \tag{3}
~~~

The [lattice comparisons](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#lattice-comparisons) there give the following facts. The cost is monotone, $L_E$ is primitive in $\Lambda_E$ and it is included by zero padding in $L_D$ whenever $E\subseteq D$. Every nonzero vector of $\Pi_E\Lambda_E$ has length strictly greater than $\sqrt2$. For any coordinate used by $L_E$, the image of that coordinate is $\mathbb Z$. All these objects respect translation of the sites, since it scales the reading by a common nonzero scalar.

Start with $B=\varnothing$. Adjoin any $i\notin B$ for which $`C(B\cup\{i\})-C(B)\ge1/100`$ or $`d_{B\cup\{i\}}<d_B`$, until neither is possible. A rise in $d_B$ is by at most one and requires an unused new coordinate. In that case the cost rises by $u$. Indeed if the added coordinate is used then the rank increases by at least one, and if unused the minimizer is just the padded old one. Since $d_B$ starts at zero and stays nonnegative, the number of drops is at most the number of costly steps. Consequently the final size $b=|B|$ satisfies

~~~math
                b\le200 C(B)\le 9600m\big(1+\ln(1+b/m)\big),
                    \qquad b\ll m .                                   \tag{4}
~~~

For $i\in B$ take $b_i=e_i\in\mathbb Z^B$. For every other $i$ there exists $b_i\in\mathbb Z^B$ with

~~~math
          \sum_{a\in B}(b_i)_a x^a=x^i,\qquad
                       \|\Pi_B b_i\|<1/4 .                             \tag{5}
~~~

Indeed at termination adjoining $i$ keeps the codimension unchanged. The new minimizer uses the coordinate, its coordinate kernel is $L_B$ by equal rank and primitivity, and the remaining generator can be taken as $e_i-b_i$. The cost increase equals $`\frac12\ln(1+\|\Pi_B b_i\|^2)<1/100`$ by orthogonal projection. This proves (5).

## Compatibility on translates

Whenever $D$ is a union of translates of $B$, define the rational function space $U_D\subseteq\mathbb Q^I$ as follows. For each site $i$ and any included translate $B+t$, put $w_{i,t}$ equal to $b_{i-t}$ shifted onto $B+t$ and padded into $D$. For $c\in\mathbb Q^D$ perpendicular to $L_D$, take

~~~math
                         f_c(i)=\langle c,w_{i,t}\rangle .
~~~

This is independent of the included translate. Indeed the difference of the two representatives belongs to $\Lambda_D$. For each representative the projected norm in $D$ is at most one for an internal site and less than $1/4$ for an external site, by inclusion of the shifted $L_B$ and (5). If both are internal the two representatives equal $e_i$. In every case the projected difference has norm below $\sqrt2$, so it vanishes.

Take $U_D$ to consist of these $f_c$. Restriction to $D$ recovers $c$, so $\dim U_D=d_D$. Writing $\tau_t f(i)=f(i-t)$, we have

~~~math
          U_{D_1\cup D_2}\subseteq U_{D_1}\cap U_{D_2},
                   \qquad U_{D+t}=\tau_t U_D .                          \tag{6}
~~~

The first inclusion follows by restricting $c$ and using $L_{D_j}\subseteq L_{D_1\cup D_2}$.

If $C(D)<\ln p$, then $U_D$ contains an integral function $f$ with $f(i)\equiv x^i\bmod p$ everywhere. In fact $L_D$ is then saturated in $\mathbb Z^D$. Its index in its saturation divides $p$ by primitivity inside $\Lambda_D$, and that index is at most $\det L_D<p$. Extend a basis of $L_D$ to an integer basis of $\mathbb Z^D$. The reading vanishes modulo $p$ on the first basis vectors. Lift the reading to a $\mathbb Z$-valued functional by giving it value zero on these and arbitrary integer lifts on the remaining basis vectors. Its coefficient vector $c$ gives the required $f_c$.

Put $\zeta=e^{2\pi i/r}$. For a rational subspace $U\subseteq\mathbb Q^I$ write $V(U)$ for the complex span of its images under the Fourier map restricted to primitive frequencies,

~~~math
        f\longmapsto
           \left(\sum_{i\in I} f(i)\zeta^{ai}\right)_{a\in I^\times}.
~~~

Write $e_D=\dim V(U_D)$. We have

~~~math
        d_D\le e_D+R,\qquad C(D)<\ln p\ \Longrightarrow\ e_D\ge1 .    \tag{7}
~~~

The first inequality follows by deleting $R$ coordinates from the invertible Fourier map. For the second, a vanishing primitive part would imply that $\Phi_r$ divides $\sum_{i=0}^{r-1} f(i)X^i$ over $\mathbb Z$. But at $X=x^{-1}$ this polynomial takes value $r\ne0$ modulo $p$, whereas $\Phi_r(x^{-1})=0$ there since $x^{-1}$ has order $r$.

## Balancing the primitive Fourier coordinates

For any rational space $U$ above, let $V=V(U)$ and $e=\dim V$. Write $T_t=\mathrm{diag}(\zeta^{at}:a\in I^\times)$, so $V(\tau_t U)=T_t V$. For any complex subspace $W\subseteq\mathbb C^M$ and uniform $t\in I$ we claim

~~~math
             \mathbb E_t\dim(W\cap T_t V)\le \frac{e}{M}\dim W .       \tag{8}
~~~

The assertion holds for $e=0$. Otherwise choose an $M$ by $e$ basis matrix $A$ of $V$ whose columns are the primitive Fourier images of rational functions. The $e$-subsets $J$ of rows with $\det A_J\ne0$ are permuted among themselves by multiplication by any unit modulo $r$, acting via a Galois automorphism of $\mathbb Q(\zeta)$. This action is transitive on the coordinate set. Hence the mean of $\mathbf1_J$ over these subsets is $\alpha=(e/M)\mathbf1$.

There exists a positive diagonal scaling $S$ such that the orthogonal projection onto $SV$ has diagonal $\alpha$. To prove this minimize

~~~math
       F(y)=\ln\sum_{J:\det A_J\ne0}|\det A_J|^2
                    \exp\langle\mathbf1_J-\alpha,y\rangle
~~~

over the real span of the vectors $\mathbf1_J-\alpha$. The zero mean implies that the largest of their inner products with any unit vector in this span is positive. By compactness it is uniformly positive on that sphere, so the minimum is attained. This also holds for the zero span. The gradient belongs to the span and vanishes at the minimum. On writing $S=\mathrm{diag}(e^{y_a/2})$, Cauchy–Binet gives

~~~math
       F(y)=\ln\det(A^*S^2 A)-\langle\alpha,y\rangle.
~~~

Differentiating shows that $`SA(A^*S^2 A)^{-1}A^* S`$ has diagonal $\alpha$, as required.

Now $S$ commutes with every $T_t$. If $P_Z$ denotes orthogonal projection onto $Z$, then

~~~math
 \begin{aligned}
      \dim(W\cap T_t V)&=\dim(SW\cap T_t SV)
                          \le\mathrm{tr}(P_{SW}T_t P_{SV} T_t^*),
      \\ \mathbb E_t\, T_t P_{SV} T_t^*&=(e/M)\mathrm{Id}.
 \end{aligned}
~~~

The trace inequality follows by starting an orthonormal basis of $SW$ in the intersection. The second identity uses character orthogonality to remove the off-diagonal entries. This proves (8).

## The bound for all orders

By (6) and (8), starting at $B$ and adjoining another translate of $B$ at each step, one may choose a union $D$ of $k$ translates with

~~~math
                        e_D\le M(e_B/M)^k .
~~~

Indeed the average new dimension is at most the old dimension times $e_B/M$. If $e_D\ge1$ we have $M^{1-1/k}\le e_B\le b\ll m$. Otherwise (7), (3) and $|D|\le kb$ give

~~~math
                \ln p\le C(D)\ll m\big(1+\ln(1+kb/m)\big)
                                  \ll m\ln(2k).
~~~

This proves (1).

## Controlling the cost as the dimension falls

To obtain (2), first observe that for $B\subseteq D$ and $E\supseteq D$ with $a=|E\setminus D|$,

~~~math
           C(E)-C(D)\le\frac{d_D}{2}\ln(1+a/d_D),                     \tag{9}
~~~

with value zero if $d_D=0$. Pad $L_D$ by zeros and adjoin the $a$ relations $e_i-b_i$ for $i\in E\setminus D$. This keeps the codimension unchanged. If $Z$ has the $\Pi_D b_i$ as columns in orthonormal coordinates, the squared covolume ratio is $`\det(\mathrm{Id}+Z^*Z)=\det(\mathrm{Id}+ZZ^*)`$. As $`\mathrm{tr}(ZZ^*)\le a`$ by (5) and inclusion, the arithmetic-geometric mean inequality gives (9).

Starting at $D_0=B$, choose $D_{j+1}=D_j\cup(D_j+t_j)$ using (6) and (8) applied with both spaces equal to $V(U_{D_j})$. Then

~~~math
           e_{D_{j+1}}\le e_{D_j}^2/M,\qquad |D_j|\le2^j b .
~~~

If $b>M/2$ then (4) suffices. Otherwise

~~~math
      e_{D_j}\le M(b/M)^{2^j}\le 2b\,2^{-2^j},\qquad
      d_{D_j}\le 2b\,2^{-2^j}+R .
~~~

Take $J=\lceil\log_2\log_2(4b)\rceil$. Then $e_{D_J}=0$, so $C(D_J)\ge\ln p$. Apply (9) with $a\le2^j b$ and use that $z\ln(1+a/z)$ is increasing and subadditive in $z\ge0$ (its ratio to $z$ decreases). Summing gives

~~~math
  \begin{aligned}
    \ln p
       &\le C(B)+O\left(
          b\sum_{j\ge0} 2^{-2^j}(1+j+2^j)
             +R\sum_{j\lt J}\ln(1+2^j b/R)\right)
       \\ &\ll b+R\big(J^2+J\ln(1+b/R)\big).
  \end{aligned}                                                        \tag{10}
~~~

Here $C(B)\le ub$ by taking the zero lattice. Put $`P=\min\{M,\ln p\}`$ and $H=1+\ln\ln(3M)$. We can assume $b\le P$ and have $J\ll H$. Under the hypothesis of (2), $R\le P/H^3$, so the term involving $R$ in (10) is $O(P/H+P\ln(1+H^3)/H^2)$ by monotonicity. This is $o(P)$ as $M\to\infty$, hence $b\gg P$. Bounded $M$ is automatic from $m\ge1$. This proves (2).

The gain in (10) comes from charging new sites to the remaining dimension after each intersection. The estimate $d_D\le e_D+R$ still charges every imprimitive frequency at each step. For general composite orders close to $n$ this can be a substantial overestimate.
